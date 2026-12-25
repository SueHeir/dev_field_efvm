//! An immersed body that crosses a rank seam gives the serial flow and the serial force
//! on every rank, or every rank refuses the run because a wall cell samples past its rank's halo.
//!
//! Each case runs decomposed and undecomposed in the same process.
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use std::panic::{catch_unwind, AssertUnwindSafe};

use field_core::{
    CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, HaloPeriodicity, HaloTopology,
    StructuredMesh, UniformMesh, UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_ibm::field_geom::{box_mesh, cylinder_mesh};
use field_efvm_ibm::{
    compute_marker_loadings_per_body, markers_sampled_by_rank, wrapped_axes, IbmMarkers, TractionSample,
    AxisBox, BoxIbmPlugin, Cylinder, CylinderIbmPlugin, FreshCellPolicy, GhostCellIbmPluginFor,
    MarkerForce, MeshBody,
    MeshIbmPlugin, MovingBodyIbmPlugin, MovingRigidBody, Plane, PlaneIbmPlugin,
    PrescribedMotion, RigidBodyShape, SolidWallInviscidFluxPlugin, SolidWallThermal, SphereBody,
    SphereIbmPlugin, WallForce,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, PositivityClip,
    ReconstructVars, ReconstructionConfig, RkStage, SlopeLimiter, SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask};
use grass_app::prelude::*;
use grass_mpi::{CommResource, SingleProcessComm};

const STEPS: usize = 40;
const BAND: f64 = 1.0e-11;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Body {
    Cylinder,
    Sphere,
    Plane,
    Box,
    MeshBox,
    MeshCylinder,
    MovingCylinder,
    MovingSphere,
    /// A moving cylinder under `FreshCellPolicy::ConservativeRedistribute`.
    MovingConservative,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Scheme {
    FirstOrder,
    Muscl,
    PrimitiveClip,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Wall {
    Adiabatic,
    Slip,
    Isothermal,
    Radiative,
    /// A temperature that varies along the wall, given only on owned cells.
    Field,
}

#[derive(Clone, Copy, Debug)]
struct Case {
    body: Body,
    scheme: Scheme,
    wall: Wall,
    viscous: bool,
    wall_flux: bool,
    /// Body centre in x and y; the 4-rank seams are at 0.5.
    centre: [f64; 2],
    stretched: bool,
    /// Periodic in x, with the body across the periodic boundary.
    periodic: bool,
    halo: HaloTopology,
    cells: [usize; 3],
    ghost_layers: usize,
    /// A fixed step. At first order it uses no mirror deep inside a body.
    fixed_step: bool,
    /// The rank counts that must refuse this case; every other one must match.
    refused_on: &'static [i32],
}

impl Body {
    fn moves(self) -> bool {
        matches!(self, Self::MovingCylinder | Self::MovingSphere | Self::MovingConservative)
    }
}

struct Undecomposed;

impl Plugin for Undecomposed {
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

fn initial(x: [f64; 3]) -> ConsVar {
    let t = std::f64::consts::TAU;
    let bump = (-((x[0] - 0.4).powi(2) + (x[1] - 0.45).powi(2)) / 0.02).exp();
    IdealGas::air().prim_to_cons(&PrimVar::new(
        1.0 + 0.5 * bump,
        60.0 * (t * x[1]).cos(),
        45.0 * (t * x[0]).sin(),
        0.0,
        1.0e5 * (1.0 + 0.8 * bump),
        0.0,
    ))
}

fn build(case: Case, serial: bool) -> App {
    let [nx, ny, nz] = case.cells;
    let edges = |n| case.stretched.then(|| UniformMeshConfig::geometric_edges(n, 0.0, 1.0, 1.02));
    let depth = nz as f64 / nx as f64;
    let mut app = App::new();
    if serial {
        app.add_plugins(Undecomposed);
    } else {
        app.add_plugins(CommPlugin);
    }
    let mesh = UniformMeshPlugin::new(UniformMeshConfig {
        nx,
        ny,
        nz,
        ng: case.ghost_layers,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 1.0, depth],
        x_edges: edges(nx),
        y_edges: edges(ny),
        z_edges: None,
    })
    .with_halo_topology(case.halo)
    .with_halo_periodicity(HaloPeriodicity::on([case.periodic, false, false]));
    app.add_plugins(FieldRegistryPlugin)
        .add_plugins(mesh)
        .add_plugins(IdealGasPlugin)
        .add_plugins(CfdStatePlugin::new(initial));
    app.add_resource(Viscosity::Constant(0.05));

    if !case.body.moves() {
        let ibm = GhostCellIbmPluginFor::<UniformMesh>::new();
        app.add_plugins(if case.wall == Wall::Slip { ibm.with_slip() } else { ibm });
    }
    let [cx, cy] = case.centre;
    let (lo, hi) = ([cx - 0.17, cy - 0.13], [cx + 0.17, cy + 0.13]);
    let (z_lo, z_hi) = if nz == 1 { (-1.0, 2.0) } else { (0.2 * depth, 0.7 * depth) };
    let (lo, hi) = ([lo[0], lo[1], z_lo], [hi[0], hi[1], z_hi]);
    let still = initial([0.0; 3]);
    let moving = |shape| {
        let body = |id, x| {
            let motion = PrescribedMotion::ConstantVelocity {
                x0: [x, cy, 0.45 * depth],
                velocity: [300.0, 200.0, 0.0],
                angle_z: 0.0,
                omega_z: 0.0,
            };
            MovingRigidBody::new(id, shape, motion)
        };
        MovingBodyIbmPlugin::new(vec![body(0, cx), body(1, cx + 1.0)], still)
    };
    match case.body {
        Body::Cylinder => {
            let c = Cylinder { center_xy: [cx, cy], radius: 0.16 };
            let image = Cylinder { center_xy: [cx + 1.0, cy], ..c };
            app.add_plugins(CylinderIbmPlugin::with_cylinders(vec![c, image], still));
        }
        Body::Sphere => {
            let s = SphereBody::fixed([cx, cy, 0.45 * depth], 0.16);
            app.add_plugins(SphereIbmPlugin::new(vec![s], still));
        }
        Body::Plane => {
            let p = Plane::new([cx, cy, 0.0], [0.6, 0.8, 0.0]);
            app.add_plugins(PlaneIbmPlugin::<UniformMesh>::new(p, still));
        }
        Body::Box => {
            let b = AxisBox { min: lo, max: hi };
            app.add_plugins(BoxIbmPlugin::<UniformMesh>::new(b, still));
        }
        Body::MeshBox => {
            let m = MeshBody::from_mesh(&box_mesh(lo, hi)).unwrap();
            app.add_plugins(MeshIbmPlugin::<UniformMesh>::new(m, still));
        }
        Body::MeshCylinder => {
            let m = MeshBody::from_mesh(&cylinder_mesh([cx, cy, 0.0], 0.16, 2.0, 40)).unwrap();
            app.add_plugins(MeshIbmPlugin::<UniformMesh>::new(m, still));
        }
        Body::MovingCylinder => {
            app.add_plugins(moving(RigidBodyShape::Cylinder2D { radius: 0.16 }));
        }
        Body::MovingSphere => {
            app.add_plugins(moving(RigidBodyShape::Sphere { radius: 0.16 }));
        }
        Body::MovingConservative => {
            let body = moving(RigidBodyShape::Cylinder2D { radius: 0.16 });
            app.add_plugins(
                body.with_fresh_cell_policy(FreshCellPolicy::ConservativeRedistribute),
            );
        }
    }
    match case.wall {
        Wall::Adiabatic | Wall::Slip => {}
        // `Field` needs the mesh, so it replaces this value once the app is prepared.
        Wall::Isothermal | Wall::Field => {
            app.add_resource(SolidWallThermal::Isothermal(500.0));
        }
        Wall::Radiative => {
            app.add_resource(SolidWallThermal::RadiativeEquilibrium {
                emissivity: 0.8,
                t_ambient: 0.0,
            });
        }
    }
    let muscl =
        MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::MonotonizedCentral);
    match case.scheme {
        Scheme::FirstOrder => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        Scheme::Muscl => {
            app.add_plugins(muscl);
        }
        Scheme::PrimitiveClip => {
            app.add_plugins(muscl.with_reconstruction(ReconstructionConfig {
                vars: ReconstructVars::Primitive,
                clip: PositivityClip::on(),
            }));
        }
    }
    if case.wall_flux {
        app.add_plugins(SolidWallInviscidFluxPlugin);
    }
    let walls = BoundaryRegistry::default().with_axis(1, SlipWall).with_axis(2, SlipWall);
    let walls =
        if case.periodic { walls.with_axis(0, Periodic) } else { walls.with_axis(0, SlipWall) };
    app.add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(walls))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.2,
            fixed_dt: case.fixed_step.then_some(5.0e-6),
            viscous: case.viscous,
        }));
    app.prepare();
    if case.wall == Wall::Field {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let t_wall = (0..mesh.n_cells_total())
            .map(|c| {
                let x = mesh.cell_centroid(c);
                if mesh.is_local_cell(c) { 400.0 + 300.0 * x[0] + 200.0 * x[1] } else { 1.0 }
            })
            .collect();
        drop(mesh);
        app.add_resource(SolidWallThermal::Field(t_wall));
    }
    app
}

fn components(u: &ConsVar) -> [f64; 5] {
    [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e]
}

/// The cell of `whole` at the centroid of cell `c` of `part`.
fn same_cell(part: &UniformMesh, c: usize, whole: &UniformMesh) -> usize {
    let x = part.cell_centroid(c);
    let dims = whole.dims();
    let nearest = |axis: usize| {
        let distance = |n: usize| {
            let mut ijk = [0; 3];
            ijk[axis] = n;
            (whole.cell_centroid(whole.idx(ijk[0], ijk[1], ijk[2]))[axis] - x[axis]).abs()
        };
        (0..dims[axis]).min_by(|&a, &b| distance(a).total_cmp(&distance(b))).unwrap()
    };
    whole.idx(nearest(0), nearest(1), nearest(2))
}

/// Every owned cell of `part` with the same cell of `whole`.
fn cell_pairs(part: &App, whole: &App) -> Vec<(usize, usize)> {
    let part = part.get_resource_ref::<UniformMesh>().unwrap();
    let whole = whole.get_resource_ref::<UniformMesh>().unwrap();
    (0..part.n_cells_total())
        .filter(|&c| part.is_local_cell(c))
        .map(|c| (c, same_cell(&part, c, &whole)))
        .collect()
}

/// Largest difference from the undecomposed run over owned fluid cells of every rank,
/// each component scaled by its undecomposed maximum.
fn difference(part: &App, whole: &App, pairs: &[(usize, usize)]) -> f64 {
    let mesh = part.get_resource_ref::<UniformMesh>().unwrap();
    let mesh_w = whole.get_resource_ref::<UniformMesh>().unwrap();
    let reg = part.get_resource_ref::<FieldRegistry>().unwrap();
    let reg_w = whole.get_resource_ref::<FieldRegistry>().unwrap();
    let u = reg.expect::<CfdState>("CfdState");
    let u_w = reg_w.expect::<CfdState>("CfdState");
    let solid = reg.expect::<SolidMask>("SolidMask");
    let solid_w = reg_w.expect::<SolidMask>("SolidMask");
    let mut scale = [0.0f64; 5];
    for c in (0..mesh_w.n_cells_total()).filter(|&c| mesh_w.is_local_cell(c)) {
        for (s, v) in scale.iter_mut().zip(components(&u_w.u[c])) {
            *s = s.max(v.abs());
        }
    }
    let momentum = scale[1].max(scale[2]).max(scale[3]);
    scale[1..4].fill(momentum);
    let mut worst = 0.0f64;
    for &(c, w) in pairs {
        assert_eq!(solid.solid[c], solid_w.solid[w], "solid mask at {:?}", mesh.cell_centroid(c));
        if solid.solid[c] {
            continue;
        }
        for (m, (a, b)) in components(&u.u[c]).into_iter().zip(components(&u_w.u[w])).enumerate() {
            let d = (a - b).abs() / scale[m];
            worst = if d.is_nan() { f64::INFINITY } else { worst.max(d) };
        }
    }
    -part.get_resource_ref::<CommResource>().unwrap().all_reduce_min_f64(-worst)
}

fn cases() -> Vec<Case> {
    let base = Case {
        body: Body::Cylinder,
        scheme: Scheme::Muscl,
        wall: Wall::Adiabatic,
        viscous: false,
        wall_flux: false,
        centre: [0.62, 0.61],
        stretched: false,
        periodic: false,
        halo: HaloTopology::Full26,
        cells: [32, 32, 1],
        ghost_layers: 2,
        fixed_step: false,
        refused_on: &[],
    };
    let mut cases = Vec::new();
    let two_d = [
        Body::Cylinder,
        Body::Plane,
        Body::Box,
        Body::MeshBox,
        Body::MeshCylinder,
        Body::MovingCylinder,
    ];
    for body in two_d {
        let first_order_only = matches!(body, Body::Plane | Body::Box);
        let base = Case {
            scheme: if first_order_only { Scheme::FirstOrder } else { Scheme::Muscl },
            fixed_step: first_order_only,
            ..base
        };
        let schemes = [Scheme::FirstOrder, Scheme::Muscl, Scheme::PrimitiveClip];
        let schemes = if first_order_only { &schemes[..1] } else { &schemes[..] };
        for &scheme in schemes {
            for viscous in [false, true] {
                cases.push(Case { body, scheme, viscous, ..base });
            }
        }
        if body != Body::MovingCylinder {
            cases.push(Case { body, wall_flux: true, ..base });
            cases.push(Case { body, wall: Wall::Slip, ..base });
        }
        for wall in [Wall::Isothermal, Wall::Radiative, Wall::Field] {
            cases.push(Case { body, wall, viscous: true, ..base });
        }
        // The surface itself passes the point where four ranks meet.
        cases.push(Case { body, centre: [0.55, 0.52], ..base });
        cases.push(Case { body, halo: HaloTopology::FaceOnly, ..base });
        cases.push(Case { body, stretched: !first_order_only, ..base });
        // The body also crosses a domain wall, or the periodic boundary, on the seam.
        cases.push(Case { body, centre: [0.52, 0.05], ..base });
    }
    for body in [Body::Cylinder, Body::MovingCylinder] {
        cases.push(Case { body, centre: [0.05, 0.52], periodic: true, ..base });
    }
    for body in [Body::Sphere, Body::MovingSphere, Body::Box] {
        for scheme in [Scheme::FirstOrder, Scheme::Muscl] {
            for halo in [HaloTopology::Full26, HaloTopology::FaceOnly] {
                cases.push(Case { body, scheme, halo, cells: [20, 20, 8], ..base });
            }
        }
    }
    for scheme in [Scheme::FirstOrder, Scheme::Muscl] {
        for centre in [[0.62, 0.61], [0.45, 0.42]] {
            cases.push(Case { body: Body::MovingConservative, scheme, centre, ..base });
        }
    }
    // Split along z on 2 ranks.
    let tall = Case { stretched: true, cells: [16, 16, 24], ..base };
    cases.push(tall);
    cases.push(Case { body: Body::MovingCylinder, refused_on: &[4], ..tall });
    cases.extend(refused_cases(base));
    cases
}

/// Each way a wall cell comes to sample past its rank's halo, and a halo wide enough.
fn refused_cases(base: Case) -> Vec<Case> {
    let flat = |body| Case { body, refused_on: &[2, 4], ..base };
    let wide = |case: Case, ghost_layers| Case { ghost_layers, refused_on: &[], ..case };
    // Solid cells deep inside the body, next to a domain wall.
    let sphere = flat(Body::Sphere);
    let plane = Case { cells: [20, 20, 8], ..flat(Body::Plane) };
    // Long cells.
    let long = Case { cells: [16, 64, 1], centre: [0.53, 0.39], ..flat(Body::Cylinder) };
    let long_moving = Case { body: Body::MovingCylinder, ..long };
    // At a fixed step only the solid cells next to a wall cell matter. The 4-rank seam
    // along y passes such cells of the box and of the 3-D plane.
    let fixed = |case: Case, refused_on| Case { fixed_step: true, refused_on, ..case };
    let face_only = |case: Case| Case { halo: HaloTopology::FaceOnly, ..case };
    vec![
        sphere,
        wide(sphere, 7),
        flat(Body::Box),
        plane,
        long,
        wide(long, 5),
        long_moving,
        fixed(flat(Body::Box), &[4]),
        face_only(fixed(flat(Body::Box), &[4])),
        fixed(flat(Body::Plane), &[]),
        fixed(plane, &[4]),
        face_only(fixed(plane, &[4])),
        // This one starts, and refuses once it has moved closer to a seam.
        Case { centre: [0.53, 0.35], ..long_moving },
    ]
}

/// The staircase and marker forces this rank reports, then the marker load and torque
/// of each of two bodies.
fn reported_forces(app: &App) -> Vec<[f64; 3]> {
    let wall = app.get_resource_ref::<WallForce>().unwrap();
    let marker = app.get_resource_ref::<MarkerForce>().unwrap();
    let mut forces = vec![wall.pressure, wall.viscous, marker.pressure, marker.viscous];
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let markers = app.get_resource_ref::<IbmMarkers>().unwrap();
    let sample_offset = 1.0 / 32.0;
    let sample = TractionSample {
        mesh: &*mesh,
        state: &reg.expect::<CfdState>("CfdState"),
        mask: &reg.expect::<SolidMask>("SolidMask"),
        eos: &IdealGas::air(),
        sample_offset,
        visc: Viscosity::Constant(0.05),
        wraps: wrapped_axes(&*mesh, None),
    };
    let owned = markers_sampled_by_rank(&sample, &*comm.0, &markers).unwrap();
    for load in compute_marker_loadings_per_body(sample, &owned, &[[0.5; 3]; 2]) {
        let load = load.all_reduce(&*comm.0);
        forces.extend([load.pressure, load.viscous, load.torque]);
    }
    forces
}

/// Largest difference of any rank's forces from the undecomposed ones, scaled by
/// 1e5 Pa on a strip one body radius wide.
fn force_difference(part: &App, whole: &App) -> f64 {
    let depth = {
        let mesh = whole.get_resource_ref::<UniformMesh>().unwrap();
        mesh.dims()[2] as f64 * mesh.spacing(2, 0)
    };
    let (a, b) = (reported_forces(part), reported_forces(whole));
    let worst = a.iter().flatten().zip(b.iter().flatten()).fold(0.0f64, |w, (a, b)| {
        let d = (a - b).abs() / (1.0e5 * 0.16 * depth);
        if d.is_nan() { f64::INFINITY } else { w.max(d) }
    });
    -part.get_resource_ref::<CommResource>().unwrap().all_reduce_min_f64(-worst)
}

/// Runs `f`; returns the message if it panics.
fn panics<T>(f: impl FnOnce() -> T) -> Result<T, String> {
    catch_unwind(AssertUnwindSafe(f))
        .map_err(|e| e.downcast_ref::<String>().cloned().unwrap_or_else(|| "panic".into()))
}

/// Runs `case` decomposed and undecomposed; returns the largest differences of the
/// fluid and of the forces, or the message with which this rank refused.
fn compare(case: Case) -> Result<[f64; 2], String> {
    let mut part = panics(|| build(case, false))?;
    let mut whole = build(case, true);
    let pairs = cell_pairs(&part, &whole);
    // One rank has no seam: a single step only checks that the case runs.
    let ranks = part.get_resource_ref::<CommResource>().unwrap().size();
    let steps = if ranks == 1 { 1 } else { STEPS };
    let mut worst = [0.0f64; 2];
    for substep in 0..steps * 3 {
        panics(|| {
            part.run();
        })
        .map_err(|message| format!("at substep {substep}, {message}"))?;
        whole.run();
        worst[0] = worst[0].max(difference(&part, &whole, &pairs));
        if whole.get_resource_ref::<SolverState>().unwrap().rk_stage != RkStage::First {
            continue;
        }
        worst[1] = worst[1].max(force_difference(&part, &whole));
    }
    Ok(worst)
}

#[test]
fn a_body_on_a_rank_seam_matches_the_undecomposed_run() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut world = App::new();
    world.add_plugins(CommPlugin);
    let comm = world.get_resource_ref::<CommResource>().unwrap();
    let mut failed = Vec::new();
    for case in cases() {
        let result = compare(case);
        let expect_refusal = case.refused_on.contains(&comm.size());
        let ok = match &result {
            Ok(worst) => worst.iter().all(|&w| w <= BAND) && !expect_refusal,
            Err(message) => {
                expect_refusal
                    && message.contains("past their rank's halo")
                    && message.contains("fewer ranks along")
            }
        };
        // `ok` must hold on every rank, so a rank that ran on alone fails the case.
        let agreed = comm.all_reduce_sum_f64(f64::from(u8::from(ok)));
        let outcome = match result {
            Ok([fluid, force]) => format!("difference={fluid:.1e} force={force:.1e}"),
            Err(message) => format!("refused: {message}"),
        };
        let verdict = if agreed == f64::from(comm.size()) { "PASS" } else { "FAIL" };
        if comm.rank() == 0 {
            println!("{verdict} ranks={} {case:?} {outcome}", comm.size());
        }
        if verdict == "FAIL" {
            failed.push(format!("{case:?} {outcome}"));
        }
    }
    drop(comm);
    grass_mpi::finalize_mpi();
    assert!(failed.is_empty(), "{} cases failed:\n{}", failed.len(), failed.join("\n"));
}
