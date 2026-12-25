//! `WallForce` and `MarkerForce` equal forces known from geometry alone, wherever the body
//! lies in the domain and whichever way a periodic boundary wraps.
//!
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use std::ops::Range;

use field_core::{
    CommPlugin, FieldRegistryPlugin, HaloPeriodicity, UniformMesh, UniformMeshConfig,
    UniformMeshPlugin, Vec3,
};
use field_efvm_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_ibm::field_geom::{box_mesh, cylinder_mesh};
use field_efvm_ibm::{
    AxisBox, BoxIbmPlugin, Cylinder, CylinderIbmPlugin, GhostCellIbmPluginFor, MeshBody,
    MarkerForce, MeshIbmPlugin, MovingBodyIbmPlugin, MovingRigidBody, Plane, PlaneIbmPlugin, PrescribedMotion,
    RigidBodyShape, SphereBody, SphereIbmPlugin, WallForce,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{ConsVar, PrimVar};
use grass_app::prelude::*;
use grass_mpi::{CommBackend, CommResource, SingleProcessComm};

/// Cells along x and y on the unit square; cells are cubes.
const N: usize = 16;
const DX: f64 = 1.0 / N as f64;
/// Half width of a box and radius of a round body: three cells.
const HALF: f64 = 3.0 * DX;
/// Corner radius of a moving box.
const ROUNDING: f64 = DX;
const P0: f64 = 1.0e5;
const GRADIENT: f64 = 2.0e4;
const SHEAR_RATE: f64 = 10.0;
const MU: f64 = 0.05;
/// Largest error, as a fraction of the natural force on one body face.
const BAND: f64 = 1.0e-9;
/// The same for a sum over markers against the integral over the true surface. The
/// largest error is that of the 2000 markers of a sphere cut into a thin slice.
const QUADRATURE: f64 = 0.015;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Shape {
    Box,
    MeshBox,
    /// Solid below the centre's y.
    Plane,
    Sphere,
    Cylinder,
    MeshCylinder,
    MovingCylinder,
    MovingSphere,
    /// Square, with corners rounded by less than its cells resolve.
    MovingBox,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Flow {
    Uniform,
    /// Pressure rises along x and y: buoyancy.
    Linear,
    /// Pressure rises along y.
    Hydrostatic,
    Shear,
}

/// Who wraps the periodic axes.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Wrap {
    Halo,
    Plugin,
}

#[derive(Clone, Copy, Debug)]
struct Case {
    place: &'static str,
    shape: Shape,
    flow: Flow,
    centre: Vec3,
    layers: usize,
    periodic: [bool; 3],
    wrap: Wrap,
    /// Whether a body that crosses a periodic boundary has its images.
    images: bool,
}

impl Shape {
    fn moves(self) -> bool {
        matches!(self, Self::MovingCylinder | Self::MovingSphere | Self::MovingBox)
    }

    /// Whether the plugin puts markers on the surface.
    fn has_markers(self) -> bool {
        self.moves() || matches!(self, Self::Cylinder | Self::Sphere)
    }
}

impl Case {
    fn cells(&self) -> [usize; 3] {
        [N, N, self.layers]
    }

    fn extent(&self) -> Vec3 {
        self.cells().map(|n| n as f64 * DX)
    }

    /// The body centres: the body, then its images one period up each periodic axis.
    fn centres(&self) -> Vec<Vec3> {
        let mut centres = vec![self.centre];
        for a in 0..2 {
            if self.images && self.periodic[a] {
                for mut image in centres.clone() {
                    image[a] += 1.0;
                    centres.push(image);
                }
            }
        }
        centres
    }

    /// Half the length of a box along z; a thin mesh cuts through every body.
    fn half_z(&self) -> f64 {
        if self.layers == 1 || self.shape == Shape::MovingBox { 2.0 } else { HALF }
    }

    fn solid(&self, x: Vec3) -> bool {
        self.centres().iter().any(|c| {
            let d = [0, 1, 2].map(|a| x[a] - c[a]);
            match self.shape {
                Shape::Plane => d[1] < 0.0,
                Shape::Box | Shape::MeshBox | Shape::MovingBox => {
                    d[0].abs() < HALF && d[1].abs() < HALF && d[2].abs() < self.half_z()
                }
                Shape::Sphere | Shape::MovingSphere => {
                    d.iter().map(|v| v * v).sum::<f64>() < HALF * HALF
                }
                _ => d[0] * d[0] + d[1] * d[1] < HALF * HALF,
            }
        })
    }

    /// Pressure and x-velocity.
    fn fluid(&self, x: Vec3) -> [f64; 2] {
        match self.flow {
            Flow::Uniform => [P0, 0.0],
            Flow::Linear => [P0 + GRADIENT * (0.5 * x[0] + x[1]), 0.0],
            Flow::Hydrostatic => [P0 + GRADIENT * x[1], 0.0],
            Flow::Shear => [P0, SHEAR_RATE * x[1]],
        }
    }

    /// The pressure and viscous force on every face between a solid cell and a fluid
    /// cell, with the fluid at its cell's centre.
    fn exact(&self) -> [Vec3; 2] {
        let cells = self.cells();
        let centre = |i: [usize; 3]| i.map(|n| (n as f64 + 0.5) * DX);
        let mut force = [[0.0; 3]; 2];
        for n in 0..cells.iter().product::<usize>() {
            let i = [n % N, n / N % N, n / (N * N)];
            if !self.solid(centre(i)) {
                continue;
            }
            for a in 0..3 {
                for up in [false, true] {
                    let edge = i[a] == if up { cells[a] - 1 } else { 0 };
                    if edge && !self.periodic[a] {
                        continue;
                    }
                    let mut j = i;
                    j[a] = (i[a] + if up { 1 } else { cells[a] - 1 }) % cells[a];
                    if self.solid(centre(j)) {
                        continue;
                    }
                    let [p, u] = self.fluid(centre(j));
                    force[0][a] -= if up { p } else { -p } * DX * DX;
                    if a != 0 {
                        force[1][0] += MU * u / (0.5 * DX) * DX * DX;
                    }
                }
            }
        }
        force
    }

    /// Whether the body reaches past a periodic boundary with no image there.
    fn lacks_image(&self) -> bool {
        let round = matches!(self.shape, Shape::Sphere | Shape::MovingSphere);
        let size = self.extent();
        !self.images
            && (0..if round { 3 } else { 2 }).any(|a| {
                self.periodic[a] && self.centre[a].min(size[a] - self.centre[a]) < HALF
            })
    }

    /// The force of uniform pressure on the part of the true surface that no wall cuts
    /// off or covers.
    fn exact_on_surface(&self) -> Vec3 {
        let size = self.extent();
        let mut force = [0.0; 3];
        let mut add = |from_centre: Vec3, normal: Vec3, area: f64| {
            let x = [0, 1, 2].map(|a| from_centre[a] + self.centre[a]);
            let wet = (0..3).all(|a| {
                let (low, high) = (normal[a] < -0.999999, normal[a] > 0.999999);
                self.periodic[a]
                    || x[a] > if low { 1.0e-9 } else { -1.0e-9 }
                        && x[a] < size[a] + if high { -1.0e-9 } else { 1.0e-9 }
            });
            if wet {
                (0..3).for_each(|a| force[a] -= P0 * normal[a] * area);
            }
        };
        const M: usize = 2000;
        let tau = std::f64::consts::TAU;
        let depth = size[2];
        for m in 0..M {
            let (y, x) = (tau * (m as f64 + 0.5) / M as f64).sin_cos();
            match self.shape {
                Shape::Sphere | Shape::MovingSphere => {
                    for k in 0..M {
                        let z = 2.0 * (k as f64 + 0.5) / M as f64 - 1.0;
                        let r = (1.0 - z * z).sqrt();
                        let n = [r * x, r * y, z];
                        let area = 2.0 * tau * HALF * HALF / (M * M) as f64;
                        add(n.map(|v| v * HALF), n, area);
                    }
                }
                Shape::MovingBox => {
                    let flat = HALF - ROUNDING;
                    let (cx, cy) = (flat.copysign(x), flat.copysign(y));
                    let arc = tau * ROUNDING / M as f64 * depth;
                    add([cx + ROUNDING * x, cy + ROUNDING * y, 0.0], [x, y, 0.0], arc);
                    let along = flat * (2.0 * (m as f64 + 0.5) / M as f64 - 1.0);
                    let area = 2.0 * flat / M as f64 * depth;
                    for s in [-1.0, 1.0] {
                        add([along, s * HALF, 0.0], [0.0, s, 0.0], area);
                        add([s * HALF, along, 0.0], [s, 0.0, 0.0], area);
                    }
                }
                _ => {
                    let area = tau * HALF / M as f64 * depth;
                    add([HALF * x, HALF * y, 0.0], [x, y, 0.0], area);
                }
            }
        }
        force
    }

    /// The exact pressure force on a box, from its corners.
    fn box_pressure(&self) -> Vec3 {
        let size = self.extent();
        let half = [HALF, HALF, self.half_z()];
        let lo = [0, 1, 2].map(|a| (self.centre[a] - half[a]).max(0.0));
        let hi = [0, 1, 2].map(|a| (self.centre[a] + half[a]).min(size[a]));
        [0, 1, 2].map(|a| {
            let (b, c) = ((a + 1) % 3, (a + 2) % 3);
            let area = (hi[b] - lo[b]) * (hi[c] - lo[c]);
            let mean = |at: f64| {
                let mut x = [0, 1, 2].map(|d| 0.5 * (lo[d] + hi[d]));
                x[a] = at;
                self.fluid(x)[0]
            };
            let below = if lo[a] > 0.0 { mean(lo[a] - 0.5 * DX) } else { 0.0 };
            let above = if hi[a] < size[a] { mean(hi[a] + 0.5 * DX) } else { 0.0 };
            (below - above) * area
        })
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

fn conserved([p, u]: [f64; 2]) -> ConsVar {
    IdealGas::air().prim_to_cons(&PrimVar::new(1.2, u, 0.0, 0.0, p, 0.0))
}

fn add_body(app: &mut App, case: Case) {
    let still = conserved([P0, 0.0]);
    let centres = case.centres();
    let half = [HALF, HALF, case.half_z()];
    let corners = |c: &Vec3| ([0, 1, 2].map(|a| c[a] - half[a]), [0, 1, 2].map(|a| c[a] + half[a]));
    let mesh_bodies = |mesh: &dyn Fn(&Vec3) -> field_efvm_ibm::field_geom::TriangleMesh| {
        let bodies = centres.iter().map(|c| MeshBody::from_mesh(&mesh(c)).unwrap()).collect();
        MeshIbmPlugin::<UniformMesh>::with_bodies(bodies, still)
    };
    let moving = |shape| {
        let bodies = centres.iter().enumerate().map(|(id, &x0)| {
            let velocity = [0.0; 3];
            let motion =
                PrescribedMotion::ConstantVelocity { x0, velocity, angle_z: 0.0, omega_z: 0.0 };
            MovingRigidBody::new(id as u32, shape, motion)
        });
        MovingBodyIbmPlugin::new(bodies.collect(), still).with_markers(2000)
    };
    match case.shape {
        Shape::Box => {
            let boxes = centres.iter().map(|c| AxisBox::new(corners(c).0, corners(c).1)).collect();
            app.add_plugins(BoxIbmPlugin::<UniformMesh>::with_boxes(boxes, still))
        }
        Shape::MeshBox => {
            app.add_plugins(mesh_bodies(&|c| box_mesh(corners(c).0, corners(c).1)))
        }
        Shape::Plane => {
            let plane = Plane::new(case.centre, [0.0, 1.0, 0.0]);
            app.add_plugins(PlaneIbmPlugin::<UniformMesh>::new(plane, still))
        }
        Shape::Sphere => {
            let spheres = centres.iter().map(|&c| SphereBody::fixed(c, HALF)).collect();
            app.add_plugins(SphereIbmPlugin::new(spheres, still))
        }
        Shape::Cylinder => {
            let cylinder = |c: &Vec3| Cylinder { center_xy: [c[0], c[1]], radius: HALF };
            let cylinders = centres.iter().map(cylinder).collect();
            app.add_plugins(CylinderIbmPlugin::with_cylinders(cylinders, still))
        }
        Shape::MeshCylinder => app
            .add_plugins(mesh_bodies(&|c| cylinder_mesh([c[0], c[1], 0.0], HALF, 4.0, 128))),
        Shape::MovingCylinder => {
            app.add_plugins(moving(RigidBodyShape::Cylinder2D { radius: HALF }))
        }
        Shape::MovingSphere => app.add_plugins(moving(RigidBodyShape::Sphere { radius: HALF })),
        Shape::MovingBox => app.add_plugins(moving(RigidBodyShape::RoundedBox2D {
            half_extents: [HALF; 2],
            corner_radius: ROUNDING,
        })),
    };
}

/// Two steps, too short for the fluid to change.
fn run(case: Case) -> App {
    let mut app = build(case, move |x| conserved(case.fluid(x)), 1.0e-15, true);
    app.run();
    app.run();
    app
}

/// 20 steps of a flow that varies along x, with the body and the fluid moved by `shift`.
/// Inviscid: next to a boundary the plugin wraps, the viscous flux is not that inside.
fn run_flow(mut case: Case, shift: f64) -> App {
    case.centre[0] += shift;
    let tau = std::f64::consts::TAU;
    let fluid = move |x: Vec3| {
        let (wave, across) = ((tau * (x[0] - shift)).sin(), (tau * x[1]).cos());
        [P0 * (1.0 + 0.2 * wave * across), 60.0 + 30.0 * across]
    };
    let mut app = build(case, move |x| conserved(fluid(x)), 2.0e-5, false);
    for _ in 0..20 {
        app.run();
    }
    app
}

fn build(
    case: Case,
    fluid: impl Fn(Vec3) -> ConsVar + Send + Sync + 'static,
    dt: f64,
    viscous: bool,
) -> App {
    let mut app = App::new();
    // On several ranks only the halo can wrap, so `Wrap::Plugin` runs on each alone.
    if case.wrap == Wrap::Plugin {
        app.add_plugins(Undecomposed);
    } else {
        app.add_plugins(CommPlugin);
    }
    let [nx, ny, nz] = case.cells();
    let mesh = UniformMeshPlugin::new(UniformMeshConfig {
        nx,
        ny,
        nz,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: case.extent(),
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let in_halo = case.periodic.map(|p| p && case.wrap == Wrap::Halo);
    app.add_plugins(FieldRegistryPlugin)
        .add_plugins(mesh.with_halo_periodicity(HaloPeriodicity::on(in_halo)))
        .add_plugins(IdealGasPlugin)
        .add_plugins(CfdStatePlugin::new(fluid));
    app.add_resource(Viscosity::Constant(MU));
    if !case.shape.moves() {
        app.add_plugins(GhostCellIbmPluginFor::<UniformMesh>::new());
    }
    add_body(&mut app, case);
    let sides = (0..3).fold(BoundaryRegistry::default(), |sides, a| {
        if case.periodic[a] { sides.with_axis(a, Periodic) } else { sides.with_axis(a, SlipWall) }
    });
    app.add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(sides))
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.2,
            fixed_dt: Some(dt),
            viscous,
        }));
    app.prepare();
    app
}

/// Each place a body can take: its name, centre and periodic axes.
fn places(layers: Range<usize>) -> Vec<(&'static str, Vec3, [bool; 3], bool)> {
    let z = 0.5 * layers.len() as f64 * DX;
    let (walls, x) = ([false; 3], [true, false, false]);
    let mut places = vec![
        ("free", [0.5, 0.5, z], walls, false),
        ("on the floor", [0.5, HALF, z], walls, false),
        ("half below the floor", [0.5, 0.0, z], walls, false),
        ("under the ceiling", [0.5, 1.0 - HALF, z], walls, false),
        ("in an edge", [HALF, HALF, z], walls, false),
        ("cut by an edge", [1.0, 0.0, z], walls, false),
        ("free, periodic", [0.5, 0.5, z], x, false),
        ("flush with a periodic boundary", [HALF, 0.5, z], x, false),
        ("flush, on the floor", [1.0 - HALF, HALF, z], x, false),
        ("across a periodic boundary", [2.0 * DX, 0.5, z], x, true),
        ("across, half below the floor", [0.0, 0.0, z], x, true),
        ("across, without its image", [2.0 * DX, 0.5, z], x, false),
        ("across a periodic edge", [0.0, 2.0 * DX, z], [true, true, false], true),
        ("free, periodic in z", [0.5, 0.5, z], [false, false, true], false),
    ];
    if layers.len() > 1 {
        places.extend([
            ("in a corner", [HALF; 3], walls, false),
            ("cut by a corner", [0.0, 1.0, 0.0], walls, false),
        ]);
    }
    places
}

fn cases() -> Vec<Case> {
    let shapes = [
        Shape::Box,
        Shape::MeshBox,
        Shape::Plane,
        Shape::Sphere,
        Shape::Cylinder,
        Shape::MeshCylinder,
        Shape::MovingCylinder,
        Shape::MovingSphere,
        Shape::MovingBox,
    ];
    let mut cases = Vec::new();
    for layers in [1, 8] {
        for (place, centre, periodic, images) in places(0..layers) {
            for shape in shapes {
                // A plane has no image: it already spans the domain.
                if shape == Shape::Plane && periodic[1] {
                    continue;
                }
                let images = images && shape != Shape::Plane;
                for flow in [Flow::Uniform, Flow::Linear, Flow::Hydrostatic, Flow::Shear] {
                    for wrap in [Wrap::Halo, Wrap::Plugin] {
                        // The halo wraps no axis with fewer cells than ghost layers.
                        let possible = match wrap {
                            Wrap::Halo => !periodic[2] || layers > 1,
                            Wrap::Plugin => periodic.contains(&true),
                        };
                        if possible {
                            cases.push(Case {
                                place,
                                shape,
                                flow,
                                centre,
                                layers,
                                periodic,
                                wrap,
                                images,
                            });
                        }
                    }
                }
            }
        }
    }
    cases
}

/// The largest difference between two forces, over `scale`; infinite if one is not a number.
fn error(force: Vec3, exact: Vec3, scale: f64) -> f64 {
    force.iter().zip(exact).fold(0.0, |worst: f64, (f, e)| {
        let d = (f - e).abs() / scale;
        if d.is_nan() { f64::INFINITY } else { worst.max(d) }
    })
}

/// The force on one face of a box for each of pressure and shear.
fn scales(case: Case) -> [f64; 2] {
    let area = 2.0 * HALF * case.extent()[2].min(2.0 * HALF);
    [P0 * area, MU * SHEAR_RATE * area]
}

#[test]
fn the_exact_force_on_a_box_is_the_one_from_its_corners() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for case in cases() {
        if case.shape == Shape::Box && case.periodic == [false; 3] {
            let worst = error(case.exact()[0], case.box_pressure(), scales(case)[0]);
            assert!(worst < 1.0e-12, "{case:?}: {:?} {:?}", case.exact()[0], case.box_pressure());
        }
    }
}

/// Collects the failed checks and prints every one on rank 0.
struct Verdicts<'a> {
    comm: &'a dyn CommBackend,
    failed: Vec<String>,
}

impl Verdicts<'_> {
    /// Checks that `worst` is within `band` on every rank.
    fn check(&mut self, worst: f64, band: f64, what: impl std::fmt::Display) {
        let worst = -self.comm.all_reduce_min_f64(-worst);
        let verdict = if worst <= band { "PASS" } else { "FAIL" };
        let line = format!("{verdict} error {worst:.1e}, {what}");
        if self.comm.rank() == 0 {
            println!("{line}");
        }
        if verdict == "FAIL" {
            self.failed.push(line);
        }
    }
}

fn name(case: Case) -> String {
    let Case { place, layers, shape, flow, wrap, .. } = case;
    format!("{place}, {layers} layers, {shape:?}, {flow:?}, {wrap:?}")
}

fn check_wall_force(case: Case, app: &App, verdicts: &mut Verdicts) {
    let force = app.get_resource_ref::<WallForce>().unwrap();
    let (exact, [pressure, shear]) = (case.exact(), scales(case));
    let worst =
        error(force.pressure, exact[0], pressure).max(error(force.viscous, exact[1], shear));
    let what = format!(
        "WallForce, {}: pressure {:.3?} exact {:.3?}, viscous x {:.5} exact {:.5}",
        name(case), force.pressure, exact[0], force.viscous[0], exact[1][0],
    );
    verdicts.check(worst, BAND, what);
}

fn check_marker_force(case: Case, app: &App, verdicts: &mut Verdicts) {
    let force = *app.get_resource_ref::<MarkerForce>().unwrap();
    let [pressure, shear] = scales(case);
    if case.lacks_image() {
        let refused = force.total().iter().all(|f| f.is_nan());
        let what = format!("MarkerForce, {}: not defined, {:.3?}", name(case), force.pressure);
        verdicts.check(if refused { 0.0 } else { 1.0 }, 0.0, what);
        return;
    }
    if case.flow == Flow::Uniform {
        let exact = case.exact_on_surface();
        let what =
            format!("MarkerForce, {}: {:.3?} surface {exact:.3?}", name(case), force.pressure);
        verdicts.check(error(force.pressure, exact, pressure), QUADRATURE, what);
    }
    // The boundary plugin does not set the ghosts where a periodic side meets a wall, and
    // the mirror in the box's lower edge reads them.
    let unset_ghosts = case.wrap == Wrap::Plugin
        && case.shape == Shape::MovingBox
        && case.centre[1] == HALF;
    if case.periodic == [true, false, false] && case.flow != Flow::Linear && !unset_ghosts {
        let mut inside = case;
        inside.centre[0] = 0.5;
        inside.images = false;
        let same = *run(inside).get_resource_ref::<MarkerForce>().unwrap();
        let worst = error(force.pressure, same.pressure, pressure)
            .max(error(force.viscous, same.viscous, shear));
        let what = format!(
            "MarkerForce, {}: {:.3?} inside {:.3?}, viscous x {:.5} inside {:.5}",
            name(case), force.pressure, same.pressure, force.viscous[0], same.viscous[0],
        );
        verdicts.check(worst, BAND, what);
    }
}

/// Moving everything along a periodic axis must not change the forces of a flow, whose
/// ghosts lag its cells by a stage.
fn check_shifted_flow(case: Case, verdicts: &mut Verdicts) {
    let forces = |shift: f64| {
        let app = run_flow(case, shift);
        let wall = *app.get_resource_ref::<WallForce>().unwrap();
        let marker = *app.get_resource_ref::<MarkerForce>().unwrap();
        [wall.pressure, wall.viscous, marker.pressure, marker.viscous]
    };
    let (inside, across) = (forces(0.0), forces(-0.5));
    let area = 2.0 * HALF * case.extent()[2].min(2.0 * HALF);
    let viscous = MU * 60.0 / DX * area;
    let worst = [P0 * area, viscous, P0 * area, viscous]
        .iter()
        .enumerate()
        .fold(0.0f64, |worst, (n, &scale)| worst.max(error(across[n], inside[n], scale)));
    let what = format!("flow, {}: across {across:.4?} inside {inside:.4?}", name(case));
    verdicts.check(worst, BAND, what);
}

#[test]
fn a_force_is_the_exact_force_of_the_fluid_on_every_rank() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut world = App::new();
    world.add_plugins(CommPlugin);
    let comm = world.get_resource_ref::<CommResource>().unwrap();
    let mut verdicts = Verdicts { comm: &*comm.0, failed: Vec::new() };
    for case in cases() {
        let app = run(case);
        check_wall_force(case, &app, &mut verdicts);
        if case.shape.has_markers() {
            check_marker_force(case, &app, &mut verdicts);
        }
    }
    for shape in [Shape::Cylinder, Shape::Sphere, Shape::MovingCylinder, Shape::MovingBox] {
        for wrap in [Wrap::Halo, Wrap::Plugin] {
            let case = Case {
                place: "from inside to across",
                shape,
                flow: Flow::Uniform,
                centre: [0.5, 0.5, 4.0 * DX],
                layers: 8,
                periodic: [true, false, false],
                wrap,
                images: true,
            };
            check_shifted_flow(case, &mut verdicts);
        }
    }
    let failed = verdicts.failed;
    drop(comm);
    grass_mpi::finalize_mpi();
    assert!(failed.is_empty(), "{} checks failed:\n{}", failed.len(), failed.join("\n"));
}
