//! MUSCL conservation and rank-count agreement on a p4est forest whose
//! coarse/fine faces cross rank seams. There, the face states of a linear density are exact and
//! those of a step stay within the range of the neighbours.
//!
//! With `SEAM_FOREST_REF=<path>` set, one rank writes its final fields there and
//! a run on more ranks compares every cell with them
//! (`.github/scripts/rank-seam-tests.sh --forest`).

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

use field_core::{
    register_field_data, CartesianMesh, CommPlugin, FieldData, FieldRegistry, FieldRegistryPlugin,
    FvMesh, Vec3,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_riemann::RiemannFlux;
use field_efvm_solver::{
    add_muscl_systems, CfdCorePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin,
    PositivityClip, ReconstructVars, ReconstructionConfig, RiemannFluxResource, ShockAlignedDissipation,
    ShockAlignedDissipationPlugin, SlopeLimiter, SolverConfig,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
use grass_app::prelude::*;
use grass_mpi::CommResource;

const DRIFT_BAND: f64 = 1e-12;
const FIELD_BAND: f64 = 1e-11;
const STEPS: usize = 40;
const SCALE: [f64; 5] = [1.0, 400.0, 400.0, 400.0, 2.5e5];

type Fields = BTreeMap<[u64; 3], [f64; 5]>;

/// The forest of every case, in the box from `lo` to `hi`.
struct Forest {
    lo: Vec3,
    hi: Vec3,
}

impl Default for Forest {
    fn default() -> Self {
        Self { lo: [0.0; 3], hi: [1.0, 1.0, 0.25] }
    }
}

impl Plugin for Forest {
    fn build(&self, app: &mut App) {
        let Self { lo, hi } = *self;
        let mut grid = ForestGrid::new(ForestLayout {
            trees_x: 8,
            trees_y: 8,
            trees_z: 2,
            xmin: lo[0],
            xmax: hi[0],
            ymin: lo[1],
            ymax: hi[1],
            zmin: lo[2],
            zmax: hi[2],
            min_level: 0,
        })
        .expect("forest");
        // Every other tree is refined, so a partition must cut coarse/fine faces.
        grid.refine(1, |x, y, z, _| {
            let tree = |a: usize, x: f64, trees: f64| ((x - lo[a]) / (hi[a] - lo[a]) * trees) as i64;
            (tree(0, x, 8.0) + tree(1, y, 8.0) + tree(2, z, 2.0)) % 2 == 0
        });
        app.add_resource(ForestMesh::new(grid));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["mesh"]
    }
}

fn initial_state(x: Vec3) -> ConsVar {
    let r2 = (x[0] - 0.4).powi(2) + (x[1] - 0.45).powi(2) + (x[2] - 0.1).powi(2);
    let bump = (-r2 / 0.03).exp();
    let p = 1.0e5 * (1.0 + 0.8 * bump);
    let vel = [40.0 * x[1], -30.0 * x[0], 10.0 * x[0] * x[1]];
    IdealGas::air().prim_to_cons(&PrimVar::new(
        1.0 + 0.5 * bump,
        vel[0],
        vel[1],
        vel[2],
        p,
        0.0,
    ))
}

/// Hot gas at high pressure in a brick, which sends shocks along the grid.
fn blast(x: Vec3) -> ConsVar {
    let inside = (0.2..0.55).contains(&x[0]) && (0.3..0.7).contains(&x[1]) && x[2] < 0.13;
    let (rho, p) = if inside { (3.0, 2.0e6) } else { (0.5, 2.0e4) };
    IdealGas::air().prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, 0.0))
}

fn components(u: &ConsVar) -> [f64; 5] {
    [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e]
}

fn owned_fields(app: &App) -> Fields {
    let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    (0..mesh.n_cells_total())
        .filter(|&c| mesh.is_local_cell(c))
        .map(|c| {
            (
                mesh.cell_centroid(c).map(f64::to_bits),
                components(&state.u[c]),
            )
        })
        .collect()
}

fn mass_and_energy(app: &App) -> [f64; 2] {
    let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mut sum = [0.0; 2];
    for c in (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c)) {
        sum[0] += state.u[c].rho * mesh.cell_volume(c);
        sum[1] += state.u[c].rho_e * mesh.cell_volume(c);
    }
    sum.map(|s| comm.all_reduce_sum_f64(s))
}

/// With `damped`, a blast with the extra dissipation along strong shocks; else a smooth bump without it.
fn run(
    recon: Option<(SlopeLimiter, ReconstructionConfig)>,
    damped: bool,
) -> ([f64; 2], Fields, f64, i32, i32) {
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(Forest::default())
        .add_plugins(IdealGasPlugin);
    match recon {
        None => {
            app.add_plugins(FluxPlugin::<ForestMesh>::hllc());
        }
        Some((limiter, recon)) => {
            app.add_plugins(
                MusclPlugin::<ForestMesh>::hllc()
                    .with_limiter(limiter)
                    .with_reconstruction(recon),
            );
        }
    }
    let walls = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    app.add_plugins(BoundaryPlugin::<ForestMesh>::new(walls))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(CfdCorePlugin::<ForestMesh>::new(
            SolverConfig {
                cfl: 0.3,
                fixed_dt: Some(1.0e-5),
                viscous: false,
            },
            if damped { blast } else { initial_state },
        ));
    if damped {
        app.add_plugins(ShockAlignedDissipationPlugin::<ForestMesh>::default());
    }
    app.prepare();
    let before = mass_and_energy(&app);
    for _ in 0..3 * STEPS {
        app.run();
    }
    let after = mass_and_energy(&app);
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
    let crossing = comm.all_reduce_sum_f64(mesh.cross_rank_refinement_faces() as f64);
    let drift = [0, 1].map(|m| (after[m] - before[m]) / before[m]);
    if damped {
        let shock = app.get_resource_ref::<ShockAlignedDissipation>().unwrap();
        let mut most: f64 = 0.0;
        mesh.for_each_face(&mut |f| most = most.max(shock.weight(f.owner, f.other, f.area_normal)));
        assert!(-comm.all_reduce_min_f64(-most) > 0.5, "nothing was damped");
    }
    (
        drift,
        owned_fields(&app),
        crossing,
        comm.rank(),
        comm.size(),
    )
}

fn write_reference(path: &str, fields: &Fields) {
    let words = fields
        .iter()
        .flat_map(|(k, v)| k.iter().copied().chain(v.map(f64::to_bits)));
    std::fs::write(path, words.flat_map(u64::to_le_bytes).collect::<Vec<u8>>()).expect("write");
}

fn read_reference(path: &str) -> Fields {
    let bytes = std::fs::read(path).expect("run one rank first to write SEAM_FOREST_REF");
    let words: Vec<u64> = bytes
        .as_chunks::<8>()
        .0
        .iter()
        .map(|b| u64::from_le_bytes(*b))
        .collect();
    words
        .as_chunks::<8>()
        .0
        .iter()
        .map(|&[x, y, z, u @ ..]| ([x, y, z], u.map(f64::from_bits)))
        .collect()
}

/// Keeps the states of each face in the order of `for_each_face`.
#[derive(Default)]
struct Recorder(Mutex<Vec<(ConsVar, ConsVar)>>);

impl RiemannFlux for Recorder {
    fn flux(&self, _: &ConsVar, _: &ConsVar, _: &dyn Eos, _: usize) -> ConsVar {
        unreachable!("the face loop passes a normal")
    }
    fn flux_normal(&self, left: &ConsVar, right: &ConsVar, _: &dyn Eos, _: Vec3) -> ConsVar {
        self.0.lock().unwrap().push((*left, *right));
        ConsVar::ZERO
    }
}

struct GasState;

impl Plugin for GasState {
    fn build(&self, app: &mut App) {
        register_field_data!(app, CfdState::default());
    }
    fn provides(&self) -> Vec<&str> {
        vec!["field_efvm_state"]
    }
}

/// Evaluate every face once for the density `rho(centre)` of a gas at rest.
fn faces_of(
    forest: Forest,
    limiter: SlopeLimiter,
    recon: ReconstructionConfig,
    rho: impl Fn(Vec3) -> f64,
) -> (App, Vec<(ConsVar, ConsVar)>) {
    let recorder = Arc::new(Recorder::default());
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(forest)
        .add_plugins(GasState)
        .add_plugins(IdealGasPlugin);
    app.add_resource(RiemannFluxResource(recorder.clone()));
    app.add_resource(limiter);
    add_muscl_systems::<ForestMesh>(&mut app, recon);
    app.prepare();
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        state.resize(mesh.n_cells_total());
        for (c, u) in state.u.iter_mut().enumerate() {
            *u = ConsVar::new(rho(mesh.cell_centroid(c)), 0.0, 0.0, 0.0, 2.5);
        }
    }
    app.run();
    let states = std::mem::take(&mut *recorder.0.lock().unwrap());
    (app, states)
}

/// Largest error of a linear density at the faces between two cells, seen from both, relative to
/// its change over one coarse cell.
fn linear_error(forest: Forest, recon: ReconstructionConfig) -> f64 {
    let (lo, width) = (forest.lo, [8.0, 8.0, 2.0]);
    let width: Vec3 = std::array::from_fn(|a| (forest.hi[a] - lo[a]) / width[a]);
    let rho = move |x: Vec3| {
        let change = [0.1, 0.07, -0.04];
        2.0 + (0..3).map(|a| change[a] * ((x[a] - lo[a]) / width[a])).sum::<f64>()
    };
    let (app, states) = faces_of(forest, SlopeLimiter::MonotonizedCentral, recon, rho);
    let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
    let (mut at, mut worst) = (0, 0.0f64);
    mesh.for_each_face(&mut |f| {
        let (left, right) = states[at];
        at += 1;
        if f.patch.is_some() {
            return;
        }
        // The mesh gives the far side of a finer cell on another rank as the face.
        let axis = (0..3).find(|&a| f.area_normal[a] != 0.0).unwrap();
        let mut x = f.centroid;
        x[axis] = mesh.cell_centroid(f.owner)[axis]
            + 0.5 * f.area_normal[axis].signum() * mesh.cell_size_at(f.owner)[axis];
        for u in [left, right] {
            worst = worst.max((u.rho - rho(x)).abs());
        }
    });
    assert_eq!(at, states.len());
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    -comm.all_reduce_min_f64(-worst)
}

/// How far the density of a step leaves the range of a cell and its face neighbours at the faces of
/// that cell, for steps in one, two and three directions.
fn step_excess(limiter: SlopeLimiter, recon: ReconstructionConfig) -> f64 {
    let mut worst = 0.0f64;
    for normal in [[1.0, 0.0, 0.0], [0.8, 0.6, 0.0], [0.7, 0.55, -0.45]] {
        for shift in 0..6 {
            let rho = |x: Vec3| {
                let along: f64 = (0..3).map(|a| normal[a] * x[a]).sum();
                if along < 0.35 + 0.027 * shift as f64 { 1.0 } else { 2.0 }
            };
            let (app, states) = faces_of(Forest::default(), limiter, recon, rho);
            let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
            let mut at = 0;
            mesh.for_each_face(&mut |f| {
                for (c, u) in [(f.owner, states[at].0), (f.other, states[at].1)] {
                    if f.patch.is_none() && mesh.is_local_cell(c) {
                        let around = (0..6).flat_map(|d| mesh.axis_neighbors(c, d / 2, d % 2 == 1));
                        let range = around.chain([&c]).map(|&n| rho(mesh.cell_centroid(n)));
                        let (low, high) = range.fold((f64::INFINITY, 0.0), |(a, b), v| {
                            (f64::min(a, v), f64::max(b, v))
                        });
                        worst = worst.max(u.rho - high).max(low - u.rho);
                    }
                }
                at += 1;
            });
        }
    }
    let app = faces_of(Forest::default(), limiter, recon, |_| 1.0).0;
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    -comm.all_reduce_min_f64(-worst)
}

/// The cases of [`step_excess`] that leave the range.
fn check_steps() -> Vec<String> {
    let mut failed = Vec::new();
    for limiter in [SlopeLimiter::Minmod, SlopeLimiter::MonotonizedCentral] {
        for recon in [
            ReconstructionConfig::unlimited(),
            ReconstructionConfig { vars: ReconstructVars::Primitive, ..Default::default() },
            ReconstructionConfig { vars: ReconstructVars::Characteristic, ..Default::default() },
        ] {
            let excess = step_excess(limiter, recon);
            let line = format!("step {limiter:?} {}: excess {excess:.1e}", recon.label());
            println!("{} {line}", if excess < 1e-14 { "PASS" } else { "FAIL" });
            if excess >= 1e-14 || excess.is_nan() {
                failed.push(line);
            }
        }
    }
    failed
}

/// The cases of [`linear_error`] above their band.
fn check_linear() -> Vec<String> {
    let mut failed = Vec::new();
    let far = [1000.0, -1000.0, 1000.1];
    let boxes = [
        ("unit", [0.0; 3], [1.0, 1.0, 0.25], 1e-13),
        ("unequal_widths", [0.0; 3], [1.0, 0.6, 0.4], 1e-13),
        // Coordinates are rounded to 1e-13 of a 2.5e-4 cell.
        ("0.5mm_at_1000m", far, [4e-3, 4e-3, 1e-3], 1e-9),
        ("unequal_at_1000m", far, [4e-3, 2.3e-3, 1.7e-3], 1e-9),
    ];
    for (name, lo, size, band) in boxes {
        for recon in [
            ReconstructionConfig::unlimited(),
            ReconstructionConfig::default(),
            ReconstructionConfig { vars: ReconstructVars::Primitive, ..Default::default() },
            ReconstructionConfig { vars: ReconstructVars::Characteristic, ..Default::default() },
        ] {
            let hi = std::array::from_fn(|a| lo[a] + size[a]);
            let error = linear_error(Forest { lo, hi }, recon);
            let line = format!("linear {name} {}: error {error:.1e}", recon.label());
            println!("{} {line}", if error < band { "PASS" } else { "FAIL" });
            if error >= band || error.is_nan() {
                failed.push(line);
            }
        }
    }
    failed
}

#[test]
fn muscl_conserves_and_matches_one_rank_across_forest_seams() {
    let mc = SlopeLimiter::MonotonizedCentral;
    let clipped = ReconstructionConfig {
        vars: ReconstructVars::Primitive,
        clip: PositivityClip::with_floors(0.97, 0.97),
    };
    let cases = [
        ("first_order", None, false),
        ("first_order_shock", None, true),
        (
            "muscl_minmod",
            Some((SlopeLimiter::Minmod, ReconstructionConfig::unlimited())),
            false,
        ),
        ("muscl_mc", Some((mc, ReconstructionConfig::unlimited())), false),
        ("muscl_mc_primitive_clipped", Some((mc, clipped)), false),
        ("muscl_minmod_shock", Some((SlopeLimiter::Minmod, ReconstructionConfig::default())), true),
    ];
    let reference = std::env::var("SEAM_FOREST_REF").ok();
    let mut failed = check_linear();
    failed.extend(check_steps());
    for (name, recon, damped) in cases {
        let (drift, fields, crossing, rank, size) = run(recon, damped);
        let mut worst = 0.0f64;
        if let Some(path) = reference.as_ref().map(|p| format!("{p}.{name}")) {
            if size == 1 {
                write_reference(&path, &fields);
            } else {
                let one_rank = read_reference(&path);
                for (key, u) in &fields {
                    for m in 0..5 {
                        let d = (u[m] - one_rank[key][m]).abs() / SCALE[m];
                        worst = if d.is_nan() {
                            f64::INFINITY
                        } else {
                            worst.max(d)
                        };
                    }
                }
            }
        }
        let ok = drift.iter().all(|d| d.abs() <= DRIFT_BAND)
            && worst <= FIELD_BAND
            && (size == 1 || crossing > 0.0);
        let line = format!(
            "ranks={size} rank={rank} {name}: mass={:.1e} energy={:.1e} field={worst:.1e} \
             crossing_faces={crossing}",
            drift[0], drift[1],
        );
        println!("{} {line}", if ok { "PASS" } else { "FAIL" });
        if !ok {
            failed.push(line);
        }
    }
    grass_mpi::finalize_mpi();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
