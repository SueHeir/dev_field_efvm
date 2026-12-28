//! MUSCL conservation and rank-count agreement on a p4est forest whose
//! coarse/fine faces cross rank seams.
//!
//! With `SEAM_FOREST_REF=<path>` set, one rank writes its final fields there and
//! a run on more ranks compares every cell with them
//! (`.github/scripts/rank-seam-tests.sh --forest`).

use std::collections::BTreeMap;

use field_core::{CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, Vec3};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{
    CfdCorePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, PositivityClip,
    ReconstructVars, ReconstructionConfig, SlopeLimiter, SolverConfig,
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

struct Forest;

impl Plugin for Forest {
    fn build(&self, app: &mut App) {
        let mut grid = ForestGrid::new(ForestLayout {
            trees_x: 8,
            trees_y: 8,
            trees_z: 2,
            xmin: 0.0,
            xmax: 1.0,
            ymin: 0.0,
            ymax: 1.0,
            zmin: 0.0,
            zmax: 0.25,
            min_level: 0,
        })
        .expect("forest");
        // Every other tree is refined, so a partition must cut coarse/fine faces.
        grid.refine(1, |x, y, z, _| {
            [x, y, z].iter().map(|c| (c * 8.0) as i64).sum::<i64>() % 2 == 0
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

fn run(recon: Option<(SlopeLimiter, ReconstructionConfig)>) -> ([f64; 2], Fields, f64, i32, i32) {
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(Forest)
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
            initial_state,
        ));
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

#[test]
fn muscl_conserves_and_matches_one_rank_across_forest_seams() {
    let mc = SlopeLimiter::MonotonizedCentral;
    let clipped = ReconstructionConfig {
        vars: ReconstructVars::Primitive,
        clip: PositivityClip::with_floors(0.97, 0.97),
    };
    let cases = [
        ("first_order", None),
        (
            "muscl_minmod",
            Some((SlopeLimiter::Minmod, ReconstructionConfig::unlimited())),
        ),
        ("muscl_mc", Some((mc, ReconstructionConfig::unlimited()))),
        ("muscl_mc_primitive_clipped", Some((mc, clipped))),
    ];
    let reference = std::env::var("SEAM_FOREST_REF").ok();
    let mut failed = Vec::new();
    for (name, recon) in cases {
        let (drift, fields, crossing, rank, size) = run(recon);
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
