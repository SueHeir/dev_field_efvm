//! A run that records an unusable state counts as diverged, even if the cell recovers.
//!
//! `.github/scripts/rank-seam-tests.sh` also runs this under `mpirun` on 2 and 4
//! ranks, where only one rank owns the bad cell.

use field_core::{
    CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, UniformMesh, UniformMeshConfig,
    UniformMeshPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{
    record_unusable_states, unusable_state, CfdStatePlugin, FluxPlugin, IdealGasPlugin,
    IntegratorPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use field_efvm_steady::{
    steady_diverged, steady_reached, LocalTimeSteppingPlugin, ResidualMonitorPlugin,
    SteadyCriterion, SteadyState, SteadyStopPlugin,
};
use grass_app::prelude::*;
use grass_mpi::CommResource;

const STEPS: u64 = 1500;

fn good() -> ConsVar {
    IdealGas::air().prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 1.0e5, 0.0))
}

fn in_bad_cell(x: [f64; 3]) -> bool {
    (x[0] - 0.53).abs() < 0.03 && (x[1] - 0.28).abs() < 0.03
}

fn build(flux: FluxPlugin<UniformMesh>, local_steps: bool) -> App {
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(UniformMeshConfig {
            nx: 16,
            ny: 8,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 0.5, 0.0625],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(CfdStatePlugin::new(|_| good()))
        .add_plugins(flux)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(BoundaryRegistry::default()))
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: None,
            viscous: false,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::every_step())
        .add_plugins(SteadyStopPlugin::new(SteadyCriterion {
            rel_tol: 1.0e-3,
            ..Default::default()
        }));
    if local_steps {
        app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::enabled());
    }
    record_unusable_states(&mut app);
    app.prepare();
    app
}

/// Removes all pressure from one cell at rest, which the next steps restore.
fn empty_one_cell(app: &App) {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    for c in 0..mesh.n_cells_total() {
        if mesh.is_local_cell(c) && in_bad_cell(mesh.cell_centroid(c)) {
            state.u[c] = ConsVar { rho_e: 0.0, ..good() };
        }
    }
}

#[test]
fn a_recovered_zero_pressure_cell_still_counts_as_diverged() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut failed = Vec::new();
    for (name, flux) in [
        ("hllc", FluxPlugin::<UniformMesh>::hllc as fn() -> _),
        ("rusanov", FluxPlugin::<UniformMesh>::rusanov),
    ] {
        for local_steps in [false, true] {
            for bad_step in [0, 5] {
                let mut app = build(flux(), local_steps);
                let mut wrong_steps = 0;
                for step in 0..STEPS {
                    if step == bad_step {
                        empty_one_cell(&app);
                    }
                    app.run();
                    let recorded = unusable_state(&app).is_some();
                    let wrong = recorded && (steady_reached(&app) || !steady_diverged(&app));
                    wrong_steps += u32::from(wrong);
                }
                let steady = *app.get_resource_ref::<SteadyState>().unwrap();
                let comm = app.get_resource_ref::<CommResource>().unwrap();
                let recorded = unusable_state(&app).is_some_and(|s| s.step == bad_step);
                let ok = recorded && wrong_steps == 0 && steady.at_step.is_none();
                let agreed = comm.all_reduce_sum_f64(f64::from(u8::from(ok)));
                if agreed != f64::from(comm.size()) {
                    failed.push(format!(
                        "{name}, local steps {local_steps}, bad at {bad_step}: recorded \
                         {recorded}, {wrong_steps} wrong verdicts, {steady:?}"
                    ));
                }
            }
        }
    }
    grass_mpi::finalize_mpi();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
