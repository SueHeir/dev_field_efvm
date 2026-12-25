//! The CFL systems stop every rank when any rank owns an unusable fluid cell, or
//! let every rank know when the driver asked to record it.
//!
//! `.github/scripts/rank-seam-tests.sh` also runs this under `mpirun` on 2 and 4
//! ranks, where only one rank owns the bad cell.

use std::panic::{catch_unwind, AssertUnwindSafe};

use field_core::{
    register_field_data, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{
    record_unusable_states, unusable_state, CfdCorePlugin, CfdStatePlugin, FluxPlugin,
    IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{ConsVar, PrimVar, SolidMask};
use grass_app::prelude::*;
use grass_mpi::CommResource;

fn good() -> ConsVar {
    IdealGas::air().prim_to_cons(&PrimVar::new(1.0, 50.0, 0.0, 0.0, 1.0e5, 0.0))
}

#[derive(Clone, Copy, PartialEq)]
enum Path {
    Structured,
    Generic,
}

/// Builds a channel whose cell nearest `x = 0.53` holds `bad`.
fn build(path: Path, bad: ConsVar, solid: bool, fixed_dt: Option<f64>) -> App {
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(UniformMeshConfig {
            nx: 16,
            ny: 4,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 0.25, 0.0625],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(
            BoundaryRegistry::default(),
        ))
        .add_plugins(IntegratorPlugin::euler());
    let is_bad = |x: [f64; 3]| (x[0] - 0.53).abs() < 0.03 && x[1] < 0.06;
    let init = move |x: [f64; 3]| if is_bad(x) { bad } else { good() };
    let config = SolverConfig {
        cfl: 0.4,
        fixed_dt,
        viscous: false,
    };
    match path {
        Path::Structured => {
            app.add_plugins(CfdStatePlugin::new(init))
                .add_plugins(SolverPlugin::<UniformMesh>::new(config));
        }
        Path::Generic => {
            app.add_plugins(CfdCorePlugin::<UniformMesh>::new(config, init));
        }
    }
    register_field_data!(app, SolidMask::default());
    app.prepare();
    if solid {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut mask = reg.expect_mut::<SolidMask>("SolidMask");
        for (c, solid) in mask.solid.iter_mut().enumerate() {
            *solid = is_bad(mesh.cell_centroid(c));
        }
    }
    app
}

/// Runs one step; returns the panic message on this rank, if it stopped.
fn stops(app: &mut App) -> Option<String> {
    catch_unwind(AssertUnwindSafe(|| {
        app.run();
    }))
    .err()
    .map(|e| e.downcast_ref::<String>().cloned().unwrap_or_default())
}

#[test]
fn an_unusable_fluid_cell_stops_every_rank() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let g = good();
    let bad_states = [
        (
            "NaN energy",
            ConsVar {
                rho_e: f64::NAN,
                ..g
            },
        ),
        (
            "infinite energy",
            ConsVar {
                rho_e: f64::INFINITY,
                ..g
            },
        ),
        ("NaN density", ConsVar { rho: f64::NAN, ..g }),
        ("negative density", ConsVar { rho: -1.0, ..g }),
        ("zero density", ConsVar { rho: 0.0, ..g }),
        ("negative pressure", ConsVar { rho_e: 1.0, ..g }),
        (
            "NaN everywhere",
            ConsVar::new(f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN),
        ),
    ];
    let mut failed = Vec::new();
    for path in [Path::Structured, Path::Generic] {
        let label = if path == Path::Structured {
            "structured"
        } else {
            "generic"
        };
        for (name, bad) in bad_states {
            let mut app = build(path, bad, false, None);
            let message = stops(&mut app);
            let comm = app.get_resource_ref::<CommResource>().unwrap();
            let named = comm.all_reduce_sum_f64(f64::from(u8::from(
                message.as_ref().is_some_and(|m| m.contains("x = [0.53")),
            )));
            let stopped = comm.all_reduce_sum_f64(f64::from(u8::from(message.is_some())));
            if stopped != f64::from(comm.size()) || named != 1.0 {
                failed.push(format!(
                    "{label}, {name}: {stopped} of {} ranks stopped, {named} named the cell",
                    comm.size()
                ));
            }
        }
        // The state of a solid cell is a mirror, and a fixed step needs no wave speed.
        let nan = ConsVar {
            rho_e: f64::NAN,
            ..g
        };
        let mut solid = build(path, nan, true, None);
        if stops(&mut solid).is_some() {
            failed.push(format!("{label}: stopped on a solid cell"));
        } else {
            let dt = solid.get_resource_ref::<SolverState>().unwrap().dt;
            assert!(dt.is_finite() && dt > 0.0, "dt = {dt}");
        }
        if stops(&mut build(path, nan, false, Some(1.0e-6))).is_some() {
            failed.push(format!("{label}: stopped under fixed_dt"));
        }
        // A recording app never panics, and every rank learns the same step.
        for (name, bad) in bad_states {
            let mut app = build(path, bad, false, None);
            record_unusable_states(&mut app);
            assert!(unusable_state(&app).is_none());
            for _ in 0..3 {
                if let Some(message) = stops(&mut app) {
                    failed.push(format!("{label}, {name}, recording: {message}"));
                }
            }
            let comm = app.get_resource_ref::<CommResource>().unwrap();
            let sum = |b: bool| comm.all_reduce_sum_f64(f64::from(u8::from(b)));
            let first = unusable_state(&app);
            let knew = sum(first.is_some_and(|f| f.step == 0 && f.time == 0.0));
            let owned = sum(first
                .and_then(|f| f.cell)
                .is_some_and(|(x, _)| (x[0] - 0.53).abs() < 0.03));
            let step = app.get_resource_ref::<SolverState>().unwrap().step;
            if knew != f64::from(comm.size()) || owned != 1.0 || step != 3 {
                failed.push(format!(
                    "{label}, {name}, recording: {knew} of {} ranks knew, {owned} own the \
                     cell, step {step}",
                    comm.size()
                ));
            }
        }
        let mut clean = build(path, g, false, None);
        record_unusable_states(&mut clean);
        clean.run();
        assert!(unusable_state(&clean).is_none(), "{label}: recorded a good state");
    }
    grass_mpi::finalize_mpi();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
