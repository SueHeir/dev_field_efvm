//! The CFL systems stop every rank when any rank owns an unusable fluid cell, or
//! let every rank know when the driver asked to record it, with a fixed step too.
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
    IdealGasPlugin, IntegratorPlugin, OnUnusableState, SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask};
use grass_app::prelude::*;
use grass_mpi::CommResource;

fn good() -> ConsVar {
    IdealGas::air().prim_to_cons(&PrimVar::new(1.0, 50.0, 0.0, 0.0, 1.0e5, 0.0))
}

const FIXED: f64 = 1.0e-6;

#[derive(Clone, Copy, Debug)]
enum Path {
    Structured,
    Generic,
}

/// Builds a channel whose cell nearest `x = 0.53` holds `bad`.
fn build(path: Path, bad: ConsVar, solid: bool, fixed_dt: Option<f64>) -> App {
    build_where(path, bad, solid, fixed_dt, |x| (x[0] - 0.53).abs() < 0.03 && x[1] < 0.06)
}

/// Builds a channel whose cells for which `is_bad` holds have the state `bad`.
fn build_where(
    path: Path,
    bad: ConsVar,
    solid: bool,
    fixed_dt: Option<f64>,
    is_bad: impl Fn([f64; 3]) -> bool + Copy + Send + Sync + 'static,
) -> App {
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

/// What a run says about a region of bad cells: the panic message, then the record.
fn report(path: Path, fixed_dt: Option<f64>) -> (Option<String>, String) {
    let nan = ConsVar { rho_e: f64::NAN, ..good() };
    let region = |x: [f64; 3]| x[0] > 0.3 && x[1] > 0.07 && x[0] + x[1] < 0.8;
    let message = stops(&mut build_where(path, nan, false, fixed_dt, region));
    let mut app = build_where(path, nan, false, fixed_dt, region);
    record_unusable_states(&mut app);
    app.run();
    (message, format!("{:?}", unusable_state(&app)))
}

/// Of several bad cells, both kinds of step report the same one in the same words.
fn differences_between_fixed_and_variable_steps() -> Vec<String> {
    let mut failed = Vec::new();
    for path in [Path::Structured, Path::Generic] {
        let (variable, fixed) = (report(path, None), report(path, Some(FIXED)));
        assert!(variable.0.is_some());
        if variable != fixed {
            failed.push(format!("{path:?}: variable step {variable:?}, fixed step {fixed:?}"));
        }
    }
    failed
}

/// The step at which a run that goes bad after its first step records it.
fn found_at(path: Path, every: u64) -> Option<u64> {
    let mut app = build(path, good(), false, Some(FIXED));
    app.add_resource(SolverState {
        fixed_check_every: every,
        on_unusable: OnUnusableState::Record(None),
        ..SolverState::default()
    });
    app.run();
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        reg.expect_mut::<CfdState>("CfdState").u.fill(ConsVar { rho_e: f64::NAN, ..good() });
    }
    for _ in 0..8 {
        app.run();
    }
    unusable_state(&app).map(|s| s.step)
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
    let steps = [None, Some(FIXED)];
    for (path, fixed_dt) in [Path::Structured, Path::Generic].map(|p| steps.map(|s| (p, s))).concat() {
        let label = format!("{path:?}, fixed step {fixed_dt:?}");
        for (name, bad) in bad_states {
            let mut app = build(path, bad, false, fixed_dt);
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
        // The state of a solid cell is a mirror.
        let nan = ConsVar {
            rho_e: f64::NAN,
            ..g
        };
        let mut solid = build(path, nan, true, fixed_dt);
        if stops(&mut solid).is_some() {
            failed.push(format!("{label}: stopped on a solid cell"));
        } else {
            let dt = solid.get_resource_ref::<SolverState>().unwrap().dt;
            assert!(dt.is_finite() && dt > 0.0, "dt = {dt}");
        }
        // A recording app never panics, and every rank learns the same step.
        for (name, bad) in bad_states {
            let mut app = build(path, bad, false, fixed_dt);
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
            let now = app.get_resource_ref::<SolverState>().unwrap();
            let step = now.step;
            if fixed_dt.is_some_and(|dt| now.dt != dt) {
                failed.push(format!("{label}, {name}, recording: the step became {}", now.dt));
            }
            if knew != f64::from(comm.size()) || owned != 1.0 || step != 3 {
                failed.push(format!(
                    "{label}, {name}, recording: {knew} of {} ranks knew, {owned} own the \
                     cell, step {step}",
                    comm.size()
                ));
            }
        }
        let mut clean = build(path, g, false, fixed_dt);
        record_unusable_states(&mut clean);
        clean.run();
        assert!(unusable_state(&clean).is_none(), "{label}: recorded a good state");
    }
    for path in [Path::Structured, Path::Generic] {
        let found = [1, 4, 0].map(|every| found_at(path, every));
        if found != [Some(1), Some(4), None] {
            failed.push(format!("{path:?}: every 1, 4 and 0 steps found it at {found:?}"));
        }
    }
    failed.extend(differences_between_fixed_and_variable_steps());
    grass_mpi::finalize_mpi();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
