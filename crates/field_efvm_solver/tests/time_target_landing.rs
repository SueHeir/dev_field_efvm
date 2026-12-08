//! **Exact-time landing, end to end.** `TimeTarget`'s unit tests in
//! `src/time_target.rs` exercise the clamp as arithmetic; these drive a *real*
//! `App` — real CFL system, real RK3 integrator, real boundary conditions — and
//! assert the three properties the clamp exists to provide:
//!
//! 1. a run started from a deliberately awkward CFL number lands on `t_end` to
//!    round-off, where the same run without the clamp overshoots by ~one `dt`;
//! 2. every requested snapshot time is landed on, in order, and
//!    `SnapshotPlugin` records it there;
//! 3. a `SolverConfig::fixed_dt` override that divides neither interval still
//!    lands exactly — the clamp truncates the override rather than being
//!    bypassed by it.
//!
//! Property (1) is the correctness claim. The *overshoot control* in
//! `an_awkward_cfl_lands_on_t_end_where_the_old_loop_overshot` is the part worth
//! reading: it reproduces the loop every transient case in this repository used
//! to run, on the same mesh and the same data, and measures how far past `t_end`
//! it stops. Because the overshoot is bounded by the CFL `dt`, and `dt` shrinks
//! with the mesh, that number is different on every rung of a refinement
//! ladder — which is the systematic error the clamp removes.

use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use field_efvm_eos::{Eos, EosResource, IdealGas};
use field_efvm_output::{SnapshotLog, SnapshotPlugin};
use field_efvm_solver::{
    advance_to_time_target, substeps_per_step, time_target_reached, CfdStatePlugin, FluxPlugin,
    IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState, TimeTarget,
    TimeTargetPlugin,
};
use field_efvm_state::{CfdState, PrimVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, StructuredMesh, UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use std::sync::Arc;

/// A deliberately awkward CFL number. Nothing about 0.3713... divides the final
/// time or any snapshot time, so every landing step must be a genuinely
/// truncated one; a clamp that only worked for "nice" numbers would show up here.
const AWKWARD_CFL: f64 = 0.37131596254;

/// And a deliberately awkward final time: not a round number, not a multiple of
/// any plausible `dt`.
const T_END: f64 = 4.1739e-4;

/// Sod-like data, so the CFL `dt` varies over the run (the wave structure changes
/// the maximum signal speed) rather than being effectively constant. A clamp that
/// assumed a fixed `dt` would pass on a quiescent field and fail here.
fn sod_ic(gas: IdealGas) -> impl Fn(Vec3) -> field_efvm_state::ConsVar + Send + Sync + Copy {
    move |x: Vec3| {
        let (rho, p) = if x[0] < 0.5 {
            (1.0, 100_000.0)
        } else {
            (0.125, 10_000.0)
        };
        gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, p / (rho * gas.r_gas)))
    }
}

/// A thin 1-D tube of `n` cells: the mesh every Sod-like gate in this repo uses.
fn tube(n: usize) -> UniformMeshConfig {
    UniformMeshConfig {
        nx: n,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 0.01, 0.01],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    }
}

/// Assemble the tube. `target` is `None` for the control run, which gets no
/// `TimeTarget` at all and so is byte-for-byte the pre-clamp app.
fn build(n: usize, cfl: f64, fixed_dt: Option<f64>, target: Option<TimeTargetPlugin>) -> App {
    let gas = IdealGas::air();
    let bcs = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: tube(n) })
        .add_plugins(CfdStatePlugin::new(sod_ic(gas)))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt,
            viscous: false,
        }));
    if let Some(t) = target {
        app.add_plugins(t);
    }
    app.add_resource(gas);
    app.add_resource(EosResource(Arc::new(gas)));
    app
}

fn now(app: &App) -> f64 {
    app.get_resource_ref::<SolverState>()
        .expect("SolverState")
        .time
}

/// The loop this harvest replaced, verbatim in shape: test the clock, then take a
/// whole step. Returns `(t_final, steps, last_dt)`.
fn run_the_old_overshooting_loop(app: &mut App, t_final: f64, n_sub: usize) -> (f64, u64, f64) {
    let mut steps = 0u64;
    loop {
        if now(app) >= t_final {
            break;
        }
        for _ in 0..n_sub {
            app.run();
        }
        steps += 1;
    }
    let dt = app
        .get_resource_ref::<SolverState>()
        .expect("SolverState")
        .dt;
    (now(app), steps, dt)
}

#[test]
fn an_awkward_cfl_lands_on_t_end_where_the_old_loop_overshot() {
    // MPI_THREAD_SINGLE: every test here builds a real `App` through `build`,
    // hence FieldDefaultPlugins -> CommPlugin -> MpiCommBackend, and `cfl_system`
    // then calls MPI_Allreduce. See cfd_test_harness and ci/assert-mpi-gate.py.
    let _mpi = cfd_test_harness::serialize_mpi();
    let tol = TimeTarget::default_tol(T_END);

    // --- new: with the clamp -------------------------------------------------
    let mut app = build(120, AWKWARD_CFL, None, Some(TimeTargetPlugin::new(T_END)));
    app.prepare();
    let steps = advance_to_time_target(&mut app);
    let t_new = now(&app);
    assert!(
        (t_new - T_END).abs() <= tol,
        "clamped run landed at {t_new:.17e}, off T_END = {T_END:.17e} by {:.3e} > {tol:.3e} \
         after {steps} steps",
        t_new - T_END,
    );
    assert!(
        time_target_reached(&app),
        "the driver's own completion test disagrees with the clock"
    );

    // --- control: the same app, the same data, the old loop ------------------
    let mut ctl = build(120, AWKWARD_CFL, None, None);
    ctl.prepare();
    let n_sub = 3; // RK3; the control cannot ask `substeps_per_step`, it has no TimeTarget
    let (t_old, steps_old, dt_old) = run_the_old_overshooting_loop(&mut ctl, T_END, n_sub);
    let overshoot = t_old - T_END;
    eprintln!(
        "N=120 cfl={AWKWARD_CFL}: clamped t = {t_new:.17e} ({steps} steps); \
         old loop t = {t_old:.17e} ({steps_old} steps), overshoot {overshoot:.6e} \
         = {:.1}% of the final dt {dt_old:.6e}",
        100.0 * overshoot / dt_old,
    );
    // The control must actually exhibit the defect, or this test proves nothing.
    assert!(
        overshoot > 100.0 * tol,
        "the control did not overshoot ({overshoot:.3e}) — the comparison is vacuous",
    );
    assert!(
        overshoot < dt_old * (1.0 + 1e-9),
        "overshoot {overshoot:.3e} exceeds one dt {dt_old:.3e}; the control is not the loop \
         this harvest replaced",
    );

    // --- and the overshoot is resolution-dependent, which is the whole point --
    // Two rungs of a ladder stop at two different physical times under the old
    // loop, and at the same time under the clamp.
    let mut fine = build(240, AWKWARD_CFL, None, None);
    fine.prepare();
    let (t_old_fine, _, dt_fine) = run_the_old_overshooting_loop(&mut fine, T_END, n_sub);
    let mut fine_new = build(240, AWKWARD_CFL, None, Some(TimeTargetPlugin::new(T_END)));
    fine_new.prepare();
    advance_to_time_target(&mut fine_new);
    let t_new_fine = now(&fine_new);
    eprintln!(
        "ladder N=120 vs 240 — old: {t_old:.17e} vs {t_old_fine:.17e} \
         (spread {:.3e}); new: {t_new:.17e} vs {t_new_fine:.17e} (spread {:.3e})",
        (t_old - t_old_fine).abs(),
        (t_new - t_new_fine).abs(),
    );
    assert!(
        (t_old - t_old_fine).abs() > 10.0 * tol,
        "the two rungs stopped at the same time under the OLD loop, so there was no \
         resolution-dependent offset to remove — check the control",
    );
    assert!(
        (t_new - t_new_fine).abs() <= 2.0 * tol,
        "the two rungs did NOT land on the same time under the clamp: {:.3e} apart",
        (t_new - t_new_fine).abs(),
    );
    assert!(
        dt_fine < dt_old,
        "the finer grid should take a smaller dt ({dt_fine:e} vs {dt_old:e})"
    );
}

#[test]
fn snapshots_land_on_every_requested_time_in_order() {
    // MPI_THREAD_SINGLE: every test here builds a real `App` through `build`,
    // hence FieldDefaultPlugins -> CommPlugin -> MpiCommBackend, and `cfl_system`
    // then calls MPI_Allreduce. See cfd_test_harness and ci/assert-mpi-gate.py.
    let _mpi = cfd_test_harness::serialize_mpi();
    // Three requested times, none of them a round fraction of T_END, given
    // deliberately OUT of order and with two values the resource must drop
    // (0.0 is not inside (0, t_end); T_END itself is the final landing, not a
    // snapshot) — so this also pins the filtering down end to end.
    let want = [2.9e-4, 7.3e-5, 1.81e-4];
    let mut sorted = want;
    sorted.sort_by(f64::total_cmp);

    let mut app = build(
        120,
        AWKWARD_CFL,
        None,
        Some(TimeTargetPlugin::new(T_END).with_snapshots([want[0], want[1], want[2], 0.0, T_END])),
    );
    app.add_plugins(SnapshotPlugin::<UniformMesh>::density());
    app.prepare();

    let tol = TimeTarget::default_tol(T_END);
    assert_eq!(
        app.get_resource_ref::<TimeTarget>()
            .unwrap()
            .snapshot_times(),
        &sorted[..],
        "the TimeTarget did not sort/filter the requested times",
    );

    let steps = advance_to_time_target(&mut app);
    let t_final = now(&app);
    assert!(
        (t_final - T_END).abs() <= tol,
        "final landing missed: {t_final:.17e}"
    );

    let n_cells = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let [ni, nj, nk] = mesh.dims();
        ni * nj * nk
    };
    let log = app.get_resource_ref::<SnapshotLog>().expect("SnapshotLog");
    assert_eq!(
        log.taken.len(),
        3,
        "expected one snapshot per requested time"
    );
    for (s, &t_req) in log.taken.iter().zip(&sorted) {
        eprintln!(
            "snapshot requested {:.17e}  actual {:.17e}  err {:.3e}  step {}  cells {}",
            s.t_requested,
            s.t_actual,
            s.t_actual - s.t_requested,
            s.step,
            s.values.len()
        );
        assert_eq!(
            s.t_requested, t_req,
            "snapshots out of order or a time was skipped"
        );
        assert!(
            (s.t_actual - s.t_requested).abs() <= tol,
            "snapshot for t = {t_req:.17e} was taken at {:.17e}, off by {:.3e} > {tol:.3e}",
            s.t_actual,
            s.t_actual - s.t_requested,
        );
        assert_eq!(
            s.values.len(),
            n_cells,
            "snapshot is not one value per interior cell"
        );
        assert!(
            s.values.iter().all(|v| v.is_finite() && *v > 0.0),
            "snapshot density non-physical"
        );
    }
    assert!(
        log.worst_landing_error() <= tol,
        "worst landing error {:.3e}",
        log.worst_landing_error()
    );
    // Snapshots are strictly inside the run, and the steps are monotone.
    assert!(log.taken[0].step > 0 && log.taken.last().unwrap().step < steps);
    assert!(log.taken.windows(2).all(|w| w[0].step <= w[1].step));

    // Density at successive snapshot times must differ — otherwise the plugin
    // could be logging the initial condition three times and still pass above.
    assert_ne!(log.taken[0].values, log.taken[1].values);
    assert_ne!(log.taken[1].values, log.taken[2].values);
}

#[test]
fn a_fixed_dt_override_still_lands_exactly() {
    // MPI_THREAD_SINGLE: every test here builds a real `App` through `build`,
    // hence FieldDefaultPlugins -> CommPlugin -> MpiCommBackend, and `cfl_system`
    // then calls MPI_Allreduce. See cfd_test_harness and ci/assert-mpi-gate.py.
    let _mpi = cfd_test_harness::serialize_mpi();
    // A fixed dt chosen so that T_END / dt is nowhere near an integer: 4.1739e-4
    // / 1.7e-6 = 245.52..., so the final step MUST be truncated. `fixed_dt` is
    // applied by the solver's own config path; the clamp has to truncate the
    // override, not be overridden by it.
    const DT: f64 = 1.7e-6;
    let n_whole = (T_END / DT).floor();
    assert!(
        (T_END / DT - n_whole) > 0.1,
        "pick a dt that does not nearly divide T_END"
    );

    let mut app = build(80, 0.4, Some(DT), Some(TimeTargetPlugin::new(T_END)));
    app.prepare();
    assert_eq!(
        substeps_per_step(&app),
        3,
        "RK3 should report three substeps"
    );

    let steps = advance_to_time_target(&mut app);
    let t = now(&app);
    let tol = TimeTarget::default_tol(T_END);
    eprintln!(
        "fixed_dt = {DT:e}: landed at {t:.17e} after {steps} steps \
         (T_END/dt = {:.4}, so the last step was truncated to {:.6e})",
        T_END / DT,
        T_END - n_whole * DT,
    );
    assert!(
        (t - T_END).abs() <= tol,
        "fixed_dt run landed at {t:.17e}, off T_END by {:.3e} > {tol:.3e}",
        t - T_END,
    );
    // Exactly the whole steps plus the one truncated step.
    assert_eq!(
        steps,
        n_whole as u64 + 1,
        "expected {} whole dt steps plus one truncated step",
        n_whole as u64,
    );
    // And the override was in force for every step but the last: dt is left at
    // the truncated value, which must be strictly smaller than DT.
    let dt_last = app.get_resource_ref::<SolverState>().unwrap().dt;
    assert!(
        dt_last < DT && dt_last > 0.0,
        "last dt {dt_last:e} is not a truncation of {DT:e}"
    );

    // A sanity check that the run is still a solution, not a stalled app.
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    assert!(
        state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0),
        "fixed_dt run went non-physical"
    );
}
