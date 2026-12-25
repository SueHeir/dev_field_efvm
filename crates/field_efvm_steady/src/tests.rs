//! Unit and end-to-end tests for the steady-state plugins.
//!
//! The end-to-end tests assemble a real `App` on a `UniformMesh`, exactly as
//! `field_efvm_solver`'s own tests do, so they exercise the whole seam: CFL, halo,
//! boundary fill, flux scatter, the `PostFlux` residual record, the `PreUpdate`
//! RHS scaling and the integrator.
//!
//! Because they build a real `App`, FIELD's `CommPlugin` gives each one a live
//! `MpiCommBackend` under `--features mpi_backend`, and `residual_system` calls
//! `all_reduce_sum_f64` on it. The stack runs at `MPI_THREAD_SINGLE`
//! (`grass_mpi` bootstraps with plain `MPI_Init`), but libtest runs these tests
//! one per core, so without serialisation several threads sit inside
//! `PMPI_Allreduce` at once and OpenMPI corrupts its own heap. Measured on
//! elizabeth-hpc before this fix, on this binary, under `mpi_backend`:
//! `free(): invalid size` / `double free or corruption (!prev)` and SIGABRT.
//!
//! So [`cfd_test_harness::serialize_mpi`] is taken as the **first** statement of
//! every test here, including the pure-`ResidualHistory` ones that never touch
//! MPI: `ci/assert-mpi-gate.py` enforces the rule at file granularity, because
//! the `App` is built in a helper rather than in the test body and a per-test
//! exemption would rot the moment a helper changed. The guard must be the first
//! local, since locals drop in reverse order, so one bound first is released
//! last -- after the `App` and its communicator, whose drop is itself an MPI
//! call.

use super::*;
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};

// ─── A reusable steady case ──────────────────────────────────────────────────
//
// Supersonic flow along x through a y-stretched channel with slip walls. A
// uniform freestream is an *exact* steady solution of this configuration
// (v = w = 0 everywhere, so the slip walls are satisfied identically, and the
// x-flux is uniform), so the converged answer is known in closed form. The
// initial condition perturbs the density in the middle of the domain; the
// perturbation convects out of the supersonic outflow and the flow settles.
//
// The y stretching is what makes this a *local*-time-stepping test: with
// `dy_min / dy_max = 8` the per-cell stability limit varies by roughly that
// factor, so a global-`dt` run advances the coarse cells ~8x below their limit.

const M_INF: f64 = 3.0;
const RHO_INF: f64 = 1.0;
const P_INF: f64 = 1.0e5;

fn stretched_y_edges(ny: usize, y_hi: f64, growth: f64) -> Vec<f64> {
    // Geometric cell widths, smallest at y = 0.
    let mut w = Vec::with_capacity(ny);
    let mut cur = 1.0;
    for _ in 0..ny {
        w.push(cur);
        cur *= growth;
    }
    let total: f64 = w.iter().sum();
    let mut edges = Vec::with_capacity(ny + 1);
    let mut y = 0.0;
    edges.push(0.0);
    for wi in &w {
        y += wi / total * y_hi;
        edges.push(y);
    }
    edges
}

fn steady_mesh_cfg(nx: usize, ny: usize, growth: f64) -> UniformMeshConfig {
    UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 0.25, 0.02],
        x_edges: None,
        y_edges: Some(stretched_y_edges(ny, 0.25, growth)),
        z_edges: None,
    }
}

fn freestream(eos: &IdealGas) -> (ConsVar, f64) {
    let a = (eos.gamma * P_INF / RHO_INF).sqrt();
    let u = M_INF * a;
    let t = P_INF / (RHO_INF * eos.r_gas);
    (eos.prim_to_cons(&PrimVar::new(RHO_INF, u, 0.0, 0.0, P_INF, t)), u)
}

/// Build the steady case. `lts` is `Some(config)` to install
/// [`LocalTimeSteppingPlugin`] with that config, `None` to leave it out of the
/// app entirely.
fn build_steady_case(
    nx: usize,
    ny: usize,
    growth: f64,
    lts: Option<LocalTimeStepConfig>,
    crit: Option<SteadyCriterion>,
) -> App {
    build_steady_case_full(nx, ny, growth, lts, crit, ResidualMonitorConfig::default())
}

fn build_steady_case_full(
    nx: usize,
    ny: usize,
    growth: f64,
    lts: Option<LocalTimeStepConfig>,
    crit: Option<SteadyCriterion>,
    monitor: ResidualMonitorConfig,
) -> App {
    let eos = IdealGas::air();
    let (u_inf, u_vel) = freestream(&eos);
    // A smooth density bump: 30% over the freestream at the domain centre.
    let init = move |x: field_core::Vec3| {
        let r = ((x[0] - 0.5) / 0.15).powi(2) + ((x[1] - 0.12) / 0.06).powi(2);
        let f = 1.0 + 0.3 * (-r).exp();
        ConsVar {
            rho: u_inf.rho * f,
            rho_u: u_inf.rho_u * f,
            rho_v: 0.0,
            rho_w: 0.0,
            rho_e: u_inf.rho_e * f,
        }
    };

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow { rho: RHO_INF, u: u_vel, v: 0.0, w: 0.0, p: P_INF },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: steady_mesh_cfg(nx, ny, growth) })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: None,
            viscous: false,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::new(monitor));
    if let Some(cfg) = lts {
        app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(cfg));
    }
    if let Some(c) = crit {
        app.add_plugins(SteadyStopPlugin::new(c));
    }
    app.prepare();
    app
}

/// Run until steadiness or `max_steps`, returning the step count reached.
fn march(app: &mut App, max_steps: u64) -> u64 {
    loop {
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if step >= max_steps || steady_reached(app) {
            return step;
        }
        app.run();
    }
}

fn rho_field(app: &App) -> Vec<f64> {
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let [ni, nj, nk] = mesh.dims();
    let mut v = Vec::with_capacity(ni * nj * nk);
    for i in 0..ni {
        for j in 0..nj {
            for k in 0..nk {
                v.push(state.u[mesh.idx(i, j, k)].rho);
            }
        }
    }
    v
}

fn all_state(app: &App) -> Vec<ConsVar> {
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    state.u.clone()
}

// ─── Off-by-default ──────────────────────────────────────────────────────────

/// The headline safety claim: a plugin present in the app but left at its
/// default config must change **nothing, bitwise**. If this ever fails, adding
/// the plugin to a shared setup routine is unsafe for time-accurate cases.
#[test]
fn disabled_plugin_is_bitwise_inert() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut without = build_steady_case(16, 6, 1.4, None, None);
    let mut with_disabled =
        build_steady_case(16, 6, 1.4, Some(LocalTimeStepConfig::default()), None);
    march(&mut without, 40);
    march(&mut with_disabled, 40);

    let a = all_state(&without);
    let b = all_state(&with_disabled);
    assert_eq!(a.len(), b.len());
    for (c, (x, y)) in a.iter().zip(b.iter()).enumerate() {
        assert_eq!(x.rho.to_bits(), y.rho.to_bits(), "cell {c} rho differs");
        assert_eq!(x.rho_u.to_bits(), y.rho_u.to_bits(), "cell {c} rho_u differs");
        assert_eq!(x.rho_v.to_bits(), y.rho_v.to_bits(), "cell {c} rho_v differs");
        assert_eq!(x.rho_w.to_bits(), y.rho_w.to_bits(), "cell {c} rho_w differs");
        assert_eq!(x.rho_e.to_bits(), y.rho_e.to_bits(), "cell {c} rho_e differs");
    }
    // And the clock is still a physical clock.
    let lts = with_disabled.get_resource_ref::<LocalTimeStep>().unwrap();
    assert!(!lts.active, "the disabled plugin reported itself active");
    assert!(lts.ratio.is_empty(), "the disabled plugin allocated per-cell ratios");
    let sa = without.get_resource_ref::<SolverState>().unwrap();
    let sb = with_disabled.get_resource_ref::<SolverState>().unwrap();
    assert_eq!(sa.time.to_bits(), sb.time.to_bits());
    assert_eq!(sa.step, sb.step);
}

/// `LocalTimeStepConfig::default()` is the disabled config. Guards against a
/// later "make it on by default for convenience" edit.
#[test]
fn default_config_is_disabled() {
    let _mpi = cfd_test_harness::serialize_mpi();
    assert!(!LocalTimeStepConfig::default().enabled);
    assert!(!LocalTimeSteppingPlugin::<UniformMesh>::disabled().config.enabled);
    assert!(LocalTimeSteppingPlugin::<UniformMesh>::enabled().config.enabled);
}

// ─── The ratios themselves ───────────────────────────────────────────────────

/// Every ratio must equal the cell's own CFL step over the global one, the
/// minimum ratio must be exactly 1 (the cell that set the global step), and the
/// spread must actually be there on a stretched mesh.
#[test]
fn ratios_are_the_per_cell_cfl_step_over_the_global_one() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let growth = 1.5;
    let mut app =
        build_steady_case(16, 8, growth, Some(LocalTimeStepConfig { enabled: true, ..Default::default() }), None);
    march(&mut app, 5);
    // Snapshot U^5, then run exactly the first RK substage of step 5 so that
    // `dt` and `ratio` are both derived from the snapshotted state.
    let u5 = all_state(&app);
    app.run();

    let dt_ref = app.get_resource_ref::<SolverState>().unwrap().dt;
    let lts = app.get_resource_ref::<LocalTimeStep>().unwrap();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let eos = IdealGas::air();
    let visc = Viscosity::default();

    assert!(lts.active);
    let [ni, nj, nk] = mesh.dims();
    let mut r_min = f64::INFINITY;
    for i in 0..ni {
        for j in 0..nj {
            for k in 0..nk {
                let c = mesh.idx(i, j, k);
                let lambda = lambda_cell(&*mesh, &u5[c], &eos, &visc, None, None, i, j, k).unwrap();
                let expect = (0.4 / lambda) / dt_ref;
                let got = lts.ratio[c];
                assert!(
                    (got - expect).abs() <= 1e-9 * expect.max(1.0),
                    "cell ({i},{j},{k}): ratio {got} != dt_c/dt_ref {expect}",
                );
                r_min = r_min.min(got);
            }
        }
    }
    // dt_ref is the min over cells, so the worst cell's ratio is 1 to rounding.
    assert!((r_min - 1.0).abs() < 1e-9, "min ratio {r_min} should be 1");
    // The stretched mesh really does spread the stability limit.
    assert!(lts.ratio_max > 2.0, "expected a ratio spread, got {}", lts.ratio_max);
    assert!(lts.dt_max > 2.0 * lts.dt_min);
    assert_eq!(lts.n_clamped_low, 0, "a CFL-derived dt_ref cannot be too large anywhere");
}

/// The cap is applied and, crucially, counted — a silently clamped run would
/// look like LTS without behaving like it.
#[test]
fn max_ratio_cap_is_applied_and_counted() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let cfg = LocalTimeStepConfig { enabled: true, max_ratio: 2.0, ..Default::default() };
    let mut app = build_steady_case(16, 8, 1.5, Some(cfg), None);
    march(&mut app, 5);
    let lts = app.get_resource_ref::<LocalTimeStep>().unwrap();
    assert!(lts.ratio_max <= 2.0 + 1e-12, "cap not applied: {}", lts.ratio_max);
    assert!(lts.n_clamped_high > 0, "cap applied but not counted");
    assert!(lts.ratio.iter().all(|r| *r <= 2.0 + 1e-12));
}

/// With `ramp_steps = n`, step 0 is plain global stepping and the ratio grows in
/// linearly. This is the knob that keeps a violent hypersonic start on the
/// global step while the shock forms.
#[test]
fn ramp_eases_the_ratio_in() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let cfg = LocalTimeStepConfig { enabled: true, ramp_steps: 20, ..Default::default() };
    let mut app = build_steady_case(16, 8, 1.5, Some(cfg), None);
    // One step: ramp factor 0 ⇒ every ratio exactly 1 ⇒ identical to global dt.
    app.run();
    {
        let lts = app.get_resource_ref::<LocalTimeStep>().unwrap();
        assert!(lts.active);
        assert!(
            lts.ratio.iter().all(|r| *r == 1.0),
            "ramp step 0 must leave every ratio at exactly 1, got max {}",
            lts.ratio_max
        );
    }
    march(&mut app, 10);
    let mid = app.get_resource_ref::<LocalTimeStep>().unwrap().ratio_max;
    march(&mut app, 40);
    let full = app.get_resource_ref::<LocalTimeStep>().unwrap().ratio_max;
    assert!(mid > 1.0 && mid < full, "ramp did not grow monotonically: {mid} then {full}");
}

// ─── Residual history ────────────────────────────────────────────────────────

/// The monitor records on completed steps only, the reference is the first
/// record, and the relative measure starts at exactly 1.
#[test]
fn residual_history_is_recorded_once_per_step() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut app = build_steady_case(16, 6, 1.4, None, None);
    march(&mut app, 12);
    let hist = app.get_resource_ref::<ResidualHistory>().unwrap();
    assert_eq!(hist.records.len(), 12, "one record per step, starting at step 0");
    assert_eq!(hist.records[0].step, 0);
    assert_eq!(hist.records[11].step, 11);
    assert!(hist.reference.is_some());
    assert!((hist.rel_at(0) - 1.0).abs() < 1e-15);
    assert_eq!(hist.records[0].n_cells, 96);
    // The bump decays, so the residual does too.
    assert!(
        hist.rel_latest() < 1.0,
        "residual did not fall: {} at step 11",
        hist.rel_latest()
    );
    // The CSV round-trips the record count.
    let csv = hist.to_csv();
    assert_eq!(csv.lines().count(), 13);
}

/// `every = n` thins the history without changing which steps are sampled.
#[test]
fn residual_monitor_every_thins_the_history() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut app = build_steady_case_full(
        16,
        6,
        1.4,
        None,
        None,
        ResidualMonitorConfig { every: 4, reference_record: 0 },
    );
    march(&mut app, 12);
    let hist = app.get_resource_ref::<ResidualHistory>().unwrap();
    let steps: Vec<u64> = hist.records.iter().map(|r| r.step).collect();
    assert_eq!(steps, vec![0, 4, 8]);
}

// ─── The criterion, as pure logic ────────────────────────────────────────────

fn hist_from(l2_rho: &[f64]) -> ResidualHistory {
    let mut h = ResidualHistory::default();
    for (i, v) in l2_rho.iter().enumerate() {
        h.push(
            ResidualRecord {
                step: i as u64,
                time: 0.0,
                l2: [*v, 0.0, 0.0, 0.0, 0.0],
                l1_mass: *v,
                linf_mass: *v,
                n_cells: 1,
                rel_ref: f64::NAN,
                rel_peak: f64::NAN,
            },
            0,
        );
    }
    h
}

/// Reference-normalised criterion, for the tests that exercise the raw ratio.
fn ref_crit(c: SteadyCriterion) -> SteadyCriterion {
    SteadyCriterion { normalise_on_peak: false, ..c }
}

#[test]
fn criterion_needs_patience_and_is_sticky() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let crit = ref_crit(SteadyCriterion { rel_tol: 1e-3, patience: 3, ..Default::default() });
    // One dip below tolerance is not convergence.
    let mut s = SteadyState::default();
    evaluate_steady(&crit, &hist_from(&[1.0, 1e-4, 1.0, 1.0]), &mut s);
    assert!(!s.reached, "a single dip must not count");
    assert_eq!(s.consecutive, 0);

    // Three in a row is.
    let mut s = SteadyState::default();
    evaluate_steady(&crit, &hist_from(&[1.0, 1e-4, 1e-5, 1e-6, 1e-7]), &mut s);
    assert!(s.reached);
    assert_eq!(s.at_step, Some(3), "converged on the third satisfying record");

    // Idempotent: re-evaluating the same history changes nothing.
    let before = (s.reached, s.at_step, s.consecutive, s.seen);
    evaluate_steady(&crit, &hist_from(&[1.0, 1e-4, 1e-5, 1e-6, 1e-7]), &mut s);
    assert_eq!(before, (s.reached, s.at_step, s.consecutive, s.seen));
}

#[test]
fn criterion_takes_the_worst_equation_not_the_first() {
    let _mpi = cfd_test_harness::serialize_mpi();
    // Continuity is converged; energy is not. The verdict must be "not steady".
    let mut h = ResidualHistory::default();
    // Record 0 sets the reference at unity in every equation; records 1..5 have
    // a converged continuity equation and a drifting energy equation.
    h.push(
        ResidualRecord {
            step: 0,
            time: 0.0,
            l2: [1.0; 5],
            l1_mass: 1.0,
            linf_mass: 1.0,
            n_cells: 1,
            rel_ref: f64::NAN,
            rel_peak: f64::NAN,
        },
        0,
    );
    for i in 1..6 {
        h.push(
            ResidualRecord {
                step: i,
                time: 0.0,
                l2: [1e-12, 1e-12, 1e-12, 1e-12, 0.5],
                l1_mass: 1e-12,
                linf_mass: 1e-12,
                n_cells: 1,
                rel_ref: f64::NAN,
                rel_peak: f64::NAN,
            },
            0,
        );
    }
    let mut s = SteadyState::default();
    evaluate_steady(&ref_crit(SteadyCriterion::default()), &h, &mut s);
    assert!(!s.reached, "a converged continuity equation masked a drifting energy equation");
    assert!((s.rel - 0.5).abs() < 1e-15);
}

#[test]
fn criterion_flags_divergence() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let crit = ref_crit(SteadyCriterion { divergence_factor: 100.0, ..Default::default() });
    let mut s = SteadyState::default();
    evaluate_steady(&crit, &hist_from(&[1.0, 10.0, 1e3]), &mut s);
    assert!(s.diverged);
    assert!(!s.reached);
}

#[test]
fn a_non_finite_residual_diverges_and_never_converges() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for bad in [f64::NAN, f64::INFINITY] {
        // On every record from the third on, in the first equation or in the last only.
        for equation in [0, 4] {
            for normalise_on_peak in [true, false] {
                let crit = SteadyCriterion { normalise_on_peak, ..Default::default() };
                let mut h = ResidualHistory::default();
                let mut s = SteadyState::default();
                for step in 0..10u64 {
                    let mut l2 = [1.0; 5];
                    if step >= 3 {
                        l2[equation] = bad;
                    }
                    h.push(ResidualRecord { step, l2, ..Default::default() }, 0);
                    evaluate_steady(&crit, &h, &mut s);
                    assert!(!s.reached, "{bad} in equation {equation} reported as steady");
                    assert_eq!(s.diverged, step >= 3, "step {step}, equation {equation}");
                }
                assert!(!s.rel.is_finite(), "rel = {}", s.rel);
            }
        }
    }
}

#[test]
fn a_run_that_blows_up_after_converging_is_no_longer_steady() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let crit = ref_crit(SteadyCriterion { rel_tol: 1e-3, patience: 2, ..Default::default() });
    let mut s = SteadyState::default();
    evaluate_steady(&crit, &hist_from(&[1.0, 1e-4, 1e-5, f64::NAN, 1e-6, 1e-6]), &mut s);
    assert!(s.diverged && !s.reached && s.at_step.is_none());
}

#[test]
fn criterion_honours_min_steps_and_abs_tol() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let crit = ref_crit(SteadyCriterion {
        rel_tol: 1e-30, // unreachable, so only abs_tol can fire
        abs_tol_mass: 1e-3,
        patience: 1,
        min_steps: 3,
        ..Default::default()
    });
    let mut s = SteadyState::default();
    evaluate_steady(&crit, &hist_from(&[1.0, 1e-9, 1e-9, 1e-9, 1e-9]), &mut s);
    assert_eq!(s.at_step, Some(3), "min_steps must hold the verdict back to step 3");
}

#[test]
fn rel_to_peak_normalises_on_the_startup_spike() {
    let _mpi = cfd_test_harness::serialize_mpi();
    // A history that spikes 100x above its first value before decaying: the
    // reference-normalised measure reads 1e-2 at the end, the peak-normalised
    // one reads 1e-4. Both are stored; the peak one is what the criterion uses.
    let h = hist_from(&[1.0, 100.0, 1.0, 1e-2]);
    assert!((h.rel_at(3) - 1e-2).abs() < 1e-15);
    assert!((h.rel_to_peak(3) - 1e-4).abs() < 1e-18);
    // The peak is causal: at record 0 nothing bigger has been seen yet.
    assert!((h.rel_to_peak(0) - 1.0).abs() < 1e-15);
    assert!((h.rel_to_peak(1) - 1.0).abs() < 1e-15);
}

/// An equation that starts at exactly zero must not be allowed to drive the
/// convergence measure to 1e15. This is the defect the wedge case exposed: a
/// uniform initial condition has an identically zero transverse-momentum
/// residual, and normalising on it made the criterion meaningless.
#[test]
fn an_equation_that_never_carried_residual_is_excluded() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut h = ResidualHistory::default();
    for (i, v) in [1.0f64, 1e-3, 1e-6].iter().enumerate() {
        h.push(
            ResidualRecord {
                step: i as u64,
                time: 0.0,
                // rho_v starts at exactly 0 and then becomes small but nonzero.
                l2: [*v, *v, if i == 0 { 0.0 } else { 1e-14 }, 0.0, *v],
                l1_mass: *v,
                linf_mass: *v,
                n_cells: 1,
                rel_ref: f64::NAN,
                rel_peak: f64::NAN,
            },
            0,
        );
    }
    assert!(
        (h.rel_at(2) - 1e-6).abs() < 1e-12,
        "rel_ref should be 1e-6, got {} — a zero-reference equation leaked in",
        h.rel_at(2)
    );
    let mut s = SteadyState::default();
    evaluate_steady(
        &SteadyCriterion { rel_tol: 1e-5, patience: 1, ..Default::default() },
        &h,
        &mut s,
    );
    assert!(s.reached, "converged history was not recognised: rel = {}", s.rel);
    assert!(!s.diverged, "a 1e-14/0 ratio was treated as divergence");
}

// ─── The gate that matters: same answer, fewer steps ─────────────────────────

/// Global-`dt` and local-`dt` runs of the same steady case must converge to the
/// same answer, and the local one must get there in fewer steps.
///
/// Both runs are driven to the *same* steadiness criterion by the same stop
/// plugin, so "converged" means the same thing for both. The agreement
/// tolerance (1e-6 relative in density) is far looser than the residual floor
/// each run reaches, which is the point: the fixed point is set by `R(U) = 0`,
/// not by the path to it.
#[test]
fn global_and_local_converge_to_the_same_state_and_local_is_faster() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let crit =
        SteadyCriterion { rel_tol: 1e-9, patience: 5, min_steps: 20, ..Default::default() };
    let mut g = build_steady_case(24, 10, 1.45, None, Some(crit));
    let mut l = build_steady_case(
        24,
        10,
        1.45,
        Some(LocalTimeStepConfig { enabled: true, ramp_steps: 10, ..Default::default() }),
        Some(crit),
    );
    let cap = 20_000;
    let steps_g = march(&mut g, cap);
    let steps_l = march(&mut l, cap);

    assert!(
        g.get_resource_ref::<SteadyState>().unwrap().reached,
        "global-dt run did not converge in {cap} steps (rel {})",
        steady_rel(&g)
    );
    assert!(
        l.get_resource_ref::<SteadyState>().unwrap().reached,
        "local-dt run did not converge in {cap} steps (rel {})",
        steady_rel(&l)
    );

    let rg = rho_field(&g);
    let rl = rho_field(&l);
    let mut worst = 0.0f64;
    for (a, b) in rg.iter().zip(rl.iter()) {
        worst = worst.max((a - b).abs() / RHO_INF);
    }
    assert!(worst < 1e-6, "converged densities disagree by {worst:e} (relative)");

    // Both converge to the exact solution (the undisturbed freestream).
    let eos = IdealGas::air();
    let (u_inf, _) = freestream(&eos);
    for (a, b) in rg.iter().zip(rl.iter()) {
        assert!((a - u_inf.rho).abs() / RHO_INF < 1e-6, "global state is not freestream: {a}");
        assert!((b - u_inf.rho).abs() / RHO_INF < 1e-6, "local state is not freestream: {b}");
    }

    assert!(
        steps_l < steps_g,
        "local time stepping needed {steps_l} steps, global {steps_g} — no gain"
    );
}
