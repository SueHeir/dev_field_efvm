//! # bench_surface_loads — the CFD→DIRT bridge, verified
//!
//! Two plugins, two independent references, one binary.
//!
//! | case | what is verified | reference | tier |
//! |---|---|---|---|
//! | `ode` | the Hiemenz ODE solve itself | published `f″(0) = 1.232588` | T1 (analytic) |
//! | `probe` | `field_efvm_surface`'s wall-gradient fit, grid ladder | exact Hiemenz `τ_w(x)`, `p_w(x)` | T1 (analytic) |
//! | `cfd` | solver **+** probe end-to-end, grid ladder | same exact Hiemenz | T1 (analytic) |
//! | `erosion` | `field_efvm_erosion`'s law and surface integral | closed-form `Ṁ` on a Gaussian `τ(r)` | T1 (analytic) |
//! | `sphere` | the probe on a **curved immersed** wall | exact Stokes flow past a sphere, and Stokes' drag law | T1 (analytic) |
//!
//! Run `cargo run --release --bin bench_surface_loads -- <case>`; see
//! `README.md` for the pass bands and `sweep.py` for the plots.
//!
//! ## Why both `probe` and `cfd`
//!
//! `probe` imposes the **exact** Hiemenz field on the mesh and then asks the
//! probe to recover `τ_w`. Its error is therefore the probe's error and nothing
//! else, so its grid ladder measures the *order of the wall-gradient fit* —
//! which is the thing this PR adds and the thing a reviewer cannot otherwise
//! check. `cfd` runs the actual viscous solver to steady state and probes that,
//! so its error is solver + probe together. Reporting only the second would
//! leave a probe bug and a solver bug indistinguishable; reporting only the
//! first would be verifying the probe against a field no solver produces.

mod hiemenz;
mod stokes;

use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, NoSlipWall, SlipWall, SupersonicOutflow};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_erosion::{erode_with, CraterDepth, ErosionLaw, Regolith};
use field_efvm_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter, SolverConfig,
    SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, PrimVar};
use field_efvm_surface::{
    cell_centre_offsets, probe_surface, stations_from_boundary, MeshSampler, PressureRule,
    ProbeConfig, SurfaceLoad, SurfaceLoads, WallGradient, WallStation, WallStations,
};
use field_core::{
    BoundarySide, FieldData, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet,
    StructuredMesh, UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_scheduler::Res;
use hiemenz::{Hiemenz, HiemenzCase};
use std::sync::Arc;

// ─── The Hiemenz case, in SI ─────────────────────────────────────────────────
//
// Chosen so that (a) the domain is 6 boundary-layer thicknesses tall and wide,
// which puts the far-field boundary where `f′` is within 1e-6 of 1, and (b) the
// peak Mach number is 0.04, so the incompressible reference applies to O(M²) ≈
// 0.16 % while the acoustic time-step penalty of an explicit compressible solver
// stays affordable. Both numbers are stated in the README and both are
// *verified* in the output rather than assumed.

/// Outer strain rate `a` [1/s].
const A_STRAIN: f64 = 2314.82;
/// Reference density [kg/m³] — constant, as the incompressible reference needs.
const RHO0: f64 = 1.0;
/// Boundary-layer length scale `δ = √(ν/a)` [m]. Fixes `μ = ρ a δ²`.
const DELTA: f64 = 1.0e-3;
/// Stagnation temperature [K]; `p_stag = ρ R T`.
const T_STAG: f64 = 300.0;
/// Domain extent in units of `δ`, in both `x` and `y`.
const ETA_DOMAIN: f64 = 6.0;

/// `η` the ODE is integrated to (well past the domain top) and its step.
const ODE_ETA_MAX: f64 = 12.0;
const ODE_DETA: f64 = 1.0e-4;

/// The published Hiemenz constant — Schlichting & Gersten, *Boundary-Layer
/// Theory* 8th ed. §5.1.3; White, *Viscous Fluid Flow* 3rd ed. §3-8.1.
const FPP0_PUBLISHED: f64 = 1.232588;
/// Band on our ODE solve vs the published constant. The published value is
/// quoted to 7 significant figures, so agreement cannot be demanded tighter
/// than its own last digit, 5e-7.
const FPP0_TOL: f64 = 1.0e-6;

fn case() -> HiemenzCase {
    HiemenzCase {
        a: A_STRAIN,
        rho: RHO0,
        mu: RHO0 * A_STRAIN * DELTA * DELTA,
        p_stag: RHO0 * 287.058 * T_STAG,
        r_gas: 287.058,
    }
}

/// Domain size [m] — square, `ETA_DOMAIN · δ` on a side.
fn domain() -> f64 {
    ETA_DOMAIN * DELTA
}

// ─── Error metrics ───────────────────────────────────────────────────────────

/// Relative L2 error of a measured profile against an exact one, normalised by
/// the exact profile's peak magnitude (the profile passes through zero, so a
/// pointwise relative error is meaningless near the origin).
fn rel_l2(measured: &[f64], exact: &[f64]) -> f64 {
    assert_eq!(measured.len(), exact.len());
    let scale = exact.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    if scale <= 0.0 || measured.is_empty() {
        return f64::NAN;
    }
    let s: f64 = measured.iter().zip(exact).map(|(m, e)| (m - e) * (m - e)).sum();
    (s / measured.len() as f64).sqrt() / scale
}

/// Least-squares slope of `log(err)` against `log(1/n)` — the observed order.
fn observed_order(ns: &[usize], errs: &[f64]) -> f64 {
    let pts: Vec<(f64, f64)> = ns
        .iter()
        .zip(errs)
        .filter(|(_, e)| e.is_finite() && **e > 0.0)
        .map(|(n, e)| ((*n as f64).ln(), e.ln()))
        .collect();
    if pts.len() < 2 {
        return f64::NAN;
    }
    let n = pts.len() as f64;
    let sx: f64 = pts.iter().map(|p| p.0).sum();
    let sy: f64 = pts.iter().map(|p| p.1).sum();
    let sxx: f64 = pts.iter().map(|p| p.0 * p.0).sum();
    let sxy: f64 = pts.iter().map(|p| p.0 * p.1).sum();
    -(n * sxy - sx * sy) / (n * sxx - sx * sx)
}

// ─── Case `probe`: the wall-gradient fit on the exact field ──────────────────

/// Build a mesh of `nx × ny` interior cells over the square domain and fill
/// `CfdState` with the **exact** Hiemenz state at every cell centroid, ghosts
/// included.
fn exact_field_mesh(nx: usize, ny: usize, h: &Hiemenz) -> (UniformMesh, CfdState) {
    let c = case();
    let l = domain();
    let mesh = UniformMesh::from_config(&UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [l, l, l / nx as f64],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    });
    let eos = IdealGas::air();
    let mut state = CfdState::default();
    state.resize(mesh.n_cells_total());
    for cell in 0..mesh.n_cells_total() {
        let p = mesh.cell_centroid(cell);
        let q = c.prim(p[0], p[1].max(0.0), h);
        state.u[cell] = eos.prim_to_cons(&PrimVar::new(q[0], q[1], q[2], q[3], q[4], q[5]));
    }
    (mesh, state)
}

/// One row of the probe ladder.
struct ProbeRow {
    ny: usize,
    /// Relative L2 error in `τ_w`, by number of wall-normal samples (1, 2, 3).
    tau_err: [f64; 3],
    /// Relative L2 error in `p_w` for the two pressure rules.
    p_err_nearest: f64,
    p_err_extrap: f64,
    /// `τ_w` error of the 2-sample fit against a **wrong** Hiemenz constant —
    /// the negative control.
    tau_err_wrong_fpp0: f64,
}

const PROBE_NX: usize = 32;

fn run_probe_case(h: &Hiemenz, nys: &[usize]) -> Vec<ProbeRow> {
    let c = case();
    let eos = IdealGas::air();
    let mut rows = Vec::new();
    for &ny in nys {
        let (mesh, state) = exact_field_mesh(PROBE_NX, ny, h);
        let stations = stations_from_boundary(&mesh, BoundarySide::YLo);
        let sampler = MeshSampler { mesh: &mesh, state: &state, mask: None, eos: &eos };

        let xs: Vec<f64> = stations.stations.iter().map(|s| s.position[0]).collect();
        let tau_exact: Vec<f64> = xs.iter().map(|&x| c.tau_wall(x, h)).collect();
        let p_exact: Vec<f64> = xs.iter().map(|&x| c.p_wall(x)).collect();
        // Negative control: the same measurement judged against a profile built
        // with f″(0) = 1.0 instead of 1.232588 (a 19 % error in the constant).
        let tau_wrong: Vec<f64> =
            xs.iter().map(|&x| c.tau_wall(x, h) / h.fpp0 * 1.0).collect();

        let mut tau_err = [f64::NAN; 3];
        let mut p_err_nearest = f64::NAN;
        let mut p_err_extrap = f64::NAN;
        let mut tau_err_wrong = f64::NAN;
        for k in 1..=3usize {
            let offs = cell_centre_offsets(&mesh, 1, false, k);
            if offs.len() < k {
                continue;
            }
            let cfg = ProbeConfig {
                gradient: WallGradient::from_offsets(offs.clone()),
                pressure: PressureRule::NearestSample,
                ..ProbeConfig::first_order(offs[0], Viscosity::Constant(c.mu))
            };
            let loads = probe_surface(&stations, &sampler, &cfg);
            assert_eq!(loads.n_missed, 0, "probe missed stations at ny={ny}, k={k}");
            let tau: Vec<f64> = loads.loads.iter().map(|l| l.shear[0]).collect();
            tau_err[k - 1] = rel_l2(&tau, &tau_exact);
            if k == 2 {
                tau_err_wrong = rel_l2(&tau, &tau_wrong);
                let pn: Vec<f64> = loads.loads.iter().map(|l| l.pressure).collect();
                p_err_nearest = rel_l2(&pn, &p_exact);
                let cfg2 = ProbeConfig { pressure: PressureRule::LinearExtrapolate, ..cfg };
                let l2 = probe_surface(&stations, &sampler, &cfg2);
                let pe: Vec<f64> = l2.loads.iter().map(|l| l.pressure).collect();
                p_err_extrap = rel_l2(&pe, &p_exact);
            }
        }
        rows.push(ProbeRow { ny, tau_err, p_err_nearest, p_err_extrap, tau_err_wrong_fpp0: tau_wrong_or(tau_err_wrong) });
    }
    rows
}

fn tau_wrong_or(x: f64) -> f64 {
    x
}

// ─── Case `cfd`: solver + probe, end to end ──────────────────────────────────

/// The exact Hiemenz state as a GRASS resource, so the Dirichlet system can
/// reach it.
#[derive(Clone)]
struct ExactField(Arc<Hiemenz>);

/// `Boundary` (registered **after** `BoundaryPlugin`, so it runs after the stock
/// ghost fill): overwrite the `XHi` and `YHi` ghost slabs with the exact
/// solution.
///
/// This is how a position-dependent Dirichlet condition is imposed without
/// touching `field_efvm_boundary`: its `BoundaryCondition` trait is owner-only
/// (`ghost(interior, side, eos)`) and carries no coordinate, by design, so an
/// analytic far field cannot be expressed through it. `XLo` keeps `SlipWall`,
/// which for this flow is *exact*: `u = a x f′` is odd in `x` and `v`, `ρ`, `p`
/// are even, so `x = 0` is a true symmetry plane. `YLo` keeps `NoSlipWall` — the
/// wall whose shear we are measuring.
fn exact_dirichlet_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    exact: Res<ExactField>,
) {
    let c = case();
    let eos = IdealGas::air();
    let h = &exact.0;
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let [nit, njt, nkt] = mesh.total_dims();
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for kr in 0..nkt {
        for jr in 0..njt {
            for ir in 0..nit {
                let x_hi = ir >= ng + ni;
                let y_hi = jr >= ng + nj;
                if !(x_hi || y_hi) {
                    continue;
                }
                let _ = nk;
                let cell = mesh.idx_raw(ir, jr, kr);
                let p = mesh.cell_centroid(cell);
                let q = c.prim(p[0], p[1].max(0.0), h);
                state.u[cell] =
                    eos.prim_to_cons(&PrimVar::new(q[0], q[1], q[2], q[3], q[4], q[5]));
            }
        }
    }
}

/// One row of the CFD ladder.
struct CfdRow {
    ny: usize,
    steps: u64,
    t_final: f64,
    tau_err1: f64,
    tau_err2: f64,
    p_err: f64,
    /// Relative change in peak `τ_w` over the last 10 % of the run — the steady-
    /// state residual, measured on the quantity being gated rather than on a
    /// generic norm.
    tau_drift: f64,
    wall_secs: f64,
    /// Peak Mach number in the final field (the compressibility the
    /// incompressible reference is being asked to tolerate).
    mach_max: f64,
    /// 1-sample `τ_w` error against a **wrong** Hiemenz constant (`f''(0) = 1.0`)
    /// — the negative control.
    tau_err1_wrong_fpp0: f64,
}

/// Run the viscous Hiemenz case at `ny × ny` to `n_tau / a` seconds and probe it.
fn run_cfd_case(h: &Hiemenz, ny: usize, n_tau: f64, max_secs: f64, diag: bool) -> CfdRow {
    let c = case();
    let l = domain();
    let eos = IdealGas::air();
    let hh = Arc::new(h.clone());
    let h_init = hh.clone();
    // Start from the exact solution: this is a *steady* verification, and the
    // transient is not the thing under test. Convergence is still proved, by the
    // drift metric below — a probe that only agreed because the initial
    // condition was the answer would show the solver walking away from it.
    let init = move |p: Vec3| {
        let q = case().prim(p[0], p[1].max(0.0), &h_init);
        IdealGas::air().prim_to_cons(&PrimVar::new(q[0], q[1], q[2], q[3], q[4], q[5]))
    };

    let mesh_cfg = UniformMeshConfig {
        nx: ny,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [l, l, l / ny as f64],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SlipWall) // exact symmetry plane
        .with(BoundarySide::XHi, SupersonicOutflow) // overwritten by the exact fill
        .with(BoundarySide::YLo, NoSlipWall) // the wall under test
        .with(BoundarySide::YHi, SupersonicOutflow) // overwritten by the exact fill
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(
            MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::MonotonizedCentral),
        )
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            fixed_dt: None,
            viscous: true,
            // MUSCL is NOT a `SolverConfig` field: second-order reconstruction
            // comes from `MusclPlugin` above, which registers
            // `muscl_flux_system` in place of the first-order `flux_system`.
            // `SolverConfig` used to carry a `muscl: bool` that was read
            // nowhere, so setting it here was decoration; main removed it (and
            // made the TOML `deny_unknown_fields`) so the dead knob can no
            // longer read as a choice. Dropping it changes no number in
            // README Sec. 4.3: the plugin was always what selected MUSCL.
        }));
    app.add_resource(Viscosity::Constant(c.mu));
    app.add_resource(ExactField(hh.clone()));
    app.add_update_system(exact_dirichlet_system, MeshScheduleSet::Boundary);
    app.prepare();

    let t_target = n_tau / c.a;
    let t0 = std::time::Instant::now();
    let mut drift_ref: Option<f64> = None;
    let mut steps;
    let mut t_now;
    loop {
        {
            let s = app.get_resource_ref::<SolverState>().expect("solver state");
            t_now = s.time;
            steps = s.step;
        }
        if t_now >= t_target {
            break;
        }
        if t0.elapsed().as_secs_f64() > max_secs {
            eprintln!("  ny={ny}: wall-clock cap {max_secs:.0}s hit at t/tau={:.2}", t_now * c.a);
            break;
        }
        // Record the measured peak shear at 90 % of the run, so the final value
        // can be compared against it: a drift metric on the quantity of interest
        // rather than on a generic norm.
        //
        // "90 % of the run" means 90 % of the target time OR of the wall-clock
        // cap, whichever arrives first. Keying it on `t_target` alone was a
        // defect: a run that hit its cap before 90 % of the target time never
        // took a reference and reported `tau_drift = NaN`, so the one run whose
        // steadiness is actually in doubt was the one run with no steadiness
        // measurement. That is exactly what happened to the ny = 128 rung on
        // 2026-12-05 (capped at t = 3.82/a of a target 8/a; its committed CSV
        // still carries that NaN, because it was measured before this fix).
        // `t_final_over_tau` in the CSV says which window the drift spans, so
        // one number stays one column.
        let frac_time = t_now / t_target;
        let frac_wall = t0.elapsed().as_secs_f64() / max_secs;
        if drift_ref.is_none() && (frac_time >= 0.9 || frac_wall >= 0.9) {
            drift_ref = Some(measure_peak_tau(&app, &hh));
        }
        app.run();
    }
    let peak_tau_last = measure_peak_tau(&app, &hh);
    let tau_drift = match drift_ref {
        Some(r) if r.abs() > 0.0 => ((peak_tau_last - r) / r).abs(),
        _ => f64::NAN,
    };

    // Final measurement.
    let mesh = app.get_resource_ref::<UniformMesh>().expect("mesh");
    let reg = app.get_resource_ref::<FieldRegistry>().expect("registry");
    let state = reg.get::<CfdState>().expect("CfdState");
    assert!(
        state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0),
        "ny={ny}: the run went non-physical",
    );
    let sampler = MeshSampler { mesh: &*mesh, state: &state, mask: None, eos: &eos };
    let stations = stations_from_boundary(&*mesh, BoundarySide::YLo);
    let xs: Vec<f64> = stations.stations.iter().map(|s| s.position[0]).collect();
    let tau_exact: Vec<f64> = xs.iter().map(|&x| c.tau_wall(x, &hh)).collect();
    let tau_wrong: Vec<f64> = xs.iter().map(|&x| c.tau_wall(x, &hh) / hh.fpp0 * 1.0).collect();
    let p_exact: Vec<f64> = xs.iter().map(|&x| c.p_wall(x)).collect();

    let o1 = cell_centre_offsets(&*mesh, 1, false, 1);
    let o2 = cell_centre_offsets(&*mesh, 1, false, 2);
    let cfg1 = ProbeConfig::first_order(o1[0], Viscosity::Constant(c.mu));
    let cfg2 = ProbeConfig::second_order(o2[0], o2[1], Viscosity::Constant(c.mu));
    let l1 = probe_surface(&stations, &sampler, &cfg1);
    let l2 = probe_surface(&stations, &sampler, &cfg2);
    let t1: Vec<f64> = l1.loads.iter().map(|l| l.shear[0]).collect();
    let t2: Vec<f64> = l2.loads.iter().map(|l| l.shear[0]).collect();
    let pw: Vec<f64> = l2.loads.iter().map(|l| l.pressure).collect();

    if diag {
        let im = ny / 2;
        let dy = l / ny as f64;
        let x_mid = mesh.cell_centroid(mesh.idx(im, 0, 0))[0];
        // Exact Hiemenz: u(x,y) = a x f'(y/delta), f'''(0) = -1 => u''(0) = -a x / delta^2.
        let upp0 = -c.a * x_mid / (c.delta() * c.delta());
        let shift_pred = -0.125 * upp0 * dy * dy;
        let tau_ex_mid = c.tau_wall(x_mid, &hh);
        let tau_2pt_err_pred = -(1.0 / 3.0) * c.mu * upp0 * dy;
        println!("  [diag] mid-x column i={im}, x={x_mid:.4e} m, dy={dy:.4e} m");
        println!("  [diag] u''(0) = {upp0:.4e} 1/(m.s), predicted shift -1/8 u''(0) dy^2 = {shift_pred:.6e} m/s");
        println!("  [diag]   j      y/dy        u_num          u_exact        u_num-u_ex     ratio_to_shift");
        for j in 0..5.min(ny) {
            let cell = mesh.idx(im, j, 0);
            let pt = mesh.cell_centroid(cell);
            let u_num = state.u[cell].rho_u / state.u[cell].rho;
            let u_ex = c.prim(pt[0], pt[1], &hh)[1];
            let du = u_num - u_ex;
            println!(
                "  [diag]  {:>2}  {:>8.2}  {:>14.6e}  {:>14.6e}  {:>+14.6e}  {:>10.4}",
                j,
                pt[1] / dy,
                u_num,
                u_ex,
                du,
                du / shift_pred
            );
        }
        println!(
            "  [diag] tau_w(x_mid): exact={tau_ex_mid:.6e}, 1pt={:.6e} (err={:+.4e}), 2pt={:.6e} (err={:+.4e}, pred={:+.4e}, ratio={:.4})",
            t1[im],
            t1[im] - tau_ex_mid,
            t2[im],
            t2[im] - tau_ex_mid,
            tau_2pt_err_pred,
            (t2[im] - tau_ex_mid) / tau_2pt_err_pred
        );
    }

    // Peak Mach in the interior.
    let [nix, njx, nkx] = mesh.dims();
    let mut mach_max = 0.0f64;
    for k in 0..nkx {
        for j in 0..njx {
            for i in 0..nix {
                let u = &state.u[mesh.idx(i, j, k)];
                let v = u.velocity();
                let s = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                mach_max = mach_max.max(s / eos.sound_speed(u));
            }
        }
    }

    CfdRow {
        ny,
        steps,
        t_final: t_now * c.a,
        tau_err1: rel_l2(&t1, &tau_exact),
        tau_err2: rel_l2(&t2, &tau_exact),
        p_err: rel_l2(&pw, &p_exact),
        tau_drift,
        wall_secs: t0.elapsed().as_secs_f64(),
        mach_max,
        tau_err1_wrong_fpp0: rel_l2(&t1, &tau_wrong),
    }
}

/// Peak measured `τ_w` with the 2-sample fit — the drift probe.
fn measure_peak_tau(app: &App, _h: &Hiemenz) -> f64 {
    let c = case();
    let eos = IdealGas::air();
    let mesh = app.get_resource_ref::<UniformMesh>().expect("mesh");
    let reg = app.get_resource_ref::<FieldRegistry>().expect("registry");
    let state = reg.get::<CfdState>().expect("CfdState");
    let sampler = MeshSampler { mesh: &*mesh, state: &state, mask: None, eos: &eos };
    let stations = stations_from_boundary(&*mesh, BoundarySide::YLo);
    let o = cell_centre_offsets(&*mesh, 1, false, 2);
    let cfg = ProbeConfig::second_order(o[0], o[1], Viscosity::Constant(c.mu));
    probe_surface(&stations, &sampler, &cfg).peak_shear()
}

// ─── Case `erosion`: the law and its surface integral, in closed form ────────
//
// Shear footprint: an axisymmetric Gaussian, τ(r) = τ_pk exp(−r²/2s²), which is
// a fair caricature of a plume footprint and — crucially — integrates in closed
// form against the excess-shear law. With R₀ = s√(2 ln(τ_pk/τ₀)) the radius at
// which τ = τ₀,
//
//   n = 1:  Ṁ = 2πC s² [ (τ_pk − τ₀) − τ₀ ln(τ_pk/τ₀) ]
//   n = 2:  Ṁ = 2πC s² [ ½(τ_pk² − τ₀²) − 2τ₀(τ_pk − τ₀) + τ₀² ln(τ_pk/τ₀) ]
//
// using ∫₀^{R₀} e^{−r²/2s²} r dr = s²(1 − τ₀/τ_pk),
//       ∫₀^{R₀} e^{−r²/s²}  r dr = (s²/2)(1 − τ₀²/τ_pk²) and
//       ∫₀^{R₀} r dr = s² ln(τ_pk/τ₀).
// These are elementary and derived in the README; the point is that they are
// independent of the code under test.

const TAU_PEAK: f64 = 60.0; // Pa
const TAU_0: f64 = 4.0; // Pa
const SIGMA: f64 = 0.35; // m
const C_DIGGEM: f64 = 2.5e-3; // calibration placeholder, see README
const RHO_BULK: f64 = 1500.0; // kg/m³

fn r_zero() -> f64 {
    SIGMA * (2.0 * (TAU_PEAK / TAU_0).ln()).sqrt()
}

fn exact_mass_rate(n: f64) -> f64 {
    let s2 = SIGMA * SIGMA;
    let lg = (TAU_PEAK / TAU_0).ln();
    let bracket = if n == 1.0 {
        (TAU_PEAK - TAU_0) - TAU_0 * lg
    } else {
        0.5 * (TAU_PEAK * TAU_PEAK - TAU_0 * TAU_0) - 2.0 * TAU_0 * (TAU_PEAK - TAU_0)
            + TAU_0 * TAU_0 * lg
    };
    2.0 * std::f64::consts::PI * C_DIGGEM * s2 * bracket
}

/// `n_rings` midpoint-rule annuli spanning `[0, r_max]`, each carrying the
/// Gaussian shear at its mid-radius.
fn gaussian_shear_stations(n_rings: usize, r_max: f64) -> SurfaceLoads {
    let dr = r_max / n_rings as f64;
    let loads = (0..n_rings)
        .map(|i| {
            let r = (i as f64 + 0.5) * dr;
            let tau = TAU_PEAK * (-(r * r) / (2.0 * SIGMA * SIGMA)).exp();
            SurfaceLoad {
                patch: 0,
                position: [r, 0.0, 0.0],
                normal: [0.0, 1.0, 0.0],
                area: 2.0 * std::f64::consts::PI * r * dr,
                pressure: 0.0,
                shear: [tau, 0.0, 0.0],
                shear_magnitude: tau,
                heat_flux: None,
                density: 1.0,
                temperature: 300.0,
                gas_speed: 500.0,
                mu: 1e-5,
                n_samples: 2,
            }
        })
        .collect();
    SurfaceLoads { loads, n_missed: 0 }
}

struct ErosionRow {
    n_rings: usize,
    err_n1: f64,
    err_n2: f64,
    /// Same `n = 1` integral but over `[0, 2R₀]`, so the threshold kink falls
    /// *inside* a ring instead of on the last ring's edge.
    err_n1_kink: f64,
}

fn run_erosion_case(ns: &[usize]) -> Vec<ErosionRow> {
    let reg = Regolith::new(RHO_BULK);
    let r0 = r_zero();
    ns.iter()
        .map(|&n| {
            let exact1 = exact_mass_rate(1.0);
            let exact2 = exact_mass_rate(2.0);
            let law1 = ErosionLaw::DiggemPowerLaw { c: C_DIGGEM, n: 1.0, tau_threshold: TAU_0 };
            let law2 = ErosionLaw::DiggemPowerLaw { c: C_DIGGEM, n: 2.0, tau_threshold: TAU_0 };
            let f1 = erode_with(&gaussian_shear_stations(n, r0), &law1, &reg, |l| l.gas_speed);
            let f2 = erode_with(&gaussian_shear_stations(n, r0), &law2, &reg, |l| l.gas_speed);
            let fk = erode_with(
                &gaussian_shear_stations(n, 2.0 * r0),
                &law1,
                &reg,
                |l| l.gas_speed,
            );
            ErosionRow {
                n_rings: n,
                err_n1: ((f1.total_mass_rate - exact1) / exact1).abs(),
                err_n2: ((f2.total_mass_rate - exact2) / exact2).abs(),
                err_n1_kink: ((fk.total_mass_rate - exact1) / exact1).abs(),
            }
        })
        .collect()
}

/// The Roberts↔DIGGEM identity on the same footprint, and the mass/volume
/// consistency of the crater accumulator. Returns `(identity_err, mass_err)`.
fn erosion_cross_checks() -> (f64, f64) {
    let reg = Regolith::new(RHO_BULK);
    let loads = gaussian_shear_stations(4096, r_zero());
    let u = 500.0;
    let alpha = 0.32;
    let roberts = ErosionLaw::RobertsShearBalance { alpha, tau_threshold: TAU_0 };
    let equiv = ErosionLaw::DiggemPowerLaw {
        c: roberts.equivalent_power_law_c(u),
        n: 1.0,
        tau_threshold: TAU_0,
    };
    let a = erode_with(&loads, &roberts, &reg, |_| u).total_mass_rate;
    let b = erode_with(&loads, &equiv, &reg, |_| u).total_mass_rate;
    let identity_err = ((a - b) / b).abs();

    let f = erode_with(&loads, &roberts, &reg, |_| u);
    let mut crater = CraterDepth::new(&f);
    for _ in 0..100 {
        crater.accumulate(&f, 0.02);
    }
    let mass_err = ((crater.volume() * RHO_BULK - crater.mass) / crater.mass).abs();
    (identity_err, mass_err)
}

// ─── Pass bands ──────────────────────────────────────────────────────────────
//
// Every band below is set from a measured value with a stated margin, and every
// one is paired with something that proves it binds: an observed order, or a
// negative control that must fail it.

/// `probe`: observed order of the 1-, 2- and 3-sample wall-gradient fits. The
/// formal orders are 1, 2, 3; the bands sit ~10 % below.
const PROBE_ORDER_MIN: [f64; 3] = [0.90, 1.80, 2.60];
/// `probe`: relative L2 error in `τ_w` on the finest grid (ny = 512) with the
/// 2-sample fit. Measured 7.23e-8, so this is a ~7× margin — tight enough that a
/// regression in the fit shows up here and not only in the order estimate.
const PROBE_TAU_TOL: f64 = 5.0e-7;
/// `probe`: the negative control (wrong `f″(0)`) must miss by far more.
const PROBE_NEGATIVE_MIN: f64 = 0.05;
/// `erosion`: observed order of the midpoint surface integral (formal 2).
const EROSION_ORDER_MIN: f64 = 1.80;
/// `erosion`: relative error of the finest surface integral (512 rings).
/// Measured 1.48e-6 (n=1) and 1.95e-6 (n=2); a ~5× margin.
const EROSION_TOL: f64 = 1.0e-5;
/// `erosion`: the Roberts↔DIGGEM identity is algebraic, so this is round-off.
const EROSION_IDENTITY_TOL: f64 = 1.0e-12;

// ── Declared CFD ladder bands (see CFD-BANDS-DECLARED.md) ───────────────────
const CFD_GATED_NYS: [usize; 4] = [32, 48, 64, 96];
const CFD_MIN_T_FINAL: f64 = 7.9;
const CFD_ORDER_1PT_MIN: f64 = 1.00;
const CFD_FINEST_TAU_1PT_TOL: f64 = 5.0e-3;
const CFD_ORDER_2PT_MIN: f64 = 0.85;
const CFD_2PT_SHIFT_REL_TOL: f64 = 0.10;
const CFD_FINEST_P_TOL: f64 = 5.0e-5;
const CFD_DRIFT_MAX: f64 = 1.0e-4;
const CFD_MACH_MAX: f64 = 0.06;
const CFD_NEGATIVE_MIN: f64 = 0.05;

/// Parsed row from `out/cfd_ny<N>.csv`, used by `cfd-gate`.
struct ParsedCfdCsv {
    ny: usize,
    steps: u64,
    t_final: f64,
    tau_err1: f64,
    tau_err2: f64,
    p_err: f64,
    tau_drift: f64,
    wall_secs: f64,
    mach_max: f64,
    tau_err1_wrong_fpp0: f64,
    host: String,
    target: String,
}

fn parse_cfd_csv(path: &str) -> Result<ParsedCfdCsv, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    let mut lines = text.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
    let header: Vec<&str> = lines
        .next()
        .ok_or_else(|| format!("{path}: empty file"))?
        .split(',')
        .collect();
    let row: Vec<&str> = lines
        .next()
        .ok_or_else(|| format!("{path}: missing data row"))?
        .split(',')
        .collect();
    let get = |name: &str| -> Result<&str, String> {
        let idx = header
            .iter()
            .position(|&h| h == name)
            .ok_or_else(|| format!("{path}: missing column {name}"))?;
        row.get(idx)
            .copied()
            .ok_or_else(|| format!("{path}: missing value for {name}"))
    };
    let parse_f = |name: &str| -> Result<f64, String> {
        get(name)?.parse::<f64>().map_err(|e| format!("{path}: bad {name}: {e}"))
    };
    Ok(ParsedCfdCsv {
        ny: get("ny")?.parse::<usize>().map_err(|e| format!("{path}: bad ny: {e}"))?,
        steps: get("steps")?.parse::<u64>().map_err(|e| format!("{path}: bad steps: {e}"))?,
        t_final: parse_f("t_final_over_tau")?,
        tau_err1: parse_f("tau_err_1pt")?,
        tau_err2: parse_f("tau_err_2pt")?,
        p_err: parse_f("p_err")?,
        tau_drift: parse_f("tau_drift")?,
        wall_secs: parse_f("wall_secs")?,
        mach_max: parse_f("mach_max")?,
        tau_err1_wrong_fpp0: parse_f("tau_err_1pt_wrong_fpp0")?,
        host: get("host")?.to_string(),
        target: get("target")?.to_string(),
    })
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mode = args.first().map(|s| s.as_str()).unwrap_or("all");
    let flag = |name: &str| -> Option<f64> {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .and_then(|v| v.parse().ok())
    };
    let outdir = args
        .iter()
        .position(|a| a == "--out")
        .and_then(|i| args.get(i + 1).cloned())
        .unwrap_or_else(|| "examples/bench_surface_loads/out".to_string());
    std::fs::create_dir_all(&outdir).expect("create output dir");

    let c = case();
    let h = hiemenz::solve(ODE_ETA_MAX, ODE_DETA);
    let mut pass = true;
    // Per-case JSON objects for results.json; see `json_f64` below for why the
    // gate has to record its own numbers and bands.
    let mut j_ode: Option<String> = None;
    let mut j_probe: Option<String> = None;
    let mut j_erosion: Option<String> = None;
    let mut j_handoff: Option<String> = None;
    let mut j_sphere: Option<String> = None;

    println!("bench_surface_loads — CFD→DIRT surface-load bridge");
    println!("  case: a = {:.2} 1/s, rho = {:.3} kg/m^3, mu = {:.6e} Pa.s", c.a, c.rho, c.mu);
    println!(
        "        delta = {:.4e} m, domain = {:.4e} m ({} delta), p_stag = {:.1} Pa",
        c.delta(),
        domain(),
        ETA_DOMAIN,
        c.p_stag
    );
    println!("        tau_w(x=L) exact = {:.4} Pa", c.tau_wall(domain(), &h));

    // ── ode ──────────────────────────────────────────────────────────────────
    if matches!(mode, "all" | "ode" | "probe" | "cfd" | "gate") {
        let err = (h.fpp0 - FPP0_PUBLISHED).abs();
        let ok = err < FPP0_TOL;
        pass &= ok;
        println!("\n[ode] Hiemenz ODE, RK4 + bisection shoot, eta_max = {ODE_ETA_MAX}, deta = {ODE_DETA}");
        println!("  f''(0) solved    = {:.12}", h.fpp0);
        println!("  f''(0) published = {FPP0_PUBLISHED} (Schlichting & Gersten 8e §5.1.3; White 3e §3-8.1)");
        println!("  |difference|     = {err:.3e}  (band {FPP0_TOL:.0e})  {}", verdict(ok));
        println!("  f'(eta_max={}) − 1 = {:.3e}  (far-field condition actually met)", h.eta_max(), h.fp[h.fp.len() - 1] - 1.0);
        println!("  f'({ETA_DOMAIN}) − 1 = {:.3e}, f''({ETA_DOMAIN}) = {:.3e}  (domain top is in the free stream)", h.fp_at(ETA_DOMAIN) - 1.0, h.fpp_at(ETA_DOMAIN));
        // Both REPORTED, not gated. `beta` has no re-read published value in
        // this goal (Schlichting tabulates the asymptote but the number was not
        // read from the source here, and an unsourced constant must not become
        // a band), so it is printed as a measurement only. `eta_switch` is NaN
        // whenever the asymptote safeguard did not fire, which at the tolerance
        // in hiemenz.rs it does not; printing "not reached" rather than "NaN"
        // states which of the two happened.
        let switch = if h.eta_switch.is_finite() {
            format!("eta = {:.4}", h.eta_switch)
        } else {
            "not reached (safeguard inert at this tolerance; see hiemenz.rs `solve`)".to_string()
        };
        println!("  displacement beta = {:.6} from f -> eta - beta at eta_max  (reported, no band)", h.beta);
        println!("  free-stream asymptote switch: {switch}");
        j_ode = Some(format!(
            "{{\n      \"fpp0_solved\": {},\n      \"fpp0_published\": {},\n      \"fpp0_abs_diff\": {},\n      \"fpp0_abs_diff_band\": {},\n      \"fp_at_eta_max_minus_1\": {},\n      \"displacement_beta\": {},\n      \"pass\": {}\n    }}",
            json_f64(h.fpp0),
            json_f64(FPP0_PUBLISHED),
            json_f64(err),
            json_f64(FPP0_TOL),
            json_f64(h.fp[h.fp.len() - 1] - 1.0),
            json_f64(h.beta),
            ok
        ));
    }

    // ── probe ────────────────────────────────────────────────────────────────
    if matches!(mode, "all" | "probe") {
        let nys: Vec<usize> = vec![16, 32, 64, 128, 256, 512];
        let rows = run_probe_case(&h, &nys);
        let mut f = String::from("ny,tau_err_1pt,tau_err_2pt,tau_err_3pt,p_err_nearest,p_err_extrap,tau_err_wrong_fpp0\n");
        println!("\n[probe] wall-gradient fit on the EXACT Hiemenz field ({PROBE_NX} x stations)");
        println!("  {:>5}  {:>11}  {:>11}  {:>11}  {:>11}  {:>11}", "ny", "tau 1-pt", "tau 2-pt", "tau 3-pt", "p nearest", "p extrap");
        for r in &rows {
            println!(
                "  {:>5}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>11.4e}",
                r.ny, r.tau_err[0], r.tau_err[1], r.tau_err[2], r.p_err_nearest, r.p_err_extrap
            );
            f.push_str(&format!(
                "{},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e}\n",
                r.ny, r.tau_err[0], r.tau_err[1], r.tau_err[2], r.p_err_nearest, r.p_err_extrap,
                r.tau_err_wrong_fpp0
            ));
        }
        std::fs::write(format!("{outdir}/probe_ladder.csv"), f).expect("write probe csv");

        // The measured-vs-exact wall profile at one grid, for the README plot.
        {
            const NY_PROFILE: usize = 128;
            let (mesh, state) = exact_field_mesh(PROBE_NX, NY_PROFILE, &h);
            let eos = IdealGas::air();
            let sampler = MeshSampler { mesh: &mesh, state: &state, mask: None, eos: &eos };
            let stations = stations_from_boundary(&mesh, BoundarySide::YLo);
            let o1 = cell_centre_offsets(&mesh, 1, false, 1);
            let o2 = cell_centre_offsets(&mesh, 1, false, 2);
            let l1 = probe_surface(
                &stations,
                &sampler,
                &ProbeConfig::first_order(o1[0], Viscosity::Constant(c.mu)),
            );
            let l2 = probe_surface(
                &stations,
                &sampler,
                &ProbeConfig::second_order(o2[0], o2[1], Viscosity::Constant(c.mu)),
            );
            let mut pf = String::from("x,tau_1pt,tau_2pt,tau_exact,p_2pt,p_exact\n");
            for i in 0..l2.loads.len() {
                let x = l2.loads[i].position[0];
                pf.push_str(&format!(
                    "{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e}\n",
                    x,
                    l1.loads[i].shear[0],
                    l2.loads[i].shear[0],
                    c.tau_wall(x, &h),
                    l2.loads[i].pressure,
                    c.p_wall(x)
                ));
            }
            std::fs::write(format!("{outdir}/probe_profile_ny{NY_PROFILE}.csv"), pf)
                .expect("write profile csv");
        }

        let ns: Vec<usize> = rows.iter().map(|r| r.ny).collect();
        let mut tau_orders = [0.0f64; 3];
        for k in 0..3 {
            let errs: Vec<f64> = rows.iter().map(|r| r.tau_err[k]).collect();
            let p = observed_order(&ns, &errs);
            tau_orders[k] = p;
            let ok = p >= PROBE_ORDER_MIN[k];
            pass &= ok;
            println!("  observed order, {}-sample tau fit = {p:.3}  (band >= {:.2})  {}", k + 1, PROBE_ORDER_MIN[k], verdict(ok));
        }
        let pn: Vec<f64> = rows.iter().map(|r| r.p_err_nearest).collect();
        let pe: Vec<f64> = rows.iter().map(|r| r.p_err_extrap).collect();
        println!("  observed order, p_w nearest-sample     = {:.3}  (reported, not gated)", observed_order(&ns, &pn));
        println!("  observed order, p_w extrapolated       = {:.3}  (reported, not gated)", observed_order(&ns, &pe));

        let fine = rows.last().expect("one row");
        let ok = fine.tau_err[1] < PROBE_TAU_TOL;
        pass &= ok;
        println!("  finest-grid tau error, 2-sample = {:.3e}  (band < {PROBE_TAU_TOL:.0e})  {}", fine.tau_err[1], verdict(ok));
        let ok = fine.tau_err_wrong_fpp0 > PROBE_NEGATIVE_MIN;
        pass &= ok;
        println!(
            "  NEGATIVE CONTROL: same measurement vs f''(0)=1.0 => {:.3e}  (must exceed {PROBE_NEGATIVE_MIN})  {}",
            fine.tau_err_wrong_fpp0,
            verdict(ok)
        );

        let probe_pass = tau_orders
            .iter()
            .zip(PROBE_ORDER_MIN.iter())
            .all(|(p, m)| p >= m)
            && fine.tau_err[1] < PROBE_TAU_TOL
            && fine.tau_err_wrong_fpp0 > PROBE_NEGATIVE_MIN;
        j_probe = Some(format!(
            "{{\n      \"ny\": {},\n      \"tau_err_1pt\": {},\n      \"tau_err_2pt\": {},\n      \"tau_err_3pt\": {},\n      \"p_err_nearest\": {},\n      \"p_err_extrap\": {},\n      \"order_1pt\": {},\n      \"order_1pt_band\": {},\n      \"order_2pt\": {},\n      \"order_2pt_band\": {},\n      \"order_3pt\": {},\n      \"order_3pt_band\": {},\n      \"order_p_nearest\": {},\n      \"order_p_extrap\": {},\n      \"finest_ny\": {},\n      \"finest_tau_err_2pt\": {},\n      \"finest_tau_err_2pt_band\": {},\n      \"negative_control\": {},\n      \"negative_control_band\": {},\n      \"pass\": {}\n    }}",
            json_list_usize(&ns),
            json_list_f64(&rows.iter().map(|r| r.tau_err[0]).collect::<Vec<_>>()),
            json_list_f64(&rows.iter().map(|r| r.tau_err[1]).collect::<Vec<_>>()),
            json_list_f64(&rows.iter().map(|r| r.tau_err[2]).collect::<Vec<_>>()),
            json_list_f64(&pn),
            json_list_f64(&pe),
            json_f64(tau_orders[0]),
            json_f64(PROBE_ORDER_MIN[0]),
            json_f64(tau_orders[1]),
            json_f64(PROBE_ORDER_MIN[1]),
            json_f64(tau_orders[2]),
            json_f64(PROBE_ORDER_MIN[2]),
            json_f64(observed_order(&ns, &pn)),
            json_f64(observed_order(&ns, &pe)),
            fine.ny,
            json_f64(fine.tau_err[1]),
            json_f64(PROBE_TAU_TOL),
            json_f64(fine.tau_err_wrong_fpp0),
            json_f64(PROBE_NEGATIVE_MIN),
            probe_pass
        ));
    }

    // ── cfd ──────────────────────────────────────────────────────────────────
    if matches!(mode, "cfd") {
        let ny = flag("--ny").map(|v| v as usize).unwrap_or(64);
        let n_tau = flag("--taus").unwrap_or(8.0);
        let max_secs = flag("--max-secs").unwrap_or(900.0);
        let diag = args.iter().any(|a| a == "--diag");
        println!("\n[cfd] viscous Hiemenz, ny = {ny}, to t = {n_tau}/a, cap {max_secs:.0}s");
        let r = run_cfd_case(&h, ny, n_tau, max_secs, diag);
        println!(
            "  steps = {}, t_final = {:.2}/a, wall = {:.1}s, Mach_max = {:.4}",
            r.steps, r.t_final, r.wall_secs, r.mach_max
        );
        println!("  tau_w rel-L2: 1-sample = {:.4e}, 2-sample = {:.4e}", r.tau_err1, r.tau_err2);
        println!("  p_w   rel-L2: {:.4e} (nearest-sample)", r.p_err);
        println!("  peak-tau drift over the last 10% of the run = {:.3e}", r.tau_drift);
        println!("  NEGATIVE CONTROL (1-sample vs f''(0)=1.0) = {:.3e}", r.tau_err1_wrong_fpp0);
        // `wall_secs` is a timing number, and a timing number without its host is
        // not a number: these runs go to the Mac minis (aarch64-apple-darwin) while
        // the gated cases run on elizabeth-hpc (x86_64-unknown-linux-gnu), and the
        // two must never be compared as if they came from the same machine.
        // `MAC_RUN_HOST` is set by `mac-run`; absent it, the run is local.
        let host = std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "local".to_string());
        let arch = std::env::consts::ARCH;
        let os = std::env::consts::OS;
        println!("  host = {host}, target = {arch}-{os}");
        let line = format!(
            "{},{},{:.6},{:.10e},{:.10e},{:.10e},{:.10e},{:.3},{:.6},{:.10e},{},{}-{}\n",
            r.ny, r.steps, r.t_final, r.tau_err1, r.tau_err2, r.p_err, r.tau_drift, r.wall_secs,
            r.mach_max, r.tau_err1_wrong_fpp0, host, arch, os
        );
        let path = format!("{outdir}/cfd_ny{}.csv", r.ny);
        std::fs::write(
            &path,
            format!("ny,steps,t_final_over_tau,tau_err_1pt,tau_err_2pt,p_err,tau_drift,wall_secs,mach_max,tau_err_1pt_wrong_fpp0,host,target\n{line}"),
        )
        .expect("write cfd csv");
        println!("  wrote {path}");
    }

    // ── cfd-gate ─────────────────────────────────────────────────────────────
    if matches!(mode, "cfd-gate") {
        println!("\n[cfd-gate] evaluating committed CFD ladder against CFD-BANDS-DECLARED.md");
        let mut rows = Vec::with_capacity(CFD_GATED_NYS.len());
        for &ny in &CFD_GATED_NYS {
            let path = format!("{outdir}/cfd_ny{ny}.csv");
            let r = parse_cfd_csv(&path).unwrap_or_else(|e| panic!("{e}"));
            assert_eq!(r.ny, ny, "{path}: expected ny={ny}, got {}", r.ny);
            rows.push(r);
        }
        println!(
            "  {:>4}  {:>11}  {:>11}  {:>11}  {:>10}  {:>8}  {:>7}  {:>8}  {:>10}",
            "ny", "tau 1-pt", "tau 2-pt", "p nearest", "drift", "t_final", "M_max", "steps", "host"
        );
        for r in &rows {
            println!(
                "  {:>4}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>10.3e}  {:>7.2}/a  {:>7.4}  {:>8}  {}",
                r.ny, r.tau_err1, r.tau_err2, r.p_err, r.tau_drift, r.t_final, r.mach_max, r.steps, r.host
            );
        }
        let ns: Vec<usize> = rows.iter().map(|r| r.ny).collect();
        let e1: Vec<f64> = rows.iter().map(|r| r.tau_err1).collect();
        let e2: Vec<f64> = rows.iter().map(|r| r.tau_err2).collect();
        let ep: Vec<f64> = rows.iter().map(|r| r.p_err).collect();
        let order_1pt = observed_order(&ns, &e1);
        let order_2pt = observed_order(&ns, &e2);
        let order_p = observed_order(&ns, &ep);
        let fine = rows.last().expect("cfd ladder non-empty");
        let e2_pred_fine = 2.0 / (3.0f64.sqrt() * h.fpp0 * fine.ny as f64);
        let shift_rel = (fine.tau_err2 / e2_pred_fine - 1.0).abs();
        let max_drift = rows.iter().map(|r| r.tau_drift).fold(0.0f64, f64::max);
        let max_mach = rows.iter().map(|r| r.mach_max).fold(0.0f64, f64::max);
        let min_t_final = rows.iter().map(|r| r.t_final).fold(f64::INFINITY, f64::min);
        let neg = fine.tau_err1_wrong_fpp0;

        let ok_t = min_t_final >= CFD_MIN_T_FINAL;
        let ok_o1 = order_1pt >= CFD_ORDER_1PT_MIN;
        let ok_f1 = fine.tau_err1 < CFD_FINEST_TAU_1PT_TOL;
        let ok_o2 = order_2pt >= CFD_ORDER_2PT_MIN;
        let ok_sh = shift_rel < CFD_2PT_SHIFT_REL_TOL;
        let ok_p = fine.p_err < CFD_FINEST_P_TOL;
        let ok_dr = max_drift < CFD_DRIFT_MAX;
        let ok_m = max_mach < CFD_MACH_MAX;
        let ok_neg = neg > CFD_NEGATIVE_MIN;
        let cfd_pass = ok_t && ok_o1 && ok_f1 && ok_o2 && ok_sh && ok_p && ok_dr && ok_m && ok_neg;
        pass &= cfd_pass;

        println!("  min t_final/tau                       = {min_t_final:.3}    (band >= {CFD_MIN_T_FINAL:.2})  {}", verdict(ok_t));
        println!("  observed order, 1-sample tau_w        = {order_1pt:.3}    (band >= {CFD_ORDER_1PT_MIN:.2})  {}", verdict(ok_o1));
        println!("  finest (ny={}) 1-sample tau_w err     = {:.3e}  (band < {CFD_FINEST_TAU_1PT_TOL:.1e})  {}", fine.ny, fine.tau_err1, verdict(ok_f1));
        println!("  observed order, 2-sample tau_w        = {order_2pt:.3}    (band >= {CFD_ORDER_2PT_MIN:.2})  {}", verdict(ok_o2));
        println!("  2-sample vs reflection-shift formula  = {shift_rel:.3e}  (pred {e2_pred_fine:.3e}, band < {CFD_2PT_SHIFT_REL_TOL:.1e})  {}", verdict(ok_sh));
        println!("  finest (ny={}) nearest p_w err        = {:.3e}  (band < {CFD_FINEST_P_TOL:.1e})  {}", fine.ny, fine.p_err, verdict(ok_p));
        println!("  max peak-tau drift (last 10%)         = {max_drift:.3e}  (band < {CFD_DRIFT_MAX:.1e})  {}", verdict(ok_dr));
        println!("  max interior Mach                     = {max_mach:.4}   (band < {CFD_MACH_MAX:.2})  {}", verdict(ok_m));
        println!("  NEGATIVE CONTROL (1-pt vs f''(0)=1.0) = {neg:.3e}  (band > {CFD_NEGATIVE_MIN:.2})  {}", verdict(ok_neg));
        println!("  observed order, p_w nearest           = {order_p:.3}    (reported, no band)");

        let json = format!(
            "{{\n  \"case\": \"Hiemenz plane stagnation-point flow, viscous solver (HLLC + MUSCL-MC + RK3 + NoSlipWall) + field_efvm_surface probe\",\n  \"ny\": {},\n  \"steps\": [{}],\n  \"t_final_over_tau\": {},\n  \"tau_err_1pt\": {},\n  \"tau_err_2pt\": {},\n  \"p_err_nearest\": {},\n  \"tau_drift\": {},\n  \"wall_secs\": {},\n  \"mach_max\": {},\n  \"hosts\": [{}],\n  \"targets\": [{}],\n  \"min_t_final_over_tau\": {},\n  \"min_t_final_over_tau_band\": {},\n  \"order_tau_1pt\": {},\n  \"order_tau_1pt_band\": {},\n  \"finest_ny\": {},\n  \"finest_tau_err_1pt\": {},\n  \"finest_tau_err_1pt_band\": {},\n  \"order_tau_2pt\": {},\n  \"order_tau_2pt_band\": {},\n  \"finest_tau_err_2pt\": {},\n  \"finest_tau_err_2pt_predicted\": {},\n  \"finest_tau_2pt_shift_rel\": {},\n  \"finest_tau_2pt_shift_rel_band\": {},\n  \"finest_p_err\": {},\n  \"finest_p_err_band\": {},\n  \"order_p_nearest\": {},\n  \"max_tau_drift\": {},\n  \"max_tau_drift_band\": {},\n  \"max_mach\": {},\n  \"max_mach_band\": {},\n  \"negative_control\": {},\n  \"negative_control_band\": {},\n  \"pass\": {}\n}}\n",
            json_list_usize(&ns),
            rows.iter().map(|r| r.steps.to_string()).collect::<Vec<_>>().join(", "),
            json_list_f64(&rows.iter().map(|r| r.t_final).collect::<Vec<_>>()),
            json_list_f64(&e1),
            json_list_f64(&e2),
            json_list_f64(&ep),
            json_list_f64(&rows.iter().map(|r| r.tau_drift).collect::<Vec<_>>()),
            json_list_f64(&rows.iter().map(|r| r.wall_secs).collect::<Vec<_>>()),
            json_list_f64(&rows.iter().map(|r| r.mach_max).collect::<Vec<_>>()),
            rows.iter().map(|r| format!("\"{}\"", r.host)).collect::<Vec<_>>().join(", "),
            rows.iter().map(|r| format!("\"{}\"", r.target)).collect::<Vec<_>>().join(", "),
            json_f64(min_t_final),
            json_f64(CFD_MIN_T_FINAL),
            json_f64(order_1pt),
            json_f64(CFD_ORDER_1PT_MIN),
            fine.ny,
            json_f64(fine.tau_err1),
            json_f64(CFD_FINEST_TAU_1PT_TOL),
            json_f64(order_2pt),
            json_f64(CFD_ORDER_2PT_MIN),
            json_f64(fine.tau_err2),
            json_f64(e2_pred_fine),
            json_f64(shift_rel),
            json_f64(CFD_2PT_SHIFT_REL_TOL),
            json_f64(fine.p_err),
            json_f64(CFD_FINEST_P_TOL),
            json_f64(order_p),
            json_f64(max_drift),
            json_f64(CFD_DRIFT_MAX),
            json_f64(max_mach),
            json_f64(CFD_MACH_MAX),
            json_f64(neg),
            json_f64(CFD_NEGATIVE_MIN),
            cfd_pass
        );
        let rpath = "examples/bench_surface_loads/cfd_results.json";
        std::fs::write(rpath, json).expect("write cfd_results.json");
        println!("\nwrote {rpath}");
    }

    // ── erosion ──────────────────────────────────────────────────────────────
    if matches!(mode, "all" | "erosion") {
        let ns: Vec<usize> = vec![8, 16, 32, 64, 128, 256, 512];
        let rows = run_erosion_case(&ns);
        println!("\n[erosion] excess-shear law on a Gaussian tau(r), vs the closed-form integral");
        println!(
            "  tau_pk = {TAU_PEAK} Pa, tau_0 = {TAU_0} Pa, s = {SIGMA} m, R_0 = {:.5} m, C = {C_DIGGEM:e}",
            r_zero()
        );
        println!("  exact Mdot: n=1 => {:.9e} kg/s, n=2 => {:.9e} kg/s", exact_mass_rate(1.0), exact_mass_rate(2.0));
        println!("  {:>6}  {:>12}  {:>12}  {:>12}", "rings", "err n=1", "err n=2", "err n=1 kink");
        let mut f = String::from("n_rings,err_n1,err_n2,err_n1_kink\n");
        for r in &rows {
            println!("  {:>6}  {:>12.4e}  {:>12.4e}  {:>12.4e}", r.n_rings, r.err_n1, r.err_n2, r.err_n1_kink);
            f.push_str(&format!("{},{:.10e},{:.10e},{:.10e}\n", r.n_rings, r.err_n1, r.err_n2, r.err_n1_kink));
        }
        std::fs::write(format!("{outdir}/erosion_ladder.csv"), f).expect("write erosion csv");

        let nn: Vec<usize> = rows.iter().map(|r| r.n_rings).collect();
        let mut ero_orders = [0.0f64; 3];
        for (idx, (label, errs, gate)) in [
            ("n=1", rows.iter().map(|r| r.err_n1).collect::<Vec<_>>(), true),
            ("n=2", rows.iter().map(|r| r.err_n2).collect::<Vec<_>>(), true),
            ("n=1, threshold inside the domain", rows.iter().map(|r| r.err_n1_kink).collect::<Vec<_>>(), false),
        ]
        .into_iter()
        .enumerate()
        {
            let p = observed_order(&nn, &errs);
            ero_orders[idx] = p;
            if gate {
                let ok = p >= EROSION_ORDER_MIN;
                pass &= ok;
                println!("  observed order, {label} = {p:.3}  (band >= {EROSION_ORDER_MIN:.2})  {}", verdict(ok));
            } else {
                println!("  observed order, {label} = {p:.3}  (REPORTED, not gated — see README weakness 3)");
            }
        }
        let fine = rows.last().expect("one row");
        let ok = fine.err_n1 < EROSION_TOL && fine.err_n2 < EROSION_TOL;
        pass &= ok;
        println!(
            "  finest integral error: n=1 {:.3e}, n=2 {:.3e}  (band < {EROSION_TOL:.0e})  {}",
            fine.err_n1, fine.err_n2, verdict(ok)
        );

        let (identity, mass) = erosion_cross_checks();
        let ok = identity < EROSION_IDENTITY_TOL;
        pass &= ok;
        println!(
            "  Roberts == DIGGEM(n=1, C=2/alpha u) on the same footprint: rel diff {identity:.3e}  (band < {EROSION_IDENTITY_TOL:.0e})  {}",
            verdict(ok)
        );
        let ok = mass < 1.0e-12;
        pass &= ok;
        println!("  crater volume x rho_bulk == accumulated mass: rel diff {mass:.3e}  {}", verdict(ok));

        let erosion_pass = ero_orders[0] >= EROSION_ORDER_MIN
            && ero_orders[1] >= EROSION_ORDER_MIN
            && fine.err_n1 < EROSION_TOL
            && fine.err_n2 < EROSION_TOL
            && identity < EROSION_IDENTITY_TOL
            && mass < 1.0e-12;
        j_erosion = Some(format!(
            "{{\n      \"n_rings\": {},\n      \"err_n1\": {},\n      \"err_n2\": {},\n      \"err_n1_kink\": {},\n      \"exact_mass_rate_n1\": {},\n      \"exact_mass_rate_n2\": {},\n      \"order_n1\": {},\n      \"order_n1_band\": {},\n      \"order_n2\": {},\n      \"order_n2_band\": {},\n      \"order_n1_kink\": {},\n      \"finest_n_rings\": {},\n      \"finest_err_n1\": {},\n      \"finest_err_n2\": {},\n      \"finest_err_band\": {},\n      \"roberts_diggem_identity_err\": {},\n      \"roberts_diggem_identity_err_band\": {},\n      \"crater_mass_volume_err\": {},\n      \"crater_mass_volume_err_band\": {},\n      \"pass\": {}\n    }}",
            json_list_usize(&nn),
            json_list_f64(&rows.iter().map(|r| r.err_n1).collect::<Vec<_>>()),
            json_list_f64(&rows.iter().map(|r| r.err_n2).collect::<Vec<_>>()),
            json_list_f64(&rows.iter().map(|r| r.err_n1_kink).collect::<Vec<_>>()),
            json_f64(exact_mass_rate(1.0)),
            json_f64(exact_mass_rate(2.0)),
            json_f64(ero_orders[0]),
            json_f64(EROSION_ORDER_MIN),
            json_f64(ero_orders[1]),
            json_f64(EROSION_ORDER_MIN),
            json_f64(ero_orders[2]),
            fine.n_rings,
            json_f64(fine.err_n1),
            json_f64(fine.err_n2),
            json_f64(EROSION_TOL),
            json_f64(identity),
            json_f64(EROSION_IDENTITY_TOL),
            json_f64(mass),
            json_f64(1.0e-12),
            erosion_pass
        ));
    }


    // ── sphere ───────────────────────────────────────────────────────────────
    //
    // The curved immersed wall. Every band below was committed, with its
    // derivation, in `SPHERE-BANDS-DECLARED.md` before this code existed; arm B
    // is reported rather than gated for the reason §5.1 of the README gives.
    if matches!(mode, "all" | "sphere") {
        use stokes::*;
        let s = StokesSphere::default();
        let (f_tot, f_visc, f_form) = s.drag();
        println!("\n[sphere] the probe on a CURVED IMMERSED wall — exact Stokes flow past a sphere");
        println!(
            "  R = {:.4e} m, U = {:.4} m/s, mu = {:.4} Pa.s, Re = rho U R / mu = {:.4e}",
            s.radius, s.u_inf, s.mu, s.reynolds()
        );
        println!(
            "  exact peak tau_w = {:.4} Pa, p_w signal = {:.4} Pa, q_w = {:.6e} W/m^2, drag = {:.6e} N",
            TAU_COEFF * s.mu * s.u_inf / s.radius,
            1.5 * s.mu * s.u_inf / s.radius,
            s.q_wall(),
            f_tot
        );

        // Arm A — gated.
        let a = run_arm_a(&s);
        println!("\n  arm A: analytic sampler (no interpolation, no mask) — the fit's own error");
        println!(
            "  {:>5}  {:>9}  {:>11}  {:>11}  {:>11}  {:>11}  {:>11}  {:>11}  {:>11}",
            "m", "h/R", "tau 1-pt", "tau 2-pt", "2-pt pred", "q 1-pt", "q 2-pt", "p nearest", "p extrap"
        );
        for r in &a {
            println!(
                "  {:>5}  {:>9.3e}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>11.4e}",
                r.m, r.h_over_r, r.tau_err[0], r.tau_err[1], r.tau_err_2pt_predicted,
                r.q_err[0], r.q_err[1], r.p_err_nearest, r.p_err_extrap
            );
        }
        let o_tau1 = arm_a_order(&a, |r| r.tau_err[0]);
        let o_tau2 = arm_a_order(&a, |r| r.tau_err[1]);
        let o_q1 = arm_a_order(&a, |r| r.q_err[0]);
        let o_q2 = arm_a_order(&a, |r| r.q_err[1]);
        let o_pn = arm_a_order(&a, |r| r.p_err_nearest);
        let o_pe = arm_a_order(&a, |r| r.p_err_extrap);
        let fine = a.last().expect("arm A ladder is non-empty");
        let dir_worst = a.iter().map(|r| r.dir_err).fold(0.0f64, f64::max);
        let neg = fine.tau_err_wrong;

        let g = [
            ("observed order, 1-sample tau_w", o_tau1, BAND_TAU_ORDER_1PT, o_tau1 >= BAND_TAU_ORDER_1PT),
            ("observed order, 2-sample tau_w", o_tau2, BAND_TAU_ORDER_2PT, o_tau2 >= BAND_TAU_ORDER_2PT),
            ("observed order, 1-sample q_w", o_q1, BAND_Q_ORDER_1PT, o_q1 >= BAND_Q_ORDER_1PT),
            ("observed order, 2-sample q_w", o_q2, BAND_Q_ORDER_2PT, o_q2 >= BAND_Q_ORDER_2PT),
        ];
        for (name, v, b, ok) in g {
            pass &= ok;
            println!("  {name} = {v:.3}  (band >= {b:.2})  {}", verdict(ok));
        }
        let ok_fine = fine.tau_err[1] < BAND_TAU_FINEST_2PT;
        pass &= ok_fine;
        println!(
            "  finest-rung 2-sample tau_w error = {:.3e}  (band < {:.0e}; derived prediction {:.3e})  {}",
            fine.tau_err[1], BAND_TAU_FINEST_2PT, fine.tau_err_2pt_predicted, verdict(ok_fine)
        );
        let ok_dir = dir_worst < BAND_SHEAR_DIRECTION_RAD;
        pass &= ok_dir;
        println!(
            "  max shear-direction error = {dir_worst:.3e} rad  (band < {:.0e})  {}",
            BAND_SHEAR_DIRECTION_RAD, verdict(ok_dir)
        );
        let ok_neg = neg > BAND_NEGATIVE_CONTROL;
        pass &= ok_neg;
        println!(
            "  negative control (vs tau coefficient 1.0 instead of 1.5) = {neg:.3e}  (band > {:.2})  {}",
            BAND_NEGATIVE_CONTROL, verdict(ok_neg)
        );
        println!("  wall-pressure rules, REPORTED (the crate makes no order claim): nearest order {o_pn:.3}, extrapolated order {o_pe:.3}");

        // The drag ladder — the one independent integral check.
        let d = run_drag(&s);
        println!("\n  Stokes' drag law from the probe's own hand-off records (gauge-corrected form drag)");
        println!(
            "  {:>7}  {:>12}  {:>12}  {:>12}  {:>12}  {:>12}  {:>12}",
            "N", "|F/6piuRU-1|", "visc/4pi", "form/2pi", "closure", "tot extrap", "form extrap"
        );
        for r in &d {
            println!(
                "  {:>7}  {:>12.4e}  {:>12.4e}  {:>12.4e}  {:>12.4e}  {:>12.4e}  {:>12.4e}",
                r.n_markers, r.total_rel, r.viscous_rel, r.form_rel, r.closure,
                r.total_rel_extrap, r.form_rel_extrap
            );
        }
        let dfine = d.last().expect("drag ladder is non-empty");
        let ok_drag = dfine.total_rel < BAND_DRAG_REL;
        pass &= ok_drag;
        println!(
            "  exact 6pi.mu.R.U = {f_tot:.6e} N (viscous {f_visc:.6e}, form {f_form:.6e})"
        );
        println!(
            "  drag at N = {} : |F/6pi.mu.R.U - 1| = {:.3e}  (band < {:.0e})  {}",
            dfine.n_markers, dfine.total_rel, BAND_DRAG_REL, verdict(ok_drag)
        );
        // REPORTED. The form-drag error is dominated by the *pressure rule*, not
        // by the quadrature: `NearestSample` reads `p` at `h₁ = R/256`, and
        // `p ∝ r⁻²` changes by `2h/R = 7.8e-3` over that distance — which is
        // what the `form/2pi` column measures. Swapping in `LinearExtrapolate`
        // is the crate's documented remedy for a strongly curved wall, and this
        // is the first measurement of what it buys.
        println!(
            "  same drag with PressureRule::LinearExtrapolate: total {:.3e}, form {:.3e}  (REPORTED; the gate is on the crate's default rule)",
            dfine.total_rel_extrap, dfine.form_rel_extrap
        );

        // Arm B — reported, not gated.
        let b = run_arm_b(&s);
        println!("\n  arm B: MeshSampler behind a staircase SolidMask — the REAL immersed path, REPORTED");
        println!(
            "  {:>6}  {:>10}  {:>11}  {:>11}  {:>11}  {:>11}  {:>11}  {:>7}",
            "cells", "h_cell/R", "tau 1-pt", "tau 2-pt", "q 1-pt", "q 2-pt", "p nearest", "missed"
        );
        for r in &b {
            println!(
                "  {:>6}  {:>10.3e}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>11.4e}  {:>7}",
                r.n_cells, r.h_cell_over_r, r.tau_err[0], r.tau_err[1], r.q_err[0], r.q_err[1],
                r.p_err_nearest, r.n_missed
            );
        }
        let b_tau1 = arm_b_order(&b, |r| r.tau_err[0]);
        let b_tau2 = arm_b_order(&b, |r| r.tau_err[1]);
        let b_q1 = arm_b_order(&b, |r| r.q_err[0]);
        let b_q2 = arm_b_order(&b, |r| r.q_err[1]);
        let bfine = b.last().expect("arm B ladder is non-empty");
        println!("  observed orders (REPORTED, no band): tau 1-pt {b_tau1:.3}, tau 2-pt {b_tau2:.3}, q 1-pt {b_q1:.3}, q 2-pt {b_q2:.3}");
        println!(
            "  prediction 1 of SPHERE-BANDS-DECLARED.md was that the 2-sample fit loses its second order here: measured {b_tau2:.3} vs arm A's {o_tau2:.3}"
        );
        println!(
            "  2-sample/1-sample error ratio at the finest mesh = {:.3} (prediction 3: > 1 means the higher-order option is the worse estimator)",
            bfine.tau_err[1] / bfine.tau_err[0]
        );

        // CSVs.
        let mut fa = String::from("m,h_over_r,tau_err_1pt,tau_err_2pt,tau_err_2pt_predicted,q_err_1pt,q_err_2pt,p_err_nearest,p_err_extrap,dir_err_rad,tau_err_wrong_coeff\n");
        for r in &a {
            fa.push_str(&format!(
                "{},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e}\n",
                r.m, r.h_over_r, r.tau_err[0], r.tau_err[1], r.tau_err_2pt_predicted,
                r.q_err[0], r.q_err[1], r.p_err_nearest, r.p_err_extrap, r.dir_err, r.tau_err_wrong
            ));
        }
        std::fs::write(format!("{outdir}/sphere_arm_a.csv"), fa).expect("write arm A csv");
        let mut fb = String::from("n_cells,h_cell_over_r,tau_err_1pt,tau_err_2pt,q_err_1pt,q_err_2pt,p_err_nearest,n_missed\n");
        for r in &b {
            fb.push_str(&format!(
                "{},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{}\n",
                r.n_cells, r.h_cell_over_r, r.tau_err[0], r.tau_err[1], r.q_err[0], r.q_err[1],
                r.p_err_nearest, r.n_missed
            ));
        }
        std::fs::write(format!("{outdir}/sphere_arm_b.csv"), fb).expect("write arm B csv");
        let mut fd = String::from("n_markers,total_rel,viscous_rel,form_rel,closure,total_rel_extrap,form_rel_extrap\n");
        for r in &d {
            fd.push_str(&format!(
                "{},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e}\n",
                r.n_markers, r.total_rel, r.viscous_rel, r.form_rel, r.closure,
                r.total_rel_extrap, r.form_rel_extrap
            ));
        }
        std::fs::write(format!("{outdir}/sphere_drag.csv"), fd).expect("write drag csv");

        let sphere_pass = o_tau1 >= BAND_TAU_ORDER_1PT
            && o_tau2 >= BAND_TAU_ORDER_2PT
            && o_q1 >= BAND_Q_ORDER_1PT
            && o_q2 >= BAND_Q_ORDER_2PT
            && ok_fine
            && ok_dir
            && ok_neg
            && ok_drag;
        j_sphere = Some(format!(
            "{{\n      \"reference\": \"Stokes 1851 creeping flow past a sphere; Lamb 1932 §337, Batchelor §4.9, Landau & Lifshitz §20\",\n      \"reynolds\": {},\n      \"arm_a_m\": {},\n      \"arm_a_tau_err_1pt\": {},\n      \"arm_a_tau_err_2pt\": {},\n      \"arm_a_tau_err_2pt_predicted\": {},\n      \"arm_a_q_err_1pt\": {},\n      \"arm_a_q_err_2pt\": {},\n      \"order_tau_1pt\": {},\n      \"order_tau_1pt_band\": {},\n      \"order_tau_2pt\": {},\n      \"order_tau_2pt_band\": {},\n      \"order_q_1pt\": {},\n      \"order_q_1pt_band\": {},\n      \"order_q_2pt\": {},\n      \"order_q_2pt_band\": {},\n      \"order_p_nearest\": {},\n      \"order_p_extrapolated\": {},\n      \"finest_m\": {},\n      \"finest_tau_err_2pt\": {},\n      \"finest_tau_err_2pt_band\": {},\n      \"shear_direction_err_rad\": {},\n      \"shear_direction_err_rad_band\": {},\n      \"negative_control\": {},\n      \"negative_control_band\": {},\n      \"drag_n_markers\": {},\n      \"drag_total_rel\": {},\n      \"drag_rel_band\": {},\n      \"drag_finest_n\": {},\n      \"drag_finest_total_rel\": {},\n      \"drag_exact_n\": {},\n      \"drag_finest_total_rel_extrapolated\": {},\n      \"drag_finest_form_rel_nearest\": {},\n      \"drag_finest_form_rel_extrapolated\": {},\n      \"arm_b_n_cells\": {},\n      \"arm_b_tau_err_1pt\": {},\n      \"arm_b_tau_err_2pt\": {},\n      \"arm_b_order_tau_1pt\": {},\n      \"arm_b_order_tau_2pt\": {},\n      \"arm_b_gated\": false,\n      \"pass\": {}\n    }}",
            json_f64(s.reynolds()),
            json_list_usize(&a.iter().map(|r| r.m).collect::<Vec<_>>()),
            json_list_f64(&a.iter().map(|r| r.tau_err[0]).collect::<Vec<_>>()),
            json_list_f64(&a.iter().map(|r| r.tau_err[1]).collect::<Vec<_>>()),
            json_list_f64(&a.iter().map(|r| r.tau_err_2pt_predicted).collect::<Vec<_>>()),
            json_list_f64(&a.iter().map(|r| r.q_err[0]).collect::<Vec<_>>()),
            json_list_f64(&a.iter().map(|r| r.q_err[1]).collect::<Vec<_>>()),
            json_f64(o_tau1), json_f64(BAND_TAU_ORDER_1PT),
            json_f64(o_tau2), json_f64(BAND_TAU_ORDER_2PT),
            json_f64(o_q1), json_f64(BAND_Q_ORDER_1PT),
            json_f64(o_q2), json_f64(BAND_Q_ORDER_2PT),
            json_f64(o_pn), json_f64(o_pe),
            fine.m, json_f64(fine.tau_err[1]), json_f64(BAND_TAU_FINEST_2PT),
            json_f64(dir_worst), json_f64(BAND_SHEAR_DIRECTION_RAD),
            json_f64(neg), json_f64(BAND_NEGATIVE_CONTROL),
            json_list_usize(&d.iter().map(|r| r.n_markers).collect::<Vec<_>>()),
            json_list_f64(&d.iter().map(|r| r.total_rel).collect::<Vec<_>>()),
            json_f64(BAND_DRAG_REL),
            dfine.n_markers, json_f64(dfine.total_rel), json_f64(f_tot),
            json_f64(dfine.total_rel_extrap),
            json_f64(dfine.form_rel),
            json_f64(dfine.form_rel_extrap),
            json_list_usize(&b.iter().map(|r| r.n_cells).collect::<Vec<_>>()),
            json_list_f64(&b.iter().map(|r| r.tau_err[0]).collect::<Vec<_>>()),
            json_list_f64(&b.iter().map(|r| r.tau_err[1]).collect::<Vec<_>>()),
            json_f64(b_tau1), json_f64(b_tau2),
            sphere_pass
        ));
    }

    // ── hand-off demo ────────────────────────────────────────────────────────
    if matches!(mode, "all" | "handoff") {
        let (mesh, state) = exact_field_mesh(PROBE_NX, 128, &h);
        let eos = IdealGas::air();
        let sampler = MeshSampler { mesh: &mesh, state: &state, mask: None, eos: &eos };
        // An isothermal wall, so the hand-off carries a heat flux too.
        let base = stations_from_boundary(&mesh, BoundarySide::YLo);
        let stations = WallStations::new(
            base.stations
                .iter()
                .map(|s| WallStation { wall_temperature: Some(T_STAG), ..*s })
                .collect(),
        );
        let o = cell_centre_offsets(&mesh, 1, false, 2);
        let cfg = ProbeConfig::second_order(o[0], o[1], Viscosity::Constant(c.mu));
        let loads = probe_surface(&stations, &sampler, &cfg);
        let path = format!("{outdir}/handoff_example.csv");
        field_efvm_surface::write_surface_loads_csv(&path, &loads).expect("write handoff");
        println!("\n[handoff] wrote {} rows to {path}", loads.loads.len());
        println!(
            "  wetted area = {:.6e} m^2, peak |tau_w| = {:.4} Pa, heat load = {:.4e} W",
            loads.area(),
            loads.peak_shear(),
            loads.heat_load()
        );
        let back = field_efvm_surface::read_surface_loads_csv(&path).expect("read handoff");
        assert_eq!(back.loads.len(), loads.loads.len(), "hand-off did not round-trip");
        println!("  round-tripped {} rows back through the reader", back.loads.len());
        // The round-trip is an `assert_eq!` above, so reaching this line already
        // means it held; recording both counts keeps the index's claim checkable
        // rather than asserted.
        j_handoff = Some(format!(
            "{{\n      \"stations_written\": {},\n      \"stations_read_back\": {},\n      \"wetted_area_m2\": {},\n      \"peak_shear_pa\": {},\n      \"heat_load_w\": {},\n      \"spec_version\": 1,\n      \"pass\": {}\n    }}",
            loads.loads.len(),
            back.loads.len(),
            json_f64(loads.area()),
            json_f64(loads.peak_shear()),
            json_f64(loads.heat_load()),
            back.loads.len() == loads.loads.len()
        ));
    }

    // Only the `all` set writes results.json: a partial run would otherwise
    // overwrite the committed evidence with a file missing whole cases, and
    // `tools/registry.py` treats an absent JSON path as fatal — so a stray
    // `-- probe` would break the index rather than just under-reporting.
    if mode == "all" {
        let json = format!(
            "{{\n  \"case\": \"Hiemenz plane stagnation-point flow (exact similarity solution) +              excess-shear erosion on an analytic Gaussian shear profile\",\n  \"ode\": {},\n               \"probe\": {},\n  \"erosion\": {},\n  \"sphere\": {},\n  \"handoff\": {},\n  \"pass\": {}\n}}\n",
            j_ode.as_deref().unwrap_or("null"),
            j_probe.as_deref().unwrap_or("null"),
            j_erosion.as_deref().unwrap_or("null"),
            j_sphere.as_deref().unwrap_or("null"),
            j_handoff.as_deref().unwrap_or("null"),
            pass
        );
        let rpath = "examples/bench_surface_loads/results.json";
        std::fs::write(rpath, json).expect("write results.json");
        println!("\nwrote {rpath}");
    }

    println!("\n{}", if pass { "RESULT: PASS" } else { "RESULT: FAIL" });
    if !pass {
        std::process::exit(1);
    }
}

fn verdict(ok: bool) -> &'static str {
    if ok {
        "PASS"
    } else {
        "FAIL"
    }
}

// ─── results.json ────────────────────────────────────────────────────────────
//
// `examples/VALIDATION.md` is generated by `tools/registry.py` from
// `bench.toml`, and that generator reads every number a row quotes out of this
// file at generate time — never out of a literal in the fragment. So the gate
// has to *write down* what it measured, next to the band it measured it
// against, or its row cannot exist. Adding a number to the README that is not
// in here is how the old hard-coded index drifted.
//
// Two rules this emitter follows:
//
//   * every gated value is written beside its own band, as a sibling scalar
//     (`order_2pt` / `order_2pt_band`). `band` in a fragment is a JSON *path*,
//     so a band that lives only as a Rust `const` is a band the index cannot
//     see; and `band_py` reads Python, which these bands are not.
//   * a non-finite value serialises as `null`, not as `NaN`. `NaN` is not JSON,
//     and a reader that accepted it would turn the one rung whose steadiness
//     was in doubt (§4.3) into a silent zero.
fn json_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.17e}")
    } else {
        "null".into()
    }
}

fn json_list_f64(xs: &[f64]) -> String {
    format!("[{}]", xs.iter().map(|&v| json_f64(v)).collect::<Vec<_>>().join(", "))
}

fn json_list_usize(xs: &[usize]) -> String {
    format!("[{}]", xs.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(", "))
}
