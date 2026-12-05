//! **Stokes' first problem** — an impulsively started no-slip wall beneath
//! initially quiescent low-Mach gas, against the closed form
//! `u(y,t) = U erfc( y / (2 √(ν t)) )`.
//!
//! This is Case A of the goal `cfd-efvm-stokes-couette-viscous-analytic`, which
//! died on wall clock. It lives in its own directory because that goal's retry,
//! `cfd-efvm-couette-wall-shear-only`, is still working in
//! `examples/bench_viscous_analytic/` and covers steady Couette only.
//!
//! The problem solved:
//!
//! ```text
//!   ρ ∂u/∂t = μ ∂²u/∂y²,        0 < y < ∞,  t > 0
//!   u(0, t) = U   (t > 0),   u(y → ∞, t) = 0,   u(y, 0) = 0
//! ```
//!
//! with closed form
//!
//! ```text
//!   u(y, t) / U = erfc(η),      η = y / (2 √(ν t)),      ν = μ/ρ.
//! ```
//!
//! See `README.md` §2 for the primary-source citation of that solution, its
//! equation number, and the two derived integral constants.
//!
//! Three gated measurements, **all momentum-only**. There is deliberately no
//! temperature gate and no wall-heat-flux gate anywhere in this file; the
//! viscous-heating profile needs the isothermal wall owned by
//! `cfd-efvm-isothermal-wall-heatflux` (README §6).
//!
//! * `--mode profile`   one `(ny, dt)` point; L2 velocity-profile error and the
//!                      full profile at three sample times. Used twice:
//!                      as the 4-level wall-normal ladder (vary `ny`, `dt` from
//!                      the solver's own CFL) and as the time-step ladder
//!                      (fix `ny`, vary `dt`).
//! * `--mode thickness` momentum-thickness growth across a decade in `t`.
//!
//! One process does one ladder level and writes one JSON file, so `sweep.py`
//! can fan the ladder across both Mac minis.

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::CfdState;
use cfd_state::PrimVar;
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;

#[path = "common.rs"]
mod common;
use common::{
    arg_f64, arg_str, arg_usize, assert_reduces_to_noslip, erfc, erfc_self_check, fitted_order,
    jarr, provenance, write_json, MovingNoSlipWall,
};

// ── Case constants (fixed before any run; see README §3) ────────────────────

/// Wall-normal domain height [m]. The far-field boundary is a zero-shear slip
/// wall, so the domain must be tall enough that the diffusion front never
/// reaches it: at the latest sample time `erfc(L/(2√(νT3))) = 5.6e-7`, which
/// every run reports as `u_top_over_U` and which `sweep.py` gates.
const L: f64 = 1.0;
const RHO0: f64 = 1.0; // [kg/m³]
const T0: f64 = 300.0; // [K] ⇒ p0 = ρ R T0, a0 = √(γ R T0)
const MU: f64 = 1.0; // constant dynamic viscosity [Pa·s] ⇒ ν = 1 m²/s
/// Wall speed [m/s]. `M = U/a0 ≈ 2.9e-6`: deep in the incompressible limit, so
/// the incompressible closed form applies. README §5 weakness 1 states the cost.
const U_WALL: f64 = 1.0e-3;

const NX: usize = 3; // ∂/∂x = 0; a few cells suffice, x BCs are zero-gradient
const NZ: usize = 1; // single spanwise cell with slip walls
const NG: usize = 2;

/// CFL used whenever a run is not given an explicit step count.
const CFL: f64 = 0.3;

/// Sample times [s]. Factor-2 spaced so all three are integer multiples of one
/// fixed `dt`, and chosen so the diffusion layer `2√(νt)` is resolved at the
/// coarsest ladder grid at `T1` (9 cells at ny = 64) and still far from the
/// far-field boundary at `T3`.
const T1: f64 = 5.0e-3;
const T2: f64 = 1.0e-2;
const T3: f64 = 2.0e-2;

/// Thickness gate: exactly one decade in `t`, `[T3/10, T3]`.
const TH_LO: f64 = 2.0e-3;
const TH_HI: f64 = 2.0e-2;

// ── Exact solution and its exact integral thicknesses ───────────────────────

/// `u(y,t) = U erfc(y / (2√(ν t)))`.
fn exact_u(y: f64, t: f64, nu: f64) -> f64 {
    U_WALL * erfc(y / (2.0 * (nu * t).sqrt()))
}

/// Exact velocity-integral (displacement) thickness
/// `δ₁ = ∫₀^∞ (u/U) dy = (2/√π) √(νt)`, from `∫₀^∞ erfc(η) dη = 1/√π`.
/// The integral is re-verified numerically by `erfc_self_check`.
const C_DELTA1: f64 = 1.128_379_167_095_512_6; // 2/√π

/// Exact momentum thickness
/// `θ = ∫₀^∞ (u/U)(1 - u/U) dy = 2(√2-1)/√π · √(νt)`,
/// from `∫₀^∞ erfc²(η) dη = (2-√2)/√π`. Also re-verified numerically.
const C_THETA: f64 = 0.467_389_955_460_664_9; // 2(√2 - 1)/√π

// ── Mesh / app construction ─────────────────────────────────────────────────

/// The CFL-limited step `cfd_solver::cfl_system` would pick on this grid at
/// `t = 0`, replicated here (`inviscid_lambda` over the per-axis spacings, plus
/// the viscous spectral radius `2ν Σ 1/h_i²`) so every run can use `fixed_dt`
/// and land exactly on the sample times. Kept in sync with `cfl_system` as of
/// main @ 9f27474 (the 2026-12-05 CFL correction is already in this formula).
fn dt_cfl(ny: usize) -> f64 {
    let gas = IdealGas::air();
    let a0 = (gas.gamma * gas.r_gas * T0).sqrt();
    let (dx, dy, dz) = (1.0 / NX as f64, L / ny as f64, 1.0 / NZ as f64);
    let nu = MU / RHO0;
    let lambda = (U_WALL.abs() + a0) / dx
        + a0 / dy
        + a0 / dz
        + 2.0 * nu * (1.0 / (dx * dx) + 1.0 / (dy * dy) + 1.0 / (dz * dz));
    CFL / lambda
}

fn build_app(ny: usize, dt: f64) -> App {
    let gas = IdealGas::air();
    let p0 = RHO0 * gas.r_gas * T0;
    // Quiescent everywhere at t = 0; the wall BC does the impulsive start.
    let init = move |_x: Vec3| gas.prim_to_cons(&PrimVar::new(RHO0, 0.0, 0.0, 0.0, p0, T0));

    let mesh = UniformMeshConfig {
        nx: NX,
        ny,
        nz: NZ,
        ng: NG,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, L, 1.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    // y-lo: the impulsively started wall, moving at +U in x.
    // y-hi: zero-shear slip (free-stream side). Gated to be unreached.
    // x:    zero-gradient (default SupersonicOutflow) — exact, since ∂/∂x = 0.
    // z:    slip, single spanwise cell ⇒ the z-Laplacian of u is exactly zero.
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::YLo, MovingNoSlipWall::new(U_WALL, 0.0, 0.0))
        .with(BoundarySide::YHi, SlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        // HLLC, not Rusanov. Rusanov's tangential dissipation on a y face is
        // ~ ½ρa Δy, i.e. an artificial viscosity of 174·Δy Pa·s against a
        // physical μ of 1 — larger than the physics at every grid in this
        // ladder. HLLC advects the tangential component with the contact speed
        // S*, which vanishes with the normal velocity, so it adds essentially
        // none. README §5 weakness 3.
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: CFL,
            fixed_dt: Some(dt),
            viscous: true,
        }));
    app.add_resource(Viscosity::Constant(MU));
    app.prepare();
    app
}

/// `(time, step)` from the solver clock.
fn clock(app: &App) -> (f64, u64) {
    let s = app.get_resource_ref::<SolverState>().unwrap();
    (s.time, s.step)
}

/// Advance until the solver has completed exactly `target_step` full steps, or
/// until the wall clock `deadline` passes. Returns `true` only if the target was
/// reached: a run cut short by the cap is `INCOMPLETE`, never a PASS, and
/// `sweep.py` enforces that from `stop_reason`.
fn run_to_step(app: &mut App, target_step: u64, deadline: std::time::Instant) -> bool {
    let mut guard = 0usize;
    while clock(app).1 < target_step {
        if std::time::Instant::now() >= deadline {
            return false;
        }
        app.run();
        guard += 1;
        assert!(
            guard < 4 * target_step as usize + 10_000,
            "solver is not completing steps (stuck at {:?})",
            clock(app)
        );
    }
    true
}

/// The owned `(y, u)` column at mid-x, mid-z, plus the compressibility
/// diagnostics that justify comparing against an incompressible closed form.
struct Column {
    y: Vec<f64>,
    u: Vec<f64>,
    /// Largest |velocity|/a over all owned cells.
    mach_max: f64,
    /// Temperature excursion from T0 over all owned cells [K].
    dt_max: f64,
    /// Largest relative density excursion from RHO0.
    drho_rel_max: f64,
}

fn sample_column(app: &App) -> Column {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let gas = IdealGas::air();
    let [ni, nj, nk] = mesh.dims();
    assert!(
        state.u.iter().all(|c| c.rho.is_finite() && c.rho > 0.0),
        "state went non-physical",
    );
    let (mut mach_max, mut dt_max, mut drho) = (0.0f64, 0.0f64, 0.0f64);
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                let p = gas.cons_to_prim(&state.u[c]);
                let v = (p.u * p.u + p.v * p.v + p.w * p.w).sqrt();
                mach_max = mach_max.max(v / gas.sound_speed(&state.u[c]));
                dt_max = dt_max.max((p.t - T0).abs());
                drho = drho.max(((p.rho - RHO0) / RHO0).abs());
            }
        }
    }
    let (im, km) = (NX / 2, NZ / 2);
    let mut y = Vec::with_capacity(nj);
    let mut u = Vec::with_capacity(nj);
    for j in 0..nj {
        let c = mesh.idx(im, j, km);
        y.push(mesh.cell_centroid(c)[1]);
        u.push(state.u[c].rho_u / state.u[c].rho);
    }
    Column {
        y,
        u,
        mach_max,
        dt_max,
        drho_rel_max: drho,
    }
}

/// Grid-normalised relative L2 and max-norm errors of a sampled profile against
/// the closed form at time `t`, both normalised by `U`. The L2 is the RMS over
/// owned cells, i.e. `‖e‖₂ / (√L · U)` on a uniform grid — a consistent discrete
/// approximation of the continuous L2 norm at every ladder level.
fn profile_errors(col: &Column, t: f64, nu: f64) -> (f64, f64) {
    let mut sum = 0.0;
    let mut mx = 0.0f64;
    for i in 0..col.y.len() {
        let e = col.u[i] - exact_u(col.y[i], t, nu);
        sum += e * e;
        mx = mx.max(e.abs());
    }
    ((sum / col.y.len() as f64).sqrt() / U_WALL, mx / U_WALL)
}

/// Midpoint-rule integral thicknesses `(δ₁, θ)` from a uniform column.
fn thicknesses(col: &Column) -> (f64, f64) {
    let dy = L / col.y.len() as f64;
    let d1: f64 = col.u.iter().map(|u| u / U_WALL).sum::<f64>() * dy;
    let th: f64 = col
        .u
        .iter()
        .map(|u| (u / U_WALL) * (1.0 - u / U_WALL))
        .sum::<f64>()
        * dy;
    (d1, th)
}

fn main() {
    let t_start = std::time::Instant::now();
    let mode = arg_str("mode").unwrap_or_else(|| "profile".into());
    let max_secs = arg_f64("max-secs", 1500.0);
    let deadline = t_start + std::time::Duration::from_secs_f64(max_secs);
    let mut stop_reason = "complete";
    let nu = MU / RHO0;
    let gas = IdealGas::air();
    let a0 = (gas.gamma * gas.r_gas * T0).sqrt();

    // The analytic reference and the moving-wall BC are validated before any
    // solver number exists. Both panic rather than warn.
    let erfc_report = erfc_self_check();
    let noslip_delta = assert_reduces_to_noslip(&gas);
    let erfc_json: Vec<String> = erfc_report
        .iter()
        .map(|(k, v)| format!("    {k:?}: {v:.6e}"))
        .collect();

    let common_head = format!(
        "  \"case\": \"stokes_first\",\n  \"mode\": {mode:?},\n  {prov},\n  \
         \"constants\": {{\n    \"L_m\": {L:.17e}, \"rho0_kg_m3\": {RHO0:.17e}, \
         \"T0_K\": {T0:.17e}, \"mu_Pa_s\": {MU:.17e}, \"nu_m2_s\": {nu:.17e}, \
         \"U_wall_m_s\": {U_WALL:.17e}, \"a0_m_s\": {a0:.17e}, \
         \"mach_wall\": {mw:.17e}, \"cfl_nominal\": {CFL:.17e},\n    \
         \"nx\": {NX}, \"nz\": {NZ}, \"n_ghost\": {NG},\n    \
         \"C_delta1\": {C_DELTA1:.17e}, \"C_theta\": {C_THETA:.17e},\n    \
         \"t_samples_s\": {ts}, \"t_decade_s\": {td}\n  }},\n  \
         \"reference_self_check\": {{\n{erfc}\n  }},\n  \
         \"movingwall_vs_shipped_noslip_rel\": {noslip_delta:.6e}",
        prov = provenance(),
        mw = U_WALL / a0,
        ts = jarr(&[T1, T2, T3]),
        td = jarr(&[TH_LO, TH_HI]),
        erfc = erfc_json.join(",\n"),
    );

    let out_default = format!("examples/bench_stokes_first/out/json/{mode}.json");
    let out = arg_str("out").unwrap_or(out_default);

    match mode.as_str() {
        // ── One (ny, dt) point, sampled at T1, T2, T3 ───────────────────────
        //
        // Used for BOTH ladders:
        //   spatial: --ny {64,128,256,512}        (dt from dt_cfl(ny))
        //   temporal: --ny 32 --steps-t1 {..}     (dt = T1 / steps_t1)
        "profile" => {
            let ny = arg_usize("ny", 64);
            let dt_max = dt_cfl(ny);
            // Steps to reach T1. T2 = 2·T1 and T3 = 4·T1, so one dt hits all three.
            let n1 = arg_usize("steps-t1", (T1 / dt_max).ceil() as usize);
            let dt = T1 / n1 as f64;
            assert!(n1 >= 1, "--steps-t1 must be >= 1");
            let mut app = build_app(ny, dt);

            let mut rows = Vec::new();
            let mut profiles = Vec::new();
            for mult in [1usize, 2, 4] {
                if !run_to_step(&mut app, (n1 * mult) as u64, deadline) {
                    stop_reason = "wall_clock_cap";
                    break;
                }
                let (t_now, step) = clock(&app);
                let col = sample_column(&app);
                // Evaluate the closed form at the clock the solver actually
                // reached, so fp accumulation in Σdt cannot bias the error.
                let (l2, mx) = profile_errors(&col, t_now, nu);
                let (d1, th) = thicknesses(&col);
                let u_top = col.u[col.u.len() - 1] / U_WALL;
                rows.push(format!(
                    "    {{\"t_target_s\": {tt:.17e}, \"t_actual_s\": {t_now:.17e}, \
                     \"step\": {step}, \"l2_rel\": {l2:.17e}, \"max_rel\": {mx:.17e}, \
                     \"delta1_m\": {d1:.17e}, \"delta1_exact_m\": {d1e:.17e}, \
                     \"theta_m\": {th:.17e}, \"theta_exact_m\": {the:.17e}, \
                     \"u_top_over_U\": {u_top:.6e}, \"erfc_top_exact\": {et:.6e}, \
                     \"mach_max\": {mach:.6e}, \"dT_max_K\": {dtk:.6e}, \
                     \"drho_rel_max\": {dr:.6e}}}",
                    tt = T1 * mult as f64,
                    d1e = C_DELTA1 * (nu * t_now).sqrt(),
                    the = C_THETA * (nu * t_now).sqrt(),
                    et = erfc(L / (2.0 * (nu * t_now).sqrt())),
                    mach = col.mach_max,
                    dtk = col.dt_max,
                    dr = col.drho_rel_max,
                ));
                // Full profile: the temporal ladder needs a self-convergence
                // difference between runs that share this `ny`, so the y/u
                // arrays here are NOT subsampled.
                profiles.push(format!(
                    "    {{\"t_s\": {t_now:.17e}, \"y\": {y}, \"u\": {u}, \"u_exact\": {ue}}}",
                    y = jarr(&col.y),
                    u = jarr(&col.u),
                    ue = jarr(
                        &col.y
                            .iter()
                            .map(|&y| exact_u(y, t_now, nu))
                            .collect::<Vec<_>>()
                    ),
                ));
            }
            let body = format!(
                "{common_head},\n  \"ny\": {ny},\n  \"dy_m\": {dy:.17e},\n  \
                 \"dt_s\": {dt:.17e},\n  \"steps_t1\": {n1},\n  \
                 \"dt_cfl_s\": {dt_max:.17e},\n  \
                 \"cfl_effective\": {cfl_eff:.17e},\n  \
                 \"re_cell\": {rec:.6e},\n  \"samples\": [\n{rows}\n  ],\n  \
                 \"profiles\": [\n{profs}\n  ],\n  \"stop_reason\": {sr:?},\n  \
                 \"max_secs\": {max_secs:.1},\n  \"wall_seconds\": {ws:.3}",
                sr = stop_reason,
                dy = L / ny as f64,
                cfl_eff = CFL * dt / dt_max,
                rec = RHO0 * U_WALL * (L / ny as f64) / MU,
                rows = rows.join(",\n"),
                profs = profiles.join(",\n"),
                ws = t_start.elapsed().as_secs_f64(),
            );
            println!("{}", write_json(&out, &body));
        }

        // ── Momentum-thickness growth over a decade in t ────────────────────
        "thickness" => {
            let ny = arg_usize("ny", 512);
            let n_samples = arg_usize("samples", 9);
            let dt_max = dt_cfl(ny);
            // One dt for the whole run, chosen so TH_LO lands on a whole step.
            let n_lo = (TH_LO / dt_max).ceil() as usize;
            let dt = TH_LO / n_lo as f64;
            let mut app = build_app(ny, dt);

            // Log-spaced targets over exactly one decade [TH_LO, TH_HI],
            // snapped to whole steps.
            let mut targets: Vec<usize> = (0..n_samples)
                .map(|i| {
                    let frac = i as f64 / (n_samples - 1) as f64;
                    let t = TH_LO * (TH_HI / TH_LO).powf(frac);
                    ((t / dt).round() as usize).max(1)
                })
                .collect();
            targets.dedup();

            let mut rows = Vec::new();
            let (mut t_list, mut th_list, mut d1_list) = (Vec::new(), Vec::new(), Vec::new());
            for n in targets {
                if !run_to_step(&mut app, n as u64, deadline) {
                    stop_reason = "wall_clock_cap";
                    break;
                }
                let (t_now, step) = clock(&app);
                let col = sample_column(&app);
                let (d1, th) = thicknesses(&col);
                let (l2, mx) = profile_errors(&col, t_now, nu);
                let the = C_THETA * (nu * t_now).sqrt();
                let d1e = C_DELTA1 * (nu * t_now).sqrt();
                rows.push(format!(
                    "    {{\"step\": {step}, \"t_s\": {t_now:.17e}, \
                     \"theta_m\": {th:.17e}, \"theta_exact_m\": {the:.17e}, \
                     \"theta_ratio\": {thr:.17e}, \"delta1_m\": {d1:.17e}, \
                     \"delta1_exact_m\": {d1e:.17e}, \"delta1_ratio\": {d1r:.17e}, \
                     \"l2_rel\": {l2:.17e}, \"max_rel\": {mx:.17e}, \
                     \"u_top_over_U\": {ut:.6e}, \"mach_max\": {mach:.6e}, \
                     \"dT_max_K\": {dtk:.6e}}}",
                    thr = th / the,
                    d1r = d1 / d1e,
                    ut = col.u[col.u.len() - 1] / U_WALL,
                    mach = col.mach_max,
                    dtk = col.dt_max,
                ));
                t_list.push(t_now);
                th_list.push(th);
                d1_list.push(d1);
            }
            // Fitted exponent of θ(t) and δ₁(t); the closed form gives exactly 1/2.
            let (th_exp, d1_exp) = if t_list.len() >= 2 {
                (
                    fitted_order(&t_list, &th_list),
                    fitted_order(&t_list, &d1_list),
                )
            } else {
                (f64::NAN, f64::NAN)
            };
            let body = format!(
                "{common_head},\n  \"ny\": {ny},\n  \"dy_m\": {dy:.17e},\n  \
                 \"dt_s\": {dt:.17e},\n  \"dt_cfl_s\": {dt_max:.17e},\n  \
                 \"theta_t_exponent\": {th_exp:.17e},\n  \
                 \"delta1_t_exponent\": {d1_exp:.17e},\n  \
                 \"exponent_exact\": 5.0e-1,\n  \
                 \"decade_span\": {span:.6e},\n  \"samples\": [\n{rows}\n  ],\n  \
                 \"stop_reason\": {sr:?},\n  \"max_secs\": {max_secs:.1},\n  \
                 \"wall_seconds\": {ws:.3}",
                sr = stop_reason,
                dy = L / ny as f64,
                span = TH_HI / TH_LO,
                rows = rows.join(",\n"),
                ws = t_start.elapsed().as_secs_f64(),
            );
            println!("{}", write_json(&out, &body));
        }

        other => panic!("unknown --mode {other:?}; want profile | thickness"),
    }

    if stop_reason != "complete" {
        // A truncated run is not a result. Fail loudly so a sweep cannot
        // silently record a PASS from a half-finished ladder level.
        eprintln!("INCOMPLETE: hit the {max_secs:.0} s wall-clock cap before the last sample");
        std::process::exit(3);
    }
}
