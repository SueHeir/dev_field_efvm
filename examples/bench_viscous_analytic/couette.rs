//! **Case B of `bench_viscous_analytic`: steady planar Couette flow.**
//!
//! Two parallel no-slip walls a distance `H` apart in relative motion: the lower
//! wall at rest, the upper translating in its own plane at `U`. With
//! `∂/∂x = ∂/∂z = 0`, `v = w = 0`, uniform pressure and constant `μ`, the
//! momentum equation reduces to `d²u/dy² = 0` and the exact solution is
//!
//! ```text
//!   u(y) = U · y / H ,            τ = μ du/dy = μ U / H  (constant in y).
//! ```
//!
//! See README Sec. 2 for provenance. This is **the** gate that pins the sign and
//! magnitude of the x-momentum viscous flux, because:
//!
//! * `--mode exact`  initialises the *exact* profile and takes one substep. The
//!   discrete viscous operator must annihilate it (`d²u/dy² = 0`, and the
//!   mirror ghosts of [`MovingNoSlipWall`] reproduce the linear profile
//!   exactly), while the *same stencil's* face flux must equal `+μU/H` at every
//!   face including both walls. That is a direct, time-integration-free read of
//!   the coefficient and the sign, with no post-hoc finite difference on the
//!   interior profile and no fitted constant anywhere.
//! * `--mode relax` starts from rest and relaxes to steady state, so the same
//!   numbers are also checked as the outcome of the full solver loop.
//!
//! **No temperature or wall-heat-flux gate anywhere in this file**, by design
//! (README Sec. 6): the Couette recovery temperature needs an isothermal wall,
//! which this repo does not have.

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    FvMesh,
    BoundarySide, FieldDefaultPlugins, FieldRegistry, MeshScheduleSet, StructuredMesh,
    UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

#[path = "common.rs"]
mod common;
use common::{
    arg_f64, arg_str, arg_usize, assert_reduces_to_noslip, column_face_shear, erfc_self_check,
    jarr, provenance, write_json, MovingNoSlipWall,
};

// ── Case constants (identical gas/transport to Case A) ──────────────────────

const H: f64 = 1.0; // wall separation [m]
const RHO0: f64 = 1.0; // [kg/m³]
const T0: f64 = 300.0; // [K]
const MU: f64 = 1.0; // constant dynamic viscosity [Pa·s] ⇒ ν = 1 m²/s
const U_WALL: f64 = 1.0e-3; // upper-wall speed [m/s] ⇒ M = 2.88e-6

const NX: usize = 3;
const NZ: usize = 1;
const NG: usize = 2;
const CFL: f64 = 0.3;

/// Exact constant wall shear stress `τ = μ U / H` [Pa].
const TAU_EXACT: f64 = MU * U_WALL / H;

/// Slowest viscous relaxation mode of the start-up problem,
/// `τ_relax = H²/(π² ν)` — the `n = 1` mode of the Fourier series for Couette
/// start-up. The `relax` run goes to `tau_mult · τ_relax`, so the remaining
/// transient is `exp(-tau_mult)` of `U` and is reported alongside the measured
/// error rather than assumed negligible.
fn tau_relax() -> f64 {
    H * H / (std::f64::consts::PI.powi(2) * (MU / RHO0))
}

fn exact_u(y: f64) -> f64 {
    U_WALL * y / H
}

// ── RHS probe: what the solver's own Flux phase put in the x-momentum RHS ───

/// Captures `max |rhs.ρu|` over owned cells once, on the first substep, in the
/// `PostFlux` phase — i.e. after `flux_system` (inviscid) and `viscous_system`
/// have both accumulated into `CfdState::rhs` and before anything consumes it.
#[derive(Clone, Copy, Default)]
struct RhsProbe {
    max_abs_rho_u: f64,
    max_abs_rho_v: f64,
    captured: bool,
}

fn rhs_probe_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    mut probe: ResMut<RhsProbe>,
) {
    if probe.captured {
        return;
    }
    let state = reg.expect::<CfdState>("CfdState not registered");
    let [ni, nj, nk] = mesh.dims();
    let (mut mu_, mut mv_) = (0.0f64, 0.0f64);
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                mu_ = mu_.max(state.rhs[c].rho_u.abs());
                mv_ = mv_.max(state.rhs[c].rho_v.abs());
            }
        }
    }
    probe.max_abs_rho_u = mu_;
    probe.max_abs_rho_v = mv_;
    probe.captured = true;
}

// ── App construction ────────────────────────────────────────────────────────

/// The step `cfd_solver::cfl_system` would pick, replicated so every run uses
/// `fixed_dt` and is exactly reproducible.
fn dt_cfl(ny: usize) -> f64 {
    let gas = IdealGas::air();
    let a0 = (gas.gamma * gas.r_gas * T0).sqrt();
    let (dx, dy, dz) = (1.0 / NX as f64, H / ny as f64, 1.0 / NZ as f64);
    let nu = MU / RHO0;
    let lambda = (U_WALL.abs() + a0) / dx
        + a0 / dy
        + a0 / dz
        + 2.0 * nu * (1.0 / (dx * dx) + 1.0 / (dy * dy) + 1.0 / (dz * dz));
    CFL / lambda
}

/// `start_from_exact = true` seeds the exact linear profile; otherwise the gas
/// is quiescent and the moving wall spins the profile up.
fn build_app(ny: usize, dt: f64, start_from_exact: bool) -> App {
    let gas = IdealGas::air();
    let p0 = RHO0 * gas.r_gas * T0;
    let init = move |x: Vec3| {
        let u = if start_from_exact { exact_u(x[1]) } else { 0.0 };
        gas.prim_to_cons(&PrimVar::new(RHO0, u, 0.0, 0.0, p0, T0))
    };

    let mesh = UniformMeshConfig {
        nx: NX,
        ny,
        nz: NZ,
        ng: NG,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, H, 1.0],
        y_edges: None,
        z_edges: None,
    };

    // y-lo: stationary no-slip wall. y-hi: no-slip wall translating at +U in x.
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::YLo, MovingNoSlipWall::new(0.0, 0.0, 0.0))
        .with(BoundarySide::YHi, MovingNoSlipWall::new(U_WALL, 0.0, 0.0))
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: CFL,
            fixed_dt: Some(dt),
            viscous: true,
            muscl: false,
        }));
    app.add_resource(Viscosity::Constant(MU));
    app.add_resource(RhsProbe::default());
    app.add_update_system(rhs_probe_system, MeshScheduleSet::PostFlux);
    app.prepare();
    app
}

struct Measured {
    y: Vec<f64>,
    u: Vec<f64>,
    /// max |u - u_exact| / U over owned cells.
    max_rel: f64,
    /// relative L2 of the same, normalised by U.
    l2_rel: f64,
    /// Same max-norm but against a deliberately wrong viscosity's profile
    /// (which for Couette is the profile for a wrong *wall speed*, so the
    /// discriminating control here is on τ, below — recorded for completeness).
    all_positive: bool,
    monotone: bool,
    mach_max: f64,
    dt_max_k: f64,
    face_y: Vec<f64>,
    face_tau: Vec<f64>,
    tau_lo: f64,
    tau_hi: f64,
    tau_max_rel_dev: f64,
}

fn measure(app: &App) -> Measured {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let visc = *app.get_resource_ref::<Viscosity>().unwrap();
    let gas = IdealGas::air();
    assert!(
        state.u.iter().all(|c| c.rho.is_finite() && c.rho > 0.0),
        "Couette state went non-physical",
    );

    let [ni, nj, nk] = mesh.dims();
    let (mut mach, mut dtk) = (0.0f64, 0.0f64);
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                let p = gas.cons_to_prim(&state.u[c]);
                let v = (p.u * p.u + p.v * p.v + p.w * p.w).sqrt();
                mach = mach.max(v / gas.sound_speed(&state.u[c]));
                dtk = dtk.max((p.t - T0).abs());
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
    let mut max_rel = 0.0f64;
    let mut sq = 0.0f64;
    for i in 0..nj {
        let e = (u[i] - exact_u(y[i])) / U_WALL;
        max_rel = max_rel.max(e.abs());
        sq += e * e;
    }
    let l2_rel = (sq / nj as f64).sqrt();
    let all_positive = u.iter().all(|&v| v > 0.0);
    let monotone = (1..nj).all(|i| u[i] > u[i - 1]);

    let faces = column_face_shear(&*mesh, &state.u, &gas, &visc, im, km);
    let face_y: Vec<f64> = faces.iter().map(|f| f.y).collect();
    let face_tau: Vec<f64> = faces.iter().map(|f| f.tau).collect();
    let tau_lo = face_tau[0];
    let tau_hi = face_tau[face_tau.len() - 1];
    let tau_max_rel_dev = face_tau
        .iter()
        .map(|t| ((t - TAU_EXACT) / TAU_EXACT).abs())
        .fold(0.0f64, f64::max);

    Measured {
        y,
        u,
        max_rel,
        l2_rel,
        all_positive,
        monotone,
        mach_max: mach,
        dt_max_k: dtk,
        face_y,
        face_tau,
        tau_lo,
        tau_hi,
        tau_max_rel_dev,
    }
}

fn measured_json(m: &Measured) -> String {
    format!(
        "  \"max_rel_vel_err\": {:.17e},\n  \"l2_rel_vel_err\": {:.17e},\n  \
         \"all_u_positive\": {},\n  \"u_monotone_increasing\": {},\n  \
         \"mach_max\": {:.6e},\n  \"dT_max_K\": {:.6e},\n  \
         \"tau_exact_Pa\": {:.17e},\n  \"tau_wall_lo_Pa\": {:.17e},\n  \
         \"tau_wall_hi_Pa\": {:.17e},\n  \"tau_lo_rel_err\": {:.17e},\n  \
         \"tau_hi_rel_err\": {:.17e},\n  \"tau_max_rel_dev_all_faces\": {:.17e},\n  \
         \"tau_lo_sign_positive\": {},\n  \"tau_hi_sign_positive\": {},\n  \
         \"control_tau_vs_1p5mu_rel_err\": {:.17e},\n  \
         \"control_tau_vs_sign_flipped_rel_err\": {:.17e},\n  \
         \"y\": {},\n  \"u\": {},\n  \"u_exact\": {},\n  \
         \"face_y\": {},\n  \"face_tau_Pa\": {}",
        m.max_rel,
        m.l2_rel,
        m.all_positive,
        m.monotone,
        m.mach_max,
        m.dt_max_k,
        TAU_EXACT,
        m.tau_lo,
        m.tau_hi,
        (m.tau_lo - TAU_EXACT) / TAU_EXACT,
        (m.tau_hi - TAU_EXACT) / TAU_EXACT,
        m.tau_max_rel_dev,
        m.tau_lo > 0.0,
        m.tau_hi > 0.0,
        // Negative control 1: the band must reject a 1.5x-wrong viscosity.
        ((m.tau_lo - 1.5 * TAU_EXACT) / (1.5 * TAU_EXACT)).abs(),
        // Negative control 2: the band must reject a sign-flipped viscous flux.
        ((m.tau_lo + TAU_EXACT) / TAU_EXACT).abs(),
        jarr(&m.y),
        jarr(&m.u),
        jarr(&m.y.iter().map(|&y| exact_u(y)).collect::<Vec<_>>()),
        jarr(&m.face_y),
        jarr(&m.face_tau),
    )
}

fn main() {
    let t_start = std::time::Instant::now();
    let mode = arg_str("mode").unwrap_or_else(|| "relax".into());
    let ny = arg_usize("ny", 64);
    let max_seconds = arg_f64("max-seconds", 1200.0);
    let deadline = t_start + std::time::Duration::from_secs_f64(max_seconds);
    let mut stop_reason = "complete";
    let out = arg_str("out").unwrap_or_else(|| {
        format!("examples/bench_viscous_analytic/out/json/couette_{mode}_ny{ny}.json")
    });
    let gas = IdealGas::air();
    let a0 = (gas.gamma * gas.r_gas * T0).sqrt();

    let _ = erfc_self_check(); // shared reference module must be sound
    let noslip_delta = assert_reduces_to_noslip(&gas);

    let dt = dt_cfl(ny);
    let head = format!(
        "  \"case\": \"couette_planar\",\n  \"mode\": {mode:?},\n  {prov},\n  \
         \"constants\": {{\n    \"H_m\": {H:.17e}, \"rho0_kg_m3\": {RHO0:.17e}, \
         \"T0_K\": {T0:.17e}, \"mu_Pa_s\": {MU:.17e}, \"nu_m2_s\": {nu:.17e}, \
         \"U_wall_m_s\": {U_WALL:.17e}, \"a0_m_s\": {a0:.17e}, \
         \"mach_wall\": {mw:.17e}, \"Re_H\": {re:.17e}, \"cfl\": {CFL:.17e},\n    \
         \"tau_exact_Pa\": {TAU_EXACT:.17e}, \"tau_relax_s\": {tr:.17e}\n  }},\n  \
         \"ny\": {ny},\n  \"dy_m\": {dy:.17e},\n  \"dt_s\": {dt:.17e},\n  \
         \"re_cell\": {rec:.6e},\n  \"movingwall_vs_shipped_noslip_rel\": {noslip_delta:.6e}",
        prov = provenance(),
        nu = MU / RHO0,
        mw = U_WALL / a0,
        re = RHO0 * U_WALL * H / MU,
        tr = tau_relax(),
        dy = H / ny as f64,
        rec = RHO0 * U_WALL * (H / ny as f64) / MU,
    );

    match mode.as_str() {
        // ── Relax from rest to steady state ─────────────────────────────────
        "relax" => {
            let tau_mult = arg_f64("tau-mult", 16.0);
            let t_final = tau_mult * tau_relax();
            let nsteps = (t_final / dt).ceil() as usize;
            let mut app = build_app(ny, dt, false);
            let mut guard = 0usize;
            while app.get_resource_ref::<SolverState>().unwrap().step < nsteps as u64 {
                if std::time::Instant::now() >= deadline {
                    stop_reason = "wall_clock_cap";
                    break;
                }
                app.run();
                guard += 1;
                assert!(guard < 200 * nsteps + 10_000, "solver not completing steps");
            }
            let s = app.get_resource_ref::<SolverState>().unwrap();
            let (t_now, step) = (s.time, s.step);
            drop(s);
            let m = measure(&app);
            let residual = (-t_now / tau_relax()).exp();
            let body = format!(
                "{head},\n  \"tau_mult\": {tau_mult:.17e},\n  \
                 \"t_final_s\": {t_now:.17e},\n  \"steps\": {step},\n  \
                 \"transient_residual_exp_minus_t_over_tau\": {residual:.6e},\n\
{meas},\n  \"stop_reason\": {sr:?},\n  \"max_seconds\": {max_seconds:.1},\n  \
                 \"wall_seconds\": {ws:.3}",
                sr = stop_reason,
                meas = measured_json(&m),
                ws = t_start.elapsed().as_secs_f64(),
            );
            println!("{}", write_json(&out, &body));
        }

        // ── Exact-profile IC, one substep: the pure-discretisation read ─────
        "exact" => {
            let mut app = build_app(ny, dt, true);
            // Exactly one substep: Boundary fills ghosts, Flux accumulates the
            // inviscid + viscous RHS, PostFlux captures it.
            app.run();
            let probe = *app.get_resource_ref::<RhsProbe>().unwrap();
            assert!(probe.captured, "RhsProbe never ran — PostFlux not scheduled");
            let m = measure(&app);
            // Scale against which the residual is judged: the x-momentum RHS a
            // genuinely curved profile of the same amplitude would carry.
            let rhs_scale = MU * U_WALL / (H * H);
            let body = format!(
                "{head},\n  \"rhs_scale_mu_U_over_H2\": {rhs_scale:.17e},\n  \
                 \"max_abs_rhs_rho_u\": {ru:.17e},\n  \
                 \"max_abs_rhs_rho_u_over_scale\": {rur:.17e},\n  \
                 \"max_abs_rhs_rho_v\": {rv:.17e},\n\
{meas},\n  \"stop_reason\": {sr:?},\n  \"max_seconds\": {max_seconds:.1},\n  \
                 \"wall_seconds\": {ws:.3}",
                sr = stop_reason,
                ru = probe.max_abs_rho_u,
                rur = probe.max_abs_rho_u / rhs_scale,
                rv = probe.max_abs_rho_v,
                meas = measured_json(&m),
                ws = t_start.elapsed().as_secs_f64(),
            );
            println!("{}", write_json(&out, &body));
        }

        other => panic!("unknown --mode {other:?}; want relax | exact"),
    }
}
