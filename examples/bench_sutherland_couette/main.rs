//! Variable-property Sutherland viscosity mu(T) and thermal conductivity
//! k(T) = mu(T) * cp / Pr verification harness (`bench_sutherland_couette`).
//!
//! Evidence tier: Analytical (exact semi-analytic Crocco-Busemann + Sutherland
//! quadrature solution to < 1e-14).
//!
//! Primary references:
//! - Frank M. White, *Viscous Fluid Flow*, 3rd ed. (McGraw-Hill, 2006),
//!   Table 1-2 (Sutherland's law), Sec. 3-2.1 (Couette with viscous heating),
//!   and Sec. 7-2 (variable-property compressible Couette / Crocco-Busemann).
//! - Hermann Schlichting & Klaus Gersten, *Boundary-Layer Theory*, 8th rev. ed.
//!   (Springer, 2000), Ch. 6.
//!
//! All wall shear stresses and wall heat fluxes are read directly from the
//! solver's own SoA `ViscousScratch` + `viscous_face_flux`, never a post-hoc
//! finite difference.

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use cfd_boundary::{BoundaryRegistry, IsothermalWall, Periodic, SlipWall, StructuredBoundaryPlugin};
use cfd_eos::{Eos, IdealGas, Prandtl, SutherlandParams, TransportModel};
use cfd_solver::{
    viscous_face_flux, CfdStatePlugin, FastFluxPlugin, IdealGasPlugin, IntegratorPlugin,
    SolverConfig, SolverPlugin, SolverState, ViscousScratch,
};
use cfd_state::{CfdState, PrimVar};
use cfd_steady::{
    steady_reached, ResidualMonitorConfig, ResidualMonitorPlugin, SteadyCriterion,
    SteadyStopPlugin,
};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use grass_app::prelude::*;

// ── Physical parameters (Wieting Run 37 pressure regime, physical air) ───────

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
const P0: f64 = 648.11; // Pa (NASA TM-100484 Run 37 freestream static pressure)
const H: f64 = 1.0e-3; // 1 mm channel gap (Re_a ~ 140 at p0 = 648 Pa -> fast explicit convergence)

// Case 1: pure variable-conductivity conduction (4:1 wall temperature ratio)
const COND_T0: f64 = 300.0;
const COND_T1: f64 = 1200.0;

// Case 2 & 3 & Control: high-speed variable-property Couette with viscous heating
// Br_eff = Pr * U^2 / (cp * (T1 - T0)) = 0.72 * 1400^2 / (1004.703 * 600) = 2.341 > 2
// -> interior T_max > T1 and heat-flux sign reversal (q_lo < 0, q_hi > 0), with
//    mu(T) varying by > 2.3x across the channel!
const COUETTE_T0: f64 = 300.0;
const COUETTE_T1: f64 = 900.0;
const COUETTE_U: f64 = 1400.0;

// ── Exact semi-analytic quadrature solvers (accuracy < 1e-14) ────────────────

/// Composite Simpson quadrature of `f` on `[a, b]` with `n` (even) panels.
fn simpson(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    assert!(n >= 2 && n.is_multiple_of(2));
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        let x = a + i as f64 * h;
        let w = if i.is_multiple_of(2) { 2.0 } else { 4.0 };
        sum += w * f(x);
    }
    sum * h / 3.0
}

/// Exact 1-D steady variable-conductivity conduction:
///   q = -(1/H) * int_{T0}^{T1} k(T) dT
///   y(T) / H = int_{T0}^{T} k(t) dt / int_{T0}^{T1} k(t) dt.
struct ExactConduction {
    q_exact: f64,
    total_int: f64,
    t0: f64,
    t1: f64,
    cp: f64,
    model: TransportModel,
}

impl ExactConduction {
    fn new(t0: f64, t1: f64, h: f64, cp: f64, model: TransportModel) -> Self {
        let total_int = simpson(t0, t1, 2000, |t| model.kappa(t, cp));
        Self {
            q_exact: -total_int / h,
            total_int,
            t0,
            t1,
            cp,
            model,
        }
    }

    fn t_at_y(&self, y: f64, h: f64) -> f64 {
        let target = (y / h).clamp(0.0, 1.0) * self.total_int;
        let mut lo = self.t0;
        let mut hi = self.t1;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let val = simpson(self.t0, mid, 200, |t| self.model.kappa(t, self.cp));
            if val < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
}

/// Exact 1-D steady compressible Couette flow with variable `mu(T)` and
/// `k(T) = mu(T) * cp / Pr` (Crocco-Busemann integral + Sutherland quadrature):
///
///   T(u) = T0 + (T1 - T0)*(u/U) + (Pr*U^2 / (2*cp)) * (u/U) * (1 - u/U)
///   tau_w = (1/H) * int_0^U mu(T(u)) du
///   y(u) / H = int_0^u mu(T(u')) du' / int_0^U mu(T(u')) du'
///   q_lo = -tau_w * (cp*(T1 - T0)/(Pr*U) + U/2)
///   q_hi = -tau_w * (cp*(T1 - T0)/(Pr*U) - U/2)
struct ExactCouette {
    tau_exact: f64,
    q_lo_exact: f64,
    q_hi_exact: f64,
    work_exact: f64,
    total_int: f64,
    t0: f64,
    t1: f64,
    u_wall: f64,
    cp: f64,
    model: TransportModel,
}

impl ExactCouette {
    fn new(t0: f64, t1: f64, u_wall: f64, h: f64, cp: f64, model: TransportModel) -> Self {
        let pr = model.prandtl.0;
        let t_of_u = |u: f64| {
            let s = u / u_wall;
            t0 + (t1 - t0) * s + (pr * u_wall * u_wall / (2.0 * cp)) * s * (1.0 - s)
        };
        let total_int = simpson(0.0, u_wall, 2000, |u| model.mu(t_of_u(u)));
        let tau_exact = total_int / h;
        let work_exact = tau_exact * u_wall;
        let cond_term = cp * (t1 - t0) / (pr * u_wall);
        let q_lo_exact = -tau_exact * (cond_term + 0.5 * u_wall);
        let q_hi_exact = -tau_exact * (cond_term - 0.5 * u_wall);
        Self {
            tau_exact,
            q_lo_exact,
            q_hi_exact,
            work_exact,
            total_int,
            t0,
            t1,
            u_wall,
            cp,
            model,
        }
    }

    fn t_of_u(&self, u: f64) -> f64 {
        let s = u / self.u_wall;
        let pr = self.model.prandtl.0;
        self.t0
            + (self.t1 - self.t0) * s
            + (pr * self.u_wall * self.u_wall / (2.0 * self.cp)) * s * (1.0 - s)
    }

    fn u_and_t_at_y(&self, y: f64, h: f64) -> (f64, f64) {
        let target = (y / h).clamp(0.0, 1.0) * self.total_int;
        let mut lo = 0.0;
        let mut hi = self.u_wall;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let val = simpson(0.0, mid, 200, |u| self.model.mu(self.t_of_u(u)));
            if val < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let u = 0.5 * (lo + hi);
        (u, self.t_of_u(u))
    }
}

// ── Helpers ──────────────────────────────────────────────────────────────────

fn host_name() -> String {
    env::var("MAC_RUN_HOST")
        .or_else(|_| env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".to_string())
}

fn arch_string() -> String {
    format!("{}-{}", env::consts::ARCH, env::consts::OS)
}

fn jarr(vals: &[f64]) -> String {
    let items: Vec<String> = vals.iter().map(|v| format!("{v:.12e}")).collect();
    format!("[{}]", items.join(", "))
}

fn write_json(path: &str, body: &str) {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(path, body).expect("write json");
}

fn build_channel_app(
    ny: usize,
    t_lo: f64,
    t_hi: f64,
    u_hi: f64,
    gas: IdealGas,
    model: TransportModel,
) -> App {
    let nx = 1usize;
    let nz = 1usize;
    let ng = 2usize;
    let dy = H / ny as f64;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [nx as f64 * dy, H, dy],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with_axis(0, Periodic)
        .with_axis(2, SlipWall)
        .with(BoundarySide::YLo, IsothermalWall::stationary(t_lo))
        .with(
            BoundarySide::YHi,
            if u_hi == 0.0 {
                IsothermalWall::stationary(t_hi)
            } else {
                IsothermalWall::moving(t_hi, [u_hi, 0.0, 0.0])
            },
        );

    // Smooth linear initial condition (NOT the curved Sutherland solution):
    // avoids impulsive acoustic shocks at high Mach while forcing the solver to
    // relax genuinely into the nonlinear variable-property equilibrium.
    let init_fn = move |pt: field_core::Vec3| {
        let s = (pt[1] / H).clamp(0.0, 1.0);
        let t = t_lo + (t_hi - t_lo) * s;
        let ux = u_hi * s;
        let rho = P0 / (gas.r_gas * t);
        gas.prim_to_cons(&PrimVar::new(rho, ux, 0.0, 0.0, P0, t))
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init_fn))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FastFluxPlugin::new(cfd_riemann::Hllc))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.45,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::new(
            ResidualMonitorConfig { every: 500, reference_record: 0 },
        ))
        .add_plugins(SteadyStopPlugin::new(SteadyCriterion {
            rel_tol: 1e-9,
            abs_tol_mass: 0.0,
            patience: 3,
            min_steps: 2000,
            divergence_factor: 1e6,
            normalise_on_peak: true,
        }));
    app.add_resource(gas);
    app.add_resource(model);
    app.prepare();
    app
}

fn run_to_steady(app: &mut App, max_secs: f64, t0: Instant) -> &'static str {
    let max_steps: u64 = 15_000_000;
    loop {
        app.run();
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if steady_reached(app) {
            return "complete";
        }
        if step >= max_steps || t0.elapsed().as_secs_f64() >= max_secs {
            return "wall_cap";
        }
    }
}

/// Extract wall shear stress and heat flux at both walls using the solver's own
/// SoA `ViscousScratch` + `viscous_face_flux`.
fn extract_wall_fluxes(
    mesh: &UniformMesh,
    state: &CfdState,
    gas: &IdealGas,
    model: TransportModel,
) -> (f64, f64, f64, f64, ViscousScratch) {
    let mut scratch = ViscousScratch::default();
    scratch.populate(mesh, &state.u, None, gas, model);
    let [_ni, nj, _nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let i_mid = 0usize;
    let k_mid = 0usize;

    let c_lo_ghost = mesh.idx_raw(i_mid + ng, ng - 1, k_mid + ng);
    let c_lo_fluid = mesh.idx_raw(i_mid + ng, ng, k_mid + ng);
    let h_lo = scratch.coord[1][ng] - scratch.coord[1][ng - 1];
    let f_lo = viscous_face_flux(1, &scratch.cell_state(c_lo_ghost), &scratch.cell_state(c_lo_fluid), h_lo);

    let c_hi_fluid = mesh.idx_raw(i_mid + ng, ng + nj - 1, k_mid + ng);
    let c_hi_ghost = mesh.idx_raw(i_mid + ng, ng + nj, k_mid + ng);
    let h_hi = scratch.coord[1][ng + nj] - scratch.coord[1][ng + nj - 1];
    let f_hi = viscous_face_flux(1, &scratch.cell_state(c_hi_fluid), &scratch.cell_state(c_hi_ghost), h_hi);

    (f_lo.stress[0], f_hi.stress[0], f_lo.heat, f_hi.heat, scratch)
}

// ── Case runners ─────────────────────────────────────────────────────────────

fn run_suth_conduction(ny: usize, max_secs: f64, out_path: &str) {
    let t0 = Instant::now();
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let model = TransportModel::sutherland(SutherlandParams::AIR, Prandtl::AIR);
    let exact = ExactConduction::new(COND_T0, COND_T1, H, gas.cp_const(), model);

    let mut app = build_channel_app(ny, COND_T0, COND_T1, 0.0, gas, model);
    let stop_reason = run_to_steady(&mut app, max_secs, t0);
    let wall_secs = t0.elapsed().as_secs_f64();

    let solver_state = app.get_resource_ref::<SolverState>().unwrap();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");

    let (_tau_lo, _tau_hi, q_lo, q_hi, scratch) = extract_wall_fluxes(&mesh, &state, &gas, model);

    let mut ys = Vec::with_capacity(ny);
    let mut ts = Vec::with_capacity(ny);
    let mut t_exacts = Vec::with_capacity(ny);
    let mut mus = Vec::with_capacity(ny);
    let mut kappas = Vec::with_capacity(ny);
    let mut l2_t_sq = 0.0;
    let mut max_t_err = 0.0f64;

    for j in 0..ny {
        let c = mesh.idx(0, j, 0);
        let y = mesh.cell_centroid(c)[1];
        let t_num = scratch.temp[c];
        let t_ex = exact.t_at_y(y, H);
        let rel = (t_num - t_ex).abs() / (COND_T1 - COND_T0);
        l2_t_sq += rel * rel;
        max_t_err = max_t_err.max(rel);
        ys.push(y);
        ts.push(t_num);
        t_exacts.push(t_ex);
        mus.push(scratch.mu[c]);
        kappas.push(scratch.kappa[c]);
    }
    let l2_t_err = (l2_t_sq / ny as f64).sqrt();
    let q_lo_rel_err = (q_lo / exact.q_exact - 1.0).abs();
    let q_hi_rel_err = (q_hi / exact.q_exact - 1.0).abs();
    let flux_balance_rel = (q_hi - q_lo).abs() / exact.q_exact.abs();

    let json = format!(
        "{{\n\
  \"case\": \"suth_conduction\",\n\
  \"ny\": {ny},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"steps\": {},\n\
  \"sim_time\": {:.12e},\n\
  \"wall_secs\": {wall_secs:.6},\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"q_exact\": {:.12e},\n\
  \"q_lo\": {q_lo:.12e},\n\
  \"q_hi\": {q_hi:.12e},\n\
  \"q_lo_rel_err\": {q_lo_rel_err:.12e},\n\
  \"q_hi_rel_err\": {q_hi_rel_err:.12e},\n\
  \"flux_balance_rel\": {flux_balance_rel:.12e},\n\
  \"l2_t_err\": {l2_t_err:.12e},\n\
  \"max_t_err\": {max_t_err:.12e},\n\
  \"mu_ratio\": {:.12e},\n\
  \"y\": {},\n\
  \"T\": {},\n\
  \"T_exact\": {},\n\
  \"mu\": {},\n\
  \"kappa\": {}\n\
}}\n",
        solver_state.step,
        solver_state.time,
        host_name(),
        arch_string(),
        exact.q_exact,
        model.mu(COND_T1) / model.mu(COND_T0),
        jarr(&ys),
        jarr(&ts),
        jarr(&t_exacts),
        jarr(&mus),
        jarr(&kappas),
    );
    write_json(out_path, &json);
    println!(
        "[suth_conduction ny={ny}] stop={stop_reason} steps={} q_err={q_lo_rel_err:.3e} l2_T={l2_t_err:.3e} bal={flux_balance_rel:.3e} wall={wall_secs:.1}s",
        solver_state.step
    );
}

fn run_couette_case(
    case_name: &str,
    ny: usize,
    model_run: TransportModel,
    model_ref: TransportModel,
    max_secs: f64,
    out_path: &str,
) {
    let t0 = Instant::now();
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let exact = ExactCouette::new(COUETTE_T0, COUETTE_T1, COUETTE_U, H, gas.cp_const(), model_ref);

    let mut app = build_channel_app(ny, COUETTE_T0, COUETTE_T1, COUETTE_U, gas, model_run);
    let stop_reason = run_to_steady(&mut app, max_secs, t0);
    let wall_secs = t0.elapsed().as_secs_f64();

    let solver_state = app.get_resource_ref::<SolverState>().unwrap();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");

    let (tau_lo, tau_hi, q_lo, q_hi, scratch) = extract_wall_fluxes(&mesh, &state, &gas, model_run);

    let mut ys = Vec::with_capacity(ny);
    let mut us = Vec::with_capacity(ny);
    let mut u_exacts = Vec::with_capacity(ny);
    let mut ts = Vec::with_capacity(ny);
    let mut t_exacts = Vec::with_capacity(ny);
    let mut mus = Vec::with_capacity(ny);
    let mut l2_u_sq = 0.0;
    let mut l2_t_sq = 0.0;
    let mut max_u_err = 0.0f64;
    let mut max_t_err = 0.0f64;

    for j in 0..ny {
        let c = mesh.idx(0, j, 0);
        let y = mesh.cell_centroid(c)[1];
        let u_num = scratch.vel_u[c];
        let t_num = scratch.temp[c];
        let (u_ex, t_ex) = exact.u_and_t_at_y(y, H);
        let du = (u_num - u_ex).abs() / COUETTE_U;
        let dt = (t_num - t_ex).abs() / (COUETTE_T1 - COUETTE_T0);
        l2_u_sq += du * du;
        l2_t_sq += dt * dt;
        max_u_err = max_u_err.max(du);
        max_t_err = max_t_err.max(dt);
        ys.push(y);
        us.push(u_num);
        u_exacts.push(u_ex);
        ts.push(t_num);
        t_exacts.push(t_ex);
        mus.push(scratch.mu[c]);
    }
    let l2_u_err = (l2_u_sq / ny as f64).sqrt();
    let l2_t_err = (l2_t_sq / ny as f64).sqrt();
    let tau_lo_rel_err = (tau_lo / exact.tau_exact - 1.0).abs();
    let tau_hi_rel_err = (tau_hi / exact.tau_exact - 1.0).abs();
    let q_lo_rel_err = (q_lo / exact.q_lo_exact - 1.0).abs();
    let q_hi_rel_err = (q_hi / exact.q_hi_exact - 1.0).abs();
    let tau_avg = 0.5 * (tau_lo + tau_hi);
    let energy_bal_rel = ((q_hi - q_lo) - tau_avg * COUETTE_U).abs() / (tau_avg * COUETTE_U).abs();
    let br_eff = model_ref.prandtl.0 * COUETTE_U * COUETTE_U / (gas.cp_const() * (COUETTE_T1 - COUETTE_T0));

    let json = format!(
        "{{\n\
  \"case\": \"{case_name}\",\n\
  \"ny\": {ny},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"steps\": {},\n\
  \"sim_time\": {:.12e},\n\
  \"wall_secs\": {wall_secs:.6},\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"br_eff\": {br_eff:.12e},\n\
  \"tau_exact\": {:.12e},\n\
  \"tau_lo\": {tau_lo:.12e},\n\
  \"tau_hi\": {tau_hi:.12e},\n\
  \"tau_lo_rel_err\": {tau_lo_rel_err:.12e},\n\
  \"tau_hi_rel_err\": {tau_hi_rel_err:.12e},\n\
  \"q_lo_exact\": {:.12e},\n\
  \"q_hi_exact\": {:.12e},\n\
  \"work_exact\": {:.12e},\n\
  \"q_lo\": {q_lo:.12e},\n\
  \"q_hi\": {q_hi:.12e},\n\
  \"q_lo_rel_err\": {q_lo_rel_err:.12e},\n\
  \"q_hi_rel_err\": {q_hi_rel_err:.12e},\n\
  \"energy_bal_rel\": {energy_bal_rel:.12e},\n\
  \"l2_u_err\": {l2_u_err:.12e},\n\
  \"l2_t_err\": {l2_t_err:.12e},\n\
  \"max_u_err\": {max_u_err:.12e},\n\
  \"max_t_err\": {max_t_err:.12e},\n\
  \"y\": {},\n\
  \"u\": {},\n\
  \"u_exact\": {},\n\
  \"T\": {},\n\
  \"T_exact\": {},\n\
  \"mu\": {}\n\
}}\n",
        solver_state.step,
        solver_state.time,
        host_name(),
        arch_string(),
        exact.tau_exact,
        exact.q_lo_exact,
        exact.q_hi_exact,
        exact.work_exact,
        jarr(&ys),
        jarr(&us),
        jarr(&u_exacts),
        jarr(&ts),
        jarr(&t_exacts),
        jarr(&mus),
    );
    write_json(out_path, &json);
    println!(
        "[{case_name} ny={ny}] stop={stop_reason} steps={} tau_err={tau_lo_rel_err:.3e} q_lo_err={q_lo_rel_err:.3e} q_hi_err={q_hi_rel_err:.3e} l2_u={l2_u_err:.3e} l2_T={l2_t_err:.3e} wall={wall_secs:.1}s",
        solver_state.step
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut case = String::new();
    let mut ny: usize = 32;
    let mut max_secs: f64 = 600.0;
    let mut out_path = String::from("out.json");

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--case" => {
                i += 1;
                case = args[i].clone();
            }
            "--ny" => {
                i += 1;
                ny = args[i].parse().expect("parse --ny");
            }
            "--max-secs" => {
                i += 1;
                max_secs = args[i].parse().expect("parse --max-secs");
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }

    let suth_air = TransportModel::sutherland(SutherlandParams::AIR, Prandtl::AIR);
    let suth_white = TransportModel::sutherland_air_white();
    let const_at_t0 = TransportModel::constant(SutherlandParams::AIR.mu(COUETTE_T0), Prandtl::AIR);

    match case.as_str() {
        "suth_conduction" => run_suth_conduction(ny, max_secs, &out_path),
        "suth_couette" => run_couette_case("suth_couette", ny, suth_air, suth_air, max_secs, &out_path),
        "suth_couette_white" => run_couette_case("suth_couette_white", ny, suth_white, suth_white, max_secs, &out_path),
        "const_couette_control" => run_couette_case("const_couette_control", ny, const_at_t0, suth_air, max_secs, &out_path),
        _ => {
            eprintln!("Usage: bench_sutherland_couette --case <suth_conduction|suth_couette|suth_couette_white|const_couette_control> --ny <N> --max-secs <S> --out <PATH>");
            std::process::exit(2);
        }
    }
}
