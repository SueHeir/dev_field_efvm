//! `bench_radiative_eq_wall`: analytical 1-D conduction–radiation verification
//! gate for `cfd_boundary::RadiativeEquilibriumWall` and
//! `cfd_ibm::RadiativeEquilibriumGhostCellIbmPlugin`.
//!
//! Problem: steady 1-D conduction across a quiescent calorically perfect ideal
//! gas channel `y ∈ [0, H]` with constant thermal conductivity `k = mu * cp / Pr`:
//! - Upper wall (`y = H`): isothermal at `T_hot` [K].
//! - Lower wall (`y = 0`, body-fitted or immersed): radiative-equilibrium wall
//!   with hemispherical emissivity `eps ∈ [0, 1]` radiating to ambient sink
//!   `T_amb ≥ 0` [K]:
//!   `q_conv = k * (dT/dy)|_{y=0} = eps * sigma * (T_w^4 - T_amb^4)`.
//!
//! Exact steady solution:
//! - Linear temperature profile `T(y) = T_w^* + (T_hot - T_w^*) * (y / H)`
//! - Uniform heat flux `q_y = -k * (T_hot - T_w^*) / H` (magnitude `q^* = -q_y`)
//! - Exact wall temperature `T_w^*` is the unique positive root of the quartic
//!   `(k / H) * (T_hot - T_w) = eps * sigma * (T_w^4 - T_amb^4)`, computed here
//!   by independent bracketed bisection (not the solver's damped Newton path).
//!
//! All wall heat fluxes reported here are extracted directly through
//! `cfd_solver::viscous_cell_states_pr` and `cfd_solver::viscous_face_flux`
//! (and `cfd_ibm::compute_wall_heat_flux` for the IBM arm), never a post-hoc
//! finite difference.

use cfd_boundary::{
    BoundaryPlugin, BoundaryRegistry, IsothermalWall, NoSlipWall, RadiativeEquilibriumWall,
    SlipWall, STEFAN_BOLTZMANN,
};
use cfd_eos::{thermal_conductivity_pr, Eos, IdealGas, Prandtl, Viscosity};
use cfd_ibm::{
    compute_wall_heat_flux, IbmGhostCells, IbmGhostInfo, RadiativeEquilibriumGhostCellIbmPlugin,
};
use cfd_solver::{
    axis_centre_coords, viscous_cell_states_pr, viscous_face_flux, viscous_neighbour_thermal,
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::{CfdState, PrimVar, SolidMask, SolidWallThermal};
use cfd_steady::{
    steady_reached, steady_rel, ResidualMonitorConfig, ResidualMonitorPlugin, SteadyCriterion,
    SteadyStopPlugin,
};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use grass_app::prelude::*;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// ── Shared gas constants ─────────────────────────────────────────────────────
const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
const PR: f64 = 0.71;
const P0: f64 = 101325.0;
const CHANNEL_H: f64 = 1.0;

// ── Independent analytic reference (bracketed bisection) ─────────────────────

/// Independent exact root of `(k / h_eff) * (t_hot - T_w) = eps * sigma * (T_w^4 - t_amb^4)`
/// using pure bracketed bisection so the verification reference never shares
/// code with `cfd_eos::solve_radiative_equilibrium_temperature`.
fn analytic_radiative_eq_tw(
    t_hot: f64,
    t_amb: f64,
    kappa: f64,
    h_eff: f64,
    eps: f64,
) -> f64 {
    if eps == 0.0 || (t_hot - t_amb).abs() == 0.0 {
        return t_hot;
    }
    let a = eps * STEFAN_BOLTZMANN;
    let b = kappa / h_eff;
    let c = b * t_hot + a * t_amb.powi(4);
    let f = |tw: f64| a * tw.powi(4) + b * tw - c;
    let mut lo = t_hot.min(t_amb);
    let mut hi = t_hot.max(t_amb);
    for _ in 0..120 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

// ── CLI helpers ──────────────────────────────────────────────────────────────

fn arg_str(args: &[String], flag: &str, default: &str) -> String {
    args.windows(2)
        .find(|w| w[0] == flag)
        .map(|w| w[1].clone())
        .unwrap_or_else(|| default.to_string())
}

fn arg_usize(args: &[String], flag: &str, default: usize) -> usize {
    args.windows(2)
        .find(|w| w[0] == flag)
        .and_then(|w| w[1].parse().ok())
        .unwrap_or(default)
}

fn arg_f64(args: &[String], flag: &str, default: f64) -> f64 {
    args.windows(2)
        .find(|w| w[0] == flag)
        .and_then(|w| w[1].parse().ok())
        .unwrap_or(default)
}

fn host_name() -> String {
    if let Ok(h) = std::env::var("MAC_RUN_HOST") {
        if !h.is_empty() {
            return h;
        }
    }
    if let Ok(h) = std::env::var("HOSTNAME") {
        if !h.is_empty() {
            return h;
        }
    }
    std::process::Command::new("hostname")
        .output()
        .ok()
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "unknown".to_string())
}

fn arch_string() -> String {
    format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS)
}

fn jarr(xs: &[f64]) -> String {
    let inner: Vec<String> = xs.iter().map(|v| format!("{v:.12e}")).collect();
    format!("[{}]", inner.join(", "))
}

fn write_json(path: &str, content: &str) {
    let p = PathBuf::from(path);
    if let Some(parent) = p.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&p, content).expect("write json");
}

struct RunConfig {
    case_name: String,
    ny: usize,
    eps: f64,
    t_hot: f64,
    t_amb: f64,
    mu: f64,
    offset_frac: f64,
    max_secs: f64,
    out_path: String,
}

// ── Case A: Body-fitted RadiativeEquilibriumWall ─────────────────────────────

fn run_bc(cfg: &RunConfig) {
    let t0 = Instant::now();
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::Constant(cfg.mu);
    let pr = Prandtl(PR);
    let kappa = thermal_conductivity_pr(cfg.mu, GAMMA, R_GAS, pr);
    let tw_exact = analytic_radiative_eq_tw(cfg.t_hot, cfg.t_amb, kappa, CHANNEL_H, cfg.eps);
    // Solver sign convention: q_y = -k dT/dy; since T increases with y, q_y <= 0.
    // Report conductive heat flux *into the lower wall* q_conv = -q_y >= 0.
    let q_exact = kappa * (cfg.t_hot - tw_exact) / CHANNEL_H;
    let bi_rad = cfg.eps * STEFAN_BOLTZMANN * cfg.t_hot.powi(3) * CHANNEL_H / kappa;

    let nx = 3usize;
    let nz = 1usize;
    let ng = 2usize;
    let ny = cfg.ny;
    let dy = CHANNEL_H / ny as f64;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [nx as f64 * dy, CHANNEL_H, dy],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(2, SlipWall)
        .with(
            BoundarySide::YLo,
            RadiativeEquilibriumWall::new(cfg.eps).with_ambient(cfg.t_amb),
        )
        .with(BoundarySide::YHi, IsothermalWall::stationary(cfg.t_hot));

    // Start far from steady state (0.5 * T_hot) so the solver genuinely evolves to equilibrium.
    let t_init = 0.5 * cfg.t_hot;
    let rho_init = P0 / (R_GAS * t_init);
    let u_init = gas.prim_to_cons(&PrimVar::new(rho_init, 0.0, 0.0, 0.0, P0, t_init));

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |_| u_init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::new(
            ResidualMonitorConfig { every: 200, reference_record: 0 },
        ))
        .add_plugins(SteadyStopPlugin::new(SteadyCriterion {
            rel_tol: 1e-10,
            abs_tol_mass: 0.0,
            patience: 3,
            min_steps: 400,
            divergence_factor: 1e6,
            normalise_on_peak: true,
        }));
    app.add_resource(visc);
    app.add_resource(pr);
    app.prepare();

    let mut stop_reason = "complete";
    let max_steps: u64 = 5_000_000;
    loop {
        app.run();
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if steady_reached(&app) {
            break;
        }
        if step >= max_steps || t0.elapsed().as_secs_f64() >= cfg.max_secs {
            stop_reason = "wall_cap";
            break;
        }
    }

    // Evaluate heat flux directly through the solver's own viscous face-flux operator.
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let cells = viscous_cell_states_pr(&*mesh, &state.u, None, &gas, &visc, pr);
    let coord = axis_centre_coords(&*mesh);
    let i_mid = nx / 2;
    let ir = i_mid + ng;
    let kr = ng;

    let c_lo_ghost = mesh.idx_raw(ir, ng - 1, kr);
    let c_lo_fluid = mesh.idx_raw(ir, ng, kr);
    let h_lo = coord[1][ng] - coord[1][ng - 1];
    // q_y = -k dT/dy, so heat flux into the lower wall is -q_y.
    let q_lo = -viscous_face_flux(1, &cells[c_lo_ghost], &cells[c_lo_fluid], h_lo).heat;
    let t_wall_num = 0.5 * (cells[c_lo_ghost].t + cells[c_lo_fluid].t);

    let c_hi_fluid = mesh.idx_raw(ir, ng + ny - 1, kr);
    let c_hi_ghost = mesh.idx_raw(ir, ng + ny, kr);
    let h_hi = coord[1][ng + ny] - coord[1][ng + ny - 1];
    let q_hi = -viscous_face_flux(1, &cells[c_hi_fluid], &cells[c_hi_ghost], h_hi).heat;

    let q_rad_from_tw =
        cfg.eps * STEFAN_BOLTZMANN * (t_wall_num.powi(4) - cfg.t_amb.powi(4));

    let mut ys = Vec::with_capacity(ny);
    let mut ts = Vec::with_capacity(ny);
    let mut t_exacts = Vec::with_capacity(ny);
    let mut max_t_err = 0.0_f64;
    let mut l2_t_sq = 0.0_f64;
    for j in 0..ny {
        let c = mesh.idx(i_mid, j, 0);
        let y = mesh.cell_centroid(c)[1];
        let t_num = gas.cons_to_prim(&state.u[c]).t;
        let t_ex = tw_exact + (cfg.t_hot - tw_exact) * (y / CHANNEL_H);
        let err = (t_num - t_ex).abs() / cfg.t_hot;
        max_t_err = max_t_err.max(err);
        l2_t_sq += err * err;
        ys.push(y);
        ts.push(t_num);
        t_exacts.push(t_ex);
    }
    let l2_t_err = (l2_t_sq / ny as f64).sqrt();
    let tw_rel_err = (t_wall_num - tw_exact).abs() / tw_exact;
    let (q_lo_rel_err, q_hi_rel_err, rad_bal_rel_err) = if q_exact.abs() > 1e-12 {
        (
            (q_lo / q_exact - 1.0).abs(),
            (q_hi / q_exact - 1.0).abs(),
            (q_lo - q_rad_from_tw).abs() / q_rad_from_tw.abs().max(1e-30),
        )
    } else {
        (q_lo.abs(), q_hi.abs(), (q_lo - q_rad_from_tw).abs())
    };
    let q_max_rel_err = q_lo_rel_err.max(q_hi_rel_err);

    let solver_state = app.get_resource_ref::<SolverState>().unwrap();
    let rel_res = steady_rel(&app);
    let wall_secs = t0.elapsed().as_secs_f64();

    let json = format!(
        "{{\n\
  \"case\": \"{}\",\n\
  \"ny\": {ny},\n\
  \"dy\": {dy:.12e},\n\
  \"eps\": {:.12e},\n\
  \"t_hot\": {:.12e},\n\
  \"t_amb\": {:.12e},\n\
  \"mu\": {:.12e},\n\
  \"kappa\": {kappa:.12e},\n\
  \"bi_rad\": {bi_rad:.12e},\n\
  \"steps\": {},\n\
  \"time\": {:.12e},\n\
  \"rel_residual\": {rel_res:.12e},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"wall_secs\": {wall_secs:.4},\n\
  \"t_wall_exact\": {tw_exact:.12e},\n\
  \"t_wall_num\": {t_wall_num:.12e},\n\
  \"t_wall_rel_err\": {tw_rel_err:.12e},\n\
  \"q_exact\": {q_exact:.12e},\n\
  \"q_lo\": {q_lo:.12e},\n\
  \"q_hi\": {q_hi:.12e},\n\
  \"q_rad_from_tw\": {q_rad_from_tw:.12e},\n\
  \"q_lo_rel_err\": {q_lo_rel_err:.12e},\n\
  \"q_hi_rel_err\": {q_hi_rel_err:.12e},\n\
  \"q_max_rel_err\": {q_max_rel_err:.12e},\n\
  \"rad_balance_rel_err\": {rad_bal_rel_err:.12e},\n\
  \"max_rel_t_err\": {max_t_err:.12e},\n\
  \"l2_rel_t_err\": {l2_t_err:.12e},\n\
  \"y\": {},\n\
  \"T\": {},\n\
  \"T_exact\": {}\n\
}}\n",
        cfg.case_name,
        cfg.eps,
        cfg.t_hot,
        cfg.t_amb,
        cfg.mu,
        solver_state.step,
        solver_state.time,
        host_name(),
        arch_string(),
        jarr(&ys),
        jarr(&ts),
        jarr(&t_exacts),
    );
    write_json(&cfg.out_path, &json);
    println!(
        "[{} ny={ny} eps={}] stop={stop_reason} steps={} Tw={t_wall_num:.4} (exact={tw_exact:.4}, err={tw_rel_err:.3e}) q_err={q_max_rel_err:.3e} wall={wall_secs:.1}s",
        cfg.case_name, cfg.eps, solver_state.step
    );
}

// ── Case B: Radiative-equilibrium IBM lower wall (aligned or offset) ─────────

fn run_ibm(cfg: &RunConfig, wall_offset_frac: f64) {
    let t0 = Instant::now();
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::Constant(cfg.mu);
    let pr = Prandtl(PR);
    let kappa = thermal_conductivity_pr(cfg.mu, GAMMA, R_GAS, pr);
    let n_solid = 2usize;
    let ny_fluid = cfg.ny;
    let ny_total = ny_fluid + n_solid;
    let dy = CHANNEL_H / ny_fluid as f64;
    let y_wall = wall_offset_frac * dy;
    let h_eff = CHANNEL_H - y_wall;
    let tw_exact = analytic_radiative_eq_tw(cfg.t_hot, cfg.t_amb, kappa, h_eff, cfg.eps);
    let q_exact = kappa * (cfg.t_hot - tw_exact) / h_eff;
    let bi_rad = cfg.eps * STEFAN_BOLTZMANN * cfg.t_hot.powi(3) * h_eff / kappa;

    let nx = 3usize;
    let nz = 1usize;
    let ng = 2usize;
    let y_lo = -(n_solid as f64) * dy;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny: ny_total,
        nz,
        ng,
        bounds_lo: [0.0, y_lo, 0.0],
        bounds_hi: [nx as f64 * dy, CHANNEL_H, dy],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(2, SlipWall)
        .with(BoundarySide::YLo, NoSlipWall)
        .with(BoundarySide::YHi, IsothermalWall::stationary(cfg.t_hot));

    let t_init = 0.5 * cfg.t_hot;
    let rho_init = P0 / (R_GAS * t_init);
    let u_init = gas.prim_to_cons(&PrimVar::new(rho_init, 0.0, 0.0, 0.0, P0, t_init));

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |_| u_init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(
            RadiativeEquilibriumGhostCellIbmPlugin::new(cfg.eps).with_ambient(cfg.t_amb),
        )
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::new(
            ResidualMonitorConfig { every: 200, reference_record: 0 },
        ))
        .add_plugins(SteadyStopPlugin::new(SteadyCriterion {
            rel_tol: 1e-10,
            abs_tol_mass: 0.0,
            patience: 3,
            min_steps: 400,
            divergence_factor: 1e6,
            normalise_on_peak: true,
        }));
    app.add_resource(visc);
    app.add_resource(pr);
    app.prepare();

    let mut ghosts = IbmGhostCells::default();
    {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut mask = reg.expect_mut::<SolidMask>("SolidMask");
        let [ni, nj, nk] = mesh.dims();
        for k in 0..nk + 2 * ng {
            for j in 0..nj + 2 * ng {
                for i in 0..ni + 2 * ng {
                    let c = mesh.idx_raw(i, j, k);
                    let cc = mesh.cell_centroid(c);
                    mask.solid[c] = cc[1] < y_wall;
                }
            }
        }
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    if !mask.solid[c] {
                        continue;
                    }
                    let c_above = mesh.idx_raw(i + ng, j + ng + 1, k + ng);
                    if !mask.solid[c_above] {
                        let cc = mesh.cell_centroid(c);
                        let dist = y_wall - cc[1];
                        ghosts.cells.push((
                            c,
                            IbmGhostInfo {
                                cell_center: cc,
                                image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                                normal: [0.0, 1.0, 0.0],
                                body_id: 0,
                                wall_velocity: [0.0; 3],
                            },
                        ));
                    }
                }
            }
        }
    }
    app.add_resource(ghosts);

    let mut stop_reason = "complete";
    let max_steps: u64 = 5_000_000;
    loop {
        app.run();
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if steady_reached(&app) {
            break;
        }
        if step >= max_steps || t0.elapsed().as_secs_f64() >= cfg.max_secs {
            stop_reason = "wall_cap";
            break;
        }
    }

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    let st_policy = SolidWallThermal::RadiativeEquilibrium {
        emissivity: cfg.eps,
        t_ambient: cfg.t_amb,
    };

    // Staircase wall heat flux via cfd_ibm::compute_wall_heat_flux (positive into solid).
    let (q_tot_ibm, area_ibm) =
        compute_wall_heat_flux(&*mesh, &state, &mask, &gas, visc, pr, &st_policy);
    let q_ibm_staircase = q_tot_ibm / area_ibm;

    // Solver's own viscous face flux across the fluid<->solid face.
    let cells = viscous_cell_states_pr(&*mesh, &state.u, Some(&mask), &gas, &visc, pr);
    let coord = axis_centre_coords(&*mesh);
    let i_mid = nx / 2;
    let ir = i_mid + ng;
    let kr = ng;

    let j_solid_top = n_solid - 1;
    let j_fluid_bot = n_solid;
    let c_s = mesh.idx_raw(ir, ng + j_solid_top, kr);
    let c_f = mesh.idx_raw(ir, ng + j_fluid_bot, kr);
    let h_lo = coord[1][ng + j_fluid_bot] - coord[1][ng + j_solid_top];
    let lo_eff = viscous_neighbour_thermal(&cells[c_f], &cells[c_s], true, &st_policy);
    let q_lo = -viscous_face_flux(1, &lo_eff, &cells[c_f], h_lo).heat;

    // Surface temperature interpolated to y_wall between solid ghost and first fluid cell.
    let y_s = mesh.cell_centroid(c_s)[1];
    let y_f = mesh.cell_centroid(c_f)[1];
    let frac = (y_wall - y_s) / (y_f - y_s);
    let t_wall_num = cells[c_s].t + frac * (cells[c_f].t - cells[c_s].t);

    let c_hi_fluid = mesh.idx_raw(ir, ng + ny_total - 1, kr);
    let c_hi_ghost = mesh.idx_raw(ir, ng + ny_total, kr);
    let h_hi = coord[1][ng + ny_total] - coord[1][ng + ny_total - 1];
    let q_hi = -viscous_face_flux(1, &cells[c_hi_fluid], &cells[c_hi_ghost], h_hi).heat;

    let q_rad_from_tw =
        cfg.eps * STEFAN_BOLTZMANN * (t_wall_num.powi(4) - cfg.t_amb.powi(4));

    let mut ys = Vec::with_capacity(ny_fluid);
    let mut ts = Vec::with_capacity(ny_fluid);
    let mut t_exacts = Vec::with_capacity(ny_fluid);
    let mut max_t_err = 0.0_f64;
    let mut l2_t_sq = 0.0_f64;
    for j in n_solid..ny_total {
        let c = mesh.idx(i_mid, j, 0);
        let y = mesh.cell_centroid(c)[1];
        let t_num = gas.cons_to_prim(&state.u[c]).t;
        let t_ex = tw_exact + (cfg.t_hot - tw_exact) * ((y - y_wall) / h_eff);
        let err = (t_num - t_ex).abs() / cfg.t_hot;
        max_t_err = max_t_err.max(err);
        l2_t_sq += err * err;
        ys.push(y);
        ts.push(t_num);
        t_exacts.push(t_ex);
    }
    let l2_t_err = (l2_t_sq / ny_fluid as f64).sqrt();
    let tw_rel_err = (t_wall_num - tw_exact).abs() / tw_exact;
    let (q_lo_rel_err, q_hi_rel_err, q_ibm_rel_err, rad_bal_rel_err, diag_vs_face_rel) =
        if q_exact.abs() > 1e-12 {
            (
                (q_lo / q_exact - 1.0).abs(),
                (q_hi / q_exact - 1.0).abs(),
                (q_ibm_staircase / q_exact - 1.0).abs(),
                (q_lo - q_rad_from_tw).abs() / q_rad_from_tw.abs().max(1e-30),
                (q_ibm_staircase - q_lo).abs() / q_lo.abs().max(1e-30),
            )
        } else {
            (
                q_lo.abs(),
                q_hi.abs(),
                q_ibm_staircase.abs(),
                (q_lo - q_rad_from_tw).abs(),
                (q_ibm_staircase - q_lo).abs(),
            )
        };
    let q_max_rel_err = q_lo_rel_err.max(q_hi_rel_err);

    let solver_state = app.get_resource_ref::<SolverState>().unwrap();
    let rel_res = steady_rel(&app);
    let wall_secs = t0.elapsed().as_secs_f64();

    let json = format!(
        "{{\n\
  \"case\": \"{}\",\n\
  \"ny\": {ny_fluid},\n\
  \"dy\": {dy:.12e},\n\
  \"wall_offset_frac\": {wall_offset_frac:.6},\n\
  \"y_wall\": {y_wall:.12e},\n\
  \"h_eff\": {h_eff:.12e},\n\
  \"eps\": {:.12e},\n\
  \"t_hot\": {:.12e},\n\
  \"t_amb\": {:.12e},\n\
  \"mu\": {:.12e},\n\
  \"kappa\": {kappa:.12e},\n\
  \"bi_rad\": {bi_rad:.12e},\n\
  \"steps\": {},\n\
  \"time\": {:.12e},\n\
  \"rel_residual\": {rel_res:.12e},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"wall_secs\": {wall_secs:.4},\n\
  \"t_wall_exact\": {tw_exact:.12e},\n\
  \"t_wall_num\": {t_wall_num:.12e},\n\
  \"t_wall_rel_err\": {tw_rel_err:.12e},\n\
  \"q_exact\": {q_exact:.12e},\n\
  \"q_lo\": {q_lo:.12e},\n\
  \"q_hi\": {q_hi:.12e},\n\
  \"q_ibm_staircase\": {q_ibm_staircase:.12e},\n\
  \"q_rad_from_tw\": {q_rad_from_tw:.12e},\n\
  \"q_lo_rel_err\": {q_lo_rel_err:.12e},\n\
  \"q_hi_rel_err\": {q_hi_rel_err:.12e},\n\
  \"q_ibm_rel_err\": {q_ibm_rel_err:.12e},\n\
  \"q_max_rel_err\": {q_max_rel_err:.12e},\n\
  \"rad_balance_rel_err\": {rad_bal_rel_err:.12e},\n\
  \"diag_vs_face_rel\": {diag_vs_face_rel:.12e},\n\
  \"max_rel_t_err\": {max_t_err:.12e},\n\
  \"l2_rel_t_err\": {l2_t_err:.12e},\n\
  \"y\": {},\n\
  \"T\": {},\n\
  \"T_exact\": {}\n\
}}\n",
        cfg.case_name,
        cfg.eps,
        cfg.t_hot,
        cfg.t_amb,
        cfg.mu,
        solver_state.step,
        solver_state.time,
        host_name(),
        arch_string(),
        jarr(&ys),
        jarr(&ts),
        jarr(&t_exacts),
    );
    write_json(&cfg.out_path, &json);
    println!(
        "[{} ny={ny_fluid} eps={} off={wall_offset_frac}] stop={stop_reason} steps={} Tw={t_wall_num:.4} (exact={tw_exact:.4}, err={tw_rel_err:.3e}) q_ibm_err={q_ibm_rel_err:.3e} wall={wall_secs:.1}s",
        cfg.case_name, cfg.eps, solver_state.step
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let case = arg_str(&args, "--case", "bc");
    let ny = arg_usize(&args, "--ny", 16);
    let eps = arg_f64(&args, "--eps", 0.85);
    let t_hot = arg_f64(&args, "--t-hot", 2000.0);
    let t_amb = arg_f64(&args, "--t-amb", 0.0);
    let mu = arg_f64(&args, "--mu", 0.2);
    let offset_frac = arg_f64(&args, "--offset-frac", 0.25);
    let max_secs = arg_f64(&args, "--max-secs", 300.0);
    let out_path = arg_str(
        &args,
        "--out",
        "examples/bench_radiative_eq_wall/out/json/default.json",
    );

    let cfg = RunConfig {
        case_name: case.clone(),
        ny,
        eps,
        t_hot,
        t_amb,
        mu,
        offset_frac,
        max_secs,
        out_path,
    };

    match case.as_str() {
        "bc" => run_bc(&cfg),
        "ibm" => run_ibm(&cfg, 0.0),
        "ibm_offset" => run_ibm(&cfg, cfg.offset_frac),
        other => {
            eprintln!("Unknown --case '{other}'; expected one of: bc, ibm, ibm_offset");
            std::process::exit(2);
        }
    }
}
