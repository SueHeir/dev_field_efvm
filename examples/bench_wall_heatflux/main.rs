//! `bench_wall_heatflux`: isothermal wall heat-flux validation suite.
//!
//! Gates `cfd_boundary::IsothermalWall` and `cfd_ibm::IsothermalGhostCellIbmPlugin`
//! against three analytic references of increasing difficulty:
//!
//! 1. `conduction` (and `conduction_ibm`, `conduction_ibm_offset`): steady 1-D
//!    conduction across a quiescent channel with unequal wall temperatures
//!    (`T_0 = 300 K`, `T_1 = 400 K`, `Pr = 0.71`). Exact Fourier heat flux
//!    `q_y = -k (T_1 - T_0) / H`.
//! 2. `couette`: steady compressible Couette flow with viscous heating and
//!    unequal wall temperatures (`T_0 = 300 K`, `T_1 = 350 K`, `U = 400 m/s`,
//!    `Br = 2.261 > 2`), compared against Frank M. White, *Viscous Fluid Flow*,
//!    3rd ed. (McGraw-Hill, 2006), Sec. 3-2.1, Eqs. (3-11) & (3-12).
//! 3. `flat_plate`: laminar compressible flat-plate heat transfer at `Pr = 0.71`,
//!    `M_inf = 0.15`, `Re_L = 5e4`, comparing local Nusselt and Stanton numbers
//!    over a full decade `Re_x in [4000, 40000]` against the exact Blasius-Pohlhausen
//!    similarity solution (`theta'(0) = 0.294164904996`, Pohlhausen 1921; White
//!    3rd ed., Sec. 4-3.1 & 4-3.2).
//!
//! Every wall heat flux reported here is extracted through the solver's own
//! `cfd_solver::viscous_cell_states_pr` and `cfd_solver::viscous_face_flux`
//! (and `cfd_ibm::compute_wall_heat_flux` for the immersed-wall cases), never a
//! post-hoc finite difference.

use cfd_boundary::{
    BoundaryCondition, BoundaryPlugin, BoundaryRegistry, IsothermalWall, Periodic, PressureOutlet,
    SlipWall, StructuredBoundaryPlugin, SubsonicInflow, Symmetry,
};
use cfd_eos::{thermal_conductivity_pr, Eos, EosResource, IdealGas, Prandtl, Viscosity};
use cfd_ibm::{
    compute_wall_heat_flux, IbmGhostCells, IbmGhostInfo, IsothermalGhostCellIbmPlugin,
};
use cfd_solver::{
    axis_centre_coords, viscous_cell_states_pr, viscous_face_flux, viscous_neighbour_thermal,
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal};
use cfd_steady::{
    steady_reached, steady_rel, LocalTimeStepConfig, LocalTimeSteppingPlugin, ResidualMonitorConfig,
    ResidualMonitorPlugin, SteadyCriterion, SteadyStopPlugin,
};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh,
    UniformMesh, UniformMeshConfig,
};
use grass_app::prelude::*;
use grass_scheduler::Res;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// ── Shared gas constants (matching generate_reference.py) ────────────────────
const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
const PR: f64 = 0.71;
const P0: f64 = 101325.0;

// ── Case 1: Steady quiescent channel conduction ──────────────────────────────
const COND_H: f64 = 1.0;
const COND_T0: f64 = 300.0;
const COND_T1: f64 = 400.0;
const COND_MU: f64 = 1.0;

// ── Case 2: Compressible Couette with viscous heating ────────────────────────
const COUETTE_H: f64 = 1.0;
const COUETTE_T0: f64 = 300.0;
const COUETTE_T1: f64 = 350.0;
const COUETTE_U: f64 = 400.0;
const COUETTE_MU: f64 = 1.0;

// ── Case 3: Laminar flat plate (Blasius-Pohlhausen at Pr = 0.71) ─────────────
const FP_L: f64 = 1.0;
/// Upstream symmetry buffer length ahead of the flat-plate leading edge `x = 0`.
/// Chosen as `FP_L / 4` so `x = 0` falls on an exact cell face at every level
/// (`nx_up = nx_plate / 4`) and gives `> 11 * delta_99(L)` of buffer so the
/// leading-edge displacement does not interact with the inflow boundary.
const FP_L_UP: f64 = 0.25;
const FP_H_Y: f64 = 0.16;
const FP_T_INF: f64 = 300.0;
const FP_T_WALL: f64 = 315.0;
const FP_M_INF: f64 = 0.15;
const FP_RE_L: f64 = 5.0e4;
const FP_STRETCH_R: f64 = 20.0;
/// Exact Pohlhausen similarity wall gradient `theta'(0)` at `Pr = 0.71`,
/// produced by `examples/bench_wall_heatflux/generate_reference.py`.
const POHLHAUSEN_THETA_PRIME_0: f64 = 0.29416490499561254;
/// Exact Blasius `f''(0)`, produced by `generate_reference.py`.
const BLASIUS_FPP_0: f64 = 0.332057336215;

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

// ── Case 1a: Steady quiescent channel conduction (body-fitted IsothermalWall) ─

fn run_conduction(ny: usize, max_secs: f64, out_path: &str) {
    let t0 = Instant::now();
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::Constant(COND_MU);
    let pr = Prandtl(PR);
    let k_exact = thermal_conductivity_pr(COND_MU, GAMMA, R_GAS, pr);
    let q_exact = -k_exact * (COND_T1 - COND_T0) / COND_H;

    let nx = 3usize;
    let nz = 1usize;
    let ng = 2usize;
    let dy = COND_H / ny as f64;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [nx as f64 * dy, COND_H, dy],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(2, SlipWall)
        .with(BoundarySide::YLo, IsothermalWall::stationary(COND_T0))
        .with(BoundarySide::YHi, IsothermalWall::stationary(COND_T1));

    let t_init = 0.5 * (COND_T0 + COND_T1);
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
        if step >= max_steps || t0.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_cap";
            break;
        }
    }

    // Run one final substep so ghosts are freshly filled, then evaluate solver's own face flux.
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
    let q_lo = viscous_face_flux(1, &cells[c_lo_ghost], &cells[c_lo_fluid], h_lo).heat;

    let c_hi_fluid = mesh.idx_raw(ir, ng + ny - 1, kr);
    let c_hi_ghost = mesh.idx_raw(ir, ng + ny, kr);
    let h_hi = coord[1][ng + ny] - coord[1][ng + ny - 1];
    let q_hi = viscous_face_flux(1, &cells[c_hi_fluid], &cells[c_hi_ghost], h_hi).heat;

    let mut ys = Vec::with_capacity(ny);
    let mut ts = Vec::with_capacity(ny);
    let mut t_exacts = Vec::with_capacity(ny);
    let mut max_t_err = 0.0_f64;
    let mut l2_t_sq = 0.0_f64;
    for j in 0..ny {
        let c = mesh.idx(i_mid, j, 0);
        let y = mesh.cell_centroid(c)[1];
        let t_num = gas.cons_to_prim(&state.u[c]).t;
        let t_ex = COND_T0 + (COND_T1 - COND_T0) * (y / COND_H);
        let err = (t_num - t_ex).abs() / (COND_T1 - COND_T0);
        max_t_err = max_t_err.max(err);
        l2_t_sq += err * err;
        ys.push(y);
        ts.push(t_num);
        t_exacts.push(t_ex);
    }
    let l2_t_err = (l2_t_sq / ny as f64).sqrt();
    let q_lo_rel_err = (q_lo / q_exact - 1.0).abs();
    let q_hi_rel_err = (q_hi / q_exact - 1.0).abs();
    let q_max_rel_err = q_lo_rel_err.max(q_hi_rel_err);

    let solver_state = app.get_resource_ref::<SolverState>().unwrap();
    let rel_res = steady_rel(&app);
    let wall_secs = t0.elapsed().as_secs_f64();

    let json = format!(
        "{{\n\
  \"case\": \"conduction\",\n\
  \"ny\": {ny},\n\
  \"dy\": {dy:.12e},\n\
  \"steps\": {},\n\
  \"time\": {:.12e},\n\
  \"rel_residual\": {rel_res:.12e},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"wall_secs\": {wall_secs:.4},\n\
  \"q_exact\": {q_exact:.12e},\n\
  \"q_lo\": {q_lo:.12e},\n\
  \"q_hi\": {q_hi:.12e},\n\
  \"q_lo_rel_err\": {q_lo_rel_err:.12e},\n\
  \"q_hi_rel_err\": {q_hi_rel_err:.12e},\n\
  \"q_max_rel_err\": {q_max_rel_err:.12e},\n\
  \"max_rel_t_err\": {max_t_err:.12e},\n\
  \"l2_rel_t_err\": {l2_t_err:.12e},\n\
  \"y\": {},\n\
  \"T\": {},\n\
  \"T_exact\": {}\n\
}}\n",
        solver_state.step,
        solver_state.time,
        host_name(),
        arch_string(),
        jarr(&ys),
        jarr(&ts),
        jarr(&t_exacts),
    );
    write_json(out_path, &json);
    println!(
        "[conduction ny={ny}] stop={stop_reason} steps={} q_err={q_max_rel_err:.3e} T_err={max_t_err:.3e} wall={wall_secs:.1}s",
        solver_state.step
    );
}

// ── Case 1b: Quiescent channel conduction with isothermal IBM lower wall ─────

fn run_conduction_ibm(ny_fluid: usize, wall_offset_frac: f64, max_secs: f64, out_path: &str) {
    let t0 = Instant::now();
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::Constant(COND_MU);
    let pr = Prandtl(PR);
    let k_exact = thermal_conductivity_pr(COND_MU, GAMMA, R_GAS, pr);
    let n_solid = 2usize;
    let ny_total = ny_fluid + n_solid;
    let dy = COND_H / ny_fluid as f64;
    // Lower wall sits at y_wall = wall_offset_frac * dy (0.0 = aligned on face,
    // e.g. 0.25 = non-body-fitted offset demonstrating staircase IB heat-flux error).
    let y_wall = wall_offset_frac * dy;
    let h_eff = COND_H - y_wall;
    let q_exact = -k_exact * (COND_T1 - COND_T0) / h_eff;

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
        bounds_hi: [nx as f64 * dy, COND_H, dy],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(2, SlipWall)
        .with(BoundarySide::YLo, IsothermalWall::stationary(COND_T0))
        .with(BoundarySide::YHi, IsothermalWall::stationary(COND_T1));

    let t_init = 0.5 * (COND_T0 + COND_T1);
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
        .add_plugins(IsothermalGhostCellIbmPlugin::new(COND_T0))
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

    // Populate SolidMask and IbmGhostCells for the immersed slab y < y_wall.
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
        // Solid cells with a fluid +y neighbor are ghost cells.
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
        if step >= max_steps || t0.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_cap";
            break;
        }
    }

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    let solid_thermal = SolidWallThermal::Isothermal(COND_T0);
    let cells = viscous_cell_states_pr(&*mesh, &state.u, Some(&mask), &gas, &visc, pr);
    let coord = axis_centre_coords(&*mesh);

    // Find first fluid j index
    let i_mid = nx / 2;
    let ir = i_mid + ng;
    let kr = ng;
    let j_first_fluid = (0..ny_total)
        .find(|&j| !mask.solid[mesh.idx(i_mid, j, 0)])
        .expect("fluid cell");

    let c_solid = mesh.idx_raw(ir, ng + j_first_fluid - 1, kr);
    let c_fluid = mesh.idx_raw(ir, ng + j_first_fluid, kr);
    let s_lo = viscous_neighbour_thermal(&cells[c_fluid], &cells[c_solid], true, solid_thermal);
    let h_lo = coord[1][ng + j_first_fluid] - coord[1][ng + j_first_fluid - 1];
    let q_ibm_face = viscous_face_flux(1, &s_lo, &cells[c_fluid], h_lo).heat;

    // Also compute area-averaged staircase heat flux via cfd_ibm::compute_wall_heat_flux
    let (q_into_solid_tot, area_tot) =
        compute_wall_heat_flux(&*mesh, &state, &mask, &gas, visc, pr);
    // q_into_solid is positive when heat flows from fluid into solid (-y), so q_y = -q_into_solid / area
    let q_ibm_diag = -(q_into_solid_tot / area_tot);

    let c_hi_fluid = mesh.idx_raw(ir, ng + ny_total - 1, kr);
    let c_hi_ghost = mesh.idx_raw(ir, ng + ny_total, kr);
    let h_hi = coord[1][ng + ny_total] - coord[1][ng + ny_total - 1];
    let q_hi = viscous_face_flux(1, &cells[c_hi_fluid], &cells[c_hi_ghost], h_hi).heat;

    let mut max_t_err = 0.0_f64;
    let mut ys = Vec::new();
    let mut ts = Vec::new();
    let mut t_exacts = Vec::new();
    for j in j_first_fluid..ny_total {
        let c = mesh.idx(i_mid, j, 0);
        let y = mesh.cell_centroid(c)[1];
        let t_num = gas.cons_to_prim(&state.u[c]).t;
        let t_ex = COND_T0 + (COND_T1 - COND_T0) * ((y - y_wall) / h_eff);
        let err = (t_num - t_ex).abs() / (COND_T1 - COND_T0);
        max_t_err = max_t_err.max(err);
        ys.push(y);
        ts.push(t_num);
        t_exacts.push(t_ex);
    }

    let q_ibm_rel_err = (q_ibm_face / q_exact - 1.0).abs();
    let q_diag_rel_err = (q_ibm_diag / q_exact - 1.0).abs();
    let q_hi_rel_err = (q_hi / q_exact - 1.0).abs();
    let diag_vs_face = (q_ibm_diag - q_ibm_face).abs() / q_exact.abs();

    let solver_state = app.get_resource_ref::<SolverState>().unwrap();
    let rel_res = steady_rel(&app);
    let wall_secs = t0.elapsed().as_secs_f64();
    let case_label = if wall_offset_frac.abs() < 1e-12 {
        "conduction_ibm"
    } else {
        "conduction_ibm_offset"
    };

    let json = format!(
        "{{\n\
  \"case\": \"{case_label}\",\n\
  \"ny\": {ny_fluid},\n\
  \"dy\": {dy:.12e},\n\
  \"wall_offset_frac\": {wall_offset_frac:.6},\n\
  \"y_wall\": {y_wall:.12e},\n\
  \"steps\": {},\n\
  \"time\": {:.12e},\n\
  \"rel_residual\": {rel_res:.12e},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"wall_secs\": {wall_secs:.4},\n\
  \"q_exact\": {q_exact:.12e},\n\
  \"q_ibm_face\": {q_ibm_face:.12e},\n\
  \"q_ibm_diag\": {q_ibm_diag:.12e},\n\
  \"q_hi\": {q_hi:.12e},\n\
  \"q_ibm_rel_err\": {q_ibm_rel_err:.12e},\n\
  \"q_diag_rel_err\": {q_diag_rel_err:.12e},\n\
  \"q_hi_rel_err\": {q_hi_rel_err:.12e},\n\
  \"diag_vs_face_rel\": {diag_vs_face:.12e},\n\
  \"max_rel_t_err\": {max_t_err:.12e},\n\
  \"y\": {},\n\
  \"T\": {},\n\
  \"T_exact\": {}\n\
}}\n",
        solver_state.step,
        solver_state.time,
        host_name(),
        arch_string(),
        jarr(&ys),
        jarr(&ts),
        jarr(&t_exacts),
    );
    write_json(out_path, &json);
    println!(
        "[{case_label} ny={ny_fluid} off={wall_offset_frac}] stop={stop_reason} steps={} q_ibm_err={q_ibm_rel_err:.3e} T_err={max_t_err:.3e} wall={wall_secs:.1}s",
        solver_state.step
    );
}

// ── Case 2: Compressible Couette flow with viscous heating (White Eq. 3-11) ──

fn run_couette(ny: usize, max_secs: f64, out_path: &str) {
    let t0 = Instant::now();
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::Constant(COUETTE_MU);
    let pr = Prandtl(PR);
    let k_exact = thermal_conductivity_pr(COUETTE_MU, GAMMA, R_GAS, pr);
    let br = COUETTE_MU * COUETTE_U * COUETTE_U / (k_exact * (COUETTE_T1 - COUETTE_T0));
    let tau_exact = COUETTE_MU * COUETTE_U / COUETTE_H;
    let work_exact = tau_exact * COUETTE_U;
    let q_lo_exact =
        -k_exact * (COUETTE_T1 - COUETTE_T0) / COUETTE_H - 0.5 * COUETTE_MU * COUETTE_U * COUETTE_U / COUETTE_H;
    let q_hi_exact =
        -k_exact * (COUETTE_T1 - COUETTE_T0) / COUETTE_H + 0.5 * COUETTE_MU * COUETTE_U * COUETTE_U / COUETTE_H;

    let nx = 3usize;
    let nz = 1usize;
    let ng = 2usize;
    let dy = COUETTE_H / ny as f64;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [nx as f64 * dy, COUETTE_H, dy],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with_axis(0, Periodic)
        .with_axis(2, SlipWall)
        .with(BoundarySide::YLo, IsothermalWall::stationary(COUETTE_T0))
        .with(
            BoundarySide::YHi,
            IsothermalWall::moving(COUETTE_T1, [COUETTE_U, 0.0, 0.0]),
        );

    let t_init = 0.5 * (COUETTE_T0 + COUETTE_T1);
    let rho_init = P0 / (R_GAS * t_init);
    let u_init = gas.prim_to_cons(&PrimVar::new(rho_init, 0.0, 0.0, 0.0, P0, t_init));

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |_| u_init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.35,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::new(
            ResidualMonitorConfig { every: 500, reference_record: 0 },
        ))
        .add_plugins(SteadyStopPlugin::new(SteadyCriterion {
            rel_tol: 1e-10,
            abs_tol_mass: 0.0,
            patience: 3,
            min_steps: 1000,
            divergence_factor: 1e6,
            normalise_on_peak: true,
        }));
    app.add_resource(visc);
    app.add_resource(pr);
    app.prepare();

    let mut stop_reason = "complete";
    let max_steps: u64 = 10_000_000;
    loop {
        app.run();
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if steady_reached(&app) {
            break;
        }
        if step >= max_steps || t0.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_cap";
            break;
        }
    }

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let cells = viscous_cell_states_pr(&*mesh, &state.u, None, &gas, &visc, pr);
    let coord = axis_centre_coords(&*mesh);
    let i_mid = nx / 2;
    let ir = i_mid + ng;
    let kr = ng;

    let f_lo = viscous_face_flux(
        1,
        &cells[mesh.idx_raw(ir, ng - 1, kr)],
        &cells[mesh.idx_raw(ir, ng, kr)],
        coord[1][ng] - coord[1][ng - 1],
    );
    let f_hi = viscous_face_flux(
        1,
        &cells[mesh.idx_raw(ir, ng + ny - 1, kr)],
        &cells[mesh.idx_raw(ir, ng + ny, kr)],
        coord[1][ng + ny] - coord[1][ng + ny - 1],
    );
    let q_lo = f_lo.heat;
    let q_hi = f_hi.heat;
    let tau_lo = f_lo.stress[0];
    let tau_hi = f_hi.stress[0];

    let mut ys = Vec::with_capacity(ny);
    let mut us = Vec::with_capacity(ny);
    let mut ts = Vec::with_capacity(ny);
    let mut t_exacts = Vec::with_capacity(ny);
    let mut max_u_err = 0.0_f64;
    let mut max_t_err = 0.0_f64;
    let mut l2_t_sq = 0.0_f64;

    for j in 0..ny {
        let c = mesh.idx(i_mid, j, 0);
        let y = mesh.cell_centroid(c)[1];
        let eta = y / COUETTE_H;
        let prim = gas.cons_to_prim(&state.u[c]);
        let u_ex = COUETTE_U * eta;
        // White (3rd ed., 2006), Sec. 3-2.1, Eq. (3-11):
        let t_ex = COUETTE_T0
            + (COUETTE_T1 - COUETTE_T0) * eta
            + 0.5 * COUETTE_MU * COUETTE_U * COUETTE_U / k_exact * eta * (1.0 - eta);
        let u_err = (prim.u - u_ex).abs() / COUETTE_U;
        let t_err = (prim.t - t_ex).abs() / (COUETTE_T1 - COUETTE_T0);
        max_u_err = max_u_err.max(u_err);
        max_t_err = max_t_err.max(t_err);
        l2_t_sq += t_err * t_err;
        ys.push(y);
        us.push(prim.u);
        ts.push(prim.t);
        t_exacts.push(t_ex);
    }
    let l2_t_err = (l2_t_sq / ny as f64).sqrt();
    let q_lo_rel_err = (q_lo / q_lo_exact - 1.0).abs();
    let q_hi_rel_err = (q_hi / q_hi_exact - 1.0).abs();
    let q_max_rel_err = q_lo_rel_err.max(q_hi_rel_err);
    let tau_rel_err = ((tau_lo / tau_exact - 1.0).abs()).max((tau_hi / tau_exact - 1.0).abs());
    let energy_balance_rel_err = ((q_hi - q_lo) / work_exact - 1.0).abs();

    let solver_state = app.get_resource_ref::<SolverState>().unwrap();
    let rel_res = steady_rel(&app);
    let wall_secs = t0.elapsed().as_secs_f64();

    let json = format!(
        "{{\n\
  \"case\": \"couette\",\n\
  \"ny\": {ny},\n\
  \"dy\": {dy:.12e},\n\
  \"Br\": {br:.12e},\n\
  \"steps\": {},\n\
  \"time\": {:.12e},\n\
  \"rel_residual\": {rel_res:.12e},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"wall_secs\": {wall_secs:.4},\n\
  \"q_lo_exact\": {q_lo_exact:.12e},\n\
  \"q_hi_exact\": {q_hi_exact:.12e},\n\
  \"q_lo\": {q_lo:.12e},\n\
  \"q_hi\": {q_hi:.12e},\n\
  \"q_lo_rel_err\": {q_lo_rel_err:.12e},\n\
  \"q_hi_rel_err\": {q_hi_rel_err:.12e},\n\
  \"q_max_rel_err\": {q_max_rel_err:.12e},\n\
  \"tau_lo\": {tau_lo:.12e},\n\
  \"tau_hi\": {tau_hi:.12e},\n\
  \"tau_exact\": {tau_exact:.12e},\n\
  \"tau_rel_err\": {tau_rel_err:.12e},\n\
  \"energy_balance_rel_err\": {energy_balance_rel_err:.12e},\n\
  \"max_rel_u_err\": {max_u_err:.12e},\n\
  \"max_rel_t_err\": {max_t_err:.12e},\n\
  \"l2_rel_t_err\": {l2_t_err:.12e},\n\
  \"y\": {},\n\
  \"u\": {},\n\
  \"T\": {},\n\
  \"T_exact\": {}\n\
}}\n",
        solver_state.step,
        solver_state.time,
        host_name(),
        arch_string(),
        jarr(&ys),
        jarr(&us),
        jarr(&ts),
        jarr(&t_exacts),
    );
    write_json(out_path, &json);
    println!(
        "[couette ny={ny}] stop={stop_reason} steps={} q_lo_err={q_lo_rel_err:.3e} q_hi_err={q_hi_rel_err:.3e} T_err={max_t_err:.3e} wall={wall_secs:.1}s",
        solver_state.step
    );
}

// ── Case 3: Laminar flat-plate heat transfer (Blasius-Pohlhausen, Pr = 0.71) ─

fn geometric_y_edges(ny: usize, h_y: f64, r: f64) -> Vec<f64> {
    (0..=ny)
        .map(|j| {
            let s = j as f64 / ny as f64;
            h_y * (r.powf(s) - 1.0) / (r - 1.0)
        })
        .collect()
}

struct CoarseField {
    xs: Vec<f64>,
    ys: Vec<f64>,
    prim: Vec<PrimVar>, // row-major: j * nx + i
}

impl CoarseField {
    fn sample(&self, x: f64, y: f64, gas: &IdealGas) -> ConsVar {
        let nx = self.xs.len();
        let (i0, i1, wx) = bracket_1d(&self.xs, x);
        let (j0, j1, wy) = bracket_1d(&self.ys, y);
        let p00 = self.prim[j0 * nx + i0];
        let p10 = self.prim[j0 * nx + i1];
        let p01 = self.prim[j1 * nx + i0];
        let p11 = self.prim[j1 * nx + i1];
        let bilerp = |a: f64, b: f64, c: f64, d: f64| {
            (1.0 - wy) * ((1.0 - wx) * a + wx * b) + wy * ((1.0 - wx) * c + wx * d)
        };
        let rho = bilerp(p00.rho, p10.rho, p01.rho, p11.rho);
        let u = bilerp(p00.u, p10.u, p01.u, p11.u);
        let v = bilerp(p00.v, p10.v, p01.v, p11.v);
        let w = bilerp(p00.w, p10.w, p01.w, p11.w);
        let p = bilerp(p00.p, p10.p, p01.p, p11.p);
        let t = p / (rho * gas.r_gas);
        gas.prim_to_cons(&PrimVar::new(rho, u, v, w, p, t))
    }
}

fn bracket_1d(coords: &[f64], x: f64) -> (usize, usize, f64) {
    let n = coords.len();
    if x <= coords[0] {
        return (0, 0, 0.0);
    }
    if x >= coords[n - 1] {
        return (n - 1, n - 1, 0.0);
    }
    let hi = coords.partition_point(|&c| c < x);
    let lo = hi - 1;
    let w = (x - coords[lo]) / (coords[hi] - coords[lo]);
    (lo, hi, w)
}

/// Returns `(nx_up, nx_plate, ny)` for flat-plate refinement level `1..=4`.
/// `nx_up = nx_plate / 4` matches `FP_L_UP / FP_L = 0.25`, placing `x = 0.0`
/// on an exact cell face between `i = nx_up - 1` and `i = nx_up` at every level.
fn flat_plate_dims(level: usize) -> (usize, usize, usize) {
    match level {
        1 => (8, 32, 20),
        2 => (16, 64, 40),
        3 => (32, 128, 80),
        4 => (64, 256, 160),
        _ => panic!("flat_plate level must be 1..=4, got {level}"),
    }
}

/// Overrides the `YLo` ghost band with a [`Symmetry`] (slip, adiabatic)
/// boundary condition for cells upstream of the flat-plate leading edge
/// (`x < 0.0`). Registered in [`MeshScheduleSet::PreFlux`] so it runs after
/// `BoundaryPlugin`'s `IsothermalWall` fill and before inviscid/viscous fluxes.
fn upstream_symmetry_ylo_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let [ni, _nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let eos_ref: &dyn Eos = &*eos.0;
    for k in 0..nk {
        let kr = k + ng;
        for i in 0..ni {
            let ir = i + ng;
            let c_int = mesh.idx_raw(ir, ng, kr);
            if mesh.cell_centroid(c_int)[0] < 0.0 {
                let interior = state.u[c_int];
                let ghost = Symmetry.ghost(&interior, BoundarySide::YLo, eos_ref);
                for g in 0..ng {
                    let c_ghost = mesh.idx_raw(ir, g, kr);
                    state.u[c_ghost] = ghost;
                }
            }
        }
    }
}

fn build_and_march_flat_plate(
    level: usize,
    coarse: Option<&CoarseField>,
    t0: Instant,
    max_secs: f64,
    dqw_tol: f64,
) -> (App, &'static str) {
    let (nx_up, nx_plate, ny) = flat_plate_dims(level);
    let nx = nx_up + nx_plate;
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let a_inf = (GAMMA * R_GAS * FP_T_INF).sqrt();
    let u_inf = FP_M_INF * a_inf;
    let rho_inf = P0 / (R_GAS * FP_T_INF);
    let mu = rho_inf * u_inf * FP_L / FP_RE_L;
    let visc = Viscosity::Constant(mu);
    let pr = Prandtl(PR);

    let nz = 1usize;
    let ng = 2usize;
    let y_edges = geometric_y_edges(ny, FP_H_Y, FP_STRETCH_R);
    let dx = FP_L / nx_plate as f64;

    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [-FP_L_UP, 0.0, 0.0],
        bounds_hi: [FP_L, FP_H_Y, dx],
        x_edges: None,
        y_edges: Some(y_edges),
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SubsonicInflow {
                rho: rho_inf,
                u: u_inf,
                v: 0.0,
                w: 0.0,
                t: FP_T_INF,
            },
        )
        .with(BoundarySide::XHi, PressureOutlet { p: P0 })
        .with(BoundarySide::YLo, IsothermalWall::stationary(FP_T_WALL))
        .with(BoundarySide::YHi, PressureOutlet { p: P0 })
        .with_axis(2, SlipWall);

    let u_init = gas.prim_to_cons(&PrimVar::new(rho_inf, u_inf, 0.0, 0.0, P0, FP_T_INF));

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |_| u_init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_update_system(upstream_symmetry_ylo_system, MeshScheduleSet::PreFlux)
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.45,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(
            LocalTimeStepConfig {
                enabled: true,
                cfl: None,
                max_ratio: 30.0,
                ramp_steps: 200,
            },
        ))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::new(
            ResidualMonitorConfig { every: 200, reference_record: 0 },
        ))
        .add_plugins(SteadyStopPlugin::new(SteadyCriterion {
            rel_tol: 1e-6,
            abs_tol_mass: 0.0,
            patience: 3,
            min_steps: 600,
            divergence_factor: 1e5,
            normalise_on_peak: true,
        }));
    app.add_resource(visc);
    app.add_resource(pr);
    app.prepare();

    // Coarse-to-fine grid sequencing: prolongate converged coarse solution if provided.
    if let Some(cf) = coarse {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        for j in 0..ny {
            for i in 0..nx {
                let c = mesh.idx(i, j, 0);
                let pos = mesh.cell_centroid(c);
                state.u[c] = cf.sample(pos[0], pos[1], &gas);
            }
        }
    }

    let mut stop_reason = "complete";
    let max_steps: u64 = 250_000;
    let check_interval: u64 = 1000;
    let min_steps_qw: u64 = 3000;
    let mut last_checked: u64 = 0;
    let mut prev_qw: Vec<f64> = Vec::new();
    let mut qw_patience: usize = 0;
    let mut last_dqw_rel: f64 = 1.0;
    let re_min = 0.08 * FP_RE_L;
    let re_max = 0.80 * FP_RE_L;

    loop {
        app.run();
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if steady_reached(&app) {
            break;
        }
        if step >= last_checked + check_interval {
            last_checked = step;
            let mesh_r = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg_r = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state_r = reg_r.expect::<CfdState>("CfdState");
            let cells_r = viscous_cell_states_pr(&*mesh_r, &state_r.u, None, &gas, &visc, pr);
            let coord_r = axis_centre_coords(&*mesh_r);
            let hw = coord_r[1][ng] - coord_r[1][ng - 1];
            let mut cur_qw = Vec::with_capacity(nx);
            for i in 0..nx {
                let ir = i + ng;
                let cf = mesh_r.idx_raw(ir, ng, ng);
                let cg = mesh_r.idx_raw(ir, ng - 1, ng);
                let x = mesh_r.cell_centroid(cf)[0];
                let re_x = rho_inf * u_inf * x / mu;
                if (re_min..=re_max).contains(&re_x) {
                    cur_qw.push(viscous_face_flux(1, &cells_r[cg], &cells_r[cf], hw).heat);
                }
            }
            if !prev_qw.is_empty() && prev_qw.len() == cur_qw.len() {
                last_dqw_rel = prev_qw
                    .iter()
                    .zip(cur_qw.iter())
                    .map(|(a, b)| (b - a).abs() / b.abs().max(1e-12))
                    .fold(0.0_f64, f64::max);
                if step >= min_steps_qw && last_dqw_rel < dqw_tol {
                    qw_patience += 1;
                    if qw_patience >= 3 {
                        break;
                    }
                } else {
                    qw_patience = 0;
                }
            }
            prev_qw = cur_qw;
            if step.is_multiple_of(10000) {
                eprintln!(
                    "[flat_plate L{level}] step={step} rel_res={:.3e} dqw_rel={last_dqw_rel:.3e} wall={:.1}s",
                    steady_rel(&app),
                    t0.elapsed().as_secs_f64()
                );
            }
        }
        if step >= max_steps || t0.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_cap";
            break;
        }
    }
    (app, stop_reason)
}

fn extract_coarse_field(app: &App, level: usize, gas: &IdealGas) -> CoarseField {
    let (nx_up, nx_plate, ny) = flat_plate_dims(level);
    let nx = nx_up + nx_plate;
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let xs: Vec<f64> = (0..nx).map(|i| mesh.cell_centroid(mesh.idx(i, 0, 0))[0]).collect();
    let ys: Vec<f64> = (0..ny).map(|j| mesh.cell_centroid(mesh.idx(0, j, 0))[1]).collect();
    let mut prim = Vec::with_capacity(nx * ny);
    for j in 0..ny {
        for i in 0..nx {
            prim.push(gas.cons_to_prim(&state.u[mesh.idx(i, j, 0)]));
        }
    }
    CoarseField { xs, ys, prim }
}

fn run_flat_plate(level: usize, max_secs: f64, out_path: &str) {
    let t0 = Instant::now();
    let (nx_up, nx_plate, ny) = flat_plate_dims(level);
    let nx = nx_up + nx_plate;
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let a_inf = (GAMMA * R_GAS * FP_T_INF).sqrt();
    let u_inf = FP_M_INF * a_inf;
    let rho_inf = P0 / (R_GAS * FP_T_INF);
    let mu = rho_inf * u_inf * FP_L / FP_RE_L;
    let visc = Viscosity::Constant(mu);
    let pr = Prandtl(PR);
    let k_exact = thermal_conductivity_pr(mu, GAMMA, R_GAS, pr);
    let t_aw = FP_T_INF * (1.0 + PR.sqrt() * 0.5 * (GAMMA - 1.0) * FP_M_INF * FP_M_INF);

    let ng = 2usize;
    let y_edges = geometric_y_edges(ny, FP_H_Y, FP_STRETCH_R);
    let dy_wall = y_edges[1] - y_edges[0];
    let dx = FP_L / nx_plate as f64;
    let re_min = 0.08 * FP_RE_L;
    let re_max = 0.80 * FP_RE_L;

    // Coarse-to-fine grid sequencing through levels 1..=level.
    let mut coarse: Option<CoarseField> = None;
    for k in 1..level {
        let (sub_app, _) = build_and_march_flat_plate(k, coarse.as_ref(), t0, max_secs, 5e-4);
        let sub_steps = sub_app.get_resource_ref::<SolverState>().unwrap().step;
        eprintln!(
            "[flat_plate L{level}] prolongated L{k} after {sub_steps} steps (elapsed {:.1}s)",
            t0.elapsed().as_secs_f64()
        );
        coarse = Some(extract_coarse_field(&sub_app, k, &gas));
    }
    let t_level = Instant::now();
    let (app, stop_reason) =
        build_and_march_flat_plate(level, coarse.as_ref(), t_level, max_secs, 1e-4);

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let cells = viscous_cell_states_pr(&*mesh, &state.u, None, &gas, &visc, pr);
    let coord = axis_centre_coords(&*mesh);
    let kr = ng;
    let h_wall = coord[1][ng] - coord[1][ng - 1];

    let mut xs = Vec::with_capacity(nx_plate);
    let mut re_xs = Vec::with_capacity(nx_plate);
    let mut qw_s = Vec::with_capacity(nx_plate);
    let mut nu_xs = Vec::with_capacity(nx_plate);
    let mut nu_xs_tinf = Vec::with_capacity(nx_plate);
    let mut st_xs = Vec::with_capacity(nx_plate);
    let mut nu_exacts = Vec::with_capacity(nx_plate);
    let mut cf_xs = Vec::with_capacity(nx_plate);

    // Gate window: full decade Re_x in [4000, 40000] (x in [0.08, 0.80])
    let mut win_nu_rel_errs = Vec::new();
    let mut win_nu_tinf_rel_errs = Vec::new();
    let mut win_cf_rel_errs = Vec::new();
    let mut win_nu_over_sqrt_re = Vec::new();

    for i in nx_up..nx {
        let ir = i + ng;
        let c_fluid = mesh.idx_raw(ir, ng, kr);
        let c_ghost = mesh.idx_raw(ir, ng - 1, kr);
        let x = mesh.cell_centroid(c_fluid)[0];
        let re_x = rho_inf * u_inf * x / mu;

        let face = viscous_face_flux(1, &cells[c_ghost], &cells[c_fluid], h_wall);
        // q_y = -k dT/dy > 0 when T_wall > T_inf (heat flows from wall into fluid in +y).
        let q_w = face.heat;
        let tau_w = face.stress[0];

        let nu_x = q_w * x / (k_exact * (FP_T_WALL - t_aw));
        let nu_x_tinf = q_w * x / (k_exact * (FP_T_WALL - FP_T_INF));
        let st_x = nu_x / (re_x * PR);
        let nu_ex = POHLHAUSEN_THETA_PRIME_0 * re_x.sqrt();
        let cf_x = tau_w / (0.5 * rho_inf * u_inf * u_inf);
        let cf_ex = 2.0 * BLASIUS_FPP_0 / re_x.sqrt();

        xs.push(x);
        re_xs.push(re_x);
        qw_s.push(q_w);
        nu_xs.push(nu_x);
        nu_xs_tinf.push(nu_x_tinf);
        st_xs.push(st_x);
        nu_exacts.push(nu_ex);
        cf_xs.push(cf_x);

        if (re_min..=re_max).contains(&re_x) {
            win_nu_rel_errs.push((nu_x / nu_ex - 1.0).abs());
            win_nu_tinf_rel_errs.push((nu_x_tinf / nu_ex - 1.0).abs());
            win_cf_rel_errs.push((cf_x / cf_ex - 1.0).abs());
            win_nu_over_sqrt_re.push(nu_x / re_x.sqrt());
        }
    }

    let n_win = win_nu_rel_errs.len().max(1) as f64;
    let l2_nu_rel_err = (win_nu_rel_errs.iter().map(|e| e * e).sum::<f64>() / n_win).sqrt();
    let max_nu_rel_err = win_nu_rel_errs.iter().copied().fold(0.0_f64, f64::max);
    let mean_nu_rel_err = win_nu_rel_errs.iter().sum::<f64>() / n_win;
    let l2_nu_tinf_rel_err = (win_nu_tinf_rel_errs.iter().map(|e| e * e).sum::<f64>() / n_win).sqrt();
    let l2_cf_rel_err = (win_cf_rel_errs.iter().map(|e| e * e).sum::<f64>() / n_win).sqrt();
    let mean_theta_prime = win_nu_over_sqrt_re.iter().sum::<f64>() / n_win;

    let solver_state = app.get_resource_ref::<SolverState>().unwrap();
    let rel_res = steady_rel(&app);
    let wall_secs = t0.elapsed().as_secs_f64();

    let json = format!(
        "{{\n\
  \"case\": \"flat_plate\",\n\
  \"level\": {level},\n\
  \"nx\": {nx},\n\
  \"nx_up\": {nx_up},\n\
  \"nx_plate\": {nx_plate},\n\
  \"ny\": {ny},\n\
  \"L_up\": {FP_L_UP:.6},\n\
  \"dx\": {dx:.12e},\n\
  \"dy_wall\": {dy_wall:.12e},\n\
  \"Re_L\": {FP_RE_L:.6e},\n\
  \"Pr\": {PR:.6},\n\
  \"M_inf\": {FP_M_INF:.6},\n\
  \"T_inf\": {FP_T_INF:.6},\n\
  \"T_wall\": {FP_T_WALL:.6},\n\
  \"T_aw\": {t_aw:.12e},\n\
  \"steps\": {},\n\
  \"rel_residual\": {rel_res:.12e},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"wall_secs\": {wall_secs:.4},\n\
  \"window_re_min\": {re_min:.1},\n\
  \"window_re_max\": {re_max:.1},\n\
  \"window_n_stations\": {},\n\
  \"pohlhausen_theta_prime_0\": {POHLHAUSEN_THETA_PRIME_0:.12e},\n\
  \"measured_mean_theta_prime_0\": {mean_theta_prime:.12e},\n\
  \"l2_nu_rel_err\": {l2_nu_rel_err:.12e},\n\
  \"mean_nu_rel_err\": {mean_nu_rel_err:.12e},\n\
  \"max_nu_rel_err\": {max_nu_rel_err:.12e},\n\
  \"l2_nu_tinf_rel_err\": {l2_nu_tinf_rel_err:.12e},\n\
  \"l2_cf_rel_err\": {l2_cf_rel_err:.12e},\n\
  \"x\": {},\n\
  \"Re_x\": {},\n\
  \"q_w\": {},\n\
  \"Nu_x\": {},\n\
  \"Nu_x_tinf\": {},\n\
  \"St_x\": {},\n\
  \"Nu_x_exact\": {},\n\
  \"Cf_x\": {}\n\
}}\n",
        solver_state.step,
        host_name(),
        arch_string(),
        win_nu_rel_errs.len(),
        jarr(&xs),
        jarr(&re_xs),
        jarr(&qw_s),
        jarr(&nu_xs),
        jarr(&nu_xs_tinf),
        jarr(&st_xs),
        jarr(&nu_exacts),
        jarr(&cf_xs),
    );
    write_json(out_path, &json);
    println!(
        "[flat_plate L{level} {nx}x{ny}] stop={stop_reason} steps={} res={rel_res:.2e} L2_Nu_err={l2_nu_rel_err:.3e} mean_tp0={mean_theta_prime:.5} (ref={POHLHAUSEN_THETA_PRIME_0:.5}) L2_Cf_err={l2_cf_rel_err:.3e} wall={wall_secs:.1}s",
        solver_state.step
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let case = arg_str(&args, "--case", "conduction");
    let ny = arg_usize(&args, "--ny", 32);
    let level = arg_usize(&args, "--level", 1);
    let max_secs = arg_f64(&args, "--max-secs", 1200.0);
    let out = arg_str(&args, "--out", "out.json");

    match case.as_str() {
        "conduction" => run_conduction(ny, max_secs, &out),
        "conduction_ibm" => run_conduction_ibm(ny, 0.0, max_secs, &out),
        "conduction_ibm_offset" => run_conduction_ibm(ny, 0.25, max_secs, &out),
        "couette" => run_couette(ny, max_secs, &out),
        "flat_plate" => run_flat_plate(level, max_secs, &out),
        other => {
            eprintln!("unknown --case '{other}' (expected conduction | conduction_ibm | conduction_ibm_offset | couette | flat_plate)");
            std::process::exit(2);
        }
    }
}
