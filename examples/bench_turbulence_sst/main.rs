//! `bench_turbulence_sst` — Verification & Validation suite for `cfd_turbulence`
//! (Menter k-omega SST RANS model).
//!
//! Subcommands:
//!   mms           --out <json>
//!   flatplate     --level <1|2|3> [--variant sst-vm|sst-2003m] [--max-secs S] --out <json>
//!   flatplate-wf  --mode <on|off> [--max-secs S] --out <json>
//!   mixing-layer  --level <1|2|3> [--max-secs S] --out <json>
//!   round-jet     --pope <on|off> [--level <1|2>] [--max-secs S] --out <json>
//!
//! References:
//! - Menter, F. R. (1994), AIAA J. 32(8):1598-1605 (DOI: 10.2514/3.12149).
//! - NASA Turbulence Modeling Resource (TMR):
//!   https://tmbwg.github.io/turbmodels/sst.html
//!   https://tmbwg.github.io/turbmodels/flatplate_sst.html
//! - Pope, S. B. (2000), Turbulent Flows, §5.4.2; Delville (1994) / NASA TMR 2DML.

use std::env;
use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

use cfd_boundary::{
    BoundaryPlugin, BoundaryRegistry, IsothermalWall, NoSlipWall, Periodic, PressureOutlet,
    SlipWall, SubsonicInflow,
};
use cfd_eos::{Eos, IdealGas, Prandtl, TransportModel, Viscosity};
use cfd_riemann::Hllc;
use cfd_solver::{
    axis_centre_coords, viscous_cell_states_pr_turb, viscous_face_flux, CfdStatePlugin,
    FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter, SolverConfig,
    SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar, EddyViscosity, PrimVar, TurbulentPrandtl};
use cfd_steady::{
    steady_reached, LocalTimeStepConfig, LocalTimeSteppingPlugin, ResidualHistory,
    ResidualMonitorConfig, ResidualMonitorPlugin, SteadyCriterion, SteadyStopPlugin,
};
use cfd_turbulence::{
    assemble_sst_rhs, pope_beta2_effective, pope_vortex_stretching_invariant, SstBc,
    SstBoundaryRegistry, SstConfig, SstConstants, SstPlugin, SstState, SstVar, SstVariant,
    WallDistance, WallDistanceSpec, WallTreatment,
};
use field_core::{
    BoundarySide, FieldData, FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet,
    StructuredMesh, UniformMesh, UniformMeshConfig,
};
use grass_app::prelude::*;
use grass_scheduler::Res;

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
const PR_AIR: f64 = 0.72;
const PR_T: f64 = 0.90;

// NASA TMR 2DZP exact flow conditions (flatplate.html / flatplate_sst.html):
const TMR_M_INF: f64 = 0.2;
const TMR_T_INF: f64 = 300.0; // 540 deg R
const TMR_RE_UNIT: f64 = 5.0e6; // Re per unit length; plate x in [0, 2] => Re_L = 10^7
const TMR_X_PROBE: f64 = 0.970084071;

fn host_name() -> String {
    env::var("MAC_RUN_HOST")
        .or_else(|_| env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".to_string())
}

fn arch_string() -> String {
    format!("{}-{}", env::consts::ARCH, env::consts::OS)
}

fn jarr(xs: &[f64]) -> String {
    let mut s = String::from("[");
    for (i, x) in xs.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        s.push_str(&format!("{x:.12e}"));
    }
    s.push(']');
    s
}

fn write_json(path: &str, body: &str) {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(path, body).expect("write json");
}

fn steady_rel(app: &App) -> f64 {
    app.get_resource_ref::<ResidualHistory>()
        .and_then(|m| m.records.last().map(|r| r.rel_peak))
        .unwrap_or(f64::NAN)
}

// ─── Minimal JSON parser for tmr_2dzp_grids.json ─────────────────────────────

fn load_tmr_grid(level: usize) -> (Vec<f64>, Vec<f64>) {
    let key = match level {
        1 => "\"35x25\"",
        2 => "\"69x49\"",
        3 => "\"137x97\"",
        _ => panic!("NASA TMR flatplate level must be 1..=3, got {level}"),
    };
    let text = fs::read_to_string("examples/bench_turbulence_sst/reference/tmr_2dzp_grids.json")
        .expect("read tmr_2dzp_grids.json (run from repo root)");
    let pos = text.find(key).expect("grid key in tmr_2dzp_grids.json");
    let sub = &text[pos..];
    let x_edges = parse_json_array_after(sub, "\"x_edges\"");
    let y_edges = parse_json_array_after(sub, "\"y_edges\"");
    (x_edges, y_edges)
}

fn parse_json_array_after(text: &str, field: &str) -> Vec<f64> {
    let p = text.find(field).expect("json field");
    let after = &text[p + field.len()..];
    let open = after.find('[').expect("array [");
    let close = after[open..].find(']').expect("array ]");
    after[open + 1..open + close]
        .split(',')
        .map(|tok| tok.trim().parse::<f64>().expect("parse f64"))
        .collect()
}

// ─── Coarse-to-fine grid sequencing helper ───────────────────────────────────

struct CoarseRansField {
    xs: Vec<f64>,
    ys: Vec<f64>,
    prim: Vec<PrimVar>,
    k: Vec<f64>,
    omega: Vec<f64>,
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

impl CoarseRansField {
    fn from_app(app: &App, gas: &IdealGas) -> Self {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let cfd = reg.expect::<CfdState>("CfdState");
        let sst = reg.expect::<SstState>("SstState");
        let [nx, ny, _] = mesh.dims();
        let mut xs = Vec::with_capacity(nx);
        let mut ys = Vec::with_capacity(ny);
        for i in 0..nx {
            xs.push(mesh.cell_centroid(mesh.idx(i, 0, 0))[0]);
        }
        for j in 0..ny {
            ys.push(mesh.cell_centroid(mesh.idx(0, j, 0))[1]);
        }
        let mut prim = Vec::with_capacity(nx * ny);
        let mut k = Vec::with_capacity(nx * ny);
        let mut omega = Vec::with_capacity(nx * ny);
        for j in 0..ny {
            for i in 0..nx {
                let c = mesh.idx(i, j, 0);
                let p = gas.cons_to_prim(&cfd.u[c]);
                let rho = p.rho.max(1e-30);
                prim.push(p);
                k.push((sst.q[c].rho_k / rho).max(1e-14));
                omega.push((sst.q[c].rho_omega / rho).max(1e-10));
            }
        }
        Self { xs, ys, prim, k, omega }
    }

    fn sample(&self, x: f64, y: f64, gas: &IdealGas) -> (ConsVar, SstVar) {
        let nx = self.xs.len();
        let (i0, i1, wx) = bracket_1d(&self.xs, x);
        let (j0, j1, wy) = bracket_1d(&self.ys, y);
        let idx = |i: usize, j: usize| j * nx + i;
        let bilerp = |f: &dyn Fn(usize) -> f64| {
            (1.0 - wy) * ((1.0 - wx) * f(idx(i0, j0)) + wx * f(idx(i1, j0)))
                + wy * ((1.0 - wx) * f(idx(i0, j1)) + wx * f(idx(i1, j1)))
        };
        let rho = bilerp(&|id| self.prim[id].rho);
        let u = bilerp(&|id| self.prim[id].u);
        let v = bilerp(&|id| self.prim[id].v);
        let w = bilerp(&|id| self.prim[id].w);
        let p = bilerp(&|id| self.prim[id].p);
        let t = p / (rho * gas.r_gas);
        let k_val = bilerp(&|id| self.k[id]).max(1e-14);
        // Log-interpolate omega so steep near-wall gradients stay smooth.
        let w_val = bilerp(&|id| self.omega[id].ln()).exp().max(1e-10);
        let cons = gas.prim_to_cons(&PrimVar::new(rho, u, v, w, p, t));
        (cons, SstVar::new(rho * k_val, rho * w_val))
    }
}

// ─── Split YLo symmetry (x < 0) / no-slip wall (x >= 0) system ──────────────

fn flat_plate_ylo_symmetry_system(mesh: Res<UniformMesh>, reg: Res<FieldRegistry>) {
    let [nx, _, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let mut cfd = reg.expect_mut::<CfdState>("CfdState");
    for k in 0..nk {
        for i in 0..nx {
            let c_in = mesh.idx_raw(i + ng, ng, k + ng);
            if mesh.cell_centroid(c_in)[0] < 0.0 {
                // BoundaryPlugin applied NoSlipWall (-u, -v, -w) on YLo; restore +u, +w for SlipWall.
                let u_in = cfd.u[c_in];
                for g in 0..ng {
                    let c_g = mesh.idx_raw(i + ng, ng - 1 - g, k + ng);
                    let mut st = u_in;
                    st.rho_v = -st.rho_v;
                    cfd.u[c_g] = st;
                }
            }
        }
    }
}

// ─── Case 1a: NASA TMR 2DZP Flat Plate (Integrate-to-Wall) ──────────────────

#[allow(clippy::too_many_arguments)]
fn build_and_march_tmr_flatplate(
    x_edges: Vec<f64>,
    y_edges: Vec<f64>,
    variant: SstVariant,
    wall_treatment: WallTreatment,
    coarse: Option<&CoarseRansField>,
    t0: Instant,
    max_secs: f64,
    dcf_tol: f64,
    max_steps: u64,
) -> (App, &'static str, f64) {
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::default();
    let pr = Prandtl(PR_AIR);

    let a_inf = (GAMMA * R_GAS * TMR_T_INF).sqrt();
    let u_inf = TMR_M_INF * a_inf;
    let mu_inf = visc.mu(TMR_T_INF);
    let rho_inf = TMR_RE_UNIT * mu_inf / u_inf;
    let p_inf = rho_inf * R_GAS * TMR_T_INF;

    // Exact NASA TMR flatplate_sst.html freestream turbulence BCs:
    let k_inf = 9.0e-9 * a_inf * a_inf;
    let omega_inf = 1.0e-6 * rho_inf * a_inf * a_inf / mu_inf;

    let nx = x_edges.len() - 1;
    let ny = y_edges.len() - 1;
    let nz = 1usize;
    let ng = 2usize;
    let x_lo = x_edges[0];
    let x_hi = *x_edges.last().unwrap();
    let y_lo = y_edges[0];
    let y_hi = *y_edges.last().unwrap();
    let dz = (x_hi - x_lo) / nx as f64;

    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz,
        ng,
        bounds_lo: [x_lo, y_lo, 0.0],
        bounds_hi: [x_hi, y_hi, dz],
        x_edges: Some(x_edges),
        y_edges: Some(y_edges),
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SubsonicInflow { rho: rho_inf, u: u_inf, v: 0.0, w: 0.0, t: TMR_T_INF },
        )
        .with(BoundarySide::XHi, PressureOutlet { p: p_inf })
        .with(BoundarySide::YLo, NoSlipWall)
        .with(BoundarySide::YHi, PressureOutlet { p: p_inf })
        .with_axis(2, SlipWall);

    let sst_bcs = SstBoundaryRegistry::default()
        .with(BoundarySide::XLo, SstBc::Freestream { k: k_inf, omega: omega_inf })
        .with(BoundarySide::XHi, SstBc::Outflow)
        .with(
            BoundarySide::YLo,
            SstBc::SplitWall { is_wall: Arc::new(|pos| pos[0] >= 0.0) },
        )
        .with(BoundarySide::YHi, SstBc::Freestream { k: k_inf, omega: omega_inf })
        .with_axis(2, SstBc::Symmetry);

    let sst_cfg = SstConfig {
        variant,
        wall_treatment,
        pr_t: PR_T,
        ..SstConfig::default()
    };

    let u_init = gas.prim_to_cons(&PrimVar::new(rho_inf, u_inf, 0.0, 0.0, p_inf, TMR_T_INF));

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |_| u_init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(
            SstPlugin::<UniformMesh>::new(sst_cfg, k_inf, omega_inf, sst_bcs).with_wall_distance(
                WallDistanceSpec::Custom(Arc::new(|pos| {
                    let x = pos[0];
                    let y = pos[1].max(1e-12);
                    if x >= 0.0 {
                        y
                    } else {
                        (x * x + y * y).sqrt()
                    }
                })),
            ),
        )
        .add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(LocalTimeStepConfig {
            enabled: true,
            cfl: None,
            max_ratio: 500.0,
            ramp_steps: 400,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::new(ResidualMonitorConfig {
            every: 200,
            reference_record: 0,
        }))
        .add_plugins(SteadyStopPlugin::new(SteadyCriterion {
            rel_tol: 1e-7,
            abs_tol_mass: 0.0,
            patience: 3,
            min_steps: 1000,
            divergence_factor: 1e6,
            normalise_on_peak: true,
        }));
    // Apply symmetry on x < 0 of YLo right after BoundaryPlugin.
    app.add_update_system(flat_plate_ylo_symmetry_system, MeshScheduleSet::Boundary);
    app.add_resource(visc);
    app.add_resource(pr);
    app.prepare();

    if let Some(cf) = coarse {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut cfd = reg.expect_mut::<CfdState>("CfdState");
        let mut sst = reg.expect_mut::<SstState>("SstState");
        let mut eddy = reg.expect_mut::<EddyViscosity>("EddyViscosity");
        for j in 0..ny {
            for i in 0..nx {
                let c = mesh.idx(i, j, 0);
                let pos = mesh.cell_centroid(c);
                let (u_c, q_c) = cf.sample(pos[0], pos[1], &gas);
                cfd.u[c] = u_c;
                sst.q[c] = q_c;
                let rho = u_c.rho.max(1e-30);
                let k = (q_c.rho_k / rho).max(sst_cfg.k_min);
                let w = (q_c.rho_omega / rho).max(sst_cfg.omega_min);
                eddy.k[c] = k;
                eddy.mu_t[c] = (rho * k / w).max(0.0);
            }
        }
    }

    let q_inf = 0.5 * rho_inf * u_inf * u_inf;
    let mut stop_reason = "complete";
    let check_interval = 1000u64;
    let min_steps_cf = 4000u64;
    let mut last_checked = 0u64;
    let mut prev_cf: Vec<f64> = Vec::new();
    let mut patience = 0usize;
    let mut last_dcf = 1.0f64;

    loop {
        app.run();
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if steady_reached(&app) {
            break;
        }
        if step >= last_checked + check_interval {
            last_checked = step;
            let cf_now = sample_plate_cf(&app, &gas, &visc, pr, q_inf);
            if !prev_cf.is_empty() && prev_cf.len() == cf_now.len() {
                last_dcf = prev_cf
                    .iter()
                    .zip(cf_now.iter())
                    .map(|(a, b)| (b - a).abs() / b.abs().max(1e-8))
                    .fold(0.0f64, f64::max);
                if step >= min_steps_cf && last_dcf < dcf_tol {
                    patience += 1;
                    if patience >= 3 {
                        break;
                    }
                } else {
                    patience = 0;
                }
            }
            prev_cf = cf_now;
        }
        if step >= max_steps || t0.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_cap";
            break;
        }
    }

    // Run one final full substep cycle so ghosts & eddy viscosity are freshly updated.
    for _ in 0..3 {
        app.run();
    }
    (app, stop_reason, last_dcf)
}

fn sample_plate_cf(
    app: &App,
    gas: &IdealGas,
    visc: &Viscosity,
    pr: Prandtl,
    q_inf: f64,
) -> Vec<f64> {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let eddy = reg.expect::<EddyViscosity>("EddyViscosity");
    let [nx, _, _] = mesh.dims();
    let ng = mesh.n_ghost();
    let model = TransportModel::from_resources(*visc, pr);
    let cells = viscous_cell_states_pr_turb(
        &*mesh,
        &cfd.u,
        None,
        &eddy,
        gas,
        model,
        TurbulentPrandtl(PR_T),
    );
    let coord = axis_centre_coords(&*mesh);
    let hw = coord[1][ng] - coord[1][ng - 1];
    let mut cfs = Vec::new();
    for i in 0..nx {
        let ir = i + ng;
        let cf_cell = mesh.idx_raw(ir, ng, ng);
        let x = mesh.cell_centroid(cf_cell)[0];
        if (0.1..=1.9).contains(&x) {
            let cg = mesh.idx_raw(ir, ng - 1, ng);
            let tau_w = viscous_face_flux(1, &cells[cg], &cells[cf_cell], hw).stress[0];
            cfs.push(tau_w / q_inf);
        }
    }
    cfs
}

#[allow(clippy::too_many_arguments)]
fn extract_and_write_flatplate(
    app: &App,
    label: &str,
    variant_str: &str,
    wall_mode: &str,
    stop_reason: &str,
    last_dcf: f64,
    wall_secs: f64,
    out_path: &str,
) {
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::default();
    let pr = Prandtl(PR_AIR);

    let a_inf = (GAMMA * R_GAS * TMR_T_INF).sqrt();
    let u_inf = TMR_M_INF * a_inf;
    let mu_inf = visc.mu(TMR_T_INF);
    let rho_inf = TMR_RE_UNIT * mu_inf / u_inf;
    let q_inf = 0.5 * rho_inf * u_inf * u_inf;

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let eddy = reg.expect::<EddyViscosity>("EddyViscosity");
    let [nx, ny, _] = mesh.dims();
    let ng = mesh.n_ghost();

    let model = TransportModel::from_resources(visc, pr);
    let cells = viscous_cell_states_pr_turb(
        &*mesh,
        &cfd.u,
        None,
        &eddy,
        &gas,
        model,
        TurbulentPrandtl(PR_T),
    );
    let coord = axis_centre_coords(&*mesh);
    let hw = coord[1][ng] - coord[1][ng - 1];

    let mut xs = Vec::new();
    let mut rex = Vec::new();
    let mut cfs = Vec::new();
    let mut drag_int = 0.0f64;
    let mut plate_len = 0.0f64;
    let mut i_probe = 0usize;
    let mut best_dx = f64::INFINITY;

    for i in 0..nx {
        let ir = i + ng;
        let c_f = mesh.idx_raw(ir, ng, ng);
        let x = mesh.cell_centroid(c_f)[0];
        if x >= 0.0 {
            let c_g = mesh.idx_raw(ir, ng - 1, ng);
            let tau_w = viscous_face_flux(1, &cells[c_g], &cells[c_f], hw).stress[0];
            let cf = tau_w / q_inf;
            let dx_i = mesh.spacing(0, i);
            drag_int += cf * dx_i;
            plate_len += dx_i;
            xs.push(x);
            rex.push(TMR_RE_UNIT * x);
            cfs.push(cf);
            let d = (x - TMR_X_PROBE).abs();
            if d < best_dx {
                best_dx = d;
                i_probe = i;
            }
        }
    }

    // Interpolate Cf at exact x = 0.970084071.
    let (i0, i1, w) = bracket_1d(&xs, TMR_X_PROBE);
    let cf_097 = (1.0 - w) * cfs[i0] + w * cfs[i1];
    let cd = drag_int / plate_len.max(1e-30);

    // Extract u+(y+) profile at i_probe.
    let c_w = mesh.idx_raw(i_probe + ng, ng, ng);
    let c_wg = mesh.idx_raw(i_probe + ng, ng - 1, ng);
    let tau_w_probe = viscous_face_flux(1, &cells[c_wg], &cells[c_w], hw).stress[0].max(1e-30);
    let p_w = gas.cons_to_prim(&cfd.u[c_w]);
    let rho_w = p_w.rho;
    let mu_w = visc.mu(p_w.t);
    let u_tau = (tau_w_probe / rho_w).sqrt();
    let y_plus_1 = rho_w * u_tau * (0.5 * mesh.spacing(1, 0)) / mu_w;

    let mut y_plus_prof = Vec::with_capacity(ny);
    let mut u_plus_prof = Vec::with_capacity(ny);
    let mut mut_ratio_prof = Vec::with_capacity(ny);
    for j in 0..ny {
        let c = mesh.idx(i_probe, j, 0);
        let y = mesh.cell_centroid(c)[1];
        let p = gas.cons_to_prim(&cfd.u[c]);
        y_plus_prof.push(rho_w * u_tau * y / mu_w);
        u_plus_prof.push(p.u / u_tau);
        mut_ratio_prof.push(eddy.mu_t[c] / mu_inf);
    }

    let step = app.get_resource_ref::<SolverState>().unwrap().step;
    let rel_res = steady_rel(app);

    let json = format!(
        "{{\n\
  \"case\": \"{label}\",\n\
  \"variant\": \"{variant_str}\",\n\
  \"wall_treatment\": \"{wall_mode}\",\n\
  \"nx\": {nx},\n\
  \"ny\": {ny},\n\
  \"n_cells\": {},\n\
  \"steps\": {step},\n\
  \"rel_residual\": {rel_res:.12e},\n\
  \"last_dcf_rel\": {last_dcf:.12e},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"wall_secs\": {wall_secs:.4},\n\
  \"x_probe\": {TMR_X_PROBE:.12e},\n\
  \"cf_097\": {cf_097:.12e},\n\
  \"cd\": {cd:.12e},\n\
  \"y_plus_1_at_097\": {y_plus_1:.12e},\n\
  \"x\": {},\n\
  \"re_x\": {},\n\
  \"cf\": {},\n\
  \"y_plus\": {},\n\
  \"u_plus\": {},\n\
  \"mut_over_mu_inf\": {}\n\
}}\n",
        nx * ny,
        host_name(),
        arch_string(),
        jarr(&xs),
        jarr(&rex),
        jarr(&cfs),
        jarr(&y_plus_prof),
        jarr(&u_plus_prof),
        jarr(&mut_ratio_prof),
    );
    write_json(out_path, &json);
    println!(
        "[{label}] {nx}x{ny} stop={stop_reason} steps={step} Cf(0.97)={cf_097:.6e} CD={cd:.6e} y+1={y_plus_1:.3} dCf={last_dcf:.2e} wall={wall_secs:.1}s"
    );
}

fn run_flatplate(level: usize, variant_str: &str, max_secs: f64, out_path: &str) {
    let t0 = Instant::now();
    let variant = match variant_str {
        "sst-vm" => SstVariant::SstVm,
        "sst-2003m" => SstVariant::Sst2003m,
        other => panic!("unknown variant {other}"),
    };
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };

    // Coarse-to-fine grid sequencing: march L1 -> ... -> target level.
    let mut coarse: Option<CoarseRansField> = None;
    for lvl in 1..level {
        let (xe, ye) = load_tmr_grid(lvl);
        let budget = max_secs * 0.25;
        let (app_c, stop_c, dcf_c) = build_and_march_tmr_flatplate(
            xe,
            ye,
            variant,
            WallTreatment::IntegrateToWall,
            coarse.as_ref(),
            t0,
            budget,
            5e-4,
            60_000,
        );
        println!(
            "[flatplate L{level} pre-seq L{lvl}] stop={stop_c} steps={} dCf={dcf_c:.2e} elapsed={:.1}s",
            app_c.get_resource_ref::<SolverState>().unwrap().step,
            t0.elapsed().as_secs_f64()
        );
        coarse = Some(CoarseRansField::from_app(&app_c, &gas));
    }

    let (xe, ye) = load_tmr_grid(level);
    let (app, stop_reason, last_dcf) = build_and_march_tmr_flatplate(
        xe,
        ye,
        variant,
        WallTreatment::IntegrateToWall,
        coarse.as_ref(),
        t0,
        max_secs,
        2e-4,
        250_000,
    );
    let wall_secs = t0.elapsed().as_secs_f64();
    let label = format!("flatplate_L{level}_{variant_str}");
    extract_and_write_flatplate(
        &app,
        &label,
        variant_str,
        "integrate_to_wall",
        stop_reason,
        last_dcf,
        wall_secs,
        out_path,
    );
}

// ─── Case 1b: Wall-function coarse flat plate (y+ ~ 35-45) ───────────────────

fn geometric_edges(n: usize, lo: f64, hi: f64, dy0: f64) -> Vec<f64> {
    let total = hi - lo;
    // Solve dy0 * (r^n - 1) / (r - 1) = total for growth ratio r > 1.
    let mut r_lo = 1.0001f64;
    let mut r_hi = 2.0f64;
    for _ in 0..80 {
        let r_mid = 0.5 * (r_lo + r_hi);
        let sum = dy0 * (r_mid.powi(n as i32) - 1.0) / (r_mid - 1.0);
        if sum < total {
            r_lo = r_mid;
        } else {
            r_hi = r_mid;
        }
    }
    let r = 0.5 * (r_lo + r_hi);
    let mut edges = Vec::with_capacity(n + 1);
    edges.push(lo);
    let mut dy = dy0;
    for _ in 0..n {
        edges.push(edges.last().unwrap() + dy);
        dy *= r;
    }
    *edges.last_mut().unwrap() = hi;
    edges
}

fn run_flatplate_wf(mode: &str, max_secs: f64, out_path: &str) {
    let t0 = Instant::now();
    let wall_treatment = match mode {
        "on" => WallTreatment::standard_wall_function(),
        "off" => WallTreatment::IntegrateToWall,
        other => panic!("flatplate-wf --mode must be on|off, got {other}"),
    };

    // Reuse TMR 69x49 x-edges, with a coarse wall-function y-grid (ny = 32, dy1 = 4.0e-4 => y+ ~ 40).
    let (x_edges, _) = load_tmr_grid(2);
    let y_edges = geometric_edges(32, 0.0, 1.0, 4.0e-4);

    let (app, stop_reason, last_dcf) = build_and_march_tmr_flatplate(
        x_edges,
        y_edges,
        SstVariant::SstVm,
        wall_treatment,
        None,
        t0,
        max_secs,
        2e-4,
        120_000,
    );
    let wall_secs = t0.elapsed().as_secs_f64();
    let label = format!("flatplate_wf_{mode}");
    let wm = if mode == "on" { "wall_function" } else { "integrate_to_wall_coarse_control" };
    extract_and_write_flatplate(
        &app,
        &label,
        "sst-vm",
        wm,
        stop_reason,
        last_dcf,
        wall_secs,
        out_path,
    );
}

// ─── Case 2: 2-D Planar Turbulent Free Shear Layer (Mixing Layer) ───────────
// Delville (1994) / NASA TMR 2DML flow parameters:
//   U1 = 41.54 m/s (upper), U2 = 22.40 m/s (lower), lambda = (U1-U2)/(U1+U2) = 0.299343
//   T = 293 K, p = 101325 Pa, Tu_inf = 0.3%, d = inf (F1 = F2 = 0, outer SST / k-epsilon mode).

const ML_U1: f64 = 41.54;
const ML_U2: f64 = 22.40;
const ML_T_INF: f64 = 293.0;
const ML_P_INF: f64 = 101_325.0;
const ML_DELTA0: f64 = 0.008; // initial shear-layer half-thickness [m]

fn ml_inflow_profile(y: f64) -> (f64, f64, f64) {
    let u_avg = 0.5 * (ML_U1 + ML_U2);
    let du = ML_U1 - ML_U2;
    let u = u_avg + 0.5 * du * (y / ML_DELTA0).tanh();
    // Low freestream turbulence (mu_t/mu ~ 0.02) outside the shear layer,
    // with a supercritical turbulent seed in the initial shear core (y ~ 0)
    // so the layer develops into its self-similar turbulent state immediately.
    let k_bg = 1.0e-7 * u_avg * u_avg;
    let omega_bg = 10.0 * u_avg;
    let omega_0 = du / (2.0 * ML_DELTA0); // peak initial vorticity du/dy at y=0
    let sech2 = 1.0 / (y / ML_DELTA0).cosh().powi(2);
    let k = k_bg + 0.01 * du * du * sech2;
    let omega = omega_bg + (1.5 * omega_0 - omega_bg).max(0.0) * sech2;
    (u, k, omega)
}

fn mixing_layer_inflow_system(mesh: Res<UniformMesh>, reg: Res<FieldRegistry>) {
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let [_, ny, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let rho_inf = ML_P_INF / (R_GAS * ML_T_INF);
    let mut cfd = reg.expect_mut::<CfdState>("CfdState");
    let mut sst = reg.expect_mut::<SstState>("SstState");
    for k in 0..nk {
        for j in 0..ny {
            let c_in = mesh.idx_raw(ng, j + ng, k + ng);
            let p_in = gas.pressure(&cfd.u[c_in]);
            let y = mesh.cell_centroid(c_in)[1];
            let (u_val, k_val, w_val) = ml_inflow_profile(y);
            let cons = gas.prim_to_cons(&PrimVar::new(rho_inf, u_val, 0.0, 0.0, p_in, ML_T_INF));
            for g in 0..ng {
                let c_g = mesh.idx_raw(ng - 1 - g, j + ng, k + ng);
                cfd.u[c_g] = cons;
                sst.q[c_g] = SstVar::new(rho_inf * k_val, rho_inf * w_val);
            }
        }
    }
}

fn symmetric_stretched_y_edges(ny_half: usize, half_h: f64, dy0: f64) -> Vec<f64> {
    let pos = geometric_edges(ny_half, 0.0, half_h, dy0);
    let mut edges = Vec::with_capacity(2 * ny_half + 1);
    for &y in pos.iter().skip(1).rev() {
        edges.push(-y);
    }
    edges.extend_from_slice(&pos);
    edges
}

fn ml_dims(level: usize) -> (usize, usize, f64) {
    match level {
        1 => (48usize, 20usize, 0.003),
        2 => (96usize, 40usize, 0.0015),
        3 => (144usize, 60usize, 0.0010),
        _ => panic!("mixing-layer level must be 1..=3, got {level}"),
    }
}

fn build_and_march_mixing_layer(
    level: usize,
    coarse: Option<&CoarseRansField>,
    t0: Instant,
    max_secs: f64,
    ddw_tol: f64,
    max_steps: u64,
) -> (App, &'static str, f64) {
    let (nx, ny_half, dy0) = ml_dims(level);
    let ny = 2 * ny_half;
    let lx = 1.0;
    let half_h = 0.25;
    let y_edges = symmetric_stretched_y_edges(ny_half, half_h, dy0);
    let dx = lx / nx as f64;

    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::default();
    let pr = Prandtl(PR_AIR);
    let rho_inf = ML_P_INF / (R_GAS * ML_T_INF);

    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, -half_h, 0.0],
        bounds_hi: [lx, half_h, dx],
        x_edges: None,
        y_edges: Some(y_edges),
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SubsonicInflow { rho: rho_inf, u: 0.5 * (ML_U1 + ML_U2), v: 0.0, w: 0.0, t: ML_T_INF },
        )
        .with(BoundarySide::XHi, PressureOutlet { p: ML_P_INF })
        .with(BoundarySide::YLo, SlipWall)
        .with(BoundarySide::YHi, SlipWall)
        .with_axis(2, SlipWall);

    let sst_bcs = SstBoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SstBc::FreestreamFn(Arc::new(|pos| {
                let (_, k, w) = ml_inflow_profile(pos[1]);
                (k, w)
            })),
        )
        .with(BoundarySide::XHi, SstBc::Outflow)
        .with(BoundarySide::YLo, SstBc::Symmetry)
        .with(BoundarySide::YHi, SstBc::Symmetry)
        .with_axis(2, SstBc::Symmetry);

    let sst_cfg = SstConfig {
        variant: SstVariant::SstVm,
        wall_treatment: WallTreatment::IntegrateToWall,
        pr_t: PR_T,
        ..SstConfig::default()
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |pos| {
            let (u_val, _, _) = ml_inflow_profile(pos[1]);
            gas.prim_to_cons(&PrimVar::new(rho_inf, u_val, 0.0, 0.0, ML_P_INF, ML_T_INF))
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.45,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(
            SstPlugin::<UniformMesh>::with_init_fn(
                sst_cfg,
                |pos| {
                    let (_, k, w) = ml_inflow_profile(pos[1]);
                    (k, w)
                },
                sst_bcs,
            )
            // Wall-free shear layer: d = inf => F1 = F2 = 0 (pure outer SST / k-epsilon mode).
            .with_wall_distance(WallDistanceSpec::None),
        )
        .add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(LocalTimeStepConfig {
            enabled: true,
            cfl: None,
            max_ratio: 100.0,
            ramp_steps: 200,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::new(ResidualMonitorConfig {
            every: 200,
            reference_record: 0,
        }))
        .add_plugins(SteadyStopPlugin::new(SteadyCriterion {
            rel_tol: 1e-6,
            abs_tol_mass: 0.0,
            patience: 3,
            min_steps: 800,
            divergence_factor: 1e6,
            normalise_on_peak: true,
        }));
    app.add_update_system(mixing_layer_inflow_system, MeshScheduleSet::Boundary);
    app.add_resource(visc);
    app.add_resource(pr);
    app.prepare();

    if let Some(cf) = coarse {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut cfd = reg.expect_mut::<CfdState>("CfdState");
        let mut sst = reg.expect_mut::<SstState>("SstState");
        let mut eddy = reg.expect_mut::<EddyViscosity>("EddyViscosity");
        for j in 0..ny {
            for i in 0..nx {
                let c = mesh.idx(i, j, 0);
                let pos = mesh.cell_centroid(c);
                let (u_c, q_c) = cf.sample(pos[0], pos[1], &gas);
                cfd.u[c] = u_c;
                sst.q[c] = q_c;
                let rho = u_c.rho.max(1e-30);
                let k = (q_c.rho_k / rho).max(sst_cfg.k_min);
                let w = (q_c.rho_omega / rho).max(sst_cfg.omega_min);
                eddy.k[c] = k;
                eddy.mu_t[c] = (rho * k / w).max(0.0);
            }
        }
    }

    let mut stop_reason = "complete";
    let mut last_checked = 0u64;
    let mut prev_dw = Vec::new();
    let mut patience = 0usize;
    let mut last_ddw = 1.0f64;

    loop {
        app.run();
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if steady_reached(&app) {
            break;
        }
        if step >= last_checked + 1000 {
            last_checked = step;
            let (_, dw_vec) = measure_mixing_layer_thickness(&app, &gas);
            if !prev_dw.is_empty() && prev_dw.len() == dw_vec.len() {
                last_ddw = prev_dw
                    .iter()
                    .zip(dw_vec.iter())
                    .map(|(a, b)| (b - a).abs() / b.abs().max(1e-6))
                    .fold(0.0f64, f64::max);
                if step >= 3000 && last_ddw < ddw_tol {
                    patience += 1;
                    if patience >= 3 {
                        break;
                    }
                } else {
                    patience = 0;
                }
            }
            prev_dw = dw_vec;
        }
        if step >= max_steps || t0.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_cap";
            break;
        }
    }
    (app, stop_reason, last_ddw)
}

fn run_mixing_layer(level: usize, max_secs: f64, out_path: &str) {
    let t0 = Instant::now();
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let mut coarse: Option<CoarseRansField> = None;
    for lvl in 1..level {
        let (app_c, stop_c, ddw_c) =
            build_and_march_mixing_layer(lvl, coarse.as_ref(), t0, max_secs * 0.25, 5e-4, 40_000);
        println!(
            "[mixing_layer L{level} pre-seq L{lvl}] stop={stop_c} steps={} ddw={ddw_c:.2e} elapsed={:.1}s",
            app_c.get_resource_ref::<SolverState>().unwrap().step,
            t0.elapsed().as_secs_f64()
        );
        coarse = Some(CoarseRansField::from_app(&app_c, &gas));
    }
    let (app, stop_reason, last_ddw) =
        build_and_march_mixing_layer(level, coarse.as_ref(), t0, max_secs, 2e-4, 150_000);
    let (nx, ny_half, _) = ml_dims(level);
    let ny = 2 * ny_half;

    let (xs, dw) = measure_mixing_layer_thickness(&app, &gas);
    // Linear regression of delta_omega(x) over self-similar window x in [0.30, 0.85].
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut n_fit = 0usize;
    for (&x, &d) in xs.iter().zip(dw.iter()) {
        if (0.30..=0.85).contains(&x) && d.is_finite() && d > 0.0 {
            sx += x;
            sy += d;
            sxx += x * x;
            sxy += x * d;
            n_fit += 1;
        }
    }
    let nf = n_fit as f64;
    let d_dw_dx = (nf * sxy - sx * sy) / (nf * sxx - sx * sx).max(1e-30);
    let lambda = (ML_U1 - ML_U2) / (ML_U1 + ML_U2);
    let c_omega = d_dw_dx / lambda;

    // Extract self-similar velocity profiles at x = 0.4, 0.6, 0.8.
    let (eta_04, u_04) = extract_ml_profile(&app, &gas, 0.40);
    let (eta_06, u_06) = extract_ml_profile(&app, &gas, 0.60);
    let (eta_08, u_08) = extract_ml_profile(&app, &gas, 0.80);

    let step = app.get_resource_ref::<SolverState>().unwrap().step;
    let rel_res = steady_rel(&app);
    let wall_secs = t0.elapsed().as_secs_f64();

    let json = format!(
        "{{\n\
  \"case\": \"mixing_layer_L{level}\",\n\
  \"nx\": {nx},\n\
  \"ny\": {ny},\n\
  \"steps\": {step},\n\
  \"rel_residual\": {rel_res:.12e},\n\
  \"last_ddw_rel\": {last_ddw:.12e},\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"wall_secs\": {wall_secs:.4},\n\
  \"u1\": {ML_U1:.6},\n\
  \"u2\": {ML_U2:.6},\n\
  \"lambda\": {lambda:.12e},\n\
  \"d_delta_omega_dx\": {d_dw_dx:.12e},\n\
  \"c_omega\": {c_omega:.12e},\n\
  \"x\": {},\n\
  \"delta_omega\": {},\n\
  \"eta_04\": {},\n\
  \"u_norm_04\": {},\n\
  \"eta_06\": {},\n\
  \"u_norm_06\": {},\n\
  \"eta_08\": {},\n\
  \"u_norm_08\": {}\n\
}}\n",
        host_name(),
        arch_string(),
        jarr(&xs),
        jarr(&dw),
        jarr(&eta_04),
        jarr(&u_04),
        jarr(&eta_06),
        jarr(&u_06),
        jarr(&eta_08),
        jarr(&u_08),
    );
    write_json(out_path, &json);
    println!(
        "[mixing_layer L{level}] {nx}x{ny} stop={stop_reason} steps={step} d(dw)/dx={d_dw_dx:.5} C_omega={c_omega:.4} wall={wall_secs:.1}s"
    );
}

fn measure_mixing_layer_thickness(app: &App, gas: &IdealGas) -> (Vec<f64>, Vec<f64>) {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let [nx, ny, _] = mesh.dims();
    let mut xs = Vec::with_capacity(nx);
    let mut dw = Vec::with_capacity(nx);
    for i in 0..nx {
        let x = mesh.cell_centroid(mesh.idx(i, 0, 0))[0];
        let mut max_dudy = 0.0f64;
        for j in 1..ny - 1 {
            let c_lo = mesh.idx(i, j - 1, 0);
            let c_hi = mesh.idx(i, j + 1, 0);
            let u_lo = gas.cons_to_prim(&cfd.u[c_lo]).u;
            let u_hi = gas.cons_to_prim(&cfd.u[c_hi]).u;
            let dy = mesh.cell_centroid(c_hi)[1] - mesh.cell_centroid(c_lo)[1];
            let dudy = ((u_hi - u_lo) / dy).abs();
            if dudy > max_dudy {
                max_dudy = dudy;
            }
        }
        xs.push(x);
        dw.push((ML_U1 - ML_U2) / max_dudy.max(1e-12));
    }
    (xs, dw)
}

fn extract_ml_profile(app: &App, gas: &IdealGas, x_target: f64) -> (Vec<f64>, Vec<f64>) {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let [nx, ny, _] = mesh.dims();
    let mut i_best = 0usize;
    let mut best = f64::INFINITY;
    for i in 0..nx {
        let x = mesh.cell_centroid(mesh.idx(i, 0, 0))[0];
        if (x - x_target).abs() < best {
            best = (x - x_target).abs();
            i_best = i;
        }
    }
    let mut ys = Vec::with_capacity(ny);
    let mut us = Vec::with_capacity(ny);
    let mut max_dudy = 0.0f64;
    for j in 0..ny {
        let c = mesh.idx(i_best, j, 0);
        ys.push(mesh.cell_centroid(c)[1]);
        us.push(gas.cons_to_prim(&cfd.u[c]).u);
    }
    for j in 1..ny - 1 {
        let dudy = ((us[j + 1] - us[j - 1]) / (ys[j + 1] - ys[j - 1])).abs();
        if dudy > max_dudy {
            max_dudy = dudy;
        }
    }
    let delta_w = (ML_U1 - ML_U2) / max_dudy.max(1e-12);
    // Find y_05 where u = 0.5*(U1 + U2).
    let u_mid = 0.5 * (ML_U1 + ML_U2);
    let mut y05 = 0.0;
    for j in 0..ny - 1 {
        if (us[j] - u_mid) * (us[j + 1] - u_mid) <= 0.0 {
            let frac = (u_mid - us[j]) / (us[j + 1] - us[j]).max(1e-12);
            y05 = ys[j] + frac * (ys[j + 1] - ys[j]);
            break;
        }
    }
    let eta: Vec<f64> = ys.iter().map(|&y| (y - y05) / delta_w).collect();
    let u_norm: Vec<f64> = us.iter().map(|&u| (u - ML_U2) / (ML_U1 - ML_U2)).collect();
    (eta, u_norm)
}

// ─── Case 3: MMS & Positivity Gate ───────────────────────────────────────────

fn run_mms(out_path: &str) {
    let t0 = Instant::now();
    let gas = IdealGas::air();
    let visc = Viscosity::Constant(1.0e-2);
    let flux = Hllc;
    let cfg = SstConfig::default();
    let consts = SstConstants::for_variant(cfg.variant);
    let bcs = SstBoundaryRegistry::default()
        .with_axis(0, SstBc::Periodic)
        .with_axis(1, SstBc::Periodic)
        .with_axis(2, SstBc::Periodic);

    let rho0 = 1.2;
    let p0 = 101_325.0;
    let t_ref = p0 / (rho0 * gas.r_gas);
    let u_amp = 5.0;
    let k0 = 2.0;
    let ka = 0.5;
    let w0 = 100.0;
    let wa = 20.0;
    let two_pi = 2.0 * PI;

    let nys = [16usize, 32, 64, 128];
    let mut hs = Vec::new();
    let mut errs_k = Vec::new();
    let mut errs_w = Vec::new();

    for &ny in &nys {
        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx: 4,
            ny,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        });
        let n_tot = mesh.n_cells_total();
        let mut cfd = CfdState::default();
        cfd.resize(n_tot);
        let mut sst = SstState::default();
        sst.resize(n_tot);
        let mut eddy = EddyViscosity::default();
        eddy.resize(n_tot);
        let wdist = WallDistance { d: vec![f64::INFINITY; n_tot] };

        for c in 0..n_tot {
            let y = mesh.cell_centroid(c)[1];
            let u_vel = u_amp * (two_pi * y).sin();
            let k_val = k0 + ka * (two_pi * y).cos();
            let w_val = w0 + wa * (two_pi * y).sin();
            cfd.u[c] = gas.prim_to_cons(&PrimVar::new(rho0, u_vel, 0.0, 0.0, p0, t_ref));
            sst.q[c] = SstVar::new(rho0 * k_val, rho0 * w_val);
            eddy.mu_t[c] = rho0 * k_val / w_val;
            eddy.k[c] = k_val;
        }

        assemble_sst_rhs(
            &mesh, &cfd, &mut sst, &eddy, None, &gas, &gas, &visc, &flux, &cfg, &bcs, &wdist,
        );

        let mu = visc.mu(t_ref);
        let mut l2_k = 0.0;
        let mut l2_w = 0.0;
        for j in 0..ny {
            let c = mesh.idx(1, j, 0);
            let y = mesh.cell_centroid(c)[1];
            let s = (two_pi * y).sin();
            let cs = (two_pi * y).cos();
            let k_val = k0 + ka * cs;
            let dk_dy = -ka * two_pi * s;
            let d2k_dy2 = -ka * two_pi * two_pi * cs;
            let w_val = w0 + wa * s;
            let dw_dy = wa * two_pi * cs;
            let d2w_dy2 = -wa * two_pi * two_pi * s;
            let du_dy = u_amp * two_pi * cs;
            let omega_mag = du_dy.abs();
            let mut_val = rho0 * k_val / w_val;
            let dmut_dy = rho0 * (dk_dy * w_val - k_val * dw_dy) / (w_val * w_val);
            let gk = mu + consts.sigma_k2 * mut_val;
            let diff_k = consts.sigma_k2 * dmut_dy * dk_dy + gk * d2k_dy2;
            let gw = mu + consts.sigma_w2 * mut_val;
            let diff_w = consts.sigma_w2 * dmut_dy * dw_dy + gw * d2w_dy2;
            let p_k = (mut_val * omega_mag * omega_mag)
                .min(consts.prod_limiter_factor * consts.beta_star * rho0 * w_val * k_val);
            let exact_rk = diff_k + p_k - consts.beta_star * rho0 * w_val * k_val;
            let exact_rw = diff_w + consts.gamma2 * rho0 * omega_mag * omega_mag
                - consts.beta2 * rho0 * w_val * w_val
                + 2.0 * rho0 * consts.sigma_w2 * dk_dy * dw_dy / w_val;
            let num_rk = sst.rhs[c].rho_k - sst.d_rate_k[c] * sst.q[c].rho_k;
            let num_rw = sst.rhs[c].rho_omega - sst.d_rate_w[c] * sst.q[c].rho_omega;
            l2_k += (num_rk - exact_rk).powi(2);
            l2_w += (num_rw - exact_rw).powi(2);
        }
        hs.push(1.0 / ny as f64);
        errs_k.push((l2_k / ny as f64).sqrt());
        errs_w.push((l2_w / ny as f64).sqrt());
    }

    let order_k = (errs_k[2] / errs_k[3]).log2();
    let order_w = (errs_w[2] / errs_w[3]).log2();

    // Positivity check under stiff omega = 1e10.
    let mut positivity_ok = true;
    {
        let mesh_cfg = UniformMeshConfig {
            nx: 4,
            ny: 8,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.04, 0.01, 0.01],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let bcs_p = BoundaryRegistry::default()
            .with_axis(0, Periodic)
            .with_axis(2, SlipWall)
            .with(BoundarySide::YLo, IsothermalWall::stationary(t_ref))
            .with(BoundarySide::YHi, IsothermalWall::moving(t_ref, [100.0, 0.0, 0.0]));
        let sst_bcs_p = SstBoundaryRegistry::default()
            .with_axis(0, SstBc::Periodic)
            .with_axis(2, SstBc::Symmetry)
            .with(BoundarySide::YLo, SstBc::Wall)
            .with(BoundarySide::YHi, SstBc::Wall);
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
            .add_plugins(CfdStatePlugin::new(move |pos| {
                let u = 100.0 * (pos[1] / 0.01).clamp(0.0, 1.0);
                gas.prim_to_cons(&PrimVar::new(rho0, u, 0.0, 0.0, p0, t_ref))
            }))
            .add_plugins(IdealGasPlugin)
            .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs_p))
            .add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.4,
                viscous: true,
                fixed_dt: None,
            }))
            .add_plugins(SstPlugin::<UniformMesh>::new(cfg, 1e-12, 1e10, sst_bcs_p));
        app.add_resource(Viscosity::Constant(1.8e-5));
        app.prepare();
        for _ in 0..150 {
            app.run();
        }
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let cfd = reg.expect::<CfdState>("CfdState");
        let sst = reg.expect::<SstState>("SstState");
        let eddy = reg.expect::<EddyViscosity>("EddyViscosity");
        for j in 0..8 {
            for i in 0..4 {
                let c = mesh.idx(i, j, 0);
                let r = cfd.u[c].rho;
                let k = sst.q[c].rho_k / r;
                let w = sst.q[c].rho_omega / r;
                if !(k.is_finite() && k >= cfg.k_min && w.is_finite() && w >= cfg.omega_min && eddy.mu_t[c].is_finite() && eddy.mu_t[c] >= 0.0) {
                    positivity_ok = false;
                }
            }
        }
    }

    let wall_secs = t0.elapsed().as_secs_f64();
    let json = format!(
        "{{\n\
  \"case\": \"mms_and_positivity\",\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"wall_secs\": {wall_secs:.4},\n\
  \"h\": {},\n\
  \"l2_err_k\": {},\n\
  \"l2_err_omega\": {},\n\
  \"order_k\": {order_k:.6},\n\
  \"order_omega\": {order_w:.6},\n\
  \"positivity_ok\": {positivity_ok}\n\
}}\n",
        host_name(),
        arch_string(),
        jarr(&hs),
        jarr(&errs_k),
        jarr(&errs_w),
    );
    write_json(out_path, &json);
    println!(
        "[mms] order_k={order_k:.4} order_omega={order_w:.4} positivity_ok={positivity_ok} wall={wall_secs:.2}s"
    );
}

// ─── Case 4: 3-D Quarter-Domain Free Round Jet (Pope 1978 verification) ──────
// Subsonic free round jet (M_e = 0.30, Re_D ~ 1.33e5, d = inf => F1 = F2 = 0):
// Empirical centerline velocity decay at H/D = 8: u_c / U_e ~ 0.72-0.77
// (Wygnanski & Fiedler 1969; Panchapakesan & Lumley 1993; Hussein et al. 1994;
// Pope 2000 Table 5.1: B_u ~ 5.8-6.1, S = dr_{1/2}/dx ~ 0.094-0.096).
// Standard SST (pope_round_jet = false) over-spreads and under-predicts u_c(8D)/U_e;
// Pope (1978) / Wilcox (2006) vortex-stretching correction reduces beta_2 in the
// 3-D shear layer and recovers higher centerline velocity and slower spreading.

const RJ_D: f64 = 0.02;
const RJ_T_INF: f64 = 300.0;
const RJ_P_INF: f64 = 101_325.0;
const RJ_M_JET: f64 = 0.30;

fn rj_jet_speed() -> f64 {
    RJ_M_JET * (GAMMA * R_GAS * RJ_T_INF).sqrt()
}

fn rj_inflow_profile(y: f64, z: f64) -> (f64, f64, f64) {
    let r = (y * y + z * z).sqrt();
    let r_jet = 0.5 * RJ_D;
    let delta0 = 0.05 * RJ_D;
    let u_jet = rj_jet_speed();
    let u_co = 0.02 * u_jet;
    let eta = (r - r_jet) / (2.0 * delta0);
    let f = 0.5 * (1.0 - eta.tanh());
    let u = u_co + (u_jet - u_co) * f;

    let rho_inf = RJ_P_INF / (R_GAS * RJ_T_INF);
    let mu_inf = Viscosity::default().mu(RJ_T_INF);
    let i_jet = 0.05;
    let k_jet = 1.5 * (i_jet * u_jet).powi(2);
    let w_jet = rho_inf * k_jet / (100.0 * mu_inf);

    let i_co = 0.002;
    let k_co = 1.5 * (i_co * u_jet).powi(2);
    let w_co = rho_inf * k_co / (0.1 * mu_inf);

    let k = k_co + (k_jet - k_co) * f;
    let w = w_co + (w_jet - w_co) * f;
    (u, k, w)
}

fn round_jet_inflow_system(mesh: Res<UniformMesh>, reg: Res<FieldRegistry>) {
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let [_, ny, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let mut cfd = reg.expect_mut::<CfdState>("CfdState");
    let mut sst = reg.expect_mut::<SstState>("SstState");
    for k in 0..nk {
        for j in 0..ny {
            let c_in = mesh.idx_raw(ng, j + ng, k + ng);
            let p_in = gas.pressure(&cfd.u[c_in]).max(1000.0);
            let pos = mesh.cell_centroid(c_in);
            let (u_val, k_val, w_val) = rj_inflow_profile(pos[1], pos[2]);
            let rho_in = p_in / (R_GAS * RJ_T_INF);
            let cons = gas.prim_to_cons(&PrimVar::new(rho_in, u_val, 0.0, 0.0, p_in, RJ_T_INF));
            for g in 0..ng {
                let c_g = mesh.idx_raw(ng - 1 - g, j + ng, k + ng);
                cfd.u[c_g] = cons;
                sst.q[c_g] = SstVar::new(rho_in * k_val, rho_in * w_val);
            }
        }
    }
}

fn rj_dims(level: usize) -> (usize, usize, f64) {
    match level {
        1 => (48usize, 18usize, 0.125 * RJ_D),
        2 => (60usize, 24usize, 0.10 * RJ_D),
        _ => panic!("round-jet level must be 1 or 2, got {level}"),
    }
}

fn measure_rj_centerline(app: &App, gas: &IdealGas) -> (Vec<f64>, Vec<f64>) {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let [nx, _, _] = mesh.dims();
    let u_jet = rj_jet_speed();
    let mut x_d = Vec::with_capacity(nx);
    let mut uc = Vec::with_capacity(nx);
    for i in 0..nx {
        let c = mesh.idx(i, 0, 0);
        let x = mesh.cell_centroid(c)[0];
        let u = gas.cons_to_prim(&cfd.u[c]).u;
        x_d.push(x / RJ_D);
        uc.push(u / u_jet);
    }
    (x_d, uc)
}

fn interp_1d(xs: &[f64], ys: &[f64], target: f64) -> f64 {
    for w in 0..xs.len().saturating_sub(1) {
        if xs[w] <= target && target <= xs[w + 1] {
            let t = (target - xs[w]) / (xs[w + 1] - xs[w]).max(1e-30);
            return ys[w] + t * (ys[w + 1] - ys[w]);
        }
    }
    f64::NAN
}

fn measure_rj_half_widths(app: &App, gas: &IdealGas) -> (Vec<f64>, Vec<f64>) {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let [nx, ny, _] = mesh.dims();
    let u_co = 0.02 * rj_jet_speed();
    let mut x_d = Vec::with_capacity(nx);
    let mut r_half_d = Vec::with_capacity(nx);
    for i in 0..nx {
        let c0 = mesh.idx(i, 0, 0);
        let x = mesh.cell_centroid(c0)[0];
        let uc = gas.cons_to_prim(&cfd.u[c0]).u;
        let target = u_co + 0.5 * (uc - u_co);
        let mut rh = f64::NAN;
        for j in 0..ny - 1 {
            let ca = mesh.idx(i, j, 0);
            let cb = mesh.idx(i, j + 1, 0);
            let ya = mesh.cell_centroid(ca)[1];
            let yb = mesh.cell_centroid(cb)[1];
            let ua = gas.cons_to_prim(&cfd.u[ca]).u;
            let ub = gas.cons_to_prim(&cfd.u[cb]).u;
            if ua >= target && ub <= target {
                let t = (ua - target) / (ua - ub).max(1e-30);
                rh = ya + t * (yb - ya);
                break;
            }
        }
        x_d.push(x / RJ_D);
        r_half_d.push(rh / RJ_D);
    }
    (x_d, r_half_d)
}

fn measure_rj_pope_diagnostics(app: &App) -> (f64, f64) {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let sst = reg.expect::<SstState>("SstState");
    let [nx, ny, nz] = mesh.dims();
    let ng = mesh.n_ghost();
    let coord = axis_centre_coords(&*mesh);
    let consts = SstConstants::for_variant(SstVariant::SstVm);
    let mut max_chi = 0.0f64;
    let mut min_beta2_ratio = 1.0f64;
    for k_i in 0..nz {
        for j_i in 0..ny {
            for i_i in 0..nx {
                let raw = [i_i + ng, j_i + ng, k_i + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                let rho = cfd.u[c].rho.max(1e-30);
                let w = (sst.q[c].rho_omega / rho).max(1e-10);
                let mut grad = [[0.0f64; 3]; 3];
                for axis in 0..3 {
                    let mut lo = raw;
                    let mut hi = raw;
                    lo[axis] -= 1;
                    hi[axis] += 1;
                    let v_lo = cfd.u[mesh.idx_raw(lo[0], lo[1], lo[2])].velocity();
                    let v_hi = cfd.u[mesh.idx_raw(hi[0], hi[1], hi[2])].velocity();
                    let span = coord[axis][raw[axis] + 1] - coord[axis][raw[axis] - 1];
                    for m in 0..3 {
                        grad[m][axis] = (v_hi[m] - v_lo[m]) / span;
                    }
                }
                let chi = pope_vortex_stretching_invariant(&grad, consts.beta_star, w);
                if chi > max_chi {
                    max_chi = chi;
                }
                let ratio =
                    pope_beta2_effective(consts.beta2, consts.beta_star, chi) / consts.beta2;
                if ratio < min_beta2_ratio {
                    min_beta2_ratio = ratio;
                }
            }
        }
    }
    (max_chi, min_beta2_ratio)
}

fn run_round_jet(pope: bool, level: usize, max_secs: f64, out_path: &str) {
    let t0 = Instant::now();
    let (nx, n_tr, dy0) = rj_dims(level);
    let lx = 12.0 * RJ_D;
    let l_tr = 4.0 * RJ_D;
    let tr_edges = geometric_edges(n_tr, 0.0, l_tr, dy0);

    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::default();
    let pr = Prandtl(PR_AIR);
    let rho_inf = RJ_P_INF / (R_GAS * RJ_T_INF);
    let u_jet = rj_jet_speed();

    let mesh_cfg = UniformMeshConfig {
        nx,
        ny: n_tr,
        nz: n_tr,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [lx, l_tr, l_tr],
        x_edges: None,
        y_edges: Some(tr_edges.clone()),
        z_edges: Some(tr_edges),
    };

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SubsonicInflow { rho: rho_inf, u: u_jet, v: 0.0, w: 0.0, t: RJ_T_INF },
        )
        .with(BoundarySide::XHi, PressureOutlet { p: RJ_P_INF })
        .with(BoundarySide::YLo, SlipWall)
        .with(BoundarySide::YHi, PressureOutlet { p: RJ_P_INF })
        .with(BoundarySide::ZLo, SlipWall)
        .with(BoundarySide::ZHi, PressureOutlet { p: RJ_P_INF });

    let sst_bcs = SstBoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SstBc::FreestreamFn(Arc::new(|pos| {
                let (_, k, w) = rj_inflow_profile(pos[1], pos[2]);
                (k, w)
            })),
        )
        .with(BoundarySide::XHi, SstBc::Outflow)
        .with(BoundarySide::YLo, SstBc::Symmetry)
        .with(BoundarySide::YHi, SstBc::Outflow)
        .with(BoundarySide::ZLo, SstBc::Symmetry)
        .with(BoundarySide::ZHi, SstBc::Outflow);

    let sst_cfg = SstConfig {
        variant: SstVariant::SstVm,
        wall_treatment: WallTreatment::IntegrateToWall,
        pope_round_jet: pope,
        pr_t: PR_T,
        ..SstConfig::default()
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |pos| {
            let (u_val, _, _) = rj_inflow_profile(pos[1], pos[2]);
            gas.prim_to_cons(&PrimVar::new(rho_inf, u_val, 0.0, 0.0, RJ_P_INF, RJ_T_INF))
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.45,
            viscous: true,
            fixed_dt: None,
        }))
        .add_plugins(
            SstPlugin::<UniformMesh>::with_init_fn(
                sst_cfg,
                |pos| {
                    let (_, k, w) = rj_inflow_profile(pos[1], pos[2]);
                    (k, w)
                },
                sst_bcs,
            )
            .with_wall_distance(WallDistanceSpec::None),
        )
        .add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(LocalTimeStepConfig {
            enabled: true,
            cfl: None,
            max_ratio: 20.0,
            ramp_steps: 200,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::new(ResidualMonitorConfig {
            every: 200,
            reference_record: 0,
        }))
        .add_plugins(SteadyStopPlugin::new(SteadyCriterion {
            rel_tol: 1e-6,
            abs_tol_mass: 0.0,
            patience: 3,
            min_steps: 1000,
            divergence_factor: 1e6,
            normalise_on_peak: true,
        }));
    app.add_update_system(round_jet_inflow_system, MeshScheduleSet::Boundary);
    app.add_resource(visc);
    app.add_resource(pr);
    app.prepare();

    let mut stop_reason = "complete";
    let mut last_checked = 0u64;
    let mut prev_uc = Vec::new();
    let mut patience = 0usize;
    let mut last_duc = 1.0f64;
    let max_steps = 20_000u64;

    loop {
        app.run();
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if steady_reached(&app) {
            break;
        }
        if step >= last_checked + 250 {
            last_checked = step;
            let (xd, uc) = measure_rj_centerline(&app, &gas);
            if !prev_uc.is_empty() && prev_uc.len() == uc.len() {
                last_duc = prev_uc
                    .iter()
                    .zip(uc.iter())
                    .map(|(a, b)| (b - a).abs())
                    .fold(0.0f64, f64::max);
                let uc8 = interp_1d(&xd, &uc, 8.0);
                println!(
                    "[round_jet pope={pope} L{level}] step={step} uc(8D)/Ue={uc8:.4} last_duc={last_duc:.2e} rel={:.2e} elapsed={:.1}s",
                    steady_rel(&app),
                    t0.elapsed().as_secs_f64()
                );
                if step >= 1500 && last_duc < 2e-4 {
                    patience += 1;
                    if patience >= 3 {
                        break;
                    }
                } else {
                    patience = 0;
                }
            }
            prev_uc = uc;
        }
        if step >= max_steps || t0.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_cap";
            break;
        }
    }

    let steps = app.get_resource_ref::<SolverState>().unwrap().step;
    let wall_secs = t0.elapsed().as_secs_f64();
    let (xd, uc) = measure_rj_centerline(&app, &gas);
    let (_, rh_d) = measure_rj_half_widths(&app, &gas);
    let (max_chi, min_f_beta) = measure_rj_pope_diagnostics(&app);

    let uc_4d = interp_1d(&xd, &uc, 4.0);
    let uc_6d = interp_1d(&xd, &uc, 6.0);
    let uc_8d = interp_1d(&xd, &uc, 8.0);
    let uc_10d = interp_1d(&xd, &uc, 10.0);

    // Linear fit of spreading rate S = d(r_{1/2})/dx over x/D in [6.0, 10.0].
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut n_fit = 0usize;
    for (&x, &r) in xd.iter().zip(rh_d.iter()) {
        if (6.0..=10.0).contains(&x) && r.is_finite() {
            sx += x;
            sy += r;
            sxx += x * x;
            sxy += x * r;
            n_fit += 1;
        }
    }
    let nf = n_fit as f64;
    let spreading_rate =
        if n_fit >= 2 { (nf * sxy - sx * sy) / (nf * sxx - sx * sx).max(1e-30) } else { f64::NAN };

    let json = format!(
        "{{\n\
  \"case\": \"free_round_jet_3d\",\n\
  \"pope_round_jet\": {pope},\n\
  \"level\": {level},\n\
  \"mesh\": [{nx}, {n_tr}, {n_tr}],\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"steps\": {steps},\n\
  \"wall_secs\": {wall_secs:.2},\n\
  \"last_duc\": {last_duc:.6e},\n\
  \"rel_resid\": {:.6e},\n\
  \"uc_over_ue_4d\": {uc_4d:.6},\n\
  \"uc_over_ue_6d\": {uc_6d:.6},\n\
  \"uc_over_ue_8d\": {uc_8d:.6},\n\
  \"uc_over_ue_10d\": {uc_10d:.6},\n\
  \"spreading_rate_6_10d\": {spreading_rate:.6},\n\
  \"max_chi_omega\": {max_chi:.6e},\n\
  \"min_f_beta\": {min_f_beta:.6},\n\
  \"x_over_d\": {},\n\
  \"uc_over_ue\": {},\n\
  \"r_half_over_d\": {}\n\
}}\n",
        host_name(),
        arch_string(),
        steady_rel(&app),
        jarr(&xd),
        jarr(&uc),
        jarr(&rh_d),
    );
    write_json(out_path, &json);
    println!(
        "[round_jet pope={pope} L{level}] DONE stop={stop_reason} steps={steps} uc(8D)/Ue={uc_8d:.4} S={spreading_rate:.4} max_chi={max_chi:.3e} min_fb={min_f_beta:.4} wall={wall_secs:.1}s"
    );
}

// ─── CLI dispatch ────────────────────────────────────────────────────────────

fn arg_val(args: &[String], flag: &str, default: &str) -> String {
    args.windows(2)
        .find(|w| w[0] == flag)
        .map(|w| w[1].clone())
        .unwrap_or_else(|| default.to_string())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!(
            "Usage:\n  bench_turbulence_sst mms --out <json>\n  \
             bench_turbulence_sst flatplate --level <1|2|3> [--variant sst-vm|sst-2003m] [--max-secs S] --out <json>\n  \
             bench_turbulence_sst flatplate-wf --mode <on|off> [--max-secs S] --out <json>\n  \
             bench_turbulence_sst mixing-layer --level <1|2|3> [--max-secs S] --out <json>\n  \
             bench_turbulence_sst round-jet --pope <on|off> [--level <1|2>] [--max-secs S] --out <json>"
        );
        std::process::exit(2);
    }

    let out = arg_val(&args, "--out", "examples/bench_turbulence_sst/out/result.json");
    let max_secs: f64 = arg_val(&args, "--max-secs", "1200").parse().expect("max-secs");

    match args[1].as_str() {
        "mms" => run_mms(&out),
        "flatplate" => {
            let level: usize = arg_val(&args, "--level", "1").parse().expect("level");
            let variant = arg_val(&args, "--variant", "sst-vm");
            run_flatplate(level, &variant, max_secs, &out);
        }
        "flatplate-wf" => {
            let mode = arg_val(&args, "--mode", "on");
            run_flatplate_wf(&mode, max_secs, &out);
        }
        "mixing-layer" => {
            let level: usize = arg_val(&args, "--level", "1").parse().expect("level");
            run_mixing_layer(level, max_secs, &out);
        }
        "round-jet" => {
            let pope = match arg_val(&args, "--pope", "off").as_str() {
                "on" | "true" | "1" => true,
                "off" | "false" | "0" => false,
                other => panic!("--pope must be on|off, got {other}"),
            };
            let level: usize = arg_val(&args, "--level", "1").parse().expect("level");
            run_round_jet(pope, level, max_secs, &out);
        }
        other => {
            eprintln!("Unknown subcommand: {other}");
            std::process::exit(2);
        }
    }
}
