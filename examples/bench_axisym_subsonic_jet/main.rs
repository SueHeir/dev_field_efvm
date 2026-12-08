//! NASA TMR Axisymmetric Subsonic Jet (`jetsubsonic_val.html`, Set Point 3)
//! verification & validation harness running directly in cylindrical `(z, r)`
//! coordinates via [`field_efvm_axisym::AxisymmetricMesh`],
//! [`field_efvm_solver::AxisymViscousPlugin`], and
//! [`field_efvm_turbulence::SstPlugin`] (both baseline `SST-Vm` and opt-in
//! Pope 1978 vortex-stretching round-jet correction).
//!
//! # Primary References
//! - Bridges, J. and Wernet, M. P. (2010), AIAA 2010-3751; NASA/TM-2011-216807
//!   (ARN2 unheated subsonic jet, Set Point 3: $R_j = 1\text{ in} = 0.0254\text{ m}$,
//!   $M_j = 0.51$, $M_\infty = 0.01$, $T_{0,j} = T_\infty = 294.44\text{ K}$).
//! - NASA Langley Turbulence Modeling Resource (TMR):
//!   `https://tmbwg.github.io/turbmodels/jetsubsonic_val.html` and
//!   `jetsubsonic_val_sstv.html` (WIND `SST-Vm` and Bridges & Wernet PIV data
//!   committed verbatim in `examples/bench_axisym_subsonic_jet/reference/`).
//! - Pope, S. B. (1978), "An Explanation of the Turbulent Round-Jet/Plane-Jet
//!   Anomaly," *AIAA J.* 16(3):279–281 ($C_{\varepsilon 3} = 0.79$).

use std::fs;
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, MeshScheduleSet,
    StructuredMesh, UniformMeshConfig,
};
use field_efvm_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, PressureOutlet, SlipWall};
use field_efvm_eos::{Eos, IdealGas, Prandtl, Viscosity};
use field_efvm_solver::{
    AxisymAxes, AxisymViscousPlugin, IdealGasPlugin, IntegratorPlugin, SlopeLimiter, SolverConfig,
    SolverState,
};
use field_efvm_state::{CfdState, EddyViscosity, PrimVar};
use field_efvm_turbulence::{
    cell_grad_u_axisym, pope_beta2_effective, pope_vortex_stretching_invariant, SstBc,
    SstBoundaryRegistry, SstConfig, SstConstants, SstPlugin, SstState, SstVariant, SstWorkspace,
    WallDistanceSpec, WallTreatment,
};
use grass_app::prelude::*;
use grass_scheduler::Res;

// ─── Exact NASA TMR ASJ Set Point 3 conditions ───────────────────────────────

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
const PR_AIR: f64 = 0.72;
const PR_T: f64 = 0.90;

/// ARN2 nozzle radius = 1.0 inch = 0.0254 m; diameter D_j = 0.0508 m.
const D_JET: f64 = 0.0508;
const R_JET: f64 = 0.5 * D_JET;
/// Jet exit Mach number M_j = u_j / a_j = 0.51 (acoustic Mach u_j / a_inf ~ 0.50).
const M_JET: f64 = 0.51;
/// Ambient co-flow Mach number M_ref = 0.01 (NASA TMR specification).
const M_AMB: f64 = 0.01;
/// Ambient static temperature 530 deg R = 294.444 K (unheated: T_0,j = T_inf).
const T_INF: f64 = 294.444_444_444_444_46;
/// Ambient static pressure 14.3 psia = 98,595.0 Pa (NASA TMR WIND input).
const P_INF: f64 = 98_595.0;
/// Smooth lip shear-layer thickness at nozzle exit z = 0 (4% of D_j).
const LIP_DELTA: f64 = 0.04 * D_JET;

const STATIONS_X_OVER_D: [f64; 5] = [2.0, 5.0, 10.0, 15.0, 20.0];

#[inline]
fn jet_exit_conditions() -> (f64, f64, f64, f64, f64) {
    let t_jet = T_INF / (1.0 + 0.5 * (GAMMA - 1.0) * M_JET * M_JET);
    let a_jet = (GAMMA * R_GAS * t_jet).sqrt();
    let u_jet = M_JET * a_jet;
    let a_inf = (GAMMA * R_GAS * T_INF).sqrt();
    let u_amb = M_AMB * a_inf;
    (u_jet, t_jet, u_amb, a_jet, a_inf)
}

/// Smooth hyperbolic-tangent jet-exit profile at `z = 0` returning
/// `(u_z, T, rho, k, omega)`.
#[inline]
fn asj_inflow_profile(r: f64) -> (f64, f64, f64, f64, f64) {
    let (u_jet, t_jet, u_amb, _, _) = jet_exit_conditions();
    let visc = Viscosity::Sutherland;
    let blend = 0.5 * (1.0 - ((r.abs() - R_JET) / LIP_DELTA).tanh());
    let uz = u_amb + (u_jet - u_amb) * blend;
    let temp = T_INF + (t_jet - T_INF) * blend;
    let rho = P_INF / (R_GAS * temp);

    // NASA TMR CFL3D freestream intensity (0.775%) in jet core with modest
    // nozzle-exit turbulent viscosity ratio (mu_t/mu = 1.0) representing the
    // turbulent ARN2 nozzle boundary layer; low WIND-level ambient turbulence.
    let rho_jet = P_INF / (R_GAS * t_jet);
    let mu_jet = visc.mu(t_jet);
    let i_jet = 0.00775;
    let k_jet = 1.5 * (i_jet * u_jet).powi(2);
    let w_jet = rho_jet * k_jet / (1.0 * mu_jet);

    let rho_amb = P_INF / (R_GAS * T_INF);
    let mu_amb = visc.mu(T_INF);
    let i_amb = 0.00104;
    let k_amb = 1.5 * (i_amb * u_jet).powi(2);
    let w_amb = rho_amb * k_amb / (0.009 * mu_amb);

    let k = k_amb + (k_jet - k_amb) * blend;
    let w = w_amb + (w_jet - w_amb) * blend;
    (uz, temp, rho, k, w)
}

/// Build radially stretched edges: `n_unif` uniform cells across `[0, r_unif]`,
/// followed by `n_stretch` geometrically stretched cells to `r_max`.
fn radial_stretched_edges(n_unif: usize, r_unif: f64, n_stretch: usize, r_max: f64) -> Vec<f64> {
    let mut edges = Vec::with_capacity(n_unif + n_stretch + 1);
    let dr0 = r_unif / n_unif as f64;
    for i in 0..=n_unif {
        edges.push(i as f64 * dr0);
    }
    let rem = r_max - r_unif;
    // Solve dr0 * r_ratio * (r_ratio^n_stretch - 1) / (r_ratio - 1) = rem by bisection.
    let mut lo = 1.0001_f64;
    let mut hi = 2.0_f64;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let sum = dr0 * mid * (mid.powi(n_stretch as i32) - 1.0) / (mid - 1.0);
        if sum < rem {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let ratio = 0.5 * (lo + hi);
    let mut dr = dr0;
    let mut cur = r_unif;
    for s in 0..n_stretch {
        dr *= ratio;
        cur += dr;
        if s + 1 == n_stretch {
            cur = r_max;
        }
        edges.push(cur);
    }
    edges
}

fn grid_spec(level: usize) -> (usize, usize, usize) {
    // (nx_axial, ny_unif_in_1p5D, ny_stretch_to_6D)
    match level {
        1 => (130, 30, 18), // 130 x 48 =  6,240 cells
        2 => (195, 45, 27), // 195 x 72 = 14,040 cells
        3 => (260, 60, 36), // 260 x 96 = 24,960 cells
        _ => panic!("level must be 1, 2, or 3"),
    }
}

/// `Boundary` system enforcing the exact smooth subsonic jet-exit profile on
/// `XLo` (`z = 0`) ghost cells while preserving interior static pressure.
fn asj_inflow_boundary_system(mesh: Res<AxisymmetricMesh>, reg: Res<FieldRegistry>) {
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let [_, ny, nz] = mesh.dims();
    let ng = mesh.n_ghost();
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for k in 0..nz {
        for j in 0..ny {
            let c_in = mesh.idx_raw(ng, j + ng, k + ng);
            let p_in = gas.cons_to_prim(&state.u[c_in]).p.clamp(0.5 * P_INF, 2.0 * P_INF);
            let r = mesh.cell_centroid(c_in)[1];
            let (uz, temp, _, _, _) = asj_inflow_profile(r);
            let rho = p_in / (R_GAS * temp);
            let u_ghost = gas.prim_to_cons(&PrimVar::new(rho, uz, 0.0, 0.0, p_in, temp));
            for g in 0..ng {
                let c_g = mesh.idx_raw(ng - 1 - g, j + ng, k + ng);
                state.u[c_g] = u_ghost;
            }
        }
    }
}

// ─── Diagnostics ─────────────────────────────────────────────────────────────

fn interp_1d(xs: &[f64], ys: &[f64], xq: f64) -> f64 {
    if xs.is_empty() {
        return f64::NAN;
    }
    if xq <= xs[0] {
        return ys[0];
    }
    let n = xs.len();
    if xq >= xs[n - 1] {
        return ys[n - 1];
    }
    for i in 0..(n - 1) {
        if xs[i] <= xq && xq <= xs[i + 1] {
            let t = (xq - xs[i]) / (xs[i + 1] - xs[i]).max(1e-30);
            return ys[i] + t * (ys[i + 1] - ys[i]);
        }
    }
    ys[n - 1]
}

fn measure_centerline(app: &App, gas: &IdealGas) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let (u_jet, _, _, _, _) = jet_exit_conditions();
    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let sst = reg.expect::<SstState>("SstState");
    let [nx, _, _] = mesh.dims();
    let mut xd = Vec::with_capacity(nx);
    let mut uc = Vec::with_capacity(nx);
    let mut kc = Vec::with_capacity(nx);
    for i in 0..nx {
        let c = mesh.idx(i, 0, 0);
        let z = mesh.cell_centroid(c)[0];
        let p = gas.cons_to_prim(&cfd.u[c]);
        let k_val = sst.q[c].rho_k / p.rho.max(1e-30);
        xd.push(z / D_JET);
        uc.push(p.u / u_jet);
        kc.push(k_val / (u_jet * u_jet));
    }
    (xd, uc, kc)
}

fn measure_half_widths(app: &App, gas: &IdealGas) -> (Vec<f64>, Vec<f64>) {
    let (_, _, u_amb, _, _) = jet_exit_conditions();
    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let [nx, ny, _] = mesh.dims();
    let mut xd = Vec::with_capacity(nx);
    let mut rh = Vec::with_capacity(nx);
    for i in 0..nx {
        let c0 = mesh.idx(i, 0, 0);
        let z = mesh.cell_centroid(c0)[0];
        let u0 = gas.cons_to_prim(&cfd.u[c0]).u;
        let u_half = u_amb + 0.5 * (u0 - u_amb);
        let mut r_half = f64::NAN;
        let mut r_prev = mesh.cell_centroid(c0)[1];
        let mut u_prev = u0;
        for j in 1..ny {
            let c = mesh.idx(i, j, 0);
            let r_cur = mesh.cell_centroid(c)[1];
            let u_cur = gas.cons_to_prim(&cfd.u[c]).u;
            if u_prev >= u_half && u_cur <= u_half && (u_prev - u_cur).abs() > 1e-12 {
                let t = (u_prev - u_half) / (u_prev - u_cur);
                r_half = (r_prev + t * (r_cur - r_prev)) / D_JET;
                break;
            }
            r_prev = r_cur;
            u_prev = u_cur;
        }
        xd.push(z / D_JET);
        rh.push(r_half);
    }
    (xd, rh)
}

fn measure_radial_station(
    app: &App,
    gas: &IdealGas,
    x_over_d: f64,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let (u_jet, _, _, _, _) = jet_exit_conditions();
    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let sst = reg.expect::<SstState>("SstState");
    let [nx, ny, _] = mesh.dims();
    let z_target = x_over_d * D_JET;
    let mut best_i = 0usize;
    let mut best_err = f64::INFINITY;
    for i in 0..nx {
        let z = mesh.cell_centroid(mesh.idx(i, 0, 0))[0];
        let err = (z - z_target).abs();
        if err < best_err {
            best_err = err;
            best_i = i;
        }
    }
    let mut rd = Vec::with_capacity(ny);
    let mut ur = Vec::with_capacity(ny);
    let mut kr = Vec::with_capacity(ny);
    for j in 0..ny {
        let c = mesh.idx(best_i, j, 0);
        let r = mesh.cell_centroid(c)[1];
        let p = gas.cons_to_prim(&cfd.u[c]);
        let k_val = sst.q[c].rho_k / p.rho.max(1e-30);
        rd.push(r / D_JET);
        ur.push(p.u / u_jet);
        kr.push(k_val / (u_jet * u_jet));
    }
    (rd, ur, kr)
}

fn measure_pope_diagnostics(app: &App) -> (f64, f64, f64) {
    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let cfd = reg.expect::<CfdState>("CfdState");
    let sst = reg.expect::<SstState>("SstState");
    let eddy = reg.expect::<EddyViscosity>("EddyViscosity");
    let consts = SstConstants::for_variant(SstVariant::SstVm);
    let [nx, ny, _] = mesh.dims();
    let ng = mesh.n_ghost();
    let mut ws = SstWorkspace::default();
    ws.populate_coords(&*mesh, Some(AxisymAxes::ZR_XY));

    let mut max_chi = 0.0f64;
    let mut min_beta2_ratio = 1.0f64;
    let mut max_mut_ratio = 0.0f64;
    let visc = Viscosity::Sutherland;
    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };

    for j in 0..ny {
        for i in 0..nx {
            let raw = [i + ng, j + ng, ng];
            let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
            let p = gas.cons_to_prim(&cfd.u[c]);
            let rho = p.rho.max(1e-30);
            let omega = (sst.q[c].rho_omega / rho).max(1e-10);
            let grad = cell_grad_u_axisym(&*mesh, &cfd.u, &ws.coord, raw, AxisymAxes::ZR_XY);
            let chi = pope_vortex_stretching_invariant(&grad, consts.beta_star, omega);
            if chi > max_chi {
                max_chi = chi;
            }
            let b2_ratio = pope_beta2_effective(consts.beta2, consts.beta_star, chi) / consts.beta2;
            if b2_ratio < min_beta2_ratio {
                min_beta2_ratio = b2_ratio;
            }
            let mu_lam = visc.mu(p.t);
            max_mut_ratio = max_mut_ratio.max(eddy.mu_t[c] / mu_lam);
        }
    }
    (max_chi, min_beta2_ratio, max_mut_ratio)
}

fn jarr(v: &[f64]) -> String {
    let mut s = String::from("[");
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        if x.is_finite() {
            s.push_str(&format!("{x:.6e}"));
        } else {
            s.push_str("null");
        }
    }
    s.push(']');
    s
}

fn host_name() -> String {
    std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .unwrap_or_else(|_| "unknown".to_string())
}

fn arch_string() -> String {
    format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS)
}

fn write_json(path: &str, content: &str) {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(path, content).expect("write JSON output");
}

// ─── Main runner ─────────────────────────────────────────────────────────────

fn run_asj(pope: bool, level: usize, max_secs: f64, max_steps: u64, out_path: &str) {
    let t0 = Instant::now();
    let (nx, ny_unif, ny_stretch) = grid_spec(level);
    let ny = ny_unif + ny_stretch;
    let lx = 26.0 * D_JET;
    let lr = 6.0 * D_JET;
    let r_edges = radial_stretched_edges(ny_unif, 1.5 * D_JET, ny_stretch, lr);

    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let visc = Viscosity::Sutherland;
    let pr = Prandtl(PR_AIR);

    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [lx, lr, D_JET],
        x_edges: None,
        y_edges: Some(r_edges),
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SlipWall) // overwritten by asj_inflow_boundary_system
        .with(BoundarySide::XHi, PressureOutlet { p: P_INF })
        .with(BoundarySide::YLo, AxisSymmetry)
        .with(BoundarySide::YHi, PressureOutlet { p: P_INF })
        .with_axis(2, SlipWall);

    let sst_bcs = SstBoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SstBc::FreestreamFn(Arc::new(|pos| {
                let (_, _, _, k, w) = asj_inflow_profile(pos[1]);
                (k, w)
            })),
        )
        .with(BoundarySide::XHi, SstBc::Outflow)
        .with(BoundarySide::YLo, SstBc::Symmetry)
        .with(BoundarySide::YHi, SstBc::Outflow)
        .with_axis(2, SstBc::Symmetry);

    let sst_cfg = SstConfig {
        variant: SstVariant::SstVm,
        wall_treatment: WallTreatment::IntegrateToWall,
        pope_round_jet: pope,
        pr_t: PR_T,
        ..SstConfig::default()
    };

    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(mesh_cfg))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |pos| {
            // Smooth initial jet core spreading gently downstream so startup is clean.
            let z_d = (pos[0] / D_JET).max(0.0);
            let r = pos[1].abs();
            let decay = 1.0 / (1.0 + 0.08 * (z_d - 4.0).max(0.0));
            let spread = 1.0 + 0.08 * z_d;
            let (u_jet, t_jet, u_amb, _, _) = jet_exit_conditions();
            let blend = 0.5 * (1.0 - ((r / spread - R_JET) / (LIP_DELTA * spread)).tanh());
            let uz = u_amb + (u_jet - u_amb) * decay * blend;
            let temp = T_INF + (t_jet - T_INF) * decay * blend;
            let rho = P_INF / (R_GAS * temp);
            gas.prim_to_cons(&PrimVar::new(rho, uz, 0.0, 0.0, P_INF, temp))
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(bcs))
        .add_plugins(
            AxisymFluxPlugin::<AxisymmetricMesh>::hllc().with_muscl(SlopeLimiter::Minmod),
        )
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(SolverConfig {
            cfl: 0.45,
            viscous: false, // axisymmetric viscous operator provided by AxisymViscousPlugin
            fixed_dt: None,
        }))
        .add_plugins(AxisymViscousPlugin::<AxisymmetricMesh>::new(AxisymAxes::ZR_XY))
        .add_plugins(
            SstPlugin::<AxisymmetricMesh>::with_init_fn(
                sst_cfg,
                |pos| {
                    let (_, _, _, k, w) = asj_inflow_profile(pos[1]);
                    (k, w)
                },
                sst_bcs,
            )
            .with_wall_distance(WallDistanceSpec::None),
        );
    app.add_update_system(asj_inflow_boundary_system, MeshScheduleSet::Boundary);
    app.add_resource(visc);
    app.add_resource(pr);
    app.prepare();

    let mut stop_reason = "complete";
    let mut last_checked = 0u64;
    let mut prev_uc: Vec<f64> = Vec::new();
    let mut patience = 0usize;
    let mut last_duc = 1.0f64;

    loop {
        app.run();
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if step >= last_checked + 500 {
            last_checked = step;
            let (xd, uc, _) = measure_centerline(&app, &gas);
            if !prev_uc.is_empty() && prev_uc.len() == uc.len() {
                last_duc = prev_uc
                    .iter()
                    .zip(uc.iter())
                    .map(|(a, b)| (b - a).abs())
                    .fold(0.0f64, f64::max);
                let uc10 = interp_1d(&xd, &uc, 10.0);
                let uc15 = interp_1d(&xd, &uc, 15.0);
                let uc20 = interp_1d(&xd, &uc, 20.0);
                let t_phys = app.get_resource_ref::<SolverState>().unwrap().time;
                println!(
                    "[asj pope={pope} L{level}] step={step} t={t_phys:.4e}s uc(10,15,20D)=({uc10:.4},{uc15:.4},{uc20:.4}) last_duc={last_duc:.2e} wall={:.1}s",
                    t0.elapsed().as_secs_f64()
                );
                if step >= 4000 && last_duc < 5e-4 {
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

    let sstate = app.get_resource_ref::<SolverState>().unwrap();
    let steps = sstate.step;
    let sim_time = sstate.time;
    drop(sstate);
    let wall_secs = t0.elapsed().as_secs_f64();

    let (xd, uc, kc) = measure_centerline(&app, &gas);
    let (_, rh_d) = measure_half_widths(&app, &gas);
    let (max_chi, min_beta2_ratio, max_mut_ratio) = measure_pope_diagnostics(&app);

    let uc_5d = interp_1d(&xd, &uc, 5.0);
    let uc_10d = interp_1d(&xd, &uc, 10.0);
    let uc_15d = interp_1d(&xd, &uc, 15.0);
    let uc_20d = interp_1d(&xd, &uc, 20.0);

    // Linear fit of far-field jet half-width spreading rate S = d(r_{1/2})/dx over x/D in [10, 20].
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut n_fit = 0usize;
    for (&x, &r) in xd.iter().zip(rh_d.iter()) {
        if (10.0..=20.0).contains(&x) && r.is_finite() {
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

    // Extract radial profiles at NASA TMR stations x/D = 2, 5, 10, 15, 20.
    let mut stations_json = String::from("{");
    for (idx, &x_st) in STATIONS_X_OVER_D.iter().enumerate() {
        let (rd, ur, kr) = measure_radial_station(&app, &gas, x_st);
        if idx > 0 {
            stations_json.push_str(", ");
        }
        stations_json.push_str(&format!(
            "\"x{:.0}\": {{\"r_over_d\": {}, \"u_over_uj\": {}, \"k_over_uj2\": {}}}",
            x_st,
            jarr(&rd),
            jarr(&ur),
            jarr(&kr),
        ));
    }
    stations_json.push('}');

    let json = format!(
        "{{\n\
  \"case\": \"nasa_tmr_asj_rz\",\n\
  \"pope_round_jet\": {pope},\n\
  \"level\": {level},\n\
  \"mesh\": [{nx}, {ny}, 1],\n\
  \"host\": \"{}\",\n\
  \"arch\": \"{}\",\n\
  \"stop_reason\": \"{stop_reason}\",\n\
  \"steps\": {steps},\n\
  \"sim_time_s\": {sim_time:.6e},\n\
  \"wall_secs\": {wall_secs:.2},\n\
  \"last_duc\": {last_duc:.6e},\n\
  \"uc_over_uj_5d\": {uc_5d:.6},\n\
  \"uc_over_uj_10d\": {uc_10d:.6},\n\
  \"uc_over_uj_15d\": {uc_15d:.6},\n\
  \"uc_over_uj_20d\": {uc_20d:.6},\n\
  \"spreading_rate_10_20d\": {spreading_rate:.6},\n\
  \"max_chi_omega\": {max_chi:.6e},\n\
  \"min_beta2_ratio\": {min_beta2_ratio:.6},\n\
  \"max_mut_ratio\": {max_mut_ratio:.6e},\n\
  \"x_over_d\": {},\n\
  \"uc_over_uj\": {},\n\
  \"kc_over_uj2\": {},\n\
  \"r_half_over_d\": {},\n\
  \"stations\": {stations_json}\n\
}}\n",
        host_name(),
        arch_string(),
        jarr(&xd),
        jarr(&uc),
        jarr(&kc),
        jarr(&rh_d),
    );
    write_json(out_path, &json);
    println!(
        "[asj pope={pope} L{level}] DONE stop={stop_reason} steps={steps} uc(10,15,20D)=({uc_10d:.4},{uc_15d:.4},{uc_20d:.4}) S={spreading_rate:.4} max_chi={max_chi:.3e} min_b2={min_beta2_ratio:.4} wall={wall_secs:.1}s"
    );
}

fn arg_val(args: &[String], flag: &str, default: &str) -> String {
    args.windows(2)
        .find(|w| w[0] == flag)
        .map(|w| w[1].clone())
        .unwrap_or_else(|| default.to_string())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let pope = arg_val(&args, "--pope", "false") == "true";
    let level: usize = arg_val(&args, "--level", "1").parse().expect("valid --level");
    let max_secs: f64 = arg_val(&args, "--max-secs", "600").parse().expect("valid --max-secs");
    let max_steps: u64 = arg_val(&args, "--max-steps", "40000").parse().expect("valid --max-steps");
    let out_path = arg_val(&args, "--out", "examples/bench_axisym_subsonic_jet/out/asj.json");
    run_asj(pope, level, max_secs, max_steps, &out_path);
}
