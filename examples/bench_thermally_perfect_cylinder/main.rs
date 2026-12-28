//! Thermally-perfect NASA-9 dry air vs calorically-perfect air on a 2-D
//! hypersonic cold-wall cylinder (Wieting 1987, NASA TM-100484 Run 37,
//! M_inf = 6.47, T_w = 530 R = 294.44 K) using the fixed
//! `field_efvm_ibm::IsothermalGhostCellIbmPlugin`.
//!
//! Primary sources:
//!   - McBride, B. J., Zehe, M. J., & Gordon, S. (2002). *NASA Glenn
//!     Coefficients for Calculating Thermodynamic Properties of Individual
//!     Species*, NASA/TP-2002-211556, Appendix D p. 284 (`Air`, 200-6000 K).
//!   - Wieting, A. R. (1987). *Experimental Study of Shock Wave Interference
//!     Heating on a Cylindrical Leading Edge*, NASA TM-100484, Table 10 (p. 204),
//!     Appendix C Eq. C1 (p. 202), and Appendix E (p. 207).
//!   - Fay, J. A., & Riddell, F. R. (1958). *Theory of Stagnation Point Heat
//!     Transfer in Dissociated Air*, JAS 25(2):73-85.
//!   - Billig, F. S. (1967). *Shock-Wave Shapes Around Spherical- and
//!     Cylindrical-Nosed Bodies*, JSR 4(6):822-823.

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

use field_efvm_boundary::{
    BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow,
};
use field_efvm_eos::{
    normal_shock_thermally_perfect, thermal_conductivity_cp, Eos, EosResource, IdealGas, Prandtl,
    ThermallyPerfectGas, Viscosity,
};
use field_efvm_ibm::{
    compute_marker_heat_flux, compute_wall_heat_flux, markers_sampled_by_rank, Cylinder,
    CylinderIbmPlugin, IbmGhostCells,
    IbmMarkers, IsothermalGhostCellIbmPlugin, SolidWallThermal, TractionSample,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState, ThermallyPerfectGasPlugin,
};
use field_efvm_state::{CfdState, PrimVar, SolidMask};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::App;

// ── Exact SI constants from NASA TM-100484 (Run 37, Table 10 & Appendix E) ───

const PSI_TO_PA: f64 = 6_894.757_293_168;
const INCH_TO_M: f64 = 0.0254;
const BTU_FT2S_TO_WM2: f64 = 11_356.526_682_227;

/// Cylinder diameter D = 3.0 in (TM-100484 Abstract & Ch. 3.3, p. 37).
const CYL_RADIUS: f64 = 0.5 * 3.0 * INCH_TO_M; // 0.0381 m
/// Run 37 freestream Mach number (Table 10, p. 204).
const MACH_INF: f64 = 6.47;
/// Run 37 freestream static pressure P_inf = 0.0940 psia (Table 10, p. 204).
const P_INF: f64 = 0.0940 * PSI_TO_PA; // 648.1072 Pa
/// Run 37 freestream static temperature T_inf = 434.7 R (Table 10, p. 204).
const T_INF: f64 = 434.7 * 5.0 / 9.0; // 241.500 K
/// Cold isothermal wall temperature T_w = 530 R (Appendix E, p. 206).
const T_WALL: f64 = 530.0 * 5.0 / 9.0; // 294.4444 K
/// TM-100484 Run 37 normalization factors (Appendix E, p. 207).
const P0_TM: f64 = 5.5 * PSI_TO_PA;
const Q0_TM: f64 = 59.0 * BTU_FT2S_TO_WM2;

// Forebody + shoulder domain in cylinder radii R (matches bench_wieting_cylinder).
const X_LO_R: f64 = -2.0;
const X_HI_R: f64 = 0.3;
const Y_HALF_R: f64 = 2.5;

struct Args {
    eos_mode: String,
    cells_per_radius: usize,
    scheme: String,
    cfl: f64,
    min_flowthroughs: f64,
    max_steps: usize,
    max_secs: f64,
    steady_tol: f64,
    sample_every: usize,
    tag: String,
    out_json: PathBuf,
    out_profile_csv: Option<PathBuf>,
    out_stagline_csv: Option<PathBuf>,
}

fn parse_args() -> Args {
    let mut eos_mode = "tp".to_string();
    let mut cells_per_radius = 20usize;
    let mut scheme = "ausm_fo".to_string();
    let mut cfl = 0.4f64;
    let mut min_flowthroughs = 8.0f64;
    let mut max_steps = 200_000usize;
    let mut max_secs = 600.0f64;
    let mut steady_tol = 5e-3f64;
    let mut sample_every = 200usize;
    let mut tag = "pilot".to_string();
    let mut out_json = PathBuf::from("out.json");
    let mut out_profile_csv: Option<PathBuf> = None;
    let mut out_stagline_csv: Option<PathBuf> = None;

    let argv: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < argv.len() {
        match argv[i].as_str() {
            "--eos" => {
                i += 1;
                eos_mode = argv[i].clone();
            }
            "--cells-per-radius" => {
                i += 1;
                cells_per_radius = argv[i].parse().expect("bad --cells-per-radius");
            }
            "--scheme" => {
                i += 1;
                scheme = argv[i].clone();
            }
            "--cfl" => {
                i += 1;
                cfl = argv[i].parse().expect("bad --cfl");
            }
            "--min-flowthroughs" => {
                i += 1;
                min_flowthroughs = argv[i].parse().expect("bad --min-flowthroughs");
            }
            "--max-steps" => {
                i += 1;
                max_steps = argv[i].parse().expect("bad --max-steps");
            }
            "--max-secs" => {
                i += 1;
                max_secs = argv[i].parse().expect("bad --max-secs");
            }
            "--steady-tol" => {
                i += 1;
                steady_tol = argv[i].parse().expect("bad --steady-tol");
            }
            "--sample-every" => {
                i += 1;
                sample_every = argv[i].parse().expect("bad --sample-every");
            }
            "--tag" => {
                i += 1;
                tag = argv[i].clone();
            }
            "--out-json" => {
                i += 1;
                out_json = PathBuf::from(&argv[i]);
            }
            "--out-profile-csv" => {
                i += 1;
                out_profile_csv = Some(PathBuf::from(&argv[i]));
            }
            "--out-stagline-csv" => {
                i += 1;
                out_stagline_csv = Some(PathBuf::from(&argv[i]));
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    Args {
        eos_mode,
        cells_per_radius,
        scheme,
        cfl,
        min_flowthroughs,
        max_steps,
        max_secs,
        steady_tol,
        sample_every,
        tag,
        out_json,
        out_profile_csv,
        out_stagline_csv,
    }
}

/// Exact analytical normal-shock & 2-D Fay-Riddell reference values for the
/// active EOS at Wieting Run 37 freestream conditions.
struct AnalyticalRef {
    rho_inf: f64,
    u_inf: f64,
    a_inf: f64,
    gamma_inf: f64,
    rho2_over_rho1: f64,
    p2: f64,
    t2: f64,
    t0: f64,
    p02: f64,
    q0_fay_riddell_2d: f64,
}

fn compute_analytical_ref(
    eos_mode: &str,
    eos: &dyn Eos,
    visc: Viscosity,
    pr: Prandtl,
) -> AnalyticalRef {
    let r_gas = eos.r_gas();
    let rho_inf = P_INF / (r_gas * T_INF);
    let gamma_inf = eos.gamma(T_INF);
    let a_inf = (gamma_inf * r_gas * T_INF).sqrt();
    let u_inf = MACH_INF * a_inf;

    let (rho2_over_rho1, p2, t2, t0, p02) = match eos_mode {
        "tp" => {
            let air = ThermallyPerfectGas::air();
            let ns = normal_shock_thermally_perfect(&air, P_INF, T_INF, u_inf);
            (ns.rho_ratio, ns.p2, ns.t2, ns.t0, ns.p02)
        }
        "cp" => {
            let g = 1.4_f64;
            let m2 = MACH_INF * MACH_INF;
            let rho_rat = (g + 1.0) * m2 / (2.0 + (g - 1.0) * m2);
            let p_rat = 1.0 + 2.0 * g / (g + 1.0) * (m2 - 1.0);
            let p2 = P_INF * p_rat;
            let t2 = T_INF * p_rat / rho_rat;
            let t0 = T_INF * (1.0 + 0.5 * (g - 1.0) * m2);
            let p02 = P_INF
                * (((g + 1.0) / 2.0 * m2).powf(g / (g - 1.0)))
                * (((g + 1.0) / (2.0 * g * m2 - (g - 1.0))).powf(1.0 / (g - 1.0)));
            (rho_rat, p2, t2, t0, p02)
        }
        other => panic!("unknown --eos {other}: use tp|cp"),
    };

    // 2-D Fay-Riddell stagnation heat flux (Fay & Riddell 1958; Wieting 1987
    // NASA TM-100484 Appendix C Eq. C1, C = 0.567) using exact EOS enthalpy
    // difference h(T0) - h(T_w):
    let rho_e = p02 / (r_gas * t0);
    let mu_e = visc.mu(t0);
    let rho_w = p02 / (r_gas * T_WALL);
    let mu_w = visc.mu(T_WALL);
    let du_dx = (1.0 / CYL_RADIUS) * (2.0 * (p02 - P_INF) / rho_e).sqrt();
    let dh = eos.enthalpy(t0) - eos.enthalpy(T_WALL);
    let q0_fay_riddell_2d = 0.567
        * pr.0.powf(-0.6)
        * (rho_e * mu_e).powf(0.4)
        * (rho_w * mu_w).powf(0.1)
        * dh
        * du_dx.sqrt();

    AnalyticalRef {
        rho_inf,
        u_inf,
        a_inf,
        gamma_inf,
        rho2_over_rho1,
        p2,
        t2,
        t0,
        p02,
        q0_fay_riddell_2d,
    }
}

/// Trilinear fluid sampler excluding solid and non-finite cells, matching
/// `field_efvm_ibm`'s internal `sample_trilinear` stencil verbatim.
fn sample_fluid_trilinear<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    point: Vec3,
) -> Option<PrimVar> {
    let (lo, t) = mesh.locate(point)?;
    let mut acc = [0.0f64; 6];
    let mut total_w = 0.0f64;
    for di in 0..2 {
        let wx = if di == 0 { 1.0 - t[0] } else { t[0] };
        for dj in 0..2 {
            let wy = if dj == 0 { 1.0 - t[1] } else { t[1] };
            for dk in 0..2 {
                let wz = if dk == 0 { 1.0 - t[2] } else { t[2] };
                let c = mesh.idx_raw(lo[0] + di, lo[1] + dj, lo[2] + dk);
                if mask.solid[c] {
                    continue;
                }
                let u = &state.u[c];
                if !u.rho.is_finite() || u.rho <= 0.0 {
                    continue;
                }
                let w = wx * wy * wz;
                let p = eos.cons_to_prim(u);
                if !p.p.is_finite() || !p.t.is_finite() {
                    continue;
                }
                acc[0] += w * p.rho;
                acc[1] += w * p.u;
                acc[2] += w * p.v;
                acc[3] += w * p.w;
                acc[4] += w * p.p;
                acc[5] += w * p.t;
                total_w += w;
            }
        }
    }
    if total_w < 1e-12 {
        return None;
    }
    let inv = 1.0 / total_w;
    Some(PrimVar::new(
        acc[0] * inv,
        acc[1] * inv,
        acc[2] * inv,
        acc[3] * inv,
        acc[4] * inv,
        acc[5] * inv,
    ))
}

/// Sample surface pressure [Pa], heat flux into solid [W/m^2], and fluid sample
/// temperature [K] at circumferential angle `theta_deg` using `eos.cp(T)`.
#[allow(clippy::too_many_arguments)]
fn sample_surface_at_angle(
    mesh: &UniformMesh,
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    visc: Viscosity,
    pr: Prandtl,
    theta_deg: f64,
    offset: f64,
) -> Option<(f64, f64, f64)> {
    let th = theta_deg.to_radians();
    let nx = -th.cos();
    let ny = th.sin();
    let r_sample = CYL_RADIUS + offset;
    let pt = [r_sample * nx, r_sample * ny, 0.0];
    let prim = sample_fluid_trilinear(mesh, state, mask, eos, pt)?;
    let k_w = thermal_conductivity_cp(visc.mu(T_WALL), eos.cp(T_WALL), pr);
    let k_s = thermal_conductivity_cp(visc.mu(prim.t), eos.cp(prim.t), pr);
    let k_eff = 0.5 * (k_w + k_s);
    let q_in = k_eff * (prim.t - T_WALL) / offset;
    Some((prim.p, q_in, prim.t))
}

/// Stagnation-line diagnostics along the two cell rows straddling `y = 0`
/// for `x < -R`:
///   - `standoff_grad_over_r`: peak `|drho/dx|` cell-centroid location
///   - `standoff_midrho_over_r`: sub-cell linear interpolation where `rho`
///     crosses `0.5 * (rho_inf + rho2_ref)`
///   - `t_stag_peak_k`: peak static temperature in the post-shock layer
///   - `rho_post_max`: peak density in the shock layer
///   - `line`: `(x_over_r, rho, p, t, u, mach)` samples for CSV output
struct StagLineStats {
    standoff_grad_over_r: f64,
    standoff_midrho_over_r: f64,
    t_stag_peak_k: f64,
    rho_post_max: f64,
    line: Vec<(f64, f64, f64, f64, f64, f64)>,
}

fn analyze_stagnation_line(
    mesh: &UniformMesh,
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    dx: f64,
    rho_inf: f64,
    rho2_ref: f64,
) -> StagLineStats {
    let [ni, nj, _nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let kr = ng;
    let j_lo = nj / 2 - 1;
    let j_hi = nj / 2;

    let mut line = Vec::with_capacity(ni);
    let mut t_stag_peak_k = 0.0f64;
    let mut rho_post_max = 0.0f64;

    for i in 0..ni {
        let ir = i + ng;
        let c_lo = mesh.idx_raw(ir, j_lo + ng, kr);
        let c_hi = mesh.idx_raw(ir, j_hi + ng, kr);
        if mask.solid[c_lo] || mask.solid[c_hi] {
            continue;
        }
        let x = mesh.cell_centroid(c_lo)[0];
        if x >= -CYL_RADIUS {
            continue;
        }
        let p_lo = eos.cons_to_prim(&state.u[c_lo]);
        let p_hi = eos.cons_to_prim(&state.u[c_hi]);
        let a_lo = eos.sound_speed(&state.u[c_lo]);
        let a_hi = eos.sound_speed(&state.u[c_hi]);
        let rho = 0.5 * (p_lo.rho + p_hi.rho);
        let p = 0.5 * (p_lo.p + p_hi.p);
        let t = 0.5 * (p_lo.t + p_hi.t);
        let u = 0.5 * (p_lo.u + p_hi.u);
        let a = 0.5 * (a_lo + a_hi);
        let mach = if a > 0.0 { u.abs() / a } else { f64::NAN };
        if t.is_finite() && t > t_stag_peak_k {
            t_stag_peak_k = t;
        }
        if rho.is_finite() && rho > rho_post_max {
            rho_post_max = rho;
        }
        line.push((x / CYL_RADIUS, rho, p, t, u, mach));
    }

    // Peak |drho/dx| standoff (matches bench_wieting_cylinder).
    let mut best_grad = 0.0f64;
    let mut best_x = -CYL_RADIUS;
    for w in line.windows(3) {
        let x_mid = w[1].0 * CYL_RADIUS;
        if x_mid >= -CYL_RADIUS - 0.5 * dx {
            continue;
        }
        let grad = (w[2].1 - w[0].1).abs() / (2.0 * dx);
        if grad > best_grad {
            best_grad = grad;
            best_x = x_mid;
        }
    }
    let standoff_grad_over_r = (-CYL_RADIUS - best_x) / CYL_RADIUS;

    // Sub-cell mid-density crossing rho_mid = 0.5 * (rho_inf + rho2_ref).
    let rho_mid = 0.5 * (rho_inf + rho2_ref);
    let mut standoff_midrho_over_r = f64::NAN;
    for w in line.windows(2) {
        if w[0].1 < rho_mid && w[1].1 >= rho_mid {
            let frac = (rho_mid - w[0].1) / (w[1].1 - w[0].1).max(1e-30);
            let x_cross_over_r = w[0].0 + frac * (w[1].0 - w[0].0);
            standoff_midrho_over_r = -1.0 - x_cross_over_r;
            break;
        }
    }

    StagLineStats {
        standoff_grad_over_r,
        standoff_midrho_over_r,
        t_stag_peak_k,
        rho_post_max,
        line,
    }
}

fn check_fluid_finite(mesh: &UniformMesh, state: &CfdState, mask: &SolidMask) -> bool {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx_raw(i + ng, j + ng, k + ng);
                if mask.solid[c] {
                    continue;
                }
                let u = &state.u[c];
                if !u.rho.is_finite()
                    || u.rho <= 0.0
                    || !u.rho_u.is_finite()
                    || !u.rho_v.is_finite()
                    || !u.rho_e.is_finite()
                    || u.rho_e <= 0.0
                {
                    return false;
                }
            }
        }
    }
    true
}

fn ghost_clamp_fraction(
    state: &CfdState,
    ghosts: &IbmGhostCells,
    eos: &dyn Eos,
) -> (usize, usize) {
    let clamp_thresh = 0.105 * T_WALL;
    let mut clamped = 0usize;
    for (idx, _info) in &ghosts.cells {
        let p = eos.cons_to_prim(&state.u[*idx]);
        if p.t <= clamp_thresh {
            clamped += 1;
        }
    }
    (clamped, ghosts.cells.len())
}

fn main() {
    let args = parse_args();
    let r_cells = args.cells_per_radius;
    let dx = CYL_RADIUS / r_cells as f64;
    let nx = ((X_HI_R - X_LO_R) * r_cells as f64).round() as usize;
    let ny = (2.0 * Y_HALF_R * r_cells as f64).round() as usize;
    assert!(ny.is_multiple_of(2), "ny must be even, got {ny}");

    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [X_LO_R * CYL_RADIUS, -Y_HALF_R * CYL_RADIUS, -0.5 * dx],
        bounds_hi: [X_HI_R * CYL_RADIUS, Y_HALF_R * CYL_RADIUS, 0.5 * dx],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let visc = Viscosity::Sutherland;
    let pr = Prandtl::AIR;

    let eos_box: Box<dyn Eos> = match args.eos_mode.as_str() {
        "tp" => Box::new(ThermallyPerfectGas::air()),
        "cp" => Box::new(IdealGas::air()),
        other => panic!("unknown --eos {other}: use tp|cp"),
    };
    let aref = compute_analytical_ref(&args.eos_mode, eos_box.as_ref(), visc, pr);
    let freestream = eos_box.prim_to_cons(&PrimVar::new(
        aref.rho_inf,
        aref.u_inf,
        0.0,
        0.0,
        P_INF,
        T_INF,
    ));
    let init = move |_x: Vec3| freestream;

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow {
                rho: aref.rho_inf,
                u: aref.u_inf,
                v: 0.0,
                w: 0.0,
                p: P_INF,
            },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SlipWall);

    let solver_cfg = SolverConfig {
        cfl: args.cfl,
        fixed_dt: None,
        viscous: true,
    };
    let cyl = Cylinder {
        center_xy: [0.0, 0.0],
        radius: CYL_RADIUS,
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init));
    match args.eos_mode.as_str() {
        "tp" => {
            app.add_plugins(ThermallyPerfectGasPlugin::air());
        }
        "cp" => {
            app.add_plugins(IdealGasPlugin);
        }
        other => panic!("unknown --eos {other}"),
    }
    app.add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(solver_cfg))
        // Fixed cold-wall isothermal IBM plugin (decoupled inviscid reflection
        // + viscous isothermal face conduction).
        .add_plugins(IsothermalGhostCellIbmPlugin::new(T_WALL))
        .add_plugins(CylinderIbmPlugin::new(cyl, freestream));
    app.add_resource(visc);
    app.add_resource(pr);

    match args.scheme.as_str() {
        "ausm_fo" => {
            app.add_plugins(FluxPlugin::<UniformMesh>::ausm_plus_up(1.0));
        }
        "rusanov_fo" => {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        other => panic!("unknown --scheme {other}: use ausm_fo|rusanov_fo"),
    }
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    let host = std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| {
        std::process::Command::new("hostname")
            .output()
            .ok()
            .and_then(|o| String::from_utf8(o.stdout).ok())
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| "unknown".into())
    });
    let arch = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let t_ft = (X_HI_R - X_LO_R) * CYL_RADIUS / aref.u_inf;
    let sample_offset = 1.5 * dx;

    let mu_inf = visc.mu(T_INF);
    let mu_w = visc.mu(T_WALL);
    let re_inf = aref.rho_inf * aref.u_inf / mu_inf;
    let re_cell = aref.rho_inf * aref.u_inf * dx / mu_w;
    let delta_stag = CYL_RADIUS / (re_inf * CYL_RADIUS).sqrt();

    println!(
        "# bench_thermally_perfect_cylinder tag={} eos={} scheme={} R/dx={} ({}x{}) host={} arch={}",
        args.tag, args.eos_mode, args.scheme, r_cells, nx, ny, host, arch
    );
    println!(
        "# M_inf={:.3} P_inf={:.2} Pa T_inf={:.2} K T_w={:.2} K ref_T0={:.2} K ref_p02={:.1} Pa ref_q0_FR={:.2} kW/m2 Re_cell={:.1}",
        MACH_INF, P_INF, T_INF, T_WALL, aref.t0, aref.p02, aref.q0_fay_riddell_2d / 1e3, re_cell
    );

    let t0_clock = Instant::now();
    let mut stop_reason = "max_steps";
    let mut p0_hist: Vec<f64> = Vec::new();
    let mut q0_hist: Vec<f64> = Vec::new();
    let window_len = 10usize;
    let mut full_steps = 0usize;

    for step in 1..=args.max_steps {
        for _ in 0..3 {
            app.run();
        }
        full_steps = step;

        if let Some(bad) = field_efvm_solver::unusable_state(&app) {
            stop_reason = "non_finite";
            eprintln!("[{}] NON-FINITE after step {} (t={:.3e} s)", args.tag, bad.step, bad.time);
            break;
        }

        if step % args.sample_every == 0 || step == args.max_steps {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            let mask = reg.expect::<SolidMask>("SolidMask");
            let eos_res = app.get_resource_ref::<EosResource>().unwrap();
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            let fts = ss.time / t_ft;

            if !check_fluid_finite(&mesh, &state, &mask) {
                stop_reason = "non_finite";
                eprintln!("[{}] NON-FINITE at step {} (ft={:.2})", args.tag, step, fts);
                break;
            }

            let (p0, q0, t_s0) = sample_surface_at_angle(
                &mesh,
                &state,
                &mask,
                &*eos_res.0,
                visc,
                pr,
                0.0,
                sample_offset,
            )
            .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
            p0_hist.push(p0);
            q0_hist.push(q0);

            let (ptp_p, ptp_q) = if p0_hist.len() >= window_len {
                let ps = &p0_hist[p0_hist.len() - window_len..];
                let qs = &q0_hist[q0_hist.len() - window_len..];
                let p_min = ps.iter().copied().fold(f64::INFINITY, f64::min);
                let p_max = ps.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let p_mean = ps.iter().sum::<f64>() / window_len as f64;
                let q_min = qs.iter().copied().fold(f64::INFINITY, f64::min);
                let q_max = qs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let q_mean = qs.iter().sum::<f64>() / window_len as f64;
                (
                    (p_max - p_min) / p_mean.abs().max(1e-30),
                    (q_max - q_min) / q_mean.abs().max(1e-30),
                )
            } else {
                (f64::INFINITY, f64::INFINITY)
            };

            let wall_s = t0_clock.elapsed().as_secs_f64();
            if step % (args.sample_every * 5) == 0 || step == args.sample_every {
                println!(
                    "step={:6} ft={:6.2} dt={:.3e} p0={:8.1} Pa q0={:7.1} kW/m2 T_s0={:6.1} K ptp_p={:.2e} ptp_q={:.2e} wall={:.1}s",
                    step, fts, ss.dt, p0, q0 / 1e3, t_s0, ptp_p, ptp_q, wall_s
                );
            }

            if fts >= args.min_flowthroughs
                && ptp_p <= args.steady_tol
                && ptp_q <= args.steady_tol
            {
                stop_reason = "steady";
                break;
            }
            if wall_s >= args.max_secs {
                stop_reason = "wall_cap";
                break;
            }
        }
    }

    let wall_secs = t0_clock.elapsed().as_secs_f64();
    let comm = app.get_resource_ref::<field_efvm_ibm::grass_mpi::CommResource>().unwrap();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    let ghosts = app.get_resource_ref::<IbmGhostCells>().unwrap();
    let markers = app.get_resource_ref::<IbmMarkers>().unwrap();
    let eos_res = app.get_resource_ref::<EosResource>().unwrap();
    let ss = app.get_resource_ref::<SolverState>().unwrap();
    let flowthroughs = ss.time / t_ft;
    let eos_ref: &dyn Eos = &*eos_res.0;

    // Nothing measured on a lost flow is a result, though most of its cells are still finite.
    let flow = |v: f64| if stop_reason == "non_finite" { f64::NAN } else { v };

    // 1-degree forebody angular profile over [-100, +100] deg
    let mut profile: Vec<(f64, f64, f64, f64)> = Vec::with_capacity(201);
    for deg_i in -100..=100 {
        let th = deg_i as f64;
        let (p, q, ts) =
            sample_surface_at_angle(&mesh, &state, &mask, eos_ref, visc, pr, th, sample_offset)
                .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
        profile.push((th, flow(p), flow(q), flow(ts)));
    }

    let (p0, q0, t_s0) =
        sample_surface_at_angle(&mesh, &state, &mask, eos_ref, visc, pr, 0.0, sample_offset)
            .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
    let (p0_1dx, q0_1dx, _) =
        sample_surface_at_angle(&mesh, &state, &mask, eos_ref, visc, pr, 0.0, 1.0 * dx)
            .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
    let (p0_2dx, q0_2dx, _) =
        sample_surface_at_angle(&mesh, &state, &mask, eos_ref, visc, pr, 0.0, 2.0 * dx)
            .unwrap_or((f64::NAN, f64::NAN, f64::NAN));

    // +y/-y symmetry diagnostics over [0, 90] deg
    let mut sym_p_max = 0.0f64;
    let mut sym_q_max = 0.0f64;
    for deg_i in 1..=90 {
        let pos = profile[(deg_i + 100) as usize];
        let neg = profile[(-deg_i + 100) as usize];
        if pos.1.is_finite() && neg.1.is_finite() && p0.abs() > 1e-30 {
            sym_p_max = sym_p_max.max((pos.1 - neg.1).abs() / p0.abs());
        }
        if pos.2.is_finite() && neg.2.is_finite() && q0.abs() > 1e-30 {
            sym_q_max = sym_q_max.max((pos.2 - neg.2).abs() / q0.abs());
        }
    }

    // Integrated heat transfer: conservative solver faces vs analytic markers
    let (q_total_wall, area_wall) = compute_wall_heat_flux(
        &*mesh,
        &state,
        &mask,
        eos_ref,
        visc,
        pr,
        SolidWallThermal::Isothermal(T_WALL),
        [false; 3],
        &*comm.0,
    );
    let sample = TractionSample {
        mesh: &*mesh,
        state: &state,
        mask: &mask,
        eos: eos_ref,
        sample_offset,
        visc,
        wraps: [false; 3],
    };
    let markers = markers_sampled_by_rank(&sample, &*comm.0, &markers)
        .unwrap_or_else(|e| panic!("{e}"));
    let (q_total_marker, area_marker) =
        compute_marker_heat_flux(sample, &markers, eos_ref, pr, T_WALL);

    let stag = analyze_stagnation_line(
        &mesh,
        &state,
        &mask,
        eos_ref,
        dx,
        aref.rho_inf,
        aref.rho_inf * aref.rho2_over_rho1,
    );
    let (n_clamped, n_ghosts) = ghost_clamp_fraction(&state, &ghosts, eos_ref);
    let clamped_frac = if n_ghosts > 0 {
        n_clamped as f64 / n_ghosts as f64
    } else {
        0.0
    };

    let (ptp_p_final, ptp_q_final) = if p0_hist.len() >= window_len {
        let ps = &p0_hist[p0_hist.len() - window_len..];
        let qs = &q0_hist[q0_hist.len() - window_len..];
        let p_min = ps.iter().copied().fold(f64::INFINITY, f64::min);
        let p_max = ps.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let p_mean = ps.iter().sum::<f64>() / window_len as f64;
        let q_min = qs.iter().copied().fold(f64::INFINITY, f64::min);
        let q_max = qs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let q_mean = qs.iter().sum::<f64>() / window_len as f64;
        (
            (p_max - p_min) / p_mean.abs().max(1e-30),
            (q_max - q_min) / q_mean.abs().max(1e-30),
        )
    } else {
        (f64::NAN, f64::NAN)
    };

    if let Some(csv_path) = &args.out_profile_csv {
        if let Some(parent) = csv_path.parent() {
            fs::create_dir_all(parent).ok();
        }
        let mut f = fs::File::create(csv_path).expect("create profile csv");
        writeln!(
            f,
            "theta_deg,p_pa,p_over_p0_sim,p_over_p0_tm,q_wm2,q_over_q0_sim,q_over_q0_tm,t_sample_k"
        )
        .unwrap();
        for (th, p, q, ts) in &profile {
            writeln!(
                f,
                "{:.1},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.4}",
                th,
                p,
                p / p0,
                p / P0_TM,
                q,
                q / q0,
                q / Q0_TM,
                ts
            )
            .unwrap();
        }
    }

    if let Some(csv_path) = &args.out_stagline_csv {
        if let Some(parent) = csv_path.parent() {
            fs::create_dir_all(parent).ok();
        }
        let mut f = fs::File::create(csv_path).expect("create stagline csv");
        writeln!(f, "x_over_r,rho_kgm3,rho_over_rho_inf,p_pa,t_k,u_ms,mach").unwrap();
        for (xr, rho, p, t, u, mach) in &stag.line {
            let [rho, p, t, u, mach] = [rho, p, t, u, mach].map(|v| flow(*v));
            writeln!(
                f,
                "{:.6},{:.8e},{:.6},{:.6},{:.4},{:.4},{:.6}",
                xr,
                rho,
                rho / aref.rho_inf,
                p,
                t,
                u,
                mach
            )
            .unwrap();
        }
    }

    if let Some(parent) = args.out_json.parent() {
        fs::create_dir_all(parent).ok();
    }

    let json_num = |v: f64| -> String {
        if v.is_finite() {
            format!("{v:.8e}")
        } else {
            "null".to_string()
        }
    };

    let json = format!(
        "{{\n\
         \x20 \"tag\": {:?},\n\
         \x20 \"eos\": {:?},\n\
         \x20 \"scheme\": {:?},\n\
         \x20 \"cells_per_radius\": {},\n\
         \x20 \"nx\": {},\n\
         \x20 \"ny\": {},\n\
         \x20 \"dx_m\": {},\n\
         \x20 \"cfl\": {},\n\
         \x20 \"host\": {:?},\n\
         \x20 \"arch\": {:?},\n\
         \x20 \"stop_reason\": {:?},\n\
         \x20 \"steps\": {},\n\
         \x20 \"sim_time_s\": {},\n\
         \x20 \"flowthroughs\": {},\n\
         \x20 \"wall_secs\": {},\n\
         \x20 \"re_cell\": {},\n\
         \x20 \"dx_over_delta_stag\": {},\n\
         \x20 \"ref_gamma_inf\": {},\n\
         \x20 \"ref_a_inf_ms\": {},\n\
         \x20 \"ref_u_inf_ms\": {},\n\
         \x20 \"ref_rho_inf_kgm3\": {},\n\
         \x20 \"ref_rho2_over_rho1\": {},\n\
         \x20 \"ref_p2_pa\": {},\n\
         \x20 \"ref_t2_k\": {},\n\
         \x20 \"ref_t0_k\": {},\n\
         \x20 \"ref_p02_pa\": {},\n\
         \x20 \"ref_q0_fr_wm2\": {},\n\
         \x20 \"p0_pa\": {},\n\
         \x20 \"q0_wm2\": {},\n\
         \x20 \"t_sample0_k\": {},\n\
         \x20 \"t_stag_peak_k\": {},\n\
         \x20 \"rho_post_max_kgm3\": {},\n\
         \x20 \"rho_post_over_rho_inf\": {},\n\
         \x20 \"p0_1dx_pa\": {},\n\
         \x20 \"q0_1dx_wm2\": {},\n\
         \x20 \"p0_2dx_pa\": {},\n\
         \x20 \"q0_2dx_wm2\": {},\n\
         \x20 \"sym_p_max\": {},\n\
         \x20 \"sym_q_max\": {},\n\
         \x20 \"ptp_p_final\": {},\n\
         \x20 \"ptp_q_final\": {},\n\
         \x20 \"standoff_grad_over_r\": {},\n\
         \x20 \"standoff_midrho_over_r\": {},\n\
         \x20 \"q_total_wall_w\": {},\n\
         \x20 \"area_wall_m2\": {},\n\
         \x20 \"q_total_marker_w\": {},\n\
         \x20 \"area_marker_m2\": {},\n\
         \x20 \"ghost_clamped_count\": {},\n\
         \x20 \"ghost_total_count\": {},\n\
         \x20 \"ghost_clamped_frac\": {}\n\
         }}\n",
        args.tag,
        args.eos_mode,
        args.scheme,
        r_cells,
        nx,
        ny,
        json_num(dx),
        json_num(args.cfl),
        host,
        arch,
        stop_reason,
        full_steps,
        json_num(ss.time),
        json_num(flowthroughs),
        json_num(wall_secs),
        json_num(re_cell),
        json_num(dx / delta_stag),
        json_num(aref.gamma_inf),
        json_num(aref.a_inf),
        json_num(aref.u_inf),
        json_num(aref.rho_inf),
        json_num(aref.rho2_over_rho1),
        json_num(aref.p2),
        json_num(aref.t2),
        json_num(aref.t0),
        json_num(aref.p02),
        json_num(aref.q0_fay_riddell_2d),
        json_num(flow(p0)),
        json_num(flow(q0)),
        json_num(flow(t_s0)),
        json_num(flow(stag.t_stag_peak_k)),
        json_num(flow(stag.rho_post_max)),
        json_num(flow(stag.rho_post_max / aref.rho_inf)),
        json_num(flow(p0_1dx)),
        json_num(flow(q0_1dx)),
        json_num(flow(p0_2dx)),
        json_num(flow(q0_2dx)),
        json_num(flow(sym_p_max)),
        json_num(flow(sym_q_max)),
        json_num(flow(ptp_p_final)),
        json_num(flow(ptp_q_final)),
        json_num(flow(stag.standoff_grad_over_r)),
        json_num(flow(stag.standoff_midrho_over_r)),
        json_num(flow(q_total_wall)),
        json_num(area_wall),
        json_num(flow(q_total_marker)),
        json_num(area_marker),
        if stop_reason == "non_finite" { "null".to_string() } else { n_clamped.to_string() },
        n_ghosts,
        json_num(flow(clamped_frac)),
    );
    fs::write(&args.out_json, json).expect("write out_json");
    println!(
        "# DONE tag={} eos={} stop={} steps={} ft={:.2} wall={:.1}s T_peak={:.1} K p0={:.1} Pa q0={:.2} kW/m2 sym_p={:.2e} Delta_mid/R={:.4} clamped={}/{}",
        args.tag,
        args.eos_mode,
        stop_reason,
        full_steps,
        flowthroughs,
        wall_secs,
        flow(stag.t_stag_peak_k),
        flow(p0),
        flow(q0) / 1e3,
        flow(sym_p_max),
        flow(stag.standoff_midrho_over_r),
        n_clamped,
        n_ghosts
    );
}
