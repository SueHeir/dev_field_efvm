//! Curved-body isothermal ghost-cell IBM wall heat-flux validation on a Mach 6-8
//! perfect-gas circular cylinder across a 4-level Cartesian grid ladder.
//!
//! Primary sources (read directly from cfd_literature/nas_txt/):
//!   - K. Kitamura, E. Shima, Y. Nakamura & P. L. Roe (2010), AIAA J 48(4):763-776
//!     Sec. IV: Mach 8.1 cylinder (r = 20 mm, P_inf = 370.7 Pa, T_inf = 63.73 K,
//!     T_w = 300 K, Pr = 0.72, gamma = 1.4, Sutherland air, q_FR = 17.5 W/cm^2).
//!   - G. H. Klopfer & H. C. Yee (1988), AIAA Paper 88-0233 (cited in Kitamura
//!     2010 p. 772 [41]): wall cell Reynolds number criterion Re_cell <= 3.
//!   - J. A. Fay & F. R. Riddell (1958), JAS 25(2):73-85, Eq. (63) & footnote.
//!   - N. H. Kemp, P. H. Rose & R. W. Detra (1959), JAS 26(7):421-430 / L. Lees
//!     (1956): laminar blunt-body shoulder heat-flux distribution q(theta)/q_0.
//!   - F. S. Billig (1967), JSR 4(6):822-823: bow-shock standoff correlation.

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow};
use cfd_eos::{thermal_conductivity_pr, Eos, IdealGas, Prandtl, Viscosity};
use cfd_ibm::{
    compute_marker_heat_flux, compute_wall_heat_flux, Cylinder, CylinderIbmPlugin, IbmGhostCells,
    IbmMarkers, IsothermalGhostCellIbmPlugin, TractionSample,
};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::{CfdState, PrimVar, SolidMask};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::App;

/// Cylinder radius r = 20 mm (Kitamura et al. 2010 Nomenclature & Sec. IV).
const R_CYL: f64 = 0.020;
const PR_AIR_KITAMURA: f64 = 0.72;

// Forebody + shoulder domain in cylinder radii R:
// x in [-2.0 R, +0.3 R] covers theta in [-100, +100] deg including the 1.5*dx
// marker offset while excluding the leeward base near-vacuum.
const X_LO_R: f64 = -2.0;
const X_HI_R: f64 = 0.3;
const Y_HALF_R: f64 = 2.5;

#[derive(Clone, Copy)]
struct ArmSpec {
    id: &'static str,
    mach: f64,
    p_inf: f64,
    t_inf: f64,
    t_wall: f64,
}

fn arm_spec(arm: &str, gas: &IdealGas, visc: Viscosity) -> ArmSpec {
    match arm {
        "kitamura" => ArmSpec {
            id: "kitamura",
            mach: 8.1,
            p_inf: 370.7,
            t_inf: 63.73,
            t_wall: 300.0,
        },
        "warm" => {
            // Mach 6.0 warm-wall cylinder: T_inf = 100 K -> T_0 = 820 K,
            // T_w = 550 K (T_0/T_w = 1.491, 2*T_w - T_0 = 280 K > 0.1*T_w, unclamped),
            // Re_r = 240 so Re_cell = Re_r / (R/dx) crosses Klopfer-Yee <= 3 at R/dx = 80.
            let t_inf = 100.0;
            let mach = 6.0;
            let a_inf = (gas.gamma * gas.r_gas * t_inf).sqrt();
            let u_inf = mach * a_inf;
            let mu_inf = visc.mu(t_inf);
            let rho_inf = 240.0 * mu_inf / (u_inf * R_CYL);
            let p_inf = rho_inf * gas.r_gas * t_inf;
            ArmSpec {
                id: "warm",
                mach,
                p_inf,
                t_inf,
                t_wall: 550.0,
            }
        }
        other => panic!("unknown --arm {other}: use kitamura|warm"),
    }
}

struct Args {
    arm: String,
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
    out_staircase_csv: Option<PathBuf>,
}

fn parse_args() -> Args {
    let mut arm = "warm".to_string();
    let mut cells_per_radius = 20usize;
    let mut scheme = "ausm_fo".to_string();
    let mut cfl = 0.4f64;
    let mut min_flowthroughs = 8.0f64;
    let mut max_steps = 300_000usize;
    let mut max_secs = 600.0f64;
    let mut steady_tol = 5e-3f64;
    let mut sample_every = 200usize;
    let mut tag = "pilot".to_string();
    let mut out_json = PathBuf::from("out.json");
    let mut out_profile_csv: Option<PathBuf> = None;
    let mut out_staircase_csv: Option<PathBuf> = None;

    let argv: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < argv.len() {
        match argv[i].as_str() {
            "--arm" => {
                i += 1;
                arm = argv[i].clone();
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
            "--out-staircase-csv" => {
                i += 1;
                out_staircase_csv = Some(PathBuf::from(&argv[i]));
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    Args {
        arm,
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
        out_staircase_csv,
    }
}

/// Trilinear fluid sampler excluding solid and non-finite cells, matching
/// `cfd_ibm`'s internal `sample_trilinear` stencil.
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

/// Sample surface pressure [Pa], normal heat flux into solid [W/m^2], and
/// fluid sample temperature [K] at circumferential angle `theta_deg`
/// (0 = stagnation point `(-R, 0)`, +theta = upper `+y`, -theta = lower `-y`).
#[allow(clippy::too_many_arguments)]
fn sample_surface_at_angle(
    mesh: &UniformMesh,
    state: &CfdState,
    mask: &SolidMask,
    gas: &IdealGas,
    visc: Viscosity,
    pr: Prandtl,
    t_wall: f64,
    theta_deg: f64,
    offset: f64,
) -> Option<(f64, f64, f64)> {
    let th = theta_deg.to_radians();
    let nx = -th.cos();
    let ny = th.sin();
    let r_sample = R_CYL + offset;
    let pt = [r_sample * nx, r_sample * ny, 0.0];
    let prim = sample_fluid_trilinear(mesh, state, mask, gas, pt)?;
    let k_w = thermal_conductivity_pr(visc.mu(t_wall), gas.gamma, gas.r_gas, pr);
    let k_s = thermal_conductivity_pr(visc.mu(prim.t), gas.gamma, gas.r_gas, pr);
    let k_eff = 0.5 * (k_w + k_s);
    let q_in = k_eff * (prim.t - t_wall) / offset;
    Some((prim.p, q_in, prim.t))
}

struct StaircaseFaceSample {
    theta_deg: f64,
    face_dim: usize,
    q_face_wm2: f64,
    area_m2: f64,
    t_fluid_k: f64,
    t_solid_k: f64,
}

/// Enumerate every solid-fluid staircase face on the cylinder forebody
/// (`|theta_deg| <= 75.0`) and evaluate the exact conservative conductive face
/// heat flux `k_face * (T_fluid - T_solid_ghost) / dn` matching
/// `cfd_ibm::compute_wall_heat_flux`.
fn collect_staircase_faces(
    mesh: &UniformMesh,
    state: &CfdState,
    mask: &SolidMask,
    gas: &IdealGas,
    visc: Viscosity,
    pr: Prandtl,
) -> Vec<StaircaseFaceSample> {
    let mut out = Vec::new();
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    for k in 0..nk {
        let kr = k + ng;
        for j in 0..nj {
            let jr = j + ng;
            for i in 0..ni {
                let ir = i + ng;
                let c = mesh.idx_raw(ir, jr, kr);
                if !mask.solid[c] {
                    continue;
                }
                let (dx, dy, dz) = (mesh.spacing(0, i), mesh.spacing(1, j), mesh.spacing(2, k));
                let face_area = [dy * dz, dx * dz];
                let dn = [dx, dy];
                let cs = mesh.cell_centroid(c);
                let prim_s = gas.cons_to_prim(&state.u[c]);
                let k_s = thermal_conductivity_pr(visc.mu(prim_s.t), gas.gamma, gas.r_gas, pr);
                let nbrs = [
                    (mesh.idx_raw(ir + 1, jr, kr), 0usize, 0.5 * dx, 0.0),
                    (mesh.idx_raw(ir - 1, jr, kr), 0usize, -0.5 * dx, 0.0),
                    (mesh.idx_raw(ir, jr + 1, kr), 1usize, 0.0, 0.5 * dy),
                    (mesh.idx_raw(ir, jr - 1, kr), 1usize, 0.0, -0.5 * dy),
                ];
                for (nbr, dim, ox, oy) in nbrs {
                    if mask.solid[nbr] {
                        continue;
                    }
                    let fx = cs[0] + ox;
                    let fy = cs[1] + oy;
                    let theta_deg = fy.atan2(-fx).to_degrees();
                    if theta_deg.abs() > 75.0 {
                        continue;
                    }
                    let prim_f = gas.cons_to_prim(&state.u[nbr]);
                    let k_f = thermal_conductivity_pr(visc.mu(prim_f.t), gas.gamma, gas.r_gas, pr);
                    let k_face = 0.5 * (k_s + k_f);
                    let q_face = k_face * (prim_f.t - prim_s.t) / dn[dim];
                    out.push(StaircaseFaceSample {
                        theta_deg,
                        face_dim: dim,
                        q_face_wm2: q_face,
                        area_m2: face_area[dim],
                        t_fluid_k: prim_f.t,
                        t_solid_k: prim_s.t,
                    });
                }
            }
        }
    }
    out.sort_by(|a, b| a.theta_deg.total_cmp(&b.theta_deg));
    out
}

/// Measure bow-shock standoff distance `Delta / R` along the two cell rows
/// straddling `y = 0` via peak density gradient `|drho/dx|`.
fn measure_standoff_over_r(mesh: &UniformMesh, state: &CfdState, mask: &SolidMask) -> f64 {
    let [ni, nj, _] = mesh.dims();
    let ng = mesh.n_ghost();
    let j_mid = nj / 2;
    let mut best_grad = -1.0f64;
    let mut best_x = -R_CYL;
    for i in 1..(ni - 1) {
        let ir = i + ng;
        let c_lo = mesh.idx_raw(ir, j_mid - 1 + ng, ng);
        let c_hi = mesh.idx_raw(ir, j_mid + ng, ng);
        if mask.solid[c_lo] || mask.solid[c_hi] {
            continue;
        }
        let x = mesh.cell_centroid(c_hi)[0];
        if x > -R_CYL {
            continue;
        }
        let cl_l = mesh.idx_raw(ir - 1, j_mid - 1 + ng, ng);
        let cl_r = mesh.idx_raw(ir + 1, j_mid - 1 + ng, ng);
        let ch_l = mesh.idx_raw(ir - 1, j_mid + ng, ng);
        let ch_r = mesh.idx_raw(ir + 1, j_mid + ng, ng);
        if mask.solid[cl_r] || mask.solid[ch_r] {
            continue;
        }
        let rho_l = 0.5 * (state.u[cl_l].rho + state.u[ch_l].rho);
        let rho_r = 0.5 * (state.u[cl_r].rho + state.u[ch_r].rho);
        let grad = (rho_r - rho_l).abs();
        if grad > best_grad {
            best_grad = grad;
            best_x = x;
        }
    }
    (-R_CYL - best_x) / R_CYL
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

fn ghost_diagnostics(
    mesh: &UniformMesh,
    state: &CfdState,
    mask: &SolidMask,
    ghosts: &IbmGhostCells,
    gas: &IdealGas,
    t_wall: f64,
) -> (usize, usize, f64) {
    let clamp_thresh = 0.105 * t_wall;
    let mut clamped = 0usize;
    let mut max_rho_ratio = 0.0f64;
    for (idx, info) in &ghosts.cells {
        let pg = gas.cons_to_prim(&state.u[*idx]);
        if pg.t <= clamp_thresh {
            clamped += 1;
        }
        if let Some(img) = sample_fluid_trilinear(mesh, state, mask, gas, info.image_point) {
            if img.rho > 0.0 && pg.rho.is_finite() {
                max_rho_ratio = max_rho_ratio.max(pg.rho / img.rho);
            }
        }
    }
    (clamped, ghosts.cells.len(), max_rho_ratio)
}

fn main() {
    let args = parse_args();
    let gas = IdealGas::air();
    let visc = Viscosity::Sutherland;
    let pr = Prandtl(PR_AIR_KITAMURA);
    let spec = arm_spec(&args.arm, &gas, visc);

    let r_cells = args.cells_per_radius;
    let dx = R_CYL / r_cells as f64;
    let nx = ((X_HI_R - X_LO_R) * r_cells as f64).round() as usize;
    let ny = (2.0 * Y_HALF_R * r_cells as f64).round() as usize;
    assert!(ny.is_multiple_of(2), "ny must be even, got {ny}");

    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [X_LO_R * R_CYL, -Y_HALF_R * R_CYL, -0.5 * dx],
        bounds_hi: [X_HI_R * R_CYL, Y_HALF_R * R_CYL, 0.5 * dx],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let rho_inf = spec.p_inf / (gas.r_gas * spec.t_inf);
    let a_inf = (gas.gamma * gas.r_gas * spec.t_inf).sqrt();
    let u_inf = spec.mach * a_inf;
    let freestream = gas.prim_to_cons(&PrimVar::new(rho_inf, u_inf, 0.0, 0.0, spec.p_inf, spec.t_inf));
    let init = move |_x: Vec3| freestream;

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow { rho: rho_inf, u: u_inf, v: 0.0, w: 0.0, p: spec.p_inf },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SlipWall);

    let solver_cfg = SolverConfig { cfl: args.cfl, fixed_dt: None, viscous: true };
    let cyl = Cylinder { center_xy: [0.0, 0.0], radius: R_CYL };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(solver_cfg))
        .add_plugins(IsothermalGhostCellIbmPlugin::new(spec.t_wall))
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
        "hllc_fo" => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        other => panic!("unknown --scheme {other}: use ausm_fo|rusanov_fo|hllc_fo"),
    }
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
    let t_ft = (X_HI_R - X_LO_R) * R_CYL / u_inf;
    let sample_offset = 1.5 * dx;

    let mu_inf = visc.mu(spec.t_inf);
    let mu_w = visc.mu(spec.t_wall);
    let re_r = rho_inf * u_inf * R_CYL / mu_inf;
    let re_cell_inf = re_r / r_cells as f64;
    let re_cell_w = rho_inf * u_inf * dx / mu_w;
    let delta_stag_over_dx = (1.0 / re_r.sqrt()) * r_cells as f64;

    eprintln!(
        "[{}] arm={} scheme={} R/dx={} ({}x{}) M={:.2} Re_r={:.1} Re_cell={:.2} Tw={:.1}K host={}",
        args.tag, spec.id, args.scheme, r_cells, nx, ny, spec.mach, re_r, re_cell_inf, spec.t_wall, host
    );

    let t0_wall = Instant::now();
    let mut prev_p0 = f64::NAN;
    let mut prev_q0 = f64::NAN;
    let mut steady_streak = 0usize;
    let mut stop_reason = "max_steps";
    let mut steps_done = 0usize;
    let mut sim_time = 0.0f64;

    for step in 1..=args.max_steps {
        for _ in 0..3 {
            app.run();
        }
        steps_done = step;

        if step % args.sample_every == 0 {
            let wall_s = t0_wall.elapsed().as_secs_f64();
            let (t_now, finite, p0_now, q0_now) = {
                let ss = app.get_resource_ref::<SolverState>().unwrap();
                let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let mask = reg.expect::<SolidMask>("SolidMask");
                let state = reg.expect::<CfdState>("CfdState");
                let ok = check_fluid_finite(&mesh, &state, &mask);
                let (p0, q0) = if ok {
                    sample_surface_at_angle(
                        &mesh,
                        &state,
                        &mask,
                        &gas,
                        visc,
                        pr,
                        spec.t_wall,
                        0.0,
                        sample_offset,
                    )
                    .map(|(p, q, _)| (p, q))
                    .unwrap_or((f64::NAN, f64::NAN))
                } else {
                    (f64::NAN, f64::NAN)
                };
                (ss.time, ok, p0, q0)
            };
            sim_time = t_now;
            let ft = sim_time / t_ft;

            if !finite || !p0_now.is_finite() || !q0_now.is_finite() {
                eprintln!("[{}] step={step} ft={ft:.2} NON-FINITE after {wall_s:.1}s", args.tag);
                stop_reason = "non_finite";
                break;
            }

            let rel_dp = if prev_p0.is_finite() && prev_p0.abs() > 0.0 {
                (p0_now - prev_p0).abs() / prev_p0.abs()
            } else {
                1.0
            };
            let rel_dq = if prev_q0.is_finite() && prev_q0.abs() > 1e-6 {
                (q0_now - prev_q0).abs() / prev_q0.abs()
            } else {
                1.0
            };
            prev_p0 = p0_now;
            prev_q0 = q0_now;

            if ft >= args.min_flowthroughs && rel_dp < args.steady_tol && rel_dq < args.steady_tol {
                steady_streak += 1;
            } else {
                steady_streak = 0;
            }

            if step % (args.sample_every * 5) == 0 || steady_streak >= 3 {
                eprintln!(
                    "[{}] step={step:6} ft={ft:5.2} wall={wall_s:6.1}s p0={p0_now:9.2}Pa q0={q0_now:10.2}W/m2 dp={rel_dp:.2e} dq={rel_dq:.2e} streak={steady_streak}",
                    args.tag
                );
            }

            if steady_streak >= 3 {
                stop_reason = "steady";
                break;
            }
            if wall_s >= args.max_secs {
                stop_reason = "wall_cap";
                break;
            }
        }
    }

    let wall_secs = t0_wall.elapsed().as_secs_f64();
    let flowthroughs = sim_time / t_ft;

    // Extract final diagnostics
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let mask = reg.expect::<SolidMask>("SolidMask");
    let state = reg.expect::<CfdState>("CfdState");
    let ghosts = app.get_resource_ref::<IbmGhostCells>().unwrap();
    let markers = app.get_resource_ref::<IbmMarkers>().unwrap();

    let (clamped_ghosts, total_ghosts, max_ghost_rho_ratio) =
        ghost_diagnostics(&mesh, &state, &mask, &ghosts, &gas, spec.t_wall);

    let finite_final = stop_reason != "non_finite" && check_fluid_finite(&mesh, &state, &mask);

    let (
        p0_pa,
        q0_wm2,
        t_s0_k,
        standoff_over_r,
        sym_p_max,
        sym_q_max,
        marker_ripple_rms,
        staircase_face_ripple_rms,
        q_total_staircase_w,
        area_staircase_m2,
        q_forebody_staircase_w,
        area_forebody_staircase_m2,
        q_total_marker_w,
        area_marker_m2,
        q_forebody_marker_w,
        area_forebody_analytic_m2,
        n_staircase_faces,
        profile_rows,
        stair_faces,
    ) = if finite_final {
        let (p0, q0, ts0) = sample_surface_at_angle(
            &mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            spec.t_wall,
            0.0,
            sample_offset,
        )
        .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
        let standoff = measure_standoff_over_r(&mesh, &state, &mask);

        // Uniform 1-degree profile over [-75, +75] deg (151 points)
        let mut prof: Vec<(i32, f64, f64, f64, f64)> = Vec::with_capacity(151);
        for deg in -75i32..=75 {
            let (p, q, ts) = sample_surface_at_angle(
                &mesh,
                &state,
                &mask,
                &gas,
                visc,
                pr,
                spec.t_wall,
                deg as f64,
                sample_offset,
            )
            .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
            let q2 = sample_surface_at_angle(
                &mesh,
                &state,
                &mask,
                &gas,
                visc,
                pr,
                spec.t_wall,
                deg as f64,
                2.0 * dx,
            )
            .map(|(_, qv, _)| qv)
            .unwrap_or(f64::NAN);
            prof.push((deg, p, q, ts, q2));
        }

        // Symmetry over 1..=75 deg
        let mut sym_p = 0.0f64;
        let mut sym_q = 0.0f64;
        for deg in 1usize..=75 {
            let pos = &prof[75 + deg];
            let neg = &prof[75 - deg];
            if pos.1.is_finite() && neg.1.is_finite() && p0.abs() > 0.0 {
                sym_p = sym_p.max((pos.1 - neg.1).abs() / p0.abs());
            }
            if pos.2.is_finite() && neg.2.is_finite() && q0.abs() > 1e-6 {
                sym_q = sym_q.max((pos.2 - neg.2).abs() / q0.abs());
            }
        }

        // 5-point moving average of q(theta) to isolate high-frequency angular ripple
        let mut q_smooth = vec![f64::NAN; prof.len()];
        for (idx, slot) in q_smooth.iter_mut().enumerate() {
            let lo = idx.saturating_sub(2);
            let hi = (idx + 2).min(prof.len() - 1);
            let mut sum = 0.0;
            let mut cnt = 0usize;
            for item in &prof[lo..=hi] {
                if item.2.is_finite() {
                    sum += item.2;
                    cnt += 1;
                }
            }
            if cnt > 0 {
                *slot = sum / cnt as f64;
            }
        }
        let mut mr_sq = 0.0f64;
        let mut mr_n = 0usize;
        for idx in 2..(prof.len() - 2) {
            if prof[idx].2.is_finite() && q_smooth[idx].is_finite() && q0.abs() > 1e-6 {
                let d = (prof[idx].2 - q_smooth[idx]) / q0;
                mr_sq += d * d;
                mr_n += 1;
            }
        }
        let marker_rip = if mr_n > 0 { (mr_sq / mr_n as f64).sqrt() } else { f64::NAN };

        // Forebody marker integral over [-75, +75] deg (trapezoidal on 1-deg grid)
        let dth_rad = 1.0f64.to_radians();
        let lz = dx;
        let mut q_fb_m = 0.0f64;
        for idx in 0..(prof.len() - 1) {
            if prof[idx].2.is_finite() && prof[idx + 1].2.is_finite() {
                q_fb_m += 0.5 * (prof[idx].2 + prof[idx + 1].2) * R_CYL * dth_rad * lz;
            }
        }
        let area_fb_analytic = 2.0 * 75.0f64.to_radians() * R_CYL * lz;

        // Raw staircase solid-fluid faces on forebody |theta| <= 75 deg
        let faces = collect_staircase_faces(&mesh, &state, &mask, &gas, visc, pr);
        let mut q_fb_stair = 0.0f64;
        let mut area_fb_stair = 0.0f64;
        let mut sr_sq = 0.0f64;
        let mut sr_n = 0usize;
        for f in &faces {
            q_fb_stair += f.q_face_wm2 * f.area_m2;
            area_fb_stair += f.area_m2;
            // Interpolate smooth marker profile at f.theta_deg
            let pos = f.theta_deg + 75.0;
            let i0 = (pos.floor() as isize).clamp(0, (prof.len() - 2) as isize) as usize;
            let frac = (pos - i0 as f64).clamp(0.0, 1.0);
            let qref = (1.0 - frac) * q_smooth[i0] + frac * q_smooth[i0 + 1];
            if f.q_face_wm2.is_finite() && qref.is_finite() && q0.abs() > 1e-6 {
                let d = (f.q_face_wm2 - qref) / q0;
                sr_sq += d * d;
                sr_n += 1;
            }
        }
        let stair_rip = if sr_n > 0 { (sr_sq / sr_n as f64).sqrt() } else { f64::NAN };

        // Full-body stock cfd_ibm integrals
        let (q_tot_s, area_tot_s) = compute_wall_heat_flux(
            &*mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            cfd_ibm::SolidWallThermal::Isothermal(spec.t_wall),
        );
        let sample_cfg = TractionSample {
            mesh: &*mesh,
            state: &state,
            mask: &mask,
            eos: &gas,
            sample_offset,
            visc,
        };
        let (q_tot_m, area_tot_m) = compute_marker_heat_flux(sample_cfg, &markers, &gas, pr, spec.t_wall);

        (
            p0,
            q0,
            ts0,
            standoff,
            sym_p,
            sym_q,
            marker_rip,
            stair_rip,
            q_tot_s,
            area_tot_s,
            q_fb_stair,
            area_fb_stair,
            q_tot_m,
            area_tot_m,
            q_fb_m,
            area_fb_analytic,
            faces.len(),
            prof,
            faces,
        )
    } else {
        (
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            f64::NAN,
            0,
            Vec::new(),
            Vec::new(),
        )
    };

    if let Some(csv_path) = &args.out_profile_csv {
        if let Some(parent) = csv_path.parent() {
            fs::create_dir_all(parent).ok();
        }
        let mut f = fs::File::create(csv_path).expect("create profile csv");
        writeln!(f, "theta_deg,p_pa,p_over_p0,q_marker_wm2,q_over_q0,t_sample_k,q_marker_2dx_wm2")
            .unwrap();
        for (deg, p, q, ts, q2) in &profile_rows {
            let pr_val = if p0_pa.is_finite() && p0_pa.abs() > 0.0 { p / p0_pa } else { f64::NAN };
            let qr_val = if q0_wm2.is_finite() && q0_wm2.abs() > 1e-6 { q / q0_wm2 } else { f64::NAN };
            writeln!(f, "{deg},{p:.6e},{pr_val:.6},{q:.6e},{qr_val:.6},{ts:.4},{q2:.6e}").unwrap();
        }
    }

    if let Some(csv_path) = &args.out_staircase_csv {
        if let Some(parent) = csv_path.parent() {
            fs::create_dir_all(parent).ok();
        }
        let mut f = fs::File::create(csv_path).expect("create staircase csv");
        writeln!(f, "theta_deg,face_dim,q_face_wm2,q_face_over_q0,t_fluid_k,t_solid_k").unwrap();
        for s in &stair_faces {
            let qr_val = if q0_wm2.is_finite() && q0_wm2.abs() > 1e-6 {
                s.q_face_wm2 / q0_wm2
            } else {
                f64::NAN
            };
            writeln!(
                f,
                "{:.4},{},{:.6e},{:.6},{:.4},{:.4}",
                s.theta_deg, s.face_dim, s.q_face_wm2, qr_val, s.t_fluid_k, s.t_solid_k
            )
            .unwrap();
        }
    }

    let fmt_f64 = |v: f64| -> String {
        if v.is_finite() {
            format!("{v:.8e}")
        } else {
            "null".to_string()
        }
    };

    let staircase_area_ratio = if area_forebody_analytic_m2.is_finite() && area_forebody_analytic_m2 > 0.0 {
        area_forebody_staircase_m2 / area_forebody_analytic_m2
    } else {
        f64::NAN
    };
    let forebody_q_stair_vs_marker = if q_forebody_marker_w.is_finite() && q_forebody_marker_w.abs() > 1e-9 {
        (q_forebody_staircase_w - q_forebody_marker_w).abs() / q_forebody_marker_w.abs()
    } else {
        f64::NAN
    };

    let json_text = format!(
        "{{\n\
         \x20 \"tag\": \"{}\",\n\
         \x20 \"arm\": \"{}\",\n\
         \x20 \"scheme\": \"{}\",\n\
         \x20 \"cells_per_radius\": {},\n\
         \x20 \"nx\": {},\n\
         \x20 \"ny\": {},\n\
         \x20 \"dx_m\": {:.8e},\n\
         \x20 \"mach\": {:.4},\n\
         \x20 \"p_inf_pa\": {:.8e},\n\
         \x20 \"t_inf_k\": {:.4},\n\
         \x20 \"t_wall_k\": {:.4},\n\
         \x20 \"re_r\": {:.6e},\n\
         \x20 \"re_cell_inf\": {:.6e},\n\
         \x20 \"re_cell_w\": {:.6e},\n\
         \x20 \"delta_stag_over_dx\": {:.6e},\n\
         \x20 \"cfl\": {:.4},\n\
         \x20 \"host\": \"{}\",\n\
         \x20 \"arch\": \"{}\",\n\
         \x20 \"stop_reason\": \"{}\",\n\
         \x20 \"steps\": {},\n\
         \x20 \"sim_time_s\": {:.8e},\n\
         \x20 \"flowthroughs\": {:.4},\n\
         \x20 \"wall_secs\": {:.3},\n\
         \x20 \"clamped_ghosts\": {},\n\
         \x20 \"total_ghosts\": {},\n\
         \x20 \"max_ghost_rho_ratio\": {},\n\
         \x20 \"p0_pa\": {},\n\
         \x20 \"p0_over_pinf\": {},\n\
         \x20 \"q0_wm2\": {},\n\
         \x20 \"t_s0_k\": {},\n\
         \x20 \"standoff_over_r\": {},\n\
         \x20 \"sym_p_max\": {},\n\
         \x20 \"sym_q_max\": {},\n\
         \x20 \"marker_ripple_rms\": {},\n\
         \x20 \"staircase_face_ripple_rms\": {},\n\
         \x20 \"n_staircase_faces_75deg\": {},\n\
         \x20 \"staircase_area_ratio_75deg\": {},\n\
         \x20 \"q_forebody_staircase_w\": {},\n\
         \x20 \"q_forebody_marker_w\": {},\n\
         \x20 \"forebody_q_stair_vs_marker_rel\": {},\n\
         \x20 \"q_total_staircase_w\": {},\n\
         \x20 \"area_staircase_m2\": {},\n\
         \x20 \"q_total_marker_w\": {},\n\
         \x20 \"area_marker_m2\": {}\n\
         }}\n",
        args.tag,
        spec.id,
        args.scheme,
        r_cells,
        nx,
        ny,
        dx,
        spec.mach,
        spec.p_inf,
        spec.t_inf,
        spec.t_wall,
        re_r,
        re_cell_inf,
        re_cell_w,
        delta_stag_over_dx,
        args.cfl,
        host,
        arch,
        stop_reason,
        steps_done,
        sim_time,
        flowthroughs,
        wall_secs,
        clamped_ghosts,
        total_ghosts,
        fmt_f64(max_ghost_rho_ratio),
        fmt_f64(p0_pa),
        fmt_f64(p0_pa / spec.p_inf),
        fmt_f64(q0_wm2),
        fmt_f64(t_s0_k),
        fmt_f64(standoff_over_r),
        fmt_f64(sym_p_max),
        fmt_f64(sym_q_max),
        fmt_f64(marker_ripple_rms),
        fmt_f64(staircase_face_ripple_rms),
        n_staircase_faces,
        fmt_f64(staircase_area_ratio),
        fmt_f64(q_forebody_staircase_w),
        fmt_f64(q_forebody_marker_w),
        fmt_f64(forebody_q_stair_vs_marker),
        fmt_f64(q_total_staircase_w),
        fmt_f64(area_staircase_m2),
        fmt_f64(q_total_marker_w),
        fmt_f64(area_marker_m2),
    );

    if let Some(parent) = args.out_json.parent() {
        fs::create_dir_all(parent).ok();
    }
    fs::write(&args.out_json, json_text).expect("write out_json");
    eprintln!(
        "[{}] DONE stop={} steps={} ft={:.2} wall={:.1}s p0={:.2}Pa q0={:.2}W/m2 clamped={}/{}",
        args.tag, stop_reason, steps_done, flowthroughs, wall_secs, p0_pa, q0_wm2, clamped_ghosts, total_ghosts
    );
}
