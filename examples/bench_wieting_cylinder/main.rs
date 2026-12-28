//! Wieting (1987), NASA TM-100484 — Mach 6.47 LaRC 8-ft HTT undisturbed cylinder
//! hypersonic surface pressure and cold-isothermal-wall heat-flux validation.
//!
//! Primary source:
//!   Allan R. Wieting, "Experimental Study of Shock Wave Interference Heating on
//!   a Cylindrical Leading Edge", NASA TM-100484 (May 1987, NTRS 19870017721).
//!   - Table 10 (p. 204): Run 37 freestream conditions
//!   - Appendix E (p. 207): Run 37 surface pressure (`P/P0`) and cold-wall
//!     heat flux (`Q/Q0[cw]` at Tw = 530 R = 294.44 K)
//!   - Appendix C (p. 202, Eq. C1): 2-D Fay-Riddell stagnation heat flux

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow};
use field_efvm_eos::{Eos, EosResource, IdealGas, Prandtl, Viscosity};
use field_efvm_ibm::{
    compute_marker_heat_flux, compute_wall_heat_flux, markers_sampled_by_rank,
    surface_sampler::{sample_cylinder_surface_at_angle, SurfaceSamplerContext},
    Cylinder, CylinderIbmPlugin, GhostCellIbmPlugin, IbmGhostCells, IbmMarkers,
    IsothermalGhostCellIbmPlugin, TractionSample,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_steady::{largest, Settled, SettledRule, SettledTest};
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

// Domain extents in cylinder radii R (forebody + shoulder):
// x in [-2.0 R, +0.3 R] covers theta in [-100, +90] deg (including 1.5*dx
// marker sample offset at -100 deg: x_s = 0.20 R at R/dx = 10) while excluding
// the leeward base near-vacuum (same forebody strategy as bench_carbuncle).
const X_LO_R: f64 = -2.0;
const X_HI_R: f64 = 0.3;
const Y_HALF_R: f64 = 2.5;

struct Args {
    cells_per_radius: usize,
    stretched_re_cell: Option<f64>,
    stretch_ratio: f64,
    dx_max_r: f64,
    dy_min_r: f64,
    dy_max_r: f64,
    scheme: String,
    wall: String,
    cfl: f64,
    min_flowthroughs: f64,
    max_steps: usize,
    max_secs: f64,
    steady_tol: f64,
    steady_window_ft: f64,
    max_flowthroughs: f64,
    sample_every: usize,
    tag: String,
    out_json: PathBuf,
    out_profile_csv: Option<PathBuf>,
}

fn parse_args() -> Args {
    let mut cells_per_radius = 20usize;
    let mut stretched_re_cell: Option<f64> = None;
    let mut stretch_ratio = 1.10f64;
    let mut dx_max_r = 40.0f64;
    let mut dy_min_r = 80.0f64;
    let mut dy_max_r = 20.0f64;
    let mut scheme = "ausm_fo".to_string();
    let mut wall = "isothermal".to_string();
    let mut cfl = 0.4f64;
    let mut min_flowthroughs = 8.0f64;
    let mut max_steps = 200_000usize;
    let mut max_secs = 600.0f64;
    let mut steady_tol = 5e-3f64;
    let mut steady_window_ft = 5.0f64;
    let mut max_flowthroughs = 100.0f64;
    let mut sample_every = 200usize;
    let mut tag = "pilot".to_string();
    let mut out_json = PathBuf::from("out.json");
    let mut out_profile_csv: Option<PathBuf> = None;

    let argv: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < argv.len() {
        match argv[i].as_str() {
            "--cells-per-radius" => {
                i += 1;
                cells_per_radius = argv[i].parse().expect("bad --cells-per-radius");
            }
            "--stretched-re-cell" => {
                i += 1;
                stretched_re_cell = Some(argv[i].parse().expect("bad --stretched-re-cell"));
            }
            "--stretch-ratio" => {
                i += 1;
                stretch_ratio = argv[i].parse().expect("bad --stretch-ratio");
            }
            "--dx-max-r" => {
                i += 1;
                dx_max_r = argv[i].parse().expect("bad --dx-max-r");
            }
            "--dy-min-r" => {
                i += 1;
                dy_min_r = argv[i].parse().expect("bad --dy-min-r");
            }
            "--dy-max-r" => {
                i += 1;
                dy_max_r = argv[i].parse().expect("bad --dy-max-r");
            }
            "--scheme" => {
                i += 1;
                scheme = argv[i].clone();
            }
            "--wall" => {
                i += 1;
                wall = argv[i].clone();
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
            "--steady-window-ft" => {
                i += 1;
                steady_window_ft = argv[i].parse().expect("bad --steady-window-ft");
            }
            "--max-flowthroughs" => {
                i += 1;
                max_flowthroughs = argv[i].parse().expect("bad --max-flowthroughs");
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    Args {
        cells_per_radius,
        stretched_re_cell,
        stretch_ratio,
        dx_max_r,
        dy_min_r,
        dy_max_r,
        scheme,
        wall,
        cfl,
        min_flowthroughs,
        max_steps,
        max_secs,
        steady_tol,
        steady_window_ft,
        max_flowthroughs,
        sample_every,
        tag,
        out_json,
        out_profile_csv,
    }
}

/// Build strictly monotonic edges from `start` toward `end` with first cell
/// width `d_min`, growing geometrically by `ratio` up to `d_max`, and filling
/// the remainder with uniform cells of width `~d_max` so `end` is hit exactly.
fn build_half_edges(start: f64, end: f64, d_min: f64, d_max: f64, ratio: f64) -> Vec<f64> {
    assert!(d_min > 0.0 && d_max >= d_min && ratio > 1.0);
    let span = (end - start).abs();
    let sign = (end - start).signum();
    let mut widths = Vec::new();
    let mut acc = 0.0f64;
    let mut w = d_min;
    while w < d_max && acc + w < 0.85 * span {
        widths.push(w);
        acc += w;
        w = (w * ratio).min(d_max);
    }
    let rem = (span - acc).max(0.0);
    let n_tail = ((rem / d_max).round() as usize).max(1);
    let w_tail = rem / n_tail as f64;
    for _ in 0..n_tail {
        widths.push(w_tail);
    }
    let mut edges = Vec::with_capacity(widths.len() + 1);
    let mut pos = start;
    edges.push(pos);
    for wi in widths {
        pos += sign * wi;
        edges.push(pos);
    }
    *edges.last_mut().unwrap() = end;
    edges
}

/// Build wall-clustered `x_edges` over `[x_lo, x_hi]` with an exact face at
/// `x_focus = -R` and minimum cell width `d_min` on both sides of `x_focus`.
fn build_stretched_x_edges(
    x_lo: f64,
    x_hi: f64,
    x_focus: f64,
    d_min: f64,
    d_max: f64,
    ratio: f64,
) -> Vec<f64> {
    let mut left = build_half_edges(x_focus, x_lo, d_min, d_max, ratio);
    left.reverse();
    let right = build_half_edges(x_focus, x_hi, d_min, d_max, ratio);
    left.extend_from_slice(&right[1..]);
    left[0] = x_lo;
    *left.last_mut().unwrap() = x_hi;
    left
}

/// Build symmetric `y_edges` over `[-y_half, +y_half]` with an exact face at
/// `y = 0` and minimum cell width `d_min` near the stagnation streamline.
fn build_stretched_y_edges(y_half: f64, d_min: f64, d_max: f64, ratio: f64) -> Vec<f64> {
    let pos = build_half_edges(0.0, y_half, d_min, d_max, ratio);
    let mut edges: Vec<f64> = pos.iter().skip(1).rev().map(|&y| -y).collect();
    edges.extend_from_slice(&pos);
    edges[0] = -y_half;
    *edges.last_mut().unwrap() = y_half;
    edges
}

/// Local directional cell width along `normal` at `surface_pt`, reducing to
/// exact `dx` at every angle on a uniform grid.
fn local_normal_spacing(mesh: &UniformMesh, surface_pt: Vec3, normal: Vec3) -> f64 {
    let ng = mesh.n_ghost();
    let dims = mesh.dims();
    let [dx_loc, dy_loc] = if let Some((lo, _)) = mesh.locate(surface_pt) {
        // `lo` is the last cell centre below the point, which may lie in the next cell.
        let next = mesh.cell_centroid(mesh.idx_raw(lo[0] + 1, lo[1] + 1, lo[2]));
        [0, 1].map(|a| {
            let above = lo[a] + 1;
            let past = above >= ng && surface_pt[a] >= next[a] - 0.5 * mesh.spacing(a, above - ng);
            let cell = if past { above } else { lo[a] };
            mesh.spacing(a, cell.clamp(ng, ng + dims[a] - 1) - ng)
        })
    } else {
        [mesh.spacing(0, 0), mesh.spacing(1, 0)]
    };
    ((normal[0] * dx_loc).powi(2) + (normal[1] * dy_loc).powi(2)).sqrt()
}

/// Sample surface pressure [Pa], heat flux into solid [W/m^2], and fluid sample
/// temperature [K] at circumferential angle `theta_deg` (0 = stagnation point
/// `(-R, 0)`, +theta = upper `+y` side, -theta = lower `-y` side, matching
/// Wieting 1987 Fig. 10 & Appendix E) using `field_efvm_ibm::surface_sampler`.
///
/// `offset_cells` is the wall-normal probe offset in units of the local
/// directional cell spacing `h_local(theta)` (1.5 on both uniform and stretched
/// grids, matching `1.5 * dx` verbatim on uniform meshes).
fn sample_surface_at_angle(
    base_ctx: &SurfaceSamplerContext<'_, UniformMesh>,
    cyl: &Cylinder,
    theta_deg: f64,
    offset_cells: f64,
) -> Option<(f64, f64, f64)> {
    let th = theta_deg.to_radians();
    let nx = -th.cos();
    let ny = th.sin();
    let surf_pt = [cyl.center_xy[0] + cyl.radius * nx, cyl.center_xy[1] + cyl.radius * ny, 0.0];
    let h_loc = local_normal_spacing(base_ctx.mesh, surf_pt, [nx, ny, 0.0]);
    let local_ctx = SurfaceSamplerContext { sample_offset: offset_cells * h_loc, ..*base_ctx };
    sample_cylinder_surface_at_angle(&local_ctx, cyl, 0.0, th, T_WALL)
        .map(|s| (s.pressure, s.heat_flux, s.temperature))
}
/// Measure bow-shock standoff distance `Delta / R` along the two cell rows
/// straddling the stagnation line `y = 0` via peak density gradient `|drho/dx|`.
fn measure_standoff_over_r(
    mesh: &UniformMesh,
    state: &CfdState,
    mask: &SolidMask,
) -> f64 {
    let [ni, nj, _nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let kr = ng;
    let j_lo = nj / 2 - 1;
    let j_hi = nj / 2;

    let mut best_grad = 0.0f64;
    let mut best_x = -CYL_RADIUS;
    for i in 1..(ni - 1) {
        let ir = i + ng;
        let c_lo = mesh.idx_raw(ir, j_lo + ng, kr);
        let c_hi = mesh.idx_raw(ir, j_hi + ng, kr);
        if mask.solid[c_lo] || mask.solid[c_hi] {
            continue;
        }
        let x = mesh.cell_centroid(c_lo)[0];
        let dx_i = mesh.spacing(0, i);
        if x >= -CYL_RADIUS - 0.5 * dx_i {
            continue;
        }
        let c_lo_p = mesh.idx_raw(ir + 1, j_lo + ng, kr);
        let c_hi_p = mesh.idx_raw(ir + 1, j_hi + ng, kr);
        let c_lo_m = mesh.idx_raw(ir - 1, j_lo + ng, kr);
        let c_hi_m = mesh.idx_raw(ir - 1, j_hi + ng, kr);
        if mask.solid[c_lo_p] || mask.solid[c_hi_p] {
            continue;
        }
        let x_p = mesh.cell_centroid(c_lo_p)[0];
        let x_m = mesh.cell_centroid(c_lo_m)[0];
        let rho_p = 0.5 * (state.u[c_lo_p].rho + state.u[c_hi_p].rho);
        let rho_m = 0.5 * (state.u[c_lo_m].rho + state.u[c_hi_m].rho);
        let grad = (rho_p - rho_m).abs() / (x_p - x_m);
        if grad > best_grad {
            best_grad = grad;
            best_x = x;
        }
    }
    (-CYL_RADIUS - best_x) / CYL_RADIUS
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
    gas: &IdealGas,
) -> (usize, usize) {
    let clamp_thresh = 0.105 * T_WALL;
    let mut clamped = 0usize;
    for (idx, _info) in &ghosts.cells {
        let p = gas.cons_to_prim(&state.u[*idx]);
        if p.t <= clamp_thresh {
            clamped += 1;
        }
    }
    (clamped, ghosts.cells.len())
}

fn main() {
    let args = parse_args();
    let gas = IdealGas::air();
    let visc = Viscosity::Sutherland;
    let pr = Prandtl::AIR;
    let rho_inf = P_INF / (gas.r_gas * T_INF);
    let a_inf = (gas.gamma * gas.r_gas * T_INF).sqrt();
    let u_inf = MACH_INF * a_inf;
    let mu_inf = visc.mu(T_INF);
    let mu_w = visc.mu(T_WALL);
    let re_inf = rho_inf * u_inf / mu_inf;
    let delta_stag = CYL_RADIUS / (re_inf * CYL_RADIUS).sqrt();

    let (mesh_cfg, mesh_type, r_cells_eff, dx_stag, dx_max, dy_min, dy_max) =
        if let Some(target_re_cell) = args.stretched_re_cell {
            let d_min_x = target_re_cell * mu_w / (rho_inf * u_inf);
            let d_max_x = CYL_RADIUS / args.dx_max_r;
            let d_min_y = CYL_RADIUS / args.dy_min_r;
            let d_max_y = CYL_RADIUS / args.dy_max_r;
            let x_edges = build_stretched_x_edges(
                X_LO_R * CYL_RADIUS,
                X_HI_R * CYL_RADIUS,
                -CYL_RADIUS,
                d_min_x,
                d_max_x,
                args.stretch_ratio,
            );
            let y_edges = build_stretched_y_edges(
                Y_HALF_R * CYL_RADIUS,
                d_min_y,
                d_max_y,
                1.05,
            );
            let nx = x_edges.len() - 1;
            let ny = y_edges.len() - 1;
            assert!(ny.is_multiple_of(2), "ny must be even, got {ny}");
            let dz = d_max_x;
            let cfg = UniformMeshConfig {
                nx,
                ny,
                nz: 1,
                ng: 2,
                bounds_lo: [X_LO_R * CYL_RADIUS, -Y_HALF_R * CYL_RADIUS, -0.5 * dz],
                bounds_hi: [X_HI_R * CYL_RADIUS, Y_HALF_R * CYL_RADIUS, 0.5 * dz],
                x_edges: Some(x_edges),
                y_edges: Some(y_edges),
                z_edges: None,
            };
            let r_eff = (CYL_RADIUS / d_min_x).round() as usize;
            (cfg, "stretched", r_eff, d_min_x, d_max_x, d_min_y, d_max_y)
        } else {
            let r_cells = args.cells_per_radius;
            let dx = CYL_RADIUS / r_cells as f64;
            let nx = ((X_HI_R - X_LO_R) * r_cells as f64).round() as usize;
            let ny = (2.0 * Y_HALF_R * r_cells as f64).round() as usize;
            assert!(ny.is_multiple_of(2), "ny must be even, got {ny}");
            let cfg = UniformMeshConfig {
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
            (cfg, "uniform", r_cells, dx, dx, dx, dx)
        };
    let nx = mesh_cfg.nx;
    let ny = mesh_cfg.ny;
    let dx = dx_stag;

    let freestream = gas.prim_to_cons(&PrimVar::new(rho_inf, u_inf, 0.0, 0.0, P_INF, T_INF));
    let init = move |_x: Vec3| freestream;

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow { rho: rho_inf, u: u_inf, v: 0.0, w: 0.0, p: P_INF },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SlipWall);

    let solver_cfg = SolverConfig { cfl: args.cfl, fixed_dt: None, viscous: true };
    let cyl = Cylinder { center_xy: [0.0, 0.0], radius: CYL_RADIUS };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(solver_cfg));
    // IBM before flux plugin so apply_ibm_ghost_bc runs before MUSCL slopes in PreFlux.
    match args.wall.as_str() {
        "isothermal" => {
            app.add_plugins(IsothermalGhostCellIbmPlugin::new(T_WALL));
        }
        "adiabatic" => {
            app.add_plugins(GhostCellIbmPlugin);
        }
        other => panic!("unknown --wall {other}: use isothermal|adiabatic"),
    }
    app.add_plugins(CylinderIbmPlugin::new(cyl, freestream));
    app.add_resource(visc);
    app.add_resource(pr);

    match args.scheme.as_str() {
        "ausm_fo" => {
            app.add_plugins(FluxPlugin::<UniformMesh>::ausm_plus_up(1.0));
        }
        "ausm_muscl" => {
            app.add_plugins(
                MusclPlugin::<UniformMesh>::ausm_plus_up(1.0).with_limiter(SlopeLimiter::Minmod),
            );
        }
        "rusanov_fo" => {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        "hllc_fo" => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        other => panic!("unknown --scheme {other}: use ausm_fo|ausm_muscl|rusanov_fo|hllc_fo"),
    }
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    let arch = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let t_ft = (X_HI_R - X_LO_R) * CYL_RADIUS / u_inf;
    let sample_offset = 1.5 * dx;
    let re_cell = rho_inf * u_inf * dx_stag / mu_w;

    println!(
        "# bench_wieting_cylinder tag={} mesh={} scheme={} R/dx_stag={} ({}x{}) arch={}",
        args.tag, mesh_type, args.scheme, r_cells_eff, nx, ny, arch
    );
    println!(
        "# M_inf={:.3} P_inf={:.2} Pa T_inf={:.2} K T_w={:.2} K Re_cell={:.2} dx_stag/delta_stag={:.3} AR_stag={:.1}",
        MACH_INF, P_INF, T_INF, T_WALL, re_cell, dx_stag / delta_stag, dy_min / dx_stag
    );

    let t0 = Instant::now();
    let mut stop_reason = "max_steps";
    let rule = SettledRule {
        window: args.steady_window_ft,
        tolerance: args.steady_tol,
        earliest: args.min_flowthroughs,
        latest: args.max_flowthroughs,
        ..Default::default()
    };
    let mut settled = SettledTest::<2>::new(rule);
    let mut full_steps = 0usize;

    for step in 1..=args.max_steps {
        // RK3 has 3 substages per full step.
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
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            let fts = ss.time / t_ft;

            if !check_fluid_finite(&mesh, &state, &mask) {
                stop_reason = "non_finite";
                eprintln!("[{}] NON-FINITE at step {} (ft={:.2})", args.tag, step, fts);
                break;
            }

            let sampler_ctx = SurfaceSamplerContext {
                mesh: &*mesh,
                state: &state,
                mask: &mask,
                gas: &gas,
                visc,
                pr,
                sample_offset,
            };
            let (p0, q0, t_s0) =
                sample_surface_at_angle(&sampler_ctx, &cyl, 0.0, 1.5)
                    .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
            let pressure = |th: f64| {
                sample_surface_at_angle(&sampler_ctx, &cyl, th, 1.5).map_or(f64::NAN, |at| at.0)
            };
            let asymmetry = largest((1..=90).map(|deg| {
                (pressure(f64::from(deg)) - pressure(-f64::from(deg))).abs() / p0.abs()
            }));
            let verdict = settled.push(fts, [p0, q0], asymmetry);
            let [ptp_p, ptp_q] = settled.spread();

            let wall_s = t0.elapsed().as_secs_f64();
            if step % (args.sample_every * 5) == 0 || step == args.sample_every {
                println!(
                    "step={:6} ft={:6.2} dt={:.3e} p0={:8.1} Pa q0={:7.1} kW/m2 T_s0={:6.1} K ptp_p={:.2e} ptp_q={:.2e} wall={:.1}s",
                    step, fts, ss.dt, p0, q0 / 1e3, t_s0, ptp_p, ptp_q, wall_s
                );
            }

            if verdict != Settled::NotYet {
                stop_reason = if verdict == Settled::Yes { "steady" } else { "not_settled" };
                break;
            }
            if wall_s >= args.max_secs {
                stop_reason = "wall_cap";
                break;
            }
        }
    }

    let wall_secs = t0.elapsed().as_secs_f64();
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

    // Nothing measured on a lost flow is a result, though most of its cells are still finite.
    let flow = |v: f64| if stop_reason == "non_finite" { f64::NAN } else { v };

    // Extract 1-degree angular profile over [-100, +100] deg
    let sampler_ctx = SurfaceSamplerContext {
        mesh: &*mesh,
        state: &state,
        mask: &mask,
        gas: &gas,
        visc,
        pr,
        sample_offset,
    };
    let mut profile: Vec<(f64, f64, f64, f64)> = Vec::with_capacity(201);
    for deg_i in -100..=100 {
        let th = deg_i as f64;
        let (p, q, ts) =
            sample_surface_at_angle(&sampler_ctx, &cyl, th, 1.5)
                .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
        profile.push((th, flow(p), flow(q), flow(ts)));
    }

    let (p0, q0, t_s0) =
        sample_surface_at_angle(&sampler_ctx, &cyl, 0.0, 1.5)
            .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
    // Also probe offset sensitivity at theta = 0 (1.0*dx_stag and 2.0*dx_stag)
    let (p0_1dx, q0_1dx, _) =
        sample_surface_at_angle(&sampler_ctx, &cyl, 0.0, 1.0)
            .unwrap_or((f64::NAN, f64::NAN, f64::NAN));
    let (p0_2dx, q0_2dx, _) =
        sample_surface_at_angle(&sampler_ctx, &cyl, 0.0, 2.0)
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
    let solid_thermal = if args.wall == "isothermal" {
        field_efvm_ibm::SolidWallThermal::Isothermal(T_WALL)
    } else {
        field_efvm_ibm::SolidWallThermal::Adiabatic
    };
    let (q_total_wall, area_wall) =
        compute_wall_heat_flux(
            &*mesh, &state, &mask, &gas, visc, pr, solid_thermal, [false; 3], &*comm.0,
        );
    let sample = TractionSample {
        mesh: &*mesh,
        state: &state,
        mask: &mask,
        eos: &*eos_res.0,
        sample_offset,
        visc,
        wraps: [false; 3],
    };
    let markers = markers_sampled_by_rank(&sample, &*comm.0, &markers)
        .unwrap_or_else(|e| panic!("{e}"));
    let (q_total_marker, area_marker) =
        compute_marker_heat_flux(sample, &markers, &gas, pr, T_WALL);
    // An adiabatic wall has no wall temperature for the marker flux to refer to.
    let q_total_marker = if args.wall == "adiabatic" { 0.0 } else { q_total_marker };

    let standoff_over_r = measure_standoff_over_r(&mesh, &state, &mask);
    let (n_clamped, n_ghosts) = ghost_clamp_fraction(&state, &ghosts, &gas);
    let clamped_frac = if n_ghosts > 0 { n_clamped as f64 / n_ghosts as f64 } else { 0.0 };

    let [ptp_p_final, ptp_q_final] = settled.spread();

    if let Some(csv_path) = &args.out_profile_csv {
        if let Some(parent) = csv_path.parent() {
            fs::create_dir_all(parent).ok();
        }
        let mut f = fs::File::create(csv_path).expect("create profile csv");
        writeln!(f, "theta_deg,p_pa,p_over_p0_sim,p_over_p0_tm,q_wm2,q_over_q0_sim,q_over_q0_tm,t_sample_k")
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

    if let Some(parent) = args.out_json.parent() {
        fs::create_dir_all(parent).ok();
    }

    let json_num = |v: f64| -> String {
        if v.is_finite() { format!("{v:.8e}") } else { "null".to_string() }
    };

    let json = format!(
        "{{\n\
         \x20 \"tag\": {:?},\n\
         \x20 \"mesh_type\": {:?},\n\
         \x20 \"scheme\": {:?},\n\
         \x20 \"wall\": {:?},\n\
         \x20 \"cells_per_radius\": {},\n\
         \x20 \"nx\": {},\n\
         \x20 \"ny\": {},\n\
         \x20 \"dx_m\": {},\n\
         \x20 \"dx_max_m\": {},\n\
         \x20 \"dy_min_m\": {},\n\
         \x20 \"dy_max_m\": {},\n\
         \x20 \"aspect_ratio_stag\": {},\n\
         \x20 \"cfl\": {},\n\
         \x20 \"min_flowthroughs\": {},\n\
         \x20 \"steady_tol\": {},\n\
         \x20 \"steady_window_ft\": {},\n\
         \x20 \"max_flowthroughs\": {},\n\
         \x20 \"sample_every\": {},\n\
         \x20 \"max_steps\": {},\n\
         \x20 \"max_secs\": {},\n\
         \x20 \"arch\": {:?},\n\
         \x20 \"stop_reason\": {:?},\n\
         \x20 \"steps\": {},\n\
         \x20 \"sim_time_s\": {},\n\
         \x20 \"flowthroughs\": {},\n\
         \x20 \"wall_secs\": {},\n\
         \x20 \"re_cell\": {},\n\
         \x20 \"dx_over_delta_stag\": {},\n\
         \x20 \"p0_pa\": {},\n\
         \x20 \"q0_wm2\": {},\n\
         \x20 \"t_sample0_k\": {},\n\
         \x20 \"p0_1dx_pa\": {},\n\
         \x20 \"q0_1dx_wm2\": {},\n\
         \x20 \"p0_2dx_pa\": {},\n\
         \x20 \"q0_2dx_wm2\": {},\n\
         \x20 \"sym_p_max\": {},\n\
         \x20 \"sym_q_max\": {},\n\
         \x20 \"ptp_p_final\": {},\n\
         \x20 \"ptp_q_final\": {},\n\
         \x20 \"standoff_over_r\": {},\n\
         \x20 \"q_total_wall_w\": {},\n\
         \x20 \"area_wall_m2\": {},\n\
         \x20 \"q_total_marker_w\": {},\n\
         \x20 \"area_marker_m2\": {},\n\
         \x20 \"ghost_clamped_count\": {},\n\
         \x20 \"ghost_total_count\": {},\n\
         \x20 \"ghost_clamped_frac\": {}\n\
         }}\n",
        args.tag,
        mesh_type,
        args.scheme,
        args.wall,
        r_cells_eff,
        nx,
        ny,
        json_num(dx_stag),
        json_num(dx_max),
        json_num(dy_min),
        json_num(dy_max),
        json_num(dy_min / dx_stag),
        json_num(args.cfl),
        json_num(args.min_flowthroughs),
        json_num(args.steady_tol),
        json_num(args.steady_window_ft),
        json_num(args.max_flowthroughs),
        args.sample_every,
        args.max_steps,
        json_num(args.max_secs),
        arch,
        stop_reason,
        full_steps,
        json_num(ss.time),
        json_num(flowthroughs),
        json_num(wall_secs),
        json_num(re_cell),
        json_num(dx / delta_stag),
        json_num(flow(p0)),
        json_num(flow(q0)),
        json_num(flow(t_s0)),
        json_num(flow(p0_1dx)),
        json_num(flow(q0_1dx)),
        json_num(flow(p0_2dx)),
        json_num(flow(q0_2dx)),
        json_num(flow(sym_p_max)),
        json_num(flow(sym_q_max)),
        json_num(flow(ptp_p_final)),
        json_num(flow(ptp_q_final)),
        json_num(flow(standoff_over_r)),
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
        "# DONE tag={} stop={} steps={} ft={:.2} wall={:.1}s p0={:.1} Pa q0={:.2} kW/m2 sym_p={:.2e} Delta/R={:.4} clamped={}/{}",
        args.tag, stop_reason, full_steps, flowthroughs, wall_secs, flow(p0), flow(q0) / 1e3, flow(sym_p_max), flow(standoff_over_r), n_clamped, n_ghosts
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn local_spacing_is_that_of_the_cell_holding_the_point() {
        let edges = vec![0.0, 1.0, 3.0, 7.0];
        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx: 3,
            ny: 3,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [7.0, 7.0, 1.0],
            x_edges: Some(edges.clone()),
            y_edges: Some(edges),
            z_edges: None,
        });
        // Cells 0..1, 1..3 and 3..7: each point lies in the middle cell, on either side
        // of its centre.
        for at in [1.2, 1.9, 2.1, 2.8] {
            for (point, normal) in [([at, 0.5, 0.0], [1.0, 0.0, 0.0]), ([0.5, at, 0.0], [0.0, 1.0, 0.0])] {
                assert_eq!(local_normal_spacing(&mesh, point, normal), 2.0, "at {point:?}");
            }
        }
        // The lower half of the first cell and the upper half of the last.
        assert_eq!(local_normal_spacing(&mesh, [0.3, 0.5, 0.0], [1.0, 0.0, 0.0]), 1.0);
        assert_eq!(local_normal_spacing(&mesh, [6.8, 0.5, 0.0], [1.0, 0.0, 0.0]), 4.0);
        assert_eq!(local_normal_spacing(&mesh, [0.7, 6.5, 0.0], [0.6, 0.8, 0.0]), 0.6f64.hypot(3.2));
    }
}
