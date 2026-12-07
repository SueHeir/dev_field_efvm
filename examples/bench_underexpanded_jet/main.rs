//! Sonic underexpanded free jet: Mach-disk standoff vs. the classic square-root
//! pressure-ratio correlation (lit README rung 1.2).
//!
//! A sonic (M = 1) orifice of diameter `D*` discharges into still ambient gas.
//! The inviscid Euler solution develops the barrel shock and the Mach disk; the
//! standoff `x_M` is read off the centreline Mach-number collapse and compared
//! with the two primary-source correlations:
//!
//! * Crist, Sherman & Glass (1966), AIAA J. 4(1):68-71, DOI 10.2514/3.3386,
//!   Eq. (3): `p0/p_inf ~= 2.4 (x_M/D_j)^2`, i.e. `x_M/D_j = 0.6455 sqrt(p0/p_inf)`,
//!   stated in their Conclusion 2 to hold "for pressure ratios to 300,000".
//! * Ashkenas & Sherman (1966), NASA-CR-60423 (NTRS 19660017917), Eq. (5):
//!   `x_M/D = 0.67 (p0/p1)^(1/2)`, "independent of the value of gamma, for
//!   15 <= p0/p1 <= 17,000".
//!
//! Run one case:
//! ```text
//! cargo run --release --bin underexpanded_jet -- \
//!     --pr 1000 --cells-per-d 8 --mesh uniform --out results/pr1000_n8_uniform.json
//! ```
//! The `amr` mesh mode needs `--features mpi_backend` (p4est).

#[path = "case.rs"]
mod case;

use case::*;
use cfd_eos::{Eos, IdealGas};
use cfd_solver::SolverState;
use cfd_state::CfdState;
use field_core::{FieldRegistry, UniformMesh, UniformMeshConfig};
use grass_app::prelude::*;
use std::time::Instant;

// ─── CLI ─────────────────────────────────────────────────────────────────────

struct Args {
    pr: f64,
    cells_per_d: usize,
    mesh: String,
    amr_levels: i32,
    cfl: f64,
    max_steps: u64,
    min_crossings: f64,
    max_crossings: f64,
    max_secs: f64,
    out: String,
    label: String,
    limiter: String,
}

impl Args {
    fn parse() -> Self {
        let mut a = Args {
            pr: 100.0,
            cells_per_d: 8,
            mesh: "uniform".to_string(),
            amr_levels: 3,
            cfl: 0.6,
            max_steps: 400_000,
            min_crossings: 2.5,
            max_crossings: 7.0,
            max_secs: 1800.0,
            out: String::new(),
            label: String::new(),
            limiter: "minmod".to_string(),
        };
        let argv: Vec<String> = std::env::args().skip(1).collect();
        let mut i = 0;
        while i < argv.len() {
            let key = argv[i].as_str();
            let val = || argv.get(i + 1).cloned().unwrap_or_default();
            match key {
                "--pr" => a.pr = val().parse().expect("--pr"),
                "--cells-per-d" => a.cells_per_d = val().parse().expect("--cells-per-d"),
                "--mesh" => a.mesh = val(),
                "--amr-levels" => a.amr_levels = val().parse().expect("--amr-levels"),
                "--cfl" => a.cfl = val().parse().expect("--cfl"),
                "--max-steps" => a.max_steps = val().parse().expect("--max-steps"),
                "--min-crossings" => a.min_crossings = val().parse().expect("--min-crossings"),
                "--max-crossings" => a.max_crossings = val().parse().expect("--max-crossings"),
                "--max-secs" => a.max_secs = val().parse().expect("--max-secs"),
                "--out" => a.out = val(),
                "--label" => a.label = val(),
                "--limiter" => a.limiter = val(),
                other => panic!("unknown argument {other}"),
            }
            i += 2;
        }
        if a.label.is_empty() {
            a.label = format!("pr{:.0}_n{}_{}", a.pr, a.cells_per_d, a.mesh);
        }
        if a.out.is_empty() {
            a.out = format!("results/{}.json", a.label);
        }
        a
    }
}

fn limiter_of(name: &str) -> cfd_solver::SlopeLimiter {
    match name {
        "minmod" => cfd_solver::SlopeLimiter::Minmod,
        "mc" | "monotonized-central" => cfd_solver::SlopeLimiter::MonotonizedCentral,
        other => panic!("unknown --limiter {other}"),
    }
}

// ─── Mesh construction ───────────────────────────────────────────────────────

/// Domain snapped so the uniform and the AMR mesh cover *exactly* the same box.
/// The AMR base cell is `2^levels` times the finest cell, and the forest brick
/// is one base cell per tree, so the box must be a whole number of base cells.
#[allow(dead_code)]
struct Box3 {
    x_lo: f64,
    x_hi: f64,
    r_max: f64,
    nx: usize,
    nr: usize,
    base_cells_x: usize,
    base_cells_r: usize,
}

fn snapped_box(c: &Case, amr_levels: i32) -> Box3 {
    let h = c.h_fine();
    let base = h * 2f64.powi(amr_levels);
    let base_cells_x = (((c.lx + X_PLENUM) / base).ceil() as usize).max(2);
    let base_cells_r = (((c.r_max) / base).ceil() as usize).max(1);
    let stride = 1usize << amr_levels;
    Box3 {
        x_lo: -X_PLENUM,
        x_hi: -X_PLENUM + base_cells_x as f64 * base,
        r_max: base_cells_r as f64 * base,
        nx: base_cells_x * stride,
        nr: base_cells_r * stride,
        base_cells_x,
        base_cells_r,
    }
}

// ─── Driver ──────────────────────────────────────────────────────────────────

#[derive(serde::Serialize)]
struct Output {
    label: String,
    mesh: String,
    pressure_ratio: f64,
    cells_per_d: usize,
    amr_levels: i32,
    h_fine_over_d: f64,
    domain_x_lo_over_d: f64,
    domain_x_hi_over_d: f64,
    domain_r_over_d: f64,
    n_cells_local: usize,
    n_cells_uniform_equivalent: usize,
    cell_count_saving: f64,
    d_eff_over_d_star: f64,
    steps: u64,
    time_s: f64,
    crossings: f64,
    converged: bool,
    hit_wall_cap: bool,
    max_secs: f64,
    disk_found: bool,
    disk_near_outflow: bool,
    domain_x_hi_over_deff: f64,
    wall_seconds: f64,
    host: String,
    arch: String,
    // Measurements, normalised by the effective (discrete) orifice diameter.
    xm_over_deff: f64,
    xm_over_dstar: f64,
    xm_over_deff_sonic: f64,
    c_measured: f64,
    c_crist: f64,
    c_ashkenas: f64,
    mach_peak: f64,
    mach_post: f64,
    decay_n: usize,
    decay_mean_rel_err: f64,
    decay_rms_rel_err: f64,
    /// What the positivity-admissible slope guard did, and whether the cell
    /// averages themselves ever left the admissible set. See `case.rs`.
    slope_guard: SlopeGuardStats,
    centreline: Vec<Sample>,
    history: Vec<(u64, f64)>,
}

/// Which machine produced this record.
///
/// `HOSTNAME` is a bash *shell* variable, not an exported environment variable,
/// so it is absent under `bash script.sh` and every record written by the sweep
/// scripts said "unknown". `/etc/hostname` is the reliable fallback on Linux;
/// `mac-run` exports `MAC_RUN_HOST` when the run is on a Mac mini.
fn host_name() -> String {
    if let Ok(h) = std::env::var("MAC_RUN_HOST") {
        if !h.trim().is_empty() {
            return h.trim().to_string();
        }
    }
    if let Ok(h) = std::env::var("HOSTNAME") {
        if !h.trim().is_empty() {
            return h.trim().to_string();
        }
    }
    if let Ok(h) = std::fs::read_to_string("/etc/hostname") {
        if !h.trim().is_empty() {
            return h.trim().to_string();
        }
    }
    "unknown".into()
}

#[allow(clippy::too_many_arguments)]
fn drive<M: field_core::CartesianMesh>(
    app: &mut App,
    args: &Args,
    c: &Case,
    bx: &Box3,
    n_cells_uniform: usize,
) -> Output {
    let eos = IdealGas::air();
    let p_a = c.p_ambient();

    let (d_eff, column, n_local) = {
        let mesh = app.get_resource_ref::<M>().unwrap();
        let d_eff = effective_orifice_diameter(&*mesh, c.h_fine());
        let column = axis_column(&*mesh, d_eff);
        (d_eff, column, mesh.n_local_cells())
    };
    assert!(d_eff > 0.0, "no orifice cells were found; mesh is too coarse for the orifice");

    // Convergence target: the jet must traverse the box several times.
    let u_ref = (2.0 * 1004.7 * T0).sqrt(); // adiabatic limit speed
    let t_cross = (bx.x_hi - bx.x_lo) / u_ref;
    let x_search_min = 0.6; // in D_eff: skip the immediate orifice neighbourhood

    let diag_every: u64 = std::env::var("UXJ_DIAG_EVERY")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);

    let t_start = Instant::now();
    let mut history: Vec<(u64, f64)> = Vec::new();
    let mut converged = false;
    let mut last_xm = f64::NAN;
    let mut stable = 0usize;
    let check_every = 50u64; // full RK3 steps between convergence probes
    let mut next_check = check_every;

    loop {
        // one full RK3 step = three substeps
        app.run();
        app.run();
        app.run();
        let (step, time, dt) = {
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            (ss.step, ss.time, ss.dt)
        };
        if diag_every > 0 && step % diag_every == 0 {
            let mesh = app.get_resource_ref::<M>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let (mut rmin, mut rmax, mut pmin, mut pmax, mut bad) =
                (f64::MAX, f64::MIN, f64::MAX, f64::MIN, 0usize);
            for c in 0..mesh.n_cells_total() {
                if !mesh.is_local_cell(c) {
                    continue;
                }
                let u = state.u[c];
                let pr = eos.pressure(&u);
                if !u.rho.is_finite() || !pr.is_finite() || u.rho <= 0.0 || pr <= 0.0 {
                    bad += 1;
                    continue;
                }
                rmin = rmin.min(u.rho);
                rmax = rmax.max(u.rho);
                pmin = pmin.min(pr);
                pmax = pmax.max(pr);
            }
            println!(
                "    diag step {step} dt {dt:.3e} rho [{rmin:.4e}, {rmax:.4e}] p [{pmin:.4e}, {pmax:.4e}] bad {bad}"
            );
            if bad > 0 {
                panic!("solver lost positivity at step {step} ({bad} cells)");
            }
        }
        if step < next_check {
            if step >= args.max_steps {
                break;
            }
            continue;
        }
        next_check = step + check_every;

        let xm = {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let prof = centreline(&column, &state, &eos, p_a);
            locate_mach_disk(&prof, x_search_min).map(|m| m.x_over_d_steepest)
        };
        if let Some(xm) = xm {
            history.push((step, xm));
            if (xm - last_xm).abs() < 0.003 * xm.max(1.0) {
                stable += 1;
            } else {
                stable = 0;
            }
            last_xm = xm;
        } else {
            stable = 0;
        }

        let crossings = time / t_cross;
        if stable >= 5 && crossings >= args.min_crossings {
            converged = true;
            break;
        }
        if crossings >= args.max_crossings || step >= args.max_steps {
            break;
        }
        if t_start.elapsed().as_secs_f64() >= args.max_secs {
            eprintln!(
                "  WALL-CLOCK CAP: {:.0} s reached at step {step} ({crossings:.2} crossings); \
                 recording the run as not converged",
                args.max_secs
            );
            break;
        }
    }
    let wall = t_start.elapsed().as_secs_f64();
    let guard = *app.get_resource_ref::<SlopeGuardStats>().unwrap();

    let (step, time) = {
        let ss = app.get_resource_ref::<SolverState>().unwrap();
        (ss.step, ss.time)
    };
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let profile = centreline(&column, &state, &eos, p_a);
    // Both end-of-run diagnostics are *recorded*, never fatal: a 20-minute run
    // must not throw away its JSON because the disk could not be located. The
    // flags are what `sweep.py` gates on, and an unlocated disk is a FAIL there.
    let found = locate_mach_disk(&profile, x_search_min);
    if found.is_none() {
        eprintln!("no Mach disk found; centreline profile (x/D_eff, M, p/pa, rho):");
        for s in profile.iter() {
            eprintln!("  {:8.3} {:8.4} {:12.4} {:12.5e}", s.x_over_d, s.mach, s.p_over_pa, s.rho);
        }
    }
    let disk = found.unwrap_or(MachDisk {
        x_over_d_steepest: f64::NAN,
        x_over_d_sonic: f64::NAN,
        mach_peak: f64::NAN,
        mach_post: f64::NAN,
    });

    // A disk sitting on the outflow boundary is a domain error, not a result.
    let x_hi_over_deff = bx.x_hi / d_eff;
    let disk_near_outflow =
        disk.x_over_d_steepest.is_nan() || disk.x_over_d_steepest >= 0.92 * x_hi_over_deff;
    if disk_near_outflow {
        eprintln!(
            "  WARNING: Mach disk at x/D = {:.2} is not safely inside the x-outflow at {:.2}",
            disk.x_over_d_steepest, x_hi_over_deff
        );
    }

    let (dn, dmean, drms) = mach_decay_error(&profile, disk.x_over_d_steepest);

    Output {
        label: args.label.clone(),
        mesh: args.mesh.clone(),
        pressure_ratio: args.pr,
        cells_per_d: args.cells_per_d,
        amr_levels: if args.mesh == "amr" { args.amr_levels } else { 0 },
        h_fine_over_d: c.h_fine() / D_STAR,
        domain_x_lo_over_d: bx.x_lo / D_STAR,
        domain_x_hi_over_d: bx.x_hi / D_STAR,
        domain_r_over_d: bx.r_max / D_STAR,
        n_cells_local: n_local,
        n_cells_uniform_equivalent: n_cells_uniform,
        cell_count_saving: n_cells_uniform as f64 / n_local as f64,
        d_eff_over_d_star: d_eff / D_STAR,
        steps: step,
        time_s: time,
        crossings: time / t_cross,
        converged,
        hit_wall_cap: wall >= args.max_secs,
        max_secs: args.max_secs,
        disk_found: found.is_some(),
        disk_near_outflow,
        domain_x_hi_over_deff: x_hi_over_deff,
        wall_seconds: wall,
        host: host_name(),
        arch: format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS),
        xm_over_deff: disk.x_over_d_steepest,
        xm_over_dstar: disk.x_over_d_steepest * d_eff / D_STAR,
        xm_over_deff_sonic: disk.x_over_d_sonic,
        c_measured: disk.x_over_d_steepest / args.pr.sqrt(),
        c_crist: C_CRIST,
        c_ashkenas: C_ASHKENAS,
        mach_peak: disk.mach_peak,
        mach_post: disk.mach_post,
        decay_n: dn,
        slope_guard: guard,
        decay_mean_rel_err: dmean,
        decay_rms_rel_err: drms,
        centreline: profile,
        history,
    }
}

fn main() {
    let args = Args::parse();
    let c = Case::new(args.pr, args.cells_per_d);
    let bx = snapped_box(&c, args.amr_levels);
    let n_uniform = bx.nx * bx.nr * bx.nr;

    println!(
        "underexpanded jet: p0/pa = {:.0}, D*/h = {}, mesh = {}, box = [{:.1}, {:.1}] x [0,{:.1}]^2 D*, \
         uniform cells = {}",
        args.pr,
        args.cells_per_d,
        args.mesh,
        bx.x_lo / D_STAR,
        bx.x_hi / D_STAR,
        bx.r_max / D_STAR,
        n_uniform
    );
    println!(
        "  expected standoff x_M/D* ~ {:.2} (domain sizing only); exit plane at x = 0",
        c.xm_expected_over_d()
    );

    let out = match args.mesh.as_str() {
        "uniform" => {
            let cfg = UniformMeshConfig {
                nx: bx.nx,
                ny: bx.nr,
                nz: bx.nr,
                ng: 2,
                bounds_lo: [bx.x_lo, 0.0, 0.0],
                bounds_hi: [bx.x_hi, bx.r_max, bx.r_max],
                x_edges: None,
                y_edges: None,
                z_edges: None,
            };
            let mesh = UniformMesh::from_config(&cfg);
            let mut app = build_app(mesh, &c, args.cfl, limiter_of(&args.limiter));
            app.prepare();
            initialise::<UniformMesh>(&mut app);
            drive::<UniformMesh>(&mut app, &args, &c, &bx, n_uniform)
        }
        "amr" => build_and_drive_amr(&args, &c, &bx, n_uniform),
        other => panic!("--mesh must be `uniform` or `amr`, got {other}"),
    };

    println!(
        "  x_M/D_eff = {:.3}  (M=1 crossing {:.3})   C = x_M/(D_eff sqrt(PR)) = {:.4}",
        out.xm_over_deff, out.xm_over_deff_sonic, out.c_measured
    );
    println!(
        "  Crist C = {:.4}, Ashkenas-Sherman C = {:.4};  D_eff/D* = {:.3}",
        out.c_crist, out.c_ashkenas, out.d_eff_over_d_star
    );
    println!(
        "  peak M = {:.2}, post-shock M = {:.2}; cells = {} ({} uniform-equivalent, saving {:.2}x)",
        out.mach_peak,
        out.mach_post,
        out.n_cells_local,
        out.n_cells_uniform_equivalent,
        out.cell_count_saving
    );
    println!(
        "  slope guard: {} calls, {} axes limited ({} to 1st order), min theta {:.3}; \
         min rho {:.4e}, min p {:.4e}, worst bad cells {}, first bad call {}",
        out.slope_guard.calls,
        out.slope_guard.axes_limited,
        out.slope_guard.axes_zeroed,
        out.slope_guard.min_theta,
        out.slope_guard.min_rho,
        out.slope_guard.min_p,
        out.slope_guard.worst_bad_cells,
        out.slope_guard.first_bad_call,
    );
    println!(
        "  centreline decay vs Ashkenas-Sherman Eq.(1): n = {}, mean {:+.1}%, rms {:.1}%",
        out.decay_n,
        100.0 * out.decay_mean_rel_err,
        100.0 * out.decay_rms_rel_err
    );
    println!(
        "  steps = {}, t = {:.3e} s, {:.2} box crossings, converged = {}, wall = {:.1} s on {} ({})",
        out.steps, out.time_s, out.crossings, out.converged, out.wall_seconds, out.host, out.arch
    );

    if let Some(parent) = std::path::Path::new(&args.out).parent() {
        std::fs::create_dir_all(parent).ok();
    }
    std::fs::write(&args.out, serde_json::to_string_pretty(&out).unwrap())
        .unwrap_or_else(|e| panic!("cannot write {}: {e}", args.out));
    println!("  wrote {}", args.out);
}

// ─── AMR path (p4est; needs --features mpi_backend) ──────────────────────────

#[cfg(feature = "mpi_backend")]
fn build_and_drive_amr(args: &Args, c: &Case, bx: &Box3, n_uniform: usize) -> Output {
    use field_core::FvMesh;
    use field_p4est::{ForestGrid, ForestLayout, ForestMesh};

    let h_fine = c.h_fine();
    let base = h_fine * 2f64.powi(args.amr_levels);
    let layout = ForestLayout {
        trees_x: bx.base_cells_x as i32,
        trees_y: bx.base_cells_r as i32,
        trees_z: bx.base_cells_r as i32,
        xmin: bx.x_lo,
        xmax: bx.x_hi,
        ymin: 0.0,
        ymax: bx.r_max,
        zmin: 0.0,
        zmax: bx.r_max,
        min_level: 0,
    };
    assert!(
        (layout.tree_extent()[0] - base).abs() < 1e-12 * base,
        "tree extent {:?} does not match the AMR base cell {base}",
        layout.tree_extent()
    );

    // Static, geometry-driven refinement. The plume envelope is a cone opening
    // from the orifice; inside it the mesh is at the finest level, and it drops
    // one level per `BAND` of radial distance outside the envelope. Downstream
    // of the Mach disk nothing is gated on, so that region stays coarse.
    let xm_pred = c.xm_expected_over_d() * D_STAR;
    let r_env = |x: f64| -> f64 { 0.75 * D_STAR + 0.32 * (x + X_PLENUM).max(0.0) };
    // One coarsening level per `band` of distance outside the envelope. The band
    // has to scale with the standoff (the domain does), but it also needs a floor
    // that is a few orifice diameters rather than a fraction of one, or the whole
    // far field would drop to the coarsest level at p0/pa = 15. The first pass of
    // this benchmark used a 4 D floor, and at p0/pa = 15 and 100 the domain is
    // only 1.8 D and 3.3 D in radius, so NOTHING was ever outside one band and
    // the forest refined to the finest level everywhere: both cases reported a
    // cell-count saving of exactly 1.00x, which made gate 4 vacuous. With a 1.5 D
    // floor the downstream corner does drop a level at p0/pa = 15 and the outer
    // radius does at 100, so the saving is a real (if small) number there; at
    // p0/pa = 15 the domain is only 1.8 D in radius and is essentially all plume,
    // so a saving near 1x there is the physical answer and not a dead criterion.
    // 1.5 D is also three cells of the coarsest level (base = 8 h_fine = D/2 at
    // D*/h = 16), so a coarsening seam is never thinner than one coarse cell.
    let band = (1.5 * D_STAR).max(0.08 * xm_pred);
    let x_tail = 1.12 * xm_pred;

    let criterion = move |cx: f64, cy: f64, cz: f64, h: f64| -> bool {
        let r = (cy * cy + cz * cz).sqrt();
        // Distance (>= 0) by which this cell sits outside the plume envelope.
        let d_radial = (r - r_env(cx)).max(0.0);
        let d_axial = (cx - x_tail).max(0.0);
        let d = (d_radial * d_radial + d_axial * d_axial).sqrt();
        let coarsening = (d / band).floor() as i32;
        let want_h = h_fine * 2f64.powi(coarsening.min(args.amr_levels));
        h > want_h * 1.01
    };

    let mut grid = ForestGrid::new(layout).expect("p4est forest");
    grid.refine(args.amr_levels, criterion);
    let mesh = ForestMesh::new(grid);
    println!(
        "  p4est forest: {} leaves at levels {:?} (uniform-equivalent {})",
        mesh.n_local_cells(),
        mesh.level_counts(),
        n_uniform
    );

    let mut app = build_app(mesh, c, args.cfl, limiter_of(&args.limiter));
    app.prepare();
    initialise::<ForestMesh>(&mut app);
    drive::<ForestMesh>(&mut app, args, c, bx, n_uniform)
}

#[cfg(not(feature = "mpi_backend"))]
fn build_and_drive_amr(_a: &Args, _c: &Case, _b: &Box3, _n: usize) -> Output {
    panic!("--mesh amr requires the `mpi_backend` feature (p4est): rebuild with --features mpi_backend");
}
