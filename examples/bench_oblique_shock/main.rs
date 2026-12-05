//! VALIDATION: attached oblique shock on a wedge, gated against the exact
//! θ–β–M relation and the exact oblique-shock jumps.
//!
//! ## Geometry: the wedge in its own frame
//!
//! A wedge of half-angle θ in a Mach-M₁ stream is solved here in the frame of the
//! **wedge surface**, not the freestream: the lower boundary (y = 0) is an
//! inviscid slip wall aligned with +x, and the inflow arrives at angle −θ to it,
//!
//! ```text
//!   u₁ = M₁ a₁ cos θ      v₁ = −M₁ a₁ sin θ
//! ```
//!
//! so the wall turns the flow through exactly θ and the attached shock springs
//! from the leading edge at (0, 0). This is the same physical problem as a wedge
//! in an axis-aligned stream, rotated by θ — and it is the *right* frame for a
//! Cartesian finite-volume mesh, because the wedge surface is then a mesh-aligned
//! slip wall, which `cfd_boundary::SlipWall` represents exactly. No immersed
//! boundary, no cut cells, no staircase surface: the only discretization error in
//! the wall is zero, which isolates what we actually want to measure — the
//! solver's shock angle and jump conditions.
//!
//! The shock in *this* frame makes angle (β − θ) with the wall, so the measured
//! wave angle relative to the freestream is
//!
//! ```text
//!   β_measured = θ + atan(dy_shock/dx)
//! ```
//!
//! ```text
//!                               SupersonicInflow (freestream, exact: all upstream)
//!        ┌────────────────────────────────────────────────┐
//!        │ ↘ M₁                                           │
//!   inflow │  ↘                            shock ___----- │ Supersonic
//!   (free- │   ↘                     ___----              │ outflow
//!   stream)│          ___----                             │
//!        │ _----          post-shock: V ∥ wall, M₂        │
//!        └────────────────────────────────────────────────┘
//!                     SlipWall  (the wedge surface)
//! ```
//!
//! ## What is measured
//!
//! * **β** — from the density gradient. In every column in the fit window the
//!   wall-normal density gradient |∂ρ/∂y| is computed, the peak located, and a
//!   gradient-weighted centroid taken over a window around it to get a sub-cell
//!   shock height y_s(x); a least-squares line through y_s(x) gives the slope.
//! * **p₂/p₁, ρ₂/ρ₁, M₂** — area-averaged over a sampling box that lies between
//!   the wall and the (fitted) shock, clear of the leading edge and the outflow.
//!
//! ## Run strategy: one case, one grid, one fixed step budget
//!
//! This binary runs **exactly one** case and writes **one** JSON result, the
//! moment the march ends and before any plotting or analysis. There is no case
//! table, no matrix, no grid ladder and no search of any kind.
//!
//! The run stops on a **fixed RK3 step count** (`--steps`) and on nothing else.
//! The density residual is computed every step, printed, tracked for its
//! minimum, and published in full in the JSON — but it never enters the stop
//! decision. See the `steps` field on [`Case`] for why.
//!
//! If the budget does not steady the shock, the residual history, the measured
//! β drift over the last quarter of the run, and "not converged in N steps" are
//! the result. That is a publishable finding, not a failed run.
//!
//! ```text
//! cargo run --release --bin bench_oblique_shock -- \
//!     --label onepoint_m3_t20_n64 --mach 3 --theta-deg 20 --nx 64 --steps 8000 \
//!     --out examples/bench_oblique_shock/results
//! ```
//!
mod oblique;

use std::time::Instant;

use cfd_solver::{CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SolverConfig, SolverPlugin, SolverState};
use cfd_state::CfdState;
use test_cfd::prelude::*;

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
/// ISA sea-level freestream. Only the *ratios* are gated, so the absolute level
/// is immaterial; a realistic one keeps the numbers readable.
const P_INF: f64 = 101_325.0;
const RHO_INF: f64 = 1.225;
/// Streamwise extent. Everything else is derived from it.
const LX: f64 = 1.0;

// ─── case description ────────────────────────────────────────────────────────

struct Case {
    label: String,
    mach: f64,
    theta_deg: f64,
    nx: usize,
    cfl: f64,
    /// **The one and only stopping rule: a fixed number of RK3 steps.**
    ///
    /// This is a deliberate narrowing against the three previous attempts at
    /// this gate, all of which stopped on a residual target (and, at the finer
    /// levels, on a wall-clock backstop). Both are rejected here:
    ///
    /// * a residual target turns "how long does this run" into a search whose
    ///   answer depends on whether the residual ever gets there — and on this
    ///   problem, measured by the third attempt, it mostly does not;
    /// * a wall-clock cap is host-load dependent, so the result is not
    ///   reproducible.
    ///
    /// A fixed step count is reproducible on any host and costs the same every
    /// time. The residual is still measured and published every step — it is a
    /// *reported diagnostic*, never an input to the stop decision. If the budget
    /// is not enough to steady the shock, that is the finding, not a reason to
    /// extend the budget.
    steps: u64,
    /// Re-measure β from the live field every this many RK3 steps (0 = off).
    /// Diagnostic only — it never influences the stop decision. This is the
    /// instrument for the goal's "measured β drift": it answers whether the
    /// gated quantity had stopped moving when the fixed budget ran out, which a
    /// residual norm over the whole field only indirectly implies.
    beta_every: u64,
    out_dir: String,
    dump_field: bool,
}

impl Case {
    fn from_args() -> Self {
        let mut c = Case {
            label: "onepoint_m3_t20_n64".into(),
            mach: 3.0,
            theta_deg: 20.0,
            nx: 64,
            cfl: 0.4,
            steps: 8000,
            beta_every: 250,
            out_dir: "examples/bench_oblique_shock/results".into(),
            dump_field: false,
        };
        let args: Vec<String> = std::env::args().skip(1).collect();
        let mut i = 0;
        while i < args.len() {
            let next = |i: usize| -> String {
                args.get(i + 1)
                    .cloned()
                    .unwrap_or_else(|| panic!("missing value for {}", args[i]))
            };
            let num = |i: usize| -> f64 {
                next(i).parse().unwrap_or_else(|e| panic!("bad number for {}: {e}", args[i]))
            };
            match args[i].as_str() {
                "--label" => {
                    c.label = next(i);
                    i += 2;
                }
                "--mach" => {
                    c.mach = num(i);
                    i += 2;
                }
                "--theta-deg" => {
                    c.theta_deg = num(i);
                    i += 2;
                }
                "--nx" => {
                    c.nx = num(i) as usize;
                    i += 2;
                }
                "--cfl" => {
                    c.cfl = num(i);
                    i += 2;
                }
                "--steps" => {
                    c.steps = num(i) as u64;
                    i += 2;
                }
                "--beta-every" => {
                    c.beta_every = num(i) as u64;
                    i += 2;
                }
                "--out" => {
                    c.out_dir = next(i);
                    i += 2;
                }
                "--dump-field" => {
                    c.dump_field = true;
                    i += 1;
                }
                other => panic!("unknown argument {other}"),
            }
        }
        c
    }
}

// ─── measurement ─────────────────────────────────────────────────────────────

/// Sub-cell shock height in one column: peak |∂q/∂y| located by scan, refined to
/// a gradient-weighted centroid over ±`half_win` cells. Returns `None` if the
/// peak sits against either end of the usable j-range (the shock has left the
/// column, or the column is all pre/post-shock), or if the peak gradient is
/// below `rel_thresh` times the column's own mean |∂q/∂y| — i.e. the column
/// carries no ridge worth calling a shock.
///
/// `half_win` and `rel_thresh` are the two free knobs of this extraction, and
/// both are deliberately exposed: the benchmark reports β re-measured across a
/// range of them, because an angle that moves when you nudge the detector is
/// not a measurement of the solver.
const HALF_WIN: usize = 3;
/// Default: the peak must be this many times the column-mean gradient.
const REL_THRESH: f64 = 4.0;

fn shock_height_in_column_cfg(
    q: &dyn Fn(usize) -> f64,
    nj: usize,
    dy: f64,
    half_win: usize,
    rel_thresh: f64,
) -> Option<f64> {
    if nj < 2 * half_win + 5 {
        return None;
    }
    let grad = |j: usize| (q(j + 1) - q(j - 1)).abs();
    let mut best = (0usize, -1.0f64);
    let mut gsum = 0.0;
    let mut gn = 0usize;
    for j in 1..nj - 1 {
        let g = grad(j);
        gsum += g;
        gn += 1;
        if g > best.1 {
            best = (j, g);
        }
    }
    let (jstar, gmax) = best;
    let gmean = gsum / gn.max(1) as f64;
    if gmax <= 0.0 || gmax < rel_thresh * gmean {
        return None;
    }
    if jstar < half_win + 1 || jstar + half_win + 1 >= nj {
        return None;
    }
    let (mut wsum, mut ysum) = (0.0, 0.0);
    for j in jstar - half_win..=jstar + half_win {
        let w = grad(j);
        wsum += w;
        ysum += w * ((j as f64) + 0.5) * dy;
    }
    if wsum <= 0.0 {
        return None;
    }
    Some(ysum / wsum)
}

/// Ordinary least squares `y = a + b x`; returns `(a, b, r2)`.
fn lsq(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let xbar = xs.iter().sum::<f64>() / n;
    let ybar = ys.iter().sum::<f64>() / n;
    let sxx: f64 = xs.iter().map(|x| (x - xbar) * (x - xbar)).sum();
    let sxy: f64 = xs.iter().zip(ys).map(|(x, y)| (x - xbar) * (y - ybar)).sum();
    let b = sxy / sxx;
    let a = ybar - b * xbar;
    let sst: f64 = ys.iter().map(|y| (y - ybar) * (y - ybar)).sum();
    let sse: f64 = xs
        .iter()
        .zip(ys)
        .map(|(x, y)| {
            let r = y - (a + b * x);
            r * r
        })
        .sum();
    (a, b, 1.0 - sse / sst)
}

/// Fit window for the shock line, as a fraction of Lx: clear of the
/// leading-edge start-up region and of the outflow.
const FIT_LO: f64 = 0.25;
const FIT_HI: f64 = 0.85;

/// The result of a least-squares shock-line fit: `(intercept, slope, r2, the
/// fitted xs, the fitted ys)`. Named only so the return type below is not a
/// five-tuple spelled out at the signature; `r2` is the coefficient of
/// determination `lsq` returns, not a residual norm.
type ShockLineFit = (f64, f64, f64, Vec<f64>, Vec<f64>);

/// Fit a straight line to the per-column shock height over the fit window.
/// `cols[i][j]` is the field being tracked. Returns
/// `(intercept, slope, r2, xs, ys)`, or `None` if fewer than 8 columns yielded
/// a usable ridge.
fn fit_shock_line(
    cols: &[Vec<f64>],
    nj: usize,
    dx: f64,
    half_win: usize,
    rel_thresh: f64,
) -> Option<ShockLineFit> {
    let (mut xs, mut ys) = (Vec::new(), Vec::new());
    for (i, c) in cols.iter().enumerate() {
        let x = (i as f64 + 0.5) * dx;
        if !(FIT_LO * LX..=FIT_HI * LX).contains(&x) {
            continue;
        }
        if let Some(y) = shock_height_in_column_cfg(&|j| c[j], nj, dx, half_win, rel_thresh) {
            xs.push(x);
            ys.push(y);
        }
    }
    if xs.len() < 8 {
        return None;
    }
    let (a, b, r2) = lsq(&xs, &ys);
    Some((a, b, r2, xs, ys))
}

// ─── JSON (hand-rolled: the workspace carries serde but not serde_json) ──────

fn json_num(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.10e}")
    } else {
        "null".into()
    }
}

fn main() {
    let case = Case::from_args();
    let theta = case.theta_deg.to_radians();

    // ── exact reference, computed before anything is run ──────────────────────
    let (beta_detach, theta_max) = oblique::detachment(case.mach, GAMMA);
    let exact = oblique::oblique_exact(case.mach, theta, GAMMA).unwrap_or_else(|| {
        panic!(
            "theta = {:.3} deg exceeds theta_max = {:.3} deg at M = {}: no attached shock exists",
            case.theta_deg,
            theta_max.to_degrees(),
            case.mach
        )
    });

    // ── freestream ────────────────────────────────────────────────────────────
    let eos = IdealGas::air();
    let a_inf = (GAMMA * P_INF / RHO_INF).sqrt();
    let v_inf = case.mach * a_inf;
    let (u_inf, v_vert) = (v_inf * theta.cos(), -v_inf * theta.sin());
    let t_inf = P_INF / (RHO_INF * R_GAS);
    let freestream = eos.prim_to_cons(&PrimVar::new(RHO_INF, u_inf, v_vert, 0.0, P_INF, t_inf));

    // ── mesh: square cells; height sized so the shock exits the *right* face ──
    // The exact shock slope is known a priori, so the domain is sized (not the
    // answer tuned) to put the wave through the outflow at ~77 % of the box
    // height. That keeps the whole top boundary upstream of the shock, where a
    // prescribed-freestream Dirichlet condition is exact rather than merely
    // tolerable.
    let slope_exact = (exact.beta - theta).tan();
    let ly_target = (1.30 * LX * slope_exact).clamp(0.30 * LX, 1.20 * LX);
    let dx = LX / case.nx as f64;
    let ny = ((ly_target / dx).round() as usize).max(24);
    let ly = ny as f64 * dx;

    let mesh_cfg = UniformMeshConfig {
        nx: case.nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [LX, ly, dx],
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow { rho: RHO_INF, u: u_inf, v: v_vert, w: 0.0, p: P_INF },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        // The wedge surface.
        .with(BoundarySide::YLo, SlipWall)
        // Entirely upstream of the shock by construction: hold the freestream.
        .with(
            BoundarySide::YHi,
            SupersonicInflow { rho: RHO_INF, u: u_inf, v: v_vert, w: 0.0, p: P_INF },
        )
        .with_axis(2, SlipWall);

    println!(
        "bench_oblique_shock  label={}  M={}  theta={} deg  nx={} ny={}  ({} cells)",
        case.label,
        case.mach,
        case.theta_deg,
        case.nx,
        ny,
        case.nx * ny
    );
    println!(
        "  exact: beta = {:.4} deg   p2/p1 = {:.6}  rho2/rho1 = {:.6}  M2 = {:.6}   \
         (theta_max = {:.3} deg at beta = {:.3} deg, theta/theta_max = {:.4})",
        exact.beta.to_degrees(),
        exact.p2_over_p1,
        exact.rho2_over_rho1,
        exact.m2,
        theta_max.to_degrees(),
        beta_detach.to_degrees(),
        theta / theta_max
    );
    println!(
        "  host = {}   arch = {}",
        std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "unknown".into()),
        std::env::consts::ARCH
    );

    // ── assemble: HLLC + minmod MUSCL + TVD-RK3 ──────────────────────────────
    // Hand-wired rather than through `CfdDefaultPlugins` because that bundle's
    // `flux` slot is typed to `FluxPlugin` (1st order) and cannot carry
    // `MusclPlugin`; 1st order smears an oblique shock across far too many cells
    // to measure its angle on an affordable grid.
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |_x| freestream))
        .add_plugins(IdealGasPlugin)
        .add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(MusclPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: case.cfl,
            fixed_dt: None,
            viscous: false,
        }));
    app.prepare();

    // ── march to steady state ────────────────────────────────────────────────
    let t_ft = LX / u_inf; // one domain flow-through time
    let t_start = Instant::now();
    let n_total = {
        let m = app.get_resource_ref::<UniformMesh>().unwrap();
        m.n_cells_total()
    };
    let mut rho_prev: Vec<f64> = vec![0.0; n_total];
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let s = reg.get::<CfdState>().unwrap();
        for (c, u) in s.u.iter().enumerate() {
            rho_prev[c] = u.rho;
        }
    }

    let mut resid0 = f64::NAN;
    #[allow(unused_assignments)]
    let mut resid = f64::NAN;
    // Overwritten by whichever break arm fires; the loop has no normal exit, so
    // this initial value only exists to satisfy the borrow checker.
    #[allow(unused_assignments)]
    let mut stop_reason = "none";
    let mut history: Vec<(u64, f64, f64)> = Vec::new(); // (step, time, resid/resid0)
    let mut nonphysical = false;
    // Lowest relative residual ever seen, and where. For a case that stalls on a
    // limit cycle instead of converging, `resid_min` is the real answer to "how
    // far down does it go", and the final value is just wherever the cycle was
    // when the cap fired.
    let mut resid_min = f64::INFINITY;
    let mut resid_min_step = 0u64;
    // (step, time, beta_deg) sampled during the march, when --beta-every is on.
    let mut beta_history: Vec<(u64, f64, f64)> = Vec::new();

    loop {
        for _ in 0..3 {
            app.run(); // one RK3 substep per call
        }
        let (step, time, dt) = {
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            (ss.step, ss.time, ss.dt)
        };

        let mut sum = 0.0;
        let mut n_loc = 0usize;
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let s = reg.get::<CfdState>().unwrap();
            let [ni, nj, nk] = mesh.dims();
            for k in 0..nk {
                for j in 0..nj {
                    for i in 0..ni {
                        let c = mesh.idx(i, j, k);
                        let r = s.u[c].rho;
                        if !r.is_finite() || r <= 0.0 {
                            nonphysical = true;
                        }
                        let d = (r - rho_prev[c]) / dt;
                        sum += d * d;
                        n_loc += 1;
                        rho_prev[c] = r;
                    }
                }
            }
        }
        resid = (sum / n_loc.max(1) as f64).sqrt();
        if step == 1 {
            resid0 = resid;
        }
        let rel = resid / resid0;
        if rel < resid_min {
            resid_min = rel;
            resid_min_step = step;
        }
        if step % 25 == 0 || step == 1 {
            history.push((step, time, rel));
        }
        if case.beta_every > 0 && (step % case.beta_every == 0 || step == 1) {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let st = reg.get::<CfdState>().unwrap();
            let [ni, nj, _] = mesh.dims();
            let cols: Vec<Vec<f64>> = (0..ni)
                .map(|i| (0..nj).map(|j| st.u[mesh.idx(i, j, 0)].rho).collect())
                .collect();
            if let Some((_, b, _, _, _)) = fit_shock_line(&cols, nj, dx, HALF_WIN, REL_THRESH) {
                beta_history.push((step, time, (theta + b.atan()).to_degrees()));
            }
        }
        if step % 200 == 0 {
            println!(
                "    step {step:7}  t = {:.4e} s ({:.2} flow-throughs)  resid/resid0 = {rel:.3e}  \
                 [{:.0} s elapsed]",
                time,
                time / t_ft,
                t_start.elapsed().as_secs_f64()
            );
        }

        // A non-physical state is a bug, not a result: stop and fail loudly.
        if nonphysical {
            stop_reason = "nonphysical";
            break;
        }
        // THE ONLY STOPPING RULE. No residual target, no flow-through cap, no
        // wall-clock backstop. `rel` above is recorded, printed and published,
        // and deliberately does not appear in this condition.
        if step >= case.steps {
            stop_reason = "fixed_step_budget";
            break;
        }
    }
    let wall_secs = t_start.elapsed().as_secs_f64();
    let (final_step, final_time) = {
        let ss = app.get_resource_ref::<SolverState>().unwrap();
        (ss.step, ss.time)
    };
    history.push((final_step, final_time, resid / resid0));
    println!(
        "  stopped: {stop_reason} after {final_step} RK3 steps, t = {:.4e} s \
         ({:.2} flow-throughs), resid/resid0 = {:.3e}, {wall_secs:.1} s wall",
        final_time,
        final_time / t_ft,
        resid / resid0
    );
    println!(
        "  residual floor: min resid/resid0 = {resid_min:.3e} at step {resid_min_step} \
         (reported, not a stopping criterion)"
    );

    // ── β drift over the last quarter of the budget ──────────────────────────
    //
    // The headline answer to "did the fixed budget steady the shock". β is
    // re-measured from the live field every `--beta-every` steps; the full range
    // of those samples over the final quarter of the run is how much the
    // measured quantity was still moving when the budget ran out. The residual
    // is a proxy for steadiness of the whole field; this is the steadiness of
    // the number actually being gated, which is the one that matters.
    let beta_drift_last_quarter = {
        let cut = (final_step as f64 * 0.75) as u64;
        let tail: Vec<f64> =
            beta_history.iter().filter(|(st, _, _)| *st >= cut).map(|(_, _, b)| *b).collect();
        if tail.len() < 2 {
            f64::NAN
        } else {
            tail.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
                - tail.iter().cloned().fold(f64::INFINITY, f64::min)
        }
    };
    println!(
        "  beta drift over the last quarter of the budget: {:.2e} deg from {} samples",
        beta_drift_last_quarter,
        beta_history.len()
    );

    // ── measure beta from the density gradient ───────────────────────────────
    let (fit_x, fit_y): (Vec<f64>, Vec<f64>);
    let mut rho_field: Vec<Vec<f64>> = Vec::new();
    let mut prim_box: Vec<(f64, f64, f64, f64)> = Vec::new(); // (p, rho, mach, flow angle deg)
    let (a_fit, b_fit, r2);
    // (variable, half_win, rel_thresh, beta_deg, n_columns) for the extraction
    // sensitivity study — see "Where this test is weak" in the README.
    let mut sens: Vec<(&'static str, usize, f64, f64, usize)> = Vec::new();
    {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let s = reg.get::<CfdState>().unwrap();
        let [ni, nj, _] = mesh.dims();
        let col: Vec<Vec<f64>> = (0..ni)
            .map(|i| (0..nj).map(|j| s.u[mesh.idx(i, j, 0)].rho).collect())
            .collect();
        // Pressure columns: a second, independent field to extract the same wave
        // from. ρ and p peak at the same place only if the captured profile is a
        // genuine Rankine-Hugoniot jump, so this is a real cross-check, not a
        // reparameterisation of the same number.
        let pcol: Vec<Vec<f64>> = (0..ni)
            .map(|i| (0..nj).map(|j| eos.cons_to_prim(&s.u[mesh.idx(i, j, 0)]).p).collect())
            .collect();
        let fitted = fit_shock_line(&col, nj, dx, HALF_WIN, REL_THRESH)
            .expect("too few usable columns for the shock fit — the wave is not in the fit window");
        (a_fit, b_fit, r2, fit_x, fit_y) = fitted;

        // ── extraction sensitivity ───────────────────────────────────────────
        // Re-measure β with the detector's two knobs swept, and from pressure
        // instead of density. Anything the detector's settings can move is not
        // evidence about the solver, so the spread is published next to the
        // headline β rather than left for a reader to wonder about.
        {
            let mut measure = |name: &'static str, cols: &Vec<Vec<f64>>, hw: usize, th: f64| {
                if let Some((_, b, _, xs, _)) = fit_shock_line(cols, nj, dx, hw, th) {
                    sens.push((name, hw, th, (theta + b.atan()).to_degrees(), xs.len()));
                }
            };
            for hw in [1usize, 2, 3, 4, 5] {
                measure("rho", &col, hw, REL_THRESH);
            }
            for th in [2.0f64, 8.0, 16.0] {
                measure("rho", &col, HALF_WIN, th);
            }
            for hw in [2usize, 3, 4] {
                measure("p", &pcol, hw, REL_THRESH);
            }
        }

        // ── post-shock sampling box: between the wall and the fitted shock ───
        const BOX_LO: f64 = 0.50;
        const BOX_HI: f64 = 0.80;
        // Keep the top of the box well below the shock so none of its smeared
        // profile leaks in, and skip the first cell row off the wall.
        const BOX_FRAC: f64 = 0.55;
        for i in 0..ni {
            let x = (i as f64 + 0.5) * dx;
            if !(BOX_LO * LX..=BOX_HI * LX).contains(&x) {
                continue;
            }
            let y_shock = a_fit + b_fit * x;
            let j_hi = ((BOX_FRAC * y_shock / dx).floor() as isize - 1).max(0) as usize;
            for j in 1..=j_hi.min(nj - 1) {
                let p = eos.cons_to_prim(&s.u[mesh.idx(i, j, 0)]);
                let vmag = (p.u * p.u + p.v * p.v).sqrt();
                let a = (GAMMA * p.p / p.rho).sqrt();
                prim_box.push((p.p, p.rho, vmag / a, p.v.atan2(p.u).to_degrees()));
            }
        }
        assert!(
            prim_box.len() >= 20,
            "post-shock sampling box holds only {} cells",
            prim_box.len()
        );

        if case.dump_field {
            let sx = (ni / 240).max(1);
            let sy = (nj / 240).max(1);
            for j in (0..nj).step_by(sy) {
                rho_field.push((0..ni).step_by(sx).map(|i| col[i][j]).collect());
            }
            let mut csv = String::new();
            csv.push_str(&format!("# nx={ni} ny={nj} stride_x={sx} stride_y={sy} dx={dx:.12e}\n"));
            for row in &rho_field {
                let cells: Vec<String> = row.iter().map(|v| format!("{v:.6}")).collect();
                csv.push_str(&cells.join(","));
                csv.push('\n');
            }
            let path = format!("{}/field_{}.csv", case.out_dir, case.label);
            std::fs::create_dir_all(&case.out_dir).expect("create out dir");
            std::fs::write(&path, csv).expect("write field csv");
            println!("  wrote {path}");
        }
    }

    let n = prim_box.len() as f64;
    let p_bar = prim_box.iter().map(|t| t.0).sum::<f64>() / n;
    let rho_bar = prim_box.iter().map(|t| t.1).sum::<f64>() / n;
    let m2_bar = prim_box.iter().map(|t| t.2).sum::<f64>() / n;
    let ang_bar = prim_box.iter().map(|t| t.3).sum::<f64>() / n;
    let p_sd = (prim_box.iter().map(|t| (t.0 - p_bar).powi(2)).sum::<f64>() / n).sqrt();

    let beta_meas = (theta + b_fit.atan()).to_degrees();
    let p_ratio = p_bar / P_INF;
    let rho_ratio = rho_bar / RHO_INF;

    let beta_err = beta_meas - exact.beta.to_degrees();
    let rel_err = |m: f64, e: f64| (m - e) / e;

    println!("  measured: beta = {beta_meas:.4} deg  (exact {:.4}, err {beta_err:+.4} deg)", exact.beta.to_degrees());
    println!(
        "            p2/p1 = {p_ratio:.6} ({:+.3} %)   rho2/rho1 = {rho_ratio:.6} ({:+.3} %)   \
         M2 = {m2_bar:.6} ({:+.3} %)",
        100.0 * rel_err(p_ratio, exact.p2_over_p1),
        100.0 * rel_err(rho_ratio, exact.rho2_over_rho1),
        100.0 * rel_err(m2_bar, exact.m2)
    );
    println!(
        "            fit R^2 = {r2:.6} over {} columns; post-shock box {} cells, \
         flow angle {ang_bar:+.3} deg off the wall, p spread {:.3} %",
        fit_x.len(),
        prim_box.len(),
        100.0 * p_sd / p_bar
    );
    let sens_lo = sens.iter().map(|t| t.3).fold(f64::INFINITY, f64::min);
    let sens_hi = sens.iter().map(|t| t.3).fold(f64::NEG_INFINITY, f64::max);
    let sens_spread = if sens.is_empty() { f64::NAN } else { sens_hi - sens_lo };
    println!(
        "            extraction sensitivity: beta over {} detector settings spans \
         {sens_lo:.4}..{sens_hi:.4} deg (spread {sens_spread:.4} deg)",
        sens.len()
    );
    for (name, hw, th, b, n) in &sens {
        println!("              {name:>3} half_win={hw} rel_thresh={th:<4} -> beta = {b:.4} deg ({n} cols)");
    }

    // ── one JSON per case, written the instant the case finishes ─────────────
    std::fs::create_dir_all(&case.out_dir).expect("create out dir");
    let shock_pts: Vec<String> = fit_x
        .iter()
        .zip(&fit_y)
        .map(|(x, y)| format!("[{},{}]", json_num(*x), json_num(*y)))
        .collect();
    let hist: Vec<String> = history
        .iter()
        .map(|(s, t, r)| format!("[{s},{},{}]", json_num(*t), json_num(*r)))
        .collect();
    let json = format!(
        r#"{{
  "label": "{label}",
  "schema": "bench_oblique_shock/2",
  "host": "{host}",
  "arch": "{arch}",
  "scheme": "HLLC + MUSCL(minmod) + TVD-RK3, inviscid",
  "mach": {mach},
  "theta_deg": {theta_deg},
  "theta_max_deg": {theta_max_deg},
  "theta_over_theta_max": {t_over_tmax},
  "nx": {nx},
  "ny": {ny},
  "n_cells": {ncells},
  "dx": {dx},
  "lx": {lx},
  "ly": {ly},
  "cfl": {cfl},
  "steps_budget": {budget},
  "exact": {{
    "beta_deg": {ebeta},
    "mn1": {emn1},
    "p2_over_p1": {ep},
    "rho2_over_rho1": {erho},
    "t2_over_t1": {et},
    "m2": {em2},
    "m2_rotation_route": {em2r}
  }},
  "measured": {{
    "beta_deg": {mbeta},
    "p2_over_p1": {mp},
    "rho2_over_rho1": {mrho},
    "m2": {mm2},
    "post_shock_flow_angle_deg": {mang},
    "post_shock_p_rel_spread": {mspread},
    "shock_fit_r2": {mr2},
    "shock_fit_intercept": {mint},
    "shock_fit_slope": {mslope},
    "shock_fit_columns": {mcols},
    "post_shock_box_cells": {mboxn},
    "beta_deg_extraction_lo": {senslo},
    "beta_deg_extraction_hi": {senshi},
    "beta_deg_extraction_spread": {sensspread}
  }},
  "extraction_sensitivity": [{senstbl}],
  "error": {{
    "beta_deg": {dbeta},
    "p2_over_p1_rel": {dp},
    "rho2_over_rho1_rel": {drho},
    "m2_rel": {dm2}
  }},
  "run": {{
    "stop_reason": "{stop}",
    "steps": {steps},
    "steps_budget": {budget},
    "sim_time": {stime},
    "flow_throughs": {sft},
    "resid_over_resid0": {srel},
    "resid_min_over_resid0": {srmin},
    "resid_min_step": {srminstep},
    "resid0": {sr0},
    "beta_drift_deg_last_quarter": {bdrift},
    "beta_samples": {bnsamp},
    "wall_secs": {swall}
  }},
  "shock_points": [{pts}],
  "beta_history": [{bhist}],
  "residual_history": [{hist}]
}}
"#,
        label = case.label,
        host = std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "unknown".into()),
        arch = std::env::consts::ARCH,
        mach = json_num(case.mach),
        theta_deg = json_num(case.theta_deg),
        theta_max_deg = json_num(theta_max.to_degrees()),
        t_over_tmax = json_num(theta / theta_max),
        nx = case.nx,
        ny = ny,
        ncells = case.nx * ny,
        dx = json_num(dx),
        lx = json_num(LX),
        ly = json_num(ly),
        cfl = json_num(case.cfl),
        budget = case.steps,
        ebeta = json_num(exact.beta.to_degrees()),
        emn1 = json_num(exact.mn1),
        ep = json_num(exact.p2_over_p1),
        erho = json_num(exact.rho2_over_rho1),
        et = json_num(exact.t2_over_t1),
        em2 = json_num(exact.m2),
        em2r = json_num(exact.m2_rotation_route),
        mbeta = json_num(beta_meas),
        mp = json_num(p_ratio),
        mrho = json_num(rho_ratio),
        mm2 = json_num(m2_bar),
        mang = json_num(ang_bar),
        mspread = json_num(p_sd / p_bar),
        mr2 = json_num(r2),
        mint = json_num(a_fit),
        mslope = json_num(b_fit),
        mcols = fit_x.len(),
        mboxn = prim_box.len(),
        senslo = json_num(sens_lo),
        senshi = json_num(sens_hi),
        sensspread = json_num(sens_spread),
        senstbl = sens
            .iter()
            .map(|(name, hw, th, b, n)| format!(
                "{{\"var\":\"{name}\",\"half_win\":{hw},\"rel_thresh\":{},\"beta_deg\":{},\"columns\":{n}}}",
                json_num(*th),
                json_num(*b)
            ))
            .collect::<Vec<_>>()
            .join(","),
        dbeta = json_num(beta_err),
        dp = json_num(rel_err(p_ratio, exact.p2_over_p1)),
        drho = json_num(rel_err(rho_ratio, exact.rho2_over_rho1)),
        dm2 = json_num(rel_err(m2_bar, exact.m2)),
        stop = stop_reason,
        steps = final_step,
        stime = json_num(final_time),
        sft = json_num(final_time / t_ft),
        srel = json_num(resid / resid0),
        srmin = json_num(resid_min),
        srminstep = resid_min_step,
        sr0 = json_num(resid0),
        bdrift = json_num(beta_drift_last_quarter),
        bnsamp = beta_history.len(),
        swall = json_num(wall_secs),
        pts = shock_pts.join(","),
        bhist = beta_history
            .iter()
            .map(|(st, t, b)| format!("[{st},{},{}]", json_num(*t), json_num(*b)))
            .collect::<Vec<_>>()
            .join(","),
        hist = hist.join(","),
    );
    let path = format!("{}/{}.json", case.out_dir, case.label);
    std::fs::write(&path, json).expect("write result json");
    println!("  wrote {path}");

    if nonphysical {
        eprintln!("FAILED: the run went non-physical");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The least-squares fit recovers an exactly-linear ridge's slope.
    #[test]
    fn lsq_recovers_a_line() {
        let xs: Vec<f64> = (0..50).map(|i| i as f64 * 0.01).collect();
        let ys: Vec<f64> = xs.iter().map(|x| 0.125 + 0.6 * x).collect();
        let (a, b, r2) = lsq(&xs, &ys);
        assert!((a - 0.125).abs() < 1e-12 && (b - 0.6).abs() < 1e-12 && (1.0 - r2).abs() < 1e-12);
    }

    /// The column detector finds a synthetic smeared jump to well under a cell:
    /// a tanh profile centred at y0 has a symmetric gradient, so the
    /// gradient-weighted centroid lands on y0.
    #[test]
    fn column_detector_is_subcell() {
        let nj = 80;
        let dy = 1.0 / nj as f64;
        for y0 in [0.31, 0.42, 0.5017, 0.63] {
            let rho = |j: usize| {
                let y = (j as f64 + 0.5) * dy;
                1.0 + 1.5 * (0.5 * (1.0 + ((y0 - y) / (2.0 * dy)).tanh()))
            };
            let y = shock_height_in_column_cfg(&rho, nj, dy, HALF_WIN, REL_THRESH)
                .expect("peak found");
            assert!((y - y0).abs() < 0.35 * dy, "y0 = {y0}, got {y} (dy = {dy})");
        }
    }

    /// A column with no jump at all is rejected rather than reported as a shock.
    #[test]
    fn flat_column_is_rejected() {
        let nj = 60;
        assert!(
            shock_height_in_column_cfg(&|_| 1.0, nj, 1.0 / nj as f64, HALF_WIN, REL_THRESH)
                .is_none()
        );
    }
}
