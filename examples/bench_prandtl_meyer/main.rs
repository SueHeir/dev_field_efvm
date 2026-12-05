//! VALIDATION: centred Prandtl–Meyer expansion fan around a convex corner,
//! gated against the exact centred-expansion solution.
//!
//! This is the expansion-wave half of the supersonic wave pair. The sibling
//! `bench_oblique_shock` gates the compression half (θ–β–M and the oblique-shock
//! jumps) and deliberately left this case out of its scope; it lives here, in its
//! own directory, so the two never share a file.
//!
//! ## Geometry: the corner in the frame of the downstream wall
//!
//! A sharp convex corner turns a Mach-M₁ stream away from itself through θ. The
//! exact solution (Anderson, *Modern Compressible Flow*, 3rd ed., §4.14) is a
//! centred fan: self-similar in the polar angle φ about the corner alone, with a
//! uniform M₁ region above the leading characteristic and a uniform M₂ region
//! below the trailing one.
//!
//! The problem is solved here in the frame of the **downstream** wall, so that
//! wall lies along +x and is an exactly mesh-aligned `Symmetry` plane. The corner
//! sits at the origin, which is the *lower-left corner of the domain*, so the
//! upstream wall — which would be at +θ to the mesh and would therefore have to
//! be staircased — is **outside the domain entirely**. It is not needed: upstream
//! of the leading characteristic the exact solution is uniform M₁ flow parallel
//! to that wall, and a prescribed-freestream Dirichlet condition represents a
//! uniform parallel stream exactly. So the whole left face and, with the box
//! sized as below, the whole top face carry the exact upstream state.
//!
//! ```text
//!              YHi: SupersonicInflow  (exact: entirely upstream of φ_lead)
//!       ┌──────────────────────────────────────────┐
//!  XLo  │ ↗ M₁ at +θ                               │
//!  Super│   ↗            ╲ leading char φ_lead=μ₁+θ│
//!  sonic│     ↗            ╲                       │  XHi:
//!  Inflow    ↗  ↗            ╲   fan               │  Supersonic
//!  (exact│ ↗  ↗   ↗            ╲___                │  Outflow
//!       │↗  ↗  ↗  ↗  ↗ ___---```  trailing char    │
//!       │__-------```         φ_trail = μ₂         │
//!       └──────────────────────────────────────────┘
//!         ↑corner (0,0)   YLo: Symmetry  — the downstream wall
//!                         below φ_trail: uniform M₂ parallel to the wall
//! ```
//!
//! `Ly` is set to `1.25 · Lx · tan(φ_lead)` from the **exact** leading-char
//! angle, so the leading characteristic leaves through the right-hand face at
//! 80 % of the box height and the whole top face stays in undisturbed upstream
//! flow. That sizes the box from the known solution; it does not touch any
//! measurement, every one of which is a reduction of the solver's own field.
//!
//! The initial condition is **uniform upstream flow everywhere** — not the exact
//! fan. The solver has to build the entire expansion out of the boundary data.
//!
//! ## What is measured, and where
//!
//! Everything is measured in an annulus `0.35 Lx ≤ r ≤ 0.75 Lx` about the corner,
//! at least two cell rows off the wall. `r ≥ 0.35 Lx` keeps the corner
//! singularity's smeared neighbourhood out of every sample; `r ≤ 0.75 Lx` keeps a
//! 25 % margin from the outflow.
//!
//! 1. **Downstream Mach number** `M₂`, from `ν(M₂) = ν(M₁) + θ` — Eq. (4.45).
//! 2. **Isentropic ratios across the fan** `p₂/p₁`, `ρ₂/ρ₁` — Eqs. (3.30)/(3.31).
//! 3. **Leading and trailing characteristic angles** `φ_lead = μ₁ + θ`,
//!    `φ_trail = μ₂` — §4.14 item 3 — from threshold crossings of the
//!    radially-averaged pressure profile `p(φ)`, normalised by the solver's *own*
//!    two plateaus so the angle measurement is about where the fan is, not how
//!    deep it is.
//! 4. **Entropy constancy through the fan**: `Δs/c_v = ln[(p/p₁)/(ρ/ρ₁)^γ]`,
//!    which the exact solution holds at zero identically (§4.14 item 5). A
//!    numerically generated entropy rise in an isentropic expansion is the real
//!    defect this case can find, so it is gated, not just reported.
//!
//! and, on a stated set of rays `ξ = (φ−φ_trail)/(φ_lead−φ_trail) ∈
//! {0.10, 0.25, 0.50, 0.75, 0.90}` *through* the fan, the local `M`, `p/p₁`,
//! `ρ/ρ₁` and flow angle against the self-similar exact solution evaluated at
//! each sampled cell's own φ.
//!
//! ## Run strategy
//!
//! One process = one case; the JSON is written the instant the case finishes, so
//! a sweep cut short by a timeout still leaves every completed case on disk.
//! Steady state is detected from the density residual dropping by a stated factor
//! below its first-step value, with a hard per-case wall-clock cap and a
//! flow-through cap as backstops; which one fired is recorded.
//!
//! ```text
//! cargo run --release --bin bench_prandtl_meyer -- \
//!     --label m3_t20 --kind matrix --mach 3 --theta-deg 20 --nx 192 \
//!     --max-secs 1500 --out examples/bench_prandtl_meyer/results
//! ```

mod pm;

use std::time::Instant;

use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter, SolverConfig,
    SolverPlugin, SolverState,
};
use cfd_state::CfdState;
use test_cfd::prelude::*;

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
/// ISA sea-level upstream state. Only *ratios* are gated, so the absolute level
/// is immaterial; a realistic one keeps the printed numbers readable.
const P_INF: f64 = 101_325.0;
const RHO_INF: f64 = 1.225;
/// Streamwise extent of the box. Everything else is derived from it.
const LX: f64 = 1.0;

// ── measurement geometry, fixed before any case was run ──────────────────────
/// Inner radius of the measurement annulus, in units of `Lx`.
const R_LO: f64 = 0.35;
/// Outer radius of the measurement annulus, in units of `Lx`.
const R_HI: f64 = 0.75;
/// Cell rows off the wall skipped in every sample.
const J_SKIP: usize = 2;
/// Plateau windows start this far (in fan widths) outside each characteristic.
const PLATEAU_GAP: f64 = 0.12;
/// Upstream plateau window extends this far (in fan widths) above φ_lead.
const PLATEAU_SPAN: f64 = 0.40;
/// Gated rays through the fan, in normalised fan coordinate ξ.
const RAY_XI: [f64; 5] = [0.10, 0.25, 0.50, 0.75, 0.90];
/// Ray half-width as a fraction of the fan width (floored by a cell-size-based
/// width at coarse resolution, see `ray_half_width`).
const RAY_HALF_FRAC: f64 = 0.04;
/// Pressure thresholds for the characteristic-angle extraction. The first is
/// gated; the others are reported as the sensitivity sweep.
const EDGE_EPS: [f64; 3] = [0.02, 0.01, 0.05];

struct Case {
    label: String,
    kind: String,
    mach: f64,
    theta_deg: f64,
    nx: usize,
    cfl: f64,
    limiter: SlopeLimiter,
    resid_drop: f64,
    max_secs: f64,
    max_ft: f64,
    min_ft: f64,
    out_dir: String,
    dump_field: bool,
}

impl Case {
    fn from_args() -> Self {
        let mut c = Case {
            label: "case".into(),
            kind: "unspecified".into(),
            mach: 3.0,
            theta_deg: 20.0,
            nx: 192,
            cfl: 0.4,
            // Monotonized-central, not minmod: this flow is smooth everywhere
            // except the single corner point, so the more compressive limiter is
            // the right a-priori choice and is what lets the grid ladder show a
            // 2nd-order trend instead of minmod's clipped rate.
            limiter: SlopeLimiter::MonotonizedCentral,
            resid_drop: 1.0e-4,
            max_secs: 900.0,
            max_ft: 10.0,
            min_ft: 2.0,
            out_dir: "examples/bench_prandtl_meyer/results".into(),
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
                next(i)
                    .parse()
                    .unwrap_or_else(|e| panic!("bad number for {}: {e}", args[i]))
            };
            match args[i].as_str() {
                "--label" => {
                    c.label = next(i);
                    i += 2;
                }
                "--kind" => {
                    c.kind = next(i);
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
                "--limiter" => {
                    c.limiter = match next(i).as_str() {
                        "minmod" => SlopeLimiter::Minmod,
                        "mc" | "monotonized-central" => SlopeLimiter::MonotonizedCentral,
                        other => panic!("unknown limiter {other} (minmod | mc)"),
                    };
                    i += 2;
                }
                "--resid-drop" => {
                    c.resid_drop = num(i);
                    i += 2;
                }
                "--max-secs" => {
                    c.max_secs = num(i);
                    i += 2;
                }
                "--max-ft" => {
                    c.max_ft = num(i);
                    i += 2;
                }
                "--min-ft" => {
                    c.min_ft = num(i);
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

// ─── small numeric helpers ───────────────────────────────────────────────────

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

fn rel_spread(v: &[f64]) -> f64 {
    let m = mean(v);
    let sd = (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / v.len() as f64).sqrt();
    if m == 0.0 {
        f64::INFINITY
    } else {
        sd / m.abs()
    }
}

fn json_num(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.10e}")
    } else {
        "null".into()
    }
}

/// One sampled cell, reduced to the quantities every measurement needs, with the
/// exact self-similar solution evaluated at that cell's own φ alongside. Carrying
/// the reference per cell (rather than per bin, or per ray centre) is what lets
/// every reduction below average measured and exact over *identical* cell sets,
/// so neither the finite width of a sampling band nor the φ distribution of the
/// cells inside it can bias a comparison.
#[derive(Clone, Copy)]
struct Sample {
    phi: f64,
    p_over_p1: f64,
    rho_over_rho1: f64,
    mach: f64,
    /// Flow angle in the wall frame, radians.
    angle: f64,
    /// `ln[(p/p₁)/(ρ/ρ₁)^γ]` = Δs/c_v relative to the upstream state.
    ds_over_cv: f64,
    p_exact: f64,
    rho_exact: f64,
    m_exact: f64,
    angle_exact: f64,
}

/// One bin of the radially-averaged φ profile: measured and exact side by side,
/// both averaged over the same cells.
#[derive(Clone, Copy, Default)]
struct Bin {
    phi: f64,
    p: f64,
    p_ex: f64,
    rho: f64,
    rho_ex: f64,
    m: f64,
    m_ex: f64,
    ang: f64,
    ang_ex: f64,
    n: usize,
}

/// Equal-cell-count binning of a φ-sorted sample set. Equal *count* rather than
/// equal width keeps every bin statistically meaningful at every resolution, and
/// lets the φ resolution of the profile improve automatically with the mesh.
fn bin_by_phi(sorted: &[Sample], n_bins: usize) -> Vec<Bin> {
    let n = sorted.len();
    let mut out = Vec::with_capacity(n_bins);
    for b in 0..n_bins {
        let lo = b * n / n_bins;
        let hi = ((b + 1) * n / n_bins).max(lo + 1).min(n);
        if lo >= hi {
            continue;
        }
        let s = &sorted[lo..hi];
        let k = s.len() as f64;
        let avg = |f: fn(&Sample) -> f64| s.iter().map(f).sum::<f64>() / k;
        out.push(Bin {
            phi: avg(|x| x.phi),
            p: avg(|x| x.p_over_p1),
            p_ex: avg(|x| x.p_exact),
            rho: avg(|x| x.rho_over_rho1),
            rho_ex: avg(|x| x.rho_exact),
            m: avg(|x| x.mach),
            m_ex: avg(|x| x.m_exact),
            ang: avg(|x| x.angle),
            ang_ex: avg(|x| x.angle_exact),
            n: s.len(),
        });
    }
    out
}

/// φ at which the normalised pressure profile `q(φ)` first crosses `level`,
/// scanning from the high-φ end downward when `from_high`, else from the low-φ
/// end upward. Linear interpolation between adjacent bin centres. `None` if the
/// profile never crosses.
fn crossing(profile: &[(f64, f64)], level: f64, from_high: bool) -> Option<f64> {
    let n = profile.len();
    if n < 2 {
        return None;
    }
    // profile is sorted ascending in φ.
    let idx: Vec<usize> = if from_high {
        (0..n).rev().collect()
    } else {
        (0..n).collect()
    };
    for w in idx.windows(2) {
        let (a, b) = (profile[w[0]], profile[w[1]]);
        // Walking outward→inward: a is outside the fan, b is further in.
        let crossed = if from_high {
            b.1 <= level && a.1 > level
        } else {
            b.1 >= level && a.1 < level
        };
        if crossed {
            let (qa, qb) = (a.1, b.1);
            if (qb - qa).abs() < 1e-300 {
                return Some(b.0);
            }
            let t = (level - qa) / (qb - qa);
            return Some(a.0 + t * (b.0 - a.0));
        }
    }
    None
}

fn main() {
    let case = Case::from_args();
    let theta = case.theta_deg.to_radians();

    // ── exact reference, computed before anything is run ─────────────────────
    let fan = pm::fan(case.mach, theta, GAMMA).unwrap_or_else(|| {
        panic!(
            "no steady expansion: theta = {:.3} deg exceeds nu_max - nu(M1) = {:.3} deg at M1 = {}",
            case.theta_deg,
            (pm::nu_max(GAMMA) - pm::nu(case.mach, GAMMA)).to_degrees(),
            case.mach
        )
    });
    let width = fan.width();

    // ── upstream state, at +theta to the mesh-aligned downstream wall ────────
    let eos = IdealGas::air();
    let a_inf = (GAMMA * P_INF / RHO_INF).sqrt();
    let v_inf = case.mach * a_inf;
    let (u_inf, w_inf) = (v_inf * theta.cos(), v_inf * theta.sin());
    let t_inf = P_INF / (RHO_INF * R_GAS);
    let upstream = eos.prim_to_cons(&PrimVar::new(RHO_INF, u_inf, w_inf, 0.0, P_INF, t_inf));

    // ── mesh: square cells; height sized so the leading char exits through XHi ──
    let dx = LX / case.nx as f64;
    let ly_target = 1.25 * LX * fan.phi_lead.tan();
    let ny = ((ly_target / dx).round() as usize).max(24);
    let ly = ny as f64 * dx;
    assert!(
        ly > LX * fan.phi_lead.tan() + 2.0 * dx,
        "box too short: the leading characteristic would cut the top boundary, where the \
         prescribed upstream state is no longer exact (ly = {ly}, need > {})",
        LX * fan.phi_lead.tan()
    );

    let mesh_cfg = UniformMeshConfig {
        nx: case.nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [LX, ly, dx],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let inflow = || SupersonicInflow {
        rho: RHO_INF,
        u: u_inf,
        v: w_inf,
        w: 0.0,
        p: P_INF,
    };
    let bcs = BoundaryRegistry::default()
        // Entirely upstream of the leading characteristic: exact.
        .with(BoundarySide::XLo, inflow())
        .with(BoundarySide::YHi, inflow())
        // Supersonic everywhere (normal Mach >= M1 cos(theta) > 1).
        .with(BoundarySide::XHi, SupersonicOutflow)
        // The downstream wall, exactly mesh-aligned.
        .with(BoundarySide::YLo, Symmetry)
        .with_axis(2, Symmetry);

    println!(
        "bench_prandtl_meyer  label={}  kind={}  M1={}  theta={} deg  nx={} ny={}  ({} cells)  \
         limiter={:?}",
        case.label,
        case.kind,
        case.mach,
        case.theta_deg,
        case.nx,
        ny,
        case.nx * ny,
        case.limiter
    );
    println!(
        "  exact: M2 = {:.6}  p2/p1 = {:.6}  rho2/rho1 = {:.6}  T2/T1 = {:.6}",
        fan.m2, fan.p2_over_p1, fan.rho2_over_rho1, fan.t2_over_t1
    );
    println!(
        "         nu1 = {:.4} deg  nu2 = {:.4} deg  phi_lead = {:.4} deg  phi_trail = {:.4} deg  \
         (fan width {:.4} deg; max turn at this M1 is {:.3} deg)",
        fan.nu1.to_degrees(),
        fan.nu2.to_degrees(),
        fan.phi_lead.to_degrees(),
        fan.phi_trail.to_degrees(),
        width.to_degrees(),
        (pm::nu_max(GAMMA) - fan.nu1).to_degrees()
    );
    println!(
        "  host = {}   arch = {}",
        std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "unknown".into()),
        std::env::consts::ARCH
    );

    // ── assemble: HLLC + MUSCL + TVD-RK3, inviscid ───────────────────────────
    // Hand-wired rather than through `CfdDefaultPlugins`, whose `flux` slot is
    // typed to the 1st-order `FluxPlugin` and cannot carry `MusclPlugin`.
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |_x| upstream))
        .add_plugins(IdealGasPlugin)
        .add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(case.limiter))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: case.cfl,
            fixed_dt: None,
            viscous: false,
        }));
    app.prepare();

    // ── march to steady state ────────────────────────────────────────────────
    // Two residuals are tracked. `resid_all` is over every owned cell. `resid_core`
    // excludes a disk of 8 cells around the corner, because the corner is a
    // genuine singularity of the exact solution: the cell containing it cannot
    // reach a steady state on any mesh, and on the sibling oblique-shock case
    // exactly that one cell held the global residual on a plateau until the
    // wall-clock cap fired. The convergence test is on `resid_core`; `resid_all`
    // is recorded next to it so the plateau stays visible.
    let t_ft = LX / u_inf;
    let r_core = 8.0 * dx;
    let t_start = Instant::now();
    let n_total = app
        .get_resource_ref::<UniformMesh>()
        .unwrap()
        .n_cells_total();
    let mut rho_prev: Vec<f64> = vec![0.0; n_total];
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let s = reg.get::<CfdState>().unwrap();
        for (c, u) in s.u.iter().enumerate() {
            rho_prev[c] = u.rho;
        }
    }

    let (mut r0_all, mut r0_core) = (f64::NAN, f64::NAN);
    #[allow(unused_assignments)]
    let (mut resid_all, mut resid_core) = (f64::NAN, f64::NAN);
    #[allow(unused_assignments)]
    let mut stop_reason = "max_flow_through";
    let mut history: Vec<(u64, f64, f64, f64)> = Vec::new();
    let mut nonphysical = false;

    loop {
        for _ in 0..3 {
            app.run(); // one RK3 substage per call
        }
        let (step, time, dt) = {
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            (ss.step, ss.time, ss.dt)
        };

        let (mut sum_all, mut n_all, mut sum_core, mut n_core) = (0.0, 0usize, 0.0, 0usize);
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
                        rho_prev[c] = r;
                        sum_all += d * d;
                        n_all += 1;
                        let xc = mesh.cell_centroid(c);
                        if xc[0] * xc[0] + xc[1] * xc[1] > r_core * r_core {
                            sum_core += d * d;
                            n_core += 1;
                        }
                    }
                }
            }
        }
        resid_all = (sum_all / n_all.max(1) as f64).sqrt();
        resid_core = (sum_core / n_core.max(1) as f64).sqrt();
        if step == 1 {
            r0_all = resid_all;
            r0_core = resid_core;
        }
        let (rel_all, rel_core) = (resid_all / r0_all, resid_core / r0_core);
        if step % 25 == 0 || step == 1 {
            history.push((step, time, rel_all, rel_core));
        }
        if step % 250 == 0 {
            println!(
                "    step {step:7}  t = {:.4e} s ({:.2} ft)  resid_core/0 = {rel_core:.3e}  \
                 resid_all/0 = {rel_all:.3e}  [{:.0} s]",
                time,
                time / t_ft,
                t_start.elapsed().as_secs_f64()
            );
        }

        if nonphysical {
            stop_reason = "nonphysical";
            break;
        }
        if time >= case.min_ft * t_ft && rel_core <= case.resid_drop {
            stop_reason = "residual_converged";
            break;
        }
        if t_start.elapsed().as_secs_f64() >= case.max_secs {
            stop_reason = "wall_clock_cap";
            break;
        }
        if time >= case.max_ft * t_ft {
            stop_reason = "max_flow_through";
            break;
        }
    }
    let wall_secs = t_start.elapsed().as_secs_f64();
    let (final_step, final_time) = {
        let ss = app.get_resource_ref::<SolverState>().unwrap();
        (ss.step, ss.time)
    };
    history.push((
        final_step,
        final_time,
        resid_all / r0_all,
        resid_core / r0_core,
    ));
    println!(
        "  stopped: {stop_reason} after {final_step} steps, t = {:.4e} s ({:.2} ft), \
         resid_core/0 = {:.3e}, resid_all/0 = {:.3e}, {wall_secs:.1} s wall",
        final_time,
        final_time / t_ft,
        resid_core / r0_core,
        resid_all / r0_all
    );

    // ── collect polar samples from the measurement annulus ───────────────────
    let mut samples: Vec<Sample> = Vec::new();
    let mut field_csv: Option<String> = None;
    {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let s = reg.get::<CfdState>().unwrap();
        let [ni, nj, _] = mesh.dims();
        for j in J_SKIP..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, 0);
                let xc = mesh.cell_centroid(c);
                let r = (xc[0] * xc[0] + xc[1] * xc[1]).sqrt();
                // Equivalent to `r < lo || r > hi` for the finite `r` a
                // centroid radius always is; rewritten only to satisfy
                // `clippy::manual_range_contains`, which the CI gate enforces.
                if !(R_LO * LX..=R_HI * LX).contains(&r) {
                    continue;
                }
                let p = eos.cons_to_prim(&s.u[c]);
                let a = (GAMMA * p.p / p.rho).sqrt();
                let vmag = (p.u * p.u + p.v * p.v).sqrt();
                let (pr, rr) = (p.p / P_INF, p.rho / RHO_INF);
                let phi = xc[1].atan2(xc[0]);
                let ex = pm::state_on_ray(&fan, phi);
                samples.push(Sample {
                    phi,
                    p_over_p1: pr,
                    rho_over_rho1: rr,
                    mach: vmag / a,
                    angle: p.v.atan2(p.u),
                    ds_over_cv: (pr / rr.powf(GAMMA)).ln(),
                    p_exact: ex.p_over_p1,
                    rho_exact: ex.rho_over_rho1,
                    m_exact: ex.m,
                    angle_exact: ex.flow_angle,
                });
            }
        }
        assert!(
            samples.len() >= 200,
            "only {} cells in the measurement annulus — the mesh is too coarse for this geometry",
            samples.len()
        );

        if case.dump_field {
            // Coarsen to <= ~140 points per axis: enough for the committed field
            // plot, small enough that the CSV is a sane thing to keep in git.
            let sx = ni.div_ceil(140).max(1);
            let sy = nj.div_ceil(140).max(1);
            let mut csv = format!(
                "# nx={ni} ny={nj} stride_x={sx} stride_y={sy} dx={dx:.12e} lx={lx:.12e} ly={ly:.12e}\n# rows: j ascending; columns: i ascending; value = p/p1\n",
                lx = LX
            );
            for j in (0..nj).step_by(sy) {
                let row: Vec<String> = (0..ni)
                    .step_by(sx)
                    .map(|i| format!("{:.6}", eos.pressure(&s.u[mesh.idx(i, j, 0)]) / P_INF))
                    .collect();
                csv.push_str(&row.join(","));
                csv.push('\n');
            }
            field_csv = Some(csv);
        }
    }
    samples.sort_by(|a, b| a.phi.partial_cmp(&b.phi).unwrap());

    // ── plateau windows, placed by the exact characteristic angles ───────────
    let up: Vec<Sample> = samples
        .iter()
        .copied()
        .filter(|s| {
            s.phi >= fan.phi_lead + PLATEAU_GAP * width
                && s.phi <= fan.phi_lead + PLATEAU_SPAN * width
        })
        .collect();
    let dn: Vec<Sample> = samples
        .iter()
        .copied()
        .filter(|s| s.phi <= fan.phi_trail - PLATEAU_GAP * width)
        .collect();
    assert!(
        up.len() >= 20,
        "upstream plateau window holds only {} cells",
        up.len()
    );
    assert!(
        dn.len() >= 20,
        "downstream plateau window holds only {} cells — the uniform wedge below \
         phi_trail = {:.3} deg is too thin at nx = {}",
        dn.len(),
        fan.phi_trail.to_degrees(),
        case.nx
    );

    let reduce = |v: &[Sample]| {
        let ps: Vec<f64> = v.iter().map(|s| s.p_over_p1).collect();
        let rs: Vec<f64> = v.iter().map(|s| s.rho_over_rho1).collect();
        let ms: Vec<f64> = v.iter().map(|s| s.mach).collect();
        let an: Vec<f64> = v.iter().map(|s| s.angle).collect();
        (mean(&ps), mean(&rs), mean(&ms), mean(&an), rel_spread(&ps))
    };
    let (p_up, rho_up, m_up, ang_up, spread_up) = reduce(&up);
    let (p_dn, rho_dn, m_dn, ang_dn, spread_dn) = reduce(&dn);

    // ── characteristic angles from the normalised pressure profile ───────────
    //
    // A plain `p` threshold crossing is a BIASED estimator of a characteristic
    // angle, and badly so: the exact p(φ) leaves each plateau with a finite
    // slope, so the ε-level is crossed a finite distance *inside* the fan even
    // with no numerical error at all. On the M1 = 3, θ = 20° fan that bias is
    // 1.2° at the trailing characteristic — comparable to the whole band this
    // benchmark would like to gate. So the estimator is applied **identically to
    // the exact profile**, averaged over the very same cells and binned the same
    // way, and the gated error is `measured − exact-estimator`. The bias cancels
    // to the extent that it is a property of the estimator rather than of the
    // solution, which is exactly what we want; what survives is the real
    // smearing of the fan edge by the discretization. The raw bias
    // (`exact_estimator − true characteristic`) is reported too, so nothing is
    // hidden: see `chars.*.bias_deg` in the JSON.
    let n_bins = (samples.len() / 40).clamp(24, 600);
    let bins = bin_by_phi(&samples, n_bins);
    let q_meas: Vec<(f64, f64)> = bins
        .iter()
        .map(|b| (b.phi, (b.p - p_dn) / (p_up - p_dn)))
        .collect();
    let q_exact: Vec<(f64, f64)> = bins
        .iter()
        .map(|b| (b.phi, (b.p_ex - fan.p2_over_p1) / (1.0 - fan.p2_over_p1)))
        .collect();
    let mut phi_lead_meas = [f64::NAN; 3];
    let mut phi_trail_meas = [f64::NAN; 3];
    let mut phi_lead_ref = [f64::NAN; 3];
    let mut phi_trail_ref = [f64::NAN; 3];
    for (e, eps) in EDGE_EPS.iter().enumerate() {
        phi_lead_meas[e] = crossing(&q_meas, 1.0 - eps, true).unwrap_or(f64::NAN);
        phi_trail_meas[e] = crossing(&q_meas, *eps, false).unwrap_or(f64::NAN);
        phi_lead_ref[e] = crossing(&q_exact, 1.0 - eps, true).unwrap_or(f64::NAN);
        phi_trail_ref[e] = crossing(&q_exact, *eps, false).unwrap_or(f64::NAN);
    }

    // ── ray samples through the fan ──────────────────────────────────────────
    // Half-width is the larger of a fixed fraction of the fan and ~1.5 cells seen
    // from mid-annulus, so a coarse ladder level still gets a usable sample. The
    // comparison is against the exact solution evaluated at each cell's own φ, so
    // widening the band adds no bias, only averaging.
    let ray_half = (RAY_HALF_FRAC * width).max(1.5 * dx / (0.5 * (R_LO + R_HI) * LX));
    struct Ray {
        xi: f64,
        phi: f64,
        n: usize,
        m_meas: f64,
        m_exact: f64,
        p_meas: f64,
        p_exact: f64,
        rho_meas: f64,
        rho_exact: f64,
        ang_meas: f64,
        ang_exact: f64,
        m_rms_rel: f64,
    }
    let mut rays: Vec<Ray> = Vec::new();
    for &xi in RAY_XI.iter() {
        let phi_k = fan.phi_of_xi(xi);
        let band: Vec<Sample> = samples
            .iter()
            .copied()
            .filter(|s| (s.phi - phi_k).abs() <= ray_half)
            .collect();
        assert!(
            band.len() >= 15,
            "ray xi = {xi} (phi = {:.3} deg) holds only {} cells",
            phi_k.to_degrees(),
            band.len()
        );
        let n = band.len() as f64;
        let m_rms_rel = (band
            .iter()
            .map(|s| ((s.mach - s.m_exact) / s.m_exact).powi(2))
            .sum::<f64>()
            / n)
            .sqrt();
        let avg = |f: fn(&Sample) -> f64| band.iter().map(f).sum::<f64>() / n;
        rays.push(Ray {
            xi,
            phi: phi_k,
            n: band.len(),
            m_meas: avg(|s| s.mach),
            m_exact: avg(|s| s.m_exact),
            p_meas: avg(|s| s.p_over_p1),
            p_exact: avg(|s| s.p_exact),
            rho_meas: avg(|s| s.rho_over_rho1),
            rho_exact: avg(|s| s.rho_exact),
            ang_meas: avg(|s| s.angle),
            ang_exact: avg(|s| s.angle_exact),
            m_rms_rel,
        });
    }

    // ── entropy: inside the fan, and over the whole annulus ──────────────────
    let in_fan: Vec<f64> = samples
        .iter()
        .filter(|s| s.phi >= fan.phi_trail && s.phi <= fan.phi_lead)
        .map(|s| s.ds_over_cv)
        .collect();
    assert!(
        in_fan.len() >= 50,
        "only {} cells inside the fan",
        in_fan.len()
    );
    let stat = |v: &[f64]| {
        let n = v.len() as f64;
        (
            v.iter().fold(0.0f64, |a, x| a.max(x.abs())),
            (v.iter().map(|x| x * x).sum::<f64>() / n).sqrt(),
            v.iter().sum::<f64>() / n,
        )
    };
    let (ds_fan_max, ds_fan_rms, ds_fan_mean) = stat(&in_fan);
    let all_ds: Vec<f64> = samples.iter().map(|s| s.ds_over_cv).collect();
    let (ds_all_max, ds_all_rms, _) = stat(&all_ds);
    let dn_ds: Vec<f64> = dn.iter().map(|s| s.ds_over_cv).collect();
    let (ds_dn_max, ds_dn_rms, ds_dn_mean) = stat(&dn_ds);

    // ── report ───────────────────────────────────────────────────────────────
    let rel = |m: f64, e: f64| (m - e) / e;
    println!(
        "  downstream ({} cells, p spread {:.3} %): M2 = {m_dn:.6} ({:+.3} %)  \
         p2/p1 = {p_dn:.6} ({:+.3} %)  rho2/rho1 = {rho_dn:.6} ({:+.3} %)  angle {:+.4} deg",
        dn.len(),
        100.0 * spread_dn,
        100.0 * rel(m_dn, fan.m2),
        100.0 * rel(p_dn, fan.p2_over_p1),
        100.0 * rel(rho_dn, fan.rho2_over_rho1),
        ang_dn.to_degrees()
    );
    println!(
        "  upstream   ({} cells, p spread {:.3} %): M1 = {m_up:.6} ({:+.3} %)  \
         p/p1 = {p_up:.6} ({:+.4} %)  rho/rho1 = {rho_up:.6} ({:+.4} %)  angle {:+.4} deg \
         (exact {:+.4})",
        up.len(),
        100.0 * spread_up,
        100.0 * rel(m_up, fan.m1),
        100.0 * (p_up - 1.0),
        100.0 * (rho_up - 1.0),
        ang_up.to_degrees(),
        case.theta_deg
    );
    for (e, eps) in EDGE_EPS.iter().enumerate() {
        println!(
            "  chars @ eps = {eps:.2}: phi_lead  {:.4} deg  err {:+.4} deg  \
             (estimator ref {:.4}, true {:.4}, bias {:+.4})",
            phi_lead_meas[e].to_degrees(),
            (phi_lead_meas[e] - phi_lead_ref[e]).to_degrees(),
            phi_lead_ref[e].to_degrees(),
            fan.phi_lead.to_degrees(),
            (phi_lead_ref[e] - fan.phi_lead).to_degrees()
        );
        println!(
            "                      phi_trail {:.4} deg  err {:+.4} deg  \
             (estimator ref {:.4}, true {:.4}, bias {:+.4})",
            phi_trail_meas[e].to_degrees(),
            (phi_trail_meas[e] - phi_trail_ref[e]).to_degrees(),
            phi_trail_ref[e].to_degrees(),
            fan.phi_trail.to_degrees(),
            (phi_trail_ref[e] - fan.phi_trail).to_degrees()
        );
    }
    for r in &rays {
        println!(
            "  ray xi = {:.2} (phi {:.3} deg, {} cells): M {:.5} vs {:.5} ({:+.3} %, rms {:.3} %)  \
             p {:+.3} %  rho {:+.3} %  angle {:+.4} deg",
            r.xi,
            r.phi.to_degrees(),
            r.n,
            r.m_meas,
            r.m_exact,
            100.0 * rel(r.m_meas, r.m_exact),
            100.0 * r.m_rms_rel,
            100.0 * rel(r.p_meas, r.p_exact),
            100.0 * rel(r.rho_meas, r.rho_exact),
            (r.ang_meas - r.ang_exact).to_degrees()
        );
    }
    println!(
        "  entropy |ds/cv|: fan max {ds_fan_max:.4e} rms {ds_fan_rms:.4e} mean {ds_fan_mean:+.4e};  \
         downstream max {ds_dn_max:.4e} rms {ds_dn_rms:.4e} mean {ds_dn_mean:+.4e};  \
         annulus max {ds_all_max:.4e} rms {ds_all_rms:.4e}"
    );

    // ── one JSON per case, written the instant the case finishes ─────────────
    std::fs::create_dir_all(&case.out_dir).expect("create out dir");
    let hist: Vec<String> = history
        .iter()
        .map(|(s, t, a, c)| format!("[{s},{},{},{}]", json_num(*t), json_num(*a), json_num(*c)))
        .collect();
    let prof: Vec<String> = bins
        .iter()
        .map(|b| {
            format!(
                "[{},{},{},{},{},{},{},{},{},{},{}]",
                json_num(b.phi.to_degrees()),
                json_num(fan.xi_of_phi(b.phi)),
                json_num(b.p),
                json_num(b.p_ex),
                json_num(b.rho),
                json_num(b.rho_ex),
                json_num(b.m),
                json_num(b.m_ex),
                json_num(b.ang.to_degrees()),
                json_num(b.ang_ex.to_degrees()),
                b.n
            )
        })
        .collect();
    let ray_json: Vec<String> = rays
        .iter()
        .map(|r| {
            let (ap, ar) = pm::isentropic_sensitivity(r.m_exact, GAMMA);
            format!(
                concat!(
                    r#"{{"xi": {}, "phi_deg": {}, "cells": {}, "m_meas": {}, "m_exact": {},"#,
                    r#" "m_rel": {}, "m_rms_rel": {}, "p_meas": {}, "p_exact": {}, "p_rel": {},"#,
                    r#" "rho_meas": {}, "rho_exact": {}, "rho_rel": {},"#,
                    r#" "angle_meas_deg": {}, "angle_exact_deg": {},"#,
                    r#" "sens_p": {}, "sens_rho": {}}}"#
                ),
                json_num(r.xi),
                json_num(r.phi.to_degrees()),
                r.n,
                json_num(r.m_meas),
                json_num(r.m_exact),
                json_num(rel(r.m_meas, r.m_exact)),
                json_num(r.m_rms_rel),
                json_num(r.p_meas),
                json_num(r.p_exact),
                json_num(rel(r.p_meas, r.p_exact)),
                json_num(r.rho_meas),
                json_num(r.rho_exact),
                json_num(rel(r.rho_meas, r.rho_exact)),
                json_num(r.ang_meas.to_degrees()),
                json_num(r.ang_exact.to_degrees()),
                json_num(ap),
                json_num(ar)
            )
        })
        .collect();
    let edge = |meas: &[f64; 3], refs: &[f64; 3], exact: f64| -> String {
        let items: Vec<String> = EDGE_EPS
            .iter()
            .enumerate()
            .map(|(e, eps)| {
                format!(
                    concat!(
                        r#"{{"eps": {}, "phi_deg": {}, "phi_ref_deg": {},"#,
                        r#" "err_deg": {}, "bias_deg": {}, "raw_err_deg": {}}}"#
                    ),
                    json_num(*eps),
                    json_num(meas[e].to_degrees()),
                    json_num(refs[e].to_degrees()),
                    json_num((meas[e] - refs[e]).to_degrees()),
                    json_num((refs[e] - exact).to_degrees()),
                    json_num((meas[e] - exact).to_degrees())
                )
            })
            .collect();
        format!("[{}]", items.join(","))
    };

    let json = format!(
        r#"{{
  "label": "{label}",
  "kind": "{kind}",
  "schema": "bench_prandtl_meyer/1",
  "host": "{host}",
  "arch": "{arch}",
  "scheme": "HLLC + MUSCL({limiter:?}) + TVD-RK3, inviscid",
  "gamma": {gamma},
  "mach": {mach},
  "theta_deg": {theta_deg},
  "nx": {nx},
  "ny": {ny},
  "n_cells": {ncells},
  "dx": {dx},
  "lx": {lx},
  "ly": {ly},
  "cfl": {cfl},
  "resid_drop_target": {rd},
  "max_secs": {maxs},
  "annulus": {{"r_lo": {rlo}, "r_hi": {rhi}, "j_skip": {jskip}, "cells": {nsamp},
               "ray_half_width_deg": {rayhw}, "phi_bins": {nbins}}},
  "exact": {{
    "nu1_deg": {enu1}, "nu2_deg": {enu2}, "m2": {em2},
    "p2_over_p1": {ep}, "rho2_over_rho1": {erho}, "t2_over_t1": {et},
    "mu1_deg": {emu1}, "mu2_deg": {emu2},
    "phi_lead_deg": {eplead}, "phi_trail_deg": {eptrail}, "fan_width_deg": {ewidth},
    "max_turn_deg": {emaxturn}
  }},
  "downstream": {{
    "cells": {ndn}, "m2": {mdn}, "p2_over_p1": {pdn}, "rho2_over_rho1": {rdn},
    "flow_angle_deg": {adn}, "p_rel_spread": {sdn},
    "m2_rel": {dm2}, "p2_rel": {dp2}, "rho2_rel": {dr2},
    "ds_over_cv_max": {dsdnmax}, "ds_over_cv_rms": {dsdnrms}, "ds_over_cv_mean": {dsdnmean}
  }},
  "upstream": {{
    "cells": {nup}, "m1": {mup}, "p_over_p1": {pup}, "rho_over_rho1": {rup},
    "flow_angle_deg": {aup}, "p_rel_spread": {sup},
    "m1_rel": {dm1}, "p_rel": {dpu}, "rho_rel": {dru}, "angle_err_deg": {dau}
  }},
  "chars": {{"lead": {clead}, "trail": {ctrail}}},
  "rays": [{rays}],
  "entropy": {{
    "fan_max": {dsfmax}, "fan_rms": {dsfrms}, "fan_mean": {dsfmean},
    "annulus_max": {dsamax}, "annulus_rms": {dsarms}
  }},
  "run": {{
    "stop_reason": "{stop}", "steps": {steps}, "sim_time": {stime},
    "flow_throughs": {sft}, "resid_all_over_r0": {sra}, "resid_core_over_r0": {src},
    "resid0_all": {sr0a}, "resid0_core": {sr0c}, "wall_secs": {swall}
  }},
  "phi_profile_header": ["phi_deg", "xi", "p_meas", "p_exact", "rho_meas", "rho_exact",
                         "m_meas", "m_exact", "angle_meas_deg", "angle_exact_deg", "cells"],
  "phi_profile": [{prof}],
  "residual_history_header": ["step", "time", "resid_all_over_r0", "resid_core_over_r0"],
  "residual_history": [{hist}]
}}
"#,
        label = case.label,
        kind = case.kind,
        host = std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "unknown".into()),
        arch = std::env::consts::ARCH,
        limiter = case.limiter,
        gamma = json_num(GAMMA),
        mach = json_num(case.mach),
        theta_deg = json_num(case.theta_deg),
        nx = case.nx,
        ny = ny,
        ncells = case.nx * ny,
        dx = json_num(dx),
        lx = json_num(LX),
        ly = json_num(ly),
        cfl = json_num(case.cfl),
        rd = json_num(case.resid_drop),
        maxs = json_num(case.max_secs),
        rlo = json_num(R_LO * LX),
        rhi = json_num(R_HI * LX),
        jskip = J_SKIP,
        nsamp = samples.len(),
        rayhw = json_num(ray_half.to_degrees()),
        nbins = bins.len(),
        enu1 = json_num(fan.nu1.to_degrees()),
        enu2 = json_num(fan.nu2.to_degrees()),
        em2 = json_num(fan.m2),
        ep = json_num(fan.p2_over_p1),
        erho = json_num(fan.rho2_over_rho1),
        et = json_num(fan.t2_over_t1),
        emu1 = json_num(fan.mu1.to_degrees()),
        emu2 = json_num(fan.mu2.to_degrees()),
        eplead = json_num(fan.phi_lead.to_degrees()),
        eptrail = json_num(fan.phi_trail.to_degrees()),
        ewidth = json_num(width.to_degrees()),
        emaxturn = json_num((pm::nu_max(GAMMA) - fan.nu1).to_degrees()),
        ndn = dn.len(),
        mdn = json_num(m_dn),
        pdn = json_num(p_dn),
        rdn = json_num(rho_dn),
        adn = json_num(ang_dn.to_degrees()),
        sdn = json_num(spread_dn),
        dm2 = json_num(rel(m_dn, fan.m2)),
        dp2 = json_num(rel(p_dn, fan.p2_over_p1)),
        dr2 = json_num(rel(rho_dn, fan.rho2_over_rho1)),
        dsdnmax = json_num(ds_dn_max),
        dsdnrms = json_num(ds_dn_rms),
        dsdnmean = json_num(ds_dn_mean),
        nup = up.len(),
        mup = json_num(m_up),
        pup = json_num(p_up),
        rup = json_num(rho_up),
        aup = json_num(ang_up.to_degrees()),
        sup = json_num(spread_up),
        dm1 = json_num(rel(m_up, fan.m1)),
        dpu = json_num(p_up - 1.0),
        dru = json_num(rho_up - 1.0),
        dau = json_num((ang_up - theta).to_degrees()),
        clead = edge(&phi_lead_meas, &phi_lead_ref, fan.phi_lead),
        ctrail = edge(&phi_trail_meas, &phi_trail_ref, fan.phi_trail),
        rays = ray_json.join(","),
        dsfmax = json_num(ds_fan_max),
        dsfrms = json_num(ds_fan_rms),
        dsfmean = json_num(ds_fan_mean),
        dsamax = json_num(ds_all_max),
        dsarms = json_num(ds_all_rms),
        stop = stop_reason,
        steps = final_step,
        stime = json_num(final_time),
        sft = json_num(final_time / t_ft),
        sra = json_num(resid_all / r0_all),
        src = json_num(resid_core / r0_core),
        sr0a = json_num(r0_all),
        sr0c = json_num(r0_core),
        swall = json_num(wall_secs),
        prof = prof.join(","),
        hist = hist.join(","),
    );
    let path = format!("{}/{}.json", case.out_dir, case.label);
    std::fs::write(&path, json).expect("write result json");
    println!("  wrote {path}");
    if let Some(csv) = field_csv {
        let p = format!("{}/field_{}.csv", case.out_dir, case.label);
        std::fs::write(&p, csv).expect("write field csv");
        println!("  wrote {p}");
    }

    if nonphysical {
        eprintln!("FAILED: the run went non-physical");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Equal-count binning preserves the φ ordering and loses no cells.
    #[test]
    fn binning_is_ordered_and_complete() {
        let n = 517;
        let v: Vec<Sample> = (0..n)
            .map(|i| Sample {
                phi: i as f64 * 0.001,
                p_over_p1: 1.0 - i as f64 / n as f64,
                rho_over_rho1: 1.0,
                mach: 2.0,
                angle: 0.0,
                ds_over_cv: 0.0,
                p_exact: 1.0,
                rho_exact: 1.0,
                m_exact: 2.0,
                angle_exact: 0.0,
            })
            .collect();
        let b = bin_by_phi(&v, 37);
        assert_eq!(b.len(), 37);
        assert_eq!(b.iter().map(|x| x.n).sum::<usize>(), n);
        for w in b.windows(2) {
            assert!(w[1].phi > w[0].phi);
        }
    }

    /// The threshold crossing recovers a known edge of a synthetic smeared
    /// profile to well under the bin spacing, from both ends.
    #[test]
    fn crossing_locates_a_synthetic_edge() {
        // q = 1 above phi0, 0 below, smeared over w; scan down from high phi for
        // the 1 - eps crossing and up from low phi for the eps crossing.
        let (phi0, w) = (0.70_f64, 0.01_f64);
        let prof: Vec<(f64, f64)> = (0..400)
            .map(|i| {
                let phi = 0.4 + i as f64 * 0.002;
                (phi, 0.5 * (1.0 + ((phi - phi0) / w).tanh()))
            })
            .collect();
        // tanh reaches 1-eps at (phi-phi0)/w = atanh(1-2eps)
        for eps in [0.02_f64, 0.05] {
            let hi = crossing(&prof, 1.0 - eps, true).unwrap();
            let want_hi = phi0 + w * (1.0 - 2.0 * eps).atanh();
            assert!((hi - want_hi).abs() < 0.002, "eps {eps}: {hi} vs {want_hi}");
            let lo = crossing(&prof, eps, false).unwrap();
            let want_lo = phi0 - w * (1.0 - 2.0 * eps).atanh();
            assert!((lo - want_lo).abs() < 0.002, "eps {eps}: {lo} vs {want_lo}");
        }
    }

    /// A flat profile has no edge at all and must return `None` rather than an
    /// arbitrary angle.
    #[test]
    fn crossing_rejects_a_flat_profile() {
        let prof: Vec<(f64, f64)> = (0..100).map(|i| (i as f64 * 0.01, 1.0)).collect();
        assert!(crossing(&prof, 0.98, true).is_none());
        assert!(crossing(&prof, 0.02, false).is_none());
    }

    /// Build a synthetic sample set on a φ grid from the exact fan, optionally
    /// smeared in φ by a box kernel of half-width `sigma` to imitate what a
    /// finite-volume scheme does to a fan edge. The exact companions are always
    /// unsmeared, as they are in a real run.
    fn synthetic(fan: &pm::Fan, sigma: f64, n: usize) -> Vec<Sample> {
        let w = fan.width();
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let phi = (fan.phi_trail - 0.6 * w) + (i as f64 / n as f64) * 2.2 * w;
            if phi <= 1e-3 {
                continue;
            }
            let ex = pm::state_on_ray(fan, phi);
            // Smear by averaging the exact solution over +/- sigma in phi.
            let (mut p, mut rho, mut m, mut ang, mut k) = (0.0, 0.0, 0.0, 0.0, 0.0);
            let nq = 41;
            for q in 0..nq {
                let off = if sigma == 0.0 {
                    0.0
                } else {
                    sigma * (2.0 * q as f64 / (nq - 1) as f64 - 1.0)
                };
                let e = pm::state_on_ray(fan, phi + off);
                p += e.p_over_p1;
                rho += e.rho_over_rho1;
                m += e.m;
                ang += e.flow_angle;
                k += 1.0;
                if sigma == 0.0 {
                    break;
                }
            }
            out.push(Sample {
                phi,
                p_over_p1: p / k,
                rho_over_rho1: rho / k,
                mach: m / k,
                angle: ang / k,
                ds_over_cv: ((p / k) / (rho / k).powf(GAMMA)).ln(),
                p_exact: ex.p_over_p1,
                rho_exact: ex.rho_over_rho1,
                m_exact: ex.m,
                angle_exact: ex.flow_angle,
            });
        }
        out
    }

    /// Run the real characteristic-angle extraction over a synthetic sample set.
    /// Returns, per ε: `(measured, estimator reference, measured − reference)`
    /// for the leading and the trailing characteristic.
    #[allow(clippy::type_complexity)]
    fn extract(fan: &pm::Fan, samples: &[Sample]) -> (Vec<(f64, f64, f64)>, Vec<(f64, f64, f64)>) {
        let bins = bin_by_phi(samples, 300);
        // Plateaus, exactly as `main` measures them.
        let w = fan.width();
        let pick = |f: &dyn Fn(&Sample) -> bool| -> f64 {
            let v: Vec<f64> = samples
                .iter()
                .filter(|s| f(s))
                .map(|s| s.p_over_p1)
                .collect();
            assert!(!v.is_empty());
            mean(&v)
        };
        let p_up = pick(&|s: &Sample| {
            s.phi >= fan.phi_lead + PLATEAU_GAP * w && s.phi <= fan.phi_lead + PLATEAU_SPAN * w
        });
        let p_dn = pick(&|s: &Sample| s.phi <= fan.phi_trail - PLATEAU_GAP * w);
        let q_meas: Vec<(f64, f64)> = bins
            .iter()
            .map(|b| (b.phi, (b.p - p_dn) / (p_up - p_dn)))
            .collect();
        let q_ex: Vec<(f64, f64)> = bins
            .iter()
            .map(|b| (b.phi, (b.p_ex - fan.p2_over_p1) / (1.0 - fan.p2_over_p1)))
            .collect();
        let mut lead = Vec::new();
        let mut trail = Vec::new();
        for eps in EDGE_EPS {
            let (lm, lr) = (
                crossing(&q_meas, 1.0 - eps, true).unwrap(),
                crossing(&q_ex, 1.0 - eps, true).unwrap(),
            );
            let (tm, tr) = (
                crossing(&q_meas, eps, false).unwrap(),
                crossing(&q_ex, eps, false).unwrap(),
            );
            lead.push((lm, lr, lm - lr));
            trail.push((tm, tr, tm - tr));
        }
        (lead, trail)
    }

    /// Fed the *exact* fan with no smearing, the whole measurement chain must
    /// return zero error at every ε — the estimator reference and the measurement
    /// coincide identically. This separates "the measurement is wrong" from "the
    /// solver is wrong" before a single case is run, and it is also the proof
    /// that the bias correction is exact rather than approximate.
    #[test]
    fn measurement_chain_is_exact_on_the_exact_solution() {
        let fan = pm::fan(3.0, 20f64.to_radians(), GAMMA).unwrap();
        let samples = synthetic(&fan, 0.0, 6000);
        let (lead, trail) = extract(&fan, &samples);
        for (i, eps) in EDGE_EPS.iter().enumerate() {
            assert!(
                lead[i].2.abs() < 1e-12,
                "eps {eps}: lead err {}",
                lead[i].2.to_degrees()
            );
            assert!(
                trail[i].2.abs() < 1e-12,
                "eps {eps}: trail err {}",
                trail[i].2.to_degrees()
            );
        }
        // And the exact solution carries no entropy through the chain.
        let worst = samples
            .iter()
            .fold(0.0f64, |a, s| a.max(s.ds_over_cv.abs()));
        assert!(worst < 1e-13, "ds/cv = {worst}");
    }

    /// The raw threshold crossing is a *biased* estimator of a characteristic
    /// angle — the exact profile leaves each plateau with a finite slope, so the
    /// ε level is crossed well inside the fan even with zero numerical error.
    /// This test records that bias, so the reason the correction exists is a
    /// measured number in the test suite and not a claim in a comment.
    #[test]
    fn raw_threshold_crossing_is_biased_by_about_a_degree() {
        let fan = pm::fan(3.0, 20f64.to_radians(), GAMMA).unwrap();
        let samples = synthetic(&fan, 0.0, 6000);
        let (lead, trail) = extract(&fan, &samples);
        // eps = 0.02 is the gated threshold (EDGE_EPS[0]).
        let lead_bias = (lead[0].1 - fan.phi_lead).to_degrees();
        let trail_bias = (trail[0].1 - fan.phi_trail).to_degrees();
        assert!(
            lead_bias < -0.2 && lead_bias > -5.0,
            "lead bias {lead_bias} deg"
        );
        assert!(
            trail_bias > 0.2 && trail_bias < 5.0,
            "trail bias {trail_bias} deg"
        );
    }

    /// With the bias removed, symmetric smearing of the fan edge — the thing a
    /// finite-volume scheme actually does — leaves an error of order the smearing
    /// width, not of order the bias. That is what makes the grid ladder
    /// meaningful: the gated error must shrink with the mesh.
    #[test]
    fn bias_free_estimator_tracks_the_smearing_width() {
        let fan = pm::fan(3.0, 20f64.to_radians(), GAMMA).unwrap();
        let mut prev = 0.0f64;
        for (i, sigma_deg) in [2.0f64, 1.0, 0.5, 0.25].iter().enumerate() {
            let samples = synthetic(&fan, sigma_deg.to_radians(), 6000);
            let (lead, trail) = extract(&fan, &samples);
            let worst = lead[0].2.abs().max(trail[0].2.abs()).to_degrees();
            assert!(
                worst <= 1.2 * sigma_deg,
                "sigma {sigma_deg} deg: bias-free error {worst} deg exceeds the smearing width"
            );
            if i > 0 {
                assert!(
                    worst < prev,
                    "error did not fall when sigma halved: {worst} vs {prev}"
                );
            }
            prev = worst;
        }
    }
}
