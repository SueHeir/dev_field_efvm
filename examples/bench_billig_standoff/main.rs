//! **Billig bow-shock standoff and shape** — the anchor benchmark for the
//! re-entry ladder (rung 1.1 / top-10 #5 of the fleet CFD literature review).
//!
//! A 2-D circular cylinder (the existing [`cfd_ibm::Cylinder`] immersed body) is
//! placed in a perfect-gas supersonic freestream imposed by
//! [`cfd_boundary::SupersonicInflow`]. The run is marched to a steady bow shock,
//! and two things are measured from the converged field:
//!
//! 1. **Standoff distance** `Δ` — the location of the **density-gradient maximum
//!    along the stagnation line** (`y = 0`), minus the body radius. The peak is
//!    refined to sub-cell precision by a parabolic fit through the three
//!    `|∂ρ/∂x|` samples bracketing the discrete maximum.
//! 2. **Shock shape** `x_s(y)` — the same gradient-maximum locator applied row by
//!    row, reported against Billig's hyperbola at three body-radius stations.
//!
//! This binary runs **one** `(Mach, grid)` case and writes machine-readable CSV.
//! The grid-convergence study, the Billig comparison, the per-Mach PASS/FAIL
//! verdict and the plots are assembled by `sweep.py`, which fans the cases out
//! over the Mac minis. A single case therefore has no Billig verdict of its own:
//! the goal is that the measured standoff is shown **grid-converged before** it
//! is compared to a correlation, and that judgement needs all four grids.
//!
//! ## What is measured, precisely
//!
//! The cylinder of radius `R` is centred on the origin with the flow along `+x`,
//! so the windward stagnation point is at `x = −R` and the shock sits upstream at
//! `x_s < −R`. Hence `Δ = −x_s − R`.
//!
//! The mesh has an even cell count across `y`, so no cell row sits exactly on
//! `y = 0`; the stagnation-line density profile is the average of the two rows at
//! `y = ±Δy/2`, which is the `y = 0` profile to `O(Δy²)` for a symmetric shock.
//! The two rows are *also* located independently, and their difference is
//! reported as a symmetry diagnostic (see "carbuncle" below).
//!
//! The search for the gradient maximum on a row at height `y` is restricted to
//! `x ≤ min(x_body(y) − 1.5 Δx, −0.25 R)`, with
//! `x_body(y) = −√(R² − y²)` inside the body's shadow and `0` outside it. That
//! keeps the locator away from the immersed-boundary ghost layer and away from
//! the shoulder expansion, both of which carry large density gradients of their
//! own.
//!
//! ## Steadiness
//!
//! A standoff distance read off a still-moving shock is not a measurement. `Δ(t)`
//! is sampled every `[run] sample_every` completed RK3 steps and the run stops
//! when the peak-to-peak of the trailing window falls below
//! `[run] steady_ptp_tol` (relative to the window mean), with a floor of
//! `min_steps` and a cap of `max_steps`. A case that hits `max_steps` without
//! settling is reported `UNSTEADY` and is **not** silently averaged — for an
//! HLLC blunt body that is the expected signature of the carbuncle instability.
//!
//! ## Carbuncle diagnostics
//!
//! HLLC is known to grow a carbuncle on a hypersonic blunt-body shock (Quirk
//! 1994; Pandolfi & D'Ambrosio 2001; Kitamura, Roe & Ismail 2009), and the
//! carbuncle gate (rung 0.5 of the ladder) is **not** yet closed in this repo.
//! Three numbers are therefore reported with every case so a contaminated Mach
//! point can be *named* instead of averaged away:
//!
//! - `ptp_rel` — peak-to-peak of `Δ(t)` over the trailing window.
//! - `asym_cells` — `|x_s(+y) − x_s(−y)| / Δx`, maximised over the stagnation
//!   rows and the three stations. A carbuncle breaks the `y → −y` symmetry.
//! - `rough_cells` — `max |x_s(j−1) − 2 x_s(j) + x_s(j+1)| / Δx` over the rows
//!   within `[diagnostics] roughness_band` radii of the stagnation line. A smooth
//!   hyperbola gives `≈ Δx / R_c ≪ 1`; a carbuncle buckles the front from one row
//!   to the next by `O(Δx)`.
//!
//! Run:
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_billig_standoff -- \
//!     examples/bench_billig_standoff/config.toml
//! ```

// Several guards here are written as negated comparisons (`!(x <= tol)`) rather
// than the positive form, so that a NaN -- "no shock was detected on that row" --
// fails the guard instead of silently passing it. clippy's
// `neg_cmp_op_on_partial_ord` would have us rewrite them into exactly the form
// that loses that behaviour.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use cfd_boundary::{
    BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow,
};
use cfd_eos::{Eos, IdealGas};
use cfd_ibm::{Cylinder, CylinderIbmPlugin, GhostCellIbmPlugin};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_io::Config;
use serde::Deserialize;
use std::io::Write;

const R_GAS: f64 = 287.058; // matches IdealGas::air()

// ─── Billig (1967) correlation ───────────────────────────────────────────────
//
// PROVENANCE — every constant below was read out of the primary source.
//
//   Billig, F. S., "Shock-Wave Shapes around Spherical- and Cylindrical-Nosed
//   Bodies," Journal of Spacecraft and Rockets, Vol. 4, No. 6 (June 1967),
//   pp. 822-823. DOI 10.2514/3.28969. Received April 18, 1967.
//
// The PDF was read directly (two pages, text plus Figs. 1-3 rendered from the
// scan). arc.aiaa.org refuses automated requests, so the copy used is the one in
// the fleet's local papers library; the extracted text and the rendered
// equations are what the numbers below come from, not a secondary source and not
// memory. README.md section "Provenance" records the exact quotes.
//
// ATTRIBUTION, which the usual shorthand "the Billig correlation" gets wrong.
// Billig's page 822, right column, reads verbatim:
//
//     "Ambrosio and Wortman^3 correlated the experimental results for standoff
//      distance from several sources as
//          Cone-spheres:     Δ/R = 0.143 exp(3.24/M²)      (2)
//          Wedge-cylinders:  Δ/R = 0.386 exp(4.67/M²)      (3)"
//
// So the STANDOFF fit this benchmark gates against is Ambrosio & Wortman's
// (ARS J. 32, 281, 1962), reprinted by Billig as his Eqs. (2)-(3). What is
// Billig's own is the hyperbola Eq. (1) and the vertex-curvature fits
// Eqs. (4)-(5), which he introduces with "Similar reasoning was used by the
// writer in obtaining relationships for the vertex radius of curvature".
// The code keeps the `billig_` prefix because that is what the literature calls
// the composite shock-shape method (Eqs. 1+3+5, the combination Billig's own
// Fig. 2 plots for cylinders), but the standoff coefficients are credited above.

/// Standoff correlation for a cylindrical nose: `Δ/R = 0.386 exp(4.67/M∞²)`.
///
/// Billig (1967) Eq. (3), "Wedge-cylinders", which Billig attributes to
/// Ambrosio & Wortman (1962). Transcribed from the primary PDF.
fn billig_delta_over_r(mach: f64) -> f64 {
    0.386 * (4.67 / (mach * mach)).exp()
}

/// Shock vertex radius of curvature for a cylindrical nose:
/// `R_c/R = 1.386 exp[1.8/(M∞−1)^0.75]`.
///
/// Billig (1967) Eq. (5), "Cylinder-wedge" — Billig's own fit. Transcribed from
/// the primary PDF and cross-checked against the same expression printed as an
/// annotation on his Fig. 3.
fn billig_rc_over_r(mach: f64) -> f64 {
    1.386 * (1.8 / (mach - 1.0).powf(0.75)).exp()
}

/// Billig's shock-shape hyperbola, in this case's axes.
///
/// Billig (1967) Eq. (1), verbatim from the primary PDF:
///
/// ```text
///     x = R + Δ − R_c cotan²θ [ (1 + y² tan²θ / R_c²)^(1/2) − 1 ]
/// ```
///
/// with, in Billig's words, "the detached shock wave is a hyperbola that is
/// asymptotic to the freestream Mach angle or, in the case of a cone or wedge
/// afterbody, the attached shock angle θ". This case has no afterbody, so
/// `θ = μ = asin(1/M∞)`.
///
/// Billig writes `x` as a positive distance measured upstream from the body
/// origin. This case's axes put the cylinder at the origin with the flow along
/// `+x`, so the shock vertex sits at `x = −(R + Δ)` and the whole curve is
/// negated:
///
/// `x_s(y) = −(R + Δ) + R_c cot²μ [ √(1 + (y tanμ / R_c)²) − 1 ]`
fn billig_shock_x(y: f64, radius: f64, mach: f64) -> f64 {
    let delta = radius * billig_delta_over_r(mach);
    let rc = radius * billig_rc_over_r(mach);
    let tan_mu = (1.0f64 / mach).asin().tan();
    let cot2_mu = 1.0 / (tan_mu * tan_mu);
    let s = y * tan_mu / rc;
    -(radius + delta) + rc * cot2_mu * ((1.0 + s * s).sqrt() - 1.0)
}

// ─── Case configuration ──────────────────────────────────────────────────────

/// `[grid]`: resolution as cells per body radius, and the domain in body radii
/// (cylinder centred on the origin). The z extent is pinned to one cell of width
/// `Δx` so the 2-D run's CFL is not crushed by a thin span.
#[derive(Deserialize)]
struct GridCfg {
    cells_per_radius: usize,
    x_lo: f64,
    x_hi: f64,
    y_half: f64,
    ng: usize,
}

impl Default for GridCfg {
    fn default() -> Self {
        Self { cells_per_radius: 20, x_lo: -4.0, x_hi: 2.0, y_half: 3.0, ng: 2 }
    }
}

/// `[body]`: the immersed cylinder.
#[derive(Deserialize)]
struct BodyCfg {
    radius: f64,
}

impl Default for BodyCfg {
    fn default() -> Self {
        Self { radius: 1.0 }
    }
}

/// `[flow]`: perfect-gas freestream. `ρ∞ = p∞/(R T∞)`, `u∞ = M∞ √(γ R T∞)`.
#[derive(Deserialize)]
struct FlowCfg {
    mach: f64,
    p_inf: f64,
    t_inf: f64,
}

impl Default for FlowCfg {
    fn default() -> Self {
        Self { mach: 6.0, p_inf: 1000.0, t_inf: 250.0 }
    }
}

/// `[scheme]`: which inviscid discretisation to run. `first_order` is the only
/// path the repo's immersed boundary is validated on (the Schäfer–Turek cylinder
/// drag case), so it is the default and the primary sweep's choice; `muscl` is a
/// cross-check.
#[derive(Deserialize)]
struct SchemeCfg {
    /// `"hllc"` or `"rusanov"`.
    flux: String,
    /// `false` → 1st-order Godunov; `true` → MUSCL reconstruction.
    muscl: bool,
    /// `"minmod"` or `"mc"` (monotonized central). Ignored unless `muscl`.
    limiter: String,
    cfl: f64,
}

impl Default for SchemeCfg {
    fn default() -> Self {
        Self { flux: "hllc".into(), muscl: false, limiter: "minmod".into(), cfl: 0.4 }
    }
}

/// `[run]`: the steady-state detector. See the module docs.
#[derive(Deserialize)]
struct RunCfg {
    /// Floor on *physical* settling time, in domain flow-through times
    /// `(x_hi − x_lo) R / u∞`. Grid-independent, unlike a step floor.
    min_flowthroughs: f64,
    min_steps: u64,
    max_steps: u64,
    sample_every: u64,
    window_samples: usize,
    steady_ptp_tol: f64,
}

impl Default for RunCfg {
    fn default() -> Self {
        Self {
            min_flowthroughs: 10.0,
            min_steps: 2_000,
            max_steps: 120_000,
            sample_every: 25,
            window_samples: 60,
            steady_ptp_tol: 0.0015,
        }
    }
}

/// `[diagnostics]`: shock-shape stations (in body radii) and the carbuncle flags.
#[derive(Deserialize)]
struct DiagCfg {
    stations: Vec<f64>,
    roughness_band: f64,
    carbuncle_rough_tol: f64,
    carbuncle_asym_tol: f64,
}

impl Default for DiagCfg {
    fn default() -> Self {
        Self {
            stations: vec![0.5, 1.0, 1.5],
            roughness_band: 1.0,
            carbuncle_rough_tol: 0.5,
            carbuncle_asym_tol: 0.5,
        }
    }
}

/// `[output]`: where the CSVs land and how they are named.
#[derive(Deserialize)]
struct OutputCfg {
    dir: String,
    tag: String,
    write_history: bool,
}

impl Default for OutputCfg {
    fn default() -> Self {
        Self { dir: "results".into(), tag: "case".into(), write_history: true }
    }
}

// ─── Shock locator ───────────────────────────────────────────────────────────

/// Locate the maximum of `|∂ρ/∂x|` on a 1-D cell-centred profile, restricted to
/// `x ≤ x_max`, and refine it to sub-cell precision.
///
/// Gradients are central differences `g_i = |ρ_{i+1} − ρ_{i−1}| / (2Δx)`. The
/// discrete argmax `i*` is refined by the vertex of the parabola through
/// `(g_{i*−1}, g_{i*}, g_{i*+1})`, clamped to ±½ cell (a shift outside that is
/// not a peak at `i*` and is rejected as noise).
///
/// Returns `None` when no sample qualifies or when the peak gradient is below
/// `g_min` — i.e. there is no shock in the search window.
fn locate_gradient_max(
    xs: &[f64],
    rho: &[f64],
    dx: f64,
    x_max: f64,
    g_min: f64,
) -> Option<(f64, f64)> {
    let n = xs.len();
    if n < 5 {
        return None;
    }
    let grad = |i: usize| (rho[i + 1] - rho[i - 1]).abs() / (2.0 * dx);
    let mut best: Option<(usize, f64)> = None;
    for i in 1..n - 1 {
        if xs[i] > x_max {
            break;
        }
        if !(rho[i - 1].is_finite() && rho[i].is_finite() && rho[i + 1].is_finite()) {
            continue;
        }
        let g = grad(i);
        if best.is_none_or(|(_, gb)| g > gb) {
            best = Some((i, g));
        }
    }
    let (i, g) = best?;
    // Written as a negated comparison deliberately: a NaN peak must fail the
    // floor and return "no shock", which `g < g_min` would not do.
    if !(g >= g_min) {
        return None;
    }
    if i < 2 || i + 2 >= n {
        return Some((xs[i], g));
    }
    let (gm, gp) = (grad(i - 1), grad(i + 1));
    let den = gm - 2.0 * g + gp;
    let shift = if den < 0.0 { (0.5 * (gm - gp) / den).clamp(-0.5, 0.5) } else { 0.0 };
    Some((xs[i] + shift * dx, g))
}

/// Cell-centre x coordinates of the `k = 0`, `j = 0` interior row.
fn row_x_coords<M: StructuredMesh + FvMesh>(mesh: &M) -> Vec<f64> {
    let [ni, _, _] = mesh.dims();
    (0..ni).map(|i| mesh.cell_centroid(mesh.idx(i, 0, 0))[0]).collect()
}

/// Cell-centre y coordinate of interior row `j`.
fn row_y<M: StructuredMesh + FvMesh>(mesh: &M, j: usize) -> f64 {
    mesh.cell_centroid(mesh.idx(0, j, 0))[1]
}

/// Density along interior row `j` (at `k = 0`).
fn row_density<M: StructuredMesh>(mesh: &M, state: &CfdState, j: usize) -> Vec<f64> {
    let [ni, _, _] = mesh.dims();
    (0..ni).map(|i| state.u[mesh.idx(i, j, 0)].rho).collect()
}

/// Upper bound of the shock search on a row at height `y`: `1.5 Δx` upstream of
/// the body surface (or of the origin outside the body's shadow), and never
/// downstream of `−0.25 R`, so the shoulder expansion cannot be mistaken for the
/// bow shock.
fn search_x_max(y: f64, radius: f64, dx: f64) -> f64 {
    let x_body =
        if y.abs() < radius { -(radius * radius - y * y).sqrt() } else { 0.0 };
    (x_body - 1.5 * dx).min(-0.25 * radius)
}

/// Standoff from the stagnation-line density-gradient maximum: the profile is the
/// average of the two interior rows straddling `y = 0`.
fn stagnation_standoff<M: StructuredMesh + FvMesh>(
    mesh: &M,
    state: &CfdState,
    xs: &[f64],
    radius: f64,
    dx: f64,
    g_min: f64,
) -> Option<f64> {
    let [ni, nj, _] = mesh.dims();
    let (jlo, jhi) = (nj / 2 - 1, nj / 2);
    let rho: Vec<f64> = (0..ni)
        .map(|i| 0.5 * (state.u[mesh.idx(i, jlo, 0)].rho + state.u[mesh.idx(i, jhi, 0)].rho))
        .collect();
    let y_mid = 0.5 * (row_y(mesh, jlo) + row_y(mesh, jhi));
    let (x_s, _) = locate_gradient_max(xs, &rho, dx, search_x_max(y_mid, radius, dx), g_min)?;
    Some(-x_s - radius)
}

/// The whole detected shock front: `x_s` per interior row (`None` where no shock
/// was found in that row's search window).
fn scan_shock_front<M: StructuredMesh + FvMesh>(
    mesh: &M,
    state: &CfdState,
    xs: &[f64],
    radius: f64,
    dx: f64,
    g_min: f64,
) -> (Vec<f64>, Vec<Option<f64>>) {
    let [_, nj, _] = mesh.dims();
    let mut ys = Vec::with_capacity(nj);
    let mut front = Vec::with_capacity(nj);
    for j in 0..nj {
        let y = row_y(mesh, j);
        let rho = row_density(mesh, state, j);
        ys.push(y);
        front.push(
            locate_gradient_max(xs, &rho, dx, search_x_max(y, radius, dx), g_min).map(|(x, _)| x),
        );
    }
    (ys, front)
}

/// Interior row whose centre is closest to `y_target`.
fn nearest_row(ys: &[f64], y_target: f64) -> usize {
    let mut best = 0usize;
    let mut best_d = f64::INFINITY;
    for (j, &y) in ys.iter().enumerate() {
        let d = (y - y_target).abs();
        if d < best_d {
            best_d = d;
            best = j;
        }
    }
    best
}

// ─── Main ────────────────────────────────────────────────────────────────────

fn main() {
    let path = std::env::args().nth(1).expect(
        "usage: bench_billig_standoff <case.toml>  (see examples/bench_billig_standoff/config.toml)",
    );
    let toml_src =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"));
    let cfg = Config::from_str(&toml_src);

    let grid: GridCfg = cfg.section("grid");
    let body: BodyCfg = cfg.section("body");
    let flow: FlowCfg = cfg.section("flow");
    let scheme: SchemeCfg = cfg.section("scheme");
    let run: RunCfg = cfg.section("run");
    let diag: DiagCfg = cfg.section("diagnostics");
    let out: OutputCfg = cfg.section("output");

    // ── mesh ────────────────────────────────────────────────────────────────
    let radius = body.radius;
    let r_cells = grid.cells_per_radius;
    let dx = radius / r_cells as f64;
    let nx = ((grid.x_hi - grid.x_lo) * r_cells as f64).round() as usize;
    let ny = (2.0 * grid.y_half * r_cells as f64).round() as usize;
    assert!(
        ny.is_multiple_of(2),
        "ny must be even so two rows straddle the stagnation line (got {ny}); \
         pick y_half * cells_per_radius with an integer result",
    );
    assert!(nx > 8 && ny > 8, "domain too small: {nx}x{ny}");
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: grid.ng,
        bounds_lo: [grid.x_lo * radius, -grid.y_half * radius, -0.5 * dx],
        bounds_hi: [grid.x_hi * radius, grid.y_half * radius, 0.5 * dx],
        y_edges: None,
        z_edges: None,
    };

    // ── freestream ──────────────────────────────────────────────────────────
    let eos = IdealGas::air();
    let rho_inf = flow.p_inf / (R_GAS * flow.t_inf);
    let a_inf = (eos.gamma * R_GAS * flow.t_inf).sqrt();
    let u_inf = flow.mach * a_inf;
    let freestream =
        eos.prim_to_cons(&PrimVar::new(rho_inf, u_inf, 0.0, 0.0, flow.p_inf, flow.t_inf));
    let init = move |_x: Vec3| freestream;

    // Detection floor: a one-sided density rise of 0.1 ρ∞ per cell. The weakest
    // case here (M = 3) has a normal-shock density ratio of 2.68, so a real bow
    // shock clears this by more than an order of magnitude; the floor exists only
    // to return "no shock" rather than noise when the front is outside the window.
    let g_min = 0.1 * rho_inf / dx;

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow { rho: rho_inf, u: u_inf, v: 0.0, w: 0.0, p: flow.p_inf },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow) // transverse: zero-gradient, shock exits
        .with_axis(2, SlipWall); // 2-D span

    let solver_cfg = SolverConfig {
        cfl: scheme.cfl,
        fixed_dt: None,
        viscous: false, // perfect-gas Euler: this rung is inviscid by construction
        muscl: scheme.muscl,
    };

    let cyl = Cylinder { center_xy: [0.0, 0.0], radius };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(solver_cfg))
        // IBM before the flux plugin: `apply_ibm_ghost_bc` and (for MUSCL)
        // `compute_slopes_system` both live in `PreFlux` and run in registration
        // order, so the wall mirror must be installed first or the slopes would be
        // built from stale ghost states.
        .add_plugins(GhostCellIbmPlugin)
        .add_plugins(CylinderIbmPlugin::new(cyl, freestream));
    match (scheme.flux.as_str(), scheme.muscl) {
        ("hllc", false) => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        ("rusanov", false) => {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        (f, true) => {
            let limiter = match scheme.limiter.as_str() {
                "minmod" => SlopeLimiter::Minmod,
                "mc" => SlopeLimiter::MonotonizedCentral,
                other => panic!("unknown [scheme] limiter {other:?}: use \"minmod\" or \"mc\""),
            };
            let plugin = match f {
                "hllc" => MusclPlugin::<UniformMesh>::hllc(),
                "rusanov" => MusclPlugin::<UniformMesh>::rusanov(),
                other => panic!("unknown [scheme] flux {other:?}: use \"hllc\" or \"rusanov\""),
            };
            app.add_plugins(plugin.with_limiter(limiter));
        }
        (other, _) => panic!("unknown [scheme] flux {other:?}: use \"hllc\" or \"rusanov\""),
    }
    app.prepare();

    // Physical settling floor: a steady plateau is only believable after the
    // initial transient has been swept out of the domain several times over. A
    // plain step floor is grid-dependent (dt ∝ Δx), so the floor is expressed in
    // flow-through times and converted here.
    let t_min = run.min_flowthroughs * (grid.x_hi - grid.x_lo) * radius / u_inf;

    let scheme_name = format!(
        "{}{}",
        scheme.flux,
        if scheme.muscl { format!("+muscl-{}", scheme.limiter) } else { "+fo".into() }
    );
    let billig_delta = billig_delta_over_r(flow.mach);

    println!("# Billig (1967) bow-shock standoff — 2-D cylinder, ghost-cell IBM");
    println!("# host           = {}", std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| {
        std::process::Command::new("hostname")
            .output()
            .ok()
            .and_then(|o| String::from_utf8(o.stdout).ok())
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| "unknown".into())
    }));
    println!("# arch           = {}", std::env::consts::ARCH);
    println!("# tag            = {}", out.tag);
    println!("# scheme         = {scheme_name}   CFL = {}", scheme.cfl);
    println!(
        "# M_inf = {:.3}  p_inf = {} Pa  T_inf = {} K  rho_inf = {:.6e} kg/m^3  u_inf = {:.3} m/s",
        flow.mach, flow.p_inf, flow.t_inf, rho_inf, u_inf
    );
    println!(
        "# R = {radius}  R/dx = {r_cells}  dx = {dx:.6}  cells = {nx}x{ny}  \
         domain x[{:.2},{:.2}]R y[±{:.2}]R",
        grid.x_lo, grid.x_hi, grid.y_half
    );
    println!("# Billig Delta/R = {billig_delta:.6}   (correlation, see README §Provenance)");
    println!(
        "# steady gate: ptp_rel <= {:.1e} over {} samples, after >= {} steps and \
         >= {:.1} flow-throughs ({:.4e} s)",
        run.steady_ptp_tol, run.window_samples, run.min_steps, run.min_flowthroughs, t_min
    );
    println!("# step        time[s]      Delta/R      ptp_rel");

    // ── march to steady ─────────────────────────────────────────────────────
    let xs = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        row_x_coords(&*mesh)
    };
    let mut history: Vec<(u64, f64, f64)> = Vec::new(); // (step, time, Delta/R)
    let mut window: Vec<f64> = Vec::new();
    let mut last_step = 0u64;
    let mut steady = false;
    let mut ptp_rel = f64::INFINITY;
    let t_start = std::time::Instant::now();

    loop {
        app.run();
        let (step, time) = {
            let s = app.get_resource_ref::<SolverState>().unwrap();
            (s.step, s.time)
        };
        if step == last_step {
            continue; // mid-RK substage
        }
        last_step = step;
        if step % run.sample_every != 0 {
            if step >= run.max_steps {
                break;
            }
            continue;
        }

        let delta_r = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            stagnation_standoff(&*mesh, &state, &xs, radius, dx, g_min).map(|d| d / radius)
        };
        let Some(delta_r) = delta_r else {
            if step >= run.max_steps {
                break;
            }
            continue; // shock not yet formed / not in the window
        };
        history.push((step, time, delta_r));
        window.push(delta_r);
        if window.len() > run.window_samples {
            window.remove(0);
        }
        if window.len() == run.window_samples {
            let mean = window.iter().sum::<f64>() / window.len() as f64;
            let hi = window.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let lo = window.iter().cloned().fold(f64::INFINITY, f64::min);
            ptp_rel = if mean.abs() > 0.0 { (hi - lo) / mean.abs() } else { f64::INFINITY };
        }
        println!("{step:>8}  {time:>11.6e}  {delta_r:>11.6}  {ptp_rel:>11.3e}");
        if step >= run.min_steps
            && time >= t_min
            && window.len() == run.window_samples
            && ptp_rel <= run.steady_ptp_tol
        {
            steady = true;
            break;
        }
        if step >= run.max_steps {
            break;
        }
    }
    let wall_s = t_start.elapsed().as_secs_f64();

    // ── physicality guard ───────────────────────────────────────────────────
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let bad = state
            .u
            .iter()
            .any(|u| !u.rho.is_finite() || u.rho <= 0.0 || !u.rho_e.is_finite());
        if bad {
            eprintln!("CASE-STATUS: NONPHYSICAL  (negative or non-finite state)");
            std::process::exit(2);
        }
    }

    // ── final field diagnostics ─────────────────────────────────────────────
    let (ys, front, delta_r_final, stag_asym_cells) = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let (ys, front) = scan_shock_front(&*mesh, &state, &xs, radius, dx, g_min);
        let delta = stagnation_standoff(&*mesh, &state, &xs, radius, dx, g_min)
            .map(|d| d / radius)
            .unwrap_or(f64::NAN);
        let nj = ys.len();
        let (jlo, jhi) = (nj / 2 - 1, nj / 2);
        let asym = match (front[jlo], front[jhi]) {
            (Some(a), Some(b)) => (a - b).abs() / dx,
            _ => f64::NAN,
        };
        (ys, front, delta, asym)
    };

    // Transverse roughness of the front within the stagnation band.
    let mut rough_cells = 0.0f64;
    for j in 1..ys.len() - 1 {
        if ys[j].abs() > diag.roughness_band * radius {
            continue;
        }
        if let (Some(a), Some(b), Some(c)) = (front[j - 1], front[j], front[j + 1]) {
            rough_cells = rough_cells.max((a - 2.0 * b + c).abs() / dx);
        }
    }

    // Shock-shape stations: the nearest row above and below each ±y station.
    struct Station {
        y_req: f64,
        y_plus: f64,
        y_minus: f64,
        x_plus: Option<f64>,
        x_minus: Option<f64>,
        x_billig_plus: f64,
        x_billig_minus: f64,
    }
    let mut stations = Vec::new();
    let mut asym_cells = stag_asym_cells;
    for &s in &diag.stations {
        // Pick the row nearest +y, then take its EXACT mirror row for -y. Using
        // `nearest_row` on -y independently is wrong when the station falls
        // midway between two rows: the tie is broken by scan order, so +y and -y
        // land on rows at different |y| and the symmetry metric below measures
        // the shock's own curvature instead of its asymmetry.
        let jp = nearest_row(&ys, s * radius);
        let jm = ys.len() - 1 - jp;
        let st = Station {
            y_req: s,
            y_plus: ys[jp],
            y_minus: ys[jm],
            x_plus: front[jp],
            x_minus: front[jm],
            x_billig_plus: billig_shock_x(ys[jp], radius, flow.mach),
            x_billig_minus: billig_shock_x(ys[jm], radius, flow.mach),
        };
        if let (Some(a), Some(b)) = (st.x_plus, st.x_minus) {
            let d = (a - b).abs() / dx;
            if d.is_finite() && (!asym_cells.is_finite() || d > asym_cells) {
                asym_cells = d;
            }
        }
        stations.push(st);
    }

    // Negated comparisons again on purpose: a NaN diagnostic (no shock detected
    // on some row) must flag the case as suspect, not silently clear it.
    let carbuncle_suspect = !steady
        || !(rough_cells <= diag.carbuncle_rough_tol)
        || !(asym_cells <= diag.carbuncle_asym_tol);

    // ── report ──────────────────────────────────────────────────────────────
    println!("#");
    println!("# ── case result ────────────────────────────────────────");
    println!("# steps run          : {last_step}  (max {})", run.max_steps);
    println!("# wall time          : {wall_s:.1} s");
    println!(
        "# steady             : {steady}   (ptp_rel {ptp_rel:.3e} vs tol {:.3e}; \
         {:.2} flow-throughs run)",
        run.steady_ptp_tol,
        history.last().map(|h| h.1).unwrap_or(0.0) * u_inf / ((grid.x_hi - grid.x_lo) * radius)
    );
    println!("# Delta/R measured   : {delta_r_final:.6}");
    println!("# Delta/R Billig     : {billig_delta:.6}");
    println!(
        "# (Delta_meas/Delta_Billig - 1) : {:+.3}%   [NOT the verdict — see sweep.py]",
        100.0 * (delta_r_final / billig_delta - 1.0)
    );
    println!("# carbuncle rough    : {rough_cells:.3} cells (tol {:.3})", diag.carbuncle_rough_tol);
    println!("# carbuncle asym     : {asym_cells:.3} cells (tol {:.3})", diag.carbuncle_asym_tol);
    println!("# shock shape vs Billig hyperbola:");
    println!("#   y/R(req)   y/R(row)   x_s/R(meas)  x_s/R(Billig)  err[cells]");
    for st in &stations {
        for (y, x, xb) in [
            (st.y_plus, st.x_plus, st.x_billig_plus),
            (st.y_minus, st.x_minus, st.x_billig_minus),
        ] {
            match x {
                Some(x) => println!(
                    "#   {:>+8.3}   {:>+8.4}   {:>11.5}   {:>12.5}   {:>+9.3}",
                    if y >= 0.0 { st.y_req } else { -st.y_req },
                    y / radius,
                    x / radius,
                    xb / radius,
                    (x - xb) / dx
                ),
                None => println!(
                    "#   {:>+8.3}   {:>+8.4}   {:>11}   {:>12.5}   {:>9}",
                    if y >= 0.0 { st.y_req } else { -st.y_req },
                    y / radius,
                    "none",
                    xb / radius,
                    "-"
                ),
            }
        }
    }
    println!(
        "CASE-STATUS: {}",
        if steady { "STEADY" } else { "UNSTEADY" }
    );
    println!(
        "CARBUNCLE: {}",
        if carbuncle_suspect { "SUSPECT" } else { "CLEAN" }
    );

    // ── CSV output ──────────────────────────────────────────────────────────
    let dir = std::path::Path::new(&out.dir);
    std::fs::create_dir_all(dir).unwrap_or_else(|e| panic!("cannot create {}: {e}", out.dir));

    let case_path = dir.join(format!("case_{}.csv", out.tag));
    let mut f = std::fs::File::create(&case_path)
        .unwrap_or_else(|e| panic!("cannot write {}: {e}", case_path.display()));
    let mut hdr = String::from(
        "tag,host,arch,scheme,flux,muscl,limiter,cfl,mach,p_inf,t_inf,rho_inf,u_inf,\
         radius,cells_per_radius,dx,nx,ny,x_lo,x_hi,y_half,steps,sim_time,wall_s,steady,\
         ptp_rel,delta_over_r_meas,delta_over_r_billig,rel_err,rough_cells,asym_cells,\
         carbuncle_suspect",
    );
    let mut row = format!(
        "{},{},{},{},{},{},{},{},{},{},{},{:.9e},{:.9e},{},{},{:.9e},{},{},{},{},{},{},{:.9e},\
         {:.3},{},{:.6e},{:.9e},{:.9e},{:.9e},{:.6e},{:.6e},{}",
        out.tag,
        std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "local".into()),
        std::env::consts::ARCH,
        scheme_name,
        scheme.flux,
        scheme.muscl,
        scheme.limiter,
        scheme.cfl,
        flow.mach,
        flow.p_inf,
        flow.t_inf,
        rho_inf,
        u_inf,
        radius,
        r_cells,
        dx,
        nx,
        ny,
        grid.x_lo,
        grid.x_hi,
        grid.y_half,
        last_step,
        history.last().map(|h| h.1).unwrap_or(0.0),
        wall_s,
        steady,
        ptp_rel,
        delta_r_final,
        billig_delta,
        delta_r_final / billig_delta - 1.0,
        rough_cells,
        asym_cells,
        carbuncle_suspect,
    );
    for st in &stations {
        for (sgn, y, x, xb) in [
            ("p", st.y_plus, st.x_plus, st.x_billig_plus),
            ("m", st.y_minus, st.x_minus, st.x_billig_minus),
        ] {
            let label = format!("{:.2}{}", st.y_req, sgn);
            hdr.push_str(&format!(
                ",y_{label},xs_{label},xb_{label},err_cells_{label}"
            ));
            match x {
                Some(x) => row.push_str(&format!(
                    ",{:.9e},{:.9e},{:.9e},{:.6e}",
                    y / radius,
                    x / radius,
                    xb / radius,
                    (x - xb) / dx
                )),
                None => row.push_str(&format!(",{:.9e},nan,{:.9e},nan", y / radius, xb / radius)),
            }
        }
    }
    writeln!(f, "{hdr}").unwrap();
    writeln!(f, "{row}").unwrap();
    println!("# wrote {}", case_path.display());

    let shape_path = dir.join(format!("shape_{}.csv", out.tag));
    let mut f = std::fs::File::create(&shape_path)
        .unwrap_or_else(|e| panic!("cannot write {}: {e}", shape_path.display()));
    writeln!(f, "y_over_r,xs_over_r,xb_over_r").unwrap();
    for (j, &y) in ys.iter().enumerate() {
        let xb = billig_shock_x(y, radius, flow.mach) / radius;
        match front[j] {
            Some(x) => writeln!(f, "{:.9e},{:.9e},{:.9e}", y / radius, x / radius, xb).unwrap(),
            None => writeln!(f, "{:.9e},nan,{:.9e}", y / radius, xb).unwrap(),
        }
    }
    println!("# wrote {}", shape_path.display());

    if out.write_history {
        let hist_path = dir.join(format!("history_{}.csv", out.tag));
        let mut f = std::fs::File::create(&hist_path)
            .unwrap_or_else(|e| panic!("cannot write {}: {e}", hist_path.display()));
        writeln!(f, "step,sim_time,delta_over_r").unwrap();
        for (s, t, d) in &history {
            writeln!(f, "{s},{t:.9e},{d:.9e}").unwrap();
        }
        println!("# wrote {}", hist_path.display());
    }
}
