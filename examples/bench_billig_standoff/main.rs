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
//! 2. **Shock front** `x_s(y)` — the same gradient-maximum locator applied row by
//!    row. The front feeds the carbuncle diagnostics (symmetry and transverse
//!    roughness) and the locator's own measured quantisation floor. It is
//!    **not** compared against Billig's shape hyperbola: that comparison is
//!    deliberately out of scope here and is the next rung (see the README).
//!
//! This binary runs **one** `(Mach, grid)` case and writes machine-readable CSV.
//! The grid-convergence study, the Billig standoff comparison, the PASS/FAIL
//! verdict and the plots are assembled by `sweep.py`. A single case therefore has
//! no Billig verdict of its own: the goal is that the measured standoff is shown
//! **grid-converged before** it is compared to a correlation, and that judgement
//! needs all four grids.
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
//! `min_steps` and a **declared deterministic budget** of `step_cap` steps. A
//! case that hits `step_cap` without settling is reported `UNSTEADY` and is
//! **not** silently averaged — for an HLLC blunt body that is the expected
//! signature of the carbuncle instability. The budget is a step count and not a
//! wall clock on purpose: it stops the case on the same step, at the same
//! physical time, on every machine, so a committed record can be reproduced and
//! compared off the host that wrote it.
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
//!   rows and the three symmetry stations. A carbuncle breaks `y → −y` symmetry.
//! - `rough_cells` — `max |x_s(j−1) − 2 x_s(j) + x_s(j+1)| / Δx` over the rows
//!   within `[diagnostics] roughness_band` radii of the stagnation line. Its
//!   threshold is **measured** per case (see [`derive_quantisation_floor`]), not
//!   estimated; a carbuncle buckles the front row to row by `O(Δx)`, i.e. far
//!   above that floor.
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

// Billig's own Eq. (5) vertex-curvature fit and Eq. (1) shape hyperbola are
// deliberately NOT implemented here. This benchmark gates the standoff only; the
// shock-shape comparison is the next rung and is argued for in the README.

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
    /// **The declared budget exit, and the only budget exit.** A case that
    /// reaches this step count stops with `stop_reason = "step_cap"` and
    /// `steady = false`; it is never reported as a value. A step count is a
    /// property of the case and the discretisation alone, so this exit — unlike
    /// the wall-clock cap it replaces — lands on the *same* step, the same
    /// physical time and the same field on every machine that runs the case.
    /// See README §"The step caps: a budget that reproduces".
    step_cap: u64,
    sample_every: u64,
    window_samples: usize,
    steady_ptp_tol: f64,
    /// **Watchdog, not a stop criterion**, seconds; `0` disables it. If a case
    /// is still running after this long it is **aborted** with exit code 3 and
    /// writes **no record at all** — not a truncated one. That is the whole
    /// difference from the `wall_cap` stop this replaces: a host too slow to
    /// finish the declared step budget produces a *missing* case, which the
    /// grid gate reports as `WITHHELD`, instead of a host-dependent row that
    /// looks like a measurement and cannot be reproduced anywhere else. It is
    /// sized at several times the measured cost of the step cap, so in a normal
    /// run it never fires; it exists only so a pathological case cannot eat the
    /// machine.
    abort_wall_s: f64,
    /// **Drift gate**: `|linear trend across the window| / |window mean|`.
    /// Splitting the window's variation into a trend part and a residual
    /// (oscillation) part is what distinguishes "still settling" from "settled
    /// onto a limit cycle" — see README §Steadiness.
    drift_rel_tol: f64,
    /// How many consecutive samples the drift gate must hold, while the
    /// peak-to-peak gate still fails, before the case is declared `oscillatory`
    /// and stopped. Guards against a momentary flat tangent through a wave.
    osc_confirm_samples: u64,
}

impl Default for RunCfg {
    fn default() -> Self {
        Self {
            min_flowthroughs: 10.0,
            min_steps: 2_000,
            step_cap: 40_000,
            sample_every: 25,
            window_samples: 60,
            steady_ptp_tol: 0.0015,
            abort_wall_s: 0.0,
            drift_rel_tol: 2.0e-4,
            osc_confirm_samples: 120,
        }
    }
}

/// `[diagnostics]`: the `±y` symmetry stations (in body radii) that feed the
/// asymmetry metric, and the carbuncle flags. There is no shock-shape comparison
/// here, so these stations are compared only against their own mirrors.
#[derive(Deserialize)]
struct DiagCfg {
    stations: Vec<f64>,
    roughness_band: f64,
    /// Multiple of the **measured** locator quantisation floor at which the
    /// front-roughness diagnostic flags a carbuncle. The floor itself is not a
    /// constant: it is measured per case by running the identical sub-cell
    /// locator over a synthetic front that has this case's own measured
    /// thickness and geometry and is smooth by construction
    /// ([`derive_quantisation_floor`]). The tolerance is
    /// `margin * quant_rough_cells` and nothing else: the measured floor is the
    /// same reduction run over the smooth synthetic front, so it ALREADY
    /// contains the reference curve's own curvature term `geom_rough_cells`,
    /// and adding that term again would widen the tolerance for nothing.
    carbuncle_rough_margin: f64,
    carbuncle_asym_tol: f64,
}

impl Default for DiagCfg {
    fn default() -> Self {
        Self {
            stations: vec![0.5, 1.0, 1.5],
            roughness_band: 1.0,
            carbuncle_rough_margin: 5.0,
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

// ─── Locator quantisation floor (the carbuncle roughness tolerance) ──────────

/// One row's front measurement plus the two profile numbers the locator's own
/// quantisation floor is derived from.
struct RowFit {
    y: f64,
    x_s: Option<f64>,
    /// Equivalent `tanh` half-thickness of the *captured* front, in cells.
    ///
    /// For `ρ(x) = ρ_pre + Δρ/2 · (1 + tanh((x − x₀)/w))` the exact peak slope
    /// is `max|∂ρ/∂x| = Δρ / (2w)`, so `w = Δρ / (2 max|∂ρ/∂x|)`. Both `Δρ` and
    /// the peak slope are read off this row's measured profile, so `w_cells` is
    /// a measurement of how many cells this scheme spreads this shock over —
    /// not an assumption about it.
    w_cells: f64,
    rho_pre: f64,
    rho_post: f64,
}

/// Measured front, thickness and jump for every interior row.
fn scan_row_fits<M: StructuredMesh + FvMesh>(
    mesh: &M,
    state: &CfdState,
    xs: &[f64],
    radius: f64,
    dx: f64,
    g_min: f64,
) -> Vec<RowFit> {
    let [ni, nj, _] = mesh.dims();
    let mut fits = Vec::with_capacity(nj);
    for j in 0..nj {
        let y = row_y(mesh, j);
        let rho = row_density(mesh, state, j);
        let x_max = search_x_max(y, radius, dx);
        let loc = locate_gradient_max(xs, &rho, dx, x_max, g_min);
        let (x_s, g) = match loc {
            Some((x, g)) => (Some(x), g),
            None => (None, f64::NAN),
        };
        // Upstream state: the first three interior cells of the row are always
        // freestream (the inflow face is at x_lo = −4R and the shock never
        // reaches it at these Mach numbers).
        let rho_pre = rho[..3.min(ni)].iter().sum::<f64>() / 3.0f64.min(ni as f64);
        // Downstream state: the largest density between the front and the
        // search limit, i.e. the post-shock plateau on the stagnation side.
        let mut rho_post = f64::NAN;
        if let Some(x_s) = x_s {
            let mut hi = f64::NEG_INFINITY;
            for i in 0..ni {
                if xs[i] >= x_s && xs[i] <= x_max && rho[i].is_finite() {
                    hi = hi.max(rho[i]);
                }
            }
            if hi.is_finite() {
                rho_post = hi;
            }
        }
        let w_cells = if g.is_finite() && g > 0.0 && rho_post.is_finite() {
            (rho_post - rho_pre) / (2.0 * g) / dx
        } else {
            f64::NAN
        };
        fits.push(RowFit { y, x_s, w_cells, rho_pre, rho_post });
    }
    fits
}

/// Solve a 3×3 system by Gaussian elimination with partial pivoting.
fn solve3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for c in 0..3 {
        let mut piv = c;
        for r in c + 1..3 {
            if a[r][c].abs() > a[piv][c].abs() {
                piv = r;
            }
        }
        if a[piv][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..3 {
            let f = a[r][c] / a[c][c];
            // Not an iterator loop: the body writes row `r` while reading row
            // `c` of the same array, so `a[r].iter_mut()` and `a[c][k]` cannot
            // coexist without `split_at_mut` (clippy's suggestion does not
            // borrow-check here).
            #[allow(clippy::needless_range_loop)]
            for k in c..3 {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = [0.0; 3];
    for r in (0..3).rev() {
        let mut s = b[r];
        for k in r + 1..3 {
            s -= a[r][k] * x[k];
        }
        x[r] = s / a[r][r];
    }
    Some(x)
}

/// Least-squares fit of the **even** quartic `x(y) = c₀ + c₂y² + c₄y⁴`.
///
/// Even by construction, so the smooth reference cannot absorb an asymmetry; a
/// quartic in `y²` is enough to follow a bow shock's vertex region over `|y| ≤
/// 1.5 R` while being far too stiff to follow a cell-to-cell buckle.
fn fit_even_quartic(pts: &[(f64, f64)]) -> Option<[f64; 3]> {
    if pts.len() < 6 {
        return None;
    }
    let mut a = [[0.0f64; 3]; 3];
    let mut b = [0.0f64; 3];
    for &(y, x) in pts {
        let basis = [1.0, y * y, y * y * y * y];
        for (r, &br) in basis.iter().enumerate() {
            for (c, &bc) in basis.iter().enumerate() {
                a[r][c] += br * bc;
            }
            b[r] += br * x;
        }
    }
    solve3(a, b)
}

fn eval_even_quartic(c: &[f64; 3], y: f64) -> f64 {
    c[0] + c[1] * y * y + c[2] * y * y * y * y
}

/// The **measured** sub-cell quantisation of the parabolic front locator, and
/// the roughness tolerance derived from it.
///
/// `rough_cells` is a second difference of the located front across rows, so its
/// noise floor is set by how precisely the three-point parabola can place a
/// discretely sampled front inside a cell. That floor depends on the *captured
/// front thickness in cells* and on the *front's slope*, both of which change
/// with Mach number and resolution — so a single hard-wired `0.5 cell` cannot
/// be right for every case, and the original value was explicitly an estimate.
///
/// It is measured here instead, end to end, with no model of the estimator:
///
/// 1. fit the even quartic `x_fit(y)` through the measured front over
///    `|y| ≤ 1.5 R`. That is the smooth reference — smooth **by construction**,
///    with this case's own standoff and curvature.
/// 2. build, for each row, a synthetic density profile
///    `ρ_pre + (ρ_post−ρ_pre)/2 · (1 + tanh((x − x_fit(y_j))/w_j))` using that
///    row's **own measured** `ρ_pre`, `ρ_post` and thickness `w_j`;
/// 3. run the **identical** [`locate_gradient_max`] over those synthetic rows,
///    with the identical search window and detection floor;
/// 4. report the second-difference metric of the result. A perfect locator
///    would return `x_fit` exactly and the metric would be the quartic's own
///    curvature term, `geom_rough_cells`. What it actually returns is
///    `quant_rough_cells`, and the difference is the locator's quantisation.
///
/// The flag threshold is then `margin · quant_rough_cells`, with **no**
/// geometry term added: `quant_rough_cells` is the full reduction evaluated on
/// the smooth synthetic front, so the quartic's own curvature contribution is
/// already inside it. `geom_rough_cells` is reported separately as the evidence
/// that this geometric part of the floor is the small part — it is the whole of
/// what the superseded *estimate* accounted for, and it is 4-6x smaller than
/// the measured floor.
struct QuantFloor {
    /// rows that contributed to the floor
    n_rows: usize,
    /// median captured front thickness over those rows, in cells
    w_cells_med: f64,
    /// peak `|x_located − x_fit| / Δx` on the synthetic smooth front
    pk_cells: f64,
    /// the roughness metric evaluated on the synthetic smooth front
    rough_cells: f64,
    /// the roughness metric of the smooth reference curve itself — pure
    /// geometry, with the locator taken out of the loop
    geom_rough_cells: f64,
    /// peak `|x_measured − x_fit| / Δx` over the band; quantisation **plus** any
    /// real roughness, so it is an upper bound on the floor, not the floor
    fit_resid_pk_cells: f64,
    /// `|dx_fit/dy|` at the band edge: how fast the front's sub-cell phase walks
    /// from row to row, which is what sets the floor in the first place
    slope_at_band: f64,
}

fn derive_quantisation_floor(
    fits: &[RowFit],
    xs: &[f64],
    radius: f64,
    dx: f64,
    band: f64,
    g_min: f64,
) -> QuantFloor {
    let nan = f64::NAN;
    let mut out = QuantFloor {
        n_rows: 0,
        w_cells_med: nan,
        pk_cells: nan,
        rough_cells: nan,
        geom_rough_cells: nan,
        fit_resid_pk_cells: nan,
        slope_at_band: nan,
    };
    // 1. the smooth reference
    let pts: Vec<(f64, f64)> = fits
        .iter()
        .filter(|f| f.y.abs() <= 1.5 * radius)
        .filter_map(|f| f.x_s.map(|x| (f.y, x)))
        .collect();
    let Some(c) = fit_even_quartic(&pts) else {
        return out;
    };
    out.slope_at_band = (2.0 * c[1] * band * radius
        + 4.0 * c[2] * (band * radius).powi(3))
    .abs();

    // the thickness scale, measured
    let mut ws: Vec<f64> = fits
        .iter()
        .filter(|f| f.y.abs() <= band * radius + 3.0 * dx)
        .map(|f| f.w_cells)
        .filter(|w| w.is_finite() && *w > 0.0)
        .collect();
    if ws.is_empty() {
        return out;
    }
    ws.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let w_med = ws[ws.len() / 2];
    out.w_cells_med = w_med;

    // 2-3. synthetic smooth front through the real locator
    let mut syn: Vec<Option<f64>> = Vec::with_capacity(fits.len());
    for f in fits {
        if f.y.abs() > band * radius + 3.0 * dx {
            syn.push(None);
            continue;
        }
        let w = if f.w_cells.is_finite() && f.w_cells > 0.0 { f.w_cells } else { w_med } * dx;
        let (rho_pre, rho_post) = (f.rho_pre, f.rho_post);
        if !(rho_pre.is_finite() && rho_post.is_finite() && rho_post > rho_pre) {
            syn.push(None);
            continue;
        }
        let x0 = eval_even_quartic(&c, f.y);
        let rho: Vec<f64> = xs
            .iter()
            .map(|&x| rho_pre + 0.5 * (rho_post - rho_pre) * (1.0 + ((x - x0) / w).tanh()))
            .collect();
        let x_max = search_x_max(f.y, radius, dx);
        syn.push(locate_gradient_max(xs, &rho, dx, x_max, g_min).map(|(x, _)| x));
    }

    // 4. the metrics, over exactly the band the real diagnostic uses
    let mut pk = 0.0f64;
    let mut rough = 0.0f64;
    let mut geom = 0.0f64;
    let mut resid = 0.0f64;
    let mut n = 0usize;
    for j in 1..fits.len() - 1 {
        if fits[j].y.abs() > band * radius {
            continue;
        }
        let x_fit = eval_even_quartic(&c, fits[j].y);
        if let Some(x) = syn[j] {
            pk = pk.max((x - x_fit).abs() / dx);
            n += 1;
        }
        if let (Some(a), Some(b), Some(d)) = (syn[j - 1], syn[j], syn[j + 1]) {
            rough = rough.max((a - 2.0 * b + d).abs() / dx);
        }
        let gq = eval_even_quartic(&c, fits[j - 1].y) - 2.0 * x_fit
            + eval_even_quartic(&c, fits[j + 1].y);
        geom = geom.max(gq.abs() / dx);
        if let Some(x) = fits[j].x_s {
            resid = resid.max((x - x_fit).abs() / dx);
        }
    }
    out.n_rows = n;
    if n > 0 {
        out.pk_cells = pk;
        out.rough_cells = rough;
        out.geom_rough_cells = geom;
        out.fit_resid_pk_cells = resid;
    }
    out
}

/// Least-squares line through `(x, y)`, returning `(intercept, slope)`.
fn linfit(x: &[f64], y: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let sx: f64 = x.iter().sum();
    let sy: f64 = y.iter().sum();
    let sxx: f64 = x.iter().map(|v| v * v).sum();
    let sxy: f64 = x.iter().zip(y).map(|(a, b)| a * b).sum();
    let den = n * sxx - sx * sx;
    if den.abs() < 1e-300 {
        return (sy / n, 0.0);
    }
    let slope = (n * sxy - sx * sy) / den;
    (( sy - slope * sx) / n, slope)
}

// ─── Main ────────────────────────────────────────────────────────────────────

/// One row of the transient record. The three extra channels beyond `Δ/R` are
/// what let an unsettled case be *diagnosed* rather than merely re-run longer:
/// `p_base` is the subsonic near-wake pressure (the only part of this flow that
/// can carry a slow global mode), `resid_rho` is the whole-field density
/// residual (which falls monotonically for a settling transient and plateaus for
/// a limit cycle), and `xs_p1`/`xs_m1` show whether the front moves as a body or
/// only at the nose.
struct Sample {
    step: u64,
    time: f64,
    delta_r: f64,
    xs_p1: f64,
    xs_m1: f64,
    p_base: f64,
    resid_rho: f64,
    ptp_rel: f64,
    drift_rel: f64,
    osc_rel: f64,
}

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

    // Detection floor: a one-sided density rise of 0.1 ρ∞ per cell. At this
    // benchmark's single condition, M = 6, the normal-shock density ratio is
    // (γ+1)M²/((γ−1)M²+2) = 5.268 at γ = 1.4, a jump of 4.268 ρ∞ spread over a
    // measured 1.19–1.41 cells, so the peak per-cell rise is 3.0–3.6 ρ∞, i.e.
    // 30–36× this floor. The floor exists only to return "no shock" rather than
    // noise when the front is outside the window; it does not bind here. (An
    // earlier form of this benchmark justified the same floor from an M = 3 rung
    // and quoted 2.68 for its density ratio; M = 3 gives 3.857, and M = 3 is no
    // longer run. Both the stale rung and the wrong number are gone.)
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
    let t_ft = (grid.x_hi - grid.x_lo) * radius / u_inf; // one flow-through

    let scheme_name = format!(
        "{}{}",
        scheme.flux,
        if scheme.muscl { format!("+muscl-{}", scheme.limiter) } else { "+fo".into() }
    );
    let billig_delta = billig_delta_over_r(flow.mach);

    // The host is the first thing printed and the first column of every CSV: a
    // grid-convergence ladder is only a ladder if every rung came off the same
    // machine, and the only way a reader can check that is if every row says so.
    let host = std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| {
        std::process::Command::new("hostname")
            .output()
            .ok()
            .and_then(|o| String::from_utf8(o.stdout).ok())
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| "unknown".into())
    });
    let arch = std::env::consts::ARCH;
    let target = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);

    println!("# Billig (1967) bow-shock standoff — 2-D cylinder, ghost-cell IBM");
    println!("# host           = {host}");
    println!("# arch           = {arch}   target = {target}");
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
    println!(
        "# stop also on: drift_rel <= {:.1e} held for {} samples with ptp still failing \
         (-> OSCILLATORY), declared step cap {} (watchdog {:.0} s, 0 = off, aborts \
         without a record)",
        run.drift_rel_tol, run.osc_confirm_samples, run.step_cap, run.abort_wall_s
    );
    println!("# step        time[s]      Delta/R      ptp_rel     drift_rel       osc_rel    p_b/p_inf     resid");

    // ── fixed index sets, computed once ─────────────────────────────────────
    let (xs, ys_all, j_p1, j_m1, base_cells, fluid_cells) = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let [ni, nj, _] = mesh.dims();
        let xs = row_x_coords(&*mesh);
        let ys_all: Vec<f64> = (0..nj).map(|j| row_y(&*mesh, j)).collect();
        let j_p1 = nearest_row(&ys_all, radius);
        let j_m1 = nj - 1 - j_p1;
        // Base region: the subsonic near wake immediately behind the cylinder
        // base, x ∈ (R, 1.25 R], |y| ≤ 0.5 R. This is the one part of the flow
        // that is not supersonic and so the only part that can host a slow
        // global mode; its mean pressure is the channel that would show it.
        let mut base_cells = Vec::new();
        let mut fluid_cells = Vec::new();
        for j in 0..nj {
            for i in 0..ni {
                let idx = mesh.idx(i, j, 0);
                let cc = mesh.cell_centroid(idx);
                let (x, y) = (cc[0], cc[1]);
                if x * x + y * y > radius * radius {
                    fluid_cells.push(idx);
                }
                if x > radius && x <= 1.25 * radius && y.abs() <= 0.5 * radius {
                    base_cells.push(idx);
                }
            }
        }
        (xs, ys_all, j_p1, j_m1, base_cells, fluid_cells)
    };
    assert!(!base_cells.is_empty(), "base-pressure region is empty — check the domain");

    // ── march to steady ─────────────────────────────────────────────────────
    let mut history: Vec<Sample> = Vec::new();
    let mut window: Vec<f64> = Vec::new();
    let mut window_step: Vec<f64> = Vec::new();
    let mut last_step = 0u64;
    let mut steady = false;
    // Initial value is the declared step-budget exit: every other way out of the
    // loop overwrites it.
    let mut stop_reason = "step_cap";
    let mut ptp_rel = f64::INFINITY;
    let mut drift_rel = f64::INFINITY;
    let mut osc_rel = f64::INFINITY;
    let mut osc_streak = 0u64;
    let mut prev_rho: Option<(f64, Vec<f64>)> = None; // (time, rho over fluid_cells)
    let mut resid_rho = f64::NAN;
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
        // The watchdog is checked every step, not every sample: a case whose
        // shock has not entered the search window never reaches the sampling
        // branch, and must still be interruptible. Reaching it is NOT a stop
        // reason — the case dies without writing a record, so nothing
        // host-dependent can enter the published ladder. See `RunCfg`.
        if run.abort_wall_s > 0.0 && t_start.elapsed().as_secs_f64() >= run.abort_wall_s {
            eprintln!(
                "CASE-STATUS: ABORTED  (watchdog {:.0} s reached at step {step} of the \
                 declared {} -- NO record written; this host cannot afford the declared \
                 step budget for this case)",
                run.abort_wall_s, run.step_cap
            );
            std::process::exit(3);
        }
        if step % run.sample_every != 0 {
            if step >= run.step_cap {
                    break;
            }
            continue;
        }

        let (delta_r, xs_p1, xs_m1, p_base, rho_now) = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let delta_r =
                stagnation_standoff(&*mesh, &state, &xs, radius, dx, g_min).map(|d| d / radius);
            let locate_row = |j: usize| {
                let rho = row_density(&*mesh, &state, j);
                locate_gradient_max(&xs, &rho, dx, search_x_max(ys_all[j], radius, dx), g_min)
                    .map(|(x, _)| x / radius)
                    .unwrap_or(f64::NAN)
            };
            let p_base = base_cells.iter().map(|&i| eos.pressure(&state.u[i])).sum::<f64>()
                / base_cells.len() as f64
                / flow.p_inf;
            let rho_now: Vec<f64> = fluid_cells.iter().map(|&i| state.u[i].rho).collect();
            (delta_r, locate_row(j_p1), locate_row(j_m1), p_base, rho_now)
        };

        // Whole-field density residual, non-dimensionalised as
        // d(ρ/ρ∞)/d(t u∞/R), RMS over fluid cells. Falls monotonically through a
        // settling transient; plateaus at a finite level on a limit cycle.
        if let Some((t_prev, ref rho_prev)) = prev_rho {
            let dt = time - t_prev;
            if dt > 0.0 && rho_prev.len() == rho_now.len() {
                let s2: f64 = rho_now
                    .iter()
                    .zip(rho_prev)
                    .map(|(a, b)| {
                        let d = (a - b) / rho_inf;
                        d * d
                    })
                    .sum();
                resid_rho = (s2 / rho_now.len() as f64).sqrt() / (dt * u_inf / radius);
            }
        }
        prev_rho = Some((time, rho_now));

        let Some(delta_r) = delta_r else {
            if step >= run.step_cap {
                    break;
            }
            continue; // shock not yet formed / not in the window
        };
        window.push(delta_r);
        window_step.push(step as f64);
        if window.len() > run.window_samples {
            window.remove(0);
            window_step.remove(0);
        }
        if window.len() == run.window_samples {
            let mean = window.iter().sum::<f64>() / window.len() as f64;
            let hi = window.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let lo = window.iter().cloned().fold(f64::INFINITY, f64::min);
            ptp_rel = if mean.abs() > 0.0 { (hi - lo) / mean.abs() } else { f64::INFINITY };
            // Split the window's variation into a trend part and a residual
            // part. A monotonically settling transient is nearly all trend; a
            // limit cycle is nearly all residual. The old gate saw only their
            // sum, so it could not tell "needs longer" from "will never settle".
            let (a, b) = linfit(&window_step, &window);
            let span = window_step[window.len() - 1] - window_step[0];
            drift_rel = if mean.abs() > 0.0 { (b * span).abs() / mean.abs() } else { f64::INFINITY };
            let mut rhi = f64::NEG_INFINITY;
            let mut rlo = f64::INFINITY;
            for (s, v) in window_step.iter().zip(&window) {
                let r = v - (a + b * s);
                rhi = rhi.max(r);
                rlo = rlo.min(r);
            }
            osc_rel = if mean.abs() > 0.0 { (rhi - rlo) / mean.abs() } else { f64::INFINITY };
        }
        history.push(Sample {
            step,
            time,
            delta_r,
            xs_p1,
            xs_m1,
            p_base,
            resid_rho,
            ptp_rel,
            drift_rel,
            osc_rel,
        });
        println!(
            "{step:>8}  {time:>11.6e}  {delta_r:>11.6}  {ptp_rel:>11.3e}  {drift_rel:>11.3e}  \
             {osc_rel:>11.3e}  {p_base:>10.5}  {resid_rho:>9.3e}"
        );

        let past_floor =
            step >= run.min_steps && time >= t_min && window.len() == run.window_samples;
        if past_floor && ptp_rel <= run.steady_ptp_tol {
            steady = true;
            stop_reason = "plateau";
            break;
        }
        // Drift exhausted but the signal still moving: this is a limit cycle,
        // not an unfinished transient. Stop and report it as UNSTEADY with its
        // amplitude — running it longer cannot turn it into a value, and letting
        // it run burns the sweep's whole budget.
        if past_floor && drift_rel <= run.drift_rel_tol {
            osc_streak += 1;
            if osc_streak >= run.osc_confirm_samples {
                stop_reason = "oscillatory";
                break;
            }
        } else {
            osc_streak = 0;
        }
        if step >= run.step_cap {
            break; // stop_reason stays "step_cap"
        }
    }
    let wall_s = t_start.elapsed().as_secs_f64();
    let flowthroughs = history.last().map(|h| h.time).unwrap_or(0.0) / t_ft;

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
    let (ys, front, fits, delta_r_final, stag_asym_cells) = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let (ys, front) = scan_shock_front(&*mesh, &state, &xs, radius, dx, g_min);
        let fits = scan_row_fits(&*mesh, &state, &xs, radius, dx, g_min);
        let delta = stagnation_standoff(&*mesh, &state, &xs, radius, dx, g_min)
            .map(|d| d / radius)
            .unwrap_or(f64::NAN);
        let nj = ys.len();
        let (jlo, jhi) = (nj / 2 - 1, nj / 2);
        let asym = match (front[jlo], front[jhi]) {
            (Some(a), Some(b)) => (a - b).abs() / dx,
            _ => f64::NAN,
        };
        (ys, front, fits, delta, asym)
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

    // The roughness tolerance, measured rather than assumed. See
    // `derive_quantisation_floor`.
    let qf =
        derive_quantisation_floor(&fits, &xs, radius, dx, diag.roughness_band, g_min);
    // `qf.rough_cells` is the SAME reduction evaluated on a front that is smooth
    // by construction, so it already contains the quartic's own curvature term
    // (`qf.geom_rough_cells`, ~0.03 cells). Adding that term again would widen
    // the tolerance for nothing, so the threshold is the measured floor times
    // the margin and no more; `geom_rough_cells` is reported alongside as the
    // evidence that the geometric part of the floor is negligible.
    let rough_tol = if qf.rough_cells.is_finite() {
        diag.carbuncle_rough_margin * qf.rough_cells
    } else {
        f64::NAN
    };
    let rough_over_floor = rough_cells / qf.rough_cells;

    // Symmetry stations: the nearest row above and its exact mirror below, at
    // each ±y station. These exist for the `asym_cells` carbuncle metric; the
    // front positions are reported as raw measurements, against nothing.
    struct Station {
        y_req: f64,
        y_plus: f64,
        y_minus: f64,
        x_plus: Option<f64>,
        x_minus: Option<f64>,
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
    // on some row, or no measurable quantisation floor) must flag the case as
    // suspect, not silently clear it.
    let carbuncle_suspect =
        !steady || !(rough_cells <= rough_tol) || !(asym_cells <= diag.carbuncle_asym_tol);

    // ── report ──────────────────────────────────────────────────────────────
    println!("#");
    println!("# ── case result ────────────────────────────────────────");
    println!("# host / target      : {host} / {target}");
    println!("# steps run          : {last_step}  (declared step cap {})", run.step_cap);
    println!(
        "# wall time          : {wall_s:.1} s  (cost only; watchdog {:.0} s, 0 = off)",
        run.abort_wall_s
    );
    println!("# stop reason        : {stop_reason}");
    println!(
        "# steady             : {steady}   (ptp_rel {ptp_rel:.3e} vs tol {:.3e}; \
         drift_rel {drift_rel:.3e} vs {:.3e}; osc_rel {osc_rel:.3e}; \
         {flowthroughs:.2} flow-throughs run)",
        run.steady_ptp_tol, run.drift_rel_tol
    );
    println!("# Delta/R measured   : {delta_r_final:.6}");
    println!("# Delta/R Billig     : {billig_delta:.6}");
    println!(
        "# (Delta_meas/Delta_Billig - 1) : {:+.3}%   [NOT the verdict — see sweep.py]",
        100.0 * (delta_r_final / billig_delta - 1.0)
    );
    println!("# locator quantisation floor, measured on a synthetic smooth front:");
    println!(
        "#   captured front thickness (median) : {:.3} cells   front slope at band edge : {:.3}",
        qf.w_cells_med, qf.slope_at_band
    );
    println!(
        "#   peak sub-cell placement error     : {:.4} cells   over {} rows",
        qf.pk_cells, qf.n_rows
    );
    println!(
        "#   roughness metric on that front    : {:.4} cells  (geometry alone {:.4})",
        qf.rough_cells, qf.geom_rough_cells
    );
    println!(
        "#   measured front vs smooth fit      : {:.4} cells peak",
        qf.fit_resid_pk_cells
    );
    println!(
        "# carbuncle rough    : {rough_cells:.4} cells  = {rough_over_floor:.2}x floor \
         (derived tol {rough_tol:.4} = {:.1}x the MEASURED floor {:.4})",
        diag.carbuncle_rough_margin, qf.rough_cells
    );
    println!("# carbuncle asym     : {asym_cells:.3} cells (tol {:.3})", diag.carbuncle_asym_tol);
    println!("# front position at the symmetry stations (raw; compared to nothing):");
    println!("#   y/R(req)   y/R(row)   x_s/R(meas)");
    for st in &stations {
        for (y, x) in [(st.y_plus, st.x_plus), (st.y_minus, st.x_minus)] {
            let yreq = if y >= 0.0 { st.y_req } else { -st.y_req };
            match x {
                Some(x) => {
                    println!("#   {:>+8.3}   {:>+8.4}   {:>11.5}", yreq, y / radius, x / radius)
                }
                None => {
                    println!("#   {:>+8.3}   {:>+8.4}   {:>11}", yreq, y / radius, "none")
                }
            }
        }
    }
    println!("CASE-STATUS: {}", if steady { "STEADY" } else { "UNSTEADY" });
    println!("CASE-STOP: {stop_reason}");
    println!("CARBUNCLE: {}", if carbuncle_suspect { "SUSPECT" } else { "CLEAN" });

    // ── CSV + JSON output ───────────────────────────────────────────────────
    let dir = std::path::Path::new(&out.dir);
    std::fs::create_dir_all(dir).unwrap_or_else(|e| panic!("cannot create {}: {e}", out.dir));

    let p_base_final = history.last().map(|h| h.p_base).unwrap_or(f64::NAN);
    let resid_final = history.last().map(|h| h.resid_rho).unwrap_or(f64::NAN);
    let sim_time = history.last().map(|h| h.time).unwrap_or(0.0);

    let case_path = dir.join(format!("case_{}.csv", out.tag));
    let mut f = std::fs::File::create(&case_path)
        .unwrap_or_else(|e| panic!("cannot write {}: {e}", case_path.display()));
    let mut hdr = String::from(
        "tag,host,arch,target,scheme,flux,muscl,limiter,cfl,mach,p_inf,t_inf,rho_inf,u_inf,\
         radius,cells_per_radius,dx,nx,ny,x_lo,x_hi,y_half,steps,sim_time,flowthroughs,wall_s,\
         step_cap,abort_wall_s,steady,stop_reason,ptp_rel,drift_rel,osc_rel,p_base_over_p_inf,resid_rho,\
         delta_over_r_meas,delta_over_r_billig,rel_err,rough_cells,rough_tol_derived,\
         rough_over_floor,quant_rough_cells,quant_pk_cells,geom_rough_cells,fit_resid_pk_cells,\
         w_cells_med,front_slope_at_band,quant_rows,asym_cells,asym_tol,carbuncle_suspect",
    );
    let mut row = format!(
        "{},{},{},{},{},{},{},{},{},{},{},{},{:.9e},{:.9e},{},{},{:.9e},{},{},{},{},{},{},{:.9e},\
         {:.4},{:.3},{},{:.1},{},{},{:.6e},{:.6e},{:.6e},{:.9e},{:.6e},{:.9e},{:.9e},{:.9e},\
         {:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{},{:.6e},{:.6e},{}",
        out.tag,
        host,
        arch,
        target,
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
        sim_time,
        flowthroughs,
        wall_s,
        run.step_cap,
        run.abort_wall_s,
        steady,
        stop_reason,
        ptp_rel,
        drift_rel,
        osc_rel,
        p_base_final,
        resid_final,
        delta_r_final,
        billig_delta,
        delta_r_final / billig_delta - 1.0,
        rough_cells,
        rough_tol,
        rough_over_floor,
        qf.rough_cells,
        qf.pk_cells,
        qf.geom_rough_cells,
        qf.fit_resid_pk_cells,
        qf.w_cells_med,
        qf.slope_at_band,
        qf.n_rows,
        asym_cells,
        diag.carbuncle_asym_tol,
        carbuncle_suspect,
    );
    for st in &stations {
        for (sgn, y, x) in [("p", st.y_plus, st.x_plus), ("m", st.y_minus, st.x_minus)] {
            let label = format!("{:.2}{}", st.y_req, sgn);
            hdr.push_str(&format!(",y_{label},xs_{label}"));
            match x {
                Some(x) => row.push_str(&format!(",{:.9e},{:.9e}", y / radius, x / radius)),
                None => row.push_str(&format!(",{:.9e},nan", y / radius)),
            }
        }
    }
    writeln!(f, "{hdr}").unwrap();
    writeln!(f, "{row}").unwrap();
    println!("# wrote {}", case_path.display());

    // One JSON per case, carrying the same scalars plus the provenance. The CSV
    // is what sweep.py aggregates; the JSON is the durable per-case record, so a
    // sweep that is interrupted still leaves a self-describing artefact for
    // every case that finished.
    let json_path = dir.join(format!("case_{}.json", out.tag));
    let mut jf = std::fs::File::create(&json_path)
        .unwrap_or_else(|e| panic!("cannot write {}: {e}", json_path.display()));
    let keys: Vec<&str> = hdr.split(',').map(|s| s.trim()).collect();
    let vals: Vec<&str> = row.split(',').collect();
    assert_eq!(keys.len(), vals.len(), "CSV header/row width mismatch");
    writeln!(jf, "{{").unwrap();
    for (n, (k, v)) in keys.iter().zip(&vals).enumerate() {
        // `inf` and `NaN` both parse as f64 but are not JSON numbers, so they go
        // out as strings rather than producing a file no JSON reader will load.
        let quoted = !v.parse::<f64>().is_ok_and(f64::is_finite);
        let comma = if n + 1 == keys.len() { "" } else { "," };
        if quoted {
            writeln!(jf, "  \"{k}\": \"{v}\"{comma}").unwrap();
        } else {
            writeln!(jf, "  \"{k}\": {v}{comma}").unwrap();
        }
    }
    writeln!(jf, "}}").unwrap();
    println!("# wrote {}", json_path.display());

    let shape_path = dir.join(format!("shape_{}.csv", out.tag));
    let mut f = std::fs::File::create(&shape_path)
        .unwrap_or_else(|e| panic!("cannot write {}: {e}", shape_path.display()));
    writeln!(
        f,
        "# host={host} arch={arch} target={target} tag={} stop_reason={stop_reason} \
         step_cap={}",
        out.tag, run.step_cap
    )
    .unwrap();
    // host, arch and target are repeated on EVERY row, not only in the comment
    // header: a row of this file pasted, filtered or concatenated into another
    // table must still say which machine produced it. The audit that had to skip
    // this benchmark could not establish that from a header a CSV reader drops.
    writeln!(f, "host,arch,target,tag,y_over_r,xs_over_r,w_cells").unwrap();
    for (j, &y) in ys.iter().enumerate() {
        let who = format!("{host},{arch},{target},{}", out.tag);
        match front[j] {
            Some(x) => writeln!(
                f,
                "{who},{:.9e},{:.9e},{:.6e}",
                y / radius,
                x / radius,
                fits[j].w_cells
            )
            .unwrap(),
            None => writeln!(f, "{who},{:.9e},nan,nan", y / radius).unwrap(),
        }
    }
    println!("# wrote {}", shape_path.display());

    if out.write_history {
        let hist_path = dir.join(format!("history_{}.csv", out.tag));
        let mut f = std::fs::File::create(&hist_path)
            .unwrap_or_else(|e| panic!("cannot write {}: {e}", hist_path.display()));
        writeln!(
            f,
            "# host={host} arch={arch} target={target} tag={} stop_reason={stop_reason} \
             step_cap={}",
            out.tag, run.step_cap
        )
        .unwrap();
        // Same rule as shape_<tag>.csv: the provenance is on every row.
        writeln!(
            f,
            "host,arch,target,tag,step,sim_time,flowthroughs,delta_over_r,xs_p1_over_r,\
             xs_m1_over_r,p_base_over_p_inf,resid_rho,ptp_rel,drift_rel,osc_rel"
        )
        .unwrap();
        for h in &history {
            writeln!(
                f,
                "{host},{arch},{target},{},{},{:.9e},{:.6e},{:.9e},{:.9e},{:.9e},{:.9e},\
                 {:.6e},{:.6e},{:.6e},{:.6e}",
                out.tag,
                h.step,
                h.time,
                h.time / t_ft,
                h.delta_r,
                h.xs_p1,
                h.xs_m1,
                h.p_base,
                h.resid_rho,
                h.ptp_rel,
                h.drift_rel,
                h.osc_rel
            )
            .unwrap();
        }
        println!("# wrote {}", hist_path.display());
    }
}
