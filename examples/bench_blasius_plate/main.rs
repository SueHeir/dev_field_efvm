//! **Developing laminar boundary layer on a flat plate — the Blasius gate.**
//!
//! This is the viscous/Navier–Stokes gate that the existing plane-Poiseuille test
//! cannot be: Poiseuille is *fully developed* and `x`-invariant, so it exercises
//! only `μ ∂²u/∂y²` against a body force. It never grows a boundary layer, never
//! balances streamwise convection against wall-normal diffusion, and never puts
//! the no-slip wall under an inflow. This case does all three.
//!
//! # Setup
//!
//! Uniform low-Mach inflow `U∞` over a semi-infinite adiabatic no-slip plate whose
//! sharp leading edge sits at the inflow plane `x = 0`. `μ` is pinned **constant**
//! (not Sutherland) so `ν` is a known number and `Re_x = U∞ x / ν` is exact. The
//! top boundary is a pressure far field at `p∞` (so the displacement-induced
//! `v > 0` can leave and the layer is not blocked), the outlet is a pressure
//! outlet, and the span is two slip walls — the flow is exactly `z`-invariant, so
//! this is a 2-D calculation carried in the 3-D solver.
//!
//! The wall-normal mesh is exponentially graded,
//! `y_j = H (e^{a j/ny} − 1)/(e^a − 1)`, with `a` fixed across the whole
//! refinement ladder. Fixing `a` and scaling `ny` makes the ladder a *self-similar*
//! mesh family — every level is the same stretching function sampled more finely,
//! so `Δy_wall ∝ 1/ny` and an observed-order fit means something.
//!
//! # The reference (independent of this code)
//!
//! Blasius' similarity solution of the incompressible laminar boundary-layer
//! equations. With `η = y √(U∞/(ν x))` and `u/U∞ = f'(η)`,
//!
//! ```text
//!     f''' + ½ f f'' = 0,     f(0) = f'(0) = 0,  f'(∞) = 1.
//! ```
//!
//! The reference table is **not** produced by this solver and is not a
//! refined-grid self-comparison: `blasius_reference.csv` is written by
//! `blasius_reference.py`, a standalone stdlib-only RK4 shooting integrator in this
//! directory, whose header records its provenance and its cross-checks against the
//! published constants `f''(0) = 0.33205733621519630` and
//! `β = lim(η − f) = 1.7207876575205` (Boyd, *SIAM Review* 50(4), 2008), the
//! von Kármán identity `θ√(U/νx) = 2 f''(0)`, and `η₉₉ ≈ 4.91` (White, *Viscous
//! Fluid Flow* 3rd ed., eq. 4-45). The gate reads the committed CSV, so it needs no
//! Python at run time.
//!
//! Three things are checked at each `Re_x` station:
//!
//! 1. **profile** — `u/U∞` against `f'(η)` in an `η`-weighted relative L2 norm
//!    over `η ∈ [0, η_max]`;
//! 2. **δ₉₉** — `δ₉₉ √(Re_x) / x` against `η₉₉ = 4.90999`;
//! 3. **skin friction** — `C_f √(Re_x)` against `2 f''(0) = 0.664115`.
//!
//! 4. **integral thicknesses** — `δ*` and `θ` coefficients against `1.720788`
//!    and `0.664115`. Both are **gated**. `θ`'s coefficient is `2 f''(0)` by the
//!    von Kármán momentum integral, so it is an independent check on the same
//!    constant the skin friction is compared against, reached by a completely
//!    different route through the solution.
//!
//! Each is also reported with an error budget — the quadrature share, the part of
//! the integral that comes from outside the layer, how many cells entered the
//! edge average and where their `η` centroid landed, and the far-field over-speed
//! `max(u)/U∞` — because a bare percentage cannot say *what* it is made of. See
//! the README's `δ*` diagnosis for what that budget settled.
//!
//! A **negative control** repeats the profile comparison against a Blasius profile
//! built with a deliberately wrong viscosity (`ν × wrong_nu_factor`); it must fail
//! by a wide margin, otherwise the metric does not actually resolve `ν`.
//!
//! An **anti-transient gate** requires the station `C_f` to have stopped drifting:
//! the peak-to-peak of `C_f(t)` over the trailing window of the run, relative to
//! its mean, must be below `steady_ptp_tol`. A run that merely passes *through* the
//! reference while still developing is rejected.
//!
//! # Where this is weak
//!
//! Stated plainly, and repeated in the README:
//!
//! * **Compressible solver, incompressible reference.** Blasius is incompressible.
//!   This is a compressible solver at `M ≈ 0.2`, so there is an `O(M²) ≈ 4 %`
//!   thermodynamic perturbation (adiabatic-wall recovery heating `(γ−1)M²/2 ≈ 2 %`
//!   in `T`, hence in `ρ`) that the reference does not contain. `sweep.py` runs a
//!   lower-Mach case to *measure* this systematic rather than assert it.
//! * **Staircase wall.** The plate is a mesh line, so the wall itself is exact
//!   here (unlike the IBM cases) — but the wall shear is recovered from a
//!   one-sided quadratic through the first two cell centres, which is only
//!   second-order and is the single most mesh-sensitive quantity in the case.
//! * **Leading-edge singularity.** Blasius has `τ_w → ∞` as `x → 0`, and the
//!   boundary-layer approximation itself fails there. The discrete solution
//!   regularizes it over one cell. Stations are placed from `Re_x ≳ 3×10³`
//!   onward, but the leading-edge error is a genuine contaminant at the first
//!   station.
//! * **Second-order boundary-layer effects.** Blasius is the leading term of an
//!   `Re_x^{-1/2}` expansion; at `Re_x = 3×10³` that correction is ~2 %, so the
//!   reference itself is only good to a couple of percent at the low end. The
//!   gate's bands are set from this plus the measured mesh convergence.
//!
//! # Run
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_blasius_plate -- \
//!     examples/bench_blasius_plate/config.toml
//! ```
//!
//! The whole mesh ladder plus plots: `examples/bench_blasius_plate/sweep.py`.

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, NoSlipWall, PressureOutlet, SlipWall, SubsonicInflow};
use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_solver::{
    CfdStatePlugin, FastFluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_riemann::Hllc;
use cfd_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_io::Config;
use grass_scheduler::Res;
use serde::Deserialize;

const R_GAS: f64 = 287.058; // matches IdealGas::air()

// ─── Declarative case definition ─────────────────────────────────────────────

/// `[flow]`: freestream thermodynamic state, Mach number, and the plate Reynolds
/// number that pins the (constant) viscosity.
#[derive(Deserialize, Default)]
struct FlowCfg {
    /// Freestream density [kg/m³].
    rho: f64,
    /// Freestream static temperature [K].
    t: f64,
    /// Freestream Mach number. Sets `U∞ = M a∞`.
    mach: f64,
    /// Plate-length Reynolds number `Re_L = U∞ L / ν`; pins `μ = ρ U∞ L / Re_L`.
    reynolds_l: f64,
    /// Plate length `L` [m] — the x location of the largest `Re_x` station.
    plate_length: f64,
}

/// `[grid]`: the mesh ladder knobs. `nx`/`ny` are the refinement level; `stretch`
/// and `height` define the (level-independent) wall-normal grading function.
#[derive(Deserialize, Default)]
struct GridCfg {
    /// Streamwise cells over `[0, x_max]`.
    nx: usize,
    /// Wall-normal cells over `[0, height]`.
    ny: usize,
    /// Ghost layers. 1 suffices for the first-order flux + 3-point viscous stencil.
    ng: usize,
    /// Far-field height `H` [m]. Must be many `δ₉₉(L)` to keep blockage negligible.
    height: f64,
    /// Exponential grading parameter `a` in `y_j = H (e^{a j/ny}−1)/(e^a−1)`.
    /// Held FIXED across the ladder so the meshes are a self-similar family.
    stretch: f64,
    /// Leading-edge position as a multiple of `L`. The stretch of wall upstream
    /// of it is a **symmetry (slip) plane**, not plate: see
    /// [`leading_edge_slip_system`] for why that matters.
    x_le_over_l: f64,
    /// Total domain length as a multiple of `L`. Must exceed
    /// `x_le_over_l + 1` so the outlet is not sitting on the last station.
    x_max_over_l: f64,
    /// Spanwise thickness [m]. The flow is exactly z-invariant (slip walls, one
    /// cell), so this changes **no** physics — it only appears in the CFL's
    /// `(|w|+a)/dz` term, which is a pure artifact of evaluating a 3-D spectral
    /// radius on a 2-D problem. Keeping it O(L) stops that artifact from eating
    /// the timestep.
    z_thickness: f64,
}

/// `[solver]`: numerics.
#[derive(Deserialize, Default)]
struct NumCfg {
    cfl: f64,
    muscl: bool,
    /// `"euler"` or `"rk3"`. The target is a steady state, so the time integrator
    /// only has to be stable, not accurate; `euler` is 3× cheaper per step.
    integrator: String,
}

/// `[run]`: run length in flow-through times `L/U∞`, and sampling cadence.
#[derive(Deserialize, Default)]
struct RunCfg {
    /// Total run length in flow-throughs `L/U∞`.
    flow_throughs: f64,
    /// Station sampling cadence, in flow-throughs.
    sample_every_ft: f64,
    /// Trailing fraction of the run used for the steady-plateau (drift) gate.
    window_frac: f64,
}

/// `[validation]`: reference table, stations, pass bands.
#[derive(Deserialize, Default)]
struct ValidCfg {
    /// Path to the committed Blasius table (see `blasius_reference.py`).
    reference: String,
    /// Station `Re_x` values. Must span at least a decade.
    re_x: Vec<f64>,
    /// `η` window for the profile L2 norm and the δ*/θ integrals.
    eta_max: f64,
    /// Lower `η` of the edge-averaging window (must sit above `η₉₉ = 4.91`).
    eta_edge_lo: f64,
    /// Pass band on `|u_e/U∞ − 1|`. This is the gate that stops the
    /// edge-normalised metrics from hiding a blocked or accelerating domain: if
    /// the far field has drifted this far from the freestream, the plate is not in
    /// a uniform stream any more and the Blasius reference does not apply.
    tol_edge: f64,
    /// Pass band on the profile relative-L2 error.
    tol_profile: f64,
    /// Pass band on the relative error of `δ₉₉ √(Re_x)/x` vs `η₉₉`.
    tol_delta99: f64,
    /// Pass band on the relative error of `C_f √(Re_x)` vs `2 f''(0)`.
    tol_cf: f64,
    /// Pass band on `δ* √(Re_x)/x` vs `1.720788`.
    tol_dstar: f64,
    /// Pass band on `θ √(Re_x)/x` vs `2 f''(0)`. Well-conditioned, unlike `δ₉₉` —
    /// this is where the thickness check has its teeth.
    tol_theta: f64,
    /// Max allowed peak-to-peak of `C_f(t)` over the trailing window, relative to
    /// its mean — the anti-transient gate.
    steady_ptp_tol: f64,
    /// Negative control: multiply `ν` by this when building the comparison profile.
    /// The resulting L2 must exceed `neg_control_min_ratio × tol_profile`.
    wrong_nu_factor: f64,
    neg_control_min_ratio: f64,
    /// Stations whose gates are *reported but not enforced*, by index into `re_x`.
    /// Used for the lowest `Re_x` station, where the leading-edge singularity and
    /// the `O(Re_x^{-1/2})` second-order boundary-layer correction both bite and
    /// the Blasius reference is itself only good to a couple of percent.
    #[serde(default)]
    advisory_stations: Vec<usize>,
}

/// `[output]`: where the machine-readable result goes (consumed by `sweep.py`).
#[derive(Deserialize, Default)]
struct OutCfg {
    json: String,
    /// Free-form label for this ladder rung, echoed into the JSON.
    #[serde(default)]
    label: String,
    /// Optional CSV of the raw primitive state along the station columns and
    /// along the top interior row. Written only when set; it is the diagnostic
    /// that tells you *why* a far-field or pressure problem is happening, rather
    /// than only that it is.
    #[serde(default)]
    dump_csv: String,
}

// ─── The independent Blasius reference table ─────────────────────────────────

/// `(η, f, f', f'')` read from `blasius_reference.csv`, plus the derived
/// coefficients the gate compares against.
struct Blasius {
    eta: Vec<f64>,
    fp: Vec<f64>,
    fpp0: f64,
    eta99: f64,
    dstar_coef: f64,
    theta_coef: f64,
    /// `1 / f''(η₉₉)` — how far `η₉₉` moves per unit error in `u/u_e`.
    ///
    /// This is the number that makes `δ₉₉` a **weak** metric and it is printed
    /// with the results so the pass band is justified, not chosen. `f'` approaches
    /// 1 so flatly that `f''(4.91) ≈ 0.0105`: a 0.1 % error in the outer profile
    /// displaces `δ₉₉` by ~2 %, and a 0.5 % error by ~10 %. `δ*` and `θ` are
    /// integrals of the same profile and carry no such amplification, which is why
    /// they are gated too.
    delta99_sensitivity: f64,
}

impl Blasius {
    fn load(path: &str) -> Self {
        let src = std::fs::read_to_string(path)
            .unwrap_or_else(|e| panic!("cannot read Blasius reference {path}: {e}\n\
                 regenerate it with: python3 examples/bench_blasius_plate/blasius_reference.py"));
        let (mut eta, mut f, mut fp, mut fpp) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for line in src.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let v: Vec<f64> = line
                .split(',')
                .map(|s| s.trim().parse::<f64>().expect("malformed reference row"))
                .collect();
            assert_eq!(v.len(), 4, "reference rows are eta,f,fp,fpp");
            eta.push(v[0]);
            f.push(v[1]);
            fp.push(v[2]);
            fpp.push(v[3]);
        }
        assert!(eta.len() > 100, "reference table suspiciously short");
        assert!(eta[0] == 0.0, "reference must start at eta = 0");

        // Derive the comparison coefficients from the table itself rather than
        // hard-coding them, so the CSV is the single source of truth.
        let fpp0 = {
            // f''(0) from the table's own f' slope at the wall (the CSV's fpp
            // column is also there, but deriving it keeps one parsing path).
            let h = eta[1] - eta[0];
            // 3-point one-sided second-order derivative of f' at eta = 0.
            (-3.0 * fp[0] + 4.0 * fp[1] - fp[2]) / (2.0 * h)
        };
        let eta99 = {
            let mut e = f64::NAN;
            for w in 0..eta.len() - 1 {
                if fp[w] < 0.99 && fp[w + 1] >= 0.99 {
                    e = eta[w] + (0.99 - fp[w]) * (eta[w + 1] - eta[w]) / (fp[w + 1] - fp[w]);
                    break;
                }
            }
            assert!(e.is_finite(), "reference never reaches f' = 0.99");
            e
        };
        // delta* coefficient = lim (eta - f); theta from the von Karman identity's
        // integrand, by trapezoid on the (dense, uniform) table grid.
        let dstar_coef = eta[eta.len() - 1] - f[f.len() - 1];
        let theta_coef = {
            let h = eta[1] - eta[0];
            let g = |i: usize| fp[i] * (1.0 - fp[i]);
            let mut s = 0.5 * (g(0) + g(eta.len() - 1));
            for i in 1..eta.len() - 1 {
                s += g(i);
            }
            s * h
        };
        // f''(η₉₉) by linear interpolation on the table's own f'' column.
        let fpp_at_99 = {
            let h = eta[1] - eta[0];
            let i = ((eta99 / h).floor() as usize).min(eta.len() - 2);
            let t = (eta99 - eta[i]) / h;
            fpp[i] * (1.0 - t) + fpp[i + 1] * t
        };
        assert!(fpp_at_99 > 0.0, "reference f''(eta_99) must be positive");
        Self {
            eta,
            fp,
            fpp0,
            eta99,
            dstar_coef,
            theta_coef,
            delta99_sensitivity: 1.0 / fpp_at_99,
        }
    }

    /// `f'(η)` by linear interpolation; 1.0 above the table's range (where
    /// `1 − f' < 1e-30`).
    fn fp_at(&self, e: f64) -> f64 {
        if e <= 0.0 {
            return 0.0;
        }
        let last = self.eta.len() - 1;
        if e >= self.eta[last] {
            return 1.0;
        }
        let h = self.eta[1] - self.eta[0];
        let i = (e / h).floor() as usize;
        let i = i.min(last - 1);
        let t = (e - self.eta[i]) / (self.eta[i + 1] - self.eta[i]);
        self.fp[i] * (1.0 - t) + self.fp[i + 1] * t
    }
}

// ─── Per-station measurement ─────────────────────────────────────────────────
//
// Everything below is normalised by the **local boundary-layer edge state**
// `(u_e, ρ_e)` rather than by the freestream `(U∞, ρ∞)`.  That is the textbook
// convention — Blasius' `U∞` *is* the edge velocity of the layer, and `Re_x`,
// `C_f`, `δ₉₉`, `δ*` and `θ` are all defined against it — and it is what makes
// the comparison well-posed in a finite domain, where the far field sits a
// fraction of a percent off `U∞` because of the layer's own displacement effect.
//
// To stop that convention from *hiding* a badly set-up domain, `u_e/U∞` is a
// reported diagnostic AND a hard gate (`tol_edge`): if the far field has drifted
// more than a percent or two from the freestream the case is rejected, because
// then the plate is no longer in a uniform stream and Blasius does not apply.

/// Everything measured in one wall-normal column.
#[derive(Clone)]
struct Station {
    /// Target and achieved `Re_x` (the achieved one uses the cell-centre `x` and
    /// the local edge state).
    re_x_target: f64,
    re_x: f64,
    /// Distance from the **leading edge** (what Blasius calls `x`).
    x: f64,
    /// Absolute mesh `x` of the column, for cross-referencing the field dump.
    x_abs: f64,
    /// Column samples: `(y, u/u_e, η)`, with `η = y √(ρ_e u_e/(μ x))`.
    prof: Vec<(f64, f64, f64)>,
    cf: f64,
    delta99: f64,
    /// `δ₉₉ √(Re_x)/x`, directly comparable to `η₉₉`.
    eta99: f64,
    /// `C_f √(Re_x)`, directly comparable to `2 f''(0)`.
    cf_scaled: f64,
    dstar_scaled: f64,
    theta_scaled: f64,
    /// `u_e/U∞` — far-field drift. Gated, not just reported.
    u_edge_ratio: f64,
    /// `ρ_e/ρ∞` — the compressible thermodynamic perturbation, reported.
    rho_edge_ratio: f64,
    /// Cell-thickness-weighted `η` centroid of the cells that actually entered the
    /// edge average (or the `η` of the fallback cell). Reported so a too-coarse far
    /// field — and a sample height that moves with the mesh — is visible rather
    /// than inferred. This used to report the window *midpoint*, which is not where
    /// the sample lands on a graded mesh.
    eta_edge_sample: f64,
    /// How many cell centres fell inside `η ∈ [eta_edge_lo, eta_max]`.
    n_edge_cells: usize,
    /// True when no cell centre fell in the window and the nearest-cell fallback
    /// was used. One of the two suspects for `δ*`'s non-monotone ladder; recorded
    /// so it can be ruled in or out from the committed JSON.
    edge_fallback: bool,
    /// `δ*`/`θ` integrated with a piecewise-**linear** reconstruction through the
    /// wall value `u = 0` and the cell centres, instead of the midpoint rule on
    /// cells. Midpoint and trapezoid bracket the quadrature error from opposite
    /// sides, so `*_scaled − *_pwl` measures how much of the reported error is
    /// quadrature rather than solution.
    dstar_pwl_scaled: f64,
    theta_pwl_scaled: f64,
    /// The `η ∈ [η₉₉, η_max]` segment of each integral, scaled the same way. The
    /// Blasius values are 0.004889 and 0.004864, so this isolates how much of the
    /// integral comes from outside the layer — i.e. from the `η_max` cut region.
    dstar_outer_scaled: f64,
    theta_outer_scaled: f64,
    /// `max(u)/U∞` over `η ∈ [5, 12]`: the far-field over-speed, independent of the
    /// edge-window convention.
    u_far_ratio: f64,
    /// Cells with `y ≤ δ₉₉`: the resolution actually delivered at this station.
    cells_in_delta: usize,
}

/// Sample column `i` of the mesh and reduce it to a [`Station`].
///
/// Two passes: the first builds `η` from the freestream so the edge window can be
/// located at all, the second rebuilds everything from the edge state it found.
/// `u_e`/`ρ_e` are the cell-thickness-weighted averages over
/// `η ∈ [eta_edge_lo, eta_max]` — comfortably outside `η₉₉ = 4.91`, comfortably
/// inside the domain.
#[allow(clippy::too_many_arguments)]
fn measure(
    mesh: &UniformMesh,
    state: &CfdState,
    gas: &IdealGas,
    i: usize,
    x_le: f64,
    re_x_target: f64,
    u_inf: f64,
    rho_inf: f64,
    mu: f64,
    eta_edge_lo: f64,
    eta_max: f64,
    eta99_ref: f64,
) -> Station {
    let [_, nj, nk] = mesh.dims();
    let km = nk / 2;
    let x_abs = mesh.cell_centroid(mesh.idx(i, 0, km))[0];
    let x = x_abs - x_le; // Blasius x is measured from the leading edge
    assert!(x > 0.0, "station column sits upstream of the leading edge");

    // Raw column: (y, dy, u, rho).
    let col: Vec<(f64, f64, f64, f64)> = (0..nj)
        .map(|j| {
            let c = mesh.idx(i, j, km);
            let u = &state.u[c];
            (mesh.cell_centroid(c)[1], mesh.spacing(1, j), u.rho_u / u.rho, u.rho)
        })
        .collect();

    // ── pass 1: locate the edge window using the freestream scaling ──────────
    let eta_scale_inf = (rho_inf * u_inf / (mu * x)).sqrt();
    let in_window = |y: f64, scale: f64| {
        let e = y * scale;
        e >= eta_edge_lo && e <= eta_max
    };
    // Returns (u_e, rho_e, n_cells, dy-weighted eta centroid of those cells).
    // The centroid is reported, not assumed: on a graded mesh the cells inside the
    // window grow outward, so the sample lands ABOVE the window midpoint, and by a
    // mesh-dependent amount. Reporting the midpoint (as this did) hid that.
    let edge_avg = |scale: f64| -> (f64, f64, usize, f64) {
        let (mut wsum, mut usum, mut rsum, mut esum, mut n) = (0.0, 0.0, 0.0, 0.0, 0usize);
        for &(y, dy, u, rho) in &col {
            if in_window(y, scale) {
                wsum += dy;
                usum += u * dy;
                rsum += rho * dy;
                esum += y * scale * dy;
                n += 1;
            }
        }
        if n == 0 {
            (f64::NAN, f64::NAN, 0, f64::NAN)
        } else {
            (usum / wsum, rsum / wsum, n, esum / wsum)
        }
    };
    // If the stretched mesh puts no cell centre inside the window (it is only
    // ~0.4 δ₉₉ wide, and the cells out there are coarse), fall back to the single
    // cell closest to the window's midpoint. Either way the sample sits outside
    // the layer: the assert below pins that.
    let eta_mid = 0.5 * (eta_edge_lo + eta_max);
    // (u_e, rho_e, n_cells, eta centroid, fallback?)
    let edge_state = |scale: f64| -> (f64, f64, usize, f64, bool) {
        let (u, r, n, cen) = edge_avg(scale);
        if n >= 1 {
            return (u, r, n, cen, false);
        }
        let mid_y = eta_mid / scale;
        let mut best = (f64::INFINITY, f64::NAN, f64::NAN, 0.0);
        for &(y, _, u, rho) in &col {
            let d = (y - mid_y).abs();
            if d < best.0 {
                best = (d, u, rho, y * scale);
            }
        }
        (best.1, best.2, 0, best.3, true)
    };
    let (u_e1, rho_e1, _, _, _) = edge_state(eta_scale_inf);
    assert!(
        u_e1.is_finite() && u_e1 > 0.0 && rho_e1 > 0.0,
        "station x = {x:.4} m: no edge sample found",
    );

    // ── pass 2: rebuild from the edge state ──────────────────────────────────
    let eta_scale_1 = (rho_e1 * u_e1 / (mu * x)).sqrt();
    let (u_e, rho_e, n_edge, eta_sample, edge_fallback) = edge_state(eta_scale_1);
    assert!(u_e.is_finite() && rho_e > 0.0, "edge state not resolved");
    assert!(
        eta_sample > 5.2 && eta_sample <= eta_max + 1e-9,
        "station x = {x:.4} m: the edge sample landed at eta = {eta_sample:.3}, which is \
         not safely outside the layer (eta_99 = 4.91). Raise grid.ny, or lower \
         validation.eta_edge_lo / raise validation.eta_max.",
    );
    let nu_e = mu / rho_e;
    let re_x = u_e * x / nu_e;
    let eta_scale = (u_e / (nu_e * x)).sqrt();

    let prof: Vec<(f64, f64, f64)> =
        col.iter().map(|&(y, _, u, _)| (y, u / u_e, y * eta_scale)).collect();

    // Wall shear from a one-sided quadratic through (0,0), (y0,u0), (y1,u1):
    // fitting u = A y + B y² and taking A = du/dy|_wall. Second-order, and it
    // builds in the exact no-slip condition at the wall face y = 0.
    let (y0, u0) = (col[0].0, col[0].2);
    let (y1, u1) = (col[1].0, col[1].2);
    let dudy_w = (u0 * y1 * y1 - u1 * y0 * y0) / (y0 * y1 * (y1 - y0));
    let cf = 2.0 * mu * dudy_w / (rho_e * u_e * u_e);

    // δ₉₉: first upward crossing of u/u_e = 0.99, linearly interpolated. The
    // segment below the first cell centre runs from the wall value u = 0.
    let mut delta99 = f64::NAN;
    let mut prev = (0.0, 0.0);
    for &(y, r, _) in &prof {
        if prev.1 < 0.99 && r >= 0.99 {
            delta99 = prev.0 + (0.99 - prev.1) * (y - prev.0) / (r - prev.1);
            break;
        }
        prev = (y, r);
    }
    assert!(
        delta99.is_finite(),
        "station x = {x:.4} m: u/u_e never reaches 0.99 anywhere in the column — \
         the solution is not a boundary layer (or u_e was mis-sampled)",
    );

    // Integral thicknesses, incompressible definitions to match the reference,
    // integrated over y in [0, y(eta_max)] with the last cell clipped to the cut.
    // A window is essential: integrating the whole column to H = 13 δ₉₉ would make
    // δ* and θ hostage to a per-mille error in the far-field velocity (over 13 δ
    // of height, a 0.1 % offset is a 1.3 % of δ error in δ*).
    let y_cut = eta_max / eta_scale;
    let y_99_ref = eta99_ref / eta_scale;
    let mut dstar = 0.0;
    let mut theta = 0.0;
    // Same integrals restricted to y in [y(eta_99), y_cut]: the part of each
    // integral that comes from OUTSIDE the layer, i.e. from the cut region.
    let mut dstar_outer = 0.0;
    let mut theta_outer = 0.0;
    for (w, &(y, dy, _, _)) in col.iter().enumerate() {
        let r = prof[w].1;
        let lo = y - 0.5 * dy;
        let hi = y + 0.5 * dy;
        if lo >= y_cut {
            break;
        }
        let dyc = hi.min(y_cut) - lo;
        dstar += (1.0 - r) * dyc;
        theta += r * (1.0 - r) * dyc;
        let dyo = (hi.min(y_cut) - lo.max(y_99_ref)).max(0.0);
        dstar_outer += (1.0 - r) * dyo;
        theta_outer += r * (1.0 - r) * dyo;
    }

    // Second quadrature of the SAME discrete profile: piecewise-linear through the
    // wall value u = 0 and the cell centres, integrated exactly, clipped at y_cut.
    // Midpoint-on-cells and this trapezoid straddle the true integral of the
    // reconstructed profile from opposite sides (their leading errors are
    // -h^2 g''/24 and +h^2 g''/12), so the difference is a direct measurement of
    // how much of the reported error is quadrature rather than solution.
    let (mut dstar_pwl, mut theta_pwl) = (0.0, 0.0);
    {
        let g = |r: f64| (1.0 - r, r * (1.0 - r));
        let mut y_prev = 0.0;
        let mut r_prev = 0.0; // exact no-slip at the wall face
        for &(y, r, _) in &prof {
            let (ya, yb) = (y_prev, y.min(y_cut));
            if yb > ya {
                // linear in y, so the integrand is evaluated at the sub-interval ends
                let t = (yb - y_prev) / (y - y_prev);
                let r_b = r_prev + t * (r - r_prev);
                let (da, ta) = g(r_prev);
                let (db, tb) = g(r_b);
                dstar_pwl += 0.5 * (da + db) * (yb - ya);
                theta_pwl += 0.5 * (ta + tb) * (yb - ya);
            }
            if y >= y_cut {
                break;
            }
            y_prev = y;
            r_prev = r;
        }
    }

    // Far-field over-speed, independent of the edge-window convention: the largest
    // u/U_inf anywhere in eta in [5, 12]. If this does not converge to 1 with the
    // mesh, the residual is an inflow/far-field modelling error, not discretization.
    let u_far_ratio = col
        .iter()
        .filter(|&&(y, _, _, _)| {
            let e = y * eta_scale;
            (5.0..=12.0).contains(&e)
        })
        .map(|&(_, _, u, _)| u / u_inf)
        .fold(f64::NAN, f64::max);

    let cells_in_delta = prof.iter().filter(|p| p.0 <= delta99).count();
    let _ = gas;

    Station {
        re_x_target,
        re_x,
        x,
        x_abs,
        cf,
        delta99,
        eta99: delta99 * re_x.sqrt() / x,
        cf_scaled: cf * re_x.sqrt(),
        dstar_scaled: dstar * re_x.sqrt() / x,
        theta_scaled: theta * re_x.sqrt() / x,
        u_edge_ratio: u_e / u_inf,
        rho_edge_ratio: rho_e / rho_inf,
        eta_edge_sample: eta_sample,
        n_edge_cells: n_edge,
        edge_fallback,
        dstar_pwl_scaled: dstar_pwl * re_x.sqrt() / x,
        theta_pwl_scaled: theta_pwl * re_x.sqrt() / x,
        dstar_outer_scaled: dstar_outer * re_x.sqrt() / x,
        theta_outer_scaled: theta_outer * re_x.sqrt() / x,
        u_far_ratio,
        cells_in_delta,
        prof,
    }
}

/// `η`-weighted relative L2 of `u/u_e` against `f'(η)` over `η ∈ [0, η_max]`.
///
/// The weight is the cell thickness, so this is the discrete form of
/// `√( ∫₀^{η_max} (u/u_e − f')² dη / η_max )` — an integral norm, not a per-cell
/// RMS, so the wall-clustered cells do not dominate it. `nu_factor` scales the
/// viscosity used to build `η` (1.0 for the real comparison; the negative control
/// passes a deliberately wrong value).
fn profile_l2(st: &Station, bl: &Blasius, eta_max: f64, nu_factor: f64) -> f64 {
    let s = nu_factor.sqrt().recip(); // eta' = eta / sqrt(nu_factor)
    let mut num = 0.0;
    let mut den = 0.0;
    for w in 0..st.prof.len() {
        let (_, r, eta) = st.prof[w];
        let eta_p = eta * s;
        if eta_p > eta_max {
            break;
        }
        // Cell thickness in eta: from the neighbouring sample spacing.
        let lo = if w == 0 { 0.0 } else { 0.5 * (st.prof[w - 1].2 + eta) * s };
        let hi = if w + 1 < st.prof.len() {
            0.5 * (eta + st.prof[w + 1].2) * s
        } else {
            eta_p
        };
        let dw = (hi.min(eta_max) - lo).max(0.0);
        let e = r - bl.fp_at(eta_p);
        num += dw * e * e;
        den += dw;
    }
    (num / den).sqrt()
}

/// Leading-edge position, as a resource for [`leading_edge_slip_system`].
#[derive(Clone, Copy)]
struct LeadingEdge(f64);

/// `Boundary`, registered *after* the stock boundary fill so it overrides the
/// y-lo ghosts: make the wall a **symmetry (slip) plane upstream of the leading
/// edge** and leave it no-slip downstream.
///
/// # Why this is not optional
///
/// With the plate's leading edge sitting *in* the inflow plane, the measured
/// far field ran ~3 % fast and carried ~135 Pa of excess total pressure (measured
/// — see the README's "far-field over-speed" section). The mechanism is the
/// velocity inlet: [`SubsonicInflow`] prescribes `(ρ, u, T)` and extrapolates `p`
/// from the interior. The leading edge raises the wall pressure by ~270 Pa at the
/// first cell, so the inlet kept feeding the *same* mass flux at that raised
/// pressure — injecting total pressure, which then convected downstream as a
/// spurious jet outside the layer. (Raising the far-field height from 0.2 m to
/// 0.8 m changed nothing, which is what ruled out domain blockage.)
///
/// Putting a symmetry plane ahead of the plate is the standard flat-plate
/// verification layout for exactly this reason: the inlet then sees essentially
/// undisturbed pressure, and the leading-edge singularity is no longer wedged
/// into the inflow corner. `x` in every Blasius formula is measured from the
/// leading edge, not from the inlet.
///
/// The `BoundaryCondition` trait is position-free by design (owner state + side
/// only), so an `x`-dependent wall cannot be a stock BC; it lives here as a
/// case-local system, the same way the cylinder benchmark's parabolic inlet does.
fn leading_edge_slip_system(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    le: Res<LeadingEdge>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let ng = mesh.n_ghost();
    let [ni, _, nk] = mesh.dims();
    for k in 0..nk {
        let kr = k + ng;
        for i in 0..ni {
            let ir = i + ng;
            let first = mesh.idx_raw(ir, ng, kr);
            if mesh.cell_centroid(first)[0] >= le.0 {
                continue; // plate: leave the NoSlipWall ghosts alone
            }
            // Symmetry: reflect only the wall-normal momentum.
            let mut ghost = state.u[first];
            ghost.rho_v = -ghost.rho_v;
            for gj in 0..ng {
                state.u[mesh.idx_raw(ir, gj, kr)] = ghost;
            }
        }
    }
}

/// Exponentially graded wall-normal edges, `ny + 1` of them, `y_0 = 0`, `y_ny = H`.
fn graded_y_edges(ny: usize, height: f64, a: f64) -> Vec<f64> {
    assert!(a > 1e-6, "stretch must be positive (use a small value for near-uniform)");
    let denom = a.exp() - 1.0;
    (0..=ny)
        .map(|j| height * (((a * j as f64) / ny as f64).exp() - 1.0) / denom)
        .collect()
}

fn esc(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn main() {
    let path = std::env::args().nth(1).expect(
        "usage: bench_blasius_plate <case.toml>  (see examples/bench_blasius_plate/config.toml)",
    );
    let toml_src =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"));
    let cfg = Config::from_str(&toml_src);

    let flow: FlowCfg = cfg.section("flow");
    let grid: GridCfg = cfg.section("grid");
    let num: NumCfg = cfg.section("solver");
    let run: RunCfg = cfg.section("run");
    let valid: ValidCfg = cfg.section("validation");
    let out: OutCfg = cfg.section("output");

    // `Config::section` silently hands back `T::default()` for a missing section,
    // which would quietly run a 1x1 mesh. Refuse that instead.
    assert!(flow.rho > 0.0 && flow.t > 0.0 && flow.mach > 0.0, "[flow] missing or incomplete");
    assert!(flow.reynolds_l > 0.0 && flow.plate_length > 0.0, "[flow] missing reynolds_l/plate_length");
    assert!(grid.nx >= 8 && grid.ny >= 8, "[grid] missing or too coarse (nx, ny >= 8)");
    assert!(grid.ng >= 1, "[grid] ng must be >= 1");
    assert!(grid.height > 0.0 && grid.stretch > 0.0, "[grid] missing height/stretch");
    assert!(grid.x_le_over_l > 0.0, "[grid] missing x_le_over_l (leading-edge offset)");
    assert!(
        grid.x_max_over_l >= grid.x_le_over_l + 1.0,
        "[grid] x_max_over_l ({}) must leave a full plate length past the leading \
         edge at {}",
        grid.x_max_over_l, grid.x_le_over_l,
    );
    assert!(grid.z_thickness > 0.0, "[grid] missing z_thickness");
    assert!(num.cfl > 0.0, "[solver] missing cfl");
    assert!(run.flow_throughs > 0.0 && run.sample_every_ft > 0.0, "[run] missing flow_throughs/sample_every_ft");
    assert!(run.window_frac > 0.0 && run.window_frac <= 1.0, "[run] window_frac must be in (0, 1]");
    assert!(valid.re_x.len() >= 3, "[validation] need at least 3 Re_x stations");
    assert!(
        valid.re_x.windows(2).all(|w| w[1] > w[0]),
        "[validation] re_x must be strictly increasing",
    );
    assert!(
        valid.re_x[valid.re_x.len() - 1] / valid.re_x[0] >= 9.9,
        "[validation] re_x must span at least a decade (got {:.3}x)",
        valid.re_x[valid.re_x.len() - 1] / valid.re_x[0],
    );
    assert!(valid.eta_max > 1.0 && !valid.reference.is_empty(), "[validation] missing eta_max/reference");
    let bl = Blasius::load(&valid.reference);
    assert!(
        valid.eta_edge_lo > bl.eta99 && valid.eta_edge_lo < valid.eta_max,
        "[validation] eta_edge_lo must lie strictly between eta_99 = {:.4} and eta_max = {}",
        bl.eta99, valid.eta_max,
    );
    assert!(valid.tol_edge > 0.0, "[validation] missing tol_edge");
    assert!(valid.tol_profile > 0.0 && valid.tol_delta99 > 0.0 && valid.tol_cf > 0.0,
            "[validation] missing tolerances");
    assert!(valid.tol_dstar > 0.0 && valid.tol_theta > 0.0,
            "[validation] missing tol_dstar/tol_theta");
    assert!(valid.wrong_nu_factor > 0.0 && (valid.wrong_nu_factor - 1.0).abs() > 0.1,
            "[validation] wrong_nu_factor must differ from 1 (it is the negative control)");
    assert!(!out.json.is_empty(), "[output] missing json path");
    // `FastFluxPlugin` is the first-order structured sweep; MUSCL would need
    // `MusclPlugin` (and ng >= 2) instead. Refuse a config that asks for MUSCL and
    // would silently not get it.
    assert!(
        !num.muscl,
        "[solver] muscl = true is not wired here: this case uses FastFluxPlugin \
         (first-order HLLC). Switching to MUSCL means swapping in MusclPlugin and \
         raising grid.ng to 2 — see the README's accuracy discussion.",
    );


    // ── Derived case parameters ──────────────────────────────────────────────
    let gas = IdealGas::air();
    let p_inf = flow.rho * R_GAS * flow.t;
    let a_inf = (gas.gamma * R_GAS * flow.t).sqrt();
    let u_inf = flow.mach * a_inf;
    let l_plate = flow.plate_length;
    // Constant mu pinned by Re_L -> nu is an exact known number.
    let mu = flow.rho * u_inf * l_plate / flow.reynolds_l;
    let nu = mu / flow.rho;
    let x_max = grid.x_max_over_l * l_plate;
    // The staircase plate's leading edge is the cell FACE below the first cell
    // whose centre lies at or past the requested x_le (that is where
    // `leading_edge_slip_system` stops reflecting only v and lets NoSlipWall
    // stand). A nominal x_le that is not a face therefore puts the real origin up
    // to dx/2 away from the x used in every sqrt(Re_x) scaling — a relative error
    // dx/(2x) in x, hence dx/(4x) in every thickness coefficient and -dx/(4x) in
    // C_f sqrt(Re_x). At the first station (x ~ 0.1 L) that is +-1.8 % on the
    // 204x45 rung, where dx = 1.45L/204 does not divide 0.3 L, and 0 on the 145x32
    // and 290x64 rungs, where it does. MEASURED: that is what made delta*'s
    // observed order come out negative (see the README's delta* diagnosis).
    //
    // So snap x_le onto the nearest x-face. The plate start then differs between
    // rungs by less than dx/2, but it is EXACT on every rung, which is what the
    // Blasius scaling needs.
    let dx = x_max / grid.nx as f64;
    let x_le_nominal = grid.x_le_over_l * l_plate;
    let x_le = (x_le_nominal / dx).round().max(1.0) * dx;
    let x_le_offset = x_le - x_le_nominal;

    let delta99_l = bl.eta99 * l_plate / flow.reynolds_l.sqrt();

    let y_edges = graded_y_edges(grid.ny, grid.height, grid.stretch);
    let dy_wall = y_edges[1] - y_edges[0];
    let mesh_cfg = UniformMeshConfig {
        nx: grid.nx,
        ny: grid.ny,
        nz: 1,
        ng: grid.ng,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [x_max, grid.height, grid.z_thickness],
        y_edges: Some(y_edges),
        z_edges: None,
    };

    // ── App assembly ─────────────────────────────────────────────────────────
    // Uniform freestream initial condition: no Blasius profile is seeded, so the
    // layer has to be grown by the solver itself from an impulsive start.
    let (rho0, t0) = (flow.rho, flow.t);
    let init = move |_x: Vec3| gas.prim_to_cons(&PrimVar::new(rho0, u_inf, 0.0, 0.0, p_inf, t0));

    let bcs = BoundaryRegistry::default()
        // Velocity inlet: prescribes (rho, u, T), extrapolates p.
        .with(BoundarySide::XLo, SubsonicInflow { rho: flow.rho, u: u_inf, v: 0.0, w: 0.0, t: flow.t })
        .with(BoundarySide::XHi, PressureOutlet { p: p_inf })
        // The plate: a mesh line, adiabatic no-slip, leading edge at x = 0.
        .with(BoundarySide::YLo, NoSlipWall)
        // Pressure far field: lets the displacement-induced v leave, so the layer
        // is not blocked the way a slip lid would block it.
        .with(BoundarySide::YHi, PressureOutlet { p: p_inf })
        // Exactly z-invariant.
        .with_axis(2, SlipWall);

    // No `muscl` field: `SolverConfig::muscl` was deleted on `main`
    // (cfd-efvm-muscl-config-flag-and-clippy-retry) because nothing ever read it,
    // and `SolverConfig` now carries `deny_unknown_fields`. Spatial order here is
    // the plugin choice — `FastFluxPlugin` below — and the `[solver] muscl` key in
    // this bench's own `config.toml` is still parsed into `num.muscl` purely so the
    // assertion above can refuse `muscl = true` loudly instead of ignoring it.
    let solver_cfg = SolverConfig { cfl: num.cfl, fixed_dt: None, viscous: true };
    let integrator = match num.integrator.as_str() {
        "euler" => IntegratorPlugin::euler(),
        "rk3" => IntegratorPlugin::rk3(),
        other => panic!("solver.integrator must be \"euler\" or \"rk3\", got {other:?}"),
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin);
    // Pin a constant mu (overrides the default Sutherland law) so nu is exact.
    app.add_resource(Viscosity::Constant(mu));
    app.add_resource(LeadingEdge(x_le));
    app.add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        // After BoundaryPlugin, so it runs after the stock fill in the same
        // `Boundary` phase: symmetry plane upstream of the leading edge.
        .add_update_system(leading_edge_slip_system, field_core::MeshScheduleSet::Boundary)
        // HLLC, not Rusanov: Rusanov's numerical viscosity smears the tangential
        // (streamwise) momentum across y-faces and would add to the physical mu,
        // reporting an effective viscosity instead of the one we set. HLLC keeps
        // the contact wave, so u is advected across y-faces essentially
        // dissipation-free. Same argument as the plane-Poiseuille gate.
        .add_plugins(FastFluxPlugin::new(Hllc))
        .add_plugins(integrator)
        .add_plugins(SolverPlugin::<UniformMesh>::new(solver_cfg));
    app.prepare();

    // ── Station columns ──────────────────────────────────────────────────────
    // Each target Re_x maps to x = Re_x nu / U; take the column whose cell centre
    // is closest, and report the Re_x that column actually sits at.
    let station_i: Vec<usize> = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let [ni, _, nk] = mesh.dims();
        valid
            .re_x
            .iter()
            .map(|&rex| {
                let x_t = x_le + rex * nu / u_inf;
                assert!(
                    x_t <= x_max,
                    "station Re_x = {rex} needs x = {x_t:.4} m, beyond the domain ({x_max} m)",
                );
                (0..ni)
                    .min_by(|&a, &b| {
                        let xa = (mesh.cell_centroid(mesh.idx(a, 0, nk / 2))[0] - x_t).abs();
                        let xb = (mesh.cell_centroid(mesh.idx(b, 0, nk / 2))[0] - x_t).abs();
                        xa.partial_cmp(&xb).unwrap()
                    })
                    .unwrap()
            })
            .collect()
    };

    let t_ft = l_plate / u_inf;
    let t_final = run.flow_throughs * t_ft;
    let t_sample = run.sample_every_ft * t_ft;

    println!("# Blasius flat-plate boundary layer  (dev_field_efvm viscous gate)");
    println!("# reference: {} (independent RK4 shooting; see blasius_reference.py)", valid.reference);
    println!(
        "# f''(0) = {:.9}   eta_99 = {:.6}   C_f sqrt(Re_x) ref = {:.6}",
        bl.fpp0, bl.eta99, 2.0 * bl.fpp0
    );
    println!(
        "# U_inf = {u_inf:.4} m/s   a_inf = {a_inf:.3} m/s   M = {:.4}   rho = {} kg/m^3   T = {} K",
        flow.mach, flow.rho, flow.t
    );
    println!(
        "# mu = {mu:.6e} Pa.s (CONSTANT)   nu = {nu:.6e} m^2/s   Re_L = {:.1}   L = {l_plate} m",
        flow.reynolds_l
    );
    println!(
        "# mesh {}x{} (+{} ghost)   x in [0,{x_max}]  dx = {dx:.4e}   H = {}  stretch a = {}",
        grid.nx, grid.ny, grid.ng, grid.height, grid.stretch
    );
    println!(
        "# leading edge at x = {x_le:.6} m (cell face; requested {x_le_nominal:.6}, snapped by \
         {x_le_offset:+.3e} m = {:+.2} % of dx). Symmetry plane upstream; Blasius x measured \
         from the face.",
        100.0 * x_le_offset / dx,
    );
    println!(
        "# dy_wall = {dy_wall:.4e} m   H/delta99(L) = {:.2}   delta99(L) = {delta99_l:.4e} m",
        grid.height / delta99_l
    );
    println!(
        "# run {} flow-throughs (t_final = {t_final:.5e} s, 1 ft = {t_ft:.5e} s), integrator = {}",
        run.flow_throughs, num.integrator
    );
    println!("#");

    // ── March ────────────────────────────────────────────────────────────────
    // History of C_f at each station, for the anti-transient (plateau) gate.
    let mut history: Vec<Vec<f64>> = vec![Vec::new(); station_i.len()];
    let mut hist_t: Vec<f64> = Vec::new();
    let mut next_sample = t_sample;
    let wall_clock = std::time::Instant::now();
    let mut steps = 0usize;

    let sample = |app: &App| -> Vec<Station> {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        station_i
            .iter()
            .zip(&valid.re_x)
            .map(|(&i, &rex)| measure(&mesh, &state, &gas, i, x_le, rex, u_inf, flow.rho, mu,
                                      valid.eta_edge_lo, valid.eta_max, bl.eta99))
            .collect()
    };

    println!("#    t/ft      step        {}", valid.re_x.iter().map(|r| format!("Cf*sqrt(Re_x)@{r:.0}")).collect::<Vec<_>>().join("  "));
    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= t_final {
            break;
        }
        app.run();
        steps += 1;
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= next_sample || t >= t_final {
            next_sample += t_sample;
            let sts = sample(&app);
            hist_t.push(t / t_ft);
            for (h, s) in history.iter_mut().zip(&sts) {
                h.push(s.cf_scaled);
            }
            println!(
                "{:>9.4} {:>9}        {}",
                t / t_ft,
                steps,
                sts.iter().map(|s| format!("{:>12.5}", s.cf_scaled)).collect::<Vec<_>>().join("  "),
            );
        }
    }
    let secs = wall_clock.elapsed().as_secs_f64();

    // ── Physicality guard ────────────────────────────────────────────────────
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        assert!(
            state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0 && u.rho_e.is_finite()),
            "flat-plate run went non-physical",
        );
    }

    let stations = sample(&app);

    // ── Metrics and verdict ──────────────────────────────────────────────────
    let eta99_ref = bl.eta99;
    let cf_ref = 2.0 * bl.fpp0;
    let n_hist = hist_t.len();
    let w_start = n_hist.saturating_sub(((run.window_frac * n_hist as f64).ceil() as usize).max(2));

    struct Verdict {
        l2: f64,
        l2_wrong: f64,
        e_d99: f64,
        e_cf: f64,
        e_dstar: f64,
        e_theta: f64,
        e_edge: f64,
        ptp: f64,
        advisory: bool,
        pass: bool,
    }
    let mut verdicts = Vec::new();
    for (k, st) in stations.iter().enumerate() {
        let l2 = profile_l2(st, &bl, valid.eta_max, 1.0);
        let l2_wrong = profile_l2(st, &bl, valid.eta_max, valid.wrong_nu_factor);
        let e_d99 = (st.eta99 - eta99_ref).abs() / eta99_ref;
        let e_cf = (st.cf_scaled - cf_ref).abs() / cf_ref;
        let e_dstar = (st.dstar_scaled - bl.dstar_coef).abs() / bl.dstar_coef;
        let e_theta = (st.theta_scaled - bl.theta_coef).abs() / bl.theta_coef;
        let win = &history[k][w_start..];
        let mean = win.iter().sum::<f64>() / win.len() as f64;
        let hi = win.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let lo = win.iter().cloned().fold(f64::INFINITY, f64::min);
        let ptp = if mean.abs() > 0.0 { (hi - lo) / mean.abs() } else { f64::INFINITY };
        let e_edge = (st.u_edge_ratio - 1.0).abs();
        let advisory = valid.advisory_stations.contains(&k);
        let pass = l2 <= valid.tol_profile
            && e_d99 <= valid.tol_delta99
            && e_cf <= valid.tol_cf
            && e_dstar <= valid.tol_dstar
            && e_theta <= valid.tol_theta
            && e_edge <= valid.tol_edge
            && ptp <= valid.steady_ptp_tol
            && l2_wrong >= valid.neg_control_min_ratio * valid.tol_profile;
        verdicts.push(Verdict {
            l2, l2_wrong, e_d99, e_cf, e_dstar, e_theta, e_edge, ptp, advisory, pass,
        });
    }

    println!("#");
    println!("# ── result ({} wall-clock s, {steps} steps) ───────────────────────", secs as u64);
    println!("# station gates: profile L2 <= {:.3}, |Cf err| <= {:.3}, |d* err| <= {:.3}, |theta err| <= {:.3},",
             valid.tol_profile, valid.tol_cf, valid.tol_dstar, valid.tol_theta);
    println!("#                |d99 err| <= {:.3}, |u_e/U-1| <= {:.3}, Cf(t) ptp <= {:.3}",
             valid.tol_delta99, valid.tol_edge, valid.steady_ptp_tol);
    println!("# delta_99 sensitivity 1/f''(eta_99) = {:.1}: a 1 % error in the outer profile",
             bl.delta99_sensitivity);
    println!("#   moves eta_99 by {:.0} % — which is why the d99 band is wide and why d* and",
             100.0 * bl.delta99_sensitivity / bl.eta99);
    println!("#   theta (integrals of the same profile, no such amplification) are gated too.");
    println!("# all metrics use the LOCAL EDGE state (u_e, rho_e) averaged over eta in [{}, {}]",
             valid.eta_edge_lo, valid.eta_max);
    println!("#");
    println!("#   Re_x        x[m]   N_cells(delta)   Cf*sqrt(Re_x)   err      eta_99    err      profL2   negctl   Cf ptp   u_e/U    rho_e/rho");
    for (st, v) in stations.iter().zip(&verdicts) {
        println!(
            "{}{:>8.0} {:>11.5} {:>14} {:>15.5} {:>7.2}% {:>10.4} {:>7.2}% {:>8.4} {:>8.4} {:>8.2}% {:>7.4} {:>10.4}",
            if v.advisory { "A" } else { " " },
            st.re_x,
            st.x,
            st.cells_in_delta,
            st.cf_scaled,
            100.0 * v.e_cf,
            st.eta99,
            100.0 * v.e_d99,
            v.l2,
            v.l2_wrong,
            100.0 * v.ptp,
            st.u_edge_ratio,
            st.rho_edge_ratio,
        );
    }
    println!("#   reference:                        {cf_ref:>15.5}          {eta99_ref:>10.4}");
    println!("#");
    println!("# integral thicknesses (GATED; reference: delta* {:.6}, theta {:.6})",
             bl.dstar_coef, bl.theta_coef);
    println!("#   Re_x     delta*sqrt(Re_x)/x   err      theta*sqrt(Re_x)/x   err");
    for (st, v) in stations.iter().zip(&verdicts) {
        println!(
            "{:>8.0} {:>20.5} {:>7.2}% {:>20.5} {:>7.2}%",
            st.re_x, st.dstar_scaled, 100.0 * v.e_dstar, st.theta_scaled, 100.0 * v.e_theta,
        );
    }
    println!("# (A = advisory station: reported, not gated — see the README on the");
    println!("#  leading-edge singularity and the O(Re_x^-1/2) second-order correction.)");
    println!("#");
    println!("# integral-thickness DIAGNOSTICS (not gated) — what the reported error is made of.");
    println!("#   quad = the midpoint rule's OWN quadrature error, as a % of the reference,");
    println!("#          estimated as (midpoint - trapezoid)/3 on the SAME discrete profile:");
    println!("#          midpoint is I - h^2 g''/24, trapezoid is I + h^2 g''/12, so their");
    println!("#          difference is 3x the midpoint error. This is the share of the");
    println!("#          reported error that is quadrature rather than solution.");
    println!("#   outer = the eta in [{:.3}, {}] part of each integral (Blasius: d* 0.004889,", bl.eta99, valid.eta_max);
    println!("#          theta 0.004864): how much comes from outside the layer, i.e. the cut region.");
    println!("#   n_win / eta_cen = cells in the edge window and their dy-weighted eta centroid;");
    println!("#          fb = the nearest-cell fallback fired. u_far = max(u)/U_inf over eta in [5,12].");
    println!("#   Re_x   d*quad%  d*outer   th quad%  th outer   n_win  eta_cen  fb    u_far/U");
    for st in &stations {
        println!(
            "{:>8.0} {:>8.2} {:>9.5} {:>10.2} {:>9.5} {:>7} {:>8.3} {:>5} {:>10.5}",
            st.re_x,
            100.0 * (st.dstar_scaled - st.dstar_pwl_scaled) / (3.0 * bl.dstar_coef),
            st.dstar_outer_scaled,
            100.0 * (st.theta_scaled - st.theta_pwl_scaled) / (3.0 * bl.theta_coef),
            st.theta_outer_scaled,
            st.n_edge_cells,
            st.eta_edge_sample,
            if st.edge_fallback { "yes" } else { "no" },
            st.u_far_ratio,
        );
    }

    // ── Machine-readable output for sweep.py ─────────────────────────────────
    let json_path = std::path::Path::new(&out.json);
    if let Some(dir) = json_path.parent() {
        std::fs::create_dir_all(dir).ok();
    }
    let mut j = String::new();
    j.push_str("{\n");
    j.push_str(&format!("  \"label\": \"{}\",\n", esc(&out.label)));
    j.push_str(&format!("  \"nx\": {}, \"ny\": {}, \"ng\": {},\n", grid.nx, grid.ny, grid.ng));
    j.push_str(&format!("  \"height\": {}, \"stretch\": {}, \"dy_wall\": {dy_wall:.9e}, \"dx\": {dx:.9e},\n", grid.height, grid.stretch));
    j.push_str(&format!("  \"mach\": {}, \"reynolds_l\": {}, \"plate_length\": {l_plate}, \"x_le\": {x_le:.12}, \"x_le_nominal\": {x_le_nominal:.12}, \"x_le_offset\": {x_le_offset:.6e}, \"x_max\": {x_max},\n", flow.mach, flow.reynolds_l));
    j.push_str(&format!("  \"u_inf\": {u_inf:.9e}, \"rho_inf\": {}, \"t_inf\": {}, \"mu\": {mu:.9e}, \"nu\": {nu:.9e},\n", flow.rho, flow.t));
    j.push_str(&format!("  \"integrator\": \"{}\", \"cfl\": {}, \"muscl\": {},\n", esc(&num.integrator), num.cfl, num.muscl));
    j.push_str(&format!("  \"flow_throughs\": {}, \"steps\": {steps}, \"wall_seconds\": {secs:.3},\n", run.flow_throughs));
    j.push_str(&format!("  \"cf_ref\": {cf_ref:.12}, \"eta99_ref\": {eta99_ref:.12}, \"dstar_ref\": {:.12}, \"theta_ref\": {:.12}, \"delta99_sensitivity\": {:.9},\n", bl.dstar_coef, bl.theta_coef, bl.delta99_sensitivity));
    j.push_str(&format!("  \"tol_profile\": {}, \"tol_delta99\": {}, \"tol_cf\": {}, \"tol_dstar\": {}, \"tol_theta\": {}, \"tol_edge\": {}, \"steady_ptp_tol\": {},\n",
                        valid.tol_profile, valid.tol_delta99, valid.tol_cf, valid.tol_dstar, valid.tol_theta, valid.tol_edge, valid.steady_ptp_tol));
    j.push_str(&format!("  \"eta_max\": {}, \"eta_edge_lo\": {}, \"wrong_nu_factor\": {}, \"neg_control_min_ratio\": {},\n", valid.eta_max, valid.eta_edge_lo, valid.wrong_nu_factor, valid.neg_control_min_ratio));
    j.push_str("  \"history\": {\n");
    j.push_str(&format!("    \"t_over_ft\": [{}],\n", hist_t.iter().map(|v| format!("{v:.6}")).collect::<Vec<_>>().join(", ")));
    j.push_str(&format!("    \"cf_scaled\": [{}]\n", history.iter()
        .map(|h| format!("[{}]", h.iter().map(|v| format!("{v:.8}")).collect::<Vec<_>>().join(", ")))
        .collect::<Vec<_>>().join(", ")));
    j.push_str("  },\n");
    j.push_str("  \"stations\": [\n");
    for (k, (st, v)) in stations.iter().zip(&verdicts).enumerate() {
        j.push_str("    {\n");
        j.push_str(&format!("      \"re_x_target\": {}, \"re_x\": {:.6}, \"x\": {:.9}, \"x_abs\": {:.9},\n", st.re_x_target, st.re_x, st.x, st.x_abs));
        j.push_str(&format!("      \"cf\": {:.9e}, \"cf_scaled\": {:.9}, \"cf_rel_err\": {:.9},\n", st.cf, st.cf_scaled, v.e_cf));
        j.push_str(&format!("      \"delta99\": {:.9e}, \"eta99\": {:.9}, \"eta99_rel_err\": {:.9},\n", st.delta99, st.eta99, v.e_d99));
        j.push_str(&format!("      \"dstar_scaled\": {:.9}, \"dstar_rel_err\": {:.9}, \"theta_scaled\": {:.9}, \"theta_rel_err\": {:.9},\n", st.dstar_scaled, v.e_dstar, st.theta_scaled, v.e_theta));
        j.push_str(&format!("      \"profile_l2\": {:.9}, \"profile_l2_wrong_nu\": {:.9},\n", v.l2, v.l2_wrong));
        j.push_str(&format!("      \"cf_ptp\": {:.9}, \"u_edge_ratio\": {:.9}, \"rho_edge_ratio\": {:.9}, \"eta_edge_sample\": {:.6}, \"cells_in_delta\": {},\n", v.ptp, st.u_edge_ratio, st.rho_edge_ratio, st.eta_edge_sample, st.cells_in_delta));
        j.push_str(&format!("      \"n_edge_cells\": {}, \"edge_fallback\": {}, \"u_far_ratio\": {:.9},\n", st.n_edge_cells, st.edge_fallback, st.u_far_ratio));
        j.push_str(&format!("      \"dstar_pwl_scaled\": {:.9}, \"theta_pwl_scaled\": {:.9}, \"dstar_outer_scaled\": {:.9}, \"theta_outer_scaled\": {:.9},\n", st.dstar_pwl_scaled, st.theta_pwl_scaled, st.dstar_outer_scaled, st.theta_outer_scaled));
        j.push_str(&format!("      \"advisory\": {}, \"pass\": {},\n", v.advisory, v.pass));
        j.push_str(&format!("      \"eta\": [{}],\n", st.prof.iter().filter(|p| p.2 <= 10.0).map(|p| format!("{:.6}", p.2)).collect::<Vec<_>>().join(", ")));
        j.push_str(&format!("      \"u_over_ue\": [{}]\n", st.prof.iter().filter(|p| p.2 <= 10.0).map(|p| format!("{:.8}", p.1)).collect::<Vec<_>>().join(", ")));
        j.push_str(if k + 1 == stations.len() { "    }\n" } else { "    },\n" });
    }
    j.push_str("  ],\n");

    let gated: Vec<&Verdict> = verdicts.iter().filter(|v| !v.advisory).collect();
    let all_pass = gated.iter().all(|v| v.pass);
    j.push_str(&format!("  \"pass\": {all_pass}\n}}\n"));
    std::fs::write(json_path, &j).unwrap_or_else(|e| panic!("cannot write {}: {e}", out.json));
    println!("# wrote {}", out.json);

    // Optional raw-state dump: the station columns plus the top interior row.
    // This is the far-field diagnostic — it shows p(x) along the top boundary and
    // u(y), v(y), p(y) through each column, so a pressure drift or a lid-like top
    // boundary is visible rather than inferred.
    if !out.dump_csv.is_empty() {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let [ni, nj, nk] = mesh.dims();
        let km = nk / 2;
        let mut csv = String::from("kind,station,x,y,u,v,p,rho,t\n");
        let row = |c: usize, kind: &str, k: usize| -> String {
            let p = gas.cons_to_prim(&state.u[c]);
            let xy = mesh.cell_centroid(c);
            format!(
                "{kind},{k},{:.9},{:.9},{:.9},{:.9},{:.6},{:.9},{:.6}\n",
                xy[0], xy[1], p.u, p.v, p.p, p.rho, p.t
            )
        };
        for (k, &i) in station_i.iter().enumerate() {
            for j in 0..nj {
                csv.push_str(&row(mesh.idx(i, j, km), "column", k));
            }
        }
        for i in 0..ni {
            csv.push_str(&row(mesh.idx(i, nj - 1, km), "top", 0));
            csv.push_str(&row(mesh.idx(i, 0, km), "wall", 0));
        }
        let dp = std::path::Path::new(&out.dump_csv);
        if let Some(d) = dp.parent() {
            std::fs::create_dir_all(d).ok();
        }
        std::fs::write(dp, csv).unwrap_or_else(|e| panic!("cannot write {}: {e}", out.dump_csv));
        println!("# wrote {}", out.dump_csv);
    }

    if all_pass {
        println!(
            "VALIDATION: PASS  ({} gated stations, Re_x {:.0}..{:.0}; worst |Cf err| {:.2}%, worst |d99 err| {:.2}%, worst profile L2 {:.4})",
            gated.len(),
            stations.iter().zip(&verdicts).filter(|(_, v)| !v.advisory).map(|(s, _)| s.re_x).fold(f64::INFINITY, f64::min),
            stations.iter().map(|s| s.re_x).fold(f64::NEG_INFINITY, f64::max),
            100.0 * gated.iter().map(|v| v.e_cf).fold(0.0, f64::max),
            100.0 * gated.iter().map(|v| v.e_d99).fold(0.0, f64::max),
            gated.iter().map(|v| v.l2).fold(0.0, f64::max),
        );
    } else {
        for (st, v) in stations.iter().zip(&verdicts) {
            if v.advisory || v.pass {
                continue;
            }
            println!(
                "FAIL at Re_x = {:.0}: profL2 {:.4} (<= {:.3}), d99 err {:.2}% (<= {:.1}%), Cf err {:.2}% (<= {:.1}%), d* err {:.2}% (<= {:.1}%), theta err {:.2}% (<= {:.1}%), |u_e/U-1| {:.2}% (<= {:.1}%), ptp {:.2}% (<= {:.1}%), negctl {:.4} (>= {:.3})",
                st.re_x, v.l2, valid.tol_profile,
                100.0 * v.e_d99, 100.0 * valid.tol_delta99,
                100.0 * v.e_cf, 100.0 * valid.tol_cf,
                100.0 * v.e_dstar, 100.0 * valid.tol_dstar,
                100.0 * v.e_theta, 100.0 * valid.tol_theta,
                100.0 * v.e_edge, 100.0 * valid.tol_edge,
                100.0 * v.ptp, 100.0 * valid.steady_ptp_tol,
                v.l2_wrong, valid.neg_control_min_ratio * valid.tol_profile,
            );
        }
        println!("VALIDATION: FAIL");
        std::process::exit(1);
    }
}
