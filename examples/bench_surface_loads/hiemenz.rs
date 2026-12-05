//! The Hiemenz plane stagnation-point boundary layer, solved here from the ODE.
//!
//! # The reference, and why it is independent of this code
//!
//! Hiemenz (1911) showed that plane stagnation-point flow — outer inviscid field
//! `U = a x`, `V = −a y` — admits an **exact** similarity solution of the
//! steady, incompressible Navier–Stokes equations. With
//!
//! ```text
//!     δ = √(ν/a),   η = y/δ,
//!     u(x, y) =  a x f′(η),
//!     v(x, y) = −a δ f(η),
//! ```
//!
//! the momentum equations reduce *without approximation* to one ODE,
//!
//! ```text
//!     f‴ + f f″ − f′² + 1 = 0,     f(0) = f′(0) = 0,   f′(∞) = 1,
//! ```
//!
//! and the pressure follows in closed form (derived below). The wall shear is
//! therefore known exactly:
//!
//! ```text
//!     τ_w(x) = μ ∂u/∂y |_{y=0} = μ a x f″(0) / δ = ρ f″(0) a^{3/2} ν^{1/2} x,
//! ```
//!
//! linear in `x`, with the single universal constant `f″(0)`. That constant is
//! the independent reference: Schlichting & Gersten, *Boundary-Layer Theory*
//! (8th ed., §5.1.3) and White, *Viscous Fluid Flow* (3rd ed., §3-8.1) both give
//! **f″(0) = 1.232588**. [`solve`] here integrates the ODE from scratch —
//! RK4 plus a bracketed secant shoot on `f″(0)` — and the first thing
//! `main.rs` checks is that it reproduces that published number. A probe
//! verified against a mis-solved ODE would be verified against nothing.
//!
//! # The pressure, for completeness
//!
//! The `y`-momentum equation with `v = v(y)` integrates directly, and the
//! `x`-momentum equation then fixes the `x`-dependence using the ODE itself
//! (`f′² − f f″ − f‴ = 1`):
//!
//! ```text
//!     p(x, y) = p_stag − ½ ρ a² x² − ρ a ν [ ½ f(η)² + f′(η) ].
//! ```
//!
//! At the wall `f = f′ = 0`, so **`p_w(x) = p_stag − ½ ρ a² x²`** exactly — the
//! boundary-layer pressure defect vanishes *at* the wall but not a fraction of a
//! cell above it, which is precisely the error a wall-pressure rule has to
//! handle. The `−ρaν[½f²+f′]` term is also why the wall is not isothermal in the
//! reference: `T = p/(ρR)` varies along and across the layer.

/// Solution of the Hiemenz ODE, tabulated on a uniform `η` grid.
#[derive(Clone)]
pub struct Hiemenz {
    /// `f″(0)`, the Hiemenz constant.
    pub fpp0: f64,
    /// Grid spacing in `η`.
    pub deta: f64,
    /// `f` on the grid.
    pub f: Vec<f64>,
    /// `f′` on the grid.
    pub fp: Vec<f64>,
    /// `f″` on the grid.
    pub fpp: Vec<f64>,
    /// `η` at which the table switched to the exact free-stream asymptote, or
    /// `NaN` if the switch never fired. **With [`ASYMPTOTE_TOL`] = 1e-9 and the
    /// shoot of `solve` it does not fire** — see the note on [`solve`]. The
    /// field is kept because it is the only way a caller can tell a table that
    /// was patched from one that was integrated throughout, and that distinction
    /// must not be silent.
    pub eta_switch: f64,
    /// The displacement constant `β` in `f → η − β`, read off the far end of the
    /// table (`β = η_max − f(η_max)`). Always finite: it is a property of the
    /// integrated solution, not of the asymptote patch, so it is reported
    /// whether or not [`Self::eta_switch`] fired.
    pub beta: f64,
}

#[inline]
fn fppp(f: f64, fp: f64, fpp: f64) -> f64 {
    fp * fp - f * fpp - 1.0
}

/// One RK4 step of `(f, f′, f″)′ = (f′, f″, f′² − f f″ − 1)`.
fn rk4_step(y: [f64; 3], h: f64) -> [f64; 3] {
    let d = |s: [f64; 3]| [s[1], s[2], fppp(s[0], s[1], s[2])];
    let k1 = d(y);
    let a = [y[0] + 0.5 * h * k1[0], y[1] + 0.5 * h * k1[1], y[2] + 0.5 * h * k1[2]];
    let k2 = d(a);
    let b = [y[0] + 0.5 * h * k2[0], y[1] + 0.5 * h * k2[1], y[2] + 0.5 * h * k2[2]];
    let k3 = d(b);
    let c = [y[0] + h * k3[0], y[1] + h * k3[1], y[2] + h * k3[2]];
    let k4 = d(c);
    [
        y[0] + h / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
        y[1] + h / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
        y[2] + h / 6.0 * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]),
    ]
}

/// `η` the shoot is evaluated at.
///
/// Not the same as the table's `eta_max`, and that is the whole trick. The
/// Hiemenz shooting problem is exponentially ill-conditioned: a perturbation
/// `δs` in `f″(0)` is amplified like `exp(η²/2)`, so at `η = 12` the residual
/// `f′(η) − 1` overflows for *every* `f64` trial value and bisection converges
/// on noise. At `η = 6` the amplification is `e¹⁸ ≈ 6.6e7`, which still pins
/// `f″(0)` to the last representable `f64` bit while leaving the residual finite
/// and monotone. (This is exactly the failure that produced `f″(0) = 0.961` and
/// `f′(12) = NaN` on the first attempt at this file; recorded so nobody
/// re-derives it.)
const SHOOT_ETA: f64 = 6.0;

/// How close to `(f′, f″) = (1, 0)` counts as "in the free stream".
const ASYMPTOTE_TOL: f64 = 1.0e-9;

/// Residual `f′(SHOOT_ETA) − 1` for a trial `f″(0) = s`, saturated on divergence.
///
/// In the true solution `f′` rises monotonically from 0 to 1, so `f′ > 1.5`
/// anywhere means `s` is too large and `f′ < −0.5` means it is too small. Testing
/// the *direction* of the blow-up rather than its magnitude is what keeps the
/// residual monotone in `s`, which is what bisection needs.
fn shoot(s: f64, deta: f64) -> f64 {
    let n = (SHOOT_ETA / deta).round() as usize;
    let mut y = [0.0, 0.0, s];
    for _ in 0..n {
        y = rk4_step(y, deta);
        if !y[1].is_finite() {
            // Non-finite: fall back to the sign of f″, which runs away the same way.
            return if y[2].is_nan() || y[2] > 0.0 { 1e3 } else { -1e3 };
        }
        if y[1] > 1.5 {
            return 1e3;
        }
        if y[1] < -0.5 {
            return -1e3;
        }
    }
    y[1] - 1.0
}

/// Solve the Hiemenz ODE and tabulate `f, f′, f″` on `[0, eta_max]`.
///
/// `f″(0)` is found by bisection on `f′(SHOOT_ETA) − 1`, monotone increasing in
/// `f″(0)`: a steeper wall shear overshoots the free stream. Bisection rather
/// than Newton because the shoot is stiff and a bracketed method cannot walk out
/// of its bracket.
///
/// **Past the free-stream match point the table switches to the exact
/// asymptote.** The ODE has `f → η − β`, `f′ → 1`, `f″ → 0`, approached like
/// `exp(−η²/2)`; once the integration is within [`ASYMPTOTE_TOL`] of that state
/// the rest of the table is filled from `f = η − β`, with `β` read off at the
/// switch. Continuing to integrate instead would amplify the last bit of `f″(0)`
/// into visible divergence by `η ≈ 10` — the table would be *wrong where the
/// exact answer is trivially known*. The switch point is recorded in
/// [`Hiemenz::eta_switch`] so a caller can see where it happened.
///
/// **Measured 2026-12-05: with [`ASYMPTOTE_TOL`] = 1e-9 the switch never fires,
/// and `eta_switch` is `NaN`.** The blocker is `f″`, not `f′`: the true `f″`
/// decays like `exp(−η²/2)`, so it only passes 1e-9 at `η ≈ 6.4`, and past
/// `η = SHOOT_ETA = 6` the shoot's own error floor (`f′(12) − 1 ≈ 9e-9`,
/// printed by the `ode` case) already exceeds the tolerance. So the safeguard is
/// inert at this tolerance and the whole table is integrated.
///
/// That is left as it is on purpose. **No gate in `examples/bench_surface_loads`
/// samples `η > 6`** — the domain is `6δ` tall, so `η_max` on the mesh is
/// exactly 6, where `f′ − 1 = 1.6e-14`. Loosening the tolerance enough to fire
/// (≈ 1e-7) would move the switch to `η ≈ 5.7`, i.e. *inside* the sampled
/// region, replacing verified integration with the asymptote where the two
/// differ by `O(TOL)`. Trading an exercised safeguard for a perturbation of a
/// passing gate is the wrong trade; the honest record is this note plus the
/// `NaN` the `ode` case prints.
pub fn solve(eta_max: f64, deta: f64) -> Hiemenz {
    let (mut lo, mut hi) = (0.5f64, 3.0f64);
    assert!(shoot(lo, deta) < 0.0, "lower bracket does not undershoot");
    assert!(shoot(hi, deta) > 0.0, "upper bracket does not overshoot");
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if shoot(mid, deta) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
        if hi - lo <= f64::EPSILON * hi {
            break;
        }
    }
    let fpp0 = 0.5 * (lo + hi);

    let n = (eta_max / deta).round() as usize;
    let mut f = Vec::with_capacity(n + 1);
    let mut fp = Vec::with_capacity(n + 1);
    let mut fpp = Vec::with_capacity(n + 1);
    let mut y = [0.0, 0.0, fpp0];
    f.push(y[0]);
    fp.push(y[1]);
    fpp.push(y[2]);
    let mut switched: Option<f64> = None; // beta, once in the free stream
    let mut eta_switch = f64::NAN;
    for i in 1..=n {
        let eta = deta * i as f64;
        if let Some(beta) = switched {
            f.push(eta - beta);
            fp.push(1.0);
            fpp.push(0.0);
            continue;
        }
        y = rk4_step(y, deta);
        if (y[1] - 1.0).abs() < ASYMPTOTE_TOL && y[2].abs() < ASYMPTOTE_TOL {
            let beta = eta - y[0];
            switched = Some(beta);
            eta_switch = eta;
            f.push(eta - beta);
            fp.push(1.0);
            fpp.push(0.0);
        } else {
            f.push(y[0]);
            fp.push(y[1]);
            fpp.push(y[2]);
        }
    }
    // β from the far end of the integrated table rather than from `switched`,
    // which is `None` at this tolerance (see the note above). `f → η − β`, so
    // β = η_max − f(η_max); this is finite whether or not the switch fired, and
    // when it does fire the two agree by construction.
    let beta = eta_max - f[n];
    Hiemenz { fpp0, deta, f, fp, fpp, eta_switch, beta }
}

/// Cubic Hermite interpolation on `[0, 1]` given end values and end slopes
/// (already scaled by the interval width).
#[inline]
fn hermite(y0: f64, y1: f64, m0: f64, m1: f64, t: f64) -> f64 {
    let t2 = t * t;
    let t3 = t2 * t;
    (2.0 * t3 - 3.0 * t2 + 1.0) * y0
        + (t3 - 2.0 * t2 + t) * m0
        + (-2.0 * t3 + 3.0 * t2) * y1
        + (t3 - t2) * m1
}

impl Hiemenz {
    /// `η` at the end of the table.
    pub fn eta_max(&self) -> f64 {
        self.deta * (self.f.len() - 1) as f64
    }

    /// Bracketing index and local parameter for `eta`, clamped to the table.
    fn locate(&self, eta: f64) -> (usize, f64) {
        let last = self.f.len() - 2;
        if eta <= 0.0 {
            return (0, 0.0);
        }
        let x = eta / self.deta;
        if x >= last as f64 + 1.0 {
            return (last, 1.0);
        }
        let i = x.floor() as usize;
        (i.min(last), x - i as f64)
    }

    /// `f(η)`. Cubic Hermite in `f` with exact slopes `f′`, so the
    /// interpolation error is `O(dη⁴)` and stays far below any probe error the
    /// benchmark is trying to measure.
    pub fn f_at(&self, eta: f64) -> f64 {
        let (i, t) = self.locate(eta);
        hermite(self.f[i], self.f[i + 1], self.deta * self.fp[i], self.deta * self.fp[i + 1], t)
    }
    /// `f′(η)`, Hermite in `f′` with slopes `f″`.
    pub fn fp_at(&self, eta: f64) -> f64 {
        let (i, t) = self.locate(eta);
        hermite(self.fp[i], self.fp[i + 1], self.deta * self.fpp[i], self.deta * self.fpp[i + 1], t)
    }
    /// `f″(η)`, Hermite in `f″` with slopes `f‴` from the ODE.
    pub fn fpp_at(&self, eta: f64) -> f64 {
        let (i, t) = self.locate(eta);
        let d0 = fppp(self.f[i], self.fp[i], self.fpp[i]);
        let d1 = fppp(self.f[i + 1], self.fp[i + 1], self.fpp[i + 1]);
        hermite(self.fpp[i], self.fpp[i + 1], self.deta * d0, self.deta * d1, t)
    }
}

/// A dimensional Hiemenz case: the similarity solution scaled to SI.
#[derive(Clone, Copy, Debug)]
pub struct HiemenzCase {
    /// Outer strain rate `a` [1/s] (`U = a x`).
    pub a: f64,
    /// Reference density `ρ` [kg/m³] — constant, as the incompressible
    /// reference requires.
    pub rho: f64,
    /// Constant dynamic viscosity `μ` [Pa·s].
    pub mu: f64,
    /// Stagnation pressure at the origin [Pa].
    pub p_stag: f64,
    /// Specific gas constant [J/(kg·K)], for `T = p/(ρR)`.
    pub r_gas: f64,
}

impl HiemenzCase {
    /// Kinematic viscosity `ν = μ/ρ` [m²/s].
    pub fn nu(&self) -> f64 {
        self.mu / self.rho
    }
    /// Boundary-layer length scale `δ = √(ν/a)` [m].
    pub fn delta(&self) -> f64 {
        (self.nu() / self.a).sqrt()
    }
    /// Exact wall shear stress at station `x` [Pa]: `μ a x f″(0) / δ`.
    pub fn tau_wall(&self, x: f64, h: &Hiemenz) -> f64 {
        self.mu * self.a * x * h.fpp0 / self.delta()
    }
    /// Exact wall pressure at station `x` [Pa]: `p_stag − ½ρa²x²`.
    pub fn p_wall(&self, x: f64) -> f64 {
        self.p_stag - 0.5 * self.rho * self.a * self.a * x * x
    }
    /// Exact primitive state at `(x, y)`.
    pub fn prim(&self, x: f64, y: f64, h: &Hiemenz) -> [f64; 6] {
        let d = self.delta();
        let eta = y / d;
        let fp = h.fp_at(eta);
        let f = h.f_at(eta);
        let u = self.a * x * fp;
        let v = -self.a * d * f;
        let p = self.p_stag
            - 0.5 * self.rho * self.a * self.a * x * x
            - self.rho * self.a * self.nu() * (0.5 * f * f + fp);
        let t = p / (self.rho * self.r_gas);
        [self.rho, u, v, 0.0, p, t]
    }
}
