//! The manufactured fields, their closed-form derivatives to second order
//! (mixed included), and the **continuum** viscous terms the discrete operator
//! is supposed to converge to.
//!
//! Nothing in this file knows anything about `cfd_solver`. It differentiates the
//! Newtonian stress tensor
//!
//! ```text
//!   τ_ij = μ(T) (∂u_i/∂x_j + ∂u_j/∂x_i) − (2/3) μ(T) δ_ij ∇·u
//! ```
//!
//! and the viscous energy flux `G = τ·u − q`, `q = −κ(T) ∇T`, by the product and
//! chain rules, from the analytic field alone. That is the whole point of the
//! benchmark: the reference must come from the *continuum equations*, not from a
//! second copy of the discretisation. `bench_mms_order`'s viscous source is
//! derived against a model of the operator and finite-differenced against that
//! same model, which is why it passed while the shipped operator was missing
//! `τ:∇u` entirely.
//!
//! Stress-tensor form: Roy, Nelson, Smith & Ober, *Verification of
//! Euler/Navier–Stokes codes using the method of manufactured solutions*,
//! Int. J. Numer. Meth. Fluids **44**(6):599–620 (2004), Eqs. (9)–(10); the same
//! tensor as White, *Viscous Fluid Flow* 3rd ed., Eq. (2-29), under Stokes'
//! hypothesis `λ = −⅔μ`. It is also the tensor `cfd_solver`'s own module
//! documentation claims to assemble — which is the claim under test.
//!
//! The algebra here is checked against Richardson-extrapolated finite
//! differences of the *level below it* (`self_check`), so a slip in the second
//! derivatives is caught by the first derivatives and a slip in `∇·τ` is caught
//! by `τ`. That chain is independent of `cfd_solver`.

#![allow(dead_code)]

use cfd_eos::{thermal_conductivity, IdealGas, Viscosity};
use cfd_state::ConsVar;

/// Domain edge length, `[0, L]³`.
pub const L: f64 = 1.0;

/// Prandtl number. `cfd_eos::thermal_conductivity` hard-codes it as a private
/// const, so it is repeated here and the repetition is *asserted* bit-exact in
/// [`Transport::assert_matches_cfd_eos`]: if `cfd_eos` ever changes `Pr`, this
/// benchmark fails loudly instead of measuring the wrong conductivity.
pub const PR: f64 = 0.72;

// ─── Plane-wave series ───────────────────────────────────────────────────────

/// One term `A · f(k·x)` with `k = 2π n / L` and `f ∈ {sin, cos}`.
///
/// All derivatives are closed form and exact: `∂_j = A k_j f'`,
/// `∂_j∂_m = A k_j k_m f''`, and `f'' = −f` for both choices of `f`. A term with
/// two or three non-zero components of `n` therefore has **live mixed second
/// derivatives**, `∂²/∂x∂y = A k_x k_y f''`, which is the ingredient the
/// off-diagonal stress needs and which no axis-aligned term provides.
#[derive(Clone, Copy, Debug)]
pub struct Term {
    pub amp: f64,
    pub n: [f64; 3],
    /// `true` ⇒ `sin`, `false` ⇒ `cos`.
    pub sin: bool,
}

impl Term {
    pub const fn new(amp: f64, n: [f64; 3], sin: bool) -> Self {
        Term { amp, n, sin }
    }
    #[inline]
    fn k(&self, d: usize) -> f64 {
        std::f64::consts::TAU * self.n[d] / L
    }
    #[inline]
    fn theta(&self, x: [f64; 3]) -> f64 {
        self.k(0) * x[0] + self.k(1) * x[1] + self.k(2) * x[2]
    }
    #[inline]
    fn f(&self, x: [f64; 3]) -> f64 {
        let t = self.theta(x);
        if self.sin {
            t.sin()
        } else {
            t.cos()
        }
    }
    #[inline]
    fn df(&self, x: [f64; 3]) -> f64 {
        let t = self.theta(x);
        if self.sin {
            t.cos()
        } else {
            -t.sin()
        }
    }
}

/// One scalar field: a mean plus a sum of [`Term`]s.
#[derive(Clone, Debug, Default)]
pub struct Series {
    pub mean: f64,
    pub terms: Vec<Term>,
}

impl Series {
    pub fn new(mean: f64, terms: &[Term]) -> Self {
        Series {
            mean,
            terms: terms.to_vec(),
        }
    }
    pub fn value(&self, x: [f64; 3]) -> f64 {
        self.mean + self.terms.iter().map(|t| t.amp * t.f(x)).sum::<f64>()
    }
    /// `∂/∂x_j`.
    pub fn d(&self, x: [f64; 3], j: usize) -> f64 {
        self.terms.iter().map(|t| t.amp * t.k(j) * t.df(x)).sum()
    }
    /// `∂²/∂x_j∂x_m`, mixed included. `f'' = −f`.
    pub fn dd(&self, x: [f64; 3], j: usize, m: usize) -> f64 {
        self.terms
            .iter()
            .map(|t| -t.amp * t.k(j) * t.k(m) * t.f(x))
            .sum()
    }
}

// ─── The manufactured field ──────────────────────────────────────────────────

/// Velocity, temperature and density as closed-form series.
#[derive(Clone, Debug)]
pub struct Manufactured {
    pub vel: [Series; 3],
    pub t: Series,
    pub rho: Series,
    pub name: &'static str,
}

/// Fully three-dimensional, non-solenoidal, with every mixed second derivative
/// live.
///
/// Each velocity component carries one axis-aligned term and one or two
/// plane-wave cross terms, with *different* wavenumber triples per component, so
/// an axis swap or a transposed `∇u` index cannot cancel. `∇·u ≠ 0`, which makes
/// the Stokes trace term `−⅔μ(∇·u)δ_ij` live. Temperature spans ≈ 260–340 K so
/// that Sutherland's law is evaluated in a physical range.
pub fn trig3d() -> Manufactured {
    Manufactured {
        name: "trig3d",
        vel: [
            Series::new(
                0.30,
                &[
                    Term::new(0.70, [1.0, 0.0, 0.0], true),
                    Term::new(0.25, [0.0, 1.0, 0.0], false),
                    Term::new(0.15, [1.0, 1.0, 0.0], true),
                ],
            ),
            Series::new(
                -0.20,
                &[
                    Term::new(0.50, [0.0, 1.0, 0.0], false),
                    Term::new(0.30, [1.0, 0.0, 1.0], true),
                    Term::new(0.10, [1.0, -1.0, 0.0], false),
                ],
            ),
            Series::new(
                0.10,
                &[
                    Term::new(0.40, [0.0, 0.0, 1.0], true),
                    Term::new(0.20, [1.0, 0.0, 1.0], false),
                    Term::new(0.12, [0.0, 1.0, 1.0], true),
                ],
            ),
        ],
        t: Series::new(
            300.0,
            &[
                Term::new(20.0, [1.0, 0.0, 0.0], true),
                Term::new(12.0, [0.0, 1.0, 1.0], false),
                Term::new(8.0, [1.0, 1.0, 1.0], true),
            ],
        ),
        rho: Series::new(
            1.20,
            &[
                Term::new(0.10, [1.0, 0.0, 0.0], false),
                Term::new(0.05, [0.0, 1.0, 0.0], true),
            ],
        ),
    }
}

/// The Taylor–Green vortex velocity field, in the x–y plane, plus a cosine
/// temperature.
///
/// ```text
///   u =  U sin(2πx/L) cos(2πy/L)
///   v = −U cos(2πx/L) sin(2πy/L)
///   w =  0
///   T =  T₀ + ΔT cos(2πx/L) cos(2πy/L)
/// ```
///
/// Written in the plane-wave machinery through
/// `sin a cos b = ½[sin(a+b) + sin(a−b)]`, `cos a sin b = ½[sin(a+b) − sin(a−b)]`
/// and `cos a cos b = ½[cos(a+b) + cos(a−b)]`, so the derivatives are the same
/// exact closed forms as everything else. [`taylor_green_matches_product_form`]
/// checks the identity against the direct product expression.
///
/// `∇·u ≡ 0` exactly, so this case **cannot** exercise the Stokes trace term,
/// and `w ≡ 0`, `∂/∂z ≡ 0`, so it cannot exercise the z axis. It is here because
/// the off-diagonal stress is the *whole* of `τ` for it: `∂u/∂y` and `∂v/∂x` are
/// the only non-zero strain-rate components away from the cell diagonals, and
/// `∂²u/∂x∂y ≠ 0` everywhere.
///
/// There is no committed `taylor_green()` initial condition in dev_field_efvm on
/// `main` (the name exists in `dev_field_lbm` and in two concurrent, unmerged
/// dev_field_efvm branches), so this is the field written here, not a reuse.
pub fn taylor_green() -> Manufactured {
    const U: f64 = 1.0;
    const DT: f64 = 25.0;
    let p = [1.0, 1.0, 0.0]; // k·x = 2π(x + y)/L
    let m = [1.0, -1.0, 0.0]; // k·x = 2π(x − y)/L
    Manufactured {
        name: "taylor_green",
        vel: [
            Series::new(
                0.0,
                &[Term::new(0.5 * U, p, true), Term::new(0.5 * U, m, true)],
            ),
            Series::new(
                0.0,
                &[Term::new(-0.5 * U, p, true), Term::new(0.5 * U, m, true)],
            ),
            Series::new(0.0, &[]),
        ],
        t: Series::new(
            300.0,
            &[Term::new(0.5 * DT, p, false), Term::new(0.5 * DT, m, false)],
        ),
        rho: Series::new(1.20, &[Term::new(0.10, p, false)]),
    }
}

impl Manufactured {
    pub fn by_name(name: &str) -> Option<Manufactured> {
        match name {
            "trig3d" => Some(trig3d()),
            "taylor_green" => Some(taylor_green()),
            _ => None,
        }
    }

    /// The conserved state at `x`, for a gas with the given `γ, R`.
    ///
    /// `ρE = ρ R T/(γ−1) + ½ρ|u|²`, which is the exact inverse of
    /// `IdealGas::cons_to_prim` (`p = (γ−1)(ρE − ½ρ|u|²)`, `T = p/(ρR)`), so the
    /// temperature the operator reads back is the analytic one to round-off.
    pub fn cons(&self, x: [f64; 3], gas: &IdealGas) -> ConsVar {
        let rho = self.rho.value(x);
        let v = [
            self.vel[0].value(x),
            self.vel[1].value(x),
            self.vel[2].value(x),
        ];
        let t = self.t.value(x);
        let ke = 0.5 * rho * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        ConsVar::new(
            rho,
            rho * v[0],
            rho * v[1],
            rho * v[2],
            rho * gas.r_gas * t / (gas.gamma - 1.0) + ke,
        )
    }

    /// `∂u_i/∂x_j` at `x`.
    pub fn grad_vel(&self, x: [f64; 3]) -> [[f64; 3]; 3] {
        let mut g = [[0.0; 3]; 3];
        for (i, gi) in g.iter_mut().enumerate() {
            for (j, gij) in gi.iter_mut().enumerate() {
                *gij = self.vel[i].d(x, j);
            }
        }
        g
    }
}

// ─── Transport ───────────────────────────────────────────────────────────────

/// `μ(T)`, `κ(T)` and their *temperature* derivatives, matching `cfd_eos` term
/// for term.
#[derive(Clone, Copy, Debug)]
pub struct Transport {
    pub visc: Viscosity,
    pub gas: IdealGas,
}

impl Transport {
    /// `(μ, dμ/dT)`.
    ///
    /// Sutherland: `μ = C T^{3/2}/(T+S)`, so `d ln μ/dT = 3/(2T) − 1/(T+S)`.
    pub fn mu(&self, t: f64) -> (f64, f64) {
        let mu = self.visc.mu(t);
        let dmu = match self.visc {
            Viscosity::Constant(_) => 0.0,
            Viscosity::Sutherland => {
                const S: f64 = 120.0; // cfd_eos::sutherland_viscosity
                mu * (1.5 / t - 1.0 / (t + S))
            }
        };
        (mu, dmu)
    }
    /// `(κ, dκ/dT)`, with `κ = μ cp / Pr`.
    pub fn kappa(&self, t: f64) -> (f64, f64) {
        let (mu, dmu) = self.mu(t);
        let cp = self.gas.gamma * self.gas.r_gas / (self.gas.gamma - 1.0);
        (mu * cp / PR, dmu * cp / PR)
    }
    /// Fail loudly if `cfd_eos`'s private `Pr` or its `κ(μ)` relation ever moves
    /// away from what this file differentiates. Bitwise, not approximate.
    pub fn assert_matches_cfd_eos(&self, t: f64) {
        let (mu, _) = self.mu(t);
        let mine = self.kappa(t).0;
        let theirs = thermal_conductivity(mu, self.gas.gamma, self.gas.r_gas);
        assert_eq!(
            mine, theirs,
            "kappa(T={t}) disagrees with cfd_eos::thermal_conductivity bitwise \
             ({mine} vs {theirs}): Pr or the mu->kappa relation changed, and the \
             analytic reference in field.rs is no longer the code's conductivity"
        );
    }
}

// ─── The continuum viscous terms ─────────────────────────────────────────────

/// Everything the discrete operator is compared against, at one point.
#[derive(Clone, Copy, Debug, Default)]
pub struct Local {
    pub vel: [f64; 3],
    /// `dv[i][j] = ∂u_i/∂x_j`.
    pub dv: [[f64; 3]; 3],
    pub t: f64,
    pub mu: f64,
    pub kappa: f64,
    pub div_u: f64,
    /// `τ_ij`.
    pub tau: [[f64; 3]; 3],
    /// `(∇·τ)_i = Σ_j ∂τ_ij/∂x_j`.
    pub div_tau: [f64; 3],
    /// `∇·(τ·u) = u·(∇·τ) + τ:∇u`.
    pub work: f64,
    /// `∇·(κ∇T) = (dκ/dT)|∇T|² + κ∇²T`.
    pub cond: f64,
}

impl Local {
    /// `∇·(τ·u) + ∇·(κ∇T)` — the full viscous energy source, which is what the
    /// operator's `energy` face flux differences to.
    pub fn energy(&self) -> f64 {
        self.work + self.cond
    }
}

/// Evaluate the continuum terms at `x`.
pub fn local(f: &Manufactured, tr: &Transport, x: [f64; 3]) -> Local {
    let vel = [f.vel[0].value(x), f.vel[1].value(x), f.vel[2].value(x)];
    let t = f.t.value(x);

    // ∂u_i/∂x_j and ∂²u_i/∂x_j∂x_m.
    let mut dv = [[0.0f64; 3]; 3];
    let mut ddv = [[[0.0f64; 3]; 3]; 3];
    for (i, (dvi, ddvi)) in dv.iter_mut().zip(ddv.iter_mut()).enumerate() {
        for (j, (dvij, ddvij)) in dvi.iter_mut().zip(ddvi.iter_mut()).enumerate() {
            *dvij = f.vel[i].d(x, j);
            for (m, ddvijm) in ddvij.iter_mut().enumerate() {
                *ddvijm = f.vel[i].dd(x, j, m);
            }
        }
    }
    let mut dt = [0.0f64; 3];
    let mut ddt = [[0.0f64; 3]; 3];
    for (j, (dtj, ddtj)) in dt.iter_mut().zip(ddt.iter_mut()).enumerate() {
        *dtj = f.t.d(x, j);
        for (m, ddtjm) in ddtj.iter_mut().enumerate() {
            *ddtjm = f.t.dd(x, j, m);
        }
    }

    let (mu, dmu_dt) = tr.mu(t);
    let (kappa, dkappa_dt) = tr.kappa(t);
    // Spatial gradients of the transport coefficients, chain rule.
    let dmu: [f64; 3] = [dmu_dt * dt[0], dmu_dt * dt[1], dmu_dt * dt[2]];
    let dkappa: [f64; 3] = [dkappa_dt * dt[0], dkappa_dt * dt[1], dkappa_dt * dt[2]];

    let div_u = dv[0][0] + dv[1][1] + dv[2][2];
    // ∂(∇·u)/∂x_j
    let mut ddiv = [0.0f64; 3];
    for j in 0..3 {
        ddiv[j] = ddv[0][0][j] + ddv[1][1][j] + ddv[2][2][j];
    }

    // τ_ij and ∂τ_ij/∂x_j (the j-derivative of the ij entry — the only one the
    // divergence and the work term need).
    let mut tau = [[0.0f64; 3]; 3];
    let mut dtau = [[0.0f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let sym = dv[i][j] + dv[j][i];
            let dsym = ddv[i][j][j] + ddv[j][i][j];
            tau[i][j] = mu * sym;
            dtau[i][j] = dmu[j] * sym + mu * dsym;
            if i == j {
                tau[i][j] -= (2.0 / 3.0) * mu * div_u;
                dtau[i][j] -= (2.0 / 3.0) * (dmu[j] * div_u + mu * ddiv[j]);
            }
        }
    }

    let mut div_tau = [0.0f64; 3];
    for i in 0..3 {
        div_tau[i] = dtau[i][0] + dtau[i][1] + dtau[i][2];
    }

    // ∇·(τ·u) = Σ_ij ∂_j(τ_ij u_i) = Σ_ij [ u_i ∂_jτ_ij + τ_ij ∂u_i/∂x_j ]
    let mut work = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            work += vel[i] * dtau[i][j] + tau[i][j] * dv[i][j];
        }
    }

    // ∇·(κ∇T) = Σ_j [ ∂κ/∂x_j ∂T/∂x_j + κ ∂²T/∂x_j² ]
    let mut cond = 0.0;
    for j in 0..3 {
        cond += dkappa[j] * dt[j] + kappa * ddt[j][j];
    }

    Local {
        vel,
        dv,
        t,
        mu,
        kappa,
        div_u,
        tau,
        div_tau,
        work,
        cond,
    }
}

// ─── The independence check on the algebra above ─────────────────────────────

/// Worst relative mismatch found by [`self_check`], with the label of whatever
/// was worst.
#[derive(Clone, Debug)]
pub struct SelfCheck {
    pub worst: f64,
    pub what: String,
    pub checks: usize,
}

/// Fourth-order (Richardson-extrapolated) central difference of `g` along axis
/// `j` at `x`: `[8(g₊ − g₋) − (g₊₊ − g₋₋)] / (12δ)`.
fn fd4(mut g: impl FnMut([f64; 3]) -> f64, x: [f64; 3], j: usize, delta: f64) -> f64 {
    let at = |s: f64| {
        let mut y = x;
        y[j] += s;
        y
    };
    (8.0 * (g(at(delta)) - g(at(-delta))) - (g(at(2.0 * delta)) - g(at(-2.0 * delta))))
        / (12.0 * delta)
}

/// Check the closed-form algebra in this file against finite differences of the
/// level below it, at `n` pseudo-random points.
///
/// Four chains, each independent of `cfd_solver`:
///
/// * `∂u_i/∂x_j` against FD of `u_i`, and `∂T/∂x_j` against FD of `T`;
/// * `∂²u_i/∂x_j∂x_m` against FD of `∂u_i/∂x_m`, mixed entries included;
/// * `(∇·τ)_i` against `Σ_j` FD of `τ_ij` — where each `τ_ij` is built from the
///   closed-form first derivatives, so this tests the product-rule expansion;
/// * `∇·(τ·u)` against `Σ_j` FD of `Σ_i τ_ij u_i`, and `∇·(κ∇T)` against
///   `Σ_j` FD of `κ ∂T/∂x_j`.
///
/// Relative mismatch is measured against the larger of the two magnitudes and a
/// floor, so a near-zero component cannot manufacture a huge relative error.
pub fn self_check(f: &Manufactured, tr: &Transport, n: usize) -> SelfCheck {
    let delta = 1.0e-4 * L;
    let mut worst = 0.0f64;
    let mut what = String::from("none");
    let mut checks = 0usize;

    // Deterministic pseudo-random points, kept a few δ away from the box edges
    // (the field is defined everywhere, this is only to keep the sample tidy).
    let mut seed = 0x2545_F491_4F6C_DD1Du64;
    let mut next = || {
        seed ^= seed >> 12;
        seed ^= seed << 25;
        seed ^= seed >> 27;
        (seed.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64
    };

    let mut note = |label: String, a: f64, b: f64, scale: f64| {
        checks += 1;
        let denom = a.abs().max(b.abs()).max(scale);
        let rel = (a - b).abs() / denom;
        if rel > worst {
            worst = rel;
            what = label;
        }
    };

    for _ in 0..n {
        let x = [
            0.05 + 0.9 * next(),
            0.05 + 0.9 * next(),
            0.05 + 0.9 * next(),
        ];
        let lo = local(f, tr, x);

        // Scales, so "relative" means relative to the field, not to a zero.
        let vs = (0..3).map(|i| f.vel[i].value(x).abs()).fold(1e-3, f64::max);
        let ts = f.t.value(x).abs().max(1.0);

        // (1) first derivatives
        for i in 0..3 {
            for j in 0..3 {
                let fd = fd4(|y| f.vel[i].value(y), x, j, delta);
                note(format!("d u{i}/dx{j}"), lo.dv[i][j], fd, vs);
            }
        }
        for j in 0..3 {
            let fd = fd4(|y| f.t.value(y), x, j, delta);
            note(format!("dT/dx{j}"), f.t.d(x, j), fd, ts);
        }

        // (2) second derivatives, mixed included
        for i in 0..3 {
            for j in 0..3 {
                for m in 0..3 {
                    let fd = fd4(|y| f.vel[i].d(y, m), x, j, delta);
                    note(format!("d2 u{i}/dx{j}dx{m}"), f.vel[i].dd(x, j, m), fd, vs);
                }
            }
        }
        for j in 0..3 {
            for m in 0..3 {
                let fd = fd4(|y| f.t.d(y, m), x, j, delta);
                note(format!("d2T/dx{j}dx{m}"), f.t.dd(x, j, m), fd, ts);
            }
        }

        // (3) ∇·τ against FD of τ
        let tau_scale = (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| lo.tau[i][j].abs())
            .fold(1e-12, f64::max);
        for i in 0..3 {
            let mut fd = 0.0;
            for j in 0..3 {
                fd += fd4(|y| local(f, tr, y).tau[i][j], x, j, delta);
            }
            note(format!("div tau [{i}]"), lo.div_tau[i], fd, tau_scale / L);
        }

        // (4) the two energy halves against FD of their fluxes
        let mut fd_work = 0.0;
        for j in 0..3 {
            fd_work += fd4(
                |y| {
                    let l = local(f, tr, y);
                    (0..3).map(|i| l.tau[i][j] * l.vel[i]).sum::<f64>()
                },
                x,
                j,
                delta,
            );
        }
        note("div (tau.u)".into(), lo.work, fd_work, tau_scale * vs / L);

        let mut fd_cond = 0.0;
        for j in 0..3 {
            fd_cond += fd4(
                |y| {
                    let l = local(f, tr, y);
                    l.kappa * f.t.d(y, j)
                },
                x,
                j,
                delta,
            );
        }
        note(
            "div (kappa grad T)".into(),
            lo.cond,
            fd_cond,
            lo.kappa * ts / (L * L),
        );
    }

    SelfCheck {
        worst,
        what,
        checks,
    }
}

/// The Taylor–Green plane-wave decomposition against the direct product form.
///
/// `sin a cos b = ½[sin(a+b) + sin(a−b)]` is an identity, so this must hold to
/// round-off; it is here because a transcription slip in the amplitudes or the
/// `(1,−1,0)` triple would otherwise give a perfectly smooth *wrong* field, and
/// a wrong-but-smooth field converges at order 2 against its own derivatives and
/// tells you nothing.
pub fn taylor_green_matches_product_form() -> f64 {
    use std::f64::consts::TAU;
    let f = taylor_green();
    let mut worst = 0.0f64;
    for a in 0..7 {
        for b in 0..5 {
            let x = [0.137 * a as f64, 0.211 * b as f64, 0.3];
            let (kx, ky) = (TAU * x[0] / L, TAU * x[1] / L);
            let want = [kx.sin() * ky.cos(), -kx.cos() * ky.sin(), 0.0];
            let want_t = 300.0 + 25.0 * kx.cos() * ky.cos();
            for (i, wanti) in want.iter().enumerate() {
                worst = worst.max((f.vel[i].value(x) - wanti).abs());
            }
            worst = worst.max((f.t.value(x) - want_t).abs() / 300.0);
        }
    }
    worst
}
