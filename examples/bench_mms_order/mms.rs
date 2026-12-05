//! The manufactured solution, its analytic derivatives, and the analytic source
//! terms for the equations **this solver actually discretizes**.
//!
//! Procedure and functional form follow Roy, Nelson, Smith & Ober, *Verification
//! of Euler/Navier–Stokes codes using the method of manufactured solutions*,
//! Int. J. Numer. Meth. Fluids **44**(6):599–620 (2004),
//! DOI [10.1002/fld.660](https://doi.org/10.1002/fld.660) — "Roy2004MMS".
//! Their six steps (§3.2) are implemented as:
//!
//! 1. *Choose the governing equations* — [`Case::euler`] / [`Case::navier_stokes`]
//!    below; see the note on the viscous operator.
//! 2. *Choose the form of the manufactured solution* — Roy Eq. (A1): each
//!    primitive variable is a constant plus three sine/cosine terms.
//! 3. *Apply the governing equations to it to generate analytic source terms* —
//!    [`Case::source`]. Roy used Mathematica; here the product/chain rule is
//!    applied by hand to closed-form derivatives, and the result is checked
//!    against Richardson-extrapolated finite differences of the analytic flux
//!    vector in [`tests`] (to ~1e-9 relative), which is the guard against an
//!    algebra slip that Mathematica provided for them.
//! 4. *Solve on multiple mesh levels with analytic BCs and source terms* — the
//!    driver in `main.rs` (periodic) and `forest_main.rs` (Dirichlet).
//! 5. *Evaluate the global discretization error* — Roy Eq. (13), extended with
//!    the L1 norm.
//! 6. *Compare observed with formal order of accuracy* — Roy Eq. (14), with an
//!    asymptotic-range check across the ladder.
//!
//! **Departures from Roy2004MMS, and why** (all three are stated in the README):
//!
//! * **Periodicity.** Roy's arguments are `a_φ π x / L` and his cross term is
//!   `cos(a_φxy π x y / L²)`; neither is `L`-periodic. We keep his sine/cosine
//!   *structure* and amplitude scales (his Tables BI and BII) but make every
//!   wavenumber an integer number of full periods over `L`, and replace the
//!   `xy` cross term with the plane-wave cross term `fs(2π a (x ± y)/L)`. The
//!   solution is then exactly `L`-periodic, so the primary ladder can run with
//!   periodic boundaries and the measured order is not contaminated by a
//!   boundary-condition treatment. Roy instead used exact Dirichlet inflow
//!   values (his §2.4) — which is what the p4est/MPI repeat does.
//! * **Prandtl number.** Roy uses `Pr = 1`; `cfd_eos::thermal_conductivity`
//!   hard-codes `Pr = 0.72`, so the source is derived with 0.72. A manufactured
//!   solution must be differentiated through the code's *own* constants or the
//!   test measures the wrong thing.
//! * **Viscous operator — THIS IS CURRENTLY WRONG, AND THE NS PATHS ARE INVALID.**
//!   The source below is derived from the constant-coefficient Laplacian form
//!   `μ∇²u` + `κ∇²T` with the energy work term `u·(μ∇²u)`, on the assumption
//!   that this is what `cfd_solver` implements. It is not.
//!   `cfd_solver::viscous_face_flux` assembles the **full compressible Newtonian
//!   stress tensor** — Roy's own Eqs. (9)–(10) —
//!   `τ_ij = μ(∂u_i/∂x_j + ∂u_j/∂x_i) − (2/3)μ δ_ij ∇·u` with energy flux
//!   `τ·u − q`. The operator the source must cancel is therefore
//!   `∇·τ = μ(∇²u_i + (1/3)∂_i(∇·u))` on momentum and
//!   `u·(∇·τ) + τ:∇u + κ∇²T` on energy. Because this manufactured solution has
//!   `∇·u ≠ 0`, the dilatational term, the cross-derivative shear terms and the
//!   dissipation function `τ:∇u` are all non-zero and all missing here, so the
//!   residual does not vanish under refinement and the measured NS order
//!   collapses (`ns-muscl2` interior: 0.010). Re-deriving against `∇·τ` needs
//!   mixed second derivatives `∂²/∂x∂y`, which [`SineField`] does not yet
//!   expose. See the README section "The viscous source term is wrong".
//!   `navier_stokes_source_matches_divergence_minus_viscous` does NOT catch this:
//!   it checks this source against *this file's own* model of the operator, never
//!   against `cfd_solver`'s.
//!
//! `w ≡ 0` and `∂/∂z ≡ 0`: the solution is two-dimensional, as Roy's is.

// `inviscid_flux` is used by the finite-difference verification tests and by the
// forest driver's diagnostics, not by every binary that includes this module.
#![allow(dead_code)]

use cfd_eos::{thermal_conductivity, IdealGas};
use cfd_state::{ConsVar, PrimVar};
use field_core::Vec3;

/// Domain edge length `L` [m] (Roy Appendix B: `L = 1 m`).
pub const L: f64 = 1.0;

/// One sine/cosine term `A · f(2π (n_x x + n_y y) / L)` of a primitive variable.
///
/// `n_x`, `n_y` are integer numbers of full periods over `L`, which is what makes
/// the whole solution exactly `L`-periodic (see the module note). A term with
/// both non-zero is Roy's cross term in periodic form.
#[derive(Clone, Copy, Debug)]
pub struct Term {
    pub amp: f64,
    pub nx: f64,
    pub ny: f64,
    /// `true` ⇒ `sin`, `false` ⇒ `cos`.
    pub sin: bool,
}

impl Term {
    const fn new(amp: f64, nx: f64, ny: f64, sin: bool) -> Self {
        Term { amp, nx, ny, sin }
    }
    #[inline]
    fn theta(&self, x: f64, y: f64) -> f64 {
        std::f64::consts::TAU * (self.nx * x + self.ny * y) / L
    }
    #[inline]
    fn f(&self, x: f64, y: f64) -> f64 {
        let t = self.theta(x, y);
        if self.sin {
            t.sin()
        } else {
            t.cos()
        }
    }
    /// `d/dθ` of the chosen trig function, evaluated at `θ(x, y)`.
    #[inline]
    fn df(&self, x: f64, y: f64) -> f64 {
        let t = self.theta(x, y);
        if self.sin {
            t.cos()
        } else {
            -t.sin()
        }
    }
}

/// One primitive variable: a mean plus three [`Term`]s (Roy Eq. (A1)).
///
/// All derivatives are closed form: for a term `A f(θ)` with
/// `θ = 2π(n_x x + n_y y)/L` and `κ = 2π/L`,
/// `∂_x = A κ n_x f'(θ)`, `∂_xx = −A κ² n_x² f(θ)`, and likewise in `y`.
#[derive(Clone, Copy, Debug)]
pub struct Primitive {
    pub mean: f64,
    pub terms: [Term; 3],
}

impl Primitive {
    #[inline]
    pub fn val(&self, x: f64, y: f64) -> f64 {
        self.mean + self.terms.iter().map(|t| t.amp * t.f(x, y)).sum::<f64>()
    }
    #[inline]
    pub fn dx(&self, x: f64, y: f64) -> f64 {
        let k = std::f64::consts::TAU / L;
        self.terms.iter().map(|t| t.amp * k * t.nx * t.df(x, y)).sum()
    }
    #[inline]
    pub fn dy(&self, x: f64, y: f64) -> f64 {
        let k = std::f64::consts::TAU / L;
        self.terms.iter().map(|t| t.amp * k * t.ny * t.df(x, y)).sum()
    }
    #[inline]
    pub fn dxx(&self, x: f64, y: f64) -> f64 {
        let k = std::f64::consts::TAU / L;
        self.terms.iter().map(|t| -t.amp * k * k * t.nx * t.nx * t.f(x, y)).sum()
    }
    #[inline]
    pub fn dyy(&self, x: f64, y: f64) -> f64 {
        let k = std::f64::consts::TAU / L;
        self.terms.iter().map(|t| -t.amp * k * k * t.ny * t.ny * t.f(x, y)).sum()
    }
    /// Mixed second derivative `∂²/∂x∂y = −A κ² n_x n_y f(θ)`.
    ///
    /// Needed only by the viscous source: the divergence of the Newtonian stress
    /// tensor contains `∂_i(∇·u)`, which couples `∂²u/∂x∂y` and `∂²v/∂x∂y`. It is
    /// zero for a term that varies along only one axis, and non-zero for Roy's
    /// cross term — which is precisely why that term has to be there.
    #[inline]
    pub fn dxy(&self, x: f64, y: f64) -> f64 {
        let k = std::f64::consts::TAU / L;
        self.terms.iter().map(|t| -t.amp * k * k * t.nx * t.ny * t.f(x, y)).sum()
    }
    /// Worst-case deviation from the mean, `Σ|A_i|` — used for the realizability
    /// guard (Roy §3.2: "solutions should be avoided which have negative
    /// densities, pressures, temperatures").
    pub fn max_swing(&self) -> f64 {
        self.terms.iter().map(|t| t.amp.abs()).sum()
    }
}

/// A manufactured-solution case: the solution, the gas, and (for Navier–Stokes)
/// the constant viscosity.
#[derive(Clone, Copy, Debug)]
pub struct Case {
    pub rho: Primitive,
    pub u: Primitive,
    pub v: Primitive,
    pub p: Primitive,
    pub gas: IdealGas,
    /// `Some(μ)` ⇒ include the solver's viscous operator in the source.
    pub mu: Option<f64>,
}

impl Case {
    /// **Supersonic Euler** case. Amplitudes and means are Roy Table BI
    /// (ρ₀ = 1 kg/m³, u₀ = v₀ = 800 m/s, p₀ = 1e5 N/m²); wavenumbers are integer
    /// periods and the `xy` cross terms — zero in Roy's Euler table — are given
    /// small non-zero plane-wave amplitudes so that no flux term is separable in
    /// `x` and `y` alone (Roy §3.2: the solution must "exercise all terms").
    ///
    /// Realizable: ρ ≥ 0.70 kg/m³, p ≥ 2.0e4 N/m²; the flow is supersonic
    /// everywhere (M ≈ 1.8–8.6), as Roy's Euler case is.
    pub fn euler() -> Self {
        Case {
            rho: Primitive {
                mean: 1.0,
                terms: [
                    Term::new(0.15, 1.0, 0.0, true),
                    Term::new(-0.10, 0.0, 2.0, false),
                    Term::new(0.05, 1.0, 1.0, false),
                ],
            },
            u: Primitive {
                mean: 800.0,
                terms: [
                    Term::new(50.0, 2.0, 0.0, true),
                    Term::new(-30.0, 0.0, 1.0, false),
                    Term::new(20.0, 1.0, -1.0, false),
                ],
            },
            v: Primitive {
                mean: 800.0,
                terms: [
                    Term::new(-75.0, 1.0, 0.0, false),
                    Term::new(40.0, 0.0, 2.0, true),
                    Term::new(25.0, 1.0, 1.0, false),
                ],
            },
            p: Primitive {
                mean: 1.0e5,
                terms: [
                    Term::new(0.20e5, 2.0, 0.0, false),
                    Term::new(0.50e5, 0.0, 1.0, true),
                    Term::new(0.10e5, 1.0, 1.0, true),
                ],
            },
            gas: IdealGas::air(),
            mu: None,
        }
    }

    /// **Subsonic Navier–Stokes** case, μ = 10 N·s/m² (Roy Table BII and §2.2).
    ///
    /// Roy chooses that deliberately large viscosity "in order to obtain a
    /// balance between convection and diffusion" — without it the diffusive terms
    /// are so much smaller than the convective ones that a mistake in them hides
    /// and the order test gives a false positive (his §4.2). Here the convective
    /// and viscous contributions to the x-momentum source are both O(1e3–1e4),
    /// and to the energy source both O(1e7).
    ///
    /// Realizable: ρ ≥ 0.67 kg/m³, p ≥ 2.5e4 N/m²; M ≈ 0.3.
    pub fn navier_stokes() -> Self {
        Case {
            rho: Primitive {
                mean: 1.0,
                terms: [
                    Term::new(0.10, 1.0, 0.0, true),
                    Term::new(0.15, 0.0, 1.0, false),
                    Term::new(0.08, 1.0, 1.0, false),
                ],
            },
            u: Primitive {
                mean: 70.0,
                terms: [
                    Term::new(4.0, 2.0, 0.0, true),
                    Term::new(-12.0, 0.0, 1.0, false),
                    Term::new(7.0, 1.0, -1.0, false),
                ],
            },
            v: Primitive {
                mean: 90.0,
                terms: [
                    Term::new(-20.0, 1.0, 0.0, false),
                    Term::new(4.0, 0.0, 1.0, true),
                    Term::new(-11.0, 1.0, 1.0, false),
                ],
            },
            p: Primitive {
                mean: 1.0e5,
                terms: [
                    Term::new(-0.30e5, 1.0, 0.0, false),
                    Term::new(0.20e5, 0.0, 1.0, true),
                    Term::new(-0.25e5, 1.0, 1.0, true),
                ],
            },
            gas: IdealGas::air(),
            mu: Some(10.0),
        }
    }

    /// Roy §3.2's realizability guard: the worst-case density and pressure over
    /// the whole domain must stay strictly positive.
    pub fn realizable(&self) -> bool {
        self.rho.mean - self.rho.max_swing() > 0.0 && self.p.mean - self.p.max_swing() > 0.0
    }

    /// Primitive state of the manufactured solution at `x` (`w ≡ 0`).
    pub fn prim(&self, x: Vec3) -> PrimVar {
        let (px, py) = (x[0], x[1]);
        let rho = self.rho.val(px, py);
        let pr = self.p.val(px, py);
        PrimVar::new(
            rho,
            self.u.val(px, py),
            self.v.val(px, py),
            0.0,
            pr,
            pr / (rho * self.gas.r_gas),
        )
    }

    /// Conserved state of the manufactured solution at `x`. This is both the
    /// initial condition and the reference the discretization error is measured
    /// against.
    pub fn state(&self, x: Vec3) -> ConsVar {
        use cfd_eos::Eos;
        self.gas.prim_to_cons(&self.prim(x))
    }

    /// Inviscid flux vector in direction `axis` (0 = x, 1 = y) — only used by the
    /// finite-difference verification of [`source`](Case::source).
    pub fn inviscid_flux(&self, x: Vec3, axis: usize) -> ConsVar {
        let p = self.prim(x);
        let g = self.gas.gamma;
        let h = g / (g - 1.0) * p.p + 0.5 * p.rho * (p.u * p.u + p.v * p.v);
        match axis {
            0 => ConsVar::new(p.rho * p.u, p.rho * p.u * p.u + p.p, p.rho * p.u * p.v, 0.0, p.u * h),
            1 => ConsVar::new(p.rho * p.v, p.rho * p.u * p.v, p.rho * p.v * p.v + p.p, 0.0, p.v * h),
            _ => ConsVar::ZERO,
        }
    }

    /// Temperature `T = p/(ρR)` and its second derivatives, closed form.
    fn temperature_laplacian(&self, x: f64, y: f64) -> f64 {
        let r = self.rho.val(x, y);
        let (rx, ry) = (self.rho.dx(x, y), self.rho.dy(x, y));
        let (rxx, ryy) = (self.rho.dxx(x, y), self.rho.dyy(x, y));
        let p = self.p.val(x, y);
        let (px, py) = (self.p.dx(x, y), self.p.dy(x, y));
        let (pxx, pyy) = (self.p.dxx(x, y), self.p.dyy(x, y));
        let inv_r = 1.0 / r;
        // T = p/(Rρ) ⇒ T_xx = (p_xx/ρ − 2 p_x ρ_x/ρ² − p ρ_xx/ρ² + 2 p ρ_x²/ρ³)/R
        let txx = (pxx * inv_r - 2.0 * px * rx * inv_r * inv_r - p * rxx * inv_r * inv_r
            + 2.0 * p * rx * rx * inv_r * inv_r * inv_r)
            / self.gas.r_gas;
        let tyy = (pyy * inv_r - 2.0 * py * ry * inv_r * inv_r - p * ryy * inv_r * inv_r
            + 2.0 * p * ry * ry * inv_r * inv_r * inv_r)
            / self.gas.r_gas;
        txx + tyy
    }

    /// The **analytic source term** `S(x)` of Roy step 3, in conserved variables
    /// per unit volume per unit time:
    ///
    /// ```text
    /// S = ∂F/∂x + ∂G/∂y − V(U)
    /// ```
    ///
    /// with `∂U/∂t = 0` because the manufactured solution is steady (Roy's are
    /// too: "the chosen solutions are thus smoothly varying functions in space,
    /// while the temporal accuracy is not addressed in this study"), `F`/`G` the
    /// inviscid fluxes, and `V` the viscous operator **as `cfd_solver`
    /// implements it** — the divergence of the full compressible Newtonian stress
    /// tensor plus Fourier conduction, i.e. Roy's Eqs. (9)–(10):
    ///
    /// ```text
    /// τ_ij = μ(∂u_i/∂x_j + ∂u_j/∂x_i) − (2/3) μ δ_ij ∇·u,   q = −κ∇T
    ///
    /// momentum:  ∇·τ|_i = μ ∇²u_i + (1/3) μ ∂_i(∇·u)        (μ constant)
    /// energy:    ∇·(τ·u) − ∇·q = u·(∇·τ) + τ:∇u + κ ∇²T     (κ constant)
    /// τ:∇u = μ[2u_x² + 2v_y² + (u_y + v_x)²] − (2/3) μ (∇·u)²
    /// ```
    ///
    /// with `κ = μ c_p / 0.72` from `cfd_eos::thermal_conductivity`. The `(1/3)`
    /// on momentum is what is left of `∂_i(∇·u) − (2/3)∂_i(∇·u)`; `w ≡ 0` and
    /// `∂/∂z ≡ 0` make every `z` term vanish (`τ_zz = −(2/3)μ∇·u` is non-zero but
    /// `z`-independent, so `∂_z τ_zz = 0`, and it meets `∂w/∂z = 0` in `τ:∇u`),
    /// which is why the 2-D forms above are exact for this solution.
    pub fn source(&self, x: Vec3) -> ConsVar {
        let (xx, yy) = (x[0], x[1]);
        let g = self.gas.gamma;

        let r = self.rho.val(xx, yy);
        let (rx, ry) = (self.rho.dx(xx, yy), self.rho.dy(xx, yy));
        let u = self.u.val(xx, yy);
        let (ux, uy) = (self.u.dx(xx, yy), self.u.dy(xx, yy));
        let v = self.v.val(xx, yy);
        let (vx, vy) = (self.v.dx(xx, yy), self.v.dy(xx, yy));
        let (px, py) = (self.p.dx(xx, yy), self.p.dy(xx, yy));

        // Mass: ∂(ρu)/∂x + ∂(ρv)/∂y
        let s_rho = rx * u + r * ux + ry * v + r * vy;
        // x-momentum: ∂(ρu² + p)/∂x + ∂(ρuv)/∂y
        let s_rho_u = (rx * u * u + 2.0 * r * u * ux + px)
            + (ry * u * v + r * uy * v + r * u * vy);
        // y-momentum: ∂(ρuv)/∂x + ∂(ρv² + p)/∂y
        let s_rho_v = (rx * u * v + r * ux * v + r * u * vx)
            + (ry * v * v + 2.0 * r * v * vy + py);
        // Energy: ∂(uH)/∂x + ∂(vH)/∂y with H = ρe_t + p = γp/(γ−1) + ½ρ|u|²
        let ke = 0.5 * (u * u + v * v);
        let h = g / (g - 1.0) * self.p.val(xx, yy) + r * ke;
        let hx = g / (g - 1.0) * px + rx * ke + r * (u * ux + v * vx);
        let hy = g / (g - 1.0) * py + ry * ke + r * (u * uy + v * vy);
        let s_rho_e = ux * h + u * hx + vy * h + v * hy;

        let mut s = ConsVar::new(s_rho, s_rho_u, s_rho_v, 0.0, s_rho_e);

        if let Some(mu) = self.mu {
            let (_div_x, _div_y, visc_u, visc_v, dissip) = self.viscous_terms(xx, yy, mu);
            let kappa = thermal_conductivity(mu, self.gas.gamma, self.gas.r_gas);
            let lap_t = self.temperature_laplacian(xx, yy);
            // Subtract the viscous RHS the solver will add: ∇·τ on momentum and
            // u·(∇·τ) + τ:∇u + κ∇²T on energy.
            s.rho_u -= visc_u;
            s.rho_v -= visc_v;
            s.rho_e -= u * visc_u + v * visc_v + dissip + kappa * lap_t;
        }
        s
    }

    /// The viscous operator of the **full Newtonian stress tensor** at `(x, y)`,
    /// for constant `μ`, as `cfd_solver::viscous_face_flux` assembles it.
    ///
    /// Returns `(∂_x(∇·u), ∂_y(∇·u), ∇·τ|_x, ∇·τ|_y, τ:∇u)`. Split out of
    /// [`Case::source`] so the test can exercise it directly.
    pub fn viscous_terms(&self, xx: f64, yy: f64, mu: f64) -> (f64, f64, f64, f64, f64) {
        let (ux, uy) = (self.u.dx(xx, yy), self.u.dy(xx, yy));
        let (vx, vy) = (self.v.dx(xx, yy), self.v.dy(xx, yy));
        let (uxx, uyy, uxy) =
            (self.u.dxx(xx, yy), self.u.dyy(xx, yy), self.u.dxy(xx, yy));
        let (vxx, vyy, vxy) =
            (self.v.dxx(xx, yy), self.v.dyy(xx, yy), self.v.dxy(xx, yy));

        // ∇·u and its gradient. ∂_x(∇·u) = u_xx + v_xy, ∂_y(∇·u) = u_xy + v_yy.
        let div = ux + vy;
        let div_x = uxx + vxy;
        let div_y = uxy + vyy;

        // ∇·τ|_i = μ(∇²u_i + (1/3) ∂_i(∇·u)) for constant μ.
        let third = 1.0 / 3.0;
        let visc_u = mu * ((uxx + uyy) + third * div_x);
        let visc_v = mu * ((vxx + vyy) + third * div_y);

        // τ:∇u = μ[2u_x² + 2v_y² + (u_y + v_x)²] − (2/3)μ(∇·u)².
        let shear = uy + vx;
        let dissip =
            mu * (2.0 * ux * ux + 2.0 * vy * vy + shear * shear) - (2.0 / 3.0) * mu * div * div;

        (div_x, div_y, visc_u, visc_v, dissip)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Richardson-extrapolated central first derivative of `f` (4th-order).
    fn d1(f: &dyn Fn(f64) -> f64, x: f64, d: f64) -> f64 {
        let c = |h: f64| (f(x + h) - f(x - h)) / (2.0 * h);
        (4.0 * c(d / 2.0) - c(d)) / 3.0
    }

    /// Richardson-extrapolated central second derivative of `f` (4th-order).
    fn d2(f: &dyn Fn(f64) -> f64, x: f64, d: f64) -> f64 {
        let c = |h: f64| (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h);
        (4.0 * c(d / 2.0) - c(d)) / 3.0
    }

    /// Central mixed second derivative, 2nd-order: the standard four-point
    /// stencil for `\u2202\u00b2f/\u2202x\u2202y`.
    fn d1x1y(f: &dyn Fn(f64, f64) -> f64, x: f64, y: f64, h: f64) -> f64 {
        (f(x + h, y + h) - f(x + h, y - h) - f(x - h, y + h) + f(x - h, y - h))
            / (4.0 * h * h)
    }

    fn rel(a: f64, b: f64, scale: f64) -> f64 {
        (a - b).abs() / scale.max(1e-30)
    }

    /// Every closed-form derivative of every primitive must match a
    /// Richardson-extrapolated finite difference. This is the unit-level guard on
    /// the chain rule in [`Primitive`].
    #[test]
    fn primitive_derivatives_match_finite_differences() {
        for case in [Case::euler(), Case::navier_stokes()] {
            for prim in [case.rho, case.u, case.v, case.p] {
                let scale = prim.mean.abs().max(prim.max_swing());
                for &(x, y) in &[(0.137, 0.611), (0.5, 0.5), (0.903, 0.212), (0.0, 0.0)] {
                    let fx = |t: f64| prim.val(t, y);
                    let fy = |t: f64| prim.val(x, t);
                    assert!(rel(prim.dx(x, y), d1(&fx, x, 1e-4), scale * 10.0) < 1e-7);
                    assert!(rel(prim.dy(x, y), d1(&fy, y, 1e-4), scale * 10.0) < 1e-7);
                    assert!(rel(prim.dxx(x, y), d2(&fx, x, 1e-3), scale * 100.0) < 1e-6);
                    assert!(rel(prim.dyy(x, y), d2(&fy, y, 1e-3), scale * 100.0) < 1e-6);
                    // `dxy` is the derivative the viscous fix added, and it is
                    // the one a reader is most likely to doubt, so it is checked
                    // here directly and not only through the assembled
                    // `\u2207\u00b7\u03c4` in the Navier-Stokes test below. A looser
                    // tolerance because this stencil is 2nd-order, not
                    // Richardson-extrapolated like `d1`/`d2`.
                    let f2 = |a: f64, b: f64| prim.val(a, b);
                    assert!(
                        rel(prim.dxy(x, y), d1x1y(&f2, x, y, 1e-3), scale * 100.0) < 1e-4,
                        "dxy mismatch at ({x},{y}): analytic {} vs FD {}",
                        prim.dxy(x, y),
                        d1x1y(&f2, x, y, 1e-3),
                    );
                }
            }
        }
    }

    /// The assembled **Euler** source must equal the finite-differenced
    /// divergence of the analytic flux vector. This checks the product-rule
    /// assembly in [`Case::source`] end to end — the step Roy delegated to
    /// Mathematica.
    #[test]
    fn euler_source_matches_flux_divergence() {
        let case = Case::euler();
        for &(x, y) in &[(0.137, 0.611), (0.5, 0.25), (0.903, 0.212), (0.04, 0.96)] {
            let s = case.source([x, y, 0.0]);
            let comp = |u: &ConsVar, i: usize| match i {
                0 => u.rho,
                1 => u.rho_u,
                2 => u.rho_v,
                3 => u.rho_w,
                _ => u.rho_e,
            };
            for i in 0..5 {
                let fx = |t: f64| comp(&case.inviscid_flux([t, y, 0.0], 0), i);
                let fy = |t: f64| comp(&case.inviscid_flux([x, t, 0.0], 1), i);
                let div = d1(&fx, x, 1e-4) + d1(&fy, y, 1e-4);
                let scale = comp(&case.inviscid_flux([x, y, 0.0], 0), i).abs().max(1.0) * 1e3;
                assert!(
                    rel(comp(&s, i), div, scale) < 1e-7,
                    "euler source component {i} at ({x},{y}): analytic {} vs FD {div}",
                    comp(&s, i),
                );
            }
        }
    }

    /// The **Navier–Stokes** source must equal the finite-differenced inviscid
    /// divergence minus the finite-differenced viscous operator *as the solver
    /// implements it* — the divergence of the **full Newtonian stress tensor**
    /// plus Fourier conduction, Roy's Eqs. (9)–(10).
    ///
    /// The stress tensor here is assembled from the fields' analytic **first**
    /// derivatives (which the Euler test exercises independently) and then
    /// **finite-differenced** to form `∇·τ` and `∇·(τ·u)`. So what is under test
    /// is exactly the second-derivative algebra of
    /// [`Case::viscous_terms`] — `∇²u_i + (1/3)∂_i(∇·u)` and `τ:∇u` — which is
    /// where a mistake would actually be.
    ///
    /// Note what this does **not** do: it does not compare the assumed operator
    /// against `cfd_solver::viscous_face_flux`. It is a self-consistency check of
    /// this file, and an earlier version of it passed while the assumed operator
    /// was the wrong one entirely (a Laplacian instead of the stress tensor),
    /// which is how that defect survived. The cross-validation against the
    /// solver's own face flux is a filed follow-up, not something this test
    /// provides.
    #[test]
    fn navier_stokes_source_matches_divergence_minus_viscous() {
        let case = Case::navier_stokes();
        let mu = case.mu.unwrap();
        let kappa = thermal_conductivity(mu, case.gas.gamma, case.gas.r_gas);
        for &(x, y) in &[(0.137, 0.611), (0.5, 0.25), (0.903, 0.212)] {
            let s = case.source([x, y, 0.0]);
            let comp = |u: &ConsVar, i: usize| match i {
                0 => u.rho,
                1 => u.rho_u,
                2 => u.rho_v,
                3 => u.rho_w,
                _ => u.rho_e,
            };
            // The analytic stress tensor, built from first derivatives only.
            // tau[i][j] with i the momentum component and j the face normal;
            // tau is symmetric, and the trace correction sits on the diagonal.
            let tau = |a: f64, b: f64| {
                let (du_x, du_y) = (case.u.dx(a, b), case.u.dy(a, b));
                let (dv_x, dv_y) = (case.v.dx(a, b), case.v.dy(a, b));
                let div = du_x + dv_y;
                let txx = mu * (2.0 * du_x) - (2.0 / 3.0) * mu * div;
                let tyy = mu * (2.0 * dv_y) - (2.0 / 3.0) * mu * div;
                let txy = mu * (du_y + dv_x);
                [[txx, txy], [txy, tyy]]
            };
            // div(tau)|_i = d/dx tau[i][0] + d/dy tau[i][1], by finite difference.
            let visc_u = d1(&|t: f64| tau(t, y)[0][0], x, 1e-4)
                + d1(&|t: f64| tau(x, t)[0][1], y, 1e-4);
            let visc_v = d1(&|t: f64| tau(t, y)[1][0], x, 1e-4)
                + d1(&|t: f64| tau(x, t)[1][1], y, 1e-4);
            // div(tau.u): the energy flux through an x-normal face is
            // tau[0][0]*u + tau[1][0]*v, and through a y-normal face
            // tau[0][1]*u + tau[1][1]*v.
            let work_x = |a: f64, b: f64| tau(a, b)[0][0] * case.u.val(a, b)
                + tau(a, b)[1][0] * case.v.val(a, b);
            let work_y = |a: f64, b: f64| tau(a, b)[0][1] * case.u.val(a, b)
                + tau(a, b)[1][1] * case.v.val(a, b);
            let div_work = d1(&|t: f64| work_x(t, y), x, 1e-4)
                + d1(&|t: f64| work_y(x, t), y, 1e-4);
            let temp = |a: f64, b: f64| case.p.val(a, b) / (case.rho.val(a, b) * case.gas.r_gas);
            let tx_f = |t: f64| temp(t, y);
            let ty_f = |t: f64| temp(x, t);
            let lap_t = d2(&tx_f, x, 1e-3) + d2(&ty_f, y, 1e-3);
            let visc = ConsVar::new(
                0.0,
                visc_u,
                visc_v,
                0.0,
                div_work + kappa * lap_t,
            );
            for i in 0..5 {
                let fx = |t: f64| comp(&case.inviscid_flux([t, y, 0.0], 0), i);
                let fy = |t: f64| comp(&case.inviscid_flux([x, t, 0.0], 1), i);
                let want = d1(&fx, x, 1e-4) + d1(&fy, y, 1e-4) - comp(&visc, i);
                let scale = comp(&case.inviscid_flux([x, y, 0.0], 0), i).abs().max(1.0) * 1e3;
                assert!(
                    rel(comp(&s, i), want, scale) < 1e-6,
                    "NS source component {i} at ({x},{y}): analytic {} vs FD {want}",
                    comp(&s, i),
                );
            }
        }
    }

    /// Both cases must be realizable and exactly `L`-periodic — the two
    /// properties the whole measurement rests on.
    #[test]
    fn cases_are_realizable_and_periodic() {
        for case in [Case::euler(), Case::navier_stokes()] {
            assert!(case.realizable(), "manufactured solution must stay positive");
            for &(x, y) in &[(0.137, 0.611), (0.0, 0.5), (0.25, 0.0)] {
                let a = case.state([x, y, 0.0]);
                let bx = case.state([x + L, y, 0.0]);
                let by = case.state([x, y + L, 0.0]);
                for (p, q) in [(a, bx), (a, by)] {
                    assert!((p.rho - q.rho).abs() < 1e-12 * p.rho.abs());
                    assert!((p.rho_u - q.rho_u).abs() < 1e-9 * p.rho_u.abs());
                    assert!((p.rho_e - q.rho_e).abs() < 1e-9 * p.rho_e.abs());
                }
                let sa = case.source([x, y, 0.0]);
                let sb = case.source([x + L, y + L, 0.0]);
                assert!((sa.rho - sb.rho).abs() < 1e-6 * sa.rho.abs().max(1.0));
                assert!((sa.rho_e - sb.rho_e).abs() < 1e-6 * sa.rho_e.abs().max(1.0));
            }
        }
    }

    /// Non-vacuity: the Navier–Stokes source's viscous and convective parts must
    /// be comparable in magnitude, which is the condition Roy imposes (his §4.2)
    /// to stop a mistake in the diffusion terms from hiding: "in order to ensure
    /// that the viscous terms were of the same order of magnitude as the
    /// convective terms, the absolute viscosity was chosen as μ = 10 N s/m²  …
    /// By balancing these two terms, the possibility of a 'false positive' on the
    /// order of accuracy test is minimized."
    ///
    /// Measured as the ratio of domain RMS magnitudes (a pointwise ratio is
    /// meaningless wherever the convective part crosses zero).
    #[test]
    fn navier_stokes_balances_convection_and_diffusion() {
        let visc_case = Case::navier_stokes();
        let mut inviscid = visc_case;
        inviscid.mu = None;
        const NS: usize = 24;
        // [0] momentum advection ∇·(ρu⊗u) without the pressure gradient, [1] the
        // viscous momentum term, [2] energy convection, [3] the energy diffusion
        // term (viscous work + conduction).
        let mut acc = [0.0f64; 4];
        for i in 0..NS {
            for j in 0..NS {
                let x = [(i as f64 + 0.5) / NS as f64, (j as f64 + 0.5) / NS as f64, 0.0];
                let conv = inviscid.source(x);
                let total = visc_case.source(x);
                let px = visc_case.p.dx(x[0], x[1]);
                acc[0] += (conv.rho_u - px).powi(2);
                acc[1] += (conv.rho_u - total.rho_u).powi(2);
                acc[2] += conv.rho_e * conv.rho_e;
                acc[3] += (conv.rho_e - total.rho_e).powi(2);
            }
        }
        println!(
            "momentum: RMS viscous/advective = {:.3}",
            (acc[1] / acc[0]).sqrt()
        );
        println!("energy:   RMS diffusive/convective = {:.3}", (acc[3] / acc[2]).sqrt());
        // Gated on momentum, where Roy's "same order of magnitude" is directly
        // checkable: μ∇²u against ∇·(ρu⊗u). The pressure gradient is excluded
        // from the comparison because it is not a convective term and, at these
        // amplitudes, dominates both.
        let mom = (acc[1] / acc[0]).sqrt();
        assert!(
            (0.2..5.0).contains(&mom),
            "RMS viscous/advective momentum ratio {mom:.3} outside [0.2, 5] — the viscous \
             terms are not balanced against convection, so a mistake in them could hide \
             (Roy2004MMS §4.2)",
        );
        // Energy: conduction is a smaller fraction because the convective energy
        // flux carries the full enthalpy γp/(γ−1); a loose floor still rules out
        // the "diffusion negligible ⇒ false positive" regime Roy warns about.
        let ener = (acc[3] / acc[2]).sqrt();
        assert!(ener > 0.02, "energy diffusive/convective ratio {ener:.3} too small to verify");
    }
}
