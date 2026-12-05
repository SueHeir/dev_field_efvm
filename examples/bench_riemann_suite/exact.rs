//! Exact Riemann solver for the 1-D ideal-gas Euler equations.
//!
//! # Provenance
//!
//! This is **not new code**. It is the self-contained exact solver already in
//! `crates/cfd_solver/tests/sod_exact_convergence.rs` (functions `f_and_df`,
//! `star_state`, `exact_density`), copied here and *generalised* from Sod's
//! hard-coded module constants to an explicit left/right state pair so the same
//! reference serves every test in the suite. The algorithm — a Newton solve for
//! the star-region pressure followed by self-similar sampling — is Toro,
//! *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed. (2009),
//! Ch. 4: eqs. 4.6-4.7 for the pressure functions `f_K(p)`, §4.3 for the Newton
//! iteration on `f_L(p) + f_R(p) + (u_R - u_L) = 0`, and §4.5 for the sampling
//! routine. Nothing was re-derived; the branch structure and every exponent are
//! line-for-line the same as the test's.
//!
//! Three things were *added*, none of which touch the sampling arithmetic:
//!
//! * `RiemannProblem` — the state pair, γ, x0, domain and output time, so the
//!   solver is a function of its data rather than of module constants.
//! * [`RiemannProblem::pressure_positivity_margin`] — Toro eq. 4.40, the
//!   condition `(2 a_L + 2 a_R)/(γ-1) > u_R - u_L` under which a *vacuum does
//!   not* form. The 123 problem sits deliberately close to it, so the suite
//!   states the margin rather than assuming it.
//! * [`RiemannProblem::waves`] — the analytic wave speeds and positions, which
//!   the test computed inline for its containment check. The suite needs them
//!   per test, and the shock-position gate needs the exact shock location.
//!
//! The reference is therefore INDEPENDENT of the code under test in exactly the
//! sense the original test claims: it shares no flux, EOS-evaluation,
//! reconstruction or time-integration path with the solver.

#![allow(dead_code)]

/// One side's primitive state `(ρ, u, p)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State {
    pub rho: f64,
    pub u: f64,
    pub p: f64,
}

impl State {
    pub fn new(rho: f64, u: f64, p: f64) -> Self {
        Self { rho, u, p }
    }
}

/// A complete 1-D Riemann problem: the data, where the diaphragm is, how long to
/// run, and on what domain the error is scored.
#[derive(Clone, Copy, Debug)]
pub struct RiemannProblem {
    pub gamma: f64,
    pub left: State,
    pub right: State,
    pub x0: f64,
    pub t_out: f64,
    pub domain_lo: f64,
    pub domain_hi: f64,
}

/// Kinds of wave in the exact solution, left to right.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WaveKind {
    /// Left-facing shock.
    LeftShock,
    /// Head (fastest-left characteristic) of a left rarefaction fan.
    LeftFanHead,
    /// Tail of a left rarefaction fan.
    LeftFanTail,
    /// The contact discontinuity.
    Contact,
    /// Tail of a right rarefaction fan.
    RightFanTail,
    /// Head of a right rarefaction fan.
    RightFanHead,
    /// Right-facing shock.
    RightShock,
}

/// One wave of the exact solution at `t_out`.
#[derive(Clone, Copy, Debug)]
pub struct Wave {
    pub kind: WaveKind,
    /// Self-similar speed `s = (x - x0)/t`.
    pub speed: f64,
    /// Position at `t_out`.
    pub x: f64,
    /// Exact density immediately on the low-`x` side of this wave.
    pub rho_behind: f64,
    /// Exact density immediately on the high-`x` side of this wave.
    pub rho_ahead: f64,
}

/// Solved star region.
#[derive(Clone, Copy, Debug)]
pub struct Star {
    pub p: f64,
    pub u: f64,
    /// Density just left of the contact.
    pub rho_l: f64,
    /// Density just right of the contact.
    pub rho_r: f64,
    /// Newton iterations consumed.
    pub iters: usize,
    /// Relative residual of `f_L + f_R + Δu` at the accepted root, scaled by the
    /// data pressure scale. Reported so a reviewer can see the root is a root.
    pub residual: f64,
}

/// Pressure function `f_K(p)` and its derivative for one side of the interface
/// (Toro eqs. 4.6-4.7): a shock branch when `p > p_k`, a rarefaction branch
/// otherwise.
///
/// Copied verbatim from `sod_exact_convergence.rs::f_and_df` apart from taking
/// `(rho_k, p_k, a_k)` as arguments it already took.
fn f_and_df(p: f64, rho_k: f64, p_k: f64, a_k: f64, gamma: f64) -> (f64, f64) {
    if p > p_k {
        // Shock.
        let a_cap = 2.0 / ((gamma + 1.0) * rho_k);
        let b_cap = (gamma - 1.0) / (gamma + 1.0) * p_k;
        let sq = (a_cap / (b_cap + p)).sqrt();
        let f = (p - p_k) * sq;
        let df = sq * (1.0 - 0.5 * (p - p_k) / (b_cap + p));
        (f, df)
    } else {
        // Rarefaction.
        let f = 2.0 * a_k / (gamma - 1.0) * ((p / p_k).powf((gamma - 1.0) / (2.0 * gamma)) - 1.0);
        let df = 1.0 / (rho_k * a_k) * (p / p_k).powf(-(gamma + 1.0) / (2.0 * gamma));
        (f, df)
    }
}

impl RiemannProblem {
    pub fn sound_speed_left(&self) -> f64 {
        (self.gamma * self.left.p / self.left.rho).sqrt()
    }

    pub fn sound_speed_right(&self) -> f64 {
        (self.gamma * self.right.p / self.right.rho).sqrt()
    }

    /// Toro eq. 4.40, the *pressure positivity condition*: a vacuum opens in the
    /// star region unless
    ///
    /// ```text
    ///     2 a_L / (γ-1) + 2 a_R / (γ-1)  >  u_R - u_L
    /// ```
    ///
    /// Returned as `lhs - rhs`, so a positive value is the margin to vacuum and
    /// a non-positive value means the exact solution *contains* vacuum (for
    /// which this sampler, and the Newton iteration, are not valid). The 123
    /// problem is the test that puts this near zero on purpose.
    pub fn pressure_positivity_margin(&self) -> f64 {
        let g = self.gamma - 1.0;
        2.0 * self.sound_speed_left() / g + 2.0 * self.sound_speed_right() / g
            - (self.right.u - self.left.u)
    }

    /// Solve for the star-region pressure `p*` and velocity `u*` by Newton
    /// iteration on `f_L(p) + f_R(p) + (u_R − u_L) = 0` (Toro §4.3).
    ///
    /// Same iteration and same convergence test as
    /// `sod_exact_convergence.rs::star_state`. The initial guess is the
    /// arithmetic mean of the data pressures, as there; for the 123 problem that
    /// guess is five orders of magnitude above the root, which Newton on the
    /// (convex, monotone) pressure function still walks down, so the iteration
    /// count is reported rather than assumed.
    pub fn star(&self) -> Star {
        assert!(
            self.pressure_positivity_margin() > 0.0,
            "exact solution contains vacuum (Toro eq. 4.40 violated, margin = {:.6e}); \
             this sampler does not cover the vacuum case",
            self.pressure_positivity_margin()
        );
        let a_l = self.sound_speed_left();
        let a_r = self.sound_speed_right();
        let (rl, pl) = (self.left.rho, self.left.p);
        let (rr, pr) = (self.right.rho, self.right.p);

        let mut p = (0.5 * (pl + pr)).max(1e-6);
        let mut iters = 0usize;
        for k in 0..200 {
            let (fl, dfl) = f_and_df(p, rl, pl, a_l, self.gamma);
            let (fr, dfr) = f_and_df(p, rr, pr, a_r, self.gamma);
            let f = fl + fr + (self.right.u - self.left.u);
            let df = dfl + dfr;
            let p_new = (p - f / df).max(1e-12);
            iters = k + 1;
            if (2.0 * (p_new - p) / (p_new + p)).abs() < 1e-14 {
                p = p_new;
                break;
            }
            p = p_new;
        }
        let (fl, _) = f_and_df(p, rl, pl, a_l, self.gamma);
        let (fr, _) = f_and_df(p, rr, pr, a_r, self.gamma);
        let u_star = 0.5 * (self.left.u + self.right.u) + 0.5 * (fr - fl);
        let residual = (fl + fr + (self.right.u - self.left.u)).abs()
            / (a_l.max(a_r).max(1e-300));

        let g1 = (self.gamma - 1.0) / (self.gamma + 1.0);
        let rho_l = if p > pl {
            rl * (p / pl + g1) / (g1 * p / pl + 1.0)
        } else {
            rl * (p / pl).powf(1.0 / self.gamma)
        };
        let rho_r = if p > pr {
            rr * (p / pr + g1) / (g1 * p / pr + 1.0)
        } else {
            rr * (p / pr).powf(1.0 / self.gamma)
        };
        Star {
            p,
            u: u_star,
            rho_l,
            rho_r,
            iters,
            residual,
        }
    }

    /// Sample the self-similar exact solution at speed `s = (x − x0)/t`,
    /// returning the exact density there (Toro §4.5, the `sample` routine).
    /// Only density is needed for the L1 gate.
    ///
    /// Branch structure copied verbatim from
    /// `sod_exact_convergence.rs::exact_density`; the module constants
    /// `RHO_L/P_L/U_L/...` became `self.left/.right`.
    pub fn density_at_speed(&self, star: &Star, s: f64) -> f64 {
        let gamma = self.gamma;
        let a_l = self.sound_speed_left();
        let a_r = self.sound_speed_right();
        let g1 = (gamma - 1.0) / (gamma + 1.0);
        let (rl, ul, pl) = (self.left.rho, self.left.u, self.left.p);
        let (rr, ur, pr) = (self.right.rho, self.right.u, self.right.p);
        let p_star = star.p;
        let u_star = star.u;

        if s <= u_star {
            // Left of the contact.
            if p_star > pl {
                // Left shock.
                let sl = ul
                    - a_l
                        * ((gamma + 1.0) / (2.0 * gamma) * p_star / pl
                            + (gamma - 1.0) / (2.0 * gamma))
                            .sqrt();
                if s <= sl {
                    rl
                } else {
                    rl * (p_star / pl + g1) / (g1 * p_star / pl + 1.0)
                }
            } else {
                // Left rarefaction.
                let shl = ul - a_l;
                if s <= shl {
                    rl
                } else {
                    let a_star = a_l * (p_star / pl).powf((gamma - 1.0) / (2.0 * gamma));
                    let stl = u_star - a_star;
                    if s >= stl {
                        // Star region (left of contact).
                        rl * (p_star / pl).powf(1.0 / gamma)
                    } else {
                        // Inside the fan.
                        let a = 2.0 / (gamma + 1.0) * (a_l + (gamma - 1.0) / 2.0 * (ul - s));
                        rl * (a / a_l).powf(2.0 / (gamma - 1.0))
                    }
                }
            }
        } else {
            // Right of the contact.
            if p_star > pr {
                // Right shock.
                let sr = ur
                    + a_r
                        * ((gamma + 1.0) / (2.0 * gamma) * p_star / pr
                            + (gamma - 1.0) / (2.0 * gamma))
                            .sqrt();
                if s >= sr {
                    rr
                } else {
                    rr * (p_star / pr + g1) / (g1 * p_star / pr + 1.0)
                }
            } else {
                // Right rarefaction.
                let shr = ur + a_r;
                if s >= shr {
                    rr
                } else {
                    let a_star = a_r * (p_star / pr).powf((gamma - 1.0) / (2.0 * gamma));
                    let str_tail = u_star + a_star;
                    if s <= str_tail {
                        rr * (p_star / pr).powf(1.0 / gamma)
                    } else {
                        let a = 2.0 / (gamma + 1.0) * (a_r - (gamma - 1.0) / 2.0 * (ur - s));
                        rr * (a / a_r).powf(2.0 / (gamma - 1.0))
                    }
                }
            }
        }
    }

    /// Exact density at position `x` and time `t`.
    pub fn density_at(&self, star: &Star, x: f64, t: f64) -> f64 {
        self.density_at_speed(star, (x - self.x0) / t)
    }

    /// Every wave of the exact solution at `t`, left to right, with the exact
    /// density on each side. The structure (shock vs fan on each side) follows
    /// from `p*` against the data pressures, exactly as the sampler branches.
    pub fn waves(&self, star: &Star, t: f64) -> Vec<Wave> {
        let gamma = self.gamma;
        let a_l = self.sound_speed_left();
        let a_r = self.sound_speed_right();
        let (rl, ul, pl) = (self.left.rho, self.left.u, self.left.p);
        let (rr, ur, pr) = (self.right.rho, self.right.u, self.right.p);
        let mut out: Vec<Wave> = Vec::new();
        let at = |s: f64| self.x0 + s * t;
        let eps = 1e-9;

        if star.p > pl {
            let s = ul
                - a_l
                    * ((gamma + 1.0) / (2.0 * gamma) * star.p / pl
                        + (gamma - 1.0) / (2.0 * gamma))
                        .sqrt();
            out.push(Wave {
                kind: WaveKind::LeftShock,
                speed: s,
                x: at(s),
                rho_behind: rl,
                rho_ahead: star.rho_l,
            });
        } else {
            let a_star = a_l * (star.p / pl).powf((gamma - 1.0) / (2.0 * gamma));
            let (sh, st) = (ul - a_l, star.u - a_star);
            out.push(Wave {
                kind: WaveKind::LeftFanHead,
                speed: sh,
                x: at(sh),
                rho_behind: rl,
                rho_ahead: self.density_at_speed(star, sh + eps),
            });
            out.push(Wave {
                kind: WaveKind::LeftFanTail,
                speed: st,
                x: at(st),
                rho_behind: self.density_at_speed(star, st - eps),
                rho_ahead: star.rho_l,
            });
        }
        out.push(Wave {
            kind: WaveKind::Contact,
            speed: star.u,
            x: at(star.u),
            rho_behind: star.rho_l,
            rho_ahead: star.rho_r,
        });
        if star.p > pr {
            let s = ur
                + a_r
                    * ((gamma + 1.0) / (2.0 * gamma) * star.p / pr
                        + (gamma - 1.0) / (2.0 * gamma))
                        .sqrt();
            out.push(Wave {
                kind: WaveKind::RightShock,
                speed: s,
                x: at(s),
                rho_behind: star.rho_r,
                rho_ahead: rr,
            });
        } else {
            let a_star = a_r * (star.p / pr).powf((gamma - 1.0) / (2.0 * gamma));
            let (st, sh) = (star.u + a_star, ur + a_r);
            out.push(Wave {
                kind: WaveKind::RightFanTail,
                speed: st,
                x: at(st),
                rho_behind: star.rho_r,
                rho_ahead: self.density_at_speed(star, st + eps),
            });
            out.push(Wave {
                kind: WaveKind::RightFanHead,
                speed: sh,
                x: at(sh),
                rho_behind: self.density_at_speed(star, sh - eps),
                rho_ahead: rr,
            });
        }
        out
    }

    /// Exact density range over the scored domain at `t`, sampled on `n` points.
    /// This is the amplitude `Δρ` the L1 band is written in terms of: it is a
    /// property of the *analytic* solution, so using it in a band is not fitting
    /// to a numerical result.
    pub fn density_range(&self, star: &Star, t: f64, n: usize) -> (f64, f64) {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for i in 0..n {
            let x = self.domain_lo
                + (self.domain_hi - self.domain_lo) * (i as f64) / ((n - 1) as f64);
            let r = self.density_at(star, x, t);
            lo = lo.min(r);
            hi = hi.max(r);
        }
        (lo, hi)
    }

    /// Cell-averaged exact density on a cell `[xa, xb]`, by `m`-point midpoint
    /// quadrature. Comparing a finite-volume cell average against a *point*
    /// sample of a discontinuous function puts an O(1) error in the one cell
    /// containing each discontinuity; averaging removes that artefact, which at
    /// N = 100 is not negligible in L1.
    pub fn density_cell_average(&self, star: &Star, xa: f64, xb: f64, t: f64, m: usize) -> f64 {
        let h = (xb - xa) / (m as f64);
        let mut s = 0.0;
        for k in 0..m {
            let x = xa + h * (k as f64 + 0.5);
            s += self.density_at(star, x, t);
        }
        s / (m as f64)
    }
}
