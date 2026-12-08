//! **The** exact Riemann solver for the 1-D ideal-gas Euler equations — the
//! crate's analytic reference solution.
//!
//! # Why this is here and not in a benchmark
//!
//! This solver is the independent analytic reference three gates compare
//! against, and it existed **twice** in Rust before this module: once inline in
//! `crates/field_efvm_solver/tests/sod_exact_convergence.rs` (functions `f_and_df`,
//! `star_state`, `exact_density`, hard-wired to Sod's data through module
//! constants) and once in `examples/bench_riemann_suite/exact.rs` (the same
//! algorithm generalised to an explicit left/right state pair). The file you
//! are reading **is** the latter, moved here with `git mv` so the history
//! follows it, with a full [`RiemannProblem::sample`] added. The test's copy is
//! deleted and both consumers now call this module, so a typo can no longer be
//! fixed in one place and left in the other.
//!
//! # Provenance
//!
//! The algorithm — a Newton solve for the star-region pressure followed by
//! self-similar sampling — is Toro, *Riemann Solvers and Numerical Methods for
//! Fluid Dynamics*, 3rd ed. (2009), Ch. 4: eqs. 4.6–4.7 for the pressure
//! functions `f_K(p)`, §4.3 for the Newton iteration on
//! `f_L(p) + f_R(p) + (u_R − u_L) = 0`, §4.5 for the sampling routine, and
//! eq. 4.40 for the pressure-positivity (no-vacuum) condition. Nothing was
//! re-derived: the branch structure and every exponent are line-for-line those
//! of the two implementations this replaces, which is what makes the move
//! provably number-preserving (see `docs/promote-proof/`).
//!
//! **The book itself could not be obtained by this fleet** — see the acquisition
//! note in `examples/bench_riemann_suite/config.toml`, which records `Toro2009`
//! as `failed` on every retrieval route. The strongest primary-source contact
//! available is therefore the printed star-state digits of Toro's Table 4.1/4.3
//! as quoted by third parties, and [`tests`] pins this solver against them.
//! That limitation is the honest weakness of the reference and is restated in
//! the crate README.
//!
//! # What is INDEPENDENT about it
//!
//! It shares no flux, EOS-evaluation, reconstruction or time-integration path
//! with the solver under test — not even [`crate::RiemannFlux`]. It does not
//! take an [`field_efvm_eos::Eos`]: γ is a field of [`RiemannProblem`], because an
//! analytic reference that called the production EOS would stop being a check
//! on it. Keep it that way.
//!
//! # Consumers
//!
//! * `crates/field_efvm_solver/tests/sod_exact_convergence.rs` — the Sod L1 gate and
//!   its wrong-γ negative control.
//! * `examples/bench_riemann_suite` — the five-test Toro suite, its shock
//!   positions and its wave-containment assertions.
//! * `examples/sod_shock_tube` — the demo prints the exact profile alongside
//!   the numerical one.
//!
//! See the crate README for the consumers that want it next.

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
pub fn f_and_df(p: f64, rho_k: f64, p_k: f64, a_k: f64, gamma: f64) -> (f64, f64) {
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

    /// Sample the **full** self-similar exact solution at speed
    /// `s = (x − x0)/t`, returning `(ρ, u, p)` there — Toro §4.5, the `sample`
    /// routine.
    ///
    /// This is the one place the wave structure is decided, and
    /// [`density_at_speed`](Self::density_at_speed) is a projection of it, so
    /// the L1 gate and a profile plot can never disagree about which side of a
    /// wave a point falls on.
    ///
    /// The ten branches are those of the two implementations this module
    /// replaces, and every density expression is character-identical to the
    /// one it replaces, so the gates' numbers are unchanged (proven by re-run,
    /// not asserted — see `docs/promote-proof/`).
    pub fn sample(&self, star: &Star, s: f64) -> State {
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
                    State::new(rl, ul, pl)
                } else {
                    State::new(
                        rl * (p_star / pl + g1) / (g1 * p_star / pl + 1.0),
                        u_star,
                        p_star,
                    )
                }
            } else {
                // Left rarefaction.
                let shl = ul - a_l;
                if s <= shl {
                    State::new(rl, ul, pl)
                } else {
                    let a_star = a_l * (p_star / pl).powf((gamma - 1.0) / (2.0 * gamma));
                    let stl = u_star - a_star;
                    if s >= stl {
                        // Star region (left of contact).
                        State::new(rl * (p_star / pl).powf(1.0 / gamma), u_star, p_star)
                    } else {
                        // Inside the fan.
                        let a = 2.0 / (gamma + 1.0) * (a_l + (gamma - 1.0) / 2.0 * (ul - s));
                        let rho = rl * (a / a_l).powf(2.0 / (gamma - 1.0));
                        let u = 2.0 / (gamma + 1.0) * (a_l + (gamma - 1.0) / 2.0 * ul + s);
                        let p = pl * (a / a_l).powf(2.0 * gamma / (gamma - 1.0));
                        State::new(rho, u, p)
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
                    State::new(rr, ur, pr)
                } else {
                    State::new(
                        rr * (p_star / pr + g1) / (g1 * p_star / pr + 1.0),
                        u_star,
                        p_star,
                    )
                }
            } else {
                // Right rarefaction.
                let shr = ur + a_r;
                if s >= shr {
                    State::new(rr, ur, pr)
                } else {
                    let a_star = a_r * (p_star / pr).powf((gamma - 1.0) / (2.0 * gamma));
                    let str_tail = u_star + a_star;
                    if s <= str_tail {
                        State::new(rr * (p_star / pr).powf(1.0 / gamma), u_star, p_star)
                    } else {
                        let a = 2.0 / (gamma + 1.0) * (a_r - (gamma - 1.0) / 2.0 * (ur - s));
                        let rho = rr * (a / a_r).powf(2.0 / (gamma - 1.0));
                        let u = 2.0 / (gamma + 1.0) * (-a_r + (gamma - 1.0) / 2.0 * ur + s);
                        let p = pr * (a / a_r).powf(2.0 * gamma / (gamma - 1.0));
                        State::new(rho, u, p)
                    }
                }
            }
        }
    }

    /// Exact **density** at self-similar speed `s = (x − x0)/t`. The L1 gate
    /// scores density, so this is the hot path; it is a projection of
    /// [`sample`](Self::sample) so there is exactly one copy of the branch
    /// structure.
    pub fn density_at_speed(&self, star: &Star, s: f64) -> f64 {
        self.sample(star, s).rho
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

// ─────────────────────────────────────────────────────────────────────────────
// Tests: the solver against the printed numbers of the primary reference, and
// against the conservation/isentropy laws the sampled profile must obey.
// ─────────────────────────────────────────────────────────────────────────────
#[cfg(test)]
mod tests {
    use super::*;

    /// Toro's Table 4.1 test data, γ = 1.4, transcribed from
    /// `examples/bench_riemann_suite/config.toml` — which is where the
    /// provenance of every digit (and of the contested output times) is
    /// recorded. The output times do not enter these tests: a star state is a
    /// function of the data alone.
    fn toro(test: usize) -> RiemannProblem {
        let (left, right, x0, t_out) = match test {
            // Test 1 — Sod.
            1 => (State::new(1.0, 0.0, 1.0), State::new(0.125, 0.0, 0.1), 0.5, 0.2),
            // Test 2 — the "123 problem" / double rarefaction.
            2 => (State::new(1.0, -2.0, 0.4), State::new(1.0, 2.0, 0.4), 0.5, 0.15),
            // Test 3 — p ratio 1e5, strong right shock.
            3 => (State::new(1.0, 0.0, 1000.0), State::new(1.0, 0.0, 0.01), 0.5, 0.012),
            // Test 4 — two-shock collision.
            4 => (
                State::new(5.99924, 19.5975, 460.894),
                State::new(5.99242, -6.19633, 46.0950),
                0.4,
                0.035,
            ),
            _ => unreachable!("Toro Table 4.1 has tests 1..=5; 5 is not used here"),
        };
        RiemannProblem {
            gamma: 1.4,
            left,
            right,
            x0,
            t_out,
            domain_lo: 0.0,
            domain_hi: 1.0,
        }
    }

    /// **Primary-source pin, Test 1.** Toro's Table 4.1/4.3 prints the Sod star
    /// state as `p* = 0.30313`, `u* = 0.92745` (digits quoted out of the table
    /// by `hpc-maths/samurai-euler`, `euler/init/sod.hpp`; the book itself could
    /// not be obtained by this fleet — see the module docs). The solver must
    /// reproduce them to every printed digit.
    #[test]
    fn sod_star_state_matches_toro_table_4_1() {
        let star = toro(1).star();
        assert_eq!(format!("{:.5}", star.p), "0.30313", "p* = {}", star.p);
        assert_eq!(format!("{:.5}", star.u), "0.92745", "u* = {}", star.u);
    }

    /// **Primary-source pin, Test 2.** `p* = 0.00189` as printed (same route,
    /// `euler/init/double_rarefaction.hpp`), and the star density
    /// `ρ* = 2.19e-2` that Einfeldt et al. (1991) quote for the same problem —
    /// the number that makes this the positivity test rather than an accuracy
    /// test.
    #[test]
    fn toro2_123_star_state_matches_published() {
        let p = toro(2);
        let star = p.star();
        assert_eq!(format!("{:.5}", star.p), "0.00189", "p* = {}", star.p);
        // Symmetric problem: the two star densities are equal.
        assert_eq!(format!("{:.4}", star.rho_l), format!("{:.4}", star.rho_r));
        assert_eq!(format!("{:.2e}", star.rho_l), "2.19e-2", "ρ* = {}", star.rho_l);
        // Toro eq. 4.40: the margin to vacuum is 3.48 against Δu = 4. The
        // number is quoted in config.toml from the same source note.
        assert_eq!(
            format!("{:.2}", p.pressure_positivity_margin()),
            "3.48",
            "vacuum margin = {}",
            p.pressure_positivity_margin()
        );
    }

    /// **Primary-source pin, Test 3.** The density behind the right shock is
    /// essentially the strong-shock limit `(γ+1)/(γ−1) = 6`; the suite's
    /// provenance note records Toro's printed value as `ρ → 5.999`.
    #[test]
    fn toro3_strong_shock_post_shock_density_matches_published() {
        let p = toro(3);
        let star = p.star();
        assert_eq!(format!("{:.3}", star.rho_r), "5.999", "ρ*_R = {}", star.rho_r);
        // ... and it sits just under the analytic strong-shock ceiling.
        let ceiling = (p.gamma + 1.0) / (p.gamma - 1.0);
        assert!(star.rho_r < ceiling, "{} !< {}", star.rho_r, ceiling);
    }

    /// **Primary-source pin, Test 4.** `p* = 1691.6`, and the density reaches
    /// `31.04` between the contact and the right shock (both printed in the
    /// suite's provenance note from Toro's table).
    #[test]
    fn toro4_two_shock_star_state_matches_published() {
        let p = toro(4);
        let star = p.star();
        assert_eq!(format!("{:.1}", star.p), "1691.6", "p* = {}", star.p);
        let (_, hi) = p.density_range(&star, p.t_out, 20_001);
        assert_eq!(format!("{:.2}", hi), "31.04", "max ρ = {}", hi);
    }

    /// The Newton iteration's accepted root really is a root of
    /// `f_L + f_R + Δu` (Toro §4.3), for every test in the suite, and the
    /// iteration count stays bounded — including on Test 2, whose initial guess
    /// is five orders of magnitude above the root.
    #[test]
    fn newton_root_is_a_root_on_every_test() {
        for t in [1usize, 2, 3, 4] {
            let star = toro(t).star();
            assert!(
                star.residual < 1e-14,
                "test {t}: residual {:e} is not a root",
                star.residual
            );
            assert!(star.iters < 60, "test {t}: {} Newton iterations", star.iters);
        }
    }

    /// `sample` must satisfy the **Rankine–Hugoniot** jump conditions across
    /// every shock in the exact solution. This is an independent check: the
    /// jump conditions are mass/momentum/energy conservation in the shock frame
    /// and share no expression with the sampler's branches.
    #[test]
    fn sampled_states_satisfy_rankine_hugoniot_across_every_shock() {
        let g = 1.4;
        for t in [1usize, 3, 4] {
            let prob = toro(t);
            let star = prob.star();
            for w in prob.waves(&star, prob.t_out) {
                let s = match w.kind {
                    WaveKind::LeftShock | WaveKind::RightShock => w.speed,
                    _ => continue,
                };
                // States either side, sampled away from the wave itself.
                let eps = 1e-7 * (1.0 + s.abs());
                let a = prob.sample(&star, s - eps);
                let b = prob.sample(&star, s + eps);
                // Shock-frame normal velocities.
                let (ua, ub) = (a.u - s, b.u - s);
                let mass = (a.rho * ua, b.rho * ub);
                let mom = (a.rho * ua * ua + a.p, b.rho * ub * ub + b.p);
                let e = |st: &State, un: f64| {
                    let h = g / (g - 1.0) * st.p / st.rho + 0.5 * un * un;
                    st.rho * un * h
                };
                let energy = (e(&a, ua), e(&b, ub));
                let rel = |x: (f64, f64)| {
                    (x.0 - x.1).abs() / x.0.abs().max(x.1.abs()).max(1e-300)
                };
                for (name, pair) in [("mass", mass), ("momentum", mom), ("energy", energy)] {
                    assert!(
                        rel(pair) < 1e-9,
                        "test {t} {:?}: {name} flux not conserved across the shock: \
                         {:e} vs {:e} (rel {:e})",
                        w.kind,
                        pair.0,
                        pair.1,
                        rel(pair)
                    );
                }
            }
        }
    }

    /// Inside a rarefaction fan the flow is **isentropic** and the matching
    /// Riemann invariant is constant. Both are properties of the exact
    /// solution, not of the sampler, so this pins `sample`'s new `u` and `p`
    /// outputs without reusing its arithmetic.
    #[test]
    fn rarefaction_fans_are_isentropic_with_constant_riemann_invariant() {
        let g = 1.4;
        // Test 1 has a left fan; test 2 has one on each side.
        for t in [1usize, 2] {
            let prob = toro(t);
            let star = prob.star();
            let waves = prob.waves(&star, prob.t_out);
            for w in &waves {
                // Across a LEFT rarefaction the constant invariant is
                // u + 2a/(γ−1); across a RIGHT one it is u − 2a/(γ−1).
                let (is_left, sign) = match w.kind {
                    WaveKind::LeftFanHead => (true, 1.0),
                    WaveKind::RightFanHead => (false, -1.0),
                    _ => continue,
                };
                let want = if is_left {
                    WaveKind::LeftFanTail
                } else {
                    WaveKind::RightFanTail
                };
                let tail = waves
                    .iter()
                    .find(|v| v.kind == want)
                    .expect("a fan head has a fan tail")
                    .speed;
                let (lo, hi) = (w.speed.min(tail), w.speed.max(tail));
                let mut entropy: Option<f64> = None;
                let mut invariant: Option<f64> = None;
                for k in 1..20 {
                    let s = lo + (hi - lo) * (k as f64) / 20.0;
                    let st = prob.sample(&star, s);
                    let a = (g * st.p / st.rho).sqrt();
                    // p/ρ^γ is constant in an isentropic fan.
                    let ent = st.p / st.rho.powf(g);
                    let inv = st.u + sign * 2.0 * a / (g - 1.0);
                    let check = |name: &str, val: f64, slot: &mut Option<f64>| match *slot {
                        None => *slot = Some(val),
                        Some(first) => {
                            let rel = (val - first).abs() / first.abs().max(1e-300);
                            assert!(
                                rel < 1e-10,
                                "test {t} {:?}: {name} varies through the fan: \
                                 {val:e} vs {first:e} (rel {rel:e})",
                                w.kind,
                            );
                        }
                    };
                    check("p/rho^gamma", ent, &mut entropy);
                    check("Riemann invariant", inv, &mut invariant);
                }
                // And the invariant equals the one carried by the undisturbed
                // data on that side — the relation that FIXES the fan, not just
                // a constancy check inside it.
                let data = if is_left {
                    (prob.left.u, (g * prob.left.p / prob.left.rho).sqrt())
                } else {
                    (prob.right.u, (g * prob.right.p / prob.right.rho).sqrt())
                };
                let want_inv = data.0 + sign * 2.0 * data.1 / (g - 1.0);
                let got_inv = invariant.expect("the fan was sampled");
                let rel = (got_inv - want_inv).abs() / want_inv.abs();
                assert!(
                    rel < 1e-12,
                    "test {t} {:?}: fan invariant {got_inv:e} does not match the \
                     data's {want_inv:e} (rel {rel:e})",
                    w.kind
                );
            }
        }
    }

    /// Across the contact, `u` and `p` are continuous and `ρ` is not — the
    /// defining property of the linearly degenerate field, and the one the
    /// L1 gate's smearing measures against.
    #[test]
    fn contact_is_a_pressure_and_velocity_equilibrium() {
        let prob = toro(1);
        let star = prob.star();
        let eps = 1e-9;
        let a = prob.sample(&star, star.u - eps);
        let b = prob.sample(&star, star.u + eps);
        assert!((a.p - b.p).abs() / a.p < 1e-12, "p jumps: {} vs {}", a.p, b.p);
        assert!((a.u - b.u).abs() / a.u.abs() < 1e-9, "u jumps: {} vs {}", a.u, b.u);
        // Sod's contact is a 1.605:1 density jump (ρ*_L = 0.42632,
        // ρ*_R = 0.26557); the point is that it jumps at all while p and u do
        // not, which is what the L1 gate's contact smearing measures.
        assert!(
            a.rho / b.rho > 1.5,
            "ρ does not jump across the contact: {} vs {}",
            a.rho,
            b.rho
        );
        assert_eq!(a.rho, star.rho_l);
        assert_eq!(b.rho, star.rho_r);
    }

    /// `density_at_speed` is exactly `sample(...).rho` — asserted so that a
    /// future optimisation of the hot path cannot silently fork the two.
    #[test]
    fn density_at_speed_is_exactly_the_sampled_density() {
        let prob = toro(4);
        let star = prob.star();
        for k in 0..2001 {
            let s = -30.0 + 60.0 * (k as f64) / 2000.0;
            assert_eq!(prob.density_at_speed(&star, s), prob.sample(&star, s).rho);
        }
    }

    /// Far outside every wave the sample is the undisturbed data, bit for bit.
    #[test]
    fn far_field_is_the_data() {
        for t in [1usize, 2, 3, 4] {
            let prob = toro(t);
            let star = prob.star();
            let l = prob.sample(&star, -1e6);
            let r = prob.sample(&star, 1e6);
            assert_eq!((l.rho, l.u, l.p), (prob.left.rho, prob.left.u, prob.left.p));
            assert_eq!((r.rho, r.u, r.p), (prob.right.rho, prob.right.u, prob.right.p));
        }
    }

    /// The vacuum guard (Toro eq. 4.40) fires rather than returning a bogus
    /// star state. A validation reference that silently samples a problem it
    /// cannot represent is worse than one that stops.
    #[test]
    #[should_panic(expected = "exact solution contains vacuum")]
    fn vacuum_problem_is_refused() {
        RiemannProblem {
            gamma: 1.4,
            left: State::new(1.0, -10.0, 0.4),
            right: State::new(1.0, 10.0, 0.4),
            x0: 0.5,
            t_out: 0.1,
            domain_lo: 0.0,
            domain_hi: 1.0,
        }
        .star();
    }

    /// The cell-average quadrature converges to the point sample where the
    /// solution is smooth, and brackets the jump where it is not.
    #[test]
    fn cell_average_is_consistent_with_the_point_sample() {
        let prob = toro(1);
        let star = prob.star();
        // A cell in the smooth star region, left of the contact.
        let xc = prob.x0 + 0.5 * (star.u - 0.0) * prob.t_out;
        let dx = 1e-4;
        let avg = prob.density_cell_average(&star, xc - 0.5 * dx, xc + 0.5 * dx, prob.t_out, 64);
        let pt = prob.density_at(&star, xc, prob.t_out);
        assert!((avg - pt).abs() / pt < 1e-10, "{avg} vs {pt}");
        // A cell straddling the contact: the average must lie strictly between
        // the two one-sided densities.
        let xk = prob.x0 + star.u * prob.t_out;
        let avg = prob.density_cell_average(&star, xk - 0.5 * dx, xk + 0.5 * dx, prob.t_out, 64);
        assert!(
            avg > star.rho_r && avg < star.rho_l,
            "{} not between {} and {}",
            avg,
            star.rho_r,
            star.rho_l
        );
    }
}
