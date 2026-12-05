//! Exact Riemann solver for the 1-D ideal-gas Euler equations.
//!
//! # Provenance
//!
//! The core of this module is **not new code**. It is the self-contained exact
//! solver already in `crates/cfd_solver/tests/sod_exact_convergence.rs`
//! (functions `f_and_df`, `star_state`, `exact_density`), *generalised* from
//! Sod's hard-coded module constants to an explicit left/right state pair so
//! the same reference serves every Riemann test. The algorithm — a Newton solve
//! for the star-region pressure followed by self-similar sampling — is Toro,
//! *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed. (2009),
//! Ch. 4: eqs. 4.6-4.7 for the pressure functions `f_K(p)`, §4.3 for the Newton
//! iteration on `f_L(p) + f_R(p) + (u_R - u_L) = 0`, and §4.5 for the sampling
//! routine. Nothing was re-derived; the branch structure and every exponent are
//! line-for-line the same as the test's.
//!
//! It lived for one release in `examples/bench_riemann_suite/exact.rs` and was
//! promoted here unchanged in its arithmetic, because an exact Riemann solution
//! is a property of the Euler equations, not of one benchmark: it is the natural
//! reference for `bench_riemann_suite`, for `sod_shock_tube`, for
//! `bench_blast_waves`' individual Riemann fans, and for any future flux the
//! `RiemannFlux` trait gains. It is a **reference**, never a flux: nothing in
//! the solver path calls it.
//!
//! Things added on top of the sampler, none of which touch its arithmetic:
//!
//! * [`RiemannProblem`] — the state pair, γ, x0, domain and output time, so the
//!   solver is a function of its data rather than of module constants.
//! * [`RiemannProblem::pressure_positivity_margin`] — Toro eq. 4.40, the
//!   condition `(2 a_L + 2 a_R)/(γ-1) > u_R - u_L` under which a *vacuum does
//!   not* form.
//! * [`RiemannProblem::waves`] — the analytic wave speeds and positions.
//! * [`RiemannProblem::features`] and [`SmearModel`] — the exact solution
//!   decomposed into the three feature classes a Godunov-type scheme smears
//!   differently (contact, shock, rarefaction fan), each with the analytic
//!   amplitude and smear width that bound its L1 contribution. This is the
//!   machinery `bench_riemann_suite`'s per-test L1 band is built from; see that
//!   example's `config.toml` for the band itself.
//! * [`RiemannProblem::star_windows`] — the sub-intervals of the domain on which
//!   the exact solution is *constant* (the two star states), trimmed by the
//!   analytic smear width of the waves that bound them, so a scheme's plateau
//!   values can be compared against `p*`, `u*` and `rho*` directly.
//!
//! The reference is INDEPENDENT of the code under test in exactly the sense the
//! original test claims: it shares no flux, EOS-evaluation, reconstruction or
//! time-integration path with the solver.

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

/// The three ways a Godunov-type scheme fails to resolve a feature of the exact
/// solution, which smear at *different rates* and so have to be bounded
/// separately rather than lumped into one constant.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FeatureKind {
    /// The contact discontinuity: linearly degenerate, purely advected, and so
    /// smeared **diffusively** by the scheme's numerical viscosity — its width
    /// grows like `sqrt(nu t)`, i.e. like `sqrt(dx)`.
    Contact,
    /// A shock: nonlinearly compressive, so self-steepening defeats numerical
    /// diffusion and the captured profile stays a **fixed number of cells**
    /// wide however fine the mesh.
    Shock,
    /// A rarefaction fan: smooth in its interior, but its head is a *kink* (a
    /// derivative discontinuity), and the diffusion of that kink is carried
    /// through the whole fan by the self-similar expansion. The distortion's
    /// amplitude is the density slope at the head times the diffusion length,
    /// and it occupies the fan's own width.
    RarefactionFan,
}

/// One feature of the exact solution, with the analytic quantities that bound
/// the L1 error a first-order scheme makes on it.
#[derive(Clone, Copy, Debug)]
pub struct Feature {
    pub kind: FeatureKind,
    /// Stable name, so a band table can be read per feature.
    pub label: &'static str,
    /// Self-similar speed: the contact or shock speed, or the fan **head**
    /// speed (the fastest characteristic of the fan, which is where the kink
    /// is and which sets the diffusion length).
    pub speed: f64,
    /// Position at the time the feature was asked for.
    pub x: f64,
    /// Density jump across a contact or a shock. Zero for a fan.
    pub jump: f64,
    /// `|d rho / dx|` at the fan head. Zero for a contact or a shock.
    pub edge_slope: f64,
    /// Width of the fan, head to tail. Zero for a contact or a shock.
    pub width: f64,
}

/// How wide a first-order Godunov scheme smears each feature class.
///
/// `cfl` is the Courant number the run is driven at and `shock_cells` the
/// number of cells a captured shock occupies. Both are declared by the caller
/// (for `bench_riemann_suite`, in its `config.toml`), never measured here.
#[derive(Clone, Copy, Debug)]
pub struct SmearModel {
    pub cfl: f64,
    pub shock_cells: f64,
}

impl SmearModel {
    /// Diffusion length of a first-order upwind scheme after time `t`.
    ///
    /// A first-order upwind/Godunov discretisation of linear advection at speed
    /// `s` and Courant number `sigma = cfl * |s| / s_max` has the numerical
    /// viscosity
    ///
    /// ```text
    ///     nu = 0.5 * |s| * dx * (1 - sigma)
    /// ```
    ///
    /// (the classical modified-equation result). A step initial condition
    /// diffused by `nu` for time `t` becomes an error-function profile whose
    /// **exact** L1 deviation from the step is `jump * 2 sqrt(nu t / pi)`, so
    /// that is the width returned: no constant is fitted, it is the integral
    /// `2 \int_0^\infty (1/2) erfc(z) dz = 1/sqrt(pi)` written out.
    ///
    /// `s_max` is the global maximum wave speed, which is what the CFL
    /// condition sizes `dt` from, so a slow feature on a mesh whose `dt` is set
    /// by a fast one has `sigma << cfl` and is smeared *more*.
    pub fn diffusive_length(&self, speed: f64, s_max: f64, dx: f64, t: f64) -> f64 {
        if speed == 0.0 || s_max <= 0.0 {
            // A stationary feature is not advected across cell faces at all, so
            // upwinding adds no viscosity to it. (HLLC resolves a stationary
            // contact exactly, which is the same statement.)
            return 0.0;
        }
        let sigma = self.cfl * speed.abs() / s_max;
        let nu = 0.5 * speed.abs() * dx * (1.0 - sigma).max(0.0);
        2.0 * (nu * t / std::f64::consts::PI).sqrt()
    }

    /// Smear width for one feature: diffusive for a contact or a fan head,
    /// `shock_cells * dx` for a shock.
    pub fn length(&self, f: &Feature, s_max: f64, dx: f64, t: f64) -> f64 {
        match f.kind {
            FeatureKind::Shock => self.shock_cells * dx,
            FeatureKind::Contact | FeatureKind::RarefactionFan => {
                self.diffusive_length(f.speed, s_max, dx, t)
            }
        }
    }

    /// The feature's own contribution to `integral |rho - rho_exact| dx`:
    /// **amplitude times smear width**, with the amplitude taken from the exact
    /// solution and the width from the model above.
    ///
    /// * contact — `|rho*_R - rho*_L| * l_diff`
    /// * shock   — `|drho| * shock_cells * dx`
    /// * fan     — `|drho/dx|_head * l_diff * W_fan`: the head kink is smeared
    ///   over `l_diff`, which displaces the density there by
    ///   `|drho/dx| * l_diff`, and the self-similar expansion carries that
    ///   displacement across the fan's width.
    pub fn l1_contribution(&self, f: &Feature, s_max: f64, dx: f64, t: f64) -> f64 {
        let l = self.length(f, s_max, dx, t);
        match f.kind {
            FeatureKind::Contact | FeatureKind::Shock => f.jump.abs() * l,
            FeatureKind::RarefactionFan => f.edge_slope * l * f.width,
        }
    }
}

/// A sub-interval on which the exact solution is **constant**: one of the two
/// star states, trimmed by the smear width of the waves bounding it.
#[derive(Clone, Debug)]
pub struct StarWindow {
    pub label: String,
    pub x_lo: f64,
    pub x_hi: f64,
    /// Exact density on this window (`rho*_L` or `rho*_R`).
    pub rho: f64,
    /// Exact pressure: `p*` on both windows.
    pub p: f64,
    /// Exact velocity: `u*` on both windows.
    pub u: f64,
    /// Untrimmed width of the star state this window sits in, for the record.
    pub full_width: f64,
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

    /// `max(|u| + a)` over the exact solution's four constant states (the two
    /// data states and the two star states) — the signal speed the CFL
    /// condition sizes `dt` from, and therefore the speed that turns a
    /// feature's own speed into its Courant number in [`SmearModel`].
    ///
    /// It is `|u| + a`, not the wave speeds: a shock can be slower than the
    /// acoustic signal in the state behind it, and it is the acoustic signal
    /// that limits the step. The four constant states bracket the fans, whose
    /// interior `|u| + a` is monotone between its ends, so the maximum over
    /// them is the maximum over the solution.
    pub fn max_signal_speed(&self, star: &Star) -> f64 {
        let g = self.gamma;
        let mut m: f64 = 0.0;
        for (rho, u, p) in [
            (self.left.rho, self.left.u, self.left.p),
            (self.right.rho, self.right.u, self.right.p),
            (star.rho_l, star.u, star.p),
            (star.rho_r, star.u, star.p),
        ] {
            m = m.max(u.abs() + (g * p / rho).sqrt());
        }
        m
    }

    /// The exact solution decomposed into the feature classes of
    /// [`FeatureKind`], left to right, at time `t`.
    ///
    /// A rarefaction fan is reported as ONE feature carrying its head speed,
    /// its head density slope and its width, rather than as its two edges,
    /// because the error a first-order scheme makes on a fan is the head kink's
    /// diffusion carried across the whole fan — one quantity, not two.
    ///
    /// The head slope is analytic. Inside a left fan,
    /// `rho(s) = rho_L (a/a_L)^(2/(gamma-1))` with
    /// `a = 2/(gamma+1) (a_L + (gamma-1)/2 (u_L - s))`, so at the head
    /// (`s = u_L - a_L`, where `a = a_L`)
    ///
    /// ```text
    ///     |d rho / d s| = 2 rho_L / ((gamma+1) a_L),
    /// ```
    ///
    /// and `|d rho / dx| = |d rho / d s| / t`. The right fan is the mirror.
    pub fn features(&self, star: &Star, t: f64) -> Vec<Feature> {
        let gamma = self.gamma;
        let a_l = self.sound_speed_left();
        let a_r = self.sound_speed_right();
        let (rl, ul, pl) = (self.left.rho, self.left.u, self.left.p);
        let (rr, ur, pr) = (self.right.rho, self.right.u, self.right.p);
        let at = |s: f64| self.x0 + s * t;
        let mut out: Vec<Feature> = Vec::new();

        if star.p > pl {
            let s = ul
                - a_l
                    * ((gamma + 1.0) / (2.0 * gamma) * star.p / pl
                        + (gamma - 1.0) / (2.0 * gamma))
                        .sqrt();
            out.push(Feature {
                kind: FeatureKind::Shock,
                label: "left_shock",
                speed: s,
                x: at(s),
                jump: star.rho_l - rl,
                edge_slope: 0.0,
                width: 0.0,
            });
        } else {
            let a_star = a_l * (star.p / pl).powf((gamma - 1.0) / (2.0 * gamma));
            let (sh, st) = (ul - a_l, star.u - a_star);
            out.push(Feature {
                kind: FeatureKind::RarefactionFan,
                label: "left_fan",
                speed: sh,
                x: at(sh),
                jump: 0.0,
                edge_slope: 2.0 * rl / ((gamma + 1.0) * a_l) / t,
                width: (st - sh).abs() * t,
            });
        }

        out.push(Feature {
            kind: FeatureKind::Contact,
            label: "contact",
            speed: star.u,
            x: at(star.u),
            jump: star.rho_r - star.rho_l,
            edge_slope: 0.0,
            width: 0.0,
        });

        if star.p > pr {
            let s = ur
                + a_r
                    * ((gamma + 1.0) / (2.0 * gamma) * star.p / pr
                        + (gamma - 1.0) / (2.0 * gamma))
                        .sqrt();
            out.push(Feature {
                kind: FeatureKind::Shock,
                label: "right_shock",
                speed: s,
                x: at(s),
                jump: rr - star.rho_r,
                edge_slope: 0.0,
                width: 0.0,
            });
        } else {
            let a_star = a_r * (star.p / pr).powf((gamma - 1.0) / (2.0 * gamma));
            let (st, sh) = (star.u + a_star, ur + a_r);
            out.push(Feature {
                kind: FeatureKind::RarefactionFan,
                label: "right_fan",
                speed: sh,
                x: at(sh),
                jump: 0.0,
                edge_slope: 2.0 * rr / ((gamma + 1.0) * a_r) / t,
                width: (sh - st).abs() * t,
            });
        }
        out
    }

    /// Bound on `integral |rho - rho_exact| dx` for a first-order Godunov
    /// scheme at time `t` on a mesh of `n` cells: the sum over features of
    /// amplitude times smear width (see [`SmearModel::l1_contribution`]).
    ///
    /// Returned per feature as well as summed, so a band table can show which
    /// feature a test's band is made of.
    pub fn first_order_l1_terms(
        &self,
        star: &Star,
        t: f64,
        n: usize,
        model: &SmearModel,
    ) -> Vec<(Feature, f64)> {
        let dx = (self.domain_hi - self.domain_lo) / n as f64;
        let s_max = self.max_signal_speed(star);
        self.features(star, t)
            .into_iter()
            .map(|f| {
                let c = model.l1_contribution(&f, s_max, dx, t);
                (f, c)
            })
            .collect()
    }

    /// The star-state windows: sub-intervals on which the exact solution is a
    /// *constant* state, with the bounding waves' smear widths trimmed off.
    ///
    /// Two windows in general (one each side of the contact). When the contact
    /// carries no density jump the two star densities are the same number and
    /// there is nothing to trim at the contact, so a single merged window is
    /// returned — which is what makes this gate usable on the symmetric
    /// double-rarefaction problem, whose whole plateau is one constant state
    /// only about ten cells wide at `n = 100`.
    ///
    /// `trim_cells` is an extra allowance, in cells, added to every analytic
    /// smear width before trimming; it covers the one cell of *placement* error
    /// a captured wave may have on top of its smear.
    ///
    /// A window may come back with `x_hi <= x_lo`, meaning the star state is
    /// narrower than its own smeared boundaries at this resolution. That is a
    /// fact about the mesh, not an error, and the caller must decide what to do
    /// with it rather than being handed a silently-empty average.
    pub fn star_windows(
        &self,
        star: &Star,
        t: f64,
        n: usize,
        model: &SmearModel,
        trim_cells: f64,
    ) -> Vec<StarWindow> {
        let dx = (self.domain_hi - self.domain_lo) / n as f64;
        let s_max = self.max_signal_speed(star);
        let feats = self.features(star, t);
        let find = |label: &str| feats.iter().find(|f| f.label == label).copied();

        // Inner edge of the left wave: the shock itself, or the fan TAIL.
        let (x_inner_l, smear_l) = match (find("left_shock"), find("left_fan")) {
            (Some(f), _) => (f.x, model.length(&f, s_max, dx, t)),
            (None, Some(f)) => {
                // Fan tail = head + width (the fan opens to the right of its head).
                let x_tail = f.x + f.width;
                (x_tail, model.diffusive_length(f.speed, s_max, dx, t))
            }
            _ => unreachable!("every Riemann problem has a left wave"),
        };
        let (x_inner_r, smear_r) = match (find("right_shock"), find("right_fan")) {
            (Some(f), _) => (f.x, model.length(&f, s_max, dx, t)),
            (None, Some(f)) => {
                let x_tail = f.x - f.width;
                (x_tail, model.diffusive_length(f.speed, s_max, dx, t))
            }
            _ => unreachable!("every Riemann problem has a right wave"),
        };
        let contact = find("contact").expect("every Riemann problem has a contact");
        let smear_c = model.length(&contact, s_max, dx, t);

        let lo = x_inner_l + smear_l + trim_cells * dx;
        let hi = x_inner_r - smear_r - trim_cells * dx;
        let full = (x_inner_r - x_inner_l).abs();

        let jump_scale = star.rho_l.abs().max(star.rho_r.abs()).max(f64::MIN_POSITIVE);
        if contact.jump.abs() <= 1e-12 * jump_scale {
            return vec![StarWindow {
                label: "star".to_string(),
                x_lo: lo,
                x_hi: hi,
                rho: star.rho_l,
                p: star.p,
                u: star.u,
                full_width: full,
            }];
        }
        vec![
            StarWindow {
                label: "star_left".to_string(),
                x_lo: lo,
                x_hi: contact.x - smear_c - trim_cells * dx,
                rho: star.rho_l,
                p: star.p,
                u: star.u,
                full_width: (contact.x - x_inner_l).abs(),
            },
            StarWindow {
                label: "star_right".to_string(),
                x_lo: contact.x + smear_c + trim_cells * dx,
                x_hi: hi,
                rho: star.rho_r,
                p: star.p,
                u: star.u,
                full_width: (x_inner_r - contact.x).abs(),
            },
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const G: f64 = 1.4;

    fn sod() -> RiemannProblem {
        RiemannProblem {
            gamma: G,
            left: State::new(1.0, 0.0, 1.0),
            right: State::new(0.125, 0.0, 0.1),
            x0: 0.5,
            t_out: 0.2,
            domain_lo: 0.0,
            domain_hi: 1.0,
        }
    }

    fn toro2_123() -> RiemannProblem {
        RiemannProblem {
            gamma: G,
            left: State::new(1.0, -2.0, 0.4),
            right: State::new(1.0, 2.0, 0.4),
            x0: 0.5,
            t_out: 0.15,
            domain_lo: 0.0,
            domain_hi: 1.0,
        }
    }

    /// The one piece of direct contact this crate has with Toro's own PRINTED
    /// numbers: `p* = 0.30313`, `u* = 0.92745` for Table 4.1 Test 1 and
    /// `p* = 0.00189` for Test 2, as quoted out of Toro Table 4.1/4.3 by
    /// `hpc-maths/samurai-euler`. The book itself could not be obtained — see
    /// `examples/bench_riemann_suite/README.md` for the full provenance note.
    #[test]
    fn reproduces_toro_published_star_states() {
        let s = sod().star();
        assert_eq!((s.p * 1e5).round() / 1e5, 0.30313, "p* = {}", s.p);
        assert_eq!((s.u * 1e5).round() / 1e5, 0.92745, "u* = {}", s.u);
        let s2 = toro2_123().star();
        assert_eq!((s2.p * 1e5).round() / 1e5, 0.00189, "p* = {}", s2.p);
        // Symmetric data, so the exact star velocity is zero and the two star
        // densities are the same number. The plateau gate relies on both.
        assert!(s2.u.abs() < 1e-14, "u* = {}", s2.u);
        assert_eq!(s2.rho_l, s2.rho_r);
    }

    /// The sampler and the star solve must agree: sampling just inside each
    /// side of the contact must return the star densities the Newton solve
    /// reported.
    #[test]
    fn sampler_agrees_with_star_densities() {
        for p in [sod(), toro2_123()] {
            let s = p.star();
            assert!((p.density_at_speed(&s, s.u - 1e-9) - s.rho_l).abs() <= 1e-9 * s.rho_l);
            assert!((p.density_at_speed(&s, s.u + 1e-9) - s.rho_r).abs() <= 1e-9 * s.rho_r);
        }
    }

    /// Sod's features are left fan, contact, right shock; the 123 problem's are
    /// left fan, a contact with *zero* density jump, right fan and no shock.
    /// The L1 band and the plateau gate both branch on exactly this.
    #[test]
    fn feature_decomposition_matches_the_wave_pattern() {
        let p = sod();
        let f = p.features(&p.star(), p.t_out);
        let kinds: Vec<_> = f.iter().map(|f| (f.label, f.kind)).collect();
        assert_eq!(
            kinds,
            vec![
                ("left_fan", FeatureKind::RarefactionFan),
                ("contact", FeatureKind::Contact),
                ("right_shock", FeatureKind::Shock),
            ]
        );
        let p2 = toro2_123();
        let f2 = p2.features(&p2.star(), p2.t_out);
        assert_eq!(
            f2.iter().map(|f| f.kind).collect::<Vec<_>>(),
            vec![
                FeatureKind::RarefactionFan,
                FeatureKind::Contact,
                FeatureKind::RarefactionFan
            ]
        );
        assert_eq!(f2[1].jump, 0.0, "the 123 contact carries no density jump");
        // Mirror symmetry of the data must show up in the two fans.
        assert!((f2[0].edge_slope - f2[2].edge_slope).abs() <= 1e-12 * f2[0].edge_slope);
        assert!((f2[0].width - f2[2].width).abs() <= 1e-12 * f2[0].width);
    }

    /// The fan-head slope is asserted against a finite difference of the
    /// sampler, so the closed form in `features` cannot drift from the sampler
    /// it is supposed to describe.
    #[test]
    fn fan_head_slope_matches_a_finite_difference_of_the_sampler() {
        for p in [sod(), toro2_123()] {
            let s = p.star();
            for f in p.features(&s, p.t_out) {
                if f.kind != FeatureKind::RarefactionFan {
                    continue;
                }
                // Step a little way INTO the fan from its head.
                let into = if f.speed < s.u { 1.0 } else { -1.0 };
                let h = 1e-6;
                let r0 = p.density_at_speed(&s, f.speed + into * h);
                let r1 = p.density_at_speed(&s, f.speed + into * 2.0 * h);
                let fd = ((r1 - r0) / h).abs() / p.t_out;
                assert!(
                    (fd - f.edge_slope).abs() <= 1e-4 * f.edge_slope,
                    "{}: closed form {} vs finite difference {}",
                    f.label,
                    f.edge_slope,
                    fd
                );
            }
        }
    }

    /// A merged window on the symmetric problem, two windows on Sod, and in
    /// both cases the exact solution really is constant across the window the
    /// method hands back. That constancy is the whole justification for
    /// averaging the numerical solution over it and comparing to `p*`/`rho*`.
    #[test]
    fn star_windows_are_constant_states() {
        let model = SmearModel {
            cfl: 0.4,
            shock_cells: 2.0,
        };
        for prob in [toro2_123(), sod()] {
            let star = prob.star();
            let wins = prob.star_windows(&star, prob.t_out, 100, &model, 1.0);
            let expected = if prob.left.rho == prob.right.rho { 1 } else { 2 };
            assert_eq!(wins.len(), expected, "{wins:?}");
            for win in &wins {
                assert!(win.x_hi > win.x_lo, "empty window {win:?}");
                for k in 0..=16 {
                    let x = win.x_lo + (win.x_hi - win.x_lo) * k as f64 / 16.0;
                    let r = prob.density_at(&star, x, prob.t_out);
                    assert!(
                        (r - win.rho).abs() <= 1e-12 * win.rho,
                        "{} not constant at x = {x}: {r} vs {}",
                        win.label,
                        win.rho
                    );
                }
            }
        }
    }

    /// Smear widths must behave the way the band's argument says: a shock's
    /// stays a fixed number of cells, a contact's shrinks like `sqrt(dx)`, and
    /// a stationary feature is not smeared by upwinding at all.
    #[test]
    fn smear_widths_scale_as_the_band_argument_claims() {
        let model = SmearModel {
            cfl: 0.4,
            shock_cells: 2.0,
        };
        let p = sod();
        let s = p.star();
        let f = p.features(&s, p.t_out);
        let s_max = p.max_signal_speed(&s);
        let shock = f.iter().find(|f| f.kind == FeatureKind::Shock).unwrap();
        let contact = f.iter().find(|f| f.kind == FeatureKind::Contact).unwrap();

        let (dx1, dx2) = (1.0 / 100.0, 1.0 / 400.0);
        let ls1 = model.length(shock, s_max, dx1, p.t_out);
        let ls2 = model.length(shock, s_max, dx2, p.t_out);
        assert!((ls1 / ls2 - 4.0).abs() < 1e-12, "shock smear must scale as dx");
        let lc1 = model.length(contact, s_max, dx1, p.t_out);
        let lc2 = model.length(contact, s_max, dx2, p.t_out);
        assert!(
            (lc1 / lc2 - 2.0).abs() < 1e-12,
            "contact smear must scale as sqrt(dx), got ratio {}",
            lc1 / lc2
        );
        assert_eq!(model.diffusive_length(0.0, s_max, dx1, p.t_out), 0.0);
    }

    /// Toro eq. 4.40: positive margin on every test in the suite, and the 123
    /// problem the closest to vacuum of them.
    #[test]
    fn vacuum_margin_is_positive_and_123_is_the_tightest() {
        let m_sod = sod().pressure_positivity_margin();
        let m_123 = toro2_123().pressure_positivity_margin();
        assert!(m_sod > 0.0 && m_123 > 0.0);
        assert!(m_123 < m_sod, "{m_123} vs {m_sod}");
    }
}
