//! VERIFICATION: the five selectable MUSCL slope limiters x {HLLC, Rusanov},
//! measured on eight 1-D Euler problems at four resolutions each.
//!
//! **Why.** Druguet, M.-C., Candler, G. V. and Nompelis, I., "Effects of Numerics
//! on Navier-Stokes Computations of Hypersonic Double-Cone Flows", *AIAA Journal*
//! **43**(3) (2005) 616-623, DOI 10.2514/1.6190, Table 2 (p. 622) measures the
//! separation length on the Mach-8 25/55-deg double cone for nine flux/limiter
//! pairs. Their HLLC + minmod row -- this repo's default MUSCL scheme -- reaches
//! L = 5.3807 cm only at 1024x512, where Roe + superbee is already at 5.5140 on
//! 512x256 and the converged value is 5.61-5.62. Their conclusion (sec. VI,
//! p. 622): "for this complex shock-dominated flow, the choice of the slope
//! limiter is at least as important as the choice of the flux evaluation method",
//! and "the best overall choice of slope limiter is the van Leer".
//!
//! dev_field_efvm has no axisymmetric formulation yet, so the double cone itself
//! is out of reach (see REVIEW_2026-12-05.md item 1). This benchmark instead
//! measures the *same* question -- how much accuracy the limiter choice costs --
//! on 1-D problems that do have exact or published references, so the limiter
//! family is characterised before anyone changes the default.
//!
//! Two modes:
//!
//!   bench_limiters <config.toml> --problem <key> [--out-dir DIR] [--max-secs S]
//!       Builds that problem's reference, runs the whole 5-limiter x 2-flux x
//!       4-resolution ladder, and writes DIR/<key>.toml. Problems are independent
//!       and are launched concurrently across both Macs by `sweep.py`.
//!
//!   bench_limiters <config.toml> --gate [--out-dir DIR]
//!       Reads every problem file in DIR, prints the L1/order tables and the
//!       limiter ranking, applies every band declared in the config, and exits
//!       non-zero if any band fails.
//!
//!   bench_limiters <config.toml> --list
//!       Prints the problem keys, one per line (what sweep.py iterates).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use cfd_boundary::{BoundaryRegistry, SlipWall, SupersonicOutflow};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter, SolverConfig,
    SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, StructuredMesh, UniformMesh, UniformMeshConfig,
};
use grass_app::prelude::*;
use toml::Value;

// ════════════════════════════════════════════════════════════════════════════
// Problem definitions
// ════════════════════════════════════════════════════════════════════════════
//
// Every constant below is quoted from the primary source named in its comment,
// not from the fleet's benchmarks.csv.

/// One side of a Riemann problem: (rho, u, p).
#[derive(Clone, Copy, Debug)]
struct Side {
    rho: f64,
    u: f64,
    p: f64,
}
const fn side(rho: f64, u: f64, p: f64) -> Side {
    Side { rho, u, p }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Bc {
    /// Zero-gradient on the x ends (`cfd_boundary::SupersonicOutflow`): the ghost
    /// copies the interior cell. Valid for every case here because no wave reaches
    /// an x end before `t_final` (asserted at run time by a quiescence check).
    Transmissive,
    /// Reflecting slip wall on the x ends (`cfd_boundary::SlipWall`).
    ReflectingWall,
}

#[derive(Clone, Copy)]
enum Init {
    /// Two constant states separated at `x0`.
    Riemann { x0: f64, l: Side, r: Side },
    /// Three constant states: `l` for x < x1, `m` between, `r` for x > x2.
    ThreeState { x1: f64, x2: f64, l: Side, m: Side, r: Side },
    /// Shu-Osher: a left shock state, and a sinusoidally perturbed density to the
    /// right.
    ShuOsher { x0: f64, l: Side, rho0: f64, amp: f64, wavenumber: f64, p_r: f64 },
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum RefKind {
    /// Exact self-similar Riemann solution, sampled and cell-averaged.
    Exact,
    /// Self-generated converged fine-grid solution (no closed form exists).
    Converged,
}

struct Problem {
    key: &'static str,
    title: &'static str,
    source: &'static str,
    gamma: f64,
    lo: f64,
    hi: f64,
    t_final: f64,
    bc: Bc,
    init: Init,
    reference: RefKind,
}

/// Toro, E. F., *Riemann Solvers and Numerical Methods for Fluid Dynamics*,
/// 3rd ed., Springer 2009, sec. 4.3.3 Table 4.1 ("Tests 1-5") with the output
/// times and diaphragm positions of sec. 6.4 Table 6.1. Test 1 is Sod's problem
/// with a non-zero left velocity; Test 2 is the "123 problem" (two strong
/// rarefactions, a near-vacuum centre); Test 3 is the left half of the
/// Woodward-Colella blast; Test 4 is a two-shock collision; Test 5 is Test 3
/// advected so that the contact is nearly stationary.
///
/// The repo's own `sod_*` problem (dimensional air, p = 1e5/1e4 Pa) is included
/// first so this ladder is directly comparable with the existing
/// `crates/cfd_solver/tests/sod_exact_convergence.rs` gate, which uses exactly
/// those states and gamma = 1.4.
const PROBLEMS: &[Problem] = &[
    Problem {
        key: "sod_air",
        title: "Sod shock tube (dimensional air, as already gated in this repo)",
        source: "Sod, J. Comput. Phys. 27 (1978) 1-31; states as in \
                 crates/cfd_solver/tests/sod_exact_convergence.rs",
        gamma: 1.4,
        lo: 0.0,
        hi: 1.0,
        t_final: 6.0e-4,
        bc: Bc::Transmissive,
        init: Init::Riemann {
            x0: 0.5,
            l: side(1.0, 0.0, 100_000.0),
            r: side(0.125, 0.0, 10_000.0),
        },
        reference: RefKind::Exact,
    },
    Problem {
        key: "toro1",
        title: "Toro Test 1 - modified Sod (left rarefaction, contact, right shock)",
        source: "Toro 3rd ed., Table 4.1 test 1; x0 = 0.3, t = 0.2",
        gamma: 1.4,
        lo: 0.0,
        hi: 1.0,
        t_final: 0.2,
        bc: Bc::Transmissive,
        init: Init::Riemann { x0: 0.3, l: side(1.0, 0.75, 1.0), r: side(0.125, 0.0, 0.1) },
        reference: RefKind::Exact,
    },
    Problem {
        key: "toro2",
        title: "Toro Test 2 - the 123 problem (two strong rarefactions, near-vacuum centre)",
        source: "Toro 3rd ed., Table 4.1 test 2; x0 = 0.5, t = 0.15",
        gamma: 1.4,
        lo: 0.0,
        hi: 1.0,
        t_final: 0.15,
        bc: Bc::Transmissive,
        init: Init::Riemann { x0: 0.5, l: side(1.0, -2.0, 0.4), r: side(1.0, 2.0, 0.4) },
        reference: RefKind::Exact,
    },
    Problem {
        key: "toro3",
        title: "Toro Test 3 - left half of the Woodward-Colella blast (strong shock)",
        source: "Toro 3rd ed., Table 4.1 test 3; x0 = 0.5, t = 0.012",
        gamma: 1.4,
        lo: 0.0,
        hi: 1.0,
        t_final: 0.012,
        bc: Bc::Transmissive,
        init: Init::Riemann { x0: 0.5, l: side(1.0, 0.0, 1000.0), r: side(1.0, 0.0, 0.01) },
        reference: RefKind::Exact,
    },
    Problem {
        key: "toro4",
        title: "Toro Test 4 - collision of two strong shocks",
        source: "Toro 3rd ed., Table 4.1 test 4; x0 = 0.4, t = 0.035",
        gamma: 1.4,
        lo: 0.0,
        hi: 1.0,
        t_final: 0.035,
        bc: Bc::Transmissive,
        init: Init::Riemann {
            x0: 0.4,
            l: side(5.99924, 19.5975, 460.894),
            r: side(5.99242, -6.19633, 46.0950),
        },
        reference: RefKind::Exact,
    },
    Problem {
        key: "toro5",
        title: "Toro Test 5 - Toro 3 advected so the contact is nearly stationary",
        source: "Toro 3rd ed., Table 4.1 test 5; x0 = 0.8, t = 0.012",
        gamma: 1.4,
        lo: 0.0,
        hi: 1.0,
        t_final: 0.012,
        bc: Bc::Transmissive,
        init: Init::Riemann {
            x0: 0.8,
            l: side(1.0, -19.59745, 1000.0),
            r: side(1.0, -19.59745, 0.01),
        },
        reference: RefKind::Exact,
    },
    Problem {
        key: "shu_osher",
        title: "Shu-Osher shock / entropy-wave interaction",
        source: "Shu & Osher, J. Comput. Phys. 83 (1989) 32-78, sec. 6 example 8: \
                 a Mach-3 shock at x = -4 running into rho = 1 + 0.2 sin(5x); \
                 domain [-5, 5], t = 1.8",
        gamma: 1.4,
        lo: -5.0,
        hi: 5.0,
        t_final: 1.8,
        bc: Bc::Transmissive,
        init: Init::ShuOsher {
            x0: -4.0,
            l: side(3.857143, 2.629369, 10.3333),
            rho0: 1.0,
            amp: 0.2,
            wavenumber: 5.0,
            p_r: 1.0,
        },
        // No closed form: the post-shock field contains an amplified entropy wave.
        reference: RefKind::Converged,
    },
    Problem {
        key: "woodward_colella",
        title: "Woodward-Colella two interacting blast waves",
        source: "Woodward & Colella, J. Comput. Phys. 54 (1984) 115-173, sec. IVa \
                 p. 125: gamma = 1.4, rho = 1, u = 0, p = 1000 / 0.01 / 100, \
                 reflecting walls at x = 0 and x = 1; reference time t = 0.038 \
                 (Fig. 2h, p. 129)",
        gamma: 1.4,
        lo: 0.0,
        hi: 1.0,
        t_final: 0.038,
        bc: Bc::ReflectingWall,
        init: Init::ThreeState {
            x1: 0.1,
            x2: 0.9,
            l: side(1.0, 0.0, 1000.0),
            m: side(1.0, 0.0, 0.01),
            r: side(1.0, 0.0, 100.0),
        },
        reference: RefKind::Converged,
    },
];

fn problem(key: &str) -> &'static Problem {
    PROBLEMS
        .iter()
        .find(|p| p.key == key)
        .unwrap_or_else(|| panic!("unknown problem `{key}`; known: {:?}", PROBLEMS.iter().map(|p| p.key).collect::<Vec<_>>()))
}

impl Problem {
    /// Primitive initial state at `x`.
    fn prim_at(&self, x: f64) -> Side {
        match self.init {
            Init::Riemann { x0, l, r } => {
                if x < x0 {
                    l
                } else {
                    r
                }
            }
            Init::ThreeState { x1, x2, l, m, r } => {
                if x < x1 {
                    l
                } else if x > x2 {
                    r
                } else {
                    m
                }
            }
            Init::ShuOsher { x0, l, rho0, amp, wavenumber, p_r } => {
                if x < x0 {
                    l
                } else {
                    side(rho0 + amp * (wavenumber * x).sin(), 0.0, p_r)
                }
            }
        }
    }
}

// ════════════════════════════════════════════════════════════════════════════
// Exact Riemann solver (independent of the code under test)
// ════════════════════════════════════════════════════════════════════════════
//
// Toro 3rd ed., chapter 4: a monotone scalar root solve for the star pressure
// followed by self-similar sampling. It shares no flux, EOS-evaluation or
// time-integration path with cfd_solver, so it is an independent reference. The
// root solve is bisection-then-Newton rather than Newton-from-a-guess: f(p) is
// strictly increasing, so bisection cannot fail, which matters for Toro test 2
// where p* = 0.0019 against data pressures of 0.4 and Newton from the arithmetic
// mean overshoots into p < 0.

struct Exact {
    gamma: f64,
    l: Side,
    r: Side,
    a_l: f64,
    a_r: f64,
    p_star: f64,
    u_star: f64,
}

/// `f_K(p)` and `f_K'(p)` for one side (Toro eqs. 4.6-4.7).
fn f_and_df(p: f64, k: Side, a_k: f64, gamma: f64) -> (f64, f64) {
    if p > k.p {
        let a_cap = 2.0 / ((gamma + 1.0) * k.rho);
        let b_cap = (gamma - 1.0) / (gamma + 1.0) * k.p;
        let sq = (a_cap / (b_cap + p)).sqrt();
        (( p - k.p) * sq, sq * (1.0 - 0.5 * (p - k.p) / (b_cap + p)))
    } else {
        let f = 2.0 * a_k / (gamma - 1.0) * ((p / k.p).powf((gamma - 1.0) / (2.0 * gamma)) - 1.0);
        let df = 1.0 / (k.rho * a_k) * (p / k.p).powf(-(gamma + 1.0) / (2.0 * gamma));
        (f, df)
    }
}

impl Exact {
    fn new(gamma: f64, l: Side, r: Side) -> Self {
        let a_l = (gamma * l.p / l.rho).sqrt();
        let a_r = (gamma * r.p / r.rho).sqrt();
        // Vacuum check (Toro eq. 4.40): the data must not generate vacuum, or the
        // self-similar solution has a different structure and the root solve has
        // no solution. Every problem in PROBLEMS satisfies this; assert it rather
        // than silently returning a wrong reference.
        let du_crit = 2.0 * (a_l + a_r) / (gamma - 1.0);
        assert!(
            r.u - l.u < du_crit,
            "the Riemann data generates vacuum (u_R - u_L = {} >= {du_crit}); the \
             exact solver below does not cover that structure",
            r.u - l.u
        );
        let f = |p: f64| {
            f_and_df(p, l, a_l, gamma).0 + f_and_df(p, r, a_r, gamma).0 + (r.u - l.u)
        };
        // Bracket: f is strictly increasing, f(0+) < 0 for non-vacuum data.
        let mut plo = 1e-14 * l.p.max(r.p);
        let mut phi_ = l.p.max(r.p);
        while f(phi_) < 0.0 {
            phi_ *= 4.0;
            assert!(phi_.is_finite(), "could not bracket p* from above");
        }
        while f(plo) > 0.0 {
            plo *= 0.25;
            assert!(plo > 0.0, "could not bracket p* from below");
        }
        for _ in 0..200 {
            let pm = 0.5 * (plo + phi_);
            if f(pm) > 0.0 {
                phi_ = pm;
            } else {
                plo = pm;
            }
            if (phi_ - plo) <= 1e-15 * (phi_ + plo) {
                break;
            }
        }
        // Newton polish from the bracket midpoint (quadratic, so 10 is plenty).
        let mut p = 0.5 * (plo + phi_);
        for _ in 0..20 {
            let (fl, dfl) = f_and_df(p, l, a_l, gamma);
            let (fr, dfr) = f_and_df(p, r, a_r, gamma);
            let step = (fl + fr + (r.u - l.u)) / (dfl + dfr);
            let pn = (p - step).max(1e-16 * l.p.max(r.p));
            if (pn - p).abs() <= 1e-15 * (pn + p) {
                p = pn;
                break;
            }
            p = pn;
        }
        let (fl, _) = f_and_df(p, l, a_l, gamma);
        let (fr, _) = f_and_df(p, r, a_r, gamma);
        let u_star = 0.5 * (l.u + r.u) + 0.5 * (fr - fl);
        Exact { gamma, l, r, a_l, a_r, p_star: p, u_star }
    }

    /// Sample the self-similar solution at `s = (x - x0)/t` (Toro sec. 4.5).
    fn sample(&self, s: f64) -> Side {
        let (g, ps, us) = (self.gamma, self.p_star, self.u_star);
        let g1 = (g - 1.0) / (g + 1.0);
        if s <= us {
            // Left of the contact.
            if ps > self.l.p {
                // Left shock.
                let sl = self.l.u - self.a_l * (((g + 1.0) / (2.0 * g)) * ps / self.l.p + (g - 1.0) / (2.0 * g)).sqrt();
                if s <= sl {
                    self.l
                } else {
                    let rho = self.l.rho * (ps / self.l.p + g1) / (g1 * ps / self.l.p + 1.0);
                    side(rho, us, ps)
                }
            } else {
                // Left rarefaction fan.
                let a_star = self.a_l * (ps / self.l.p).powf((g - 1.0) / (2.0 * g));
                let s_head = self.l.u - self.a_l;
                let s_tail = us - a_star;
                if s <= s_head {
                    self.l
                } else if s >= s_tail {
                    side(self.l.rho * (ps / self.l.p).powf(1.0 / g), us, ps)
                } else {
                    let c = 2.0 / (g + 1.0) + g1 / self.a_l * (self.l.u - s);
                    let rho = self.l.rho * c.powf(2.0 / (g - 1.0));
                    let u = 2.0 / (g + 1.0) * (self.a_l + 0.5 * (g - 1.0) * self.l.u + s);
                    let p = self.l.p * c.powf(2.0 * g / (g - 1.0));
                    side(rho, u, p)
                }
            }
        } else {
            // Right of the contact.
            if ps > self.r.p {
                let sr = self.r.u + self.a_r * (((g + 1.0) / (2.0 * g)) * ps / self.r.p + (g - 1.0) / (2.0 * g)).sqrt();
                if s >= sr {
                    self.r
                } else {
                    let rho = self.r.rho * (ps / self.r.p + g1) / (g1 * ps / self.r.p + 1.0);
                    side(rho, us, ps)
                }
            } else {
                let a_star = self.a_r * (ps / self.r.p).powf((g - 1.0) / (2.0 * g));
                let s_head = self.r.u + self.a_r;
                let s_tail = us + a_star;
                if s >= s_head {
                    self.r
                } else if s <= s_tail {
                    side(self.r.rho * (ps / self.r.p).powf(1.0 / g), us, ps)
                } else {
                    let c = 2.0 / (g + 1.0) - g1 / self.a_r * (self.r.u - s);
                    let rho = self.r.rho * c.powf(2.0 / (g - 1.0));
                    let u = 2.0 / (g + 1.0) * (-self.a_r + 0.5 * (g - 1.0) * self.r.u + s);
                    let p = self.r.p * c.powf(2.0 * g / (g - 1.0));
                    side(rho, u, p)
                }
            }
        }
    }
}

/// Exact cell-averaged density on `n` uniform cells of `[lo, hi]`, by `nq`-point
/// midpoint quadrature per cell. Averaging rather than point-sampling matters:
/// a point sample carries its own O(dx^2) quadrature error, which would floor the
/// measured L1 of the sharpest limiters.
fn exact_cell_means(p: &Problem, n: usize) -> Vec<f64> {
    let (x0, l, r) = match p.init {
        Init::Riemann { x0, l, r } => (x0, l, r),
        _ => panic!("{} has no exact solution", p.key),
    };
    let ex = Exact::new(p.gamma, l, r);
    let dx = (p.hi - p.lo) / n as f64;
    let nq = 64usize;
    (0..n)
        .map(|i| {
            let xl = p.lo + i as f64 * dx;
            let mut s = 0.0;
            for q in 0..nq {
                let x = xl + (q as f64 + 0.5) * dx / nq as f64;
                s += ex.sample((x - x0) / p.t_final).rho;
            }
            s / nq as f64
        })
        .collect()
}

// ════════════════════════════════════════════════════════════════════════════
// One run
// ════════════════════════════════════════════════════════════════════════════

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Flux {
    Hllc,
    Rusanov,
}
impl Flux {
    fn key(self) -> &'static str {
        match self {
            Flux::Hllc => "hllc",
            Flux::Rusanov => "rusanov",
        }
    }
    const ALL: [Flux; 2] = [Flux::Hllc, Flux::Rusanov];
}

struct RunOut {
    rho: Vec<f64>,
    steps: u64,
    t_final: f64,
    min_rho: f64,
    min_p: f64,
    nonfinite: bool,
    wall_s: f64,
    /// Largest relative drift of the two outermost cells from their initial
    /// value. For a transmissive case this is how far the numerical solution has
    /// moved at the open ends -- a diagnostic for the Exact problems (where wave
    /// arrival is checked analytically instead) and a gated band for Shu-Osher.
    /// NaN for a reflecting-wall case, where the ends are meant to move.
    end_cell_drift: f64,
}

fn run_case(p: &Problem, flux: Flux, limiter: SlopeLimiter, n: usize, cfl: f64, max_secs: f64) -> RunOut {
    let gas = IdealGas { gamma: p.gamma, r_gas: 1.0 };
    let dx = (p.hi - p.lo) / n as f64;
    let prob: &'static Problem = problem(p.key);
    let init = move |x: field_core::Vec3| {
        let s = prob.prim_at(x[0]);
        let ke = 0.5 * s.rho * s.u * s.u;
        ConsVar::new(s.rho, s.rho * s.u, 0.0, 0.0, s.p / (prob.gamma - 1.0) + ke)
    };

    let mesh_cfg = UniformMeshConfig {
        nx: n,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [p.lo, 0.0, 0.0],
        bounds_hi: [p.hi, dx, dx],
        y_edges: None,
        z_edges: None,
    };
    // Transverse sides are always slip walls: the state is y/z-uniform so nothing
    // crosses them, and the 1-D problem is unaffected.
    let bcs = match p.bc {
        Bc::Transmissive => BoundaryRegistry::default()
            .with_axis(0, SupersonicOutflow)
            .with_axis(1, SlipWall)
            .with_axis(2, SlipWall),
        Bc::ReflectingWall => BoundaryRegistry::default()
            .with_axis(0, SlipWall)
            .with_axis(1, SlipWall)
            .with_axis(2, SlipWall),
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(bcs));
    let muscl = match flux {
        Flux::Hllc => MusclPlugin::<UniformMesh>::hllc(),
        Flux::Rusanov => MusclPlugin::<UniformMesh>::rusanov(),
    };
    app.add_plugins(muscl.with_limiter(limiter)).add_plugins(IntegratorPlugin::rk3());
    // No `muscl` flag here: main deleted that field (it was written at 44 call
    // sites and read nowhere, so it never selected anything). Second-order
    // reconstruction is selected by registering `MusclPlugin` above, which is
    // what this benchmark has always relied on -- dropping the field changes no
    // number, which the reproduction run in the README records.
    app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl,
        fixed_dt: None,
        viscous: false,
    }));
    app.add_resource(gas);
    app.add_resource(EosResource(Arc::new(gas)));
    app.prepare();

    let (mut min_rho, mut min_p) = (f64::INFINITY, f64::INFINITY);
    let mut nonfinite = false;
    let t_start = std::time::Instant::now();

    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= p.t_final - 1e-15 {
            break;
        }
        if t_start.elapsed().as_secs_f64() > max_secs {
            break;
        }
        // 1-D CFL from the current state, clamped so the final step lands exactly
        // on t_final (so every resolution is compared at the same instant).
        let dt_cfl = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let [ni, _, _] = mesh.dims();
            let mut lambda = 0.0f64;
            for i in 0..ni {
                let uc = &state.u[mesh.idx(i, 0, 0)];
                if !(uc.rho > 0.0) {
                    continue;
                }
                let a = gas.sound_speed(uc);
                if !a.is_finite() {
                    continue;
                }
                lambda = lambda.max((uc.velocity()[0].abs() + a) / dx);
            }
            if lambda > 0.0 {
                cfl / lambda
            } else {
                p.t_final - t
            }
        };
        let dt = dt_cfl.min(p.t_final - t);
        app.add_resource(SolverConfig { cfl, fixed_dt: Some(dt), viscous: false });
        for _ in 0..3 {
            app.run();
        }
        // Positivity / finiteness tripwire after every completed step.
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let [ni, _, _] = mesh.dims();
            for i in 0..ni {
                let uc = &state.u[mesh.idx(i, 0, 0)];
                let pr = gas.pressure(uc);
                min_rho = min_rho.min(uc.rho);
                min_p = min_p.min(pr);
                if !uc.rho.is_finite() || !pr.is_finite() {
                    nonfinite = true;
                }
            }
        }
        if nonfinite {
            break;
        }
    }
    let wall_s = t_start.elapsed().as_secs_f64();

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let ss = app.get_resource_ref::<SolverState>().unwrap();
    let [ni, _, _] = mesh.dims();
    let rho: Vec<f64> = (0..ni).map(|i| state.u[mesh.idx(i, 0, 0)].rho).collect();

    // Drift of the outermost cell at each open end, relative to the domain's
    // density scale. For the transmissive cases this says how far the open ends
    // have moved away from the state the zero-gradient ghost assumes. It is a
    // *measurement*, not a wave-arrival test: a MUSCL scheme diffuses a
    // rarefaction head a couple of cells ahead of its analytic position, so an
    // exact-zero threshold on it would flag the coarse grids of a problem whose
    // waves demonstrably never arrive. Wave arrival for the Exact problems is
    // checked analytically in `run_problem` instead, which is resolution-free.
    let end_cell_drift = if p.bc == Bc::Transmissive && ni >= 2 {
        let scale = rho.iter().cloned().fold(0.0f64, f64::max).max(1e-300);
        let r0 = p.prim_at(p.lo + 0.5 * dx).rho;
        let r1 = p.prim_at(p.hi - 0.5 * dx).rho;
        ((rho[0] - r0).abs() / scale).max((rho[ni - 1] - r1).abs() / scale)
    } else {
        f64::NAN
    };

    RunOut {
        rho,
        steps: ss.step,
        t_final: ss.time,
        min_rho,
        min_p,
        nonfinite,
        wall_s,
        end_cell_drift,
    }
}

/// Conservatively restrict a fine density field of length `nf` onto `nc` cells.
/// `nf` must be an integer multiple of `nc`, so this is an exact cell-average and
/// introduces no interpolation error of its own.
fn restrict(fine: &[f64], nc: usize) -> Vec<f64> {
    let nf = fine.len();
    assert_eq!(nf % nc, 0, "fine grid {nf} is not a multiple of coarse grid {nc}");
    let k = nf / nc;
    (0..nc).map(|i| fine[i * k..(i + 1) * k].iter().sum::<f64>() / k as f64).collect()
}

/// L1 norm of the density difference, normalised by the domain length so the
/// number is an error *density* and comparable across problems with different
/// domain sizes: `(1/L) * sum |a_i - b_i| * dx` = mean absolute difference.
fn l1(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum::<f64>() / a.len() as f64
}

// ════════════════════════════════════════════════════════════════════════════
// Config
// ════════════════════════════════════════════════════════════════════════════

struct Config {
    root: Value,
}
impl Config {
    fn load(path: &Path) -> Self {
        let t = std::fs::read_to_string(path)
            .unwrap_or_else(|e| panic!("cannot read config {}: {e}", path.display()));
        Config { root: t.parse::<Value>().expect("config.toml is not valid TOML") }
    }
    fn at(&self, dotted: &str) -> &Value {
        let mut v = &self.root;
        for part in dotted.split('.') {
            v = v.get(part).unwrap_or_else(|| panic!("config key `{dotted}` is missing (at `{part}`)"));
        }
        v
    }
    fn f(&self, d: &str) -> f64 {
        let v = self.at(d);
        v.as_float().or_else(|| v.as_integer().map(|i| i as f64)).unwrap_or_else(|| panic!("`{d}` is not a number"))
    }
    fn i(&self, d: &str) -> usize {
        self.at(d).as_integer().unwrap_or_else(|| panic!("`{d}` is not an integer")) as usize
    }
    fn ints(&self, d: &str) -> Vec<usize> {
        self.at(d).as_array().unwrap_or_else(|| panic!("`{d}` is not an array")).iter()
            .map(|v| v.as_integer().expect("not an integer") as usize).collect()
    }
}

// ════════════════════════════════════════════════════════════════════════════
// Problem driver
// ════════════════════════════════════════════════════════════════════════════

fn run_problem(cfg: &Config, key: &str, out_dir: &Path, max_secs: f64) {
    let p = problem(key);
    let cfl = cfg.f("run.cfl");
    let ns = cfg.ints("run.resolutions");
    let n_ref = cfg.i("run.reference_n");
    let n_ref_coarse = cfg.i("run.reference_n_coarse");
    let ref_pref: Vec<SlopeLimiter> = cfg
        .at("run.reference_limiter_preference")
        .as_array()
        .expect("run.reference_limiter_preference is not an array")
        .iter()
        .map(|v| {
            SlopeLimiter::from_key(v.as_str().expect("not a string"))
                .expect("not a known limiter key")
        })
        .collect();
    for &n in &ns {
        assert_eq!(n_ref % n, 0, "reference_n {n_ref} is not a multiple of resolution {n}");
        assert_eq!(n_ref_coarse % n, 0, "reference_n_coarse is not a multiple of {n}");
    }

    let host = std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| {
        std::process::Command::new("hostname")
            .output()
            .ok()
            .and_then(|o| String::from_utf8(o.stdout).ok())
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| "unknown".into())
    });
    let arch = std::env::consts::ARCH;

    let mut out = String::new();
    let _ = writeln!(out, "# Generated by bench_limiters --problem {key}. Do not edit by hand.");
    let _ = writeln!(out, "problem = \"{key}\"");
    let _ = writeln!(out, "title = {}", toml_str(p.title));
    let _ = writeln!(out, "source = {}", toml_str(p.source));
    let _ = writeln!(out, "gamma = {}", p.gamma);
    let _ = writeln!(out, "domain = [{}, {}]", p.lo, p.hi);
    let _ = writeln!(out, "t_final = {:.17e}", p.t_final);
    let _ = writeln!(out, "bc = \"{}\"", match p.bc { Bc::Transmissive => "transmissive", Bc::ReflectingWall => "reflecting_wall" });
    let _ = writeln!(out, "reference_kind = \"{}\"", match p.reference { RefKind::Exact => "exact", RefKind::Converged => "converged" });
    let _ = writeln!(out, "cfl = {cfl}");
    let _ = writeln!(out, "resolutions = {ns:?}");
    let _ = writeln!(out, "host = {}", toml_str(&host));
    let _ = writeln!(out, "arch = {}", toml_str(arch));
    let _ = writeln!(out, "max_secs = {max_secs}");

    // ── Reference, restricted onto every ladder grid ────────────────────────
    let mut refs: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    match p.reference {
        RefKind::Exact => {
            let ex = Exact::new(
                p.gamma,
                match p.init { Init::Riemann { l, .. } => l, _ => unreachable!() },
                match p.init { Init::Riemann { r, .. } => r, _ => unreachable!() },
            );
            let _ = writeln!(out, "exact_p_star = {:.17e}", ex.p_star);
            let _ = writeln!(out, "exact_u_star = {:.17e}", ex.u_star);
            let _ = writeln!(out, "reference_self_error = 0.0");
            // The infinite-domain exact solution is only the right reference if no
            // wave has arrived at either open end by t_final. That is a property of
            // the problem, independent of the grid, so assert it analytically here
            // rather than sniffing the numerical end cells (which a diffused
            // rarefaction head perturbs a couple of cells ahead of its analytic
            // position). A mis-specified t_final is a hard error, not a band.
            let x0e = match p.init { Init::Riemann { x0, .. } => x0, _ => unreachable!() };
            let (sl, sr) = ((p.lo - x0e) / p.t_final, (p.hi - x0e) / p.t_final);
            let (want_l, want_r) = (
                match p.init { Init::Riemann { l, .. } => l, _ => unreachable!() },
                match p.init { Init::Riemann { r, .. } => r, _ => unreachable!() },
            );
            for (s_end, want, which) in [(sl, want_l, "lo"), (sr, want_r, "hi")] {
                let got = ex.sample(s_end);
                assert!(
                    (got.rho - want.rho).abs() <= 1e-12 * want.rho
                        && (got.p - want.p).abs() <= 1e-12 * want.p,
                    "{}: by t_final = {} a wave has reached the {which} end \
                     (exact rho there = {}, initial = {}), so the infinite-domain \
                     exact solution is not a valid reference",
                    p.key, p.t_final, got.rho, want.rho
                );
            }
            let _ = writeln!(out, "exact_wave_at_open_end = false");
            for &n in &ns {
                refs.insert(n, exact_cell_means(p, n));
            }
        }
        RefKind::Converged => {
            // Pick the reference limiter by trying the preference list in order and
            // keeping the first that completes at N_ref. The list runs from least
            // to most dissipative, so the reference is as sharp as the solver can
            // actually produce on this problem. This is NOT cosmetic: the strong
            // blasts (Toro 3/5, Woodward-Colella) lose pressure positivity under
            // conserved-variable reconstruction with the looser limiters, so a
            // hard-coded choice would abort the whole problem. A limiter that
            // aborts does so within a few steps, so the failed attempts are cheap.
            // Which limiter was used is recorded in the output, and band B5 bounds
            // how much of the measured error the reference's own residual accounts
            // for.
            let mut chosen = None;
            for cand in &ref_pref {
                eprintln!("[{key}] trying reference limiter {} at N = {n_ref}", cand.key());
                let r = run_case(p, Flux::Hllc, *cand, n_ref, cfl, max_secs * 8.0);
                let reached = (r.t_final - p.t_final).abs() < 1e-12 * p.t_final.max(1.0);
                if !r.nonfinite && reached && r.min_rho > 0.0 && r.min_p > 0.0 {
                    eprintln!(
                        "[{key}]   accepted {}: {} steps, {:.1} s",
                        cand.key(), r.steps, r.wall_s
                    );
                    chosen = Some((*cand, r));
                    break;
                }
                eprintln!(
                    "[{key}]   rejected {} (nonfinite {}, reached_t_final {reached}, \
                     min_rho {:.3e}, min_p {:.3e})",
                    cand.key(), r.nonfinite, r.min_rho, r.min_p
                );
            }
            let (ref_limiter, fine) = chosen.unwrap_or_else(|| {
                panic!("{key}: no limiter in the preference list completed at N = {n_ref}")
            });
            eprintln!("[{key}] reference self-convergence run: N = {n_ref_coarse}");
            let fine2 = run_case(p, Flux::Hllc, ref_limiter, n_ref_coarse, cfl, max_secs * 8.0);
            assert!(!fine2.nonfinite, "{key}: the N = {n_ref_coarse} reference run went non-finite");
            let mut self_err = 0.0f64;
            for &n in &ns {
                let a = restrict(&fine.rho, n);
                let b = restrict(&fine2.rho, n);
                self_err = self_err.max(l1(&a, &b));
                refs.insert(n, a);
            }
            let _ = writeln!(out, "reference_self_error = {self_err:.10e}");
            let _ = writeln!(out, "reference_n = {n_ref}");
            let _ = writeln!(out, "reference_n_coarse = {n_ref_coarse}");
            let _ = writeln!(out, "reference_limiter = \"{}\"", ref_limiter.key());
            let _ = writeln!(out, "reference_wall_seconds = {:.3}", fine.wall_s);
            let _ = writeln!(out, "reference_steps = {}", fine.steps);
            let mut csv = String::from("x,rho\n");
            let dxf = (p.hi - p.lo) / n_ref as f64;
            for (i, r) in fine.rho.iter().enumerate() {
                let _ = writeln!(csv, "{:.10e},{:.10e}", p.lo + (i as f64 + 0.5) * dxf, r);
            }
            std::fs::create_dir_all(out_dir).unwrap();
            std::fs::write(out_dir.join(format!("{key}_reference.csv")), csv).unwrap();
        }
    }

    // ── The ladder ──────────────────────────────────────────────────────────
    let mut profiles: Vec<(String, usize, Vec<f64>)> = Vec::new();
    for flux in Flux::ALL {
        for lim in SlopeLimiter::ALL {
            let mut errs: Vec<f64> = Vec::new();
            for &n in &ns {
                let r = run_case(p, flux, lim, n, cfl, max_secs);
                let err = if r.nonfinite || r.rho.len() != n {
                    f64::NAN
                } else {
                    l1(&r.rho, refs.get(&n).unwrap())
                };
                let stem = format!("{}_{}_N{}", flux.key(), lim.key(), n);
                let _ = writeln!(out, "\n[case.{stem}]");
                let _ = writeln!(out, "flux = \"{}\"", flux.key());
                let _ = writeln!(out, "limiter = \"{}\"", lim.key());
                let _ = writeln!(out, "n = {n}");
                let _ = writeln!(out, "l1_rho = {}", fnum(err));
                let _ = writeln!(out, "steps = {}", r.steps);
                let _ = writeln!(out, "t_final = {:.17e}", r.t_final);
                let _ = writeln!(out, "reached_t_final = {}", (r.t_final - p.t_final).abs() < 1e-12 * p.t_final.max(1.0));
                let _ = writeln!(out, "min_rho = {}", fnum(r.min_rho));
                let _ = writeln!(out, "min_p = {}", fnum(r.min_p));
                let _ = writeln!(out, "nonfinite = {}", r.nonfinite);
                let _ = writeln!(out, "end_cell_drift = {}", fnum(r.end_cell_drift));
                let _ = writeln!(out, "wall_seconds = {:.3}", r.wall_s);
                eprintln!(
                    "[{key}] {:>8} {:>10} N={:<5} L1 = {:>11.4e}  min_rho {:>10.3e} min_p {:>10.3e} {:>7.2}s",
                    flux.key(), lim.key(), n, err, r.min_rho, r.min_p, r.wall_s
                );
                errs.push(err);
                if n == *ns.last().unwrap() {
                    profiles.push((format!("{}_{}", flux.key(), lim.key()), n, r.rho.clone()));
                }
            }
            // Observed orders, pairwise. Only meaningful for a 2x ladder.
            let ords: Vec<f64> = (1..errs.len())
                .map(|k| {
                    let ratio = ns[k] as f64 / ns[k - 1] as f64;
                    (errs[k - 1] / errs[k]).ln() / ratio.ln()
                })
                .collect();
            let _ = writeln!(out, "\n[order.{}_{}]", flux.key(), lim.key());
            let _ = writeln!(out, "flux = \"{}\"", flux.key());
            let _ = writeln!(out, "limiter = \"{}\"", lim.key());
            let _ = writeln!(
                out,
                "l1 = [{}]",
                errs.iter().map(|e| fnum(*e)).collect::<Vec<_>>().join(", ")
            );
            let _ = writeln!(
                out,
                "observed_order = [{}]",
                ords.iter().map(|o| fnum(*o)).collect::<Vec<_>>().join(", ")
            );
        }
    }

    std::fs::create_dir_all(out_dir).unwrap();
    std::fs::write(out_dir.join(format!("{key}.toml")), out).expect("cannot write problem file");

    // Finest-grid density profiles, for the plots.
    let nf = *ns.last().unwrap();
    let dx = (p.hi - p.lo) / nf as f64;
    let mut csv = String::from("x,scheme,rho\n");
    for (name, n, rho) in &profiles {
        for (i, r) in rho.iter().enumerate() {
            let _ = writeln!(csv, "{:.10e},{},{:.10e}", p.lo + (i as f64 + 0.5) * dx, name, r);
            let _ = n;
        }
    }
    for (i, r) in refs.get(&nf).unwrap().iter().enumerate() {
        let _ = writeln!(csv, "{:.10e},reference,{:.10e}", p.lo + (i as f64 + 0.5) * dx, r);
    }
    std::fs::write(out_dir.join(format!("{key}_profiles.csv")), csv).unwrap();
    eprintln!("[{key}] done -> {}", out_dir.join(format!("{key}.toml")).display());
}

fn toml_str(s: &str) -> String {
    format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
}
/// TOML has no NaN/inf, and a silently-dropped failed case is exactly the kind of
/// thing that turns a FAIL into a fake PASS. Emit a sentinel the gate recognises.
fn fnum(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.10e}")
    } else if v.is_nan() {
        "nan".into()
    } else if v > 0.0 {
        "inf".into()
    } else {
        "-inf".into()
    }
}
fn parse_fnum(v: &Value) -> f64 {
    match v {
        Value::Float(f) => *f,
        Value::Integer(i) => *i as f64,
        Value::String(s) => match s.as_str() {
            "nan" => f64::NAN,
            "inf" => f64::INFINITY,
            "-inf" => f64::NEG_INFINITY,
            other => other.parse().unwrap_or(f64::NAN),
        },
        _ => f64::NAN,
    }
}

// ════════════════════════════════════════════════════════════════════════════
// Gate
// ════════════════════════════════════════════════════════════════════════════

struct Row {
    flux: String,
    limiter: String,
    l1: Vec<f64>,
    order: Vec<f64>,
}

fn gate(cfg: &Config, out_dir: &Path) -> bool {
    let ns = cfg.ints("run.resolutions");
    let mut all_pass = true;
    let mut fails: Vec<String> = Vec::new();
    let mut notes: Vec<String> = Vec::new();
    // Aggregated ranking across problems: mean of log10(L1) at the finest grid.
    let mut rank_acc: BTreeMap<(String, String), Vec<f64>> = BTreeMap::new();

    for p in PROBLEMS {
        let path = out_dir.join(format!("{}.toml", p.key));
        if !path.exists() {
            println!("\n### {} -- WITHHELD (no result file at {})", p.key, path.display());
            notes.push(format!("{}: WITHHELD, no result file", p.key));
            all_pass = false;
            continue;
        }
        let v: Value = std::fs::read_to_string(&path).unwrap().parse().unwrap();
        let cases = v.get("case").and_then(|c| c.as_table()).expect("no [case] tables");
        let orders = v.get("order").and_then(|c| c.as_table()).expect("no [order] tables");
        let host = v.get("host").and_then(|h| h.as_str()).unwrap_or("?");
        let arch = v.get("arch").and_then(|h| h.as_str()).unwrap_or("?");
        let ref_kind = v.get("reference_kind").and_then(|h| h.as_str()).unwrap_or("?");
        let ref_self = v.get("reference_self_error").map(parse_fnum).unwrap_or(f64::NAN);

        let fails_before = fails.len();
        println!("\n### {} -- {}", p.key, p.title);
        println!("    reference: {ref_kind};  host {host} ({arch})");

        let mut rows: Vec<Row> = Vec::new();
        for (_k, ov) in orders {
            rows.push(Row {
                flux: ov.get("flux").unwrap().as_str().unwrap().to_string(),
                limiter: ov.get("limiter").unwrap().as_str().unwrap().to_string(),
                l1: ov.get("l1").unwrap().as_array().unwrap().iter().map(parse_fnum).collect(),
                order: ov.get("observed_order").unwrap().as_array().unwrap().iter().map(parse_fnum).collect(),
            });
        }
        // Stable presentation order: flux, then the dissipation ordering.
        rows.sort_by_key(|r| {
            (
                if r.flux == "hllc" { 0 } else { 1 },
                SlopeLimiter::ALL.iter().position(|l| l.key() == r.limiter).unwrap_or(99),
            )
        });

        print!("    {:>8} {:>11}", "flux", "limiter");
        for n in &ns {
            print!(" {:>11}", format!("L1 N={n}"));
        }
        print!("  ");
        for _ in 1..ns.len() {
            print!(" {:>6}", "order");
        }
        println!();
        for r in &rows {
            print!("    {:>8} {:>11}", r.flux, r.limiter);
            for e in &r.l1 {
                print!(" {e:>11.4e}");
            }
            print!("  ");
            for o in &r.order {
                print!(" {o:>6.2}");
            }
            println!();
            rank_acc
                .entry((r.flux.clone(), r.limiter.clone()))
                .or_default()
                .push(r.l1.last().copied().unwrap_or(f64::NAN).log10());
        }

        // ── B1: positivity and finiteness, every case ───────────────────────
        // A case that loses positivity or goes non-finite is reported ONCE here
        // and then excluded from the accuracy bands: a NaN L1 has no order and no
        // monotonicity, so letting it fall through would report the same single
        // defect five more times and bury the cases that do have something to say.
        // The exclusion is bookkeeping, not an exemption -- each one is a FAIL.
        let mut broken: std::collections::BTreeSet<(String, String)> = Default::default();
        let drift_max = cfg.f("bands.end_cell_drift_max");
        for (name, c) in cases {
            let fl = c.get("flux").and_then(|v| v.as_str()).unwrap_or("?").to_string();
            let li = c.get("limiter").and_then(|v| v.as_str()).unwrap_or("?").to_string();
            let mut bad = false;
            if c.get("nonfinite").and_then(|b| b.as_bool()).unwrap_or(true) {
                fails.push(format!("B1 {} {name}: run went non-finite (NaN or inf in the state)", p.key));
                bad = true;
            }
            if !c.get("reached_t_final").and_then(|b| b.as_bool()).unwrap_or(false) {
                fails.push(format!("B1 {} {name}: did not reach t_final (wall cap or abort)", p.key));
                bad = true;
            }
            let mr = c.get("min_rho").map(parse_fnum).unwrap_or(f64::NAN);
            let mp = c.get("min_p").map(parse_fnum).unwrap_or(f64::NAN);
            if !(mr > 0.0) || !(mp > 0.0) {
                fails.push(format!(
                    "B1 {} {name}: positivity lost (min_rho {mr:.3e}, min_p {mp:.3e})", p.key));
                bad = true;
            }
            // B1b: the open ends must still hold the state the zero-gradient ghost
            // assumes. Gated only where there is no analytic wave-arrival check
            // (the converged-reference problems); for the exact problems the
            // analytic check already ran at generation time and this is reported
            // only as a diagnostic.
            let drift = c.get("end_cell_drift").map(parse_fnum).unwrap_or(f64::NAN);
            if ref_kind == "converged" && drift.is_finite() && drift > drift_max {
                fails.push(format!(
                    "B1b {} {name}: outermost-cell drift {drift:.3e} exceeds {drift_max}; a wave \
                     has reached a transmissive end and the reference is contaminated", p.key));
                bad = true;
            }
            if bad {
                broken.insert((fl, li));
            }
        }
        if !broken.is_empty() {
            println!(
                "    {} of {} cases failed B1; excluded from the accuracy bands: {}",
                broken.len() * ns.len(),
                cases.len(),
                broken.iter().map(|(f, l)| format!("{f}+{l}")).collect::<Vec<_>>().join(", ")
            );
        }
        let ok = |r: &Row| !broken.contains(&(r.flux.clone(), r.limiter.clone()));

        // ── B2: monotone L1 decrease across the ladder ──────────────────────
        let slack = cfg.f("bands.monotone_slack");
        for r in rows.iter().filter(|r| ok(r)) {
            for k in 1..r.l1.len() {
                if !(r.l1[k] <= r.l1[k - 1] * (1.0 + slack)) {
                    fails.push(format!(
                        "B2 {} {} {}: L1 rose from {:.4e} (N={}) to {:.4e} (N={})",
                        p.key, r.flux, r.limiter, r.l1[k - 1], ns[k - 1], r.l1[k], ns[k]
                    ));
                }
            }
        }

        // ── B3: observed order inside the declared band ─────────────────────
        let (olo, ohi) = (cfg.f("bands.order_min"), cfg.f("bands.order_max"));
        for r in rows.iter().filter(|r| ok(r)) {
            let o = *r.order.last().unwrap();
            if !(o >= olo && o <= ohi) {
                fails.push(format!(
                    "B3 {} {} {}: finest observed order {o:.3} outside [{olo}, {ohi}]",
                    p.key, r.flux, r.limiter
                ));
            }
        }

        // ── B4: HLLC is not worse than Rusanov, same limiter and grid ───────
        let tol = cfg.f("bands.hllc_vs_rusanov_tol");
        for lim in SlopeLimiter::ALL {
            let h = rows.iter().find(|r| r.flux == "hllc" && r.limiter == lim.key() && ok(r));
            let ru = rows.iter().find(|r| r.flux == "rusanov" && r.limiter == lim.key() && ok(r));
            if let (Some(h), Some(ru)) = (h, ru) {
                // zip stops at the shorter ladder, which is the
                // `min(len, len)` this used to index by hand.
                for (k, (&l1_hllc, &l1_rusanov)) in
                    h.l1.iter().zip(ru.l1.iter()).enumerate()
                {
                    if !(l1_hllc <= l1_rusanov * (1.0 + tol)) {
                        fails.push(format!(
                            "B4 {} {}: HLLC L1 {:.4e} > Rusanov L1 {:.4e} at N={} (tol {tol})",
                            p.key, lim.key(), l1_hllc, l1_rusanov, ns[k]
                        ));
                    }
                }
            }
        }

        // ── B5: the reference is not the limiting error source ──────────────
        if ref_kind == "converged" {
            let frac = cfg.f("bands.reference_self_error_fraction");
            let smallest = rows.iter().filter_map(|r| r.l1.last().copied())
                .filter(|v| v.is_finite()).fold(f64::INFINITY, f64::min);
            println!(
                "    reference self-error (N_ref vs N_ref_coarse, worst ladder grid) = {ref_self:.4e}; \
                 smallest case L1 = {smallest:.4e}"
            );
            if !(ref_self <= frac * smallest) {
                fails.push(format!(
                    "B5 {}: reference self-error {ref_self:.4e} is not below {frac} x the smallest \
                     case L1 {smallest:.4e}; the reference limits the measurement",
                    p.key
                ));
            }
        }

        let n_new = fails.len() - fails_before;
        if n_new == 0 {
            println!("    {} : PASS", p.key);
        } else {
            println!("    {} : FAIL ({n_new} band violation(s))", p.key);
            for f in &fails[fails_before..] {
                println!("        - {f}");
            }
        }
    }

    // ── B6: the exact solver cross-checked against the existing repo gate ───
    // crates/cfd_solver/tests/sod_exact_convergence.rs solves the same star state
    // with an independently written Newton iteration. Both must agree, or one of
    // the two references is wrong.
    {
        let ex = Exact::new(1.4, side(1.0, 0.0, 100_000.0), side(0.125, 0.0, 10_000.0));
        let want_p = cfg.f("bands.sod_air_p_star");
        let want_u = cfg.f("bands.sod_air_u_star");
        let tol = cfg.f("bands.sod_air_star_tol");
        println!(
            "\n### exact-solver cross-check (Sod air): p* = {:.6} Pa (declared {want_p}), \
             u* = {:.6} m/s (declared {want_u})",
            ex.p_star, ex.u_star
        );
        if (ex.p_star - want_p).abs() > tol * want_p.abs() {
            fails.push(format!("B6 Sod p* = {:.6}, declared {want_p} (tol {tol} rel)", ex.p_star));
        }
        if (ex.u_star - want_u).abs() > tol * want_u.abs() {
            fails.push(format!("B6 Sod u* = {:.6}, declared {want_u} (tol {tol} rel)", ex.u_star));
        }
    }

    // ── The ranking this benchmark exists to produce ────────────────────────
    println!("\n### Aggregate ranking: geometric-mean L1 at the finest grid, over all problems");
    println!("    (lower is better; the mean is over log10 L1, so it is a geometric mean of");
    println!("     error ratios and is not dominated by whichever problem has the largest rho)");
    let mut agg: Vec<(String, String, f64, usize)> = rank_acc
        .into_iter()
        .map(|((f, l), v)| {
            let finite: Vec<f64> = v.iter().cloned().filter(|x| x.is_finite()).collect();
            let n = finite.len();
            let m = if n == 0 { f64::NAN } else { finite.iter().sum::<f64>() / n as f64 };
            (f, l, m, n)
        })
        .collect();
    agg.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal));
    let best = agg.first().map(|a| a.2).unwrap_or(f64::NAN);
    println!("    {:>4} {:>8} {:>11} {:>14} {:>10} {:>8}", "rank", "flux", "limiter", "geomean L1", "vs best", "n_probs");
    for (i, (f, l, m, n)) in agg.iter().enumerate() {
        println!(
            "    {:>4} {:>8} {:>11} {:>14.4e} {:>9.2}x {:>8}",
            i + 1, f, l, 10f64.powf(*m), 10f64.powf(m - best), n
        );
    }

    println!();
    if fails.is_empty() {
        println!("GATE: PASS -- every declared band held ({} bands over {} problems)", 6, PROBLEMS.len());
    } else {
        all_pass = false;
        println!("GATE: FAIL -- {} band violation(s):", fails.len());
        for f in &fails {
            println!("  - {f}");
        }
    }
    for n in &notes {
        println!("  note: {n}");
    }
    all_pass && fails.is_empty()
}

// ════════════════════════════════════════════════════════════════════════════

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: bench_limiters <config.toml> [--list | --problem KEY | --gate] [--out-dir DIR] [--max-secs S]");
        std::process::exit(64);
    }
    let cfg_path = PathBuf::from(&args[1]);
    let cfg = Config::load(&cfg_path);
    let mut out_dir = cfg_path.parent().unwrap_or(Path::new(".")).join("out");
    let mut mode: Option<String> = None;
    let mut key: Option<String> = None;
    let mut max_secs = cfg.f("run.max_secs_per_case");
    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "--list" => mode = Some("list".into()),
            "--gate" => mode = Some("gate".into()),
            "--problem" => {
                mode = Some("problem".into());
                i += 1;
                key = Some(args[i].clone());
            }
            "--out-dir" => {
                i += 1;
                out_dir = PathBuf::from(&args[i]);
            }
            "--max-secs" => {
                i += 1;
                max_secs = args[i].parse().expect("--max-secs wants a number");
            }
            other => {
                eprintln!("unknown argument `{other}`");
                std::process::exit(64);
            }
        }
        i += 1;
    }
    match mode.as_deref() {
        Some("list") => {
            for p in PROBLEMS {
                println!("{}", p.key);
            }
        }
        Some("problem") => run_problem(&cfg, &key.unwrap(), &out_dir, max_secs),
        Some("gate") => {
            if !gate(&cfg, &out_dir) {
                std::process::exit(1);
            }
        }
        _ => {
            eprintln!("pick a mode: --list, --problem KEY, or --gate");
            std::process::exit(64);
        }
    }
}
