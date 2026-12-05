//! **Arms 1 and 2 of `bench_ausm_entropy_fix`** — the two 1-D problems Liou
//! 2006 §2.3 uses to decide the AUSM⁺-up interface speed of sound `a_½`.
//!
//! # Primary source, and only the primary source
//!
//! > M.-S. Liou, *A sequel to AUSM, Part II: AUSM⁺-up for all speeds*,
//! > **J. Comput. Phys. 214**(1):137–170 (2006),
//! > `doi:10.1016/j.jcp.2005.09.020`.
//! > PDF and extracted text:
//! > `cfd_literature/nas_pdfs/[Journal of Computational Physics 2006-may vol. 214 iss. 1] A sequel to AUSM, Part II_ AUSM+-up for all speeds{LIOU, MENG-SING}(2006)[10.1016_j.jcp.2005.09.020] libgen.li.pdf`,
//! > `cfd_literature/nas_txt/liou2006_jcp214_ausm_plus_up.txt`.
//!
//! §3.3, Eq. (69): `M_{L/R} = u_{L/R}/a_½`, "where `a_½` is defined either by
//! Eq. (30) or a simple average of `a_L` and `a_R`". §2.3 is where that choice
//! is settled, and it is the section this driver measures:
//!
//! * §2.3.1 "Shock resolution", Eq. (28) with Eq. (29):
//!   `a_½ = min(â_L, â_R)`, `â = a*²/max(a*, |u|)`,
//!   `a*² = [2(γ−1)/(γ+1)] H_t`. "The result displayed in Fig. 4 demonstrates
//!   that a stationary shock is exactly preserved."
//! * §2.3.2 "Entropy-satisfying property": *because* of that exactness,
//!   "no distinction between a (compression) shock or an entropy-violating
//!   expansion shock can be made, as displayed in Fig. 5". Eq. (30) inserts a
//!   "`−`" sign in `u_R`: `â_L = a*²/max(a*, u_L)`, `â_R = a*²/max(a*, −u_R)`.
//!   "The initial entropy-violating jump states now turn into a smooth
//!   expanding flow, as seen in Fig. 6."
//!
//! The committed AUSM⁺-up in this repo used the arithmetic mean — permitted by
//! Eq. (69), but not the form §2.3 argues for and not the form Figs. 5/6 were
//! produced with. `crates/cfd_riemann/src/ausm.rs` now implements all three
//! behind `InterfaceSoundSpeed`, defaulting to the mean so that every committed
//! result reproduces. This driver is the end-to-end evidence, through the
//! **production** `cfd_solver` flux assembly, boundary fill and SSP-RK3
//! integrator — not a flux-function unit test (those are in `ausm.rs`).
//!
//! # Rankine–Hugoniot, derived here
//!
//! A steady 1-D discontinuity with no source conserves the three fluxes:
//!
//! ```text
//! [ρu] = 0,   [ρu² + p] = 0,   [ρuH] = 0,   H = a²/(γ−1) + u²/2
//! ```
//!
//! Eliminating the downstream state between them gives, with `M₁ = u₁/a₁ > 1`,
//!
//! ```text
//! ρ₂/ρ₁ = (γ+1)M₁² / ((γ−1)M₁² + 2)
//! p₂/p₁ = (2γM₁² − (γ−1)) / (γ+1)
//! u₂    = ρ₁u₁/ρ₂
//! ```
//!
//! and the Prandtl relation `u₁u₂ = a*²`, which is what makes Eq. (28) exact.
//! This driver **asserts** all four on the states it builds (`--case
//! stationary` prints the residuals, and a residual above `1e-13` is a hard
//! error), so nothing is quoted on trust.
//!
//! Units are normalised, Liou-style: `γ = 1.4`, upstream `a₁ = 1` and the
//! densities scaled so the **post-shock** density is exactly `1`. That is the
//! `0 … 1` density axis of Figs. 5 and 6. At `M₁ = 2` this gives
//!
//! ```text
//! pre  (supersonic): ρ = 0.375,  u = 2.00,  p = 0.2678571,  a = 1.0000,  M = 2.0000
//! post (subsonic)  : ρ = 1.000,  u = 0.75,  p = 1.2053571,  a = 1.2990,  M = 0.5774
//! ```
//!
//! # The two cases
//!
//! * `--case stationary` — arm (1). Pre-shock on the left, post-shock on the
//!   right, jump placed exactly on a cell face. The exact solution is *steady*,
//!   so any motion at all is numerical. Reports `a_½` from all three forms side
//!   by side at that interface, together with the interface flux error against
//!   the exact Rankine–Hugoniot flux.
//! * `--case inverse` — arm (2). The **same two states, swapped**: subsonic on
//!   the left, supersonic on the right. That jump satisfies Rankine–Hugoniot
//!   and violates the entropy condition — Liou's "inverse shock problem". The
//!   exact (entropy-satisfying) solution is a left rarefaction + contact + a
//!   very weak right shock, computed here by an independent Newton/sampling
//!   exact Riemann solver that shares no flux, EOS-evaluation or
//!   time-integration path with the solver under test.
//!
//! # PASS BANDS — fixed in this file before the first production run
//!
//! ```text
//! arm (1) stationary shock
//!   PASS iff  err_max <= 1e-10   after `--steps` steps,
//!   err_max = max over interior cells, over {rho, u, p}, of the deviation from
//!             the exact two-state profile, scaled by that variable's range
//!             across the shock.
//!   Rationale for 1e-10: "exactly preserved" means the residual is zero to
//!   round-off. A random walk of f64 round-off over 2000 steps x 3 RK stages is
//!   ~ eps*sqrt(6000) ~ 1e-14, so 1e-10 is four orders of slack on round-off
//!   and eight orders below the O(1e-2) error a non-exact a_1/2 produces. It
//!   cannot be passed by accident and does not need luck in the last digits.
//!   Also gated: front_shift == 0 cells (the captured front has not moved).
//!
//! arm (2) inverse shock
//!   PASS iff  jump_max <= 0.25  AND  l1_rho <= 0.05   at t_end,
//!   jump_max = max over adjacent interior cell pairs of |d rho| / (rho_L - rho_R)
//!   l1_rho   = volume-weighted L1 density error against the exact Riemann
//!              solution, in units of rho_L = 1.
//!   Rationale for 0.25: if the entropy-violating expansion shock survives it is
//!   a one-cell jump of the full amplitude, jump_max = 1. The exact solution at
//!   N = 100, t_end = 0.4 spreads the drop over ~30 cells plus a contact of
//!   0.054 amplitude, so a correct solution sits near 0.1. 0.25 is the midpoint
//!   in log space and is a question about structure, not accuracy.
//!   Rationale for 0.05: 5 % of rho_L in L1, i.e. 8 % of the solution's own
//!   total variation (0.625) -- a loose first-order band whose only job is to
//!   catch a scheme that "cures" the expansion shock by producing nonsense.
//! ```
//!
//! A FAIL recorded against these bands is a result. The bands are not to be
//! moved.
//!
//! # Usage
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_ausm_entropy_fix_shock1d -- \
//!     --case stationary --sound-speed eq30 --n 100 --steps 2000 \
//!     --json out/json/stationary_eq30.json --csv out/csv/stationary_eq30.csv
//! ```

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow};
use cfd_eos::{Eos, IdealGas};
use cfd_riemann::{physical_flux_inline, AusmPlusUp, InterfaceSoundSpeed, RiemannFlux};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use std::time::Instant;

const GAMMA: f64 = 1.4;
/// Normalised units: `R` only sets the (unused) temperature field.
const R_GAS: f64 = 1.0;

/// Arm (1)'s band on the deviation from the exact steady two-state profile.
const BAND_ERR_MAX: f64 = 1e-10;
/// Arm (2)'s band on the adjacent-cell density jump ("is there still a shock?").
const BAND_JUMP_MAX: f64 = 0.25;
/// Arm (2)'s band on the L1 density error against the exact Riemann solution.
const BAND_L1_RHO: f64 = 0.05;

// ─────────────────────────────────────────────────────────────────────────────
// Rankine–Hugoniot, derived in the module docs
// ─────────────────────────────────────────────────────────────────────────────

/// `(ρ, u, p)` either side of a stationary normal shock at upstream Mach
/// `mach1`, normalised so `a₁ = 1` and the post-shock density is `1`.
fn stationary_shock_states(mach1: f64) -> ([f64; 3], [f64; 3]) {
    let g = GAMMA;
    // Upstream, before normalisation: a₁ = 1 ⇒ p₁ = ρ₁/γ.
    let rho1 = 1.0;
    let p1 = rho1 / g;
    let a1 = (g * p1 / rho1).sqrt(); // = 1 exactly
    let u1 = mach1 * a1;
    let m1sq = mach1 * mach1;
    let rho2 = rho1 * ((g + 1.0) * m1sq) / ((g - 1.0) * m1sq + 2.0);
    let p2 = p1 * (2.0 * g * m1sq - (g - 1.0)) / (g + 1.0);
    let u2 = rho1 * u1 / rho2;
    // Scale (ρ, p) by 1/ρ₂. R–H is homogeneous of degree 1 in (ρ, p), so this
    // leaves every velocity, sound speed and Mach number untouched.
    let s = 1.0 / rho2;
    ([rho1 * s, u1, p1 * s], [rho2 * s, u2, p2 * s])
}

fn cons_of(gas: &IdealGas, q: [f64; 3]) -> ConsVar {
    gas.prim_to_cons(&PrimVar::new(
        q[0],
        q[1],
        0.0,
        0.0,
        q[2],
        q[2] / (q[0] * R_GAS),
    ))
}

/// Assert the three jump conditions and the Prandtl relation on the derived
/// states, and return the worst relative residual.
fn check_rankine_hugoniot(gas: &IdealGas, pre: [f64; 3], post: [f64; 3]) -> f64 {
    let l = cons_of(gas, pre);
    let r = cons_of(gas, post);
    let fl = physical_flux_inline(&l, gas, 0);
    let fr = physical_flux_inline(&r, gas, 0);
    let rel = |a: f64, b: f64| (a - b).abs() / a.abs().max(b.abs()).max(1e-300);
    let mut worst = 0.0f64;
    for (a, b) in [(fl.rho, fr.rho), (fl.rho_u, fr.rho_u), (fl.rho_e, fr.rho_e)] {
        worst = worst.max(rel(a, b));
    }
    // Prandtl: u₁u₂ = a*², a* from Liou Eq. (29) on the (continuous) H_t.
    let ht = (l.rho_e + gas.pressure(&l)) / l.rho;
    let astar_sq = 2.0 * (GAMMA - 1.0) / (GAMMA + 1.0) * ht;
    worst = worst.max(rel(pre[1] * post[1], astar_sq));
    worst
}

// ─────────────────────────────────────────────────────────────────────────────
// Exact Riemann solver — independent of the code under test
// ─────────────────────────────────────────────────────────────────────────────

/// `f_K(p)` and `f_K'(p)` for one side: the shock branch when `p > p_k`
/// (Rankine–Hugoniot, derived above), the isentropic rarefaction branch
/// otherwise (`p/ρ^γ` and `u ± 2a/(γ−1)` constant).
fn f_and_df(p: f64, rho_k: f64, p_k: f64, a_k: f64) -> (f64, f64) {
    let g = GAMMA;
    if p > p_k {
        let a_cap = 2.0 / ((g + 1.0) * rho_k);
        let b_cap = (g - 1.0) / (g + 1.0) * p_k;
        let sq = (a_cap / (b_cap + p)).sqrt();
        ((p - p_k) * sq, sq * (1.0 - 0.5 * (p - p_k) / (b_cap + p)))
    } else {
        (
            2.0 * a_k / (g - 1.0) * ((p / p_k).powf((g - 1.0) / (2.0 * g)) - 1.0),
            1.0 / (rho_k * a_k) * (p / p_k).powf(-(g + 1.0) / (2.0 * g)),
        )
    }
}

struct Star {
    p: f64,
    u: f64,
}

fn star_state(l: [f64; 3], r: [f64; 3]) -> Star {
    let a_l = (GAMMA * l[2] / l[0]).sqrt();
    let a_r = (GAMMA * r[2] / r[0]).sqrt();
    let mut p = 0.5 * (l[2] + r[2]);
    for _ in 0..200 {
        let (fl, dfl) = f_and_df(p, l[0], l[2], a_l);
        let (fr, dfr) = f_and_df(p, r[0], r[2], a_r);
        let num = fl + fr + (r[1] - l[1]);
        let den = dfl + dfr;
        let mut pn = p - num / den;
        if pn <= 0.0 {
            pn = 1e-12 * p.max(1e-12);
        }
        let converged = (pn - p).abs() <= 1e-15 * p.abs().max(1.0);
        p = pn;
        if converged {
            break;
        }
    }
    let (fl, _) = f_and_df(p, l[0], l[2], a_l);
    let (fr, _) = f_and_df(p, r[0], r[2], a_r);
    Star {
        p,
        u: 0.5 * (l[1] + r[1]) + 0.5 * (fr - fl),
    }
}

/// Sample the exact solution at self-similar coordinate `s = (x − x₀)/t`.
/// Returns `(ρ, u, p)`.
fn exact_sample(l: [f64; 3], r: [f64; 3], st: &Star, s: f64) -> [f64; 3] {
    let g = GAMMA;
    let a_l = (g * l[2] / l[0]).sqrt();
    let a_r = (g * r[2] / r[0]).sqrt();
    if s <= st.u {
        // Left of the contact.
        if st.p > l[2] {
            // Left shock.
            let sh =
                l[1] - a_l * ((g + 1.0) / (2.0 * g) * st.p / l[2] + (g - 1.0) / (2.0 * g)).sqrt();
            if s < sh {
                return l;
            }
            let rho = l[0]
                * ((st.p / l[2] + (g - 1.0) / (g + 1.0))
                    / ((g - 1.0) / (g + 1.0) * st.p / l[2] + 1.0));
            [rho, st.u, st.p]
        } else {
            // Left rarefaction fan.
            let head = l[1] - a_l;
            let a_star = a_l * (st.p / l[2]).powf((g - 1.0) / (2.0 * g));
            let tail = st.u - a_star;
            if s < head {
                l
            } else if s > tail {
                [l[0] * (st.p / l[2]).powf(1.0 / g), st.u, st.p]
            } else {
                let a = 2.0 / (g + 1.0) * (a_l + (g - 1.0) / 2.0 * (l[1] - s));
                let rho = l[0] * (a / a_l).powf(2.0 / (g - 1.0));
                let p = l[2] * (a / a_l).powf(2.0 * g / (g - 1.0));
                let u = 2.0 / (g + 1.0) * (a_l + (g - 1.0) / 2.0 * l[1] + s);
                [rho, u, p]
            }
        }
    } else if st.p > r[2] {
        // Right shock.
        let sh = r[1] + a_r * ((g + 1.0) / (2.0 * g) * st.p / r[2] + (g - 1.0) / (2.0 * g)).sqrt();
        if s > sh {
            return r;
        }
        let rho = r[0]
            * ((st.p / r[2] + (g - 1.0) / (g + 1.0)) / ((g - 1.0) / (g + 1.0) * st.p / r[2] + 1.0));
        [rho, st.u, st.p]
    } else {
        // Right rarefaction fan.
        let head = r[1] + a_r;
        let a_star = a_r * (st.p / r[2]).powf((g - 1.0) / (2.0 * g));
        let tail = st.u + a_star;
        if s > head {
            r
        } else if s < tail {
            [r[0] * (st.p / r[2]).powf(1.0 / g), st.u, st.p]
        } else {
            let a = 2.0 / (g + 1.0) * (a_r - (g - 1.0) / 2.0 * (r[1] - s));
            let rho = r[0] * (a / a_r).powf(2.0 / (g - 1.0));
            let p = r[2] * (a / a_r).powf(2.0 * g / (g - 1.0));
            let u = 2.0 / (g + 1.0) * (-a_r + (g - 1.0) / 2.0 * r[1] + s);
            [rho, u, p]
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────

fn arg(name: &str, default: &str) -> String {
    let args: Vec<String> = std::env::args().collect();
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| default.to_string())
}

fn main() {
    let case = arg("--case", "stationary");
    let ss_key = arg("--sound-speed", "mean");
    let sound_speed = InterfaceSoundSpeed::parse(&ss_key)
        .expect("--sound-speed must be one of: mean | eq28 | eq30");
    let n: usize = arg("--n", "100").parse().expect("--n");
    let mach1: f64 = arg("--mach1", "2.0").parse().expect("--mach1");
    let cfl: f64 = arg("--cfl", "0.5").parse().expect("--cfl");
    let steps_arg: u64 = arg("--steps", "2000").parse().expect("--steps");
    let t_end: f64 = arg("--t-end", "0.4").parse().expect("--t-end");
    let m_co: f64 = arg("--m-co", "1.0").parse().expect("--m-co");
    let max_seconds: f64 = arg("--max-seconds", "600").parse().expect("--max-seconds");
    let json_path = arg("--json", "");
    let csv_path = arg("--csv", "");
    assert!(
        case == "stationary" || case == "inverse",
        "--case must be `stationary` or `inverse`, got {case}"
    );
    assert!(
        n.is_multiple_of(2),
        "--n must be even so the jump lands on a cell face"
    );

    let gas = IdealGas {
        gamma: GAMMA,
        r_gas: R_GAS,
    };
    let (pre, post) = stationary_shock_states(mach1);
    let rh_resid = check_rankine_hugoniot(&gas, pre, post);

    // Domain. Liou's Figs. 5/6: x in [-1, 1], N = 100.
    let (x_lo, x_hi) = (-1.0, 1.0);
    let x0 = 0.0;
    let dx = (x_hi - x_lo) / n as f64;

    // Left/right states for this case.
    let (left_q, right_q) = if case == "stationary" {
        (pre, post) // flow L -> R, supersonic -> subsonic
    } else {
        (post, pre) // the SAME jump, reversed: the entropy-violating one
    };
    let left = cons_of(&gas, left_q);
    let right = cons_of(&gas, right_q);

    // Fixed dt from the initial data, 1-D: dt = cfl * dx / max(|u| + a). Fixed
    // rather than recomputed so every variant marches on exactly the same time
    // grid and the comparison isolates `a_1/2`.
    let lam = |q: [f64; 3]| q[1].abs() + (GAMMA * q[2] / q[0]).sqrt();
    let lambda = lam(left_q).max(lam(right_q));
    let (steps, dt) = if case == "stationary" {
        (steps_arg, cfl * dx / lambda)
    } else {
        let s = (t_end / (cfl * dx / lambda)).ceil().max(1.0) as u64;
        (s, t_end / s as f64)
    };

    // ── a_1/2 side by side at the initial jump, all three forms ─────────────
    let exact_flux = physical_flux_inline(&left, &gas, 0);
    let mut ss_report: Vec<(String, f64, f64)> = Vec::new();
    for v in [
        InterfaceSoundSpeed::ArithmeticMean,
        InterfaceSoundSpeed::ExactShock,
        InterfaceSoundSpeed::EntropyFix,
    ] {
        let flux = AusmPlusUp::with_cutoff_mach(m_co).with_sound_speed(v);
        let f = flux.flux(&left, &right, &gas, 0);
        // a_1/2 is internal; recover it from the mass flux relation only for the
        // mean (closed form), and otherwise report the flux error, which is the
        // quantity the arm is actually about. Both a_1/2 values are printed from
        // the closed forms below instead, so nothing is reverse-engineered.
        let err = [
            (f.rho - exact_flux.rho).abs() / exact_flux.rho.abs().max(1e-300),
            (f.rho_u - exact_flux.rho_u).abs() / exact_flux.rho_u.abs().max(1e-300),
            (f.rho_e - exact_flux.rho_e).abs() / exact_flux.rho_e.abs().max(1e-300),
        ]
        .into_iter()
        .fold(0.0f64, f64::max);
        let a_half = closed_form_a_half(v, left_q, right_q);
        ss_report.push((v.key().to_string(), a_half, err));
    }

    println!(
        "# bench_ausm_entropy_fix / arm {} -- {case} shock",
        if case == "stationary" { 1 } else { 2 }
    );
    println!("# Liou 2006 (JCP 214:137-170) sec 2.3, Eqs. (28)-(30); sec 3.3 Eq. (69)");
    println!(
        "# a_1/2 variant under test = {} [{}]",
        sound_speed.label(),
        sound_speed.key()
    );
    println!("# gamma = {GAMMA}   M1 = {mach1}   m_co = {m_co}");
    println!(
        "# pre  (supersonic): rho = {:.9}  u = {:.9}  p = {:.9}  a = {:.9}",
        pre[0],
        pre[1],
        pre[2],
        (GAMMA * pre[2] / pre[0]).sqrt()
    );
    println!(
        "# post (subsonic)  : rho = {:.9}  u = {:.9}  p = {:.9}  a = {:.9}",
        post[0],
        post[1],
        post[2],
        (GAMMA * post[2] / post[0]).sqrt()
    );
    println!("# Rankine-Hugoniot worst relative residual on these states = {rh_resid:.3e}");
    assert!(
        rh_resid < 1e-13,
        "derived Rankine-Hugoniot states do not satisfy the jump conditions (residual {rh_resid:.3e})"
    );
    println!("# mesh: {n} cells on [{x_lo}, {x_hi}], dx = {dx}, jump at x = {x0} (a cell face)");
    println!(
        "# fixed dt = {dt:.12e} (1-D CFL {cfl}, SSP-RK3), {steps} steps, t_end = {:.9}",
        dt * steps as f64
    );
    println!("#");
    println!("# a_1/2 at the initial jump, all three forms side by side:");
    println!("#   variant   a_1/2            max rel. flux error vs exact R-H flux");
    for (k, a, e) in &ss_report {
        println!("#   {k:<8}  {a:.12e}   {e:.6e}");
    }
    println!("#");
    if case == "stationary" {
        println!("# PASS BAND (fixed in the driver before the first run):");
        println!("#   err_max <= {BAND_ERR_MAX:e}  AND  front_shift == 0 cells");
    } else {
        println!("# PASS BAND (fixed in the driver before the first run):");
        println!("#   jump_max <= {BAND_JUMP_MAX}  AND  l1_rho <= {BAND_L1_RHO}");
    }
    println!("# hard wall clock: {max_seconds} s");

    // ── Build the app ───────────────────────────────────────────────────────
    let ic = move |x: Vec3| if x[0] < x0 { left } else { right };
    let mesh = UniformMeshConfig {
        nx: n,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [x_lo, 0.0, 0.0],
        bounds_hi: [x_hi, dx, dx],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    // Transverse slip walls make the run exactly 1-D (the two wall fluxes are
    // equal and opposite, and the normal velocity there stays identically 0).
    // x-ends: zero-gradient, except that the stationary case pins its
    // characteristically-correct supersonic inflow so the upstream state cannot
    // drift. The downstream end is subsonic but the exact solution is uniform
    // there, so zero-gradient reproduces it exactly.
    let mut bcs = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    if case == "stationary" {
        bcs = bcs.with(
            BoundarySide::XLo,
            SupersonicInflow {
                rho: pre[0],
                u: pre[1],
                v: 0.0,
                w: 0.0,
                p: pre[2],
            },
        );
    }

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(ic))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::ausm_plus_up_with(
            m_co,
            sound_speed,
        ))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: Some(dt),
            viscous: false,
        }));
    app.add_resource(gas);
    app.add_resource(cfd_eos::EosResource(std::sync::Arc::new(gas)));
    app.prepare();

    // ── March ───────────────────────────────────────────────────────────────
    let t0 = Instant::now();
    let mut stop_reason = "steps_complete";
    let mut nonphysical_at: Option<u64> = None;
    loop {
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if step >= steps {
            break;
        }
        if max_seconds > 0.0 && t0.elapsed().as_secs_f64() >= max_seconds {
            stop_reason = "wall_clock";
            println!(
                "# HARD WALL CLOCK at {:.1} s after {step}/{steps} steps",
                t0.elapsed().as_secs_f64()
            );
            break;
        }
        app.run();
        let now = app.get_resource_ref::<SolverState>().unwrap().step;
        if now == step {
            continue; // mid-RK substep
        }
        if nonphysical_at.is_none() {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            if !state
                .u
                .iter()
                .all(|u| u.rho.is_finite() && u.rho > 0.0 && u.rho_e.is_finite())
            {
                nonphysical_at = Some(now);
                stop_reason = "nonphysical";
                break;
            }
        }
    }
    let wall = t0.elapsed().as_secs_f64();
    let steps_done = app.get_resource_ref::<SolverState>().unwrap().step;
    let t_now = app.get_resource_ref::<SolverState>().unwrap().time;

    // ── Measure ─────────────────────────────────────────────────────────────
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let [ni, _, _] = mesh.dims();
    let mut prof: Vec<[f64; 4]> = Vec::with_capacity(ni); // x, rho, u, p
    for i in 0..ni {
        let c = mesh.idx(i, 0, 0);
        let u = &state.u[c];
        let p = gas.pressure(u);
        prof.push([mesh.cell_centroid(c)[0], u.rho, u.rho_u / u.rho, p]);
    }

    let star = star_state(left_q, right_q);
    let rho_scale = (left_q[0] - right_q[0]).abs();
    let u_scale = (left_q[1] - right_q[1]).abs().max(1e-300);
    let p_scale = (left_q[2] - right_q[2]).abs();

    // Exact reference per cell: the steady two-state profile (stationary case)
    // or the self-similar exact Riemann solution (inverse case).
    let exact_at = |x: f64| -> [f64; 3] {
        if case == "stationary" {
            if x < x0 {
                left_q
            } else {
                right_q
            }
        } else {
            exact_sample(left_q, right_q, &star, (x - x0) / t_now)
        }
    };

    let mut err_max = 0.0f64;
    let mut l1_rho = 0.0f64;
    let mut vol = 0.0f64;
    for (i, row) in prof.iter().enumerate() {
        let ex = exact_at(row[0]);
        let e = ((row[1] - ex[0]).abs() / rho_scale)
            .max((row[2] - ex[1]).abs() / u_scale)
            .max((row[3] - ex[2]).abs() / p_scale);
        err_max = err_max.max(e);
        let cv = mesh.cell_volume(mesh.idx(i, 0, 0));
        l1_rho += (row[1] - ex[0]).abs() * cv;
        vol += cv;
    }
    l1_rho /= vol;

    // Adjacent-cell density jump: 1 if a one-cell shock survives.
    let mut jump_max = 0.0f64;
    let mut jump_at = 0.0f64;
    for w in prof.windows(2) {
        let j = (w[1][1] - w[0][1]).abs() / rho_scale;
        if j > jump_max {
            jump_max = j;
            jump_at = 0.5 * (w[0][0] + w[1][0]);
        }
    }

    // Front position by the half-pressure rule, in cells from its start.
    let p_half = 0.5 * (left_q[2] + right_q[2]);
    let mut front_x = f64::NAN;
    for w in prof.windows(2) {
        if (w[0][3] - p_half) * (w[1][3] - p_half) <= 0.0 {
            front_x = 0.5 * (w[0][0] + w[1][0]);
            break;
        }
    }
    let front_shift_cells = if front_x.is_finite() {
        ((front_x - x0) / dx).round()
    } else {
        f64::NAN
    };

    let verdict = if case == "stationary" {
        if nonphysical_at.is_none()
            && stop_reason == "steps_complete"
            && err_max <= BAND_ERR_MAX
            && front_shift_cells == 0.0
        {
            "PASS"
        } else {
            "FAIL"
        }
    } else if nonphysical_at.is_none()
        && stop_reason == "steps_complete"
        && jump_max <= BAND_JUMP_MAX
        && l1_rho <= BAND_L1_RHO
    {
        "PASS"
    } else {
        "FAIL"
    };

    println!("#");
    println!("# steps_done = {steps_done}/{steps}   t = {t_now:.9}   wall = {wall:.2} s");
    println!("# err_max  = {err_max:.6e}  (band {BAND_ERR_MAX:e}, gated on arm 1)");
    println!(
        "# jump_max = {jump_max:.6e}  at x = {jump_at:.4}  (band {BAND_JUMP_MAX}, gated on arm 2)"
    );
    println!("# l1_rho   = {l1_rho:.6e}  (band {BAND_L1_RHO}, gated on arm 2)");
    println!("# front_shift = {front_shift_cells} cells (gated on arm 1: must be 0)");
    println!(
        "# expansion_shock_present = {}",
        if jump_max > BAND_JUMP_MAX {
            "yes"
        } else {
            "no"
        }
    );
    println!(
        "ENTROPY_FIX_RESULT: {verdict}  case={case}  sound_speed={}  n={n}  err_max={err_max:.6e}  jump_max={jump_max:.6e}  l1_rho={l1_rho:.6e}  front_shift={front_shift_cells}  steps={steps_done}/{steps}  stop_reason={stop_reason}  wall_s={wall:.2}",
        sound_speed.key()
    );

    if !csv_path.is_empty() {
        let mut out = String::from("x,rho,u,p,rho_exact,u_exact,p_exact\n");
        for row in &prof {
            let ex = exact_at(row[0]);
            out.push_str(&format!(
                "{:.9},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.12e}\n",
                row[0], row[1], row[2], row[3], ex[0], ex[1], ex[2]
            ));
        }
        write_file(&csv_path, &out);
    }

    if !json_path.is_empty() {
        let mut j = String::from("{\n");
        j.push_str(&format!("  \"case\": \"{case}_shock\",\n"));
        j.push_str(&format!(
            "  \"arm\": {},\n",
            if case == "stationary" { 1 } else { 2 }
        ));
        j.push_str(&format!("  \"sound_speed\": \"{}\",\n", sound_speed.key()));
        j.push_str(&format!(
            "  \"sound_speed_label\": \"{}\",\n",
            sound_speed.label()
        ));
        j.push_str(&format!(
            "  \"flux\": \"{}\",\n",
            AusmPlusUp::with_cutoff_mach(m_co)
                .with_sound_speed(sound_speed)
                .name()
        ));
        j.push_str(&format!(
            "  \"n\": {n}, \"mach1\": {mach1}, \"gamma\": {GAMMA}, \"m_co\": {m_co},\n"
        ));
        j.push_str(&format!(
            "  \"cfl\": {cfl}, \"dt\": {dt:.12e}, \"t\": {t_now:.12e},\n"
        ));
        j.push_str(&format!("  \"rh_residual\": {rh_resid:.6e},\n"));
        j.push_str(&format!(
            "  \"pre\":  {{\"rho\": {:.12e}, \"u\": {:.12e}, \"p\": {:.12e}}},\n",
            pre[0], pre[1], pre[2]
        ));
        j.push_str(&format!(
            "  \"post\": {{\"rho\": {:.12e}, \"u\": {:.12e}, \"p\": {:.12e}}},\n",
            post[0], post[1], post[2]
        ));
        j.push_str("  \"a_half\": {");
        for (k, i) in ss_report.iter().zip(0..) {
            j.push_str(&format!(
                "{}\"{}\": {{\"a\": {:.12e}, \"flux_err\": {:.12e}}}",
                if i == 0 { "" } else { ", " },
                k.0,
                k.1,
                k.2
            ));
        }
        j.push_str("},\n");
        j.push_str(&format!("  \"err_max\": {err_max:.12e},\n"));
        j.push_str(&format!("  \"band_err_max\": {BAND_ERR_MAX:e},\n"));
        j.push_str(&format!("  \"jump_max\": {jump_max:.12e},\n"));
        j.push_str(&format!("  \"band_jump_max\": {BAND_JUMP_MAX},\n"));
        j.push_str(&format!("  \"l1_rho\": {l1_rho:.12e},\n"));
        j.push_str(&format!("  \"band_l1_rho\": {BAND_L1_RHO},\n"));
        j.push_str(&format!("  \"front_shift_cells\": {front_shift_cells},\n"));
        j.push_str(&format!(
            "  \"expansion_shock_present\": {},\n",
            jump_max > BAND_JUMP_MAX
        ));
        j.push_str(&format!(
            "  \"steps_done\": {steps_done}, \"steps\": {steps},\n"
        ));
        j.push_str(&format!("  \"stop_reason\": \"{stop_reason}\",\n"));
        j.push_str(&format!(
            "  \"nonphysical_at\": {},\n",
            nonphysical_at
                .map(|s| s.to_string())
                .unwrap_or_else(|| "null".into())
        ));
        j.push_str(&format!("  \"wall_s\": {wall:.3},\n"));
        j.push_str(&format!("  \"host\": \"{}\",\n", host()));
        j.push_str(&format!("  \"target\": \"{}\",\n", std::env::consts::ARCH));
        j.push_str(&format!("  \"verdict\": \"{verdict}\"\n"));
        j.push_str("}\n");
        write_file(&json_path, &j);
    }
}

/// `a_½` in closed form, for the side-by-side report. Deliberately written out
/// here rather than read back out of the flux, so the table is an independent
/// statement of Eqs. (28)–(30) and (69) and would disagree with the flux if
/// either were wrong.
fn closed_form_a_half(v: InterfaceSoundSpeed, l: [f64; 3], r: [f64; 3]) -> f64 {
    let a_l = (GAMMA * l[2] / l[0]).sqrt();
    let a_r = (GAMMA * r[2] / r[0]).sqrt();
    let astar = |q: [f64; 3]| {
        let a = (GAMMA * q[2] / q[0]).sqrt();
        let h = a * a / (GAMMA - 1.0) + 0.5 * q[1] * q[1];
        (2.0 * (GAMMA - 1.0) / (GAMMA + 1.0) * h).sqrt()
    };
    match v {
        InterfaceSoundSpeed::ArithmeticMean => 0.5 * (a_l + a_r),
        InterfaceSoundSpeed::ExactShock => {
            let (sl, sr) = (astar(l), astar(r));
            (sl * sl / sl.max(l[1].abs())).min(sr * sr / sr.max(r[1].abs()))
        }
        InterfaceSoundSpeed::EntropyFix => {
            let (sl, sr) = (astar(l), astar(r));
            (sl * sl / sl.max(l[1])).min(sr * sr / sr.max(-r[1]))
        }
    }
}

fn host() -> String {
    std::env::var("MAC_RUN_HOST")
        .ok()
        .or_else(|| {
            std::fs::read_to_string("/etc/hostname")
                .ok()
                .map(|s| s.trim().to_string())
        })
        .unwrap_or_else(|| "unknown".into())
}

fn write_file(path: &str, body: &str) {
    if let Some(dir) = std::path::Path::new(path).parent() {
        let _ = std::fs::create_dir_all(dir);
    }
    std::fs::write(path, body).unwrap_or_else(|e| panic!("writing {path}: {e}"));
    println!("# wrote {path}");
}
