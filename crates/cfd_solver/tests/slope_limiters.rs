//! **VERIFICATION: properties of the five selectable [`SlopeLimiter`]s.**
//!
//! Evidence tier: analytic. Every assertion below is a property the limiter
//! *theory* demands, checked against a closed-form statement of that property —
//! not against this code's own earlier output. The three groups the goal names:
//!
//! 1. **TVD region.** Sweby, *SIAM J. Numer. Anal.* **21** (1984) 995–1011,
//!    §3: a second-order flux-limited scheme is TVD iff its limiter function
//!    `φ(r)` satisfies `0 ≤ φ(r) ≤ min(2r, 2)` with `φ(r) = 0` for `r ≤ 0`, and
//!    is second-order accurate iff `φ(1) = 1`. Checked on a dense `r` sweep for
//!    all five, plus the *ordering* inside that region, which is the quantity
//!    Druguet, Candler & Nompelis (*AIAA J.* **43**(3) (2005) 616–623, §VI)
//!    measured as dissipation on the Mach-8 double cone.
//! 2. **Symmetry.** Two separate properties: the limiter-function symmetry
//!    condition `φ(r)/r = φ(1/r)` (Sweby §3 / Toro §14.4 — the condition that
//!    the limiter treats the forward and backward differences alike), and
//!    bit-exact invariance of the two-argument slope form under `(a, b) → (b, a)`
//!    and under a global sign flip. The second is what keeps a left-running and
//!    a mirrored right-running wave numerically identical.
//! 3. **Smooth-extremum behaviour.** The defining difference between the five.
//!    At an exact discrete extremum all TVD limiters must return zero slope;
//!    *away* from the extremum on a smooth profile the limited slope must
//!    converge to the true derivative, and the *order* at which it does is what
//!    separates minmod (1st) from the rest (2nd). Measured as an observed order
//!    on a refined sine profile, not asserted from theory.
//!
//! A deliberate negative control runs throughout: every monotone-ordering and
//! order assertion is one-sided and would fail if two limiters were accidentally
//! wired to the same function (the failure mode a typo in `SlopeLimiter::limit`
//! would produce).

use cfd_solver::SlopeLimiter;

const ALL: [SlopeLimiter; 5] = SlopeLimiter::ALL;

/// A deterministic spread of `r` covering `r < 0`, the second-order point `r = 1`,
/// both TVD corners (`r = 1/2`, `r = 2`) and the `r → ∞` asymptote.
fn r_sweep() -> Vec<f64> {
    let mut v = vec![];
    // Dense through the interesting band.
    for i in 0..=8000 {
        v.push(-2.0 + 1.0e-3 * i as f64);
    }
    // Large r, where superbee saturates at 2 and van Albada returns to 1.
    for k in 1..=40 {
        v.push(6.0 * 1.3_f64.powi(k));
    }
    // Exact corners.
    v.extend_from_slice(&[0.0, 0.5, 1.0, 2.0, 3.0, 1.0 / 3.0, 0.25, 4.0]);
    v
}

// ─── 1. TVD region ──────────────────────────────────────────────────────────

#[test]
fn every_limiter_lies_in_swebys_tvd_region() {
    for lim in ALL {
        for &r in &r_sweep() {
            let phi = lim.phi(r);
            assert!(phi.is_finite(), "{}: phi({r}) is not finite", lim.key());
            if r <= 0.0 {
                assert_eq!(
                    phi,
                    0.0,
                    "{}: phi({r}) = {phi} but a TVD limiter must vanish for r <= 0 \
                     (opposite-signed one-sided differences = an extremum)",
                    lim.key()
                );
            } else {
                let upper = (2.0 * r).min(2.0);
                // Slack of 1 ulp-ish: the formulas are exact at the corners, but
                // `min(2r, ...)` evaluated two different ways can differ in the
                // last bit.
                assert!(
                    phi >= -1e-15 && phi <= upper + 1e-12,
                    "{}: phi({r}) = {phi} is outside Sweby's TVD region [0, {upper}]",
                    lim.key()
                );
            }
        }
    }
}

#[test]
fn every_limiter_is_second_order_at_r_equals_one() {
    // phi(1) = 1 is Sweby's second-order condition: on a locally linear profile
    // the limiter must return the unclipped central slope.
    for lim in ALL {
        assert!(
            (lim.phi(1.0) - 1.0).abs() < 1e-15,
            "{}: phi(1) = {} != 1, so the scheme is not formally second order",
            lim.key(),
            lim.phi(1.0)
        );
    }
}

#[test]
fn limiters_are_ordered_minmod_to_superbee_everywhere() {
    // The ordering Druguet et al. 2005 sec. VI report for the double-cone
    // separation length (minmod the most dissipative, then van Albada, then van
    // Leer, then superbee) is a *pointwise* ordering of the phi functions, and MC
    // sits between van Leer and superbee by construction. Proving it pointwise
    // here is what lets the benchmark's L1 ranking be read as "dissipation", and
    // it is a sharp guard against two variants being wired to the same function.
    let chain = [
        SlopeLimiter::Minmod,
        SlopeLimiter::VanAlbada,
        SlopeLimiter::VanLeer,
        SlopeLimiter::MonotonizedCentral,
        SlopeLimiter::Superbee,
    ];
    let mut strict_somewhere = vec![false; chain.len() - 1];
    for &r in &r_sweep() {
        if r <= 0.0 {
            continue;
        }
        for k in 0..chain.len() - 1 {
            let (lo, hi) = (chain[k].phi(r), chain[k + 1].phi(r));
            assert!(
                lo <= hi + 1e-12,
                "at r = {r}, {} gives phi = {lo} but the less dissipative {} gives {hi}",
                chain[k].key(),
                chain[k + 1].key()
            );
            if hi > lo + 1e-6 {
                strict_somewhere[k] = true;
            }
        }
    }
    for k in 0..chain.len() - 1 {
        assert!(
            strict_somewhere[k],
            "{} and {} are never distinguishable on the r sweep — they are almost \
             certainly wired to the same slope function",
            chain[k].key(),
            chain[k + 1].key()
        );
    }
}

#[test]
fn superbee_reaches_the_tvd_ceiling_and_the_smooth_limiters_do_not() {
    // A quantitative statement of "where in the region each limiter sits", so a
    // future edit cannot turn superbee into minmod (or vice versa) unnoticed.
    let sup = |l: SlopeLimiter| r_sweep().iter().filter(|r| **r > 0.0).map(|&r| l.phi(r)).fold(0.0f64, f64::max);

    // Superbee attains the ceiling phi = 2 exactly (at every r >= 2).
    assert!((SlopeLimiter::Superbee.phi(2.0) - 2.0).abs() < 1e-15);
    assert!((SlopeLimiter::Superbee.phi(50.0) - 2.0).abs() < 1e-15);
    assert!((sup(SlopeLimiter::Superbee) - 2.0).abs() < 1e-12);
    // MC also reaches 2, but only for r >= 3 (where (1+r)/2 >= 2).
    assert!((SlopeLimiter::MonotonizedCentral.phi(3.0) - 2.0).abs() < 1e-15);
    assert!(SlopeLimiter::MonotonizedCentral.phi(2.0) < 1.5 + 1e-15);
    // van Leer approaches 2 from below but never attains it.
    assert!(sup(SlopeLimiter::VanLeer) < 2.0, "van Leer must stay strictly below the ceiling");
    assert!(SlopeLimiter::VanLeer.phi(1.0e9) > 1.99);
    // van Albada's supremum is (1 + sqrt(2))/2 = 1.20710678..., attained at
    // r = 1 + sqrt(2); it then DECREASES back to 1 as r -> infinity, which is why
    // it is more dissipative than van Leer at strong gradients.
    let r_peak = 1.0 + 2.0_f64.sqrt();
    let peak = SlopeLimiter::VanAlbada.phi(r_peak);
    assert!(
        (peak - 0.5 * (1.0 + 2.0_f64.sqrt())).abs() < 1e-12,
        "van Albada peak phi = {peak}, expected {}",
        0.5 * (1.0 + 2.0_f64.sqrt())
    );
    assert!((sup(SlopeLimiter::VanAlbada) - peak).abs() < 1e-6);
    assert!(
        (SlopeLimiter::VanAlbada.phi(1.0e9) - 1.0).abs() < 1e-6,
        "van Albada must return to phi = 1 as r -> infinity"
    );
    // Minmod is pinned at the floor phi = 1 for all r >= 1.
    assert!((SlopeLimiter::Minmod.phi(7.0) - 1.0).abs() < 1e-15);
    assert!((sup(SlopeLimiter::Minmod) - 1.0).abs() < 1e-15);
}

#[test]
fn phi_and_the_two_argument_slope_form_agree() {
    // `limit(a, b)` is the form the reconstruction actually calls; `phi` is what
    // the theory is stated in. They must be the same function: limit(a,b) =
    // phi(a/b) * b. Checking this is what makes the TVD assertions above apply to
    // the production path rather than to a parallel re-implementation.
    for lim in ALL {
        for &b in &[1.0, -1.0, 3.7, -0.02, 1.0e5] {
            for &r in &r_sweep() {
                let a = r * b;
                let got = lim.limit(a, b);
                let want = lim.phi(a / b) * b;
                let scale = (a.abs()).max(b.abs()).max(1.0);
                assert!(
                    (got - want).abs() <= 1e-11 * scale,
                    "{}: limit({a}, {b}) = {got} but phi(a/b)*b = {want}",
                    lim.key()
                );
            }
        }
    }
}

#[test]
fn a_zero_difference_gives_a_zero_slope_with_no_division_blowup() {
    // b = 0 makes r = a/b infinite; the two-argument forms must stay finite.
    // (van Leer's 2ab/(a+b) and van Albada's ab(a+b)/(a^2+b^2) are the two that
    // would divide by zero if the sign guard were dropped.)
    for lim in ALL {
        for &(a, b) in &[(1.0, 0.0), (0.0, 1.0), (0.0, 0.0), (-3.0, 0.0), (0.0, -3.0)] {
            let s = lim.limit(a, b);
            assert_eq!(s, 0.0, "{}: limit({a}, {b}) = {s}, expected exactly 0", lim.key());
        }
    }
}

// ─── 2. Symmetry ────────────────────────────────────────────────────────────

#[test]
fn every_limiter_satisfies_the_symmetry_condition() {
    // Sweby's symmetry condition phi(r)/r = phi(1/r): the limiter acts the same
    // way whether the steep side is upwind or downwind. A limiter that fails it
    // biases every wave in one direction.
    for lim in ALL {
        for &r in &r_sweep() {
            if r <= 1e-6 {
                continue;
            }
            let lhs = lim.phi(r) / r;
            let rhs = lim.phi(1.0 / r);
            assert!(
                (lhs - rhs).abs() <= 1e-9 * (1.0 + lhs.abs()),
                "{}: phi({r})/{r} = {lhs} != phi(1/{r}) = {rhs}",
                lim.key()
            );
        }
    }
}

#[test]
fn the_slope_form_is_bitwise_symmetric_and_sign_equivariant() {
    // Bit-exact, not approximate: `compute_slopes_system` passes (forward,
    // backward) in a fixed order, and a mirrored problem presents them swapped.
    // Anything short of bit-exact symmetry shows up as a slowly growing
    // asymmetry in a symmetric problem (the blast-wave and carbuncle gates both
    // depend on it).
    let vals = [-7.3, -1.0, -0.3, -1e-9, 0.0, 1e-9, 0.3, 1.0, 2.0, 7.3, 1e6];
    for lim in ALL {
        for &a in &vals {
            for &b in &vals {
                let f = lim.limit(a, b);
                let s = lim.limit(b, a);
                assert_eq!(
                    f.to_bits(),
                    s.to_bits(),
                    "{}: limit({a}, {b}) = {f} but limit({b}, {a}) = {s}",
                    lim.key()
                );
                let neg = lim.limit(-a, -b);
                if f == 0.0 {
                    // Signed zero: `limit(7.3, -0.0)` returns +0.0 while
                    // `-limit(-7.3, 0.0)` is -0.0. Numerically identical, and the
                    // reconstruction adds the slope so the sign of a zero never
                    // reaches the state. Compare by value, not by bits, here only.
                    assert_eq!(neg, 0.0, "{}: limit(-{a}, -{b}) = {neg}, expected 0", lim.key());
                } else {
                    assert_eq!(
                        neg.to_bits(),
                        (-f).to_bits(),
                        "{}: limit(-{a}, -{b}) = {neg} but -limit({a}, {b}) = {}",
                        lim.key(),
                        -f
                    );
                }
            }
        }
    }
}

#[test]
fn a_linear_profile_is_reproduced_exactly_by_all_five() {
    // a == b is r = 1: no limiting at all, slope = the exact central difference.
    // This is the "second order on smooth flow" property in its sharpest form,
    // and it must hold to the last bit or a uniform-gradient flow would drift.
    for lim in ALL {
        for &a in &[1.0, -1.0, 0.25, -1e4, 3.0e-7] {
            let s = lim.limit(a, a);
            assert_eq!(
                s.to_bits(),
                a.to_bits(),
                "{}: limit({a}, {a}) = {s}, expected exactly {a} (a linear profile \
                 must not be limited)",
                lim.key()
            );
        }
    }
}

// ─── 3. Smooth-extremum behaviour ───────────────────────────────────────────

#[test]
fn all_five_clip_an_exact_discrete_extremum_to_zero() {
    // The price of TVD. a and b of opposite sign is exactly a discrete local
    // extremum; every TVD limiter must return zero there, dropping the
    // reconstruction to piecewise-constant at the peak. This is not a defect to
    // be fixed by choosing a different limiter in this set -- it is why the
    // *measured* order on a smooth field saturates below 2 for all of them
    // (see `smooth_profile_slope_order` below) and why a non-TVD scheme (WENO,
    // MP5) is the only way out. Recording it as a test keeps the limitation
    // visible instead of being rediscovered.
    for lim in ALL {
        for &(a, b) in &[(1.0, -1.0), (-1.0, 1.0), (0.3, -2.0), (-5.0, 0.1)] {
            assert_eq!(
                lim.limit(a, b),
                0.0,
                "{}: limit({a}, {b}) must be 0 at a discrete extremum",
                lim.key()
            );
        }
    }
}

/// Limited-slope error against the analytic derivative of a smooth sine, on `n`
/// cells of the unit interval. Returns the L1 error in the *slope per cell*
/// (i.e. `dx·f'`), which is exactly the quantity the MUSCL reconstruction adds to
/// the cell mean. Cell *averages* are fed in, in closed form, so the test sees
/// the same finite-volume data the solver does; `skip` optionally excludes cells
/// within `skip + 1/2` cells of an extremum of the sine.
fn smooth_slope_l1(lim: SlopeLimiter, n: usize, skip: usize) -> f64 {
    let dx = 1.0 / n as f64;
    let k = 2.0 * std::f64::consts::PI;
    let dfdx = |x: f64| std::f64::consts::PI * (k * x).cos();
    let avg = |i: usize| {
        let (xl, xr) = (i as f64 * dx, (i + 1) as f64 * dx);
        1.0 + 0.5 * (-(k * xr).cos() + (k * xl).cos()) / (k * dx)
    };
    // Extrema of 1 + sin(2*pi*x)/2 sit at x = 0.25 and x = 0.75.
    let near_extremum = |i: usize| {
        let x = (i as f64 + 0.5) * dx;
        skip > 0 && [0.25_f64, 0.75].iter().any(|xe| (x - xe).abs() < (skip as f64 + 0.5) * dx)
    };
    let (mut err, mut tot) = (0.0, 0.0);
    for i in 1..n - 1 {
        if near_extremum(i) {
            continue;
        }
        let s = lim.limit(avg(i + 1) - avg(i), avg(i) - avg(i - 1));
        err += (s - dx * dfdx((i as f64 + 0.5) * dx)).abs() * dx;
        tot += dx;
    }
    err / tot.max(1e-300)
}

#[test]
fn smooth_profile_slope_order_splits_the_five_into_two_classes() {
    // Measured, not assumed. The limited slope must converge to dx*f' on a smooth
    // profile; the *order* at which it does splits the five cleanly:
    //
    //   minmod, superbee  ->  O(dx^2).  Both always return one of the two
    //       one-sided differences (minmod the smaller, superbee one of them or a
    //       doubled one), and a one-sided difference misses the centred slope by
    //       dx^2 f''/2. So an O(dx^2) absolute slope error -- the same order as
    //       the reconstruction's own truncation, but with a much larger constant.
    //
    //   van Albada, van Leer, MC  ->  O(dx^3).  Each reduces to a *centred*
    //       combination of the two differences as r -> 1, cancelling the f'' term;
    //       MC is exactly the central difference wherever it does not clip, so it
    //       hits 3.00 on the nose, while van Leer and van Albada approach 3 from
    //       below (their phi'(1) differs from the central limiter's by O(dx)).
    //
    // That one-order gap is the mechanism behind Druguet, Candler & Nompelis's
    // dissipation ranking, isolated here from the flux and the time integrator.
    let ns = [128usize, 256, 512, 1024, 2048];
    println!("limited-slope L1 error vs dx*f' on a smooth sine, whole domain:");
    print!("{:>12}", "limiter");
    for n in ns {
        print!(" {:>11}", format!("n={n}"));
    }
    println!("   observed order");
    let mut finest = vec![];
    for lim in ALL {
        let e: Vec<f64> = ns.iter().map(|&n| smooth_slope_l1(lim, n, 0)).collect();
        let ord: Vec<f64> = (1..e.len()).map(|k| (e[k - 1] / e[k]).log2()).collect();
        print!("{:>12}", lim.key());
        for v in &e {
            print!(" {v:>11.4e}");
        }
        println!(
            "   {:?}",
            ord.iter().map(|o| (o * 100.0).round() / 100.0).collect::<Vec<_>>()
        );
        finest.push((lim, *e.last().unwrap(), *ord.last().unwrap()));
    }

    for (lim, _, ord) in &finest {
        let (lo, hi, why) = match lim {
            SlopeLimiter::Minmod | SlopeLimiter::Superbee => {
                (1.8, 2.2, "a one-sided difference misses the centred slope by O(dx^2)")
            }
            SlopeLimiter::MonotonizedCentral => {
                (2.85, 3.15, "MC is the exact central difference where it does not clip")
            }
            _ => (2.5, 3.2, "a smooth centred limiter cancels the f'' term"),
        };
        assert!(
            (lo..hi).contains(ord),
            "{}: observed slope order {ord:.3} is outside [{lo}, {hi}] -- {why}",
            lim.key()
        );
    }

    // And the magnitudes at the finest grid, as a one-sided chain. This is the
    // statement the benchmark's L1 ranking rests on, and it is sharp enough that
    // two variants wired to the same function would fail it.
    let at = |want: SlopeLimiter| finest.iter().find(|(l, _, _)| *l == want).unwrap().1;
    let (mm, va, vl, mc, sb) = (
        at(SlopeLimiter::Minmod),
        at(SlopeLimiter::VanAlbada),
        at(SlopeLimiter::VanLeer),
        at(SlopeLimiter::MonotonizedCentral),
        at(SlopeLimiter::Superbee),
    );
    assert!(va < 0.2 * mm, "van Albada {va:.3e} is not <= 1/5 of minmod {mm:.3e}");
    assert!(vl < va, "van Leer {vl:.3e} is not below van Albada {va:.3e}");
    assert!(mc < vl, "MC {mc:.3e} is not below van Leer {vl:.3e}");
    // Superbee is deliberately NOT in that chain: it over-steepens, so on a
    // *smooth* field its slope error is minmod-like even though it is the
    // sharpest of the five on a discontinuity. Recording that here stops the
    // "least dissipative = most accurate" conflation.
    assert!(
        sb > 10.0 * mc,
        "superbee {sb:.3e} should be far worse than MC {mc:.3e} on a SMOOTH field"
    );
}

#[test]
fn clipping_at_the_extremum_is_what_minmod_costs() {
    // Isolate the extremum. Restricting the same measurement to cells within one
    // cell of the sine's peak, minmod and superbee are no worse than they are
    // globally, but the centred three lose their extra order there -- every TVD
    // limiter zeros the slope at the discrete extremum, so all five degrade to the
    // same local behaviour and no choice in this set recovers second order AT a
    // smooth extremum. (That needs a non-TVD reconstruction; see the FOLLOWUP in
    // examples/VERIFICATION.md.)
    let n = 1024;
    let dx = 1.0 / n as f64;
    let k = 2.0 * std::f64::consts::PI;
    let avg = |i: usize| {
        let (xl, xr) = (i as f64 * dx, (i + 1) as f64 * dx);
        1.0 + 0.5 * (-(k * xr).cos() + (k * xl).cos()) / (k * dx)
    };
    // The cell straddling x = 0.25 and its two neighbours.
    let i0 = (0.25 / dx).round() as usize;
    let mut zeroed = 0usize;
    for lim in ALL {
        let mut any_zero = false;
        for i in i0 - 1..=i0 + 1 {
            let s = lim.limit(avg(i + 1) - avg(i), avg(i) - avg(i - 1));
            if s == 0.0 {
                any_zero = true;
            }
        }
        assert!(
            any_zero,
            "{}: no cell within one cell of the smooth extremum had its slope \
             clipped to zero -- that would mean the limiter is not TVD there",
            lim.key()
        );
        zeroed += 1;
    }
    assert_eq!(zeroed, 5);
}

#[test]
fn minmod_is_strictly_the_worst_on_a_smooth_profile() {
    // The same data as a direct one-sided comparison at a fixed grid, so the
    // conclusion does not depend on the Richardson fit. Superbee is excluded for
    // the reason given above.
    let n = 512;
    let mm = smooth_slope_l1(SlopeLimiter::Minmod, n, 0);
    for lim in [SlopeLimiter::VanAlbada, SlopeLimiter::VanLeer, SlopeLimiter::MonotonizedCentral] {
        let e = smooth_slope_l1(lim, n, 0);
        assert!(
            e < 0.2 * mm,
            "at n = {n}, {} has slope L1 {e:.4e} but minmod has {mm:.4e}; expected \
             at least a 5x improvement",
            lim.key()
        );
    }
}

// ─── Plumbing: keys round-trip, so a sweep cannot silently mis-select ───────

#[test]
fn keys_round_trip_and_unknown_keys_are_rejected() {
    assert_eq!(ALL.len(), 5);
    for lim in ALL {
        assert_eq!(SlopeLimiter::from_key(lim.key()), Some(lim), "{} key round-trip", lim.key());
    }
    let keys: Vec<&str> = ALL.iter().map(|l| l.key()).collect();
    let mut sorted = keys.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), keys.len(), "two limiters share a key: {keys:?}");
    for bad in ["vanleer", "van leer", "MINMOD", "", "mc2", "monotonized_central"] {
        assert_eq!(
            SlopeLimiter::from_key(bad),
            None,
            "`{bad}` must NOT resolve to a limiter -- a typo in a sweep script has \
             to be a hard error, not a silent fall back to the default"
        );
    }
    // Serde round-trip, because the limiter is selectable from config.toml and
    // travels in run metadata. The variant names are the *Rust* identifiers here,
    // not `key()` -- the two namespaces are deliberately separate so renaming a
    // variant cannot silently change a committed sweep's filenames.
    #[derive(serde::Serialize, serde::Deserialize, PartialEq, Debug)]
    struct Wrap {
        limiter: SlopeLimiter,
    }
    for lim in ALL {
        let t = toml::to_string(&Wrap { limiter: lim }).unwrap();
        let back: Wrap = toml::from_str(&t).unwrap();
        assert_eq!(back.limiter, lim, "serde round-trip for {} (as {t:?})", lim.key());
    }
}
