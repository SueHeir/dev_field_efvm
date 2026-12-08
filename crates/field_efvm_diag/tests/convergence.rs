//! Unit tests for the convergence reduction, against ladders whose answer is
//! known exactly.
//!
//! The three tests the module exists for are the last three: a **planted
//! exponent** that the fit must recover, a **saturated** ladder that must be
//! discarded, and a ladder that **stalls above the floor** and must FAIL. The
//! last two are the pair `bench_stokes_first`'s predecessor rule could not tell
//! apart, which is what cost that benchmark its gate 2.
//!
//! The same three cases are tested, with the same numbers, against the Python
//! mirror in `examples/_sweeplib/test_convergence.py`. If you change a rule
//! here, that file fails too — on purpose.

use field_efvm_diag::convergence::{
    fitted_order, frac_error, l1_error, log_log_slope, restrict, restrict_checked, screen_rungs,
    RungScreen, Verdict, MIN_RUNGS, NOISE_FLOOR, RATIO_MIN,
};

// ─── restrict ───────────────────────────────────────────────────────────────

#[test]
fn restrict_block_averages_in_exact_blocks() {
    let fine = [1.0, 3.0, 5.0, 7.0, 9.0, 11.0];
    assert_eq!(restrict(&fine, 3), vec![2.0, 6.0, 10.0]);
    assert_eq!(restrict(&fine, 2), vec![3.0, 9.0]);
    assert_eq!(restrict(&fine, 6), fine.to_vec());
}

#[test]
fn restrict_is_conservative() {
    // Total mass on the coarse grid equals total mass on the fine grid:
    // sum(coarse) * dx_coarse == sum(fine) * dx_fine, for a unit domain.
    let n_fine = 6400;
    let fine: Vec<f64> =
        (0..n_fine).map(|i| 1.0 + (7.0 * (i as f64 + 0.5) / n_fine as f64).sin()).collect();
    let mass_fine = fine.iter().sum::<f64>() / n_fine as f64;
    for n_coarse in [200usize, 400, 800, 1600, 3200] {
        let coarse = restrict(&fine, n_coarse);
        let mass_coarse = coarse.iter().sum::<f64>() / n_coarse as f64;
        // 6400 additions of O(1) terms: a few ulp of the total, not more.
        assert!(
            (mass_coarse - mass_fine).abs() < 1e-14 * mass_fine.abs(),
            "n_coarse={n_coarse}: {mass_coarse:.17e} vs {mass_fine:.17e}"
        );
    }
}

#[test]
fn restrict_of_an_exactly_representable_linear_field_is_exact() {
    // The cell average of a linear field is its value at the cell centre, so a
    // block average of a linear field is the linear field on the coarse grid.
    // This is the property that makes the comparison interpolation-error-free.
    let n_fine = 1024;
    let fine: Vec<f64> = (0..n_fine).map(|i| (2 * i + 1) as f64).collect();
    let coarse = restrict(&fine, 256);
    for (i, c) in coarse.iter().enumerate() {
        assert_eq!(*c, (8 * i + 4) as f64, "coarse cell {i}");
    }
}

#[test]
fn restrict_refuses_an_indivisible_ladder() {
    let fine = [1.0; 1000];
    let e = restrict_checked(&fine, 300).expect_err("300 does not divide 1000");
    assert_eq!(e.n_fine, 1000);
    assert_eq!(e.n_coarse, 300);
    assert!(e.to_string().contains("not an integer multiple"), "{e}");
    assert!(restrict_checked(&fine, 0).is_err(), "zero coarse cells must be refused");
    assert!(restrict_checked(&fine, 250).is_ok(), "250 divides 1000");
}

#[test]
#[should_panic(expected = "not an integer multiple")]
fn restrict_panics_rather_than_guessing() {
    let _ = restrict(&[1.0; 1000], 300);
}

// ─── the two error norms ────────────────────────────────────────────────────

#[test]
fn l1_error_is_the_domain_integral_of_the_absolute_difference() {
    let a = [1.0, 2.0, 3.0, 4.0];
    let b = [1.5, 1.5, 3.5, 3.5];
    // sum |a-b| = 0.5 * 4 = 2.0; dx = 0.25 for a unit domain of 4 cells.
    assert_eq!(l1_error(&a, &b, 0.25), 0.5);
    // Identical fields: exactly zero, not nearly.
    assert_eq!(l1_error(&a, &a, 0.25), 0.0);
}

#[test]
fn frac_error_is_l1_over_the_domain_length() {
    let a = [1.0, 2.0, 3.0, 4.0];
    let b = [1.5, 1.5, 3.5, 3.5];
    assert_eq!(frac_error(&a, &b), 0.5);
    // On a unit domain the two norms agree to round-off, which is why both can
    // be fitted to the same order. They are not defined through each other --
    // see the doc comment.
    assert!((frac_error(&a, &b) - l1_error(&a, &b, 1.0 / a.len() as f64)).abs() < 1e-16);
}

#[test]
#[should_panic(expected = "different length")]
fn error_norms_refuse_mismatched_grids() {
    let _ = l1_error(&[1.0, 2.0], &[1.0], 1.0);
}

// ─── the log-log fit ────────────────────────────────────────────────────────

#[test]
fn log_log_slope_recovers_a_planted_exponent() {
    // bench_low_mach's own test, kept verbatim: five decades of Mach number and
    // three exponents including a negative one.
    let xs: [f64; 5] = [0.3, 0.1, 0.03, 0.01, 0.003];
    for p in [1.0, 2.0, -1.0] {
        let ys: Vec<f64> = xs.iter().map(|x| 3.7 * x.powf(p)).collect();
        assert!(
            (log_log_slope(&xs, &ys) - p).abs() < 1e-10,
            "p={p}: got {}",
            log_log_slope(&xs, &ys)
        );
    }
}

#[test]
fn fitted_order_recovers_a_planted_order_on_a_refinement_ladder() {
    // err = C * N^-p exactly, so the fit must return p to round-off.
    let ns = [200usize, 400, 800, 1600, 3200, 6400];
    for p in [1.0, 2.0, 3.0, 0.5] {
        let errs: Vec<f64> = ns.iter().map(|n| 0.37 * (*n as f64).powf(-p)).collect();
        let got = fitted_order(&ns, &errs);
        assert!((got - p).abs() < 1e-12, "planted p={p}, fitted {got}");
    }
}

#[test]
fn fitted_order_is_minus_the_slope_against_n() {
    let ns = [200usize, 400, 800, 1600];
    let errs = [4.631186e-1, 3.706505e-1, 2.415918e-1, 1.036373e-1];
    let xs: Vec<f64> = ns.iter().map(|n| *n as f64).collect();
    assert_eq!(fitted_order(&ns, &errs), -log_log_slope(&xs, &errs));
}

#[test]
fn fitted_order_reports_a_negative_order_for_a_diverging_ladder() {
    // A ladder that gets worse must say so, not report |p|.
    let ns = [100usize, 200, 400];
    let errs = [1.0e-3, 2.0e-3, 4.0e-3];
    assert!((fitted_order(&ns, &errs) + 1.0).abs() < 1e-12);
}

#[test]
#[should_panic(expected = "strictly positive")]
fn log_log_slope_refuses_a_zero_error() {
    // Two identical ladder levels give a zero difference. ln(0) = -inf would
    // read downstream as an infinitely good order.
    let _ = log_log_slope(&[1.0, 2.0, 4.0], &[1.0e-3, 0.0, 1.0e-4]);
}

#[test]
#[should_panic(expected = "at least two points")]
fn log_log_slope_refuses_a_one_point_ladder() {
    let _ = log_log_slope(&[1.0], &[1.0]);
}

// ─── the per-rung screen: the three cases that matter ───────────────────────

#[test]
fn a_clean_ladder_keeps_every_rung() {
    // Factor-2 dt refinement at order 3: ratio 8 per rung, far above RATIO_MIN.
    let diffs: Vec<f64> = (0..5).map(|k| 1.0e-4 / 8.0f64.powi(k)).collect();
    let scan = screen_rungs(&diffs, &RungScreen::default());
    assert_eq!(scan.verdict, Verdict::Fit { n_kept: 5, n_total: 5 });
    assert!(scan.notes.is_empty(), "nothing should have been discarded: {:?}", scan.notes);
    assert!(scan.is_fit());
    // And the retained rungs fit the planted order back out.
    let dts: Vec<f64> = (0..5).map(|k| 1.0 / 2.0f64.powi(k)).collect();
    assert!((log_log_slope(&dts, &diffs) - 3.0).abs() < 1e-12);
}

#[test]
fn a_saturated_ladder_discards_the_floor_rungs_and_every_finer_one() {
    // Three real rungs decaying by 8, then the difference parks on the f64
    // floor and stops moving. The floor rungs measure arithmetic.
    let diffs = [1.0e-9, 1.25e-10, 1.5625e-11, 9.0e-13, 8.5e-13, 8.7e-13];
    let screen = RungScreen::default();
    let scan = screen_rungs(&diffs, &screen);
    assert_eq!(scan.verdict, Verdict::Fit { n_kept: 3, n_total: 6 });
    assert_eq!(scan.n_kept, 3);
    assert_eq!(scan.notes.len(), 1, "one note, naming the first floor rung: {:?}", scan.notes);
    assert!(scan.notes[0].contains("rung 4 discarded"), "{}", scan.notes[0]);
    assert!(scan.notes[0].contains("every finer rung"), "{}", scan.notes[0]);
    assert!(scan.stall_message(&screen).is_none(), "saturation is not a stall");
    // The retained part still recovers the planted order; including the
    // saturated rungs would not. This is the defect, quantified.
    let dts: Vec<f64> = (0..6).map(|k| 1.0 / 2.0f64.powi(k)).collect();
    assert!((log_log_slope(&dts[..3], &diffs[..3]) - 3.0).abs() < 1e-12);
    let polluted = log_log_slope(&dts, &diffs);
    assert!(polluted < 2.7, "fitting the floor must drag the order below the band: {polluted}");
}

#[test]
fn a_ladder_that_stalls_above_the_floor_must_fail_and_is_not_discarded() {
    // Two good rungs, then a rung that barely moves -- but at 1e-7, five orders
    // of magnitude ABOVE the 1e-12 floor. That is the scheme, not arithmetic.
    let diffs = [1.0e-4, 1.25e-5, 1.0e-5, 9.0e-6];
    let screen = RungScreen::default();
    let scan = screen_rungs(&diffs, &screen);
    match scan.verdict {
        Verdict::Stall { rung, prev, this, ratio, local_order } => {
            assert_eq!(rung, 2);
            assert_eq!(prev, 1.25e-5);
            assert_eq!(this, 1.0e-5);
            assert!((ratio - 1.25).abs() < 1e-15, "{ratio}");
            assert!((local_order - 1.25f64.log2()).abs() < 1e-15, "{local_order}");
            assert!(local_order < 1.0, "a stall is a sub-first-order rung: {local_order}");
        }
        other => panic!("expected a stall, got {other:?}"),
    }
    // NOT discarded: no note claims the rung was thrown away, and the caller is
    // handed a message to fail with.
    assert!(scan.notes.is_empty(), "a stall must not be reported as a discard: {:?}", scan.notes);
    assert!(!scan.is_fit(), "a stalled ladder must never be fitted");
    let msg = scan.stall_message(&screen).expect("a stall must come with a message");
    assert!(msg.contains("ABOVE the floor"), "{msg}");
    assert!(msg.contains("not round-off"), "{msg}");
}

#[test]
fn the_floor_is_tested_before_the_ratio() {
    // A rung below the floor whose ratio is also bad must read as saturation
    // (discard), not as a stall (FAIL). A saturated difference stops decaying
    // by construction, so without this ordering every saturated ladder would
    // be reported as a convergence failure.
    let diffs = [1.0e-4, 1.0e-13, 1.0e-13];
    let screen = RungScreen::default();
    let scan = screen_rungs(&diffs, &screen);
    assert_eq!(scan.verdict, Verdict::TooFewRungs { n_kept: 1, n_total: 3, min_rungs: MIN_RUNGS });
    assert!(scan.stall_message(&screen).is_none());
}

#[test]
fn too_few_surviving_rungs_is_withheld_not_failed() {
    // Only two rungs survive the floor: nothing has been measured, so nothing
    // has been disproved. This is the distinction between WITHHELD and FAIL.
    let diffs = [1.0e-4, 1.25e-5, 1.0e-13, 1.0e-13];
    let scan = screen_rungs(&diffs, &RungScreen::default());
    assert_eq!(scan.verdict, Verdict::TooFewRungs { n_kept: 2, n_total: 4, min_rungs: 3 });
    assert_eq!(scan.n_kept, 2);
    assert!(!scan.is_fit());
}

#[test]
fn a_nonpositive_difference_reads_as_the_floor() {
    // Two ladder levels that agree bit-for-bit give exactly zero. That is the
    // deepest possible saturation, not a perfect scheme.
    let diffs = [1.0e-9, 1.25e-10, 1.5625e-11, 0.0];
    let scan = screen_rungs(&diffs, &RungScreen::default());
    assert_eq!(scan.verdict, Verdict::Fit { n_kept: 3, n_total: 4 });
    assert_eq!(scan.notes.len(), 1);
}

#[test]
fn the_screen_cannot_manufacture_a_pass() {
    // RATIO_MIN = 4 is local order 2 under factor-2 refinement, strictly below
    // bench_stokes_first's band lower edge of 2.70. So a ladder every rung of
    // which only just survives the screen still fails the gate.
    let diffs: Vec<f64> = (0..5).map(|k| 1.0e-4 / (RATIO_MIN * 1.001).powi(k)).collect();
    let scan = screen_rungs(&diffs, &RungScreen::default());
    assert_eq!(scan.verdict, Verdict::Fit { n_kept: 5, n_total: 5 });
    let dts: Vec<f64> = (0..5).map(|k| 1.0 / 2.0f64.powi(k)).collect();
    let p = log_log_slope(&dts, &diffs);
    assert!(p < 2.70, "a bare survivor must still miss the band: p = {p}");
}

#[test]
fn the_thresholds_are_overridable_per_benchmark() {
    // A ladder refining by 2 with a first-order band must not inherit 4.0: at
    // ratio_min = 4 every rung of a clean first-order ladder is a "stall".
    let diffs: Vec<f64> = (0..4).map(|k| 1.0e-4 / 2.0f64.powi(k)).collect();
    let inherited = screen_rungs(&diffs, &RungScreen::default());
    assert!(matches!(inherited.verdict, Verdict::Stall { .. }), "{:?}", inherited.verdict);
    let own = RungScreen { ratio_min: 1.8, ..RungScreen::default() };
    assert_eq!(screen_rungs(&diffs, &own).verdict, Verdict::Fit { n_kept: 4, n_total: 4 });
}

#[test]
fn the_declared_defaults_are_bench_stokes_firsts() {
    assert_eq!(NOISE_FLOOR, 1.0e-12);
    assert_eq!(RATIO_MIN, 4.0);
    assert_eq!(MIN_RUNGS, 3);
    let d = RungScreen::default();
    assert_eq!((d.noise_floor, d.ratio_min, d.min_rungs), (1.0e-12, 4.0, 3));
}

// ─── the committed digits of every affected benchmark ───────────────────────
//
// The full re-derivation -- every L1, every epsilon, every exponent, straight
// out of the committed records -- is
// `docs/migrations/rederive-convergence.py`, which runs the Python mirror
// because it has to read JSON. These pins are the Rust side of the same claim:
// the shared fit, fed the committed error ladders, prints the committed orders.
// If one of them moves, that is a finding, not a tolerance to loosen.

#[test]
fn reproduces_bench_shu_oshers_committed_orders() {
    // `out/gate.log`, G2, muscl_minmod L1 at N = 200, 400, 800.
    let ns = [200usize, 400, 800];
    let errs = [4.631186e-1, 3.706505e-1, 2.415918e-1];
    assert_eq!(format!("{:.3}", fitted_order(&ns, &errs)), "0.469");
    // The pairwise orders the same log prints beside each level.
    assert_eq!(format!("{:.3}", fitted_order(&ns[..2], &errs[..2])), "0.321");
    assert_eq!(format!("{:.3}", fitted_order(&ns[1..], &errs[1..])), "0.617");
    // muscl_mc and hllc1, the ungated diagnostics on the same ladder.
    assert_eq!(
        format!("{:.3}", fitted_order(&ns[..2], &[4.027390e-1, 3.081171e-1])),
        "0.386"
    );
    assert_eq!(
        format!("{:.3}", fitted_order(&ns[1..], &[3.081171e-1, 1.224028e-1])),
        "1.332"
    );
    assert_eq!(format!("{:.3}", fitted_order(&ns[..2], &[6.194115e-1, 4.847878e-1])), "0.354");
    assert_eq!(format!("{:.3}", fitted_order(&ns[1..], &[4.847878e-1, 4.019701e-1])), "0.270");
}

#[test]
fn reproduces_bench_blast_waves_committed_orders() {
    // README results table, the W&C fractional error eps at N = 200..1600, and
    // "Fitted orders over the ladder: hllc1 0.365; muscl_rk3 0.735;
    // rusanov1 0.274."
    let ns = [200usize, 400, 800, 1600];
    for (errs, want) in [
        ([3.2731e-1, 2.7112e-1, 2.0957e-1, 1.5329e-1], "0.365"),
        ([2.1509e-1, 1.4229e-1, 8.4018e-2, 4.6926e-2], "0.735"),
        ([3.8261e-1, 3.3922e-1, 2.7827e-1, 2.1724e-1], "0.274"),
    ] {
        assert_eq!(format!("{:.3}", fitted_order(&ns, &errs)), want, "{errs:?}");
    }
}

#[test]
fn reproduces_bench_low_machs_committed_exponents() {
    // README "Gate results": A1 q = 2.0169 and A2 s = 0.0112, fitted through
    // the five gated Mach numbers' dp_rel and vel_l2_err records.
    let machs = [0.3, 0.1, 0.03, 0.01, 0.003];
    let dps = [1.259454253e-1, 1.421360593e-2, 1.277141233e-3, 1.457684041e-4, 1.129969299e-5];
    let errs = [1.368809436e-2, 9.558654108e-3, 1.086375069e-2, 1.148837852e-2, 1.166488350e-2];
    assert_eq!(format!("{:.4}", log_log_slope(&machs, &dps)), "2.0169");
    assert_eq!(format!("{:.4}", log_log_slope(&machs, &errs)), "0.0112");
}

#[test]
fn reproduces_bench_stokes_firsts_committed_gate_2() {
    // `out/recheck.txt`, gate 2. Three sample times; the third has a real
    // saturated rung at 4.2088e-13, below the 1e-12 floor, which the committed
    // run discarded -- "over 4 of 5 rungs".
    let dts = [
        8.333333333333333e-5,
        4.1666666666666665e-5,
        2.0833333333333333e-5,
        1.0416666666666666e-5,
        5.208333333333333e-6,
    ];
    let screen = RungScreen::default();
    let cases: [(&[f64], usize, &str); 3] = [
        (&[1.1678e-7, 1.4206e-8, 1.7517e-9, 2.1749e-10, 2.7096e-11], 5, "3.0176"),
        (&[1.4116e-8, 1.7397e-9, 2.1593e-10, 2.6894e-11, 3.3474e-12], 5, "3.0099"),
        (&[1.9209e-9, 2.3848e-10, 2.9706e-11, 3.6962e-12, 4.2088e-13], 4, "3.0070"),
    ];
    for (diffs, n_keep, want) in cases {
        let scan = screen_rungs(diffs, &screen);
        assert_eq!(scan.verdict, Verdict::Fit { n_kept: n_keep, n_total: 5 }, "{diffs:?}");
        // The committed digits are a 4-decimal order, and the committed dt
        // ladder is only known to the digits printed in the record, so this is
        // a 4-decimal comparison and nothing stronger.
        let p = log_log_slope(&dts[..n_keep], &diffs[..n_keep]);
        assert_eq!(format!("{p:.4}"), want, "{diffs:?}");
    }
}

#[test]
fn a_nan_difference_says_so_rather_than_claiming_the_floor() {
    // A NaN is not a small number, and a note that calls it "below the floor"
    // would be a false statement in a gate log.
    let diffs = [1.0e-9, 1.25e-10, 1.5625e-11, f64::NAN, 1.0e-13];
    let scan = screen_rungs(&diffs, &RungScreen::default());
    assert_eq!(scan.verdict, Verdict::Fit { n_kept: 3, n_total: 5 });
    assert_eq!(scan.notes.len(), 1);
    assert!(scan.notes[0].contains("is NaN"), "{}", scan.notes[0]);
}
