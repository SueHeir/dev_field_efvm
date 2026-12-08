#!/usr/bin/env python3
"""Unit tests for `_sweeplib.convergence`.

Run from the repository root (no pytest, no numpy, no network):

    python3 -I examples/_sweeplib/test_convergence.py

The three tests this module exists for are a **planted exponent** that the fit
must recover, a **saturated** ladder that must be discarded, and a ladder that
**stalls above the floor** and must FAIL. The last two are the pair
`bench_stokes_first`'s predecessor rule could not tell apart, which is what cost
that benchmark its gate 2.

The same three cases, with the same numbers, are tested against the Rust mirror
in `crates/field_efvm_diag/tests/convergence.rs`. Change a rule in one and the other
fails -- on purpose: the two are independent implementations of one written-down
rule, and the tests are what holds them to the same rule.
"""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from _sweeplib import convergence as cv  # noqa: E402


# ── restrict ─────────────────────────────────────────────────────────────────
class TestRestrict(unittest.TestCase):
    def test_block_averages_in_exact_blocks(self):
        fine = [1.0, 3.0, 5.0, 7.0, 9.0, 11.0]
        self.assertEqual(cv.restrict(fine, 3), [2.0, 6.0, 10.0])
        self.assertEqual(cv.restrict(fine, 2), [3.0, 9.0])
        self.assertEqual(cv.restrict(fine, 6), fine)

    def test_is_conservative(self):
        n_fine = 6400
        fine = [1.0 + math.sin(7.0 * (i + 0.5) / n_fine) for i in range(n_fine)]
        mass_fine = math.fsum(fine) / n_fine
        for n_coarse in (200, 400, 800, 1600, 3200):
            coarse = cv.restrict(fine, n_coarse)
            mass_coarse = math.fsum(coarse) / n_coarse
            self.assertLess(abs(mass_coarse - mass_fine), 1e-14 * abs(mass_fine), n_coarse)

    def test_of_a_linear_field_is_exact(self):
        # The cell average of a linear field is its centre value, so the block
        # average of a linear field is the linear field on the coarse grid.
        # This is the property that makes the comparison interpolation-free.
        fine = [float(2 * i + 1) for i in range(1024)]
        self.assertEqual(cv.restrict(fine, 256), [float(8 * i + 4) for i in range(256)])

    def test_refuses_an_indivisible_ladder(self):
        with self.assertRaises(ValueError) as cm:
            cv.restrict([1.0] * 1000, 300)
        self.assertIn("not an integer multiple", str(cm.exception))
        with self.assertRaises(ValueError):
            cv.restrict([1.0] * 1000, 0)
        self.assertEqual(len(cv.restrict([1.0] * 1000, 250)), 250)

    def test_agrees_with_the_rust_mirrors_committed_example(self):
        # bench_shu_osher's ladder shape: 6400 -> every level, no remainder.
        fine = [float(i) for i in range(6400)]
        for n in (200, 400, 800, 1600, 3200, 6400):
            self.assertEqual(len(cv.restrict(fine, n)), n)


# ── the two error norms ──────────────────────────────────────────────────────
class TestNorms(unittest.TestCase):
    A = [1.0, 2.0, 3.0, 4.0]
    B = [1.5, 1.5, 3.5, 3.5]

    def test_l1_error_is_the_domain_integral(self):
        self.assertEqual(cv.l1_error(self.A, self.B, 0.25), 0.5)
        self.assertEqual(cv.l1_error(self.A, self.A, 0.25), 0.0)

    def test_frac_error_is_l1_over_the_domain_length(self):
        self.assertEqual(cv.frac_error(self.A, self.B), 0.5)
        self.assertAlmostEqual(
            cv.frac_error(self.A, self.B),
            cv.l1_error(self.A, self.B, 1.0 / len(self.A)),
            delta=1e-16,
        )

    def test_refuse_mismatched_grids(self):
        with self.assertRaises(ValueError):
            cv.l1_error([1.0, 2.0], [1.0], 1.0)
        with self.assertRaises(ValueError):
            cv.frac_error([1.0, 2.0], [1.0])
        with self.assertRaises(ValueError):
            cv.frac_error([], [])


# ── the log-log fit ──────────────────────────────────────────────────────────
class TestFit(unittest.TestCase):
    def test_log_log_slope_recovers_a_planted_exponent(self):
        """bench_low_mach's own test, kept verbatim."""
        xs = [0.3, 0.1, 0.03, 0.01, 0.003]
        for p in (1.0, 2.0, -1.0):
            ys = [3.7 * x ** p for x in xs]
            self.assertLess(abs(cv.log_log_slope(xs, ys) - p), 1e-10, p)

    def test_fitted_order_recovers_a_planted_order(self):
        ns = [200, 400, 800, 1600, 3200, 6400]
        for p in (1.0, 2.0, 3.0, 0.5):
            errs = [0.37 * n ** -p for n in ns]
            self.assertLess(abs(cv.fitted_order(ns, errs) - p), 1e-12, p)

    def test_fitted_order_is_minus_the_slope_against_n(self):
        ns = [200, 400, 800, 1600]
        errs = [4.631186e-1, 3.706505e-1, 2.415918e-1, 1.036373e-1]
        self.assertEqual(
            cv.fitted_order(ns, errs),
            -cv.log_log_slope([float(n) for n in ns], errs),
        )

    def test_fit_slope_is_log_log_slope(self):
        """bench_stokes_first's name must mean exactly the same thing."""
        self.assertIs(cv.fit_slope, cv.log_log_slope)

    def test_a_diverging_ladder_reports_a_negative_order(self):
        self.assertLess(abs(cv.fitted_order([100, 200, 400], [1e-3, 2e-3, 4e-3]) + 1.0), 1e-12)

    def test_refuses_a_zero_error(self):
        # Two identical ladder levels give a zero difference; log(0) would read
        # downstream as an infinitely good order.
        with self.assertRaises(ValueError):
            cv.log_log_slope([1.0, 2.0, 4.0], [1e-3, 0.0, 1e-4])
        with self.assertRaises(ValueError):
            cv.log_log_slope([1.0, 2.0, 4.0], [1e-3, -1e-4, 1e-5])

    def test_refuses_a_one_point_ladder(self):
        with self.assertRaises(ValueError):
            cv.log_log_slope([1.0], [1.0])

    def test_reproduces_bench_shu_oshers_committed_three_level_order(self):
        """The committed digit, straight out of that benchmark's gate log.

        `out/gate.log`, G2: `muscl_minmod: three-level fitted order p = 0.469`,
        from L1 = 4.631186e-1, 3.706505e-1, 2.415918e-1 at N = 200, 400, 800.
        """
        p = cv.fitted_order([200, 400, 800], [4.631186e-1, 3.706505e-1, 2.415918e-1])
        self.assertEqual(f"{p:.3f}", "0.469")


# ── the per-rung screen: the three cases that matter ─────────────────────────
class TestScreen(unittest.TestCase):
    def test_a_clean_ladder_keeps_every_rung(self):
        diffs = [1.0e-4 / 8.0 ** k for k in range(5)]
        scan = cv.screen_rungs(diffs)
        self.assertEqual(scan.verdict, "fit")
        self.assertEqual((scan.n_kept, scan.n_total), (5, 5))
        self.assertEqual(scan.notes, [])
        self.assertIsNone(scan.stall)
        dts = [1.0 / 2.0 ** k for k in range(5)]
        self.assertLess(abs(cv.log_log_slope(dts, diffs) - 3.0), 1e-12)

    def test_a_saturated_ladder_is_discarded(self):
        """Three real rungs decaying by 8, then the difference parks on the floor."""
        diffs = [1.0e-9, 1.25e-10, 1.5625e-11, 9.0e-13, 8.5e-13, 8.7e-13]
        scan = cv.screen_rungs(diffs)
        self.assertEqual(scan.verdict, "fit")
        self.assertEqual((scan.n_kept, scan.n_total), (3, 6))
        self.assertEqual(len(scan.notes), 1)
        self.assertIn("rung 4 discarded", scan.notes[0])
        self.assertIn("every finer rung", scan.notes[0])
        self.assertIsNone(scan.stall, "saturation is not a stall")
        # The retained part recovers the planted order; the whole ladder does not.
        dts = [1.0 / 2.0 ** k for k in range(6)]
        self.assertLess(abs(cv.log_log_slope(dts[:3], diffs[:3]) - 3.0), 1e-12)
        self.assertLess(
            cv.log_log_slope(dts, diffs), 2.70,
            "fitting the floor must drag the order below bench_stokes_first's band",
        )

    def test_a_ladder_that_stalls_above_the_floor_fails_and_is_not_discarded(self):
        """1e-5 is five orders of magnitude above the 1e-12 floor."""
        diffs = [1.0e-4, 1.25e-5, 1.0e-5, 9.0e-6]
        scan = cv.screen_rungs(diffs)
        self.assertEqual(scan.verdict, "stall")
        self.assertEqual(scan.n_kept, 2)
        self.assertEqual(scan.notes, [], "a stall must not be reported as a discard")
        self.assertFalse(scan.is_fit, "a stalled ladder must never be fitted")
        self.assertIsNotNone(scan.stall)
        self.assertIn("ABOVE the floor", scan.stall)
        self.assertIn("not round-off", scan.stall)
        self.assertIn("1.250", scan.stall)

    def test_the_floor_is_tested_before_the_ratio(self):
        # A rung below the floor whose ratio is also bad must read as
        # saturation, not as a stall: a saturated difference stops decaying by
        # construction, so without this ordering every saturated ladder would
        # be reported as a convergence failure.
        scan = cv.screen_rungs([1.0e-4, 1.0e-13, 1.0e-13])
        self.assertEqual(scan.verdict, "too-few-rungs")
        self.assertEqual(scan.n_kept, 1)
        self.assertIsNone(scan.stall)

    def test_too_few_surviving_rungs_is_withheld_not_failed(self):
        scan = cv.screen_rungs([1.0e-4, 1.25e-5, 1.0e-13, 1.0e-13])
        self.assertEqual(scan.verdict, "too-few-rungs")
        self.assertEqual((scan.n_kept, scan.n_total), (2, 4))
        self.assertFalse(scan.is_fit)

    def test_a_nonpositive_difference_reads_as_the_floor(self):
        scan = cv.screen_rungs([1.0e-9, 1.25e-10, 1.5625e-11, 0.0])
        self.assertEqual(scan.verdict, "fit")
        self.assertEqual(scan.n_kept, 3)
        self.assertEqual(len(scan.notes), 1)

    def test_a_nan_difference_says_so_rather_than_claiming_the_floor(self):
        # A NaN is not a small number, and a note that calls it "below the
        # floor" would be a false statement in a gate log.
        scan = cv.screen_rungs([1.0e-9, 1.25e-10, 1.5625e-11, float("nan"), 1.0e-13])
        self.assertEqual(scan.verdict, "fit")
        self.assertEqual(scan.n_kept, 3)
        self.assertEqual(len(scan.notes), 1)
        self.assertIn("is NaN", scan.notes[0])

    def test_the_screen_cannot_manufacture_a_pass(self):
        diffs = [1.0e-4 / (cv.RATIO_MIN * 1.001) ** k for k in range(5)]
        scan = cv.screen_rungs(diffs)
        self.assertEqual(scan.verdict, "fit")
        dts = [1.0 / 2.0 ** k for k in range(5)]
        self.assertLess(cv.log_log_slope(dts, diffs), 2.70)

    def test_the_thresholds_are_overridable_per_benchmark(self):
        diffs = [1.0e-4 / 2.0 ** k for k in range(4)]
        self.assertEqual(cv.screen_rungs(diffs).verdict, "stall")
        own = cv.RungScreen(ratio_min=1.8)
        self.assertEqual(cv.screen_rungs(diffs, own).verdict, "fit")

    def test_the_declared_defaults_are_bench_stokes_firsts(self):
        self.assertEqual(cv.NOISE_FLOOR, 1.0e-12)
        self.assertEqual(cv.RATIO_MIN, 4.0)
        self.assertEqual(cv.MIN_RUNGS, 3)
        s = cv.RungScreen()
        self.assertEqual((s.noise_floor, s.ratio_min, s.min_rungs), (1.0e-12, 4.0, 3))

    def test_unpacks_as_the_harvested_three_tuple(self):
        """The switch-over shim: bench_stokes_first's call site is unchanged."""
        n_keep, notes, stall = cv.screen_rungs([1.0e-9, 1.25e-10, 1.5625e-11, 9.0e-13])
        self.assertEqual(n_keep, 3)
        self.assertEqual(len(notes), 1)
        self.assertIsNone(stall)


if __name__ == "__main__":
    unittest.main(verbosity=2)
