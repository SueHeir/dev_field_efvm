#!/usr/bin/env python3
"""Unit tests for `tools/compare_audit_records.py`.

Run from the repository root (no pytest, no dependencies):

    python3 -I tools/test_compare_audit_records.py

The comparator is the instrument the audit's magnitudes are quoted from, so the
tests that matter most are the ones that pin down what it *refuses* to ignore.
A comparator with a generous ignore list reports "exact" for a benchmark whose
digits moved, which is precisely the failure this whole change exists to stop:

* `max_secs`, `steps`, `n` and every observable stay compared, because a run
  configuration or a step count that moved is itself a finding;
* only a short, named set of wall-clock and host columns is dropped, and the
  dropped names are reported;
* a numeric first row is not mistaken for a header, so no data row can name
  the columns to drop.

The second group of tests pins down the opposite refusal, added after the tool
mis-described `bench_billig_standoff`: when a leg STOPPED SOMEWHERE ELSE than
the committed record -- a different `stop_reason`, a different step count --
the comparator must report NOT COMPARABLE and must not call the resulting
numeric difference a defect. A wall-clock-capped case runs for the same
seconds on two machines, not the same steps.
"""

from __future__ import annotations

import importlib.util
import json
import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "cmp_audit", Path(__file__).resolve().parent / "compare_audit_records.py")
cmp_audit = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(cmp_audit)


def diff_json(a: dict, b: dict) -> cmp_audit.Diff:
    d = cmp_audit.Diff()
    cmp_audit.walk(a, b, d)
    return d


def diff_csv(text_a: str, text_b: str) -> cmp_audit.Diff:
    d = cmp_audit.Diff()
    with tempfile.TemporaryDirectory() as td:
        pa, pb = Path(td) / "a.csv", Path(td) / "b.csv"
        pa.write_text(text_a)
        pb.write_text(text_b)
        cmp_audit.compare_csv(pa, pb, d)
    return d


class TestClassify(unittest.TestCase):
    def test_no_difference_is_exact(self):
        self.assertEqual(cmp_audit.classify(0, 0.0), "exact")

    def test_below_threshold_is_roundoff(self):
        self.assertEqual(cmp_audit.classify(3, 1e-15), "roundoff")

    def test_above_threshold_is_material(self):
        self.assertEqual(cmp_audit.classify(3, 1e-6), "material")

    def test_all_differences_structural_is_schema_not_material(self):
        # A record that gained a field has identical digits. Calling that
        # "material" sends somebody to re-run a benchmark that is fine.
        self.assertEqual(cmp_audit.classify(2, 0.0, structural=2), "schema")

    def test_threshold_is_the_published_one(self):
        self.assertEqual(cmp_audit.ROUNDOFF_TOL, 1e-12)


class TestRelerr(unittest.TestCase):
    def test_equal_is_zero(self):
        self.assertEqual(cmp_audit.relerr(1.25, 1.25), 0.0)

    def test_both_zero_is_zero(self):
        self.assertEqual(cmp_audit.relerr(0.0, 0.0), 0.0)

    def test_nan_matches_nan(self):
        self.assertEqual(cmp_audit.relerr(float("nan"), float("nan")), 0.0)

    def test_sign_flip_is_order_one(self):
        self.assertAlmostEqual(cmp_audit.relerr(-1.0, 1.0), 2.0)

    def test_scaled_by_the_larger_magnitude(self):
        self.assertAlmostEqual(cmp_audit.relerr(1.0, 1.0 + 1e-9), 1e-9, places=15)


class TestJsonIgnores(unittest.TestCase):
    def test_host_and_wall_time_are_ignored(self):
        d = diff_json({"host": "mini-2", "wall_seconds": 1.0, "eps": 0.5},
                      {"host": "elizabeth-hpc", "wall_seconds": 9.0, "eps": 0.5})
        self.assertEqual(d.differing, 0)
        self.assertEqual(d.leaves, 1)

    def test_max_secs_is_NOT_ignored(self):
        # Run configuration is an input. If it moved, the cases are not the
        # same cases, and the comparison must say so rather than hide it.
        d = diff_json({"max_secs": 900.0}, {"max_secs": 600.0})
        self.assertEqual(d.differing, 1)

    def test_steps_is_NOT_ignored(self):
        d = diff_json({"steps": 2025}, {"steps": 2026})
        self.assertEqual(d.differing, 1)

    def test_a_missing_key_is_structural_not_silent(self):
        d = diff_json({"eps": 0.5}, {"eps": 0.5, "new_field": 3})
        self.assertEqual(d.differing, 1)
        self.assertEqual(len(d.structural), 1)

    def test_list_length_mismatch_is_structural(self):
        d = diff_json({"xs": [1, 2]}, {"xs": [1, 2, 3]})
        self.assertEqual(len(d.structural), 1)

    def test_string_mismatch_counts_as_structural(self):
        d = diff_json({"verdict": "PASS"}, {"verdict": "FAIL"})
        self.assertEqual(d.differing, 1)
        self.assertEqual(len(d.structural), 1)


class TestCsvColumnIgnores(unittest.TestCase):
    HEAD = "case,n,mode,steps,secs,observable\n"

    def test_a_secs_column_alone_does_not_make_a_run_differ(self):
        d = diff_csv(self.HEAD + "wedge,60,global,2025,4.4706,32.331893\n",
                     self.HEAD + "wedge,60,global,2025,9.9999,32.331893\n")
        self.assertEqual(d.differing, 0)
        self.assertEqual(d.ignored, {"secs"})

    def test_an_observable_change_is_still_caught(self):
        d = diff_csv(self.HEAD + "wedge,60,global,2025,4.4706,32.331893\n",
                     self.HEAD + "wedge,60,global,2025,4.4706,32.4\n")
        self.assertEqual(d.differing, 1)
        self.assertEqual(cmp_audit.classify(d.differing, d.worst), "material")

    def test_a_step_count_change_is_still_caught(self):
        d = diff_csv(self.HEAD + "wedge,60,global,2025,4.4706,32.331893\n",
                     self.HEAD + "wedge,60,global,1999,4.4706,32.331893\n")
        self.assertEqual(d.differing, 1)

    def test_nothing_is_ignored_when_there_is_no_header(self):
        # A numeric first row must not be read as a header: otherwise a data
        # row could name the columns to drop.
        d = diff_csv("1,2,3\n4,5,6\n", "1,2,3\n4,5,99\n")
        self.assertEqual(d.ignored, set())
        self.assertEqual(d.differing, 1)

    def test_ignore_needs_both_sides_to_agree_on_the_column(self):
        # If the two headers disagree, the schema changed; dropping a column
        # by position would then compare the wrong pairs silently.
        d = diff_csv("a,secs\n1,2\n", "a,eps\n1,3\n")
        self.assertEqual(d.ignored, set())
        self.assertGreaterEqual(d.differing, 1)

    def test_the_ignore_list_stays_small_and_is_only_time_or_host(self):
        allowed_substrings = ("sec", "wall", "elapsed", "cpu", "step", "host",
                              "arch", "time", "date")
        for name in cmp_audit.IGNORE_COLUMNS:
            self.assertTrue(any(s in name for s in allowed_substrings),
                            f"{name!r} is not obviously a timing or host column")
        self.assertLess(len(cmp_audit.IGNORE_COLUMNS), 20)

    def test_row_count_mismatch_is_reported(self):
        d = diff_csv(self.HEAD + "a,1,g,1,1,1\n", self.HEAD)
        self.assertTrue(any("row count" in s for s in d.structural))


class TestWholeFileComparison(unittest.TestCase):
    def test_unparsed_format_falls_back_to_bytes(self):
        with tempfile.TemporaryDirectory() as td:
            pa, pb = Path(td) / "a.dat", Path(td) / "b.dat"
            pa.write_bytes(b"\x00\x01")
            pb.write_bytes(b"\x00\x02")
            d = cmp_audit.compare_file(pa, pb)
        self.assertEqual(d.differing, 1)

    def test_json_records_compare_as_json(self):
        with tempfile.TemporaryDirectory() as td:
            pa, pb = Path(td) / "a.json", Path(td) / "b.json"
            pa.write_text(json.dumps({"eps": 1.0, "host": "x"}))
            pb.write_text(json.dumps({"eps": 1.0, "host": "y"}))
            d = cmp_audit.compare_file(pa, pb)
        self.assertEqual(d.differing, 0)

    def test_the_stamp_itself_is_never_a_record(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            (root / "records.provenance.json").write_text("{}")
            (root / "real.json").write_text("{}")
            self.assertEqual(sorted(cmp_audit.index(root)), ["real.json"])


class TestDeclaredFields(unittest.TestCase):
    """Reading the platform and stop-point a record declares, in every format."""

    def _write(self, name: str, text: str) -> Path:
        d = Path(self._td.name)
        p = d / name
        p.write_text(text)
        return p

    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        self.addCleanup(self._td.cleanup)

    def test_json_nested_fields_are_found(self):
        p = self._write("r.json", json.dumps(
            {"meta": {"arch": "aarch64"}, "cases": [{"stop_reason": "plateau"}]}))
        self.assertEqual(cmp_audit.declared(p, cmp_audit.PLATFORM_KEYS),
                         {"arch": {"aarch64"}})
        self.assertEqual(cmp_audit.declared(p, cmp_audit.STOP_KEYS),
                         {"stop_reason": {"plateau"}})

    def test_csv_comment_line_key_values_are_found(self):
        p = self._write("r.csv",
                        "# host=mini-2 target=aarch64-macos stop_reason=plateau\n"
                        "x,rho\n0.5,1.0\n")
        self.assertEqual(cmp_audit.declared(p, cmp_audit.PLATFORM_KEYS)["target"],
                         {"aarch64-macos"})
        self.assertEqual(cmp_audit.declared(p, cmp_audit.STOP_KEYS)["stop_reason"],
                         {"plateau"})

    def test_csv_named_columns_are_found(self):
        p = self._write("r.csv", "tag,arch,stop_reason\na,x86_64,wall_cap\n")
        self.assertEqual(cmp_audit.declared(p, cmp_audit.PLATFORM_KEYS)["arch"],
                         {"x86_64"})
        self.assertEqual(cmp_audit.declared(p, cmp_audit.STOP_KEYS)["stop_reason"],
                         {"wall_cap"})

    def test_a_field_absent_from_one_side_is_not_a_mismatch(self):
        """Only keys BOTH sides declare are compared, so adding `arch` to a
        record format later does not retroactively invalidate old legs."""
        a = self._write("a.json", json.dumps({"arch": "aarch64"}))
        b = self._write("b.json", json.dumps({"stop_reason": "plateau"}))
        plat, stop = cmp_audit.comparability({"r.json": a}, {"r.json": b},
                                             ["r.json"])
        self.assertEqual(plat, [])
        self.assertEqual(stop, [])


class TestComparability(unittest.TestCase):
    """The billig_standoff lesson, as assertions."""

    def setUp(self):
        self._td = tempfile.TemporaryDirectory()
        self.addCleanup(self._td.cleanup)
        self.d = Path(self._td.name)

    def _pair(self, a: dict, b: dict) -> tuple[list[str], list[str]]:
        pa, pb = self.d / "ca.json", self.d / "cb.json"
        pa.write_text(json.dumps(a))
        pb.write_text(json.dumps(b))
        return cmp_audit.comparability({"r.json": pa}, {"r.json": pb}, ["r.json"])

    def test_same_platform_same_stop_is_comparable(self):
        rec = {"arch": "x86_64", "stop_reason": "plateau", "steps": 100}
        plat, stop = self._pair(rec, dict(rec))
        self.assertEqual((plat, stop), ([], []))

    def test_differing_stop_reason_blocks_the_comparison(self):
        plat, stop = self._pair({"stop_reason": "plateau", "steps": 7925},
                                {"stop_reason": "wall_cap", "steps": 7707})
        self.assertEqual(plat, [])
        self.assertEqual(len(stop), 2)          # stop_reason AND steps
        self.assertIn("plateau", stop[0] + stop[1])
        self.assertIn("wall_cap", stop[0] + stop[1])

    def test_differing_arch_is_a_platform_note_not_a_stop_mismatch(self):
        plat, stop = self._pair({"arch": "aarch64", "stop_reason": "plateau"},
                                {"arch": "x86_64", "stop_reason": "plateau"})
        self.assertEqual(stop, [])
        self.assertEqual(len(plat), 1)
        self.assertIn("aarch64", plat[0])

    def test_platform_keys_are_still_ignored_as_digits(self):
        """The precheck must READ these fields without un-ignoring them: a
        differing `arch` must never count as a moved number."""
        for k in ("arch", "host", "target_triple"):
            self.assertIn(k, cmp_audit.IGNORE_KEYS)
            self.assertIn(k, cmp_audit.PLATFORM_KEYS)

    def test_a_steps_mismatch_alone_blocks_the_comparison(self):
        """`steps` stays a compared observable AND a comparability signal. A
        benchmark that ran 7707 steps instead of 7925 did not solve the same
        problem, whatever else agrees."""
        plat, stop = self._pair({"steps": 7925}, {"steps": 7707})
        self.assertEqual(plat, [])
        self.assertEqual(len(stop), 1)


class TestNaNHandling(unittest.TestCase):
    """A record that legitimately contains NaN must still compare equal to
    itself. bench_carbuncle's MUSCL cylinder cases diverge and record NaN;
    IEEE 754 says NaN != NaN, so without this the comparator reported 9486 of
    86370 values differing at a worst relative difference of 0.0."""

    def test_nan_equals_nan_in_a_scalar(self):
        d = diff_json({"standoff": float("nan")}, {"standoff": float("nan")})
        self.assertEqual(d.differing, 0)
        self.assertEqual(d.leaves, 1)

    def test_nan_equals_nan_in_a_nested_list(self):
        nan = float("nan")
        d = diff_json({"stagline": [[0.1, nan, nan], [0.2, nan, nan]]},
                      {"stagline": [[0.1, nan, nan], [0.2, nan, nan]]})
        self.assertEqual(d.differing, 0)

    def test_nan_against_a_number_is_still_a_difference(self):
        """The fix must not swallow a real change: a field that was NaN and is
        now finite (or the reverse) is exactly the kind of drift this audit
        exists to catch."""
        d = diff_json({"standoff": float("nan")}, {"standoff": 0.2875})
        self.assertEqual(d.differing, 1)
        d2 = diff_json({"standoff": 0.2875}, {"standoff": float("nan")})
        self.assertEqual(d2.differing, 1)

    def test_infinities_compare_equal_and_opposite_signs_do_not(self):
        inf = float("inf")
        self.assertEqual(diff_json({"N": inf}, {"N": inf}).differing, 0)
        self.assertEqual(diff_json({"N": inf}, {"N": -inf}).differing, 1)

    def test_nan_in_a_csv_cell_compares_equal(self):
        d = diff_csv("tag,standoff\na,nan\n", "tag,standoff\na,nan\n")
        self.assertEqual(d.differing, 0)


class TestCaseSubset(unittest.TestCase):
    """`--cases` must narrow the comparison WITHOUT hiding what it dropped.

    The feature exists because one wall-clock-capped case short-circuits a whole
    benchmark to NOT COMPARABLE and takes four reproducible cases down with it
    (`bench_billig_standoff`), and because a record directory that mixes two
    architectures cannot be compared by any single host (`bench_sedov_blast`).
    It is one `rm` away from being a way to make a stale benchmark look clean,
    so the tests below pin the disclosure, not just the filtering.
    """

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)
        self.committed = self.root / "committed"
        self.leg = self.root / "leg"
        for d in (self.committed, self.leg):
            d.mkdir()
        # `good` agrees on both sides; `capped` stopped somewhere else, which
        # without a subset voids the whole benchmark.
        for d, stop, steps in ((self.committed, "plateau", 7925),
                               (self.leg, "plateau", 7925)):
            (d / "case_good.json").write_text(json.dumps(
                {"stop_reason": stop, "steps": steps, "x": 1.25}))
        (self.committed / "case_capped.json").write_text(json.dumps(
            {"stop_reason": "plateau", "steps": 23050, "x": 2.5}))
        (self.leg / "case_capped.json").write_text(json.dumps(
            {"stop_reason": "wall_cap", "steps": 11010, "x": 2.1}))

    def run_cmp(self, *extra: str):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = cmp_audit.main(["--bench", "b", "--committed", str(self.committed),
                           "--leg-a", str(self.leg), *extra])
        return rc, buf.getvalue()

    def test_without_a_subset_one_capped_case_voids_the_benchmark(self):
        rc, out = self.run_cmp()
        self.assertEqual(rc, 0)
        self.assertIn("NOT COMPARABLE", out)

    def test_a_subset_recovers_the_verdict_for_the_comparable_cases(self):
        rc, out = self.run_cmp("--cases", "case_good")
        self.assertEqual(rc, 0)
        self.assertNotIn("NOT COMPARABLE", out)
        self.assertIn("LEG A ONLY", out)

    def test_the_subset_and_the_withheld_files_are_both_printed(self):
        _, out = self.run_cmp("--cases", "case_good")
        self.assertIn("SUBSET: comparing 1 of 2", out)
        self.assertIn("WITHHELD (1 file(s)): case_capped.json", out)

    def test_the_verdict_header_itself_names_the_subset(self):
        # A verdict gets quoted out of context into a document; the scope has to
        # travel with the line that carries the verdict.
        _, out = self.run_cmp("--cases", "case_good")
        header = [l for l in out.splitlines() if l.startswith("VERDICT")][0]
        self.assertIn("SUBSET", header)
        self.assertIn("WITHHELD", header)

    def test_a_subset_matching_nothing_is_an_error_not_a_vacuous_pass(self):
        rc, _ = self.run_cmp("--cases", "no_such_case")
        self.assertEqual(rc, 2)

    def test_an_unfiltered_run_names_no_subset(self):
        _, out = self.run_cmp()
        self.assertNotIn("SUBSET", out)


if __name__ == "__main__":
    unittest.main(verbosity=2)
