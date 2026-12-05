#!/usr/bin/env python3
"""Unit tests for `tools/record_declarations.py`.

Run from the repository root (no pytest, no network, no dependencies):

    python3 -I tools/test_record_declarations.py

The behaviour worth pinning is the PER-DIRECTORY mixing judgement, because
getting it wrong in either direction destroys the census's usefulness:

* call `bench_prandtl_meyer` mixed -- it commits `results/` on aarch64 beside
  `results_linux/` on x86_64, on purpose -- and the flag fires on the pattern
  the audit wants other benchmarks to copy, so a reader learns to ignore it;
* miss `bench_sedov_blast/out`, whose thirteen files in ONE directory split
  seven x86_64 to six aarch64, and the audit goes on believing a single host
  can settle that record set, which is the error this census exists to catch.

Spelling is the other trap: `aarch64`, `aarch64-macos` and `arm64-darwin` are
one machine described three ways, and counting them as three architectures would
flag everything.
"""

from __future__ import annotations

import importlib.util
import io
import json
import contextlib
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location(
    "rd", ROOT / "tools" / "record_declarations.py")
rd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rd)


def run(examples: Path, *extra: str) -> str:
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = rd.main(["--examples-dir", str(examples), *extra])
    assert rc == 0, f"census exited {rc}"
    return buf.getvalue()


def write_case(path: Path, arch: str, host: str = "h", stop: str = "done") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(
        {"arch": arch, "host": host, "stop_reason": stop, "value": 1.0}))


class TestFamily(unittest.TestCase):
    def test_arm_spellings_are_one_family(self):
        for s in ("aarch64", "aarch64-macos", "arm64-darwin", "ARM64"):
            self.assertEqual(rd.family(s), "aarch64", s)

    def test_intel_spellings_are_one_family(self):
        for s in ("x86_64", "x86_64-unknown-linux-gnu", "amd64"):
            self.assertEqual(rd.family(s), "x86_64", s)

    def test_an_unknown_spelling_is_kept_verbatim_not_guessed(self):
        # Guessing here would silently merge a genuinely new architecture into
        # one of the two we know about, which is how a mix stops being visible.
        self.assertEqual(rd.family("riscv64"), "riscv64")


class TestPerDirectoryMixing(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.ex = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)

    def test_one_directory_with_two_architectures_is_flagged(self):
        d = self.ex / "bench_mixed" / "out"
        write_case(d / "a.json", "x86_64")
        write_case(d / "b.json", "aarch64")
        out = run(self.ex)
        self.assertIn("MIXED ARCHITECTURE IN ONE DIRECTORY", out)
        self.assertIn("bench_mixed/out", out)

    def test_two_single_architecture_directories_are_not_flagged(self):
        write_case(self.ex / "bench_split" / "results" / "a.json", "aarch64")
        write_case(self.ex / "bench_split" / "results_linux" / "a.json", "x86_64")
        out = run(self.ex)
        self.assertNotIn("MIXED ARCHITECTURE IN ONE DIRECTORY", out)
        self.assertIn("separate directories", out)

    def test_one_architecture_spelled_two_ways_is_not_a_mix(self):
        d = self.ex / "bench_spelling" / "out"
        write_case(d / "a.json", "aarch64")
        write_case(d / "b.json", "aarch64-macos")
        out = run(self.ex)
        self.assertNotIn("MIXED ARCHITECTURE", out)
        self.assertNotIn("separate directories", out)

    def test_undeclared_files_are_counted_not_treated_as_an_architecture(self):
        d = self.ex / "bench_silent" / "out"
        write_case(d / "a.json", "aarch64")
        (d / "b.json").write_text(json.dumps({"value": 2.0}))
        out = run(self.ex)
        self.assertNotIn("MIXED ARCHITECTURE", out)
        self.assertIn("1 of 2 file(s) declare NO architecture", out)

    def test_stop_reasons_are_reported_so_a_wall_cap_is_visible(self):
        d = self.ex / "bench_capped" / "out"
        write_case(d / "a.json", "aarch64", stop="plateau")
        write_case(d / "b.json", "aarch64", stop="wall_cap")
        out = run(self.ex)
        self.assertIn("wall_cap", out)
        self.assertIn("plateau", out)

    def test_a_bench_with_no_records_says_so_rather_than_passing_silently(self):
        (self.ex / "bench_empty").mkdir(parents=True)
        self.assertIn("no committed record files", run(self.ex))

    def test_the_provenance_stamp_is_not_itself_a_record(self):
        # records.provenance.json carries the stamp's own `commit`/fingerprint,
        # not a measurement, and counting it would add a phantom record file to
        # every benchmark in the census.
        d = self.ex / "bench_stamped"
        write_case(d / "out" / "a.json", "aarch64")
        (d / "records.provenance.json").write_text(json.dumps({"bench": "x"}))
        self.assertIn("1 record file(s)", run(self.ex))

    def test_csv_comment_provenance_is_read_as_well_as_json(self):
        # Several benchmarks here declare provenance only in a `# key=value`
        # CSV header comment; a census that read JSON alone would call those
        # record sets undeclared and send a leg to the wrong architecture.
        d = self.ex / "bench_csv" / "out"
        d.mkdir(parents=True)
        (d / "a.csv").write_text("# host=mac arch=aarch64 stop_reason=plateau\n"
                                 "x,y\n1,2\n")
        out = run(self.ex)
        self.assertIn("aarch64", out)
        self.assertNotIn("declare NO architecture", out)


class TestRealRepository(unittest.TestCase):
    """The census has to agree with the audit document about the real tree."""

    def test_exactly_one_committed_directory_mixes_architectures(self):
        out = run(ROOT / "examples")
        flagged = [l for l in out.splitlines()
                   if "MIXED ARCHITECTURE IN ONE DIRECTORY" in l]
        self.assertEqual(len(flagged), 1, out)
        self.assertIn("bench_sedov_blast", flagged[0])


if __name__ == "__main__":
    unittest.main(verbosity=1)
