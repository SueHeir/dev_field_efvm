#!/usr/bin/env python3
"""Unit tests for `_sweeplib.provenance`.

Run from the repository root (no pytest, no network, no dependencies):

    python3 -I examples/_sweeplib/test_provenance.py

Every test builds a throwaway git repository in a temporary directory with the
shape this module cares about -- `crates/`, `Cargo.toml`, `Cargo.lock`, an
`examples/bench_x/` with sources and records -- and then re-enacts the §7.4
defect on it: produce records at one commit, change `crates/` on another, merge
the first into the second, and assert that the stamp notices.

The tests that matter most are the *negative* ones. A drift detector that fires
on everything is as useless as one that fires on nothing: the reason
`bench_stokes_first` fingerprints paths rather than the commit id is that a
README fix must not look like drift, so "a documentation commit does not move
the fingerprint" is a required behaviour and has a test.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from _sweeplib import provenance as prov  # noqa: E402


def sh(cwd: Path, *args: str) -> str:
    p = subprocess.run(args, cwd=str(cwd), text=True, capture_output=True)
    if p.returncode != 0:
        raise AssertionError(f"{' '.join(args)} failed in {cwd}: {p.stderr}")
    return p.stdout.strip()


class Fixture(unittest.TestCase):
    """A miniature repository with one benchmark that commits records."""

    def setUp(self) -> None:
        # Deliberately NOT /tmp: on elizabeth-hpc /tmp is tmpfs (RAM).
        base = os.environ.get("TMPDIR") or str(Path.home() / "scratch")
        Path(base).mkdir(parents=True, exist_ok=True)
        self._td = tempfile.TemporaryDirectory(dir=base, prefix="prov-test-")
        self.root = Path(self._td.name) / "repo"
        self.root.mkdir()
        r = self.root
        sh(r, "git", "init", "-q", "-b", "main")
        sh(r, "git", "config", "user.email", "t@example.invalid")
        sh(r, "git", "config", "user.name", "T")
        sh(r, "git", "config", "commit.gpgsign", "false")
        (r / "crates" / "cfd_solver" / "src").mkdir(parents=True)
        (r / "crates" / "cfd_solver" / "src" / "lib.rs").write_text("pub fn flux() -> f64 { 1.0 }\n")
        (r / "Cargo.toml").write_text("[workspace]\n")
        (r / "Cargo.lock").write_text("# lock v1\n")
        self.bench_dir = "examples/bench_x"
        b = r / self.bench_dir
        (b / "data").mkdir(parents=True)
        (b / "main.rs").write_text("fn main() {}\n")
        (b / "common.rs").write_text("pub const N: usize = 1;\n")
        (b / "README.md").write_text("# bench_x\n")
        (b / "data" / "case_a.json").write_text('{"l2": 1.0e-3}\n')
        (b / "data" / "case_a.csv").write_text("x,y\n0,1\n")
        (b / "reference" / "exact.csv").parent.mkdir()
        (b / "reference" / "exact.csv").write_text("x,y\n0,1\n")
        self.commit("initial, with records")

    def tearDown(self) -> None:
        self._td.cleanup()

    def commit(self, msg: str) -> str:
        sh(self.root, "git", "add", "-A")
        sh(self.root, "git", "commit", "-q", "-m", msg)
        return sh(self.root, "git", "rev-parse", "HEAD")

    def stamp(self, **kw) -> dict:
        kw.setdefault("records", prov.record_files(self.root, self.bench_dir))
        return prov.write_provenance(
            self.root / self.bench_dir / prov.STAMP_NAME,
            self.root, self.bench_dir, **kw)


class TestSourcePaths(Fixture):
    def test_includes_crates_manifests_and_own_rs_only(self):
        paths = prov.bench_source_paths(self.root, self.bench_dir)
        self.assertEqual(
            paths,
            ["crates", "Cargo.toml", "Cargo.lock",
             "examples/bench_x/common.rs", "examples/bench_x/main.rs"])

    def test_readme_and_records_are_not_source(self):
        paths = prov.bench_source_paths(self.root, self.bench_dir)
        self.assertNotIn("examples/bench_x/README.md", paths)
        self.assertNotIn("examples/bench_x/data/case_a.json", paths)

    def test_extra_paths_are_added_once_and_sorted(self):
        paths = prov.bench_source_paths(
            self.root, self.bench_dir,
            extra=["examples/shared/driver.rs", "crates"])
        self.assertEqual(paths.count("crates"), 1)
        self.assertIn("examples/shared/driver.rs", paths)

    def test_untracked_rs_is_not_fingerprinted(self):
        (self.root / self.bench_dir / "scratch.rs").write_text("// not committed\n")
        self.assertNotIn("examples/bench_x/scratch.rs",
                         prov.bench_source_paths(self.root, self.bench_dir))

    def test_sources_come_from_the_revision_not_the_worktree(self):
        first = sh(self.root, "git", "rev-parse", "HEAD")
        (self.root / self.bench_dir / "extra.rs").write_text("fn q() {}\n")
        self.commit("add a second driver source")
        self.assertIn("examples/bench_x/extra.rs",
                      prov.bench_source_paths(self.root, self.bench_dir, rev="HEAD"))
        self.assertNotIn("examples/bench_x/extra.rs",
                         prov.bench_source_paths(self.root, self.bench_dir, rev=first))


class TestRecordFiles(Fixture):
    def test_finds_json_and_csv_under_the_bench(self):
        self.assertEqual(prov.record_files(self.root, self.bench_dir),
                         ["examples/bench_x/data/case_a.csv",
                          "examples/bench_x/data/case_a.json"])

    def test_reference_data_is_not_a_record(self):
        self.assertNotIn("examples/bench_x/reference/exact.csv",
                         prov.record_files(self.root, self.bench_dir))

    def test_the_stamp_is_not_its_own_record(self):
        self.stamp()
        self.commit("stamp it")
        self.assertNotIn(f"{self.bench_dir}/{prov.STAMP_NAME}",
                         prov.record_files(self.root, self.bench_dir))


class TestFingerprint(Fixture):
    def test_fingerprint_is_object_ids_not_paths(self):
        fp = prov.tree_fingerprint(
            self.root, prov.bench_source_paths(self.root, self.bench_dir))
        self.assertEqual(len(fp), 5)
        for oid in fp.values():
            self.assertRegex(oid, r"^[0-9a-f]{40}$|^[0-9a-f]{64}$")

    def test_absent_path_is_omitted_not_empty(self):
        fp = prov.tree_fingerprint(self.root, ["crates", "does/not/exist"])
        self.assertIn("crates", fp)
        self.assertNotIn("does/not/exist", fp)

    def test_crates_is_one_id_over_the_whole_tree(self):
        before = prov.tree_fingerprint(self.root, ["crates"])["crates"]
        (self.root / "crates" / "cfd_solver" / "src" / "lib.rs").write_text(
            "pub fn flux() -> f64 { 2.0 }\n")
        self.commit("rework the flux")
        after = prov.tree_fingerprint(self.root, ["crates"])["crates"]
        self.assertNotEqual(before, after)

    def test_dirty_is_reported_for_head_and_never_for_a_revision(self):
        clean = prov.repo_commit(self.root, ["crates"], "HEAD")
        self.assertFalse(clean["dirty"])
        (self.root / "crates" / "cfd_solver" / "src" / "lib.rs").write_text("// edited\n")
        self.assertTrue(prov.repo_commit(self.root, ["crates"], "HEAD")["dirty"])
        old = sh(self.root, "git", "rev-parse", "HEAD")
        self.assertFalse(prov.repo_commit(self.root, ["crates"], old)["dirty"])


class TestDrift(Fixture):
    def test_unchanged_tree_does_not_drift(self):
        drift = prov.check_provenance(self.root, self.stamp())
        self.assertTrue(drift.ok)
        self.assertIn("UNCHANGED", drift.message())

    def test_a_documentation_commit_does_not_drift(self):
        """The whole reason the commit id is not the fingerprint."""
        s = self.stamp()
        (self.root / self.bench_dir / "README.md").write_text("# bench_x\n\nProse.\n")
        (self.root / "docs").mkdir()
        (self.root / "docs" / "notes.md").write_text("notes\n")
        self.commit("documentation only")
        drift = prov.check_provenance(self.root, s)
        self.assertTrue(drift.ok, drift.moved)

    def test_a_record_rewrite_does_not_drift(self):
        """Re-running the benchmark on an unchanged tree is not drift."""
        s = self.stamp()
        (self.root / self.bench_dir / "data" / "case_a.json").write_text('{"l2": 1.1e-3}\n')
        self.commit("re-run on the same tree")
        self.assertTrue(prov.check_provenance(self.root, s).ok)

    def test_a_crate_change_drifts_even_when_the_bench_is_untouched(self):
        s = self.stamp()
        (self.root / "crates" / "cfd_solver" / "src" / "lib.rs").write_text(
            "pub fn flux() -> f64 { 2.0 }\n")
        self.commit("the conservative viscous energy flux, so to speak")
        drift = prov.check_provenance(self.root, s)
        self.assertFalse(drift.ok)
        self.assertEqual(drift.moved, ["crates"])
        self.assertIn("MOVED", drift.message())

    def test_a_lockfile_bump_drifts(self):
        s = self.stamp()
        (self.root / "Cargo.lock").write_text("# lock v2\n")
        self.commit("bump the FIELD pin")
        self.assertEqual(prov.check_provenance(self.root, s).moved, ["Cargo.lock"])

    def test_a_driver_change_drifts(self):
        s = self.stamp()
        (self.root / self.bench_dir / "main.rs").write_text("fn main() { /* n=2 */ }\n")
        self.commit("change the case")
        self.assertEqual(prov.check_provenance(self.root, s).moved,
                         ["examples/bench_x/main.rs"])

    def test_a_new_driver_source_drifts(self):
        """Appearance counts: a source the stamp never saw can move a digit."""
        s = self.stamp()
        (self.root / self.bench_dir / "limiter.rs").write_text("pub fn f() {}\n")
        self.commit("add a source file")
        self.assertEqual(prov.check_provenance(self.root, s).moved,
                         ["examples/bench_x/limiter.rs"])

    def test_a_deleted_source_drifts(self):
        s = self.stamp()
        sh(self.root, "git", "rm", "-q", f"{self.bench_dir}/common.rs")
        self.commit("fold common.rs into main.rs")
        self.assertEqual(prov.check_provenance(self.root, s).moved,
                         ["examples/bench_x/common.rs"])

    def test_dirty_then_is_surfaced(self):
        (self.root / "crates" / "cfd_solver" / "src" / "lib.rs").write_text("// uncommitted\n")
        s = self.stamp()
        self.assertTrue(s["dirty"])
        self.assertIn("DIRTY TREE", prov.check_provenance(self.root, s).message())


class TestTheStokesDefect(Fixture):
    """Re-enact §7.4: records made on a branch, merged after main moved.

    The commit id of the merge is not the tree the numbers came from, and that
    is exactly what made the original invalidation invisible.
    """

    def _reenact(self) -> tuple[str, str]:
        base = sh(self.root, "git", "rev-parse", "HEAD")
        # branch: produce the records
        sh(self.root, "git", "checkout", "-q", "-b", "bench-branch")
        (self.root / self.bench_dir / "data" / "case_a.json").write_text(
            '{"l2": 2.290825e-10}\n')
        produced = self.commit("produce the records on the branch")
        # main: rework crates underneath them
        sh(self.root, "git", "checkout", "-q", "main")
        (self.root / "crates" / "cfd_solver" / "src" / "lib.rs").write_text(
            "pub fn flux() -> f64 { 2.0 }  // one conservative viscous energy flux\n")
        self.commit("rework cfd_solver on main")
        sh(self.root, "git", "merge", "-q", "--no-ff", "-m",
           "fleet: bench-x (agent-reviewed)", "bench-branch")
        self.assertNotEqual(base, produced)
        return produced, sh(self.root, "git", "rev-parse", "HEAD")

    def test_produced_at_finds_the_branch_commit_not_the_merge(self):
        produced, merge = self._reenact()
        records = prov.record_files(self.root, self.bench_dir)
        self.assertEqual(prov.produced_at(self.root, records), produced)
        self.assertEqual(prov.landed_at(self.root, records), merge)

    def test_stamping_at_the_merge_would_hide_the_drift(self):
        """Why `--rev auto` exists, stated as an assertion."""
        produced, merge = self._reenact()
        honest = self.stamp(rev=produced)
        self.assertFalse(prov.check_provenance(self.root, honest).ok)
        self.assertEqual(prov.check_provenance(self.root, honest).moved, ["crates"])
        dishonest = self.stamp(rev=merge)
        self.assertTrue(prov.check_provenance(self.root, dishonest).ok)

    def test_the_merge_window_is_visible_from_history_alone(self):
        produced, merge = self._reenact()
        paths = prov.bench_source_paths(self.root, self.bench_dir, rev=produced)
        at_produced = prov.tree_fingerprint(self.root, paths, produced)
        at_landed = prov.tree_fingerprint(self.root, paths, merge)
        self.assertNotEqual(at_produced["crates"], at_landed["crates"])


class TestStampIO(Fixture):
    def test_roundtrip(self):
        written = self.stamp(note="ran it", reproduces="verified")
        read = prov.load_provenance(self.root / self.bench_dir / prov.STAMP_NAME)
        self.assertEqual(read["fingerprint"], written["fingerprint"])
        self.assertEqual(read["reproduces"], "verified")
        self.assertEqual(read["bench"], "bench_x")
        self.assertEqual(read["note"], "ran it")

    def test_stamp_is_deterministic(self):
        a = json.dumps(self.stamp(), sort_keys=True)
        b = json.dumps(self.stamp(), sort_keys=True)
        self.assertEqual(a, b)

    def test_records_are_fingerprinted_too(self):
        s = self.stamp()
        self.assertEqual(sorted(s["records"]),
                         ["examples/bench_x/data/case_a.csv",
                          "examples/bench_x/data/case_a.json"])

    def test_unknown_reproduces_status_is_refused(self):
        with self.assertRaises(prov.ProvenanceError):
            self.stamp(reproduces="probably-fine")

    def test_bad_json_is_refused(self):
        p = self.root / self.bench_dir / prov.STAMP_NAME
        p.write_text("{not json")
        with self.assertRaises(prov.ProvenanceError):
            prov.load_provenance(p)

    def test_future_stamp_version_is_refused_not_ignored(self):
        p = self.root / self.bench_dir / prov.STAMP_NAME
        self.stamp()
        s = json.loads(p.read_text())
        s["stamp_version"] = prov.STAMP_VERSION + 1
        p.write_text(json.dumps(s))
        with self.assertRaises(prov.ProvenanceError):
            prov.load_provenance(p)

    def test_fingerprintless_stamp_is_refused(self):
        p = self.root / self.bench_dir / prov.STAMP_NAME
        p.write_text(json.dumps({"stamp_version": prov.STAMP_VERSION,
                                 "fingerprint": {}, "source_paths": ["crates"]}))
        with self.assertRaises(prov.ProvenanceError):
            prov.load_provenance(p)

    def test_missing_stamp_is_refused(self):
        with self.assertRaises(prov.ProvenanceError):
            prov.load_provenance(self.root / "nope.json")


class TestGitFailureHandling(Fixture):
    def test_check_in_a_tree_with_no_git_does_not_crash(self):
        """An export (`git archive`) has no `.git`; the verdict must still come."""
        s = self.stamp()
        export = Path(self._td.name) / "export"
        export.mkdir()
        drift = prov.check_provenance(export, s)
        # Every path is unresolvable there, so everything reads as moved. That is
        # the safe direction: unknown provenance is not "provenance ok".
        self.assertFalse(drift.ok)

    def test_check_true_raises_instead_of_returning_empty(self):
        with self.assertRaises(prov.ProvenanceError):
            prov.git(self.root, "rev-parse", "not-a-ref", check=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)
