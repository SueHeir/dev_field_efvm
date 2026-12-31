#!/usr/bin/env python3
"""Standard-library integration tests for `examples/_sweeplib/sweeplib.py`.

Stubs only the remote Mac transport (`sweeplib.MAC_RUN`) inside a temporary
workspace so the real `Sweep` driver, shell wrapper, per-case JSON pull, stub
generation, and `classify()` logic run end to end without touching the real
fleet scheduler or any unrelated process.
"""

from __future__ import annotations

import contextlib
import csv
import importlib.util
import io
import json
import os
import re
import shlex
import shutil
import signal
import stat
import subprocess
import sys
import tempfile
import textwrap
import threading
import time
import tomllib
import unittest
from pathlib import Path
from unittest import mock

_SWEEPLIB_DIR = Path(__file__).resolve().parent
if str(_SWEEPLIB_DIR) not in sys.path:
    sys.path.insert(0, str(_SWEEPLIB_DIR))

import sweeplib  # noqa: E402
from sweeplib import (  # noqa: E402
    Case,
    FAIL,
    NO_RESULT,
    PASS,
    Sweep,
    WITHHELD,
    classify,
)


# A copy made by mac-run has no `.git`. The tests that ask git are skipped there, but
# never in CI: `TestGitIsThere` fails if CI has no `.git`.
_HAS_GIT = (_SWEEPLIB_DIR.parents[1] / ".git").exists()
needs_git = unittest.skipUnless(
    _HAS_GIT, "asks git, and this copy has no .git (mac-run leaves it out)")


def _python_shebang() -> str:
    exe = sys.executable
    if exe and len(exe) < 100 and " " not in exe:
        return f"#!{exe}\n"
    return "#!/usr/bin/env python3\n"


def _write_executable(path: Path, body: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(_python_shebang() + textwrap.dedent(body).lstrip())
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


_FAKE_MAC_RUN_BODY = """
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path


def main() -> int:
    argv = sys.argv[1:]
    if argv == ["--status"]:
        return 0  # lists no host, so every label is passed on unchanged
    host = "unknown"
    no_sync = False
    pulls = []
    remote_cmd = ""

    i = 0
    while i < len(argv):
        tok = argv[i]
        if tok == "--":
            remote_cmd = " ".join(argv[i + 1:])
            break
        if tok == "--host" and i + 1 < len(argv):
            host = argv[i + 1]
            i += 2
        elif tok == "--no-sync":
            no_sync = True
            i += 1
        elif tok == "--pull" and i + 1 < len(argv):
            pulls.append(argv[i + 1])
            i += 2
        else:
            i += 1

    inv_dir = Path(os.environ["SWEEPLIB_TEST_INV_DIR"])
    inv_dir.mkdir(parents=True, exist_ok=True)
    inv_path = inv_dir / f"{time.time_ns()}_{os.getpid()}.json"
    inv_tmp = inv_dir / f".{inv_path.name}.tmp"
    inv_tmp.write_text(
        json.dumps(
            {
                "argv": argv,
                "host": host,
                "no_sync": no_sync,
                "pulls": pulls,
                "remote_cmd": remote_cmd,
            },
            indent=2,
        )
        + "\\n"
    )
    os.replace(inv_tmp, inv_path)

    local_repo = Path(os.environ["SWEEPLIB_TEST_LOCAL_REPO"])
    remote_root = Path(os.environ["SWEEPLIB_TEST_REMOTE_ROOT"]) / host
    remote_root.mkdir(parents=True, exist_ok=True)

    env = dict(os.environ)
    env["MAC_RUN_HOST"] = host
    fake_bin = os.environ["SWEEPLIB_TEST_FAKE_BIN"]
    env["PATH"] = f"{fake_bin}:{env.get('PATH', '')}"

    proc = subprocess.Popen(
        ["/bin/sh", "-c", remote_cmd],
        cwd=str(remote_root),
        env=env,
    )
    rc = proc.wait()
    if rc < 0:
        rc = 128 + (-rc)

    for rel in pulls:
        src = remote_root / rel
        if src.is_file():
            dst = local_repo / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            tmp = dst.parent / f".{dst.name}.pull.tmp"
            shutil.copyfile(src, tmp)
            os.replace(tmp, dst)

    return rc


if __name__ == "__main__":
    sys.exit(main())
"""


_FAKE_CARGO_BODY = """
import json
import os
import sys
import time
from pathlib import Path


def _arg(args: list[str], flag: str, default: str = "") -> str:
    if flag in args:
        idx = args.index(flag)
        if idx + 1 < len(args):
            return args[idx + 1]
    return default


def _atomic_write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.tmp"
    tmp.write_text(json.dumps(payload, indent=2) + "\\n")
    os.replace(tmp, path)


def main() -> int:
    argv = sys.argv[1:]
    if "--" in argv:
        case_args = argv[argv.index("--") + 1:]
    else:
        case_args = argv

    mode = _arg(case_args, "--mode", "clean")
    json_path = Path(_arg(case_args, "--json"))
    max_seconds = float(_arg(case_args, "--max-seconds", "10"))
    verdict = _arg(case_args, "--verdict", "PASS")
    stop_reason = _arg(case_args, "--stop-reason", "steps_complete")
    ready_file = _arg(case_args, "--ready-file", "")
    token = _arg(case_args, "--token", "")
    host = os.environ.get("MAC_RUN_HOST", "local")
    target = os.environ.get("CFD_SWEEP_TARGET", "unknown")

    print(f"STATUS: start mode={mode} host={host} target={target}", flush=True)

    if mode == "clean":
        rec = {
            "verdict": verdict,
            "stop_reason": stop_reason,
            "wall_seconds": 0.01,
            "max_seconds": max_seconds,
            "host": host,
            "target": target,
            "steps_done": 100,
        }
        _atomic_write_json(json_path, rec)
        print(f"STATUS: done verdict={verdict} stop_reason={stop_reason}", flush=True)
        return 0

    if mode == "cap_hit":
        t0 = time.monotonic()
        while time.monotonic() - t0 < max_seconds:
            time.sleep(0.05)
        elapsed = round(time.monotonic() - t0, 3)
        rec = {
            "verdict": verdict,
            "stop_reason": "wall_clock",
            "wall_seconds": elapsed,
            "max_seconds": max_seconds,
            "host": host,
            "target": target,
            "steps_done": 12,
        }
        _atomic_write_json(json_path, rec)
        print(f"STATUS: done verdict={verdict} stop_reason=wall_clock", flush=True)
        return 0

    if mode == "interrupt":
        # Stage an uncommitted partial file beside the target path to verify
        # that interrupting the worker leaves no partial final JSON.
        json_path.parent.mkdir(parents=True, exist_ok=True)
        staging = json_path.parent / f".{json_path.name}.tmp"
        staging.write_text('{"verdict": "PASS", "partial": ')

        if ready_file:
            rpath = Path(ready_file)
            _atomic_write_json(rpath, {"pid": os.getpid(), "token": token})

        deadline = time.monotonic() + 30.0
        while time.monotonic() < deadline:
            time.sleep(0.1)
        return 99

    if mode == "corrupt_json":
        json_path.parent.mkdir(parents=True, exist_ok=True)
        json_path.write_text('{"verdict": "PASS", ')
        return 2

    return 3


if __name__ == "__main__":
    sys.exit(main())
"""


class SweepLibIntegrationTests(unittest.TestCase):
    """Integration tests exercising `Sweep` with only remote transport stubbed."""

    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="sweeplib_test_")
        self.root = Path(self._tmp.name).resolve()
        self.repo = self.root / "repo"
        self.bench_dir = self.repo / "examples" / "bench_test"
        self.bench_dir.mkdir(parents=True, exist_ok=True)

        self.inv_dir = self.root / "invocations"
        self.remote_root = self.root / "remote"
        self.fake_bin = self.root / "fake_bin"
        self.fake_mac_run = self.root / "bin" / "fake-mac-run"

        _write_executable(self.fake_mac_run, _FAKE_MAC_RUN_BODY)
        _write_executable(self.fake_bin / "cargo", _FAKE_CARGO_BODY)

        self._mac_run_patch = mock.patch.object(
            sweeplib, "MAC_RUN", self.fake_mac_run
        )
        self._env_patch = mock.patch.dict(
            os.environ,
            {
                "SWEEPLIB_TEST_INV_DIR": str(self.inv_dir),
                "SWEEPLIB_TEST_LOCAL_REPO": str(self.repo),
                "SWEEPLIB_TEST_REMOTE_ROOT": str(self.remote_root),
                "SWEEPLIB_TEST_FAKE_BIN": str(self.fake_bin),
            },
        )
        self._mac_run_patch.start()
        self._env_patch.start()

    def tearDown(self) -> None:
        self._env_patch.stop()
        self._mac_run_patch.stop()
        self._tmp.cleanup()

    def _invocations(self) -> list[dict]:
        if not self.inv_dir.exists():
            return []
        return [
            json.loads(p.read_text())
            for p in sorted(self.inv_dir.glob("*.json"))
        ]

    def _assert_all_runs_used_no_sync(self, expected_count: int) -> list[dict]:
        invs = self._invocations()
        self.assertEqual(len(invs), expected_count)
        for inv in invs:
            self.assertTrue(
                inv["no_sync"],
                f"expected --no-sync in mac-run argv, got: {inv['argv']}",
            )
            self.assertIn("--no-sync", inv["argv"])
        return invs

    def test_clean_result_preservation_and_no_sync(self) -> None:
        cases = [
            Case(
                id="case_pass_steps",
                bin="dummy_bin",
                args=[
                    "--mode", "clean",
                    "--verdict", PASS,
                    "--stop-reason", "steps_complete",
                ],
                cap=30,
                group="clean_group",
                anchor=True,
            ),
            Case(
                id="case_pass_tout",
                bin="dummy_bin",
                args=[
                    "--mode", "clean",
                    "--verdict", PASS,
                    "--stop-reason", "reached_t_out",
                ],
                cap=20,
                group="clean_group",
            ),
            Case(
                id="case_fail_breach",
                bin="dummy_bin",
                args=[
                    "--mode", "clean",
                    "--verdict", FAIL,
                    "--stop-reason", "steps_complete",
                ],
                cap=10,
                group="clean_group",
            ),
        ]
        sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=cases,
            build_bins=["dummy_bin"],
        )

        # Pre-seed a stale JSON file to verify `--run` starts from a clean slate
        # and preserves the newly produced result instead of stale data.
        sweep.json_dir.mkdir(parents=True, exist_ok=True)
        stale_path = sweep.json_dir / "case_pass_steps.json"
        stale_path.write_text(json.dumps({"verdict": FAIL, "stale": True}) + "\n")

        rc = sweep.main(["--run", "--hosts", "macos-arm64-a,macos-arm64-b", "--per-host", "2"])
        self.assertEqual(rc, 0)

        invs = self._assert_all_runs_used_no_sync(expected_count=3)
        pulled_all = {p for inv in invs for p in inv["pulls"]}
        for c in cases:
            j_pulls = [p for p in pulled_all if p.endswith(f"/{c.id}.json")]
            l_pulls = [p for p in pulled_all if p.endswith(f"/{c.id}.log")]
            self.assertEqual(len(j_pulls), 1)
            self.assertEqual(len(l_pulls), 1)
            self.assertIn("/out/.attempts/", j_pulls[0])
            self.assertIn("/out/.attempts/", l_pulls[0])
        self.assertFalse((sweep.dir / "out" / ".attempts").exists())

        recs = {r["id"]: r for r in sweep.load_json()}
        self.assertEqual(set(recs.keys()), {c.id for c in cases})
        self.assertEqual(sweep.missing(), [])

        self.assertNotIn("stale", recs["case_pass_steps"])
        self.assertEqual(classify(recs["case_pass_steps"]), PASS)
        self.assertEqual(classify(recs["case_pass_tout"]), PASS)
        self.assertEqual(classify(recs["case_fail_breach"]), FAIL)
        for rec in recs.values():
            self.assertIn(rec["host"], {"macos-arm64-a", "macos-arm64-b"})
            self.assertTrue(rec["target"])

    def test_interrupted_subprocess_writes_no_result_stub_without_partial_json(
        self,
    ) -> None:
        ready_file = self.root / "interrupt_worker_ready.json"
        token = f"tok_{os.getpid()}_{time.time_ns()}"

        cases = [
            Case(
                id="case_clean",
                bin="dummy_bin",
                args=[
                    "--mode", "clean",
                    "--verdict", PASS,
                    "--stop-reason", "steps_complete",
                ],
                cap=30,
                group="mix_group",
            ),
            Case(
                id="case_interrupted",
                bin="dummy_bin",
                args=[
                    "--mode", "interrupt",
                    "--ready-file", str(ready_file),
                    "--token", token,
                ],
                cap=20,
                group="mix_group",
                gated=True,
                meta={"mach": 3.0, "flux_key": "hllc"},
            ),
        ]
        sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=cases,
            build_bins=["dummy_bin"],
        )

        outcome: dict[str, int] = {}

        def run_sweep() -> None:
            outcome["rc"] = sweep.main(
                ["--run", "--hosts", "macos-arm64-a,macos-arm64-b", "--per-host", "2"]
            )

        thread = threading.Thread(target=run_sweep)
        thread.start()

        try:
            deadline = time.monotonic() + 10.0
            worker_info = None
            while time.monotonic() < deadline:
                if ready_file.is_file():
                    worker_info = json.loads(ready_file.read_text())
                    break
                time.sleep(0.05)

            self.assertIsNotNone(
                worker_info, "disposable worker did not report readiness in time"
            )
            self.assertEqual(worker_info["token"], token)
            worker_pid = int(worker_info["pid"])
            self.assertGreater(worker_pid, 0)
            self.assertNotEqual(worker_pid, os.getpid())

            # Belt-and-suspenders check on Linux: confirm PID belongs to our
            # disposable fake_bin worker before sending SIGKILL.
            cmdline_path = Path(f"/proc/{worker_pid}/cmdline")
            if cmdline_path.is_file():
                cmdline = cmdline_path.read_bytes().decode("utf-8", errors="replace")
                self.assertIn(str(self.fake_bin), cmdline)

            os.kill(worker_pid, signal.SIGKILL)
        finally:
            thread.join(timeout=15.0)

        self.assertFalse(thread.is_alive(), "sweep thread did not finish after kill")
        self.assertEqual(outcome.get("rc"), 1)

        self._assert_all_runs_used_no_sync(expected_count=2)

        # Only the two complete case JSON files should exist in out/json/ —
        # no `.tmp` or partial JSON files.
        json_entries = sorted(p.name for p in sweep.json_dir.iterdir())
        self.assertEqual(json_entries, ["case_clean.json", "case_interrupted.json"])

        # Clean sibling result was preserved intact.
        clean_rec = json.loads((sweep.json_dir / "case_clean.json").read_text())
        self.assertEqual(classify(clean_rec), PASS)
        self.assertEqual(clean_rec["stop_reason"], "steps_complete")

        # Interrupted case has a valid, complete NO_RESULT stub with metadata.
        stub_rec = json.loads((sweep.json_dir / "case_interrupted.json").read_text())
        self.assertEqual(stub_rec["verdict"], NO_RESULT)
        self.assertEqual(classify(stub_rec), NO_RESULT)
        self.assertEqual(stub_rec["stop_reason"], "killed_by_harness_timeout")
        self.assertEqual(stub_rec["harness_rc"], 137)
        self.assertEqual(stub_rec["id"], "case_interrupted")
        self.assertEqual(stub_rec["case"], "mix_group")
        self.assertEqual(stub_rec["mach"], 3.0)
        self.assertEqual(stub_rec["flux_key"], "hllc")
        self.assertEqual(sweep.missing(), [])

    def test_cap_hit_recorded_as_withheld_not_pass(self) -> None:
        cases = [
            Case(
                id="case_cap_withheld",
                bin="dummy_bin",
                args=["--mode", "cap_hit", "--verdict", WITHHELD],
                cap=1,
                group="cap_group",
            ),
            Case(
                id="case_cap_mislabeled_pass",
                bin="dummy_bin",
                args=["--mode", "cap_hit", "--verdict", PASS],
                cap=1,
                group="cap_group",
            ),
            Case(
                id="case_cap_breach_fail",
                bin="dummy_bin",
                args=["--mode", "cap_hit", "--verdict", FAIL],
                cap=1,
                group="cap_group",
            ),
        ]
        sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=cases,
            build_bins=["dummy_bin"],
        )

        rc = sweep.main(["--run", "--hosts", "macos-arm64-a", "--per-host", "3"])
        self.assertEqual(rc, 0)

        invs = self._assert_all_runs_used_no_sync(expected_count=3)
        for inv in invs:
            self.assertIn("--max-seconds 1", inv["remote_cmd"])

        recs = {r["id"]: r for r in sweep.load_json()}
        self.assertEqual(set(recs.keys()), {c.id for c in cases})

        # Cooperative cap hit is recorded and classified as WITHHELD, never PASS.
        cap_rec = recs["case_cap_withheld"]
        self.assertEqual(cap_rec["stop_reason"], "wall_clock")
        self.assertEqual(cap_rec["verdict"], WITHHELD)
        self.assertEqual(classify(cap_rec), WITHHELD)
        self.assertNotEqual(classify(cap_rec), PASS)

        # Even if a stale or buggy binary writes verdict=PASS on a wall-clock
        # cap hit, classify() downgrades it to WITHHELD, never PASS.
        mislabeled_rec = recs["case_cap_mislabeled_pass"]
        self.assertEqual(mislabeled_rec["stop_reason"], "wall_clock")
        self.assertEqual(classify(mislabeled_rec), WITHHELD)
        self.assertNotEqual(classify(mislabeled_rec), PASS)

        # An observed breach remains FAIL even when the cap was hit.
        fail_rec = recs["case_cap_breach_fail"]
        self.assertEqual(fail_rec["stop_reason"], "wall_clock")
        self.assertEqual(classify(fail_rec), FAIL)

        # Additional classify() guard checks.
        self.assertEqual(
            classify({"verdict": "INCOMPLETE", "stop_reason": "wall_clock"}),
            WITHHELD,
        )
        self.assertEqual(
            classify({"verdict": PASS, "stop_reason": "nonphysical"}),
            WITHHELD,
        )
        self.assertEqual(classify({"verdict": PASS}), WITHHELD)
        self.assertEqual(
            classify({"verdict": PASS, "stop_reason": "converged"}),
            PASS,
        )

    def test_unparseable_partial_json_is_replaced_with_no_result_stub(self) -> None:
        cases = [
            Case(
                id="case_corrupt",
                bin="dummy_bin",
                args=["--mode", "corrupt_json"],
                cap=10,
                group="corrupt_group",
            ),
        ]
        sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=cases,
            build_bins=["dummy_bin"],
        )

        rc = sweep.main(["--run", "--hosts", "macos-arm64-a", "--per-host", "1"])
        self.assertEqual(rc, 1)

        self._assert_all_runs_used_no_sync(expected_count=1)

        rec = json.loads((sweep.json_dir / "case_corrupt.json").read_text())
        self.assertEqual(rec["verdict"], NO_RESULT)
        self.assertEqual(classify(rec), NO_RESULT)
        self.assertEqual(rec["harness_rc"], 2)
        self.assertIn("unparseable", rec["note"])

    def test_a_crash_keeps_the_earlier_record_and_does_not_plot_it(self) -> None:
        plotted = []
        sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=[Case(id="case_corrupt", bin="dummy_bin", args=["--mode", "corrupt_json"], cap=10)],
            build_bins=["dummy_bin"],
            plot=lambda s: plotted.append(s) or 0,
        )
        record = sweep.json_dir / "case_corrupt.json"
        record.parent.mkdir(parents=True)
        for where in (["--hosts", "remote-1"], ["--local"]):
            record.write_text('{"verdict": "PASS"}')
            with contextlib.redirect_stdout(io.StringIO()) as out, mock.patch.dict(
                os.environ, {"PATH": f"{self.fake_bin}:{os.environ['PATH']}"}
            ):
                rc = sweep.main(["--run", "--plot", *where])
            self.assertEqual(rc, 1)
            self.assertIn("FAIL  case_corrupt", out.getvalue())
            self.assertEqual(record.read_text(), '{"verdict": "PASS"}')
        self.assertEqual(plotted, [])

    def test_stale_remote_json_cannot_mask_crash(self) -> None:
        case = Case(
            id="case_stale_remote",
            bin="dummy_bin",
            args=["--mode", "crash"],
            cap=10,
            group="freshness_group",
        )
        sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=[case],
            build_bins=["dummy_bin"],
        )

        # Simulate a stale committed JSON uploaded by `--build` on the remote host.
        remote_stale = self.remote_root / "macos-arm64-a" / sweep.json_rel(case)
        remote_stale.parent.mkdir(parents=True, exist_ok=True)
        remote_stale.write_text(
            json.dumps(
                {
                    "id": case.id,
                    "verdict": PASS,
                    "stop_reason": "steps_complete",
                    "stale_remote": True,
                }
            )
            + "\n"
        )

        # Direct remote_command() also deletes stale remote targets before launch.
        direct_cmd = sweep.remote_command(case)
        self.assertIn(f"rm -f -- {shlex.quote(sweep.json_rel(case))}", direct_cmd)

        rc = sweep.main(["--run", "--hosts", "macos-arm64-a", "--per-host", "1"])
        self.assertEqual(rc, 1)

        rec = json.loads((sweep.json_dir / "case_stale_remote.json").read_text())
        self.assertEqual(rec["verdict"], NO_RESULT)
        self.assertEqual(classify(rec), NO_RESULT)
        self.assertEqual(rec["harness_rc"], 3)
        self.assertNotIn("stale_remote", rec)

    def test_stub_write_is_atomic_and_protects_harness_fields(self) -> None:
        case = Case(
            id="case_protected_stub",
            bin="dummy_bin",
            args=["--mode", "crash"],
            cap=15,
            group="stub_group",
            gated=True,
            meta={
                "verdict": PASS,
                "stop_reason": "steps_complete",
                "id": "clobbered_id",
                "case": "clobbered_group",
                "host": "clobbered_host",
                "harness_rc": 0,
                "gated": False,
                "mach": 6.0,
                "flux_key": "rusanov",
            },
        )
        sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=[case],
            build_bins=["dummy_bin"],
        )

        replace_calls: list[tuple[Path, Path]] = []
        real_replace = os.replace

        def spy_replace(src, dst):
            replace_calls.append((Path(src), Path(dst)))
            return real_replace(src, dst)

        with mock.patch("sweeplib.os.replace", side_effect=spy_replace):
            rc = sweep.main(["--run", "--hosts", "macos-arm64-a", "--per-host", "1"])

        self.assertEqual(rc, 1)
        jpath = sweep.json_dir / "case_protected_stub.json"
        stub_replaces = [
            (src, dst) for src, dst in replace_calls if dst == jpath
        ]
        self.assertEqual(len(stub_replaces), 1)
        src_tmp, _ = stub_replaces[0]
        self.assertEqual(src_tmp.parent, jpath.parent)
        self.assertTrue(src_tmp.name.startswith(f".{jpath.name}."))
        self.assertTrue(src_tmp.name.endswith(".tmp"))
        self.assertEqual(
            sorted(p.name for p in sweep.json_dir.iterdir()),
            ["case_protected_stub.json"],
        )

        rec = json.loads(jpath.read_text())
        self.assertEqual(rec["verdict"], NO_RESULT)
        self.assertEqual(classify(rec), NO_RESULT)
        self.assertEqual(rec["stop_reason"], "no_json_rc_3")
        self.assertEqual(rec["id"], "case_protected_stub")
        self.assertEqual(rec["case"], "stub_group")
        self.assertEqual(rec["host"], "macos-arm64-a")
        self.assertEqual(rec["harness_rc"], 3)
        self.assertTrue(rec["gated"])
        self.assertEqual(rec["mach"], 6.0)
        self.assertEqual(rec["flux_key"], "rusanov")

    def test_uncapped_cases_omit_timeout_wrapper(self) -> None:
        cases = [
            Case(
                id="case_uncapped_zero",
                bin="dummy_bin",
                args=["--mode", "clean", "--verdict", PASS,
                      "--stop-reason", "steps_complete"],
                cap=0,
                group="cap_group",
            ),
            Case(
                id="case_uncapped_neg",
                bin="dummy_bin",
                args=["--mode", "clean", "--verdict", PASS,
                      "--stop-reason", "steps_complete"],
                cap=-200,
                group="cap_group",
            ),
            Case(
                id="case_capped",
                bin="dummy_bin",
                args=["--mode", "clean", "--verdict", PASS,
                      "--stop-reason", "steps_complete"],
                cap=10,
                group="cap_group",
            ),
        ]
        sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=cases,
            build_bins=["dummy_bin"],
        )

        for uncapped in cases[:2]:
            cmd = sweep.remote_command(uncapped)
            self.assertNotIn("timeout -k", cmd)
            self.assertNotIn("gtimeout -k", cmd)

        capped_cmd = sweep.remote_command(cases[2])
        self.assertIn(f"timeout -k 10 {10 + sweeplib.TIMEOUT_GRACE}", capped_cmd)
        self.assertIn(f"gtimeout -k 10 {10 + sweeplib.TIMEOUT_GRACE}", capped_cmd)

        rc = sweep.main(["--run", "--hosts", "macos-arm64-a", "--per-host", "2"])
        self.assertEqual(rc, 0)
        recs = {r["id"]: r for r in sweep.load_json()}
        self.assertEqual(classify(recs["case_uncapped_zero"]), PASS)
        self.assertEqual(classify(recs["case_uncapped_neg"]), PASS)
        self.assertEqual(classify(recs["case_capped"]), PASS)

        # Local fallback also omits timeout wrapper when cap <= 0.
        seen_argvs: list[list[str]] = []

        def fake_call(argv, **kwargs):
            seen_argvs.append(list(argv))
            return 0

        with mock.patch("sweeplib.subprocess.call", side_effect=fake_call):
            sweep.run_one_local(cases[0])
            sweep.run_one_local(cases[1])
        self.assertEqual(len(seen_argvs), 2)
        for argv in seen_argvs:
            self.assertEqual(argv[0], "cargo")

    def test_quoting_and_defensive_validation(self) -> None:
        # Args with spaces and shell punctuation are safely quoted in remote_command.
        case = Case(
            id="case_benign_quotes",
            bin="dummy_bin",
            args=["--mode", "clean", "--token", "label with spaces"],
            cap=10,
        )
        sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=[case],
            build_bins=["dummy_bin"],
        )
        cmd = sweep.remote_command(case)
        self.assertIn(shlex.quote("label with spaces"), cmd)
        self.assertEqual(
            sweep._build_argv(),
            ["cargo", "build", "--release", "--example", "dummy_bin"],
        )
        with mock.patch("sweeplib.subprocess.call", return_value=0) as m_call:
            self.assertEqual(sweep.stage_build_local(), 0)
            self.assertEqual(
                m_call.call_args[0][0],
                ["cargo", "build", "--release", "--example", "dummy_bin"],
            )

        # Invalid Case.id values are rejected.
        for bad_id in ("", "../escape", "sub/case", ".hidden", "has space", "a..b"):
            with self.assertRaises(ValueError):
                Sweep(
                    name="bench_test",
                    bench_dir=self.bench_dir,
                    cases=[Case(id=bad_id, bin="dummy_bin", args=[], cap=10)],
                    build_bins=["dummy_bin"],
                )

        # Reserved harness flags in Case.args are rejected.
        for bad_args in (
            ["--json", "other.json"],
            ["--json=other.json"],
            ["--max-seconds", "999"],
            ["--max-seconds=999"],
        ):
            with self.assertRaises(ValueError):
                Sweep(
                    name="bench_test",
                    bench_dir=self.bench_dir,
                    cases=[Case(id="ok_id", bin="dummy_bin", args=bad_args, cap=10)],
                    build_bins=["dummy_bin"],
                )

        # Invalid CLI flags fail cleanly without IndexError/ZeroDivisionError/deadlock.
        for bad_cli in (
            ["--run", "--hosts", ""],
            ["--run", "--hosts", "macos-arm64-a", "--per-host", "0"],
            ["--run", "--local", "--jobs", "0"],
            ["--anchor", "--hosts", "   "],
        ):
            buf = io.StringIO()
            with contextlib.redirect_stderr(buf):
                with self.assertRaises(SystemExit) as ctx:
                    sweep.main(bad_cli)
            self.assertEqual(ctx.exception.code, 2)

        # Direct stage method validation.
        with self.assertRaises(ValueError):
            sweep.stage_run([], 1, None)
        with self.assertRaises(ValueError):
            sweep.stage_run(["macos-arm64-a"], 0, None)
        with self.assertRaises(ValueError):
            sweep.stage_run_local(0, None)
        with self.assertRaises(ValueError):
            sweep.stage_anchor([], False)

    def test_stage_anchor_refuses_projection_on_incomplete_anchor(self) -> None:
        incomplete_sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=[
                Case(
                    id="anchor_withheld",
                    bin="dummy_bin",
                    args=["--mode", "clean", "--verdict", WITHHELD,
                          "--stop-reason", "wall_clock"],
                    cap=10,
                    work=1000.0,
                    anchor=True,
                ),
            ],
            build_bins=["dummy_bin"],
        )
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = incomplete_sweep.main(["--anchor", "--hosts", "macos-arm64-a"])
        self.assertEqual(rc, 1)
        self.assertIn("refusing to extrapolate", out.getvalue())
        self.assertNotIn("projected wall clock", out.getvalue())

        complete_sweep = Sweep(
            name="bench_test",
            bench_dir=self.bench_dir,
            cases=[
                Case(
                    id="anchor_complete",
                    bin="dummy_bin",
                    args=["--mode", "clean", "--verdict", PASS,
                          "--stop-reason", "steps_complete"],
                    cap=10,
                    work=1000.0,
                    anchor=True,
                ),
            ],
            build_bins=["dummy_bin"],
        )
        out2 = io.StringIO()
        with contextlib.redirect_stdout(out2):
            rc2 = complete_sweep.main(["--anchor", "--hosts", "macos-arm64-a"])
        self.assertEqual(rc2, 0)
        self.assertIn("projected wall clock", out2.getvalue())

    def test_shared_json_csv_and_order_helpers(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            self.assertIsNone(sweeplib.load_json(d / "missing.json"))
            (d / "bad.json").write_text("{not json")
            self.assertIsNone(sweeplib.load_json(d / "bad.json"))
            (d / "a.json").write_text('{"x": 1}')
            self.assertEqual(sweeplib.load_json(d / "a.json"), {"x": 1})
            self.assertEqual(sweeplib.load_json_dir(d), {"a": {"x": 1}})
            (d / "t.csv").write_text("k,v\na,1\nb,2\n")
            self.assertEqual(
                sweeplib.read_csv(d / "t.csv"),
                [{"k": "a", "v": "1"}, {"k": "b", "v": "2"}],
            )
        self.assertAlmostEqual(
            sweeplib.fitted_order([16, 32, 64], [0.25, 0.0625, 0.015625]),
            2.0,
            places=9,
        )
        self.assertAlmostEqual(
            sweeplib.fit_order_positive([0.5, 0.25, 0.125], [0.25, 0.0625, 0.015625]),
            2.0,
            places=9,
        )
        self.assertIsNone(sweeplib.fit_order_positive([0.5, 0.25], [0.0, 0.0]))

    def test_a_record_that_a_run_did_not_write_is_named(self):
        with tempfile.TemporaryDirectory() as td:
            old, new, absent = (Path(td) / f"{n}.json" for n in ("old", "new", "absent"))
            for p in (old, new):
                p.write_text('{"verdict": "PASS"}')
                os.utime(p, (1, 1))
            before = sweeplib.record_stamps([old, new, absent])
            new.write_text('{"verdict": "PASS"}')
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(sweeplib.not_rewritten(before), ["absent.json", "old.json"])
            self.assertEqual(out.getvalue().count("FAIL"), 2)
            self.assertEqual(old.read_text(), '{"verdict": "PASS"}')
            # A copy fetched from another machine can differ and still be an older record.
            before = sweeplib.record_stamps([new])
            new.write_text('{"verdict": "PASS", "host": "other"}')
            os.utime(new, (2, 2))
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(sweeplib.not_rewritten(before), ["new.json"])


class TestHostNames(unittest.TestCase):
    def label(self, given, system="Linux", machine="x86_64"):
        env = {"MAC_RUN_HOST": given, "HOSTNAME": "private-name"}
        with mock.patch.dict(os.environ, env), \
                mock.patch("platform.node", return_value="private-name"), \
                mock.patch("platform.system", return_value=system), \
                mock.patch("platform.machine", return_value=machine):
            return sweeplib.host_label()

    def test_the_label_is_the_given_one_or_the_platform(self):
        self.assertEqual(self.label("node-a"), "node-a")
        self.assertEqual(self.label(""), "linux-x86_64")
        self.assertEqual(self.label("", "Darwin", "arm64"), "macos-arm64")

    def test_mac_run_gets_the_name_that_its_status_lists(self):
        with tempfile.TemporaryDirectory() as d:
            fake = Path(d) / "mac-run"
            _write_executable(
                fake,
                "print('node-x   macos-arm64-a  OK    active=0/4 load=1.0 free=50G')\n"
                "print('node-y   macos-arm64-b  DOWN  active=-/4 load= free=G not macos-arm64-a')\n",
            )
            with mock.patch.object(sweeplib, "MAC_RUN", fake), \
                    mock.patch.dict(sweeplib._MAC_HOSTS, clear=True):
                self.assertEqual(sweeplib.mac_host("macos-arm64-a"), "node-x")
                self.assertEqual(sweeplib.mac_host("macos-arm64-b"), "node-y")
                self.assertEqual(sweeplib.mac_host("macos-arm64-c"), "macos-arm64-c")
                self.assertEqual(sweeplib.mac_host("auto"), "auto")


class TestBilligHosts(unittest.TestCase):
    """`bench_billig_standoff start` picks one Mac that is OK and has a free slot."""

    def usable(self, status):
        path = Path(__file__).resolve().parents[1] / "bench_billig_standoff/sweep.py"
        spec = importlib.util.spec_from_file_location("billig_sweep", path)
        sweep = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(sweep)
        done = subprocess.CompletedProcess([], 0, stdout=status, stderr="")
        with mock.patch.object(sweep.subprocess, "run", return_value=done):
            return sweep.usable_macs()

    def test_the_state_is_found_wherever_it_stands(self):
        for extra in ("", "zone-1  "):
            self.assertEqual(self.usable(
                f"node-x   macos-arm64-a  {extra}OK    active=0/3 load=1 free=99G\n"
                f"node-y   macos-arm64-b  {extra}OK    active=3/3 load=9 free=99G\n"), ["macos-arm64-a"])
            self.assertEqual(self.usable(
                f"node-x   macos-arm64-a  {extra}BAD   active=-/3 load=0 free=0G not OK\n"
                f"node-y   macos-arm64-b  {extra}DOWN  active=-/3 load=0 free=0G\n"), [])

    def test_words_in_the_message_are_not_the_state_or_the_label(self):
        self.assertEqual(self.usable(
            "node-x   macos-arm64-a  SKIP  active=0/3 load=1 free=99G last probe OK\n"
            "node-y   OK    active=0/3 load=1 free=99G not macos-arm64-b\n"), [])

    def test_a_mac_without_a_label_is_left_to_mac_run(self):
        self.assertEqual(self.usable("node-x   OK    active=0/3 load=1 free=99G\n"), [])


class TestPrivateOutput(unittest.TestCase):
    """What `mac-run`, ssh or a compiler prints on stderr can hold addresses,
    logins, home paths and names. It must not reach a file that git tracks."""

    EXAMPLES = Path(__file__).resolve().parents[1]
    SSH_ERROR = ("ssh: connect to host 192.0.2.7 port 22: No route to host; "
                 "someone@192.0.2.8: Permission denied; /Users/someone/x; node-1 node-2")

    def load(self, bench, **stubs):
        spec = importlib.util.spec_from_file_location(bench, self.EXAMPLES / bench / "sweep.py")
        sweep = importlib.util.module_from_spec(spec)
        with mock.patch.dict(sys.modules, stubs):
            spec.loader.exec_module(sweep)
        return sweep

    def fake_mac_run(self, folder, rc):
        fake = Path(folder) / "mac-run"
        _write_executable(fake, "import sys\n"
                                "if '--status' in sys.argv: sys.exit(0)\n"
                                f"print({self.SSH_ERROR!r}, file=sys.stderr)\n"
                                "print('gate line')\n"
                                f"sys.exit({rc})\n")
        return fake

    def test_the_error_text_of_an_unreadable_record_is_not_in_the_stub(self):
        with tempfile.TemporaryDirectory(prefix="someone-") as d:
            case = Case(id="c", bin="b", args=[], cap=1)
            sweep = Sweep(name="t", bench_dir=Path(d) / "examples" / "t",
                          cases=[case], build_bins=["b"])
            src, dst = Path(d) / "new.json", Path(d) / "out" / "c.json"
            src.write_text("{}")
            screen = io.StringIO()
            with mock.patch.object(sweeplib.os, "replace", side_effect=[
                    PermissionError(13, "Permission denied", str(src))]), \
                    mock.patch.object(sweeplib, "_atomic_write_text",
                                      side_effect=lambda path, text: path.write_text(text)), \
                    contextlib.redirect_stdout(screen):
                sweep._finish(case, dst, 1, 0.0, "macos-arm64-a", "no JSON", source_jpath=src)
            note = json.loads(dst.read_text())["note"]
            self.assertIn("PermissionError", note)
            self.assertNotIn("someone", note)
            self.assertIn("someone", screen.getvalue())

    def test_the_gate_text_of_riemann_suite_has_no_error_output(self):
        plot = {n: mock.MagicMock() for n in ("numpy", "matplotlib", "matplotlib.pyplot")}
        sweep = self.load("bench_riemann_suite", **plot)
        with tempfile.TemporaryDirectory() as d, \
                mock.patch.object(sweep, "MAC_RUN", self.fake_mac_run(d, 1)), \
                mock.patch.object(sweep, "ROOT", Path(d)), \
                mock.patch.object(sweep, "status"):
            gate = sweep.run_gate(["macos-arm64-a"])
        self.assertEqual((gate.returncode, gate.stdout), (1, "gate line\n"))

        for rc, verdict in ((0, "PASS"), (1, "FAIL"), (3, "WITHHELD")):
            text = f"gate line\nRESULT: {verdict} — why\n"
            self.assertEqual(sweep.gate_verdict(subprocess.CompletedProcess([], rc, text)), (verdict, text))
            self.assertEqual(sweep.exit_code(rc, verdict), rc)
        # exit 0 without the RESULT line is not a success for the caller
        said, _ = sweep.gate_verdict(subprocess.CompletedProcess([], 0, "half a table"))
        self.assertNotEqual(sweep.exit_code(0, said), 0)

    def test_a_gate_of_riemann_suite_that_did_not_run_says_so(self):
        plot = {n: mock.MagicMock() for n in ("numpy", "matplotlib", "matplotlib.pyplot")}
        sweep = self.load("bench_riemann_suite", **plot)
        for rc, stdout in ((255, ""), (255, "half a table"), (101, ""), (1, ""), (1, "half a table"),
                           (0, "half a table"), (1, "RESULT: INCOMPLETE — run the matrix first"),
                           (1, "RESULT: PASS — every declared band held.")):
            said = f"gate did not run, exit {rc}"
            self.assertEqual(sweep.gate_verdict(subprocess.CompletedProcess([], rc, stdout)),
                             (said, said))

    def test_a_gate_of_blast_waves_needs_its_result_line(self):
        plot = {n: mock.MagicMock() for n in ("numpy", "matplotlib", "matplotlib.pyplot")}
        sweep = self.load("bench_blast_waves", **plot)
        for rc, stdout, verdict in (
                (0, "table\nRESULT: PASS — every declared band held.\n", "PASS"),
                (1, "table\nRESULT: FAIL — 1 band(s) violated:\n", "FAIL"),
                (1, "half a table", None), (1, "", None), (0, "half a table", None), (101, "", None),
                (1, "RESULT: PASS — every declared band held.", None)):
            with self.subTest(rc=rc, stdout=stdout):
                self.assertEqual(sweep.gate_verdict(subprocess.CompletedProcess([], rc, stdout)), verdict)

    def test_a_stokes_run_that_stops_early_leaves_no_old_verdict(self):
        """`rsync` keeps the file time of the other machine, so a new record can be older."""
        sweep = self.load("bench_stokes_first")
        names = [case["name"] for case in sweep.all_cases()]
        for what, new, time, verdict, commit in (
                ("nothing written", 0, None, "old verdict", "old commit"),
                ("one record written", 1, None, "RESULT: INCOMPLETE", "old commit"),
                ("all fetched with an older time", len(names), 1, "RESULT: INCOMPLETE", "old commit"),
                ("all written", len(names), None, "judged", "new commit")):
            for flag, runner in (("--run-local", "run_local"), ("--run", "dispatch")):
                with self.subTest(what, flag=flag), tempfile.TemporaryDirectory() as d, \
                        contextlib.redirect_stdout(io.StringIO()):
                    records = [Path(d) / f"{name}.json" for name in names]
                    for path in records:
                        path.write_text("{}")
                        os.utime(path, (1000, 1000))
                    recheck, provenance = Path(d) / "recheck.txt", Path(d) / "provenance.json"
                    recheck.write_text("old verdict")
                    provenance.write_text("old commit")

                    def run():
                        self.assertIn("RESULT: INCOMPLETE", recheck.read_text())
                        for path in records[:new]:
                            path.write_text('{"new": 1}')
                            if time:
                                os.utime(path, (time, time))
                        return 1

                    def judge(rep):  # the first step after the check of the records
                        recheck.write_text("judged")
                        raise SystemExit(1)
                    with mock.patch.multiple(
                            sweep, JSON_DIR=Path(d), RECHECK=recheck, check_provenance=judge,
                            write_provenance=lambda: provenance.write_text("new commit"),
                            **{runner: run}), \
                            mock.patch.object(sys, "argv", ["sweep.py", flag]):
                        try:
                            self.assertEqual(sweep.main(), 1)
                        except SystemExit:
                            pass
                    self.assertTrue(recheck.read_text().startswith(verdict), recheck.read_text())
                    self.assertEqual(provenance.read_text(), commit)

    def test_the_gate_text_of_blast_waves_has_no_error_output(self):
        plot = {n: mock.MagicMock() for n in ("numpy", "matplotlib", "matplotlib.pyplot")}
        sweep = self.load("bench_blast_waves", **plot)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(sweep, "ROOT", Path(d)):
            program = self.fake_mac_run(d, 1)
            (Path(d) / "target/release/examples").mkdir(parents=True)
            program.rename(Path(d) / "target/release/examples/blast_waves")
            gate = sweep.run_gate()
        self.assertEqual((gate.returncode, gate.stdout), (1, "gate line\n"))


class TestGitIsThere(unittest.TestCase):
    def test_ci_does_not_skip_the_tests_that_ask_git(self):
        if os.environ.get("CI"):
            self.assertTrue(_HAS_GIT, "CI has no .git, so the tests that ask git would be skipped")


@needs_git
class TestTrackedFilesStayClean(unittest.TestCase):
    """Run each sweep that writes files git tracks, in a small copy of the repo.

    Every program it starts is a stand-in that prints private text on stderr. After
    the sweep no file that git tracks, or would add, may hold that text. `riemann_suite`
    and `blast_waves` need numpy and their uncommitted records; see TestPrivateOutput.
    """

    EXAMPLES = Path(__file__).resolve().parents[1]
    PRIVATE = "192.0.2.7 someone@node-1 /Users/someone/x"
    SWEEPS = (
        ("bench_axisymmetric", ["python3", "sweep.py", "--nr", "40"]),
        ("bench_axisymmetric", ["bash", "run_cases.sh", "2", "2:10:40", "4:20:40"]),
        ("bench_ausm_entropy_fix", ["python3", "sweep.py", "--build"]),
        ("bench_local_time_stepping", ["python3", "sweep.py", "--run"]),
        ("bench_oblique_shock", ["bash", "run_matrix.sh"]),
        ("bench_shock_position", ["python3", "sweep.py", "--run"]),
        ("bench_shu_osher", ["python3", "sweep.py", "--gate-log"]),
    )
    # Prints on both streams and, if asked for a record, writes one.
    STAND_IN = """#!/bin/sh
[ "$1" != --status ] || exit 0
echo "$PRIVATE" >&2
echo "stand-in output"
if [ -n "$HALF" ]; then exit "$RC"; fi
echo "OVERALL: PASS"
while [ $# -gt 0 ]; do
  [ "$1" != --json ] || echo '{"pass": true, "band": 1, "cases": []}' > "$2"
  shift
done
exit "$RC"
"""

    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.home = Path(tmp.name).resolve()
        cls.repo = cls.home / "repo"
        source = cls.EXAMPLES.parent
        benches = sorted({f"examples/{bench}" for bench, _ in cls.SWEEPS})
        names = subprocess.run(
            ["git", "ls-files", "-z", ".gitignore", "examples/_sweeplib/sweeplib.py", *benches],
            cwd=source, capture_output=True, text=True, check=True).stdout.split("\0")
        for name in filter(None, names):
            (cls.repo / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source / name, cls.repo / name)
        cls.git("init", "-q")
        cls.git("add", "-f", ".")
        cls.git("-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-qm", "start")
        programs = [cls.home / "bin" / n for n in ("cargo", "ssh", "rsync", "mpirun", "qsub")]
        programs.append(cls.home / "projects/fleet/bin/mac-run")
        cls.local = [cls.repo / "target/release/examples" / n for n in (
            "bench_axisym_cone", "bench_axisym_freestream", "bench_shu_osher")]
        for path in programs + cls.local:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(cls.STAND_IN)
            path.chmod(0o755)

    @classmethod
    def git(cls, *args):
        return subprocess.run(["git", "-c", "core.hooksPath=/dev/null", *args], cwd=cls.repo,
                              capture_output=True, text=True, check=True).stdout

    def sweep(self, bench, command, rc, half=False):
        """Run one sweep in the fresh copy; return the finished process and the
        tracked files that it changed."""
        self.git("checkout", "-q", "--", ".")
        self.git("clean", "-fdxq", "examples")
        env = {**os.environ, "HOME": str(self.home), "PRIVATE": self.PRIVATE, "RC": str(rc),
               "HALF": "1" if half else "", "PATH": f"{self.home / 'bin'}:{os.environ['PATH']}"}
        env.pop("BENCH_BIN", None)
        env.pop("OBLIQUE_OUT", None)
        program, script, *args = command
        done = subprocess.run([sys.executable if program == "python3" else program,
                               f"examples/{bench}/{script}", *args],
                              cwd=self.repo, env=env, capture_output=True, text=True, timeout=120)
        files = self.git("ls-files", "-zco", "--exclude-standard").split("\0")
        dirty = [n for n in filter(None, files) if (self.repo / n).is_file()
                 and b"192.0.2.7" in (self.repo / n).read_bytes()]
        self.assertEqual(dirty, [], f"{bench} {' '.join(command)} (exit {rc})")
        return done, self.git("diff", "--name-only").split()

    def test_error_output_reaches_no_tracked_file(self):
        for bench, command in self.SWEEPS:
            for rc in (0, 101):
                with self.subTest(bench=bench, script=command[1], rc=rc):
                    done, _ = self.sweep(bench, command, rc)
                    # Shown, or in a log that git ignores and the sweep names.
                    if bench != "bench_ausm_entropy_fix" or rc:
                        self.assertIn(self.PRIVATE, done.stdout + done.stderr)

    def test_a_good_run_writes_the_logs(self):
        _, changed = self.sweep(*self.SWEEPS[0], 0)
        self.assertEqual(len([n for n in changed if n.endswith(".log")]), 11)

    def test_a_crash_leaves_the_records_of_axisymmetric(self):
        done, changed = self.sweep(*self.SWEEPS[0], 101)
        self.assertEqual((done.returncode, changed), (1, []))
        self.assertIn("tm_self_check", done.stdout)

    def test_a_crash_leaves_the_gate_log_of_shu_osher(self):
        bench, command = self.SWEEPS[-1]
        local = self.local[-1]
        for where in ("local", "mac"):
            if where == "mac":
                away = local.with_suffix(".away")
                local.rename(away)
            try:
                for rc in (101, 255, 0):
                    with self.subTest(where=where, rc=rc):
                        done, changed = self.sweep(bench, command, rc, half=True)
                        self.assertNotEqual(done.returncode, 0)
                        self.assertEqual(changed, [])
                        self.assertIn(self.PRIVATE, done.stderr)
                for rc in (0, 1):  # a FAIL of the gate is a result
                    with self.subTest(where=where, rc=rc, finished=True):
                        done, changed = self.sweep(bench, command, rc)
                        self.assertEqual(done.returncode, 0)
                        self.assertEqual(changed, ["examples/bench_shu_osher/data/gate.log"])
            finally:
                if where == "mac":
                    away.rename(local)


def _load_script(path, name):
    """Load a sweep without numpy and matplotlib, which its verdicts do not need."""
    stubs = {n: mock.MagicMock() for n in ("numpy", "matplotlib", "matplotlib.pyplot")}
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    with mock.patch.dict(sys.modules, stubs):
        spec.loader.exec_module(module)
    return module


class TestShownVerdicts(unittest.TestCase):
    """A verdict in a figure title or a README comes from the results."""

    EXAMPLES = Path(__file__).resolve().parents[1]

    def sweep(self, bench):
        return _load_script(self.EXAMPLES / bench / "sweep.py", bench)

    def test_order_figure_of_axisym_viscous_mms(self):
        title = self.sweep("bench_axisym_viscous_mms").order_title
        gate = json.loads((self.EXAMPLES / "bench_axisym_viscous_mms/results/gate.json").read_text())
        self.assertEqual(title(gate), "All 25 Order Gates PASS + Negative Control Caught "
                                      f"(35/35 gates, {gate['host']})")
        gate["order_gates"][3]["pass"] = False
        gate["gates_passed"] = 34
        self.assertTrue(title(gate).startswith("1 of 25 Order Gates FAIL + Negative Control Caught (34/35"))
        gate["negative_control"]["detected_failure"] = False
        self.assertIn("Negative Control NOT Caught", title(gate))

    def test_shock_angle_figure_of_axisymmetric(self):
        title = self.sweep("bench_axisymmetric").ladder_title
        col = [(nr, json.loads((self.EXAMPLES / f"bench_axisymmetric/out/cone_m2_t10_n{nr}.json").read_text()))
               for nr in (40, 80, 160)]
        start = r"$M=2$, $\theta_c=10^\circ$: shock angle "
        self.assertEqual(title(col), start + "converges\n(FAIL at nr=40, PASS at 80 and 160)")
        col[1][1]["verdict"] = "FAIL (P2)"
        self.assertEqual(title(col), start + "converges\n(FAIL at nr=40 and 80, PASS at 160)")
        col[2][1]["verdict"] = "WITHHELD (cap)"
        col[2][1]["beta_num_deg"] = 0.0
        self.assertEqual(title(col), start + "does not converge\n(FAIL at nr=40 and 80, WITHHELD at 160)")

    def test_result_line_of_riemann_suite(self):
        line = self.sweep("bench_riemann_suite").result_line
        readme = (self.EXAMPLES / "bench_riemann_suite/README.md").read_text()
        text = readme.split("Full gate output</summary>\n\n```\n")[1].split("\n```")[0]
        shown = next(l for l in readme.splitlines() if l.startswith("**Result:** "))
        self.assertEqual(line("FAIL", text, 40), shown)
        l1 = "sod:muscl_rk3:N100: eps = "
        for old, new, said in (
                (f"[PASS] {l1}", f"[FAIL] {l1}", "16 of 40 cases break the L1 band declared before "
                                                 "the run, 1 of them on the MUSCL path."),
                ("[PASS] sod:hllc1:N100 (flux", "[FAIL] sod:hllc1:N100 (flux", "Also broken: positivity (1)."),
                ("[PASS] sod:hllc1:N100 RightShock", "[FAIL] sod:hllc1:N100 RightShock",
                 "Also broken: shock position (1)."),
                ("[PASS] sod: exact solver", "[FAIL] sod: exact solver", "Also broken: other checks (1).")):
            with self.subTest(new):
                self.assertIn(old, text)
                got = line("FAIL", text.replace(old, new, 1), 40)
                self.assertIn(said, got)
                self.assertNotIn("Every other declared band held", got)
        clean = text.replace("[FAIL]", "[PASS]")
        only = clean.replace("[PASS] sod:hllc1:N100 RightShock", "[FAIL] sod:hllc1:N100 RightShock")
        self.assertEqual(line("FAIL", only, 40), "**Result:** FAIL — Broken: shock position (1). Held: positivity, "
                         "monotone refinement, wave containment, achieved time, and the whole MUSCL path.")
        self.assertEqual(line("PASS", clean, 40), "**Result:** PASS — every declared band held")
        self.assertEqual(line("WITHHELD", clean + "\n  [WTHL] sod:hllc1:N100: WITHHELD", 40),
                         "**Result:** WITHHELD — 1 case(s) withheld, no declared band broken")
        said = "gate did not run, exit 255"
        self.assertTrue(line(said, said, 40).startswith(f"**Result:** {said}. "))


class TestValidationReadmes(unittest.TestCase):
    """`make_validation_plots.py` takes verdicts from the committed run logs."""

    EXAMPLES = Path(__file__).resolve().parents[1]
    LOGGED = ("cylinder_drag_validation", "sphere_drag_resolved", "sphere_drag_validation",
              "dkt_sedimentation", "isentropic_vortex", "poisson_mms", "p4est_multirank",
              "restart_determinism")

    def generate(self, change=lambda text: text):
        """Run the script in a copy with changed logs; return each README."""
        script = _load_script(self.EXAMPLES / "make_validation_plots.py", "make_validation_plots")
        script.plt.subplots.return_value = (mock.MagicMock(), mock.MagicMock())
        with tempfile.TemporaryDirectory() as d:
            for case in self.LOGGED:
                shutil.copytree(self.EXAMPLES / case / "runs", Path(d) / case / "runs")
                for log in (Path(d) / case / "runs").iterdir():
                    log.write_text(change(log.read_text()))
            with mock.patch.object(script, "ROOT", Path(d)), contextlib.redirect_stdout(io.StringIO()):
                script.main()
            return {p.parent.name: p.read_text() for p in Path(d).glob("*/README.md")}

    @staticmethod
    def result(readme):
        return readme.split("(plots/validation.png)\n\n")[1].split("\n\n## ")[0]

    def test_the_committed_readmes_are_what_the_script_writes(self):
        for case, text in self.generate().items():
            self.assertEqual((self.EXAMPLES / case / "README.md").read_text(), text, case)

    def test_a_failed_run_is_shown_as_fail(self):
        made = self.generate(lambda text: text.replace("PASS", "FAIL"))
        for case in self.LOGGED:
            said = self.result(made[case])
            self.assertRegex(said, "FAIL", case)
            self.assertNotRegex(said, "PASS", case)

    def test_the_numbers_come_from_the_log(self):
        made = self.generate(lambda text: text.replace("5.6564", "5.7000").replace("1.38%", "2.16%"))
        self.assertIn("Cd 5.7000 vs reference 5.5795, 2.16% error", made["cylinder_drag_validation"])
        made = self.generate(lambda text: text.replace("1.466025e-3", "1.700000e-3")
                             .replace("faces            : 64", "faces            : 65"))
        self.assertIn("2.766e-3 / 1.700e-3 / 7.574e-4", made["isentropic_vortex"])
        self.assertIn("65 cross-rank coarse/fine faces", made["p4est_multirank"])

    def test_one_failed_check_or_rank_count_is_a_fail(self):
        for old, case in (("closed-box mass conserved globally      : PASS", "p4est_multirank"),
                          ("4 rank(s)\n  restart checkpoint bitwise replay : PASS", "restart_determinism")):
            made = self.generate(lambda text: text.replace(old, old.replace("PASS", "FAIL")))
            self.assertRegex(self.result(made[case]), "FAIL", case)

    def test_digests_that_differ_between_rank_counts_are_a_fail(self):
        made = self.generate(lambda text: text.replace("(21696989373,", "(1,") if "4 rank(s)" in text else text)
        self.assertRegex(self.result(made["restart_determinism"]), "FAIL")

    def test_a_log_without_a_verdict_stops_the_script(self):
        with self.assertRaises(SystemExit):
            self.generate(lambda text: text.replace("PASS", ""))

    def test_a_value_outside_its_band_beside_a_printed_pass_is_a_fail(self):
        for case, old, new in (
                ("cylinder_drag_validation", "error: 1.38%", "error: 5.38%"),
                ("cylinder_drag_validation", "window: 0.16%", "window: 2.16%"),
                ("sphere_drag_validation", "error: 3.73%", "error: 5.73%"),
                ("sphere_drag_validation", "window: 0.81%", "window: 3.81%"),
                ("sphere_drag_resolved", "err 0.10%", "err 2.10%"),
                ("sphere_drag_resolved", "uniform-residual 4.3e-12", "uniform-residual 4.3e-1"),
                ("sphere_drag_resolved", "err 0.58%", "err 5.58%"),
                ("dkt_sedimentation", "50.6%", "30.6%"),
                ("dkt_sedimentation", "= 3.53 cells", "= 5.53 cells"),
                ("dkt_sedimentation", "5.463 d", "0.463 d"),
                ("dkt_sedimentation", "0.269 ", "0.369 "),
                ("isentropic_vortex", "order = 0.910", "order = 0.710"),
                ("isentropic_vortex", "7.574386e-4", "7.574386e-3"),
                ("poisson_mms", "order = 2.001", "order = 2.301"),
                ("poisson_mms", "L2 = 1.004109e-4", "L2 = 3.004109e-4")):
            with self.subTest(case=case, new=new):
                logs = "".join(p.read_text() for p in (self.EXAMPLES / case / "runs").iterdir())
                self.assertIn(old, logs)
                made = self.result(self.generate(lambda text: text.replace(old, new))[case])
                if case == "sphere_drag_validation":  # also tells of an older run
                    self.assertIn("**The gate FAILS at 13100", made)
                else:
                    self.assertRegex(made, "FAIL")
                    self.assertNotRegex(made, "PASS")

    def test_the_index_reads_the_same_logs(self):
        for case in ("isentropic_vortex", "poisson_mms", "p4est_multirank", "restart_determinism"):
            row = tomllib.loads((self.EXAMPLES / case / "bench.toml").read_text())["row"][0]
            self.assertEqual(row["evidence"], "json", case)
            read = {spec["log"] for group in ("value", "check") for spec in row.get(group, {}).values()}
            runs = {f"runs/{p.name}" for p in (self.EXAMPLES / case / "runs").iterdir()}
            self.assertEqual(read, runs, case)


class TestIndexVerdicts(unittest.TestCase):
    """A row of VALIDATION.md follows the committed results: flip one, and it changes."""

    EXAMPLES = Path(__file__).resolve().parents[1]
    # Rows whose verdict is typed, with the reason why no committed result supplies it.
    TYPED = {}

    @classmethod
    def setUpClass(cls):
        import registry
        cls.registry = registry
        cls.rows = {}
        for path in sorted(cls.EXAMPLES.glob("*/bench.toml")) + sorted(
                (cls.EXAMPLES / "_sweeplib/rows").glob("*.toml")):
            frag = tomllib.loads(path.read_text())
            frag["_path"] = str(path)
            frag["_base"] = str(path.parent if path.name == "bench.toml" else registry.REPO)
            for row in frag.get("row", []):
                if row["evidence"] != "none":
                    cls.rows[row["manifest_id"]] = (frag, row)
        manifest = tomllib.loads((cls.EXAMPLES / "manifest.toml").read_text())
        cls.manifest = {e["id"]: e for v in manifest.values() if isinstance(v, list)
                        for e in v if isinstance(e, dict)}

    def setUp(self):
        self.addCleanup(self.registry._JSON_CACHE.clear)
        self.addCleanup(self.registry._TEXT_CACHE.clear)

    def text(self, mid, json_files=(), texts=()):
        """The row as the index shows it, with some committed files replaced."""
        frag, row = self.rows[mid]
        self.registry._JSON_CACHE.clear()
        self.registry._TEXT_CACHE.clear()
        for name, doc in json_files:
            self.registry._JSON_CACHE[os.path.join(frag["_base"], name)] = doc
        for name, content in texts:
            self.registry._TEXT_CACHE[os.path.join(frag["_base"], name)] = content
        return self.registry.row_text(frag, row, self.manifest)[0]

    def with_text(self, mid, spec, new):
        """Replace the captured group in a log."""
        content = (Path(self.rows[mid][0]["_base"]) / spec["log"]).read_text()
        out = re.sub(spec["re"], lambda m: m[0][:m.start(1) - m.start()] + new(m[1])
                     + m[0][m.end(1) - m.start():], content)
        self.assertNotEqual(out, content, spec)
        return self.text(mid, texts=[(spec["log"], out)])

    def test_only_the_listed_rows_have_a_typed_verdict(self):
        typed = set()
        for mid, (_, row) in self.rows.items():
            if "text" in row.get("verdict", {"text": ""}):
                typed.add(mid)
            else:  # the word comes first, and nothing typed stands before it
                self.assertRegex(row["result"], r"^\**\{verdict\}", mid)
        self.assertEqual(typed, set(self.TYPED))

    def test_every_row_that_reads_results_needs_the_rule(self):
        frag, row = self.rows["wall_heatflux"]
        for change in ({"verdict": None}, {"verdict": {}}, {"result": "**PASS** — {g.pass} PASS"},
                       {"gates": {"g": {k: v for k, v in row["gates"]["g"].items() if k != "expect"}}}):
            with self.subTest(change=change), self.assertRaises(self.registry.Fatal):
                self.registry.row_text(frag, {**row, **change}, self.manifest)

    # What may happen to one gate, as JSON and as text; "" removes it.
    BROKEN = {"FAIL": "FAIL", "null": None, "NaN": float("nan"),
              "infinite": float("inf"), "unknown word": "SKIPPED",
              "WITHHELD": "WITHHELD", "gone": ""}

    def word(self, frag, row):
        """The verdict of a row, or None if the generator stops."""
        real, said = self.registry.resolve_verdict, []

        def spy(*args):
            said.append(real(*args))
            return said[-1]
        with mock.patch.object(self.registry, "resolve_verdict", spy):
            try:
                self.registry.row_text(frag, row, self.manifest)
            except self.registry.Fatal:
                return None
        return said[-1]

    def copy_of(self, mid, d):
        """The row on a copy of every file it reads; also those files."""
        frag, row = self.rows[mid]
        reg, caches = self.registry, (self.registry._JSON_CACHE, self.registry._TEXT_CACHE,
                                      self.registry._PY_CACHE)
        for cache in caches:
            cache.clear()
        reg.row_text(frag, row, self.manifest)
        read = {Path(p) for cache in caches for p in cache}
        for spec in [*row.get("gates", {}).values(), *row.get("count", {}).values()]:
            if "glob" in spec:
                base = Path(frag["_base"])
                read |= set(base.glob(spec["glob"])) - {base / n for n in spec.get("exclude", [])}
        copies = []
        for path in sorted(read):
            copy = Path(d) / path.relative_to(reg.REPO)
            copy.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(path, copy)
            copies.append(copy)
        for cache in caches:
            cache.clear()
        base = Path(d) / Path(frag["_base"]).relative_to(reg.REPO)
        return {**frag, "_base": str(base)}, row, copies

    def places(self, base, row):
        """`(name, file, change, status)` for each gate: `change(value)` breaks it."""
        reg = self.registry
        today = dict(reg.resolve_values(row, str(base), "")[1])
        today.update(reg.resolve_checks(row, str(base), "")[1])
        if "file" in row["verdict"]:
            doc = json.loads((base / row["verdict"]["file"]).read_text())
            today["verdict"] = reg.status_of(reg.dig(doc, row["verdict"]["path"], ""))
        elif "log" in row["verdict"]:
            today["verdict"] = reg.status_of(reg.log_capture(str(base), row["verdict"], "re", ""))

        def at(name, path, key):  # one value of a JSON
            def change(value):
                doc = json.loads((base / name).read_text())
                steps = [int(x) if x.lstrip("-").isdigit() else x
                         for x in re.findall(r"[^.\[\]]+", path)] + key
                *way, last = steps
                node = doc
                for step in way:
                    node = node[step]
                if value == "":
                    del node[last]
                else:
                    node[last] = value
                return json.dumps(doc)
            return change

        def match(name, pattern, i, group=1):  # one match in a text
            def change(value):
                content = (base / name).read_text()
                m = list(re.finditer(pattern, content, re.M))[i]
                if value == "":
                    return content[:m.start()] + content[m.end():]
                return content[:m.start(group)] + str(value) + content[m.end(group):]
            return change

        verdict = row["verdict"]
        named = [("verdict", verdict)] if "file" in verdict or "log" in verdict else []
        for kind in ("value", "check"):
            named += [(f"{kind} {k}", v) for k, v in row.get(kind, {}).items() if v.get("gated", True)]
        for what, spec in named:
            status = today.get(what.split()[-1])
            if "log" in spec:
                yield what, spec["log"], match(spec["log"], spec["re"], 0), status
            else:
                yield what, spec["file"], at(spec["file"], spec["path"], []), status
        for key, spec in row.get("gates", {}).items():
            names = [spec["file"]] if "file" in spec else [
                n for n in (str(p.relative_to(base)) for p in sorted(base.glob(spec["glob"])))
                if n not in spec.get("exclude", [])]
            for name in names:
                if "re" in spec:
                    # With named groups they are numbers, see `counts` below.
                    pattern = re.compile(spec["re"], re.M)
                    found = list(pattern.finditer((base / name).read_text()))
                    numbers = "status" not in pattern.groupindex and pattern.groupindex
                    for group in numbers or ["status" if pattern.groupindex else 1]:
                        for i in range(len(found)):
                            yield (f"gates {key} {name} {i} {group}", name,
                                   match(name, spec["re"], i, group),
                                   "FAIL" if numbers else reg.status_of(found[i][group]))
                elif "counts" in spec:
                    for path in spec["counts"].values():
                        # A word is not a number, so nothing here can say FAIL.
                        yield f"gates {key} {path}", name, at(name, path, []), "FAIL"
                elif "list" in spec:
                    yield f"gates {key} as a whole", name, at(name, spec["list"], []), "FAIL"
                    items = reg.dig(json.loads((base / name).read_text()), spec["list"], "")
                    keys = list(items) if isinstance(items, dict) else range(len(items))
                    keys = [k for k in keys if all(items[k][f] == v for f, v in spec.get("where", {}).items())]
                    ways = [[k] for k in keys]
                    if "flatten" in spec:
                        inner = {k: items[k][spec["flatten"]] for k in keys}
                        ways = [[k, spec["flatten"], i] for k in keys for i in
                                (inner[k] if isinstance(inner[k], dict) else range(len(inner[k])))]
                    for way in ways:
                        k = " ".join(map(str, way))
                        if spec["status"] != ".":
                            way.append(spec["status"])
                        now = items
                        for step in way:
                            now = now[step]
                        yield (f"gates {key} {k}", name, at(name, spec["list"], way),
                               reg.status_of(now, spec.get("words")))
                elif "status" in spec:
                    now = reg.dig(json.loads((base / name).read_text()), spec["status"], "")
                    yield (f"gates {key} {name}", name, at(name, spec["status"], []),
                           reg.status_of(now, spec.get("words")))

    def test_a_broken_result_never_keeps_the_word(self):
        """Each gate of each row broken in each way, and each file missing or empty."""
        seen = 0
        for mid in sorted(set(self.rows) - set(self.TYPED)):
            with tempfile.TemporaryDirectory() as d:
                frag, row, files = self.copy_of(mid, d)
                base, shown = Path(frag["_base"]), self.word(frag, row)

                def check(what, path, content):
                    nonlocal seen
                    seen += 1
                    old = path.read_bytes()
                    if content is None:
                        path.unlink()
                    else:
                        path.write_text(content)
                    for cache in (self.registry._JSON_CACHE, self.registry._TEXT_CACHE,
                                  self.registry._PY_CACHE):
                        cache.pop(str(path), None)
                    said = self.word(frag, row)
                    for cache in (self.registry._JSON_CACHE, self.registry._TEXT_CACHE,
                                  self.registry._PY_CACHE):
                        cache.pop(str(path), None)
                    path.write_bytes(old)
                    with self.subTest(row=mid, broken=what, said=said):
                        if said is None:
                            return
                        self.assertNotEqual(said, shown)
                        if what.endswith("-> FAIL"):
                            self.assertIn("FAIL", said)

                for path in files:
                    check(f"{path.name} missing", path, None)
                    check(f"{path.name} empty", path, "")
                    if path.suffix == ".json":
                        check(f"{path.name} {{}}", path, "{}")
                for place, name, change, status in self.places(base, row):
                    for how, value in self.BROKEN.items():
                        if how == status:  # it says so already
                            continue
                        if how == "null" and place.startswith("check") and row["check"][
                                place.split()[1]].get("equals") == "@null":
                            continue  # and here null is what the gate asks for
                        content = change(value)
                        if place.startswith("check") and how == "FAIL" and row["check"][
                                place.split()[1]].get("equals") == "FAIL":
                            content = change("PASS")
                        check(f"{place} -> {how}", base / name, content)
        self.assertGreater(seen, 9000)

    def test_a_repaired_failure_does_not_hide_a_new_one(self):
        """For every declared failure: repaired, and any one other gate broken instead."""
        real, seen = self.registry.resolve_verdict, 0
        for mid, (frag, row) in self.rows.items():
            if "misses" not in row:
                continue
            with mock.patch.object(self.registry, "resolve_verdict", side_effect=real) as spy:
                self.registry.row_text(frag, row, self.manifest)
            _, base, gates, where = spy.call_args.args
            shown = real(row, base, gates, where)
            self.assertEqual(shown, row["verdict"]["declared"], mid)
            failed = [i for i, gate in enumerate(gates) if gate[2] == "FAIL"]
            passed = [i for i, gate in enumerate(gates) if gate[2] == "PASS"]
            for i in failed:
                repaired = [(*g[:2], "PASS") if n == i else g for n, g in enumerate(gates)]
                if len(failed) > 1:
                    self.assertNotEqual(real(row, base, repaired, where), shown, (mid, gates[i]))
                for j in passed:
                    seen += 1
                    swapped = [(*g[:2], "FAIL") if n == j else g for n, g in enumerate(repaired)]
                    said = real(row, base, swapped, where)
                    self.assertIn("FAIL", said)
                    self.assertNotEqual(said, shown, (mid, gates[i], gates[j]))
        self.assertGreater(seen, 9000)

    def test_a_swap_in_the_result_file_changes_the_word(self):
        path = self.EXAMPLES / "bench_riemann_suite/results.json"
        doc = json.loads(path.read_text())
        words = [case["l1_verdict"] for case in doc["cases"]]
        doc["cases"][words.index("FAIL")]["l1_verdict"] = "PASS"
        doc["cases"][words.index("PASS")]["l1_verdict"] = "FAIL"
        shown = self.text("riemann_suite", json_files=[("results.json", doc)])
        self.assertTrue(shown.startswith("**FAIL, not as declared** (band defect"), shown[:60])
        self.assertIn("15 of 40 cases", shown)

    def test_a_stored_number_of_failed_gates_is_a_fail(self):
        for mid, (frag, row) in self.rows.items():
            for spec in row.get("gates", {}).values():
                if "counts" in spec and re.match(r"\**PASS", self.text(mid)):
                    path = Path(frag["_base"]) / spec["file"]
                    doc = json.loads(path.read_text())
                    *way, last = spec["counts"].get("FAIL", "none").split(".")
                    if last == "none":
                        continue
                    node = doc
                    for step in way:
                        node = node[step]
                    node[last] = 5
                    self.assertRegex(self.text(mid, json_files=[(spec["file"], doc)]), r"^\**FAIL", mid)

    # Benchmarks whose sweep.py judges the committed records and stores its verdicts in a
    # text: the arguments, the text, and one record with a value to break.
    JUDGED = {
        "stokes_first": ("bench_stokes_first", ["--no-plots"], "out/recheck.txt",
                         "out/json/profile_ny512.json", "samples[0].l2_rel"),
        "prandtl_meyer": ("bench_prandtl_meyer", ["--judge-only"], "RESULTS.md",
                          "results/m3_t10.json", "downstream.m2_rel"),
        "viscous_couette": ("bench_viscous_analytic", ["--plot"], "README.md",
                            "out/json/couette_relax_ny32.json", "tau_lo_rel_err"),
    }

    def judge(self, case, args, d):
        """Run sweep.py on a copy; nothing is simulated."""
        copy = Path(d) / "examples" / case
        if not copy.exists():
            shutil.copytree(self.EXAMPLES / case, copy, ignore=shutil.ignore_patterns("plots"))
            shutil.copytree(self.EXAMPLES / "_sweeplib", copy.parent / "_sweeplib")
            (copy / "plots").mkdir()
        subprocess.run([sys.executable, copy / "sweep.py", *args], capture_output=True)
        return copy

    def test_the_stored_verdicts_are_those_of_the_committed_records(self):
        for mid, (case, args, stored, _, _) in self.JUDGED.items():
            with self.subTest(row=mid), tempfile.TemporaryDirectory() as d:
                copy = self.judge(case, args, d)
                pattern = self.rows[mid][1]["gates"]["checks"]["re"]
                now, committed = (re.findall(r"^.*(?:PASS|FAIL|WITHHELD).*$", (at / stored).read_text(), re.M)
                                  for at in (copy, self.EXAMPLES / case))
                self.assertTrue(re.search(pattern, (copy / stored).read_text(), re.M))
                self.assertEqual(now, committed)

    def test_a_broken_record_reaches_the_index_through_sweep(self):
        for mid, (case, args, _, record, path) in self.JUDGED.items():
            with self.subTest(row=mid), tempfile.TemporaryDirectory() as d:
                copy = self.judge(case, args, d)
                doc = json.loads((copy / record).read_text())
                *way, last = [int(x) if x.isdigit() else x for x in re.findall(r"[^.\[\]]+", path)]
                node = doc
                for step in way:
                    node = node[step]
                node[last] = 0.5
                (copy / record).write_text(json.dumps(doc))
                self.judge(case, args, d)
                self.registry._JSON_CACHE.clear()
                self.registry._TEXT_CACHE.clear()
                frag, row = self.rows[mid]
                self.assertEqual(self.word({**frag, "_base": str(copy)},
                                           {k: v for k, v in row.items() if k != "quote"}
                                           | {"result": "{verdict}"}), "**FAIL**")

    def test_a_repaired_cone_does_not_hide_another_failure(self):
        """The numbers of failed cones stay 24 and 1."""
        doc = json.loads((self.EXAMPLES / "bench_axisymmetric/out/summary.json").read_text())
        doc["m2_t10_n40_dbeta"] = 0.1
        shown = self.text("axisym_cone_taylor_maccoll", json_files=[("out/summary.json", doc)])
        self.assertTrue(shown.startswith("**FAIL, not as declared**"), shown[:60])

    def test_a_gate_without_a_result_is_not_a_pass(self):
        """The cases of the review of 2026-12-31."""
        def change(mid, name, edit):
            doc = json.loads((Path(self.rows[mid][0]["_base"]) / name).read_text())
            edit(doc)
            return self.text(mid, json_files=[(name, doc)])
        shown = change("moving_ibm_nozzle", "out/summary.json",
                       lambda d: d["gates"].update(galilean="MISSING"))
        self.assertTrue(shown.startswith("**INCOMPLETE (6/7 gates, 0 FAIL)**"), shown[:60])
        shown = change("turbulence_sst", "out/summary.json",
                       lambda d: [g.update(status="WITHHELD") for g in d["gates"][1:]])
        self.assertTrue(shown.startswith("**INCOMPLETE (1/15 gates, 0 FAIL, 14 WITHHELD)**"), shown[:60])

    def test_deleted_result_files_are_missed(self):
        frag, row = self.rows["verification_freestream_preservation"]
        with tempfile.TemporaryDirectory() as d:
            results = Path(d) / "results"
            shutil.copytree(Path(frag["_base"]) / "results", results)
            for path in sorted(results.glob("*.csv")):
                if path.name not in ("conservation.csv", "conservation_negative_control.csv"):
                    path.unlink()
            text = self.registry.row_text({**frag, "_base": d}, row, self.manifest)[0]
        self.assertTrue(text.startswith("INCOMPLETE"), text[:40])

    def test_a_printed_pass_does_not_outrank_a_value_outside_its_band(self):
        spec = self.rows["isentropic_vortex"][1]["value"]["order"]
        self.assertTrue(self.text("isentropic_vortex").startswith("PASS"))
        self.assertTrue(self.with_text("isentropic_vortex", spec, lambda old: "0.710")
                        .startswith("FAIL — fitted order 0.710"))

    def test_the_sedov_summary_is_the_score_of_the_committed_files(self):
        case = self.EXAMPLES / "bench_sedov_blast"
        with tempfile.TemporaryDirectory() as d:
            copy = Path(d) / case.name
            shutil.copytree(case, copy, ignore=shutil.ignore_patterns("summary.json", "plots"))
            subprocess.run([sys.executable, copy / "sweep.py", "--gate-only"], capture_output=True)
            self.assertEqual((copy / "summary.json").read_text(), (case / "summary.json").read_text())

    def test_a_withheld_sedov_point_is_not_a_pass(self):
        def change(doc):
            for point in doc["points"]:
                point["verdict"] = "PASS"
            doc["points"][0]["verdict"], doc["n_withheld"] = "WITHHELD", 1
        doc = json.loads((self.EXAMPLES / "bench_sedov_blast/summary.json").read_text())
        change(doc)
        shown = self.text("bench_sedov_blast", json_files=[("summary.json", doc)])
        self.assertTrue(shown.startswith(
            "**INCOMPLETE, some points WITHHELD** — 35 PASS / 0 FAIL / 1 WITHHELD"), shown[:80])

    def test_digests_that_differ_between_rank_counts_fail_the_row(self):
        row = self.rows["restart_determinism"][1]
        for key in ("digest_fixed_np4", "digest_alone_np2"):
            self.assertTrue(self.with_text("restart_determinism", row["check"][key],
                                           lambda old: "1, 2").startswith("FAIL"), key)


class TestNoMachineName(unittest.TestCase):
    """Only the host label may say where a record was made."""

    READS = re.compile(r"hostname|nodename|getfqdn|platform\.(node|uname)\b|uname\(\)\[1\]"
                       r"|\buname[\"', ]+(-[a-z]*[an]|--(all|nodename))"
                       r"|Command::new\(\"uname\"\)", re.I)
    ALLOWED = {"test_sweeplib.py"}  # fakes a machine name

    def test_no_script_or_program_reads_the_machine_name(self):
        root = Path(__file__).resolve().parents[2]
        found, seen = [], 0
        for path in (p for d in ("examples", "crates", "tests", ".github")
                     for p in (root / d).rglob("*")):
            if path.suffix not in (".py", ".rs", ".sh", ".c", ".yml", ".yaml") or path.name in self.ALLOWED:
                continue
            seen += 1
            for n, line in enumerate(path.read_text(errors="replace").splitlines(), 1):
                if self.READS.search(line):
                    found.append(f"{path.relative_to(root)}:{n}: {line.strip()}")
        self.assertGreater(seen, 0)
        self.assertEqual(found, [], "use the host label instead")

    def test_the_pattern_sees_every_way_to_ask(self):
        for line in ('Command::new("uname").arg("-n")', "subprocess.run(['uname', '-n'])", "uname -a",
                     "run: hostname -s", "os.uname().nodename", "platform.node()"):
            self.assertRegex(line, self.READS)
        for line in ("uname -m", "uname -sm; rustc -V", "os.uname().machine", '["uname", "-m"]'):
            self.assertNotRegex(line, self.READS)


class TestRecordedHosts(unittest.TestCase):
    """The host fields of the committed records hold labels, not machine names."""

    # a platform, with the letter of a Mac or the tag of an unlabelled machine;
    # and what recorders wrote before there were labels
    LABEL = re.compile(r"((linux|macos)-(x86_64|aarch64|arm64)(-[a-z]|-[0-9a-f]{6})?"
                       r"|x86_64-linux|unknown|local)( \(\w+\))?")

    def hosts(self, value, key=""):
        if isinstance(value, dict):
            for k, v in value.items():
                yield from self.hosts(v, k)
        elif isinstance(value, list):
            for v in value:
                yield from self.hosts(v, key)
        elif isinstance(value, str) and re.search(r"(^|_)hosts?(_|$)", key):
            yield value

    def in_file(self, path):
        text = path.read_text(errors="replace")
        if path.suffix == ".json":
            return list(self.hosts(json.loads(text)))
        if path.suffix == ".log":  # `host=x`, a line `host = x`, and OpenMPI's `[name][[1,1],0]`
            return re.findall(r"\bhost=([^\s,)]+)", text) \
                + re.findall(r"^#?\s*host\s*[=:]\s*(?!an )([^\s,]+)", text, re.M | re.I) \
                + re.findall(r"^\[([^\]\s]+)\]\[\[\d+,", text, re.M)
        found = re.findall(r"^#.*?\bhost\s*[=:]\s*([^\s,]+)", text, re.M)
        rows = csv.DictReader(line for line in text.splitlines() if not line.startswith("#"))
        return found + [row["host"] for row in rows if row.get("host")]

    @needs_git
    def test_every_recorded_host_is_a_label(self):
        root = Path(__file__).resolve().parents[2]
        listed = subprocess.run(["git", "ls-files", "-z", "*.json", "*.csv", "*.log"], cwd=root,
                                capture_output=True, text=True)
        self.assertEqual(listed.returncode, 0, listed.stderr)
        seen, bad = 0, []
        for name in filter(None, listed.stdout.split("\0")):
            hosts = self.in_file(root / name)
            seen += len(hosts)
            bad += [name for host in hosts if not self.LABEL.fullmatch(host)]
        self.assertGreater(seen, 0)
        self.assertEqual(sorted(set(bad)), [], "these records name a machine")

    def test_a_log_is_read_for_hosts(self):
        with tempfile.TemporaryDirectory() as d:
            log = Path(d) / "x.log"
            log.write_text("# host = linux-x86_64\n[real-name][[43852,1],0][btl_tcp_proc.c:266] warning\n"
                           "STATUS: done host=other-name\n")
            self.assertEqual(sorted(self.in_file(log)), ["linux-x86_64", "other-name", "real-name"])

    def test_each_run_of_2026_12_31_names_its_label(self):
        logs = sorted((Path(__file__).resolve().parents[1]).glob("**/runs/*2026-12-31*.log"))
        self.assertEqual(len(logs), 14)
        for log in logs:
            self.assertEqual(set(self.in_file(log)), {"linux-x86_64"}, log)


if __name__ == "__main__":
    unittest.main()
