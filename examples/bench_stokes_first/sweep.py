#!/usr/bin/env python3
"""Run, re-check and plot the `bench_stokes_first` ladders.

Two uses:

* ``--run`` dispatches the whole case set to the Mac minis through
  ``~/projects/fleet/bin/mac-run`` — one job per Mac, each running its cases
  concurrently on that Mac — then pulls the JSON records back into
  ``out/json/``. Every number in this benchmark comes from a Mac; the host is
  recorded inside each JSON.
* with no flags it reads the committed ``out/json/*.json`` and re-derives every
  gate verdict and plot, so the figures rebuild on any box.

The bands below are declared here and in README §4, and they were fixed before
the first ladder was run. The arithmetic is deliberately duplicated: the Rust
binary writes raw per-level numbers only (L2 errors, profiles, thicknesses) and
writes **no verdict**, so a bug in the Rust reduction cannot pass a gate by also
writing its own pass.

Usage:
    python3 examples/bench_stokes_first/sweep.py --run      # on linux-x86_64
    python3 examples/bench_stokes_first/sweep.py            # re-check + plot
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shlex
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import mac_host, not_rewritten, record_stamps  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "bench_stokes_first"
JSON_DIR = CASE / "out" / "json"
RECHECK = JSON_DIR.parent / "recheck.txt"
PLOTS = CASE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
BIN = "bench_stokes_first"

# ── the case set ────────────────────────────────────────────────────────────
# Spatial ladder: 4 wall-normal levels, dt from the solver's own CFL estimate.
SPACE_NY = [64, 128, 256, 512]
# Temporal ladder: one grid, 6 time steps spanning a factor of 32.
# `steps-t1` is the number of steps to T1 = 5e-3 s, so dt = T1/k and the three
# sample times T1, 2*T1, 4*T1 all land on whole steps at every level.
#
# The grid was COARSENED from ny = 32 to ny = 16 and the ladder shifted upward
# (k = 120..3840 -> 60..1920) on 2026-12-05, before the re-run, because at
# ny = 32 the two finest rungs of this ladder sat on the f64 round-off floor at
# the latest sample time (README section 7.1). `dt_cfl` here is acoustic-
# dominated -- lambda = 1406.4 + 347.1*ny + 2*ny^2 1/s -- so halving ny almost
# halves lambda and doubles the stable dt at a fixed effective CFL. Doubling
# every dt multiplies a third-order truncation error by 8 at every rung while
# halving the number of steps the finest rung takes, which lowers the round-off
# floor it accumulates. The coarsest rung stays at an effective CFL of 0.62,
# i.e. the same place in the stability region the ny = 32 ladder's coarsest
# rung occupied (0.607).
TIME_NY = 16
TIME_K = [60, 120, 240, 480, 960, 1920]
# Thickness gate: one fine grid, 9 log-spaced samples over exactly one decade.
TH_NY = 512

# Per-case wall-clock caps [s]. A run that hits its cap exits 3 and is INCOMPLETE.
CAP_SMALL = 900.0
CAP_LARGE = 2400.0

# ── bands, declared before the first run (README §4) ────────────────────────
BAND_SPACE_ORDER = (1.70, 2.30)   # 2nd-order central viscous Laplacian
BAND_SPACE_L2_FINEST = 1.0e-2     # relative L2 at ny = 512, each sample time
BAND_TIME_ORDER = (2.70, 3.30)    # SSP-RK3, measured by self-convergence
# Per-rung noise-floor rule for the self-convergence ladder. See README 4.2.
# The number 1.0e-12 is unchanged from the rule it replaces; what changed is
# that it is now applied to EVERY consecutive difference instead of only to the
# largest one, which is what let a saturated rung into the fit.
BAND_TIME_NOISE_FLOOR = 1.0e-12   # EVERY retained consecutive difference must exceed this
BAND_TIME_RATIO_MIN = 4.0         # ... and must decay by at least this much per rung
BAND_TIME_MIN_RUNGS = 3           # ... and at least this many rungs must survive
BAND_THETA_EXPONENT = (0.48, 0.52)  # theta ~ sqrt(nu t)  =>  exponent 1/2
BAND_THETA_RATIO = 0.02           # |theta/theta_exact - 1| at every sample
BAND_U_TOP = 1.0e-5               # far-field boundary must stay unreached
BAND_MACH = 1.0e-5                # incompressible limit must be maintained
BAND_SELFCHECK = 1.0e-9           # erfc reference + its two integral constants
BAND_BC_EQUIV = 1.0e-13           # MovingNoSlipWall(0) vs shipped NoSlipWall


def case_name(kind: str, **kw) -> str:
    if kind == "space":
        return f"profile_ny{kw['ny']}"
    if kind == "time":
        return f"time_ny{TIME_NY}_k{kw['k']:05d}"
    return f"thickness_ny{kw['ny']}"


def all_cases() -> list[dict]:
    """Every case, with the argv it needs and a rough cost weight."""
    cases = []
    for ny in SPACE_NY:
        cases.append(
            dict(
                name=case_name("space", ny=ny),
                argv=["--mode", "profile", "--ny", str(ny),
                      "--max-secs", str(CAP_LARGE if ny >= 256 else CAP_SMALL)],
                weight=ny * ny,
            )
        )
    for k in TIME_K:
        cases.append(
            dict(
                name=case_name("time", k=k),
                argv=["--mode", "profile", "--ny", str(TIME_NY),
                      "--steps-t1", str(k), "--max-secs", str(CAP_SMALL)],
                weight=k * 4,
            )
        )
    cases.append(
        dict(
            name=case_name("thickness", ny=TH_NY),
            argv=["--mode", "thickness", "--ny", str(TH_NY),
                  "--max-secs", str(CAP_LARGE)],
            weight=TH_NY * TH_NY,
        )
    )
    return cases


# ── dispatch ────────────────────────────────────────────────────────────────

def split_cases(cases: list[dict], n: int) -> list[list[dict]]:
    """Greedy longest-processing-time split, heaviest case first."""
    buckets: list[list[dict]] = [[] for _ in range(n)]
    loads = [0] * n
    for c in sorted(cases, key=lambda c: -c["weight"]):
        i = loads.index(min(loads))
        buckets[i].append(c)
        loads[i] += c["weight"]
    return buckets


def remote_script(cases: list[dict]) -> str:
    """One shell command that runs this bucket's cases concurrently on a Mac
    and fails if any of them does."""
    lines = [
        "set -u",
        f"mkdir -p {shlex.quote(str(JSON_DIR.relative_to(ROOT)))}",
        f"cargo build --release --example {BIN} || exit 1",
        "rc=0",
    ]
    for c in cases:
        rel = JSON_DIR.relative_to(ROOT) / f"{c['name']}.json"
        argv = " ".join(shlex.quote(a) for a in c["argv"])
        lines.append(
            f"( RAYON_NUM_THREADS=2 ./target/release/examples/{BIN} {argv} "
            f"--out {shlex.quote(str(rel))} > out_{c['name']}.log 2>&1 "
            f"|| echo FAILED {c['name']} ) &"
        )
    lines += [
        "wait",
        # Any case that failed left a FAILED marker in its log stream; also
        # treat a missing JSON as a failure.
    ]
    for c in cases:
        rel = JSON_DIR.relative_to(ROOT) / f"{c['name']}.json"
        lines.append(f"test -s {shlex.quote(str(rel))} || {{ echo MISSING {c['name']}; rc=1; }}")
        lines.append(f"tail -3 out_{c['name']}.log")
    lines.append("exit $rc")
    return "\n".join(lines)


def run_local() -> int:
    """Run every case here, sequentially, with `cargo run`. No Mac, no mac-run.

    This is the form the manifest quotes, so the gate is reproducible on any box
    that can build the workspace; `--run` is the faster path on linux-x86_64.
    """
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    build = subprocess.run(
        ["cargo", "build", "--release", "--example", BIN], cwd=ROOT, text=True
    )
    if build.returncode != 0:
        print(f"[local] cargo build exited {build.returncode}")
        return 1
    bad = 0
    for c in sorted(all_cases(), key=lambda c: c["weight"]):
        out = JSON_DIR / f"{c['name']}.json"
        cmd = [str(ROOT / "target" / "release" / "examples" / BIN), *c["argv"],
               "--out", str(out.relative_to(ROOT))]
        print(f"[local] {c['name']}: {' '.join(cmd[1:])}", flush=True)
        rc = subprocess.run(cmd, cwd=ROOT, text=True).returncode
        if rc != 0:
            print(f"[local] {c['name']} exited {rc}")
            bad += 1
    return bad


def dispatch() -> int:
    hosts = ["macos-arm64-a", "macos-arm64-b"]
    buckets = split_cases(all_cases(), len(hosts))
    procs = []
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    for host, bucket in zip(hosts, buckets):
        if not bucket:
            continue
        cmd = [
            str(MAC_RUN), "--host", mac_host(host),
            "--pull", str((JSON_DIR).relative_to(ROOT)),
            "--", remote_script(bucket),
        ]
        log = CASE / f"out/mac_{host}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        print(f"[dispatch] {host}: {', '.join(c['name'] for c in bucket)}", flush=True)
        procs.append((host, log, subprocess.Popen(cmd, cwd=ROOT,
                                                  stdout=log.open("w"),
                                                  stderr=subprocess.STDOUT)))
    bad = 0
    for host, log, p in procs:
        rc = p.wait()
        print(f"[dispatch] {host} exit={rc} (log {log})", flush=True)
        if rc != 0:
            bad += 1
    return bad


# ── re-checking ─────────────────────────────────────────────────────────────

# Everything whose content can change a recorded number. Deliberately NOT the
# commit id: a doc-only commit must not look like drift, and a crate change on a
# branch that never touched this directory must.
SOURCE_PATHS = [
    "crates",
    "Cargo.lock",
    "Cargo.toml",
    "examples/bench_stokes_first/main.rs",
    "examples/bench_stokes_first/common.rs",
]


def repo_commit() -> dict:
    """What produced a set of records: the commit, and a fingerprint of the
    source that can actually change their digits.

    Recorded next to the JSON records and compared against them on every
    re-check, because this benchmark has been bitten once already: its
    predecessor's records were produced at one commit and merged at another
    after `crates/field_efvm_solver` had been reworked underneath them, and nothing
    noticed (README section 7.4). A stamp does not stop the drift, but it makes
    it visible instead of silent.

    The *comparison* is on `fingerprint`, the git object ids of `SOURCE_PATHS`,
    not on `commit`. Re-checking, or merging a documentation change, must not
    look like drift; a change to `crates/` must, even when this directory was
    untouched. `dirty` records whether any of those paths had uncommitted
    changes, in which case the fingerprint understates what was really run.
    """
    def git(*a: str) -> str:
        try:
            return subprocess.run(["git", *a], cwd=ROOT, text=True,
                                  capture_output=True, timeout=60).stdout.strip()
        except Exception:
            return ""
    fp = {}
    for path in SOURCE_PATHS:
        oid = git("rev-parse", f"HEAD:{path}")
        if oid:
            fp[path] = oid
    return {
        "commit": git("rev-parse", "HEAD"),
        "short": git("rev-parse", "--short", "HEAD"),
        "dirty": bool(git("status", "--porcelain", "--", *SOURCE_PATHS)),
        "fingerprint": fp,
    }


def write_provenance() -> None:
    prov = repo_commit()
    prov["cases"] = [c["name"] for c in all_cases()]
    (JSON_DIR / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")


def check_provenance(rep: "Report") -> None:
    """Warn loudly if the committed records were not made at this commit."""
    p = JSON_DIR / "provenance.json"
    now = repo_commit()
    if not p.exists():
        rep.note("provenance: out/json/provenance.json is missing — the commit "
                 "these records were produced at is unknown")
        return
    prov = json.loads(p.read_text())
    if not now["commit"]:
        rep.note(f"provenance: records produced at {prov.get('short', '?')}"
                 f"{' (dirty tree)' if prov.get('dirty') else ''}; "
                 "this tree's commit could not be read")
        return
    was, is_ = prov.get("fingerprint") or {}, now["fingerprint"]
    moved = sorted(k for k in set(was) | set(is_) if was.get(k) != is_.get(k))
    rep.note(
        f"provenance: records produced at {prov.get('short', '?')}"
        f"{' (DIRTY TREE)' if prov.get('dirty') else ''}; this tree is at "
        f"{now['short']}{' (DIRTY TREE)' if now['dirty'] else ''} — "
        + ("result-bearing source UNCHANGED since" if not moved else
           f"source that can change these digits has MOVED since: {', '.join(moved)}."
           " Re-run with --run or --run-local before trusting them;")
        + f" compared on {len(is_)} path(s): {', '.join(sorted(is_))}"
    )


def load(name: str) -> dict | None:
    p = JSON_DIR / f"{name}.json"
    if not p.exists():
        return None
    return json.loads(p.read_text())


def fit_slope(xs: list[float], ys: list[float]) -> float:
    """Least-squares slope of log y against log x."""
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    n = len(lx)
    mx, my = sum(lx) / n, sum(ly) / n
    num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = sum((a - mx) ** 2 for a in lx)
    return num / den


def rms(v: list[float]) -> float:
    return math.sqrt(sum(x * x for x in v) / len(v))


class Report:
    def __init__(self) -> None:
        self.lines: list[str] = []
        self.fails: list[str] = []
        self.withheld: list[str] = []

    def check(self, ok: bool, label: str, detail: str) -> bool:
        self.lines.append(f"  [{'PASS' if ok else 'FAIL'}] {label}: {detail}")
        if not ok:
            self.fails.append(f"{label}: {detail}")
        return ok

    def note(self, text: str) -> None:
        self.lines.append(f"         {text}")

    def withhold(self, label: str, why: str) -> None:
        self.lines.append(f"  [WITHHELD] {label}: {why}")
        self.withheld.append(f"{label}: {why}")


def guards(rep: Report, name: str, d: dict) -> None:
    rep.check(d["stop_reason"] == "complete", f"{name} completed",
              f"stop_reason={d['stop_reason']!r}")
    worst_sc = max(d["reference_self_check"].values())
    rep.check(worst_sc < BAND_SELFCHECK, f"{name} erfc reference",
              f"worst self-check residual {worst_sc:.3e} < {BAND_SELFCHECK:.0e}")
    bc = d["movingwall_vs_shipped_noslip_rel"]
    rep.check(bc < BAND_BC_EQUIV, f"{name} wall BC reduces to shipped NoSlipWall",
              f"{bc:.3e} < {BAND_BC_EQUIV:.0e}")
    ut = max(s["u_top_over_U"] for s in d["samples"])
    rep.check(ut < BAND_U_TOP, f"{name} far field unreached",
              f"max u_top/U {ut:.3e} < {BAND_U_TOP:.0e}")
    ma = max(s["mach_max"] for s in d["samples"])
    rep.check(ma < BAND_MACH, f"{name} incompressible limit held",
              f"max Mach {ma:.3e} < {BAND_MACH:.0e}")


def gate_space(rep: Report) -> dict:
    rep.lines.append("Gate 1 — spatial order on a 4-level wall-normal ladder")
    runs = {ny: load(case_name("space", ny=ny)) for ny in SPACE_NY}
    missing = [ny for ny, d in runs.items() if d is None]
    if missing:
        rep.withhold("gate 1 (spatial order)", f"missing levels ny={missing}")
        return {}
    for ny, d in runs.items():
        guards(rep, f"ny={ny}", d)
    out = {"ny": SPACE_NY, "times": [], "l2": {}, "orders": {}}
    n_t = min(len(d["samples"]) for d in runs.values())
    for k in range(n_t):
        t = runs[SPACE_NY[-1]]["samples"][k]["t_actual_s"]
        l2 = [runs[ny]["samples"][k]["l2_rel"] for ny in SPACE_NY]
        p = -fit_slope([float(ny) for ny in SPACE_NY], l2)
        lo, hi = BAND_SPACE_ORDER
        rep.check(lo <= p <= hi, f"fitted spatial order at t={t:.4e} s",
                  f"{p:.4f} in [{lo}, {hi}]  (L2 = " +
                  ", ".join(f"{e:.4e}" for e in l2) + ")")
        rep.check(all(b < a for a, b in zip(l2, l2[1:])),
                  f"L2 ladder monotone at t={t:.4e} s",
                  " > ".join(f"{e:.3e}" for e in l2))
        rep.check(l2[-1] <= BAND_SPACE_L2_FINEST,
                  f"finest-grid L2 at t={t:.4e} s",
                  f"{l2[-1]:.4e} <= {BAND_SPACE_L2_FINEST:.0e}")
        out["times"].append(t)
        out["l2"][k] = l2
        out["orders"][k] = p
    out["runs"] = runs
    return out


def screen_rungs(diffs: list[float]) -> tuple[int, list[str], str | None]:
    """Apply the per-rung noise-floor rule to one self-convergence ladder.

    `diffs[i]` is ``||u_i - u_(i+1)||_2 / U`` for the ladder levels ordered
    coarsest-`dt`-first, so a converging ladder has `diffs` decreasing by about
    `2**p` per rung. Two things can end a self-convergence ladder, and they must
    not be confused:

    * **round-off saturation.** Once consecutive levels differ by only a few ulp
      of the profile, the difference stops shrinking. That rung measures f64
      arithmetic, not the time integrator, and including it in the fit drags the
      slope down. It is identified by the difference falling below
      `BAND_TIME_NOISE_FLOOR`, and it is *discarded* -- together with every
      finer rung, because the step count only grows from there, so a ladder
      cannot climb back off the floor.
    * **a genuine loss of convergence.** A rung that stops decaying while still
      well ABOVE the floor is a real failure of the scheme, and must be reported
      as one. It is identified by a decay ratio ``d_(k-1)/d_k`` below
      `BAND_TIME_RATIO_MIN` at a difference above the floor, and it is *not*
      discarded: the caller fails the gate.

    `BAND_TIME_RATIO_MIN = 4` is a factor-2 refinement decaying at local order
    2 -- strictly *outside* the pass band `BAND_TIME_ORDER`, whose lower edge is
    2.70. So a rung can survive this screen and still fail the gate; the screen
    cannot manufacture a pass. It also subsumes the weaker "within a few percent
    of the next one" test (two differences within a few percent have a ratio of
    about 1, far below 4).

    Returns ``(n_kept, notes, stall)``: the retained rungs are ``diffs[:n_kept]``,
    `notes` records every discarded rung, and `stall` is a message (otherwise
    `None`) when the ladder stalled above the floor.
    """
    notes: list[str] = []
    for i, d in enumerate(diffs):
        if d < BAND_TIME_NOISE_FLOOR:
            notes.append(
                f"rung {i + 1} discarded: ||u_k - u_(k+1)||/U = {d:.4e} is below "
                f"the {BAND_TIME_NOISE_FLOOR:.0e} f64 round-off floor, so it and "
                f"every finer rung measure arithmetic, not the integrator"
            )
            return i, notes, None
        if i == 0:
            continue
        r = diffs[i - 1] / d
        if r < BAND_TIME_RATIO_MIN:
            return i, notes, (
                f"the ladder stopped converging ABOVE the floor: rung {i + 1} is "
                f"{d:.4e} against rung {i}'s {diffs[i - 1]:.4e}, a decay ratio of "
                f"{r:.3f} < {BAND_TIME_RATIO_MIN} (local order "
                f"{math.log2(r):.3f}) while both are above the "
                f"{BAND_TIME_NOISE_FLOOR:.0e} floor. That is a convergence "
                f"failure, not round-off, and is not discarded"
            )
    return len(diffs), notes, None


def gate_time(rep: Report) -> dict:
    rep.lines.append("")
    rep.lines.append("Gate 2 — temporal order on a time-step ladder at fixed grid "
                     f"(ny = {TIME_NY})")
    runs = {k: load(case_name("time", k=k)) for k in TIME_K}
    missing = [k for k, d in runs.items() if d is None]
    if missing:
        rep.withhold("gate 2 (temporal order)", f"missing levels steps-t1={missing}")
        return {}
    for k, d in runs.items():
        guards(rep, f"k={k}", d)
    # The closed form cannot measure this: at fixed grid the O(dy^2) spatial
    # error is dt-independent and dominates, so the error against erfc is flat
    # down the ladder (reported below for the record). Self-convergence on
    # consecutive levels isolates the time integration.
    out = {"dt": [], "diff": [], "vs_exact": [], "richardson": []}
    n_t = min(len(d["profiles"]) for d in runs.values())
    for k in range(n_t):
        t = runs[TIME_K[-1]]["profiles"][k]["t_s"]
        u_w = runs[TIME_K[0]]["constants"]["U_wall_m_s"]
        prof = {kk: runs[kk]["profiles"][k]["u"] for kk in TIME_K}
        if len({len(p) for p in prof.values()}) != 1:
            rep.check(False, f"profiles comparable at t={t:.4e} s",
                      "ladder levels disagree on column length")
            continue
        dts = [runs[kk]["dt_s"] for kk in TIME_K]
        diffs = [
            rms([(a - b) / u_w for a, b in zip(prof[TIME_K[i]], prof[TIME_K[i + 1]])])
            for i in range(len(TIME_K) - 1)
        ]
        exact_err = [runs[kk]["samples"][k]["l2_rel"] for kk in TIME_K]
        rep.note(f"t={t:.4e} s  L2 vs erfc down the ladder: " +
                 ", ".join(f"{e:.4e}" for e in exact_err) +
                 "  (flat by construction — spatial error dominates)")
        if min(diffs) <= 0.0:
            rep.withhold(f"gate 2 at t={t:.4e} s", "a consecutive difference is zero")
            continue
        rep.note(f"t={t:.4e} s  ||u_k - u_(k+1)||/U down the ladder: " +
                 ", ".join(f"{e:.4e}" for e in diffs))
        # Per-rung noise-floor rule (README 4.2). Declared and committed before
        # this ladder was re-run; it replaces a rule that tested only the
        # LARGEST difference and therefore admitted a saturated rung.
        n_keep, notes, stall = screen_rungs(diffs)
        for n in notes:
            rep.note(n)
        if stall is not None:
            rep.check(False, f"self-convergence ladder at t={t:.4e} s", stall)
            continue
        if n_keep < BAND_TIME_MIN_RUNGS:
            rep.withhold(
                f"gate 2 at t={t:.4e} s",
                f"only {n_keep} of {len(diffs)} consecutive differences survive the "
                f"per-rung floor test (need {BAND_TIME_MIN_RUNGS}); the ladder is in "
                f"the f64 noise floor at this sample time and no temporal order is "
                f"measurable — widen the dt span upward or coarsen the grid",
            )
            continue
        diffs_f, dts_f = diffs[:n_keep], dts[:n_keep]
        p = fit_slope(dts_f, diffs_f)
        lo, hi = BAND_TIME_ORDER
        rep.check(lo <= p <= hi, f"fitted temporal order at t={t:.4e} s",
                  f"{p:.4f} in [{lo}, {hi}]  over {n_keep} of {len(diffs)} rungs "
                  "(||u_k - u_(k+1)||/U = " +
                  ", ".join(f"{e:.4e}" for e in diffs_f) + ")")
        rich = [math.log2(diffs_f[i] / diffs_f[i + 1]) for i in range(len(diffs_f) - 1)]
        rep.note("Richardson orders from consecutive retained triples: " +
                 ", ".join(f"{r:.3f}" for r in rich))
        out["dt"].append(dts[:-1])
        out["diff"].append(diffs)
        out.setdefault("n_keep", []).append(n_keep)
        out["vs_exact"].append(exact_err)
        out["richardson"].append(rich)
        out.setdefault("times", []).append(t)
    out["runs"] = runs
    out["dts_all"] = [runs[kk]["dt_s"] for kk in TIME_K]
    return out


def gate_thickness(rep: Report) -> dict:
    rep.lines.append("")
    rep.lines.append("Gate 3 — momentum-thickness growth over a decade in t")
    d = load(case_name("thickness", ny=TH_NY))
    if d is None:
        rep.withhold("gate 3 (momentum thickness)", "run missing")
        return {}
    guards(rep, f"thickness ny={TH_NY}", d)
    span = d["samples"][-1]["t_s"] / d["samples"][0]["t_s"]
    rep.check(span >= 9.5, "sampled span in t",
              f"{span:.3f}x (>= 9.5x, i.e. a decade)")
    # Recomputed here from the raw (t, theta) samples, not read out of the
    # JSON: the Rust binary's own `theta_t_exponent` is then cross-checked
    # against it, so a bug in either reduction shows up as a disagreement.
    ts = [s["t_s"] for s in d["samples"]]
    ths = [s["theta_m"] for s in d["samples"]]
    p = fit_slope(ts, ths)
    lo, hi = BAND_THETA_EXPONENT
    rep.check(lo <= p <= hi, "fitted exponent of theta(t)",
              f"{p:.5f} in [{lo}, {hi}] (exact 1/2)")
    rep.check(abs(p - d["theta_t_exponent"]) < 1e-12,
              "python and rust agree on the exponent",
              f"|{p:.12f} - {d['theta_t_exponent']:.12f}| < 1e-12")
    worst = max(abs(s["theta_ratio"] - 1.0) for s in d["samples"])
    rep.check(worst <= BAND_THETA_RATIO, "theta against the closed form",
              f"worst |theta/theta_exact - 1| = {worst:.4e} <= {BAND_THETA_RATIO}")
    rep.note(f"delta_1 exponent {d['delta1_t_exponent']:.5f}, worst "
             f"|delta_1/delta_1_exact - 1| = "
             f"{max(abs(s['delta1_ratio'] - 1.0) for s in d['samples']):.4e} "
             "(reported, not gated — the goal gates momentum thickness)")
    return {"run": d}


# ── plots ───────────────────────────────────────────────────────────────────

def make_plots(space: dict, time: dict, thick: dict) -> list[Path]:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:  # pragma: no cover
        print(f"[plots] matplotlib unavailable ({exc}); skipping figures")
        return []
    PLOTS.mkdir(parents=True, exist_ok=True)
    written = []

    if space:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for k, t in enumerate(space["times"]):
            ax[0].loglog(space["ny"], space["l2"][k], "o-",
                         label=f"t = {t:.3g} s  (p = {space['orders'][k]:.3f})")
        ref = space["l2"][0][0]
        ax[0].loglog(space["ny"],
                     [ref * (space["ny"][0] / n) ** 2 for n in space["ny"]],
                     "k--", lw=1, label="2nd order")
        ax[0].set_xlabel("wall-normal cells $n_y$")
        ax[0].set_ylabel(r"relative $L_2$ error of $u$")
        ax[0].set_title("Gate 1: spatial ladder")
        ax[0].legend(fontsize=8)
        ax[0].grid(True, which="both", alpha=0.3)

        fine = space["runs"][SPACE_NY[-1]]
        nu = fine["constants"]["nu_m2_s"]
        uw = fine["constants"]["U_wall_m_s"]
        for p in fine["profiles"]:
            eta = [y / (2.0 * math.sqrt(nu * p["t_s"])) for y in p["y"]]
            ax[1].plot(eta, [u / uw for u in p["u"]], lw=1.2,
                       label=f"solver, t = {p['t_s']:.3g} s")
        eta_g = [0.02 * i for i in range(176)]
        ax[1].plot(eta_g, [math.erfc(e) for e in eta_g], "k--", lw=1,
                   label=r"exact $\mathrm{erfc}(\eta)$")
        ax[1].set_xlim(0, 3.5)
        ax[1].set_xlabel(r"$\eta = y / (2\sqrt{\nu t})$")
        ax[1].set_ylabel("$u/U$")
        ax[1].set_title(f"self-similar collapse, $n_y$ = {SPACE_NY[-1]}")
        ax[1].legend(fontsize=8)
        ax[1].grid(True, alpha=0.3)
        fig.tight_layout()
        out = PLOTS / "spatial_ladder.png"
        fig.savefig(out, dpi=130)
        plt.close(fig)
        written.append(out)

    if time and time.get("dt"):
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        keeps = time.get("n_keep", [len(d) for d in time["diff"]])
        for k, t in enumerate(time["times"]):
            nk = keeps[k]
            col = f"C{k}"
            ax[0].loglog(time["dt"][k][:nk], time["diff"][k][:nk], "o-",
                         color=col, label=f"t = {t:.3g} s  ({nk} rungs fitted)")
            if nk < len(time["diff"][k]):
                # Rungs discarded by the per-rung floor rule: plotted open so
                # the figure shows what was excluded and why.
                ax[0].loglog(time["dt"][k][nk - 1:], time["diff"][k][nk - 1:],
                             "o:", color=col, mfc="none", lw=1)
        d0 = time["diff"][0][0]
        x0 = time["dt"][0][0]
        ax[0].loglog(time["dt"][0], [d0 * (x / x0) ** 3 for x in time["dt"][0]],
                     "k--", lw=1, label="3rd order")
        ax[0].axhline(BAND_TIME_NOISE_FLOOR, color="k", lw=1, ls="-.",
                      label=f"f64 floor {BAND_TIME_NOISE_FLOOR:.0e} (per rung)")
        ax[0].set_xlabel(r"$\Delta t$ [s]")
        ax[0].set_ylabel(r"$\|u_k - u_{k+1}\|_2 / U$")
        ax[0].set_title(f"Gate 2: temporal self-convergence, $n_y$ = {TIME_NY}")
        ax[0].legend(fontsize=8)
        ax[0].grid(True, which="both", alpha=0.3)

        for k, t in enumerate(time["times"]):
            ax[1].loglog(time["dts_all"], time["vs_exact"][k], "s-",
                         label=f"t = {t:.3g} s")
        ax[1].set_xlabel(r"$\Delta t$ [s]")
        ax[1].set_ylabel(r"relative $L_2$ error vs $\mathrm{erfc}$")
        ax[1].set_title("same ladder against the closed form\n"
                        "(flat: spatial error dominates)")
        ax[1].legend(fontsize=8)
        ax[1].grid(True, which="both", alpha=0.3)
        fig.tight_layout()
        out = PLOTS / "temporal_ladder.png"
        fig.savefig(out, dpi=130)
        plt.close(fig)
        written.append(out)

    if thick:
        d = thick["run"]
        ts = [s["t_s"] for s in d["samples"]]
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        ax[0].loglog(ts, [s["theta_m"] for s in d["samples"]], "o",
                     label=r"solver $\theta$")
        ax[0].loglog(ts, [s["theta_exact_m"] for s in d["samples"]], "k--", lw=1,
                     label=r"$2(\sqrt{2}-1)/\sqrt{\pi}\,\sqrt{\nu t}$")
        ax[0].loglog(ts, [s["delta1_m"] for s in d["samples"]], "s",
                     label=r"solver $\delta_1$")
        ax[0].loglog(ts, [s["delta1_exact_m"] for s in d["samples"]], "k:", lw=1,
                     label=r"$(2/\sqrt{\pi})\,\sqrt{\nu t}$")
        ax[0].set_xlabel("t [s]")
        ax[0].set_ylabel("thickness [m]")
        ax[0].set_title("Gate 3: thickness growth over a decade\n"
                        f"fitted exponent {d['theta_t_exponent']:.4f} "
                        r"(exact $1/2$)")
        ax[0].legend(fontsize=8)
        ax[0].grid(True, which="both", alpha=0.3)

        ax[1].semilogx(ts, [s["theta_ratio"] for s in d["samples"]], "o-",
                       label=r"$\theta/\theta_{\rm exact}$")
        ax[1].semilogx(ts, [s["delta1_ratio"] for s in d["samples"]], "s-",
                       label=r"$\delta_1/\delta_{1,\rm exact}$")
        ax[1].axhspan(1 - BAND_THETA_RATIO, 1 + BAND_THETA_RATIO, color="C2",
                      alpha=0.15, label=f"band $\\pm${BAND_THETA_RATIO}")
        ax[1].axhline(1.0, color="k", lw=0.8)
        ax[1].set_xlabel("t [s]")
        ax[1].set_ylabel("ratio to closed form")
        ax[1].set_title("thickness ratio against the closed form")
        ax[1].legend(fontsize=8)
        ax[1].grid(True, alpha=0.3)
        fig.tight_layout()
        out = PLOTS / "thickness.png"
        fig.savefig(out, dpi=130)
        plt.close(fig)
        written.append(out)

    return written


def record(text: str, new_runs: bool) -> None:
    """Keep the verdicts in out/recheck.txt, which the index reads.

    The provenance line names the commit of this tree. A difference in that line alone
    is no new verdict, so without new runs the file then stays as it is.
    """
    def verdicts(t: str) -> list[str]:
        return [line for line in t.splitlines() if not line.lstrip().startswith("provenance:")]

    if new_runs or not RECHECK.exists() or verdicts(RECHECK.read_text(encoding="utf-8")) != verdicts(text):
        RECHECK.write_text(text, encoding="utf-8")
        print(f"[recheck] wrote {RECHECK.relative_to(ROOT)}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true",
                    help="dispatch every case to the Mac minis, then re-check")
    ap.add_argument("--run-local", action="store_true",
                    help="run every case here with cargo, sequentially, then re-check")
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()

    if args.run and args.run_local:
        raise SystemExit("pick one of --run (Macs) or --run-local")
    before = record_stamps(JSON_DIR / f"{c['name']}.json" for c in all_cases())
    if args.run or args.run_local:
        judged = RECHECK.read_text(encoding="utf-8") if RECHECK.exists() else None
        # The old verdicts must not stand beside new records if this run stops early.
        RECHECK.write_text("RESULT: INCOMPLETE — a run was started and its records are "
                           "not judged yet\n", encoding="utf-8")
    if args.run:
        bad = dispatch()
        if bad:
            print(f"[dispatch] {bad} host job(s) reported failure; "
                  "re-checking whatever landed", flush=True)
    if args.run_local:
        bad = run_local()
        if bad:
            print(f"[local] {bad} case(s) failed; re-checking whatever landed",
                  flush=True)
    if args.run or args.run_local:
        old = not_rewritten(before)
        # Untouched records keep their verdict. `old` alone does not say so: a record
        # fetched from a Mac keeps its file time and can look older than the one it replaced.
        if judged is not None and record_stamps(before) == before:
            RECHECK.write_text(judged, encoding="utf-8")
        if old:
            return 1
        write_provenance()  # names the commit of this tree, so only for new records

    rep = Report()
    check_provenance(rep)
    space = gate_space(rep)
    time_ = gate_time(rep)
    thick = gate_thickness(rep)

    text: list[str] = []
    out = text.append
    out("")
    out("=" * 78)
    out("bench_stokes_first — independent re-check of every gate")
    out("=" * 78)
    hosts = sorted({d["host"] for d in
                    [*space.get("runs", {}).values(),
                     *time_.get("runs", {}).values(),
                     *( [thick["run"]] if thick else [] )]})
    archs = sorted({d["arch"] for d in
                    [*space.get("runs", {}).values(),
                     *time_.get("runs", {}).values(),
                     *( [thick["run"]] if thick else [] )]})
    if hosts:
        out(f"hosts: {', '.join(hosts)}   arch: {', '.join(archs)}")
    for line in rep.lines:
        out(line)
    out("-" * 78)
    if rep.fails:
        out(f"RESULT: FAIL — {len(rep.fails)} gated check(s) failed:")
        for f in rep.fails:
            out(f"  - {f}")
    elif rep.withheld:
        out(f"RESULT: WITHHELD — {len(rep.withheld)} gate(s) could not be "
              "decided, none failed:")
        for w in rep.withheld:
            out(f"  - {w}")
    else:
        out("RESULT: PASS — every gated check passed")
    if rep.withheld and rep.fails:
        for w in rep.withheld:
            out(f"  (withheld) {w}")

    print("\n".join(text))
    record("\n".join(text) + "\n", new_runs=args.run or args.run_local)

    if not args.no_plots:
        for p in make_plots(space, time_, thick):
            print(f"[plots] wrote {p.relative_to(ROOT)}")

    return 1 if rep.fails else 0


if __name__ == "__main__":
    sys.exit(main())
