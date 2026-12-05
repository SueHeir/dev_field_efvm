#!/usr/bin/env python3
"""`bench_carbuncle` sweep driver — build once, run the matrix in parallel, plot
from committed JSON.

Four explicit stages, run in this order. Each is a separate invocation on
purpose: the previous attempt at this benchmark (goal
`cfd-efvm-carbuncle-quirk-cylinder-gate`, 2026-12-05) ran a 3-flux x 3-resolution
x 3-Mach matrix inside one process, ran out of wall clock, and died without
reporting. Nothing here can lose a finished case.

    sweep.py --plan      # print the case matrix and exit; no compute
    sweep.py --build     # cargo build --release, once per Mac host
    sweep.py --run       # launch every case concurrently, split across the Macs
    sweep.py --plot      # regenerate plots/ and the README table from out/json/

Why it is shaped this way
-------------------------
1. **Build once per host.** `mac-run` keeps a persistent remote `target/` per
   worktree, so one `cargo build --release` per Mac makes every subsequent
   `cargo run --release` a no-op recompile. Two builds is the floor with two
   hosts that do not share a filesystem; it is not two builds per case.
2. **One JSON per case, pulled the moment that case finishes.** Each case is its
   own `mac-run` invocation with its own `--pull`, so a completed case's evidence
   is on local disk before the next case ends. A timeout, a killed sweep or a
   dead Mac cannot destroy work that already finished.
3. **A hard per-case wall clock, recorded.** Each binary takes `--max-seconds`
   and stops itself at that point, writing `stop_reason` into its JSON. A shell
   `timeout` at `cap + 120 s` is a backstop; if *that* fires there is no JSON, so
   this driver writes a stub with `stop_reason = "killed_by_harness_timeout"`.
   A case cut short is never reported as a PASS (see the verdict logic in the
   Rust sources) — it is `INCOMPLETE`.
4. **Plots are a separate stage over committed JSON.** `--plot` touches no
   compute and no Mac. It reads `out/json/*.json` and nothing else, so the
   figures in the README can be regenerated from a fresh clone.

Case matrix (see README §2 for why these and not others)
--------------------------------------------------------
(a) Quirk duct, ONE resolution (Quirk's own 20 x 800), three fluxes, plus two
    non-gating diagnostics.
(b) Cylinder bow shock, Mach {10, 20} x {20, 40} cells/D x three fluxes.
"""

from __future__ import annotations

import argparse
import json
import os
import shlex
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
JSON_DIR = HERE / "out" / "json"
LOG_DIR = HERE / "out" / "log"
PLOT_DIR = HERE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

# Hard per-case wall clock, seconds. Every case is expected to finish far inside
# this; it exists so that one pathological case cannot eat the whole budget.
CAP_DUCT = 1200
CAP_CYL = 1200

DUCT_FLUXES = ["rusanov", "hllc", "muscl_hllc"]       # the three gated fluxes
CYL_FLUXES = ["rusanov", "hllc", "muscl_hllc"]
CYL_MACH = [10, 20]
CYL_CELLS = [20, 40]


def cases() -> list[dict]:
    out: list[dict] = []
    # (a) Quirk duct, one resolution: Quirk's own 20 x 800 unit-spacing grid.
    for f in DUCT_FLUXES:
        out.append(
            dict(
                id=f"quirk_{f}",
                case="quirk_duct",
                bin="bench_carbuncle_quirk",
                gated=True,
                cap=CAP_DUCT,
                args=["--flux", f, "--nx", "800", "--ny", "20",
                      "--eps", "1e-6", "--steps", "2000"],
            )
        )
    # Non-gating diagnostic: same wave structure without this repo's Thornber
    # low-Mach correction, so "HLLC fails" can be separated from "this repo's
    # HLLC variant fails".
    out.append(
        dict(
            id="quirk_hllc_textbook",
            case="quirk_duct",
            bin="bench_carbuncle_quirk",
            gated=False,
            cap=CAP_DUCT,
            args=["--flux", "hllc_textbook", "--nx", "800", "--ny", "20",
                  "--eps", "1e-6", "--steps", "2000"],
        )
    )
    # Non-gating control: unperturbed grid. Establishes that the measured
    # deviation is driven by Quirk's seed and not by an asymmetry in the code.
    out.append(
        dict(
            id="quirk_hllc_eps0",
            case="quirk_duct",
            bin="bench_carbuncle_quirk",
            gated=False,
            cap=CAP_DUCT,
            args=["--flux", "hllc", "--nx", "800", "--ny", "20",
                  "--eps", "0", "--steps", "2000"],
        )
    )
    # (b) Cylinder bow shock.
    for f in CYL_FLUXES:
        for m in CYL_MACH:
            for n in CYL_CELLS:
                out.append(
                    dict(
                        id=f"cyl_{f}_m{m}_n{n}",
                        case="cylinder",
                        bin="bench_carbuncle_cylinder",
                        gated=True,
                        cap=CAP_CYL,
                        args=["--flux", f, "--mach", str(m), "--cells-per-d", str(n)],
                    )
                )
    return out


# ───────────────────────────── stage: --plan ──────────────────────────────────

def stage_plan() -> int:
    cs = cases()
    gated = [c for c in cs if c["gated"]]
    print(f"{len(cs)} cases ({len(gated)} gated, {len(cs) - len(gated)} non-gating diagnostics)")
    print(f"{'id':28} {'bin':26} {'gated':6} {'cap[s]':7} args")
    for c in cs:
        print(f"{c['id']:28} {c['bin']:26} {str(c['gated']):6} {c['cap']:<7} {' '.join(c['args'])}")
    return 0


# ───────────────────────────── stage: --build ─────────────────────────────────

def stage_build(hosts: list[str]) -> int:
    """One release build per host. Runs the two builds concurrently.

    This stage is also the single point at which the worktree is uploaded: the
    `--run` stage uses `mac-run --no-sync`, because mac-run's upload is
    `rsync -a --delete` and a concurrent upload would delete another running
    case's JSON before it could be pulled. So `--build` must be run after any
    source edit, even when nothing needs recompiling.
    """
    cmd = ("cargo build --release "
           "--example bench_carbuncle_quirk --example bench_carbuncle_cylinder")
    rcs: dict[str, int] = {}

    def one(host: str) -> None:
        argv = [str(MAC_RUN), "--host", host, "--", cmd]
        print(f"[build] {host}: {cmd}", flush=True)
        log = LOG_DIR / f"build_{host}.log"
        with log.open("w") as fh:
            rcs[host] = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
        print(f"[build] {host}: rc={rcs[host]}  (log: {log})", flush=True)
        if rcs[host] != 0:
            print(f"[build] {host}: last 25 lines of the build log")
            for line in log.read_text(errors="replace").splitlines()[-25:]:
                print(f"    {line}")

    ts = [threading.Thread(target=one, args=(h,)) for h in hosts]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    bad = [h for h, rc in rcs.items() if rc != 0]
    if bad:
        print(f"[build] FAILED on: {', '.join(bad)}")
        return 1
    print("[build] all hosts OK")
    return 0


# ────────────────────────────── stage: --run ──────────────────────────────────

def remote_command(c: dict) -> str:
    """The shell line that runs on the Mac.

    `timeout` is a backstop only — the binary's own `--max-seconds` should stop
    it first and write a JSON with `stop_reason`. `CARB_TARGET` is recorded in
    the JSON so a number can never be mistaken for a Linux/x86_64 number.
    """
    jrel = f"examples/bench_carbuncle/out/json/{c['id']}.json"
    lrel = f"examples/bench_carbuncle/out/log/{c['id']}.log"
    inner = " ".join(
        ["cargo", "run", "--release", "--example", c["bin"], "--"]
        + c["args"]
        + ["--json", jrel, "--max-seconds", str(c["cap"])]
    )
    return (
        f"mkdir -p examples/bench_carbuncle/out/json examples/bench_carbuncle/out/log && "
        f'export CARB_TARGET="$(uname -m)-$(uname -s | tr "[:upper:]" "[:lower:]")" && '
        f"timeout -k 10 {c['cap'] + 120} {inner} > {lrel} 2>&1; "
        f'rc=$?; echo "[case {c["id"]}] rc=$rc host=$MAC_RUN_HOST target=$CARB_TARGET"; '
        f"tail -40 {lrel}; exit $rc"
    )


def run_one(c: dict, host: str) -> dict:
    jrel = f"examples/bench_carbuncle/out/json/{c['id']}.json"
    lrel = f"examples/bench_carbuncle/out/log/{c['id']}.log"
    jpath = REPO / jrel
    # Start from a clean slate so a stale JSON from an earlier sweep can never be
    # mistaken for this run's result.
    if jpath.exists():
        jpath.unlink()
    # `--no-sync` is load-bearing, not an optimisation. mac-run uploads with
    # `rsync -a --delete`, so a second case starting while a first is still
    # running would delete the first case's not-yet-pulled JSON on the Mac. The
    # `--build` stage is the single upload point; every case then runs against
    # what is already there.
    argv = [
        str(MAC_RUN), "--host", host, "--no-sync",
        "--pull", jrel, "--pull", lrel,
        "--", remote_command(c),
    ]
    t0 = time.time()
    print(f"[run ] {c['id']:28} -> {host}", flush=True)
    driver_log = LOG_DIR / f"{c['id']}.macrun.log"
    with driver_log.open("w") as fh:
        rc = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
    wall = time.time() - t0

    if jpath.exists():
        try:
            rec = json.loads(jpath.read_text())
            print(f"[run ] {c['id']:28} {rec.get('verdict')}  "
                  f"stop_reason={rec.get('stop_reason')}  "
                  f"wall={rec.get('wall_seconds')}s  host={rec.get('host')}  rc={rc}",
                  flush=True)
            return dict(id=c["id"], rc=rc, ok=True)
        except json.JSONDecodeError as e:
            print(f"[run ] {c['id']:28} JSON UNPARSEABLE: {e}", flush=True)
    # No usable JSON. Record *that*, rather than leaving a silent hole: a case
    # with no result is a reportable outcome, not an absence.
    reason = ("killed_by_harness_timeout" if rc in (124, 137)
              else "mac_unavailable" if rc == 75
              else "ssh_failed" if rc == 255
              else f"no_json_rc_{rc}")
    stub = dict(
        case=c["case"], id=c["id"], flux_key=c["args"][c["args"].index("--flux") + 1],
        verdict="NO_RESULT", stop_reason=reason, wall_seconds=round(wall, 1),
        max_seconds=c["cap"], host=host, gated=c["gated"],
        note=f"no JSON produced; mac-run rc={rc}; see out/log/{c['id']}.macrun.log",
    )
    if c["case"] == "cylinder":
        stub["mach"] = float(c["args"][c["args"].index("--mach") + 1])
        stub["cells_per_d"] = int(c["args"][c["args"].index("--cells-per-d") + 1])
    jpath.parent.mkdir(parents=True, exist_ok=True)
    jpath.write_text(json.dumps(stub, indent=2) + "\n")
    print(f"[run ] {c['id']:28} NO_RESULT  stop_reason={reason}  rc={rc}", flush=True)
    return dict(id=c["id"], rc=rc, ok=False)


def run_one_local(c: dict) -> dict:
    """Fallback path: run a case on elizabeth-hpc.

    Used only when `mac-run` reports no usable Mac (exit 75), per the mac-fleet
    skill. Everything else — the per-case JSON, the hard wall clock, the
    `stop_reason` — is identical; only `host`/`target` in the JSON differ, which
    is exactly why they are recorded.
    """
    jrel = f"examples/bench_carbuncle/out/json/{c['id']}.json"
    lrel = f"examples/bench_carbuncle/out/log/{c['id']}.log"
    jpath, lpath = REPO / jrel, REPO / lrel
    if jpath.exists():
        jpath.unlink()
    inner = (["cargo", "run", "--release", "--example", c["bin"], "--"]
             + c["args"] + ["--json", jrel, "--max-seconds", str(c["cap"])])
    argv = ["timeout", "-k", "10", str(c["cap"] + 120)] + inner
    env = dict(os.environ)
    env["CARB_TARGET"] = "x86_64-linux"
    env.pop("MAC_RUN_HOST", None)
    t0 = time.time()
    print(f"[run ] {c['id']:28} -> local (elizabeth-hpc)", flush=True)
    with lpath.open("w") as fh:
        rc = subprocess.call(argv, cwd=REPO, stdout=fh, stderr=subprocess.STDOUT, env=env)
    wall = time.time() - t0
    if jpath.exists():
        try:
            rec = json.loads(jpath.read_text())
            print(f"[run ] {c['id']:28} {rec.get('verdict')}  "
                  f"stop_reason={rec.get('stop_reason')}  "
                  f"wall={rec.get('wall_seconds')}s  host=local  rc={rc}", flush=True)
            return dict(id=c["id"], rc=rc, ok=True)
        except json.JSONDecodeError as e:
            print(f"[run ] {c['id']:28} JSON UNPARSEABLE: {e}", flush=True)
    reason = "killed_by_harness_timeout" if rc in (124, 137) else f"no_json_rc_{rc}"
    stub = dict(case=c["case"], id=c["id"],
                flux_key=c["args"][c["args"].index("--flux") + 1],
                verdict="NO_RESULT", stop_reason=reason, wall_seconds=round(wall, 1),
                max_seconds=c["cap"], host="local", gated=c["gated"],
                note=f"no JSON produced; rc={rc}; see out/log/{c['id']}.log")
    if c["case"] == "cylinder":
        stub["mach"] = float(c["args"][c["args"].index("--mach") + 1])
        stub["cells_per_d"] = int(c["args"][c["args"].index("--cells-per-d") + 1])
    jpath.write_text(json.dumps(stub, indent=2) + "\n")
    print(f"[run ] {c['id']:28} NO_RESULT  stop_reason={reason}  rc={rc}", flush=True)
    return dict(id=c["id"], rc=rc, ok=False)


def stage_run_local(jobs: int, only: list[str] | None) -> int:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cs = [c for c in cases() if not only or c["id"] in only]
    print(f"[run ] local fallback: {len(cs)} cases, {jobs} at a time")
    results: list[dict] = []
    lock = threading.Lock()
    sem = threading.Semaphore(jobs)

    def go(c: dict) -> None:
        with sem:
            r = run_one_local(c)
        with lock:
            results.append(r)

    ts = [threading.Thread(target=go, args=(c,)) for c in sorted(cs, key=lambda c: -c["cap"])]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    bad = [r["id"] for r in results if not r["ok"]]
    print(f"[run ] {len(results)} cases, {len(bad)} without a JSON result")
    for b in bad:
        print(f"[run ]   NO_RESULT: {b}")
    return 1 if bad else 0


def stage_run(hosts: list[str], per_host: int, only: list[str] | None) -> int:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cs = [c for c in cases() if not only or c["id"] in only]
    if not cs:
        print("no cases selected")
        return 2
    # Round-robin the cases over the hosts, then run at most `per_host`
    # concurrently on each. Both Macs therefore work at once, and the longest
    # cases (the 40 cells/D cylinders) are spread rather than stacked.
    buckets: dict[str, list[dict]] = {h: [] for h in hosts}
    order = sorted(cs, key=lambda c: -c["cap"])
    for i, c in enumerate(order):
        buckets[hosts[i % len(hosts)]].append(c)
    results: list[dict] = []
    lock = threading.Lock()

    def worker(host: str, queue: list[dict]) -> None:
        sem = threading.Semaphore(per_host)
        ts = []

        def go(c: dict) -> None:
            with sem:
                r = run_one(c, host)
            with lock:
                results.append(r)

        for c in queue:
            t = threading.Thread(target=go, args=(c,))
            t.start()
            ts.append(t)
        for t in ts:
            t.join()

    hts = [threading.Thread(target=worker, args=(h, buckets[h])) for h in hosts]
    for h, q in buckets.items():
        print(f"[run ] {h}: {len(q)} cases, {per_host} at a time")
    for t in hts:
        t.start()
    for t in hts:
        t.join()
    bad = [r["id"] for r in results if not r["ok"]]
    print(f"[run ] {len(results)} cases launched, {len(bad)} without a JSON result")
    for b in bad:
        print(f"[run ]   NO_RESULT: {b}")
    # Exit 0 even with FAILs: a FAIL is the deliverable. Exit non-zero only if a
    # case produced no result at all, which is a harness problem.
    return 1 if bad else 0


# ───────────────────────────── stage: --plot ──────────────────────────────────

def ensure_plot_deps() -> None:
    try:
        import matplotlib  # noqa: F401
        import numpy  # noqa: F401
        return
    except ImportError:
        pass
    if os.environ.get("BENCH_CARBUNCLE_UV"):
        sys.exit("matplotlib/numpy unavailable even under uv; install them and rerun --plot")
    os.environ["BENCH_CARBUNCLE_UV"] = "1"
    os.execvp("uv", ["uv", "run", "--quiet", "--with", "matplotlib", "--with", "numpy",
                     "python3", str(Path(__file__).resolve()), *sys.argv[1:]])


def load_json() -> list[dict]:
    recs = []
    for p in sorted(JSON_DIR.glob("*.json")):
        try:
            r = json.loads(p.read_text())
        except json.JSONDecodeError as e:
            print(f"  ! {p.name}: unparseable ({e}) — skipped")
            continue
        r.setdefault("id", p.stem)
        recs.append(r)
    return recs


def fmt(v, spec="{:.5f}", none="n/a"):
    if v is None:
        return none
    try:
        return spec.format(float(v))
    except (TypeError, ValueError):
        return str(v)


def results_markdown(recs: list[dict]) -> str:
    duct = [r for r in recs if r.get("case") == "quirk_duct"]
    cyl = [r for r in recs if r.get("case") == "cylinder"]
    hosts = sorted({r.get("host") for r in recs if r.get("host")})
    targets = sorted({r.get("target") for r in recs if r.get("target")})
    L: list[str] = []
    L.append(
        "Generated by `sweep.py --plot` from `out/json/*.json` — one JSON per case, "
        "written by the case itself the moment it finished. Hosts: "
        + (", ".join(hosts) if hosts else "unknown")
        + (f" (`{', '.join(targets)}`, release build)" if targets else "")
        + ". Regenerate with `sweep.py --build && sweep.py --run && sweep.py --plot`."
    )
    L.append("")

    gated_fail = 0
    gated_total = 0

    L.append("### (a) Quirk odd-even duct — 20 x 800 unit-spacing cells, Ms = 6, "
             "centre-line +/- 1e-6, 2000 steps, ONE resolution")
    L.append("")
    L.append("| flux | `Dmax` | band | steps | stop_reason | wall [s] | verdict |")
    L.append("|---|---|---|---|---|---|---|")
    order = {"rusanov": 0, "hllc": 1, "muscl_hllc": 2, "hllc_textbook": 3}
    for r in sorted(duct, key=lambda r: (0 if "eps0" not in r.get("id", "") else 1,
                                         order.get(r.get("flux_key", ""), 9))):
        gating = "eps0" not in r.get("id", "") and r.get("flux_key") != "hllc_textbook"
        label = r.get("flux", r.get("flux_key", "?"))
        if r.get("flux_key") == "hllc_textbook":
            label += " — *non-gating diagnostic*"
        if "eps0" in r.get("id", ""):
            label = "control: HLLC on an unperturbed grid (`--eps 0`) — *validity check, not a gate*"
        v = r.get("verdict", "NO_RESULT")
        if gating:
            gated_total += 1
            if v != "PASS":
                gated_fail += 1
        L.append(
            f"| {label} | `{fmt(r.get('dmax'), '{:.6e}')}` | "
            f"`{fmt(r.get('band_dmax'), '{:g}')}` | "
            f"{r.get('steps_done', '?')}/{r.get('steps_requested', '?')} | "
            f"{r.get('stop_reason', '?')} | {fmt(r.get('wall_seconds'), '{:.0f}')} | "
            f"**{v}** |"
        )
    L.append("")

    L.append("### (b) Cylinder bow shock — Mach {10, 20}, {20, 40} cells/D, three fluxes")
    L.append("")
    L.append("`N` = stagnation-line non-monotonicity (band 0.02); `P` = nose protrusion in "
             "cells (band 1.0); grade = Kitamura 2/1/0. `resid` and `p_wall/p_t2 - 1` are "
             "reported, not gated.")
    L.append("")
    L.append("| flux | M | cells/D | `N` | `P` | grade | resid [orders] | "
             "`p_wall/p_t2 - 1` | steps | stop_reason | wall [s] | verdict |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in sorted(cyl, key=lambda r: (order.get(r.get("flux_key", ""), 9),
                                        r.get("mach", 0), r.get("cells_per_d", 0))):
        gated_total += 1
        v = r.get("verdict", "NO_RESULT")
        if v != "PASS":
            gated_fail += 1
        pw = r.get("p_wall_over_pinf")
        pt = r.get("p_pitot_over_pinf")
        pwerr = "n/a"
        try:
            if pw is not None and pt:
                e = 100.0 * (float(pw) / float(pt) - 1.0)
                pwerr = f"{e:+.1f}%" if e == e else "n/a"
        except (TypeError, ValueError):
            pass
        # A non-physical state makes C1/C2 undefined, which is a different
        # failure from "a carbuncle was measured". Say which one it was.
        npa = r.get("nonphysical_at")
        ncol = fmt(r.get("N"), "{:.5f}")
        pcol = fmt(r.get("P"), "{:.3f}")
        if npa is not None:
            ncol = pcol = f"undefined (blow-up by step {npa})"
        L.append(
            f"| {r.get('flux_key', '?')} | {fmt(r.get('mach'), '{:.0f}')} | "
            f"{r.get('cells_per_d', '?')} | {ncol} | "
            f"{pcol} | {r.get('grade', '-')} | "
            f"{fmt(r.get('resid_orders'), '{:.2f}')} | {pwerr} | "
            f"{r.get('steps_done', '?')}/{r.get('steps_requested', '?')} | "
            f"{r.get('stop_reason', '?')} | {fmt(r.get('wall_seconds'), '{:.0f}')} | "
            f"**{v}** |"
        )
    L.append("")
    L.append(f"**{gated_total} gated points, {gated_fail} not PASS.**")
    return "\n".join(L)


def update_readme(md: str) -> None:
    rd = HERE / "README.md"
    txt = rd.read_text()
    b, e = "<!-- RESULTS:BEGIN -->", "<!-- RESULTS:END -->"
    if b not in txt or e not in txt:
        print("  ! README has no RESULTS markers; table not inserted")
        return
    pre, rest = txt.split(b, 1)
    _, post = rest.split(e, 1)
    rd.write_text(f"{pre}{b}\n{md}\n{e}{post}")
    print(f"  wrote the results table into {rd.relative_to(REPO)}")


def stage_plot() -> int:
    ensure_plot_deps()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    recs = load_json()
    if not recs:
        print(f"no JSON in {JSON_DIR}; run `sweep.py --run` first")
        return 2
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"plotting from {len(recs)} JSON records in {JSON_DIR.relative_to(REPO)}")

    duct = {r["id"]: r for r in recs if r.get("case") == "quirk_duct"}
    cyl = {r["id"]: r for r in recs if r.get("case") == "cylinder"}
    COL = {"rusanov": "tab:blue", "hllc": "tab:red", "muscl_hllc": "tab:orange",
           "hllc_textbook": "tab:purple"}

    # ── Fig 1: the duct. Transverse deviation growth, per flux. ──────────────
    if duct:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for r in duct.values():
            s = r.get("series") or []
            if not s:
                continue
            st = np.array([p["step"] for p in s], float)
            dp = np.array([p["dev_p"] for p in s], float)
            dr = np.array([p["dev_rho"] for p in s], float)
            lab = r.get("flux_key", "?") + ("  (eps=0 control)" if "eps0" in r["id"] else "")
            ls = "--" if "eps0" in r["id"] else "-"
            c = COL.get(r.get("flux_key"), "gray")
            ax[0].semilogy(st, np.maximum(dp, 1e-18), ls, color=c, label=lab)
            ax[1].semilogy(st, np.maximum(dr, 1e-18), ls, color=c, label=lab)
        band = next((r.get("band_dmax") for r in duct.values() if r.get("band_dmax")), None)
        if band:
            ax[0].axhline(float(band), color="k", lw=1.2, ls=":",
                          label=f"pass band {float(band):g}")
        ax[0].axhline(1e-6, color="gray", lw=0.8, ls="-.", label="seed 1e-6")
        ax[0].set_title("Quirk duct: max transverse pressure deviation\n"
                        r"$D=\max_i[\max_j p-\min_j p]/(p_2-p_1)$")
        ax[1].set_title("same, density: " r"$/(\rho_2-\rho_1)$" "\n(Quirk §3: the density"
                        " sawtooth is the one that runs away)")
        for a in ax:
            a.set_xlabel("step")
            a.grid(alpha=0.3)
            a.legend(fontsize=7)
        ax[0].set_ylabel("deviation / shock jump")
        fig.tight_layout()
        fig.savefig(PLOT_DIR / "quirk_duct_deviation.png", dpi=130)
        plt.close(fig)
        print("  plots/quirk_duct_deviation.png")

    # ── Fig 2: cylinder pressure fields. ────────────────────────────────────
    panels = [r for r in cyl.values() if r.get("field")]
    if panels:
        panels.sort(key=lambda r: (r.get("mach", 0), r.get("cells_per_d", 0),
                                   r.get("flux_key", "")))
        ncol = 4
        nrow = int(np.ceil(len(panels) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(3.3 * ncol, 3.2 * nrow),
                                 squeeze=False)
        for a in axes.ravel():
            a.axis("off")
        for k, r in enumerate(panels):
            a = axes[k // ncol][k % ncol]
            a.axis("on")
            f = np.array(r["field"], float)
            good = np.isfinite(f[:, 2])
            sc = a.scatter(f[good, 0], f[good, 1], c=f[good, 2], s=2.0, marker="s",
                           cmap="inferno")
            if r.get("nonphysical_at") is not None:
                # Nothing finite to draw: say why, rather than leaving a blank box.
                a.set_xlim(-1.3, 0.05)
                a.set_ylim(-1.1, 1.1)
                a.text(0.5, 0.5,
                       f"non-physical state\nby step {r['nonphysical_at']}\n"
                       f"({int(good.sum())}/{len(f)} finite cells)",
                       transform=a.transAxes, ha="center", va="center", fontsize=8,
                       color="crimson")
            fr = np.array(r.get("front") or [], float)
            if fr.size:
                a.plot(fr[:, 1], fr[:, 0], "c-", lw=0.7, label="front")
                a.plot(fr[:, 2], fr[:, 0], "w--", lw=0.7, label="off-nose fit")
            a.set_title(f"{r.get('flux_key')}  M={fmt(r.get('mach'), '{:.0f}')}  "
                        f"{r.get('cells_per_d')} c/D\n"
                        f"{r.get('verdict')}  P={fmt(r.get('P'), '{:.2f}')} cells  "
                        f"grade {r.get('grade')}", fontsize=8)
            a.set_aspect("equal")
            a.tick_params(labelsize=6)
            fig.colorbar(sc, ax=a, fraction=0.046).ax.tick_params(labelsize=6)
        fig.suptitle("Cylinder bow shock, $p/p_\\infty$. Cyan = captured front per row; "
                     "white dashed = parabola fitted OFF the nose ($0.3\\leq |y|/R\\leq 1$) and "
                     "extrapolated across it.", fontsize=9)
        fig.tight_layout(rect=[0, 0, 1, 0.96])
        fig.savefig(PLOT_DIR / "cylinder_fields.png", dpi=120)
        plt.close(fig)
        print("  plots/cylinder_fields.png")

    # ── Fig 3: stagnation lines + fronts + residuals. ───────────────────────
    if cyl:
        fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
        for r in sorted(cyl.values(), key=lambda r: (r.get("mach", 0),
                                                     r.get("cells_per_d", 0))):
            c = COL.get(r.get("flux_key"), "gray")
            ls = "-" if r.get("cells_per_d") == max(CYL_CELLS) else "--"
            lab = (f"{r.get('flux_key')} M{fmt(r.get('mach'), '{:.0f}')} "
                   f"n{r.get('cells_per_d')}")
            sl = np.array(r.get("stagline") or [], float)
            if sl.size:
                axes[0][0].plot(sl[:, 0], sl[:, 1], ls, color=c, lw=0.9, label=lab)
            fr = np.array(r.get("front") or [], float)
            if fr.size:
                axes[0][1].plot(fr[:, 0], (fr[:, 1] - fr[:, 2]) / float(r["dx"]),
                                ls, color=c, lw=0.9, label=lab)
            rs = np.array(r.get("resid") or [], float)
            if rs.size:
                axes[1][0].semilogy(rs[:, 0], np.maximum(rs[:, 1], 1e-18), ls,
                                    color=c, lw=0.9, label=lab)
        axes[0][0].set_title("Stagnation-line pressure (C1 looks for a drop walking wallward)")
        axes[0][0].set_xlabel("x"); axes[0][0].set_ylabel(r"$p/p_\infty$")
        axes[0][1].set_title("Front minus off-nose fit, in cells.\n"
                             "C2 gates $-$(this) over $|y|/R\\leq 0.3$; "
                             "negative here = shock ahead of the fit")
        axes[0][1].set_xlabel("y"); axes[0][1].set_ylabel(r"$(x_s-x_{fit})/\Delta x$")
        axes[0][1].axvspan(-0.15, 0.15, color="k", alpha=0.07)
        axes[1][0].set_title("Density residual (reported, not gated)")
        axes[1][0].set_xlabel("step"); axes[1][0].set_ylabel(r"$L_2(\Delta\rho)$")
        # Summary scatter: P against its band.
        ax = axes[1][1]
        for r in cyl.values():
            P = r.get("P")
            if P is None:
                continue
            x = float(r.get("mach", 0)) + (0.6 if r.get("cells_per_d") == max(CYL_CELLS) else -0.6)
            ax.plot(x, float(P), "o", color=COL.get(r.get("flux_key"), "gray"),
                    ms=9 if r.get("cells_per_d") == max(CYL_CELLS) else 6,
                    mfc="none" if r.get("verdict") == "PASS" else None)
            ax.annotate(f"{r.get('cells_per_d')}", (x, float(P)), fontsize=6,
                        xytext=(3, 3), textcoords="offset points")
        bs = next((r.get("band_spike") for r in cyl.values() if r.get("band_spike")), 1.0)
        ax.axhline(float(bs), color="k", ls=":", label=f"C2 band {float(bs)} cell")
        ax.axhline(2 * float(bs), color="gray", ls="-.",
                   label="Kitamura grade-1 edge (2 cells)")
        ax.set_title("Nose protrusion P per case\n(filled = not PASS; label = cells/D)")
        ax.set_xlabel(r"$M_\infty$"); ax.set_ylabel("P [cells]")
        for a in axes.ravel():
            a.grid(alpha=0.3)
            a.legend(fontsize=6)
        fig.tight_layout()
        fig.savefig(PLOT_DIR / "cylinder_diagnostics.png", dpi=130)
        plt.close(fig)
        print("  plots/cylinder_diagnostics.png")

    md = results_markdown(recs)
    (HERE / "out" / "results.md").write_text(md + "\n")
    update_readme(md)
    nores = [r["id"] for r in recs if r.get("verdict") == "NO_RESULT"]
    if nores:
        print(f"  ! {len(nores)} case(s) with no result: {', '.join(nores)}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true", help="print the case matrix and exit")
    ap.add_argument("--build", action="store_true", help="cargo build --release, once per host")
    ap.add_argument("--run", action="store_true", help="run the matrix across the Macs")
    ap.add_argument("--plot", action="store_true",
                    help="regenerate plots/ and the README table from out/json/")
    ap.add_argument("--hosts", default="mini-1,mini-2")
    ap.add_argument("--per-host", type=int, default=3,
                    help="concurrent cases per Mac (mac-run allows 4 slots; 3 leaves "
                         "room for other agents)")
    ap.add_argument("--only", default="", help="comma-separated case ids to run")
    ap.add_argument("--local", action="store_true",
                    help="run on elizabeth-hpc instead of the Macs (mac-fleet fallback "
                         "when mac-run reports no usable Mac); submit this via qsub, "
                         "never in the foreground")
    ap.add_argument("--jobs", type=int, default=4, help="concurrent cases for --local")
    a = ap.parse_args()
    hosts = [h.strip() for h in a.hosts.split(",") if h.strip()]
    only = [s.strip() for s in a.only.split(",") if s.strip()] or None
    if not (a.plan or a.build or a.run or a.plot):
        return stage_plan()
    rc = 0
    if a.plan:
        rc |= stage_plan()
    if a.build and a.local:
        LOG_DIR.mkdir(parents=True, exist_ok=True)
        print("[build] local: cargo build --release")
        log = LOG_DIR / "build_local.log"
        with log.open("w") as fh:
            brc = subprocess.call(
                ["cargo", "build", "--release",
                 "--example", "bench_carbuncle_quirk", "--example", "bench_carbuncle_cylinder"],
                cwd=REPO, stdout=fh, stderr=subprocess.STDOUT)
        print(f"[build] local: rc={brc} (log: {log})")
        if brc:
            for line in log.read_text(errors="replace").splitlines()[-25:]:
                print(f"    {line}")
            return brc
    elif a.build:
        LOG_DIR.mkdir(parents=True, exist_ok=True)
        rc |= stage_build(hosts)
        if rc:
            print("build failed; not running the matrix")
            return rc
    if a.run:
        rc |= stage_run_local(a.jobs, only) if a.local else stage_run(hosts, a.per_host, only)
    if a.plot:
        rc |= stage_plot()
    return rc


if __name__ == "__main__":
    sys.exit(main())
