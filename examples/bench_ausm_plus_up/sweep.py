#!/usr/bin/env python3
"""`bench_ausm_plus_up` sweep driver — AUSM+-up against HLLC on the same grids.

Four explicit stages, same shape as `examples/bench_carbuncle/sweep.py` (and for
the same reason: that benchmark's predecessor died of wall clock with one
in-process matrix and reported nothing, so every case here is its own process
with its own JSON pulled the moment it finishes).

    sweep.py --plan      # print the case matrix and exit; no compute
    sweep.py --build     # cargo build --release, once per Mac host
    sweep.py --run       # launch every case concurrently, split across the Macs
    sweep.py --plot      # regenerate plots/, the README table, and the verdicts

The matrix has three arms, all of them running AUSM+-up and HLLC through the
*same* driver, on the *same* grids, in the *same* build:

  (A) low-Mach vortex  : the new stationary-vortex driver, 3 fluxes x 3 Mach
                         x 3 grids. Gated on L1/L2/L3 (see the README).
  (B) carbuncle        : `bench_carbuncle`'s own two drivers with `--flux ausm`
                         and `--flux hllc`, i.e. the merged carbuncle gate's
                         Quirk duct + hypersonic cylinder, bands untouched.
  (C) Billig standoff  : not a separate run. The cylinder driver already
                         reports the shock standoff against Billig (1967) for
                         every case, so arm (B)'s cylinder JSONs carry it and
                         `--plot` tabulates it.

Arm (B) writes its JSON into *this* bench's `out/json/`, never into
`examples/bench_carbuncle/out/json/`: that directory is the carbuncle gate's own
committed evidence and this benchmark does not touch it.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import platform
import subprocess
import sys
import threading
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import host_label, mac_host, not_rewritten, record_stamps  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
REL = "examples/bench_ausm_plus_up"
JSON_DIR = HERE / "out" / "json"
LOG_DIR = HERE / "out" / "log"
PLOT_DIR = HERE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

# `--tag <t>` moves this invocation's evidence into `out/json_<t>`, `out/log_<t>`
# and `plots/<t>`, and makes `--plot` write `out/results_<t>.md` instead of
# rewriting the README's RESULTS block. That is what makes the cross-architecture
# re-measurement possible WITHOUT destroying the primary evidence: every number
# in this bench's README was produced on linux-x86_64 (x86_64-linux), so an
# aarch64 re-run of the same matrix has to land beside it to be comparable at
# all, not on top of it. An untagged run is byte-for-byte the old behaviour.
TAG = ""
OUT_JSON_SUB = "out/json"
OUT_LOG_SUB = "out/log"


def set_tag(tag: str) -> None:
    global TAG, JSON_DIR, LOG_DIR, PLOT_DIR, OUT_JSON_SUB, OUT_LOG_SUB
    TAG = tag
    if not tag:
        return
    OUT_JSON_SUB = f"out/json_{tag}"
    OUT_LOG_SUB = f"out/log_{tag}"
    JSON_DIR = HERE / OUT_JSON_SUB
    LOG_DIR = HERE / OUT_LOG_SUB
    PLOT_DIR = HERE / "plots" / tag

CAP_VORTEX = 900
# The 160^2 vortex cases need a bigger budget than the rest: dt ~ dx and the
# target time is 0.1 of a turnover ~ 1/M, so steps scale as N/M and work as
# N^2/M. At CAP_VORTEX = 900 s the first production sweep left
# vtx_{rusanov,hllc}_m0.01_n160 INCOMPLETE at t = 42.1 and 40.9 of a target
# 53.1 -- a harness budget running out, not a result. This is a *budget*
# change and not a band change: no pass band anywhere in this file moved, and
# the cases it affects are reported-only.
CAP_VORTEX_N160 = 2400
CAP_CARB = 1200

# Arm (A). Three Mach numbers spanning a decade: the 1/M argument in the driver's
# module docs predicts a ~10x growth in the normalised velocity error across
# 0.1 -> 0.01 for an acoustically-scaled flux, which is what fixes band L1.
VORTEX_FLUXES = ["rusanov", "hllc", "ausm"]
VORTEX_MACH = ["0.1", "0.03", "0.01"]
VORTEX_N = [40, 80, 160]
VORTEX_TFRAC = "0.1"
VORTEX_CFL = "0.3"

# Arm (D), added after the first production sweep recorded arm (A)'s AUSM+-up
# cases diverging at M <= 0.03 and CFL 0.3. AUSM+-up's mass flux carries
# `M_p ~ (K_p/f_a) dp/(rho a^2)`, so the pressure-diffusion coefficient grows
# like `1/f_a` as the cut-off Mach number falls while the CFL condition is still
# set by the acoustic speed. Treating that term as a density diffusion with
# coefficient `D ~ (K_p/f_a) a dx / gamma` and demanding `dt < dx^2/(2D)` against
# `dt = CFL dx / a` gives
#
#     CFL_max  ~  gamma * f_a / (2 K_p)   =   2.8 * f_a
#
# i.e. 0.53 at M = 0.1 (f_a = 0.190), 0.165 at M = 0.03 (f_a = 0.0591) and
# 0.056 at M = 0.01 (f_a = 0.0199). CFL 0.3 is inside that bound only at
# M = 0.1 -- exactly the pattern arm (A) measured. This arm tests that
# prediction on one grid, at four CFLs, for AUSM+-up and HLLC alike.
#
# This arm's band was declared when the arm was added, AFTER arm (A) ran. It is
# a diagnostic that explains arm (A)'s FAIL; it does not replace it, and arm
# (A)'s verdict is reported from arm (A)'s own CFL-0.3 runs.
CFLSWEEP_N = 40
CFLSWEEP_CFL = ["0.3", "0.1", "0.05", "0.02"]
CFLSWEEP_FLUXES = ["ausm", "hllc"]
# A refinement pair at a CFL inside the bound above, so that arm (A)'s L2
# property (does e_v fall under refinement?) can be *measured* at the low Mach
# numbers where arm (A)'s CFL-0.3 runs diverged before producing a number. 80^2
# at CFL 0.05 and M = 0.01 is ~30 k steps; 160^2 would be ~8600 s and does not
# fit the budget, so the ladder here is 40 -> 80 and the third rung is recorded
# as a follow-up.
CFLREFINE_N = 80
CFLREFINE_CFL = "0.05"
# The third rung of that ladder, added by `cfd-efvm-ausm-land-finished-branch`
# -- the follow-up this arm's first pass declared and did not run. Its cost was
# estimated at "~8600 s" from the step count alone; measured against the
# committed 80^2 rows (173 s at M = 0.01) the N^2/M scaling gives ~1400 s, so
# it does fit the budget after all. Nothing about the arm's bands or its
# reading changes; the ladder goes from two rungs to three.
CFLREFINE2_N = 160
# ...and at M = 0.01 that 2400 s cap did NOT hold: both fluxes came back
# INCOMPLETE at `t/t_target` = 0.82 (AUSM+-up) and 0.72 (HLLC), extrapolating to
# ~2940 s and ~3320 s, because those six cases ran eight-way concurrent on a box
# already carrying other fleet agents while the 80^2 rows had been measured under
# a lighter load. So exactly the Mach number that the 0.89-against-1.01 order
# finding is about had a two-rung ladder and no fitted order. 4800 s is ~1.45x
# the worse extrapolation, and this arm is now run at most four-way concurrent.
# This is a BUDGET change, the same kind as CAP_VORTEX_N160: no pass band in
# this file moved, and arm (D) is reported-only in the first place.
CAP_CFL160_LOWMACH = 4800
CFLREFINE2_LOWMACH = "0.01"

# Arm (B). AUSM+-up plus HLLC as the same-build reference. The carbuncle gate's
# own committed numbers already cover rusanov / muscl_hllc; re-running HLLC here
# is what makes "on the same grids" literal rather than a cross-run comparison.
CARB_FLUXES = ["ausm", "hllc"]
CARB_MACH = [10, 20]
CARB_CELLS = [20, 40]

# Pass bands. FIXED BEFORE THE FIRST RUN. See README section 4.
BAND_L1_RATIO = 2.0     # e_v(M=0.01)/e_v(M=0.1), AUSM+-up, per grid
BAND_DUCT_DMAX = 1e-2   # the carbuncle gate's own duct band, verbatim
BAND_CYL_MONO = 0.02    # the carbuncle gate's own C1 band, verbatim
BAND_CYL_SPIKE = 1.0    # the carbuncle gate's own C2 band, verbatim

# Arm (C), re-measured. The standoff band is `bench_billig_standoff`'s own
# `BAND_REL = 5 %` on Delta/R, borrowed for REPORTING only -- that bench is not
# on `main`, its grids are its own, and the two grids here are arm (B)'s
# carbuncle grids rather than a convergence ladder. Its justification (README of
# that bench, "What the pass band is justified by"): Billig states no numeric
# accuracy, and +-5 % is bracketed between the 0.9-1.5 % at which he calls his
# fit consistent with theory and the 9.1 % excursion he calls "relatively
# unimportant".
BAND_STANDOFF_REL = 0.05
# The sub-cell locator's detection floor, in rho_inf per cell -- also
# bench_billig_standoff's own (`let g_min = 0.1 * rho_inf / dx`).
STANDOFF_G_MIN = 0.1
STANDOFF_BIN = "bench_ausm_standoff_subcell"


def cases() -> list[dict]:
    out: list[dict] = []
    for f in VORTEX_FLUXES:
        for m in VORTEX_MACH:
            for n in VORTEX_N:
                out.append(dict(
                    id=f"vtx_{f}_m{m}_n{n}",
                    arm="vortex",
                    bin="bench_ausm_low_mach_vortex",
                    gated=(f == "ausm"),
                    cap=(CAP_VORTEX_N160 if n == 160 else CAP_VORTEX),
                    args=["--scheme", f, "--mach", m, "--n", str(n),
                          "--t-frac", VORTEX_TFRAC, "--cfl", VORTEX_CFL],
                ))
    for f in CFLSWEEP_FLUXES:
        for m in VORTEX_MACH:
            for c in CFLSWEEP_CFL:
                if c == VORTEX_CFL:
                    continue  # arm (A) already has this point at this grid
                out.append(dict(
                    id=f"cfl_{f}_m{m}_c{c}",
                    arm="cflsweep",
                    bin="bench_ausm_low_mach_vortex",
                    gated=False,
                    cap=CAP_VORTEX,
                    args=["--scheme", f, "--mach", m, "--n", str(CFLSWEEP_N),
                          "--t-frac", VORTEX_TFRAC, "--cfl", c],
                ))
    for f in CFLSWEEP_FLUXES:
        for m in VORTEX_MACH:
            out.append(dict(
                id=f"cfl80_{f}_m{m}_c{CFLREFINE_CFL}",
                arm="cflsweep",
                bin="bench_ausm_low_mach_vortex",
                gated=False,
                cap=CAP_VORTEX,
                args=["--scheme", f, "--mach", m, "--n", str(CFLREFINE_N),
                      "--t-frac", VORTEX_TFRAC, "--cfl", CFLREFINE_CFL],
            ))
    for f in CFLSWEEP_FLUXES:
        for m in VORTEX_MACH:
            out.append(dict(
                id=f"cfl160_{f}_m{m}_c{CFLREFINE_CFL}",
                arm="cflsweep",
                bin="bench_ausm_low_mach_vortex",
                gated=False,
                cap=(CAP_CFL160_LOWMACH if m == CFLREFINE2_LOWMACH
                     else CAP_VORTEX_N160),
                args=["--scheme", f, "--mach", m, "--n", str(CFLREFINE2_N),
                      "--t-frac", VORTEX_TFRAC, "--cfl", CFLREFINE_CFL],
            ))
    for f in CARB_FLUXES:
        out.append(dict(
            id=f"duct_{f}",
            arm="quirk_duct",
            bin="bench_carbuncle_quirk",
            gated=True,
            cap=CAP_CARB,
            args=["--flux", f, "--nx", "800", "--ny", "20",
                  "--eps", "1e-6", "--steps", "2000"],
        ))
        for m in CARB_MACH:
            for n in CARB_CELLS:
                out.append(dict(
                    id=f"cyl_{f}_m{m}_n{n}",
                    arm="cylinder",
                    bin="bench_carbuncle_cylinder",
                    gated=True,
                    cap=CAP_CARB,
                    args=["--flux", f, "--mach", str(m), "--cells-per-d", str(n)],
                ))
    return out


# ───────────────────────────── stage: --plan ──────────────────────────────────

def stage_plan() -> int:
    cs = cases()
    gated = [c for c in cs if c["gated"]]
    print(f"{len(cs)} cases ({len(gated)} gated, {len(cs) - len(gated)} reported-only)")
    print(f"{'id':26} {'arm':12} {'bin':30} {'gated':6} {'cap':5} args")
    for c in cs:
        print(f"{c['id']:26} {c['arm']:12} {c['bin']:30} "
              f"{str(c['gated']):6} {c['cap']:<5} {' '.join(c['args'])}")
    return 0


# ───────────────────────────── stage: --build ─────────────────────────────────

BUILD_CMD = ("cargo build --release --example bench_ausm_low_mach_vortex "
             "--example bench_carbuncle_quirk --example bench_carbuncle_cylinder")


def stage_build(hosts: list[str]) -> int:
    """One release build per host, concurrently.

    Also the single upload point: `--run` uses `mac-run --no-sync`, because
    mac-run uploads with `rsync -a --delete` and a concurrent upload would
    delete a still-running case's JSON before it could be pulled. Re-run
    `--build` after any source edit even if nothing needs recompiling.
    """
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    rcs: dict[str, int] = {}

    def one(host: str) -> None:
        argv = [str(MAC_RUN), "--host", mac_host(host), "--", BUILD_CMD]
        print(f"[build] {host}: {BUILD_CMD}", flush=True)
        log = LOG_DIR / f"build_{host}.log"
        with log.open("w") as fh:
            rcs[host] = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
        print(f"[build] {host}: rc={rcs[host]}  (log: {log})", flush=True)
        if rcs[host] != 0:
            for line in log.read_text(errors="replace").splitlines()[-30:]:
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
    jrel = f"{REL}/{OUT_JSON_SUB}/{c['id']}.json"
    lrel = f"{REL}/{OUT_LOG_SUB}/{c['id']}.log"
    inner = " ".join(
        ["cargo", "run", "--release", "--example", c["bin"], "--"]
        + c["args"] + ["--json", jrel, "--max-seconds", str(c["cap"])]
    )
    return (
        f"mkdir -p {REL}/{OUT_JSON_SUB} {REL}/{OUT_LOG_SUB} && "
        f'export AUSM_TARGET="$(uname -m)-$(uname -s | tr "[:upper:]" "[:lower:]")" && '
        f"timeout -k 10 {c['cap'] + 120} {inner} > {lrel} 2>&1; "
        f'rc=$?; echo "[case {c["id"]}] rc=$rc host=$MAC_RUN_HOST target=$AUSM_TARGET"; '
        f"tail -30 {lrel}; exit $rc"
    )


def _stub(c: dict, host: str, rc: int, wall: float) -> dict:
    reason = ("killed_by_harness_timeout" if rc in (124, 137)
              else "mac_unavailable" if rc == 75
              else "ssh_failed" if rc == 255
              else f"no_json_rc_{rc}")
    s = dict(id=c["id"], arm=c["arm"], verdict="NO_RESULT", stop_reason=reason,
             wall_s=round(wall, 1), max_seconds=c["cap"], host=host,
             gated=c["gated"],
             note=f"no JSON produced; rc={rc}; see {OUT_LOG_SUB}/{c['id']}.macrun.log")
    a = c["args"]
    if c["arm"] in ("vortex", "cflsweep"):
        s.update(scheme=a[a.index("--scheme") + 1], mach=float(a[a.index("--mach") + 1]),
                 n=int(a[a.index("--n") + 1]))
    else:
        s["flux_key"] = a[a.index("--flux") + 1]
        if c["arm"] == "cylinder":
            s.update(mach=float(a[a.index("--mach") + 1]),
                     cells_per_d=int(a[a.index("--cells-per-d") + 1]))
    return s


def run_one(c: dict, host: str, local: bool) -> dict:
    jrel = f"{REL}/{OUT_JSON_SUB}/{c['id']}.json"
    lrel = f"{REL}/{OUT_LOG_SUB}/{c['id']}.log"
    jpath = REPO / jrel
    before = record_stamps([jpath])
    t0 = time.time()
    print(f"[run ] {c['id']:26} -> {host}", flush=True)
    driver_log = LOG_DIR / f"{c['id']}.macrun.log"
    if local:
        argv = ["bash", "-lc", f"cd {REPO} && " + remote_command(c)]
    else:
        argv = [str(MAC_RUN), "--host", mac_host(host), "--no-sync",
                "--pull", jrel, "--pull", lrel, "--", remote_command(c)]
    with driver_log.open("w") as fh:
        rc = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
    wall = time.time() - t0

    if not_rewritten(before) and jpath.exists():
        return dict(id=c["id"], rc=rc, ok=False)
    if jpath.exists():
        try:
            rec = json.loads(jpath.read_text())
            # Stamp the case id and arm so --plot never has to guess.
            rec.setdefault("id", c["id"])
            rec["arm"] = c["arm"]
            rec["gated"] = c["gated"]
            jpath.write_text(json.dumps(rec, indent=2) + "\n")
            print(f"[run ] {c['id']:26} ok  rc={rc}  host={rec.get('host')}  "
                  f"stop_reason={rec.get('stop_reason')}", flush=True)
            return dict(id=c["id"], rc=rc, ok=True)
        except json.JSONDecodeError as e:
            print(f"[run ] {c['id']:26} JSON UNPARSEABLE: {e}", flush=True)
    jpath.parent.mkdir(parents=True, exist_ok=True)
    jpath.write_text(json.dumps(_stub(c, host, rc, wall), indent=2) + "\n")
    print(f"[run ] {c['id']:26} NO_RESULT  rc={rc}", flush=True)
    return dict(id=c["id"], rc=rc, ok=False)


def stage_run(hosts: list[str], per_host: int, only: list[str] | None,
              local: bool) -> int:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cs = [c for c in cases() if not only or c["id"] in only]
    if not cs:
        print("no cases selected")
        return 2
    results: list[dict] = []
    lock = threading.Lock()
    if local:
        sem = threading.Semaphore(per_host)

        def go_local(c: dict) -> None:
            with sem:
                r = run_one(c, "local", True)
            with lock:
                results.append(r)

        ts = [threading.Thread(target=go_local, args=(c,)) for c in cs]
        for t in ts:
            t.start()
        for t in ts:
            t.join()
    else:
        buckets: dict[str, list[dict]] = {h: [] for h in hosts}
        for i, c in enumerate(sorted(cs, key=lambda c: -c["cap"])):
            buckets[hosts[i % len(hosts)]].append(c)

        def worker(host: str, queue: list[dict]) -> None:
            sem = threading.Semaphore(per_host)
            ts = []

            def go(c: dict) -> None:
                with sem:
                    r = run_one(c, host, False)
                with lock:
                    results.append(r)

            for c in queue:
                t = threading.Thread(target=go, args=(c,))
                t.start()
                ts.append(t)
            for t in ts:
                t.join()

        for h, q in buckets.items():
            print(f"[run ] {h}: {len(q)} cases, {per_host} at a time")
        hts = [threading.Thread(target=worker, args=(h, buckets[h])) for h in hosts]
        for t in hts:
            t.start()
        for t in hts:
            t.join()

    bad = [r["id"] for r in results if not r["ok"]]
    print(f"[run ] {len(results)} cases, {len(bad)} without a JSON result")
    for b in bad:
        print(f"[run ]   NO_RESULT: {b}")
    return 1 if bad else 0


# ───────────────────────────── stage: --plot ──────────────────────────────────

def ensure_plot_deps() -> None:
    try:
        import matplotlib  # noqa: F401
        import numpy  # noqa: F401
        return
    except ImportError:
        pass
    if os.environ.get("BENCH_AUSM_UV"):
        sys.exit("matplotlib/numpy unavailable even under uv; install them and rerun --plot")
    os.environ["BENCH_AUSM_UV"] = "1"
    os.execvp("uv", ["uv", "run", "--quiet", "--with", "matplotlib", "--with", "numpy",
                     "python3", str(Path(__file__).resolve()), *sys.argv[1:]])


def load_json() -> list[dict]:
    recs = []
    for p in sorted(JSON_DIR.glob("*.json")):
        try:
            recs.append(json.loads(p.read_text()))
        except json.JSONDecodeError as e:
            print(f"[plot] skipping unparseable {p.name}: {e}")
    return recs


def vortex_table(recs: list[dict]) -> tuple[str, dict]:
    """Arm (A) table + the L1/L2 verdicts, computed from the JSON only."""
    v = {r["id"]: r for r in recs if r.get("arm") == "vortex"}
    lines = []
    lines.append("### (A) Stationary low-Mach vortex — "
                 f"normalised L1 velocity error `e_v`, {VORTEX_TFRAC} of one turnover\n")
    lines.append("`e_v = L1|v − v_exact| / v_max`. The exact solution is *stationary*, "
                 "so every value here is numerical error. `ratio` is "
                 "`e_v(M=0.01)/e_v(M=0.1)` on that grid — band `<= 2.0` for AUSM+-up "
                 f"(an acoustically-scaled flux is predicted to give ~10).\n")
    hdr = "| flux | grid | " + " | ".join(f"M={m}" for m in VORTEX_MACH) + " | ratio 0.01/0.1 | band | verdict |"
    lines.append(hdr)
    lines.append("|---" * (3 + len(VORTEX_MACH) + 2) + "|")
    verdicts: dict[str, str] = {}
    series: dict[tuple[str, int], list[float]] = {}
    # A case that ran and went non-physical is a FAIL of the gate, not a
    # NO_RESULT: the question was asked and the answer was "it diverged".
    # NO_RESULT is reserved for a case with no record at all.
    diverged: dict[tuple[str, int], list[bool]] = {}
    for f in VORTEX_FLUXES:
        for n in VORTEX_N:
            row = []
            vals: list[float | None] = []
            div: list[bool] = []
            for m in VORTEX_MACH:
                r = v.get(f"vtx_{f}_m{m}_n{n}")
                e = r.get("e_v_normalised") if r else None
                bad = bool(r) and (r.get("stop_reason") == "nonphysical"
                                   or r.get("l3_positivity") is False)
                missing = (not r) or r.get("verdict") == "NO_RESULT"
                unusable = missing or bad or e is None or \
                    r.get("stop_reason") not in (None, "t_final_reached")
                div.append(bad)
                vals.append(None if unusable else float(e))
                if bad:
                    row.append(f"**DIVERGED** ({r.get('steps', '?')} steps)")
                else:
                    row.append("—" if vals[-1] is None else f"`{vals[-1]:.4e}`")
            series[(f, n)] = vals
            diverged[(f, n)] = div
            lo, hi = vals[VORTEX_MACH.index("0.1")], vals[VORTEX_MACH.index("0.01")]
            if lo and hi and lo > 0:
                ratio = hi / lo
                rs = f"`{ratio:.3f}`"
            else:
                ratio, rs = None, "—"
            if f == "ausm":
                if ratio is not None:
                    verdict = "**PASS**" if ratio <= BAND_L1_RATIO else "**FAIL**"
                elif any(div):
                    verdict = "**FAIL**"   # diverged: the band cannot be met
                else:
                    verdict = "NO_RESULT"
                verdicts[f"L1_n{n}"] = verdict.strip("*")
            else:
                verdict = "*reported*"
            lines.append(f"| {f} | {n}x{n} | " + " | ".join(row) +
                         f" | {rs} | `{BAND_L1_RATIO}` | {verdict} |")
    # L2: monotone decrease under refinement, per flux per Mach.
    l2 = {}
    for f in VORTEX_FLUXES:
        for k, m in enumerate(VORTEX_MACH):
            col = [series[(f, n)][k] for n in VORTEX_N]
            if any(diverged[(f, n)][k] for n in VORTEX_N):
                l2[(f, m)] = "FAIL"
            elif any(c is None for c in col):
                l2[(f, m)] = "NO_RESULT"
            else:
                l2[(f, m)] = "PASS" if all(col[i + 1] < col[i] for i in range(len(col) - 1)) else "FAIL"
    lines.append("")
    lines.append("L2 (e_v falls monotonically under refinement, 40 -> 80 -> 160):\n")
    lines.append("| flux | " + " | ".join(f"M={m}" for m in VORTEX_MACH) + " |")
    lines.append("|---" * (1 + len(VORTEX_MACH)) + "|")
    for f in VORTEX_FLUXES:
        lines.append(f"| {f} | " + " | ".join(l2[(f, m)] for m in VORTEX_MACH) + " |")
    for f in VORTEX_FLUXES:
        for m in VORTEX_MACH:
            if f == "ausm":
                verdicts[f"L2_m{m}"] = l2[(f, m)]
    # L3: positivity, all gated cases.
    bad3 = [r["id"] for r in recs if r.get("arm") == "vortex" and r.get("gated")
            and r.get("l3_positivity") is not True]
    verdicts["L3"] = "PASS" if not bad3 else "FAIL (" + ", ".join(bad3) + ")"
    lines.append("")
    lines.append(f"L3 (density and pressure positive throughout, gated AUSM+-up cases): "
                 f"**{verdicts['L3']}**")
    return "\n".join(lines), dict(verdicts=verdicts, series=series, l2=l2)


def cfl_table(recs: list[dict]) -> str:
    """Arm (D): the CFL-stability map that explains arm (A)'s divergences."""
    # Arm (A)'s CFL-0.3 cases at the arm-D grid are the CFL-0.3 column.
    bykey: dict[tuple[str, str, str, int], dict] = {}
    for r in recs:
        if r.get("arm") in ("cflsweep", "vortex"):
            bykey[(r.get("scheme"), f"{r.get('mach')}", f"{r.get('cfl')}",
                   r.get("n"))] = r

    def usable(r: dict | None) -> bool:
        """Did this case reach its OWN output time?

        Arm (A) already applies this rule; arm (D) now applies the same one, for
        the same reason and after it bit. `e_v` is evaluated at whatever physical
        time the case actually reached, so a case cut off by its wall clock
        carries a number measured at a DIFFERENT time from its own ladder's other
        rungs. Entering it in a ratio or a least-squares order silently compares
        t = 43 against t = 53 and reads the shortfall as accuracy -- which is how
        the 160^2 rung at M = 0.01 first appeared to lift AUSM+-up's order from
        0.89 to 1.05 and HLLC's from 1.01 to 1.27. INCOMPLETE is not a number.
        """
        return bool(r) and r.get("e_v_normalised") is not None \
            and r.get("stop_reason") in (None, "t_final_reached")

    def cell(f: str, m: str, c: str, n: int) -> str:
        r = bykey.get((f, m, c, n))
        if not r:
            return "—"
        if r.get("stop_reason") == "nonphysical" or r.get("e_v_normalised") is None:
            return f"**DIVERGED** ({r.get('steps', '?')} steps)"
        if not usable(r):
            frac = ""
            tr, tt = r.get("t_final_reached"), r.get("t_final_target")
            if tr and tt:
                frac = f", t = {tr / tt:.2f} of target"
            return (f"**INCOMPLETE** ({r.get('stop_reason')} at "
                    f"{r.get('wall_s', 0):.0f} s{frac})")
        return f"`{float(r['e_v_normalised']):.4e}`"

    def fa(mach: float) -> float:
        m0 = min(1.0, max(0.0, mach))
        return m0 * (2.0 - m0)

    out = ["\n### (D) CFL stability map — why arm (A)'s AUSM+-up cases diverge "
           f"(diagnostic, {CFLSWEEP_N}x{CFLSWEEP_N} grid)\n",
           "`e_v` where the run completed; `DIVERGED` where it went non-physical. "
           "`CFL_max ~ 2.8 f_a` is the stiffness bound on AUSM+-up's `M_p` term "
           "derived in `sweep.py` — a *prediction*, written down with this arm, "
           "not fitted to the table.\n",
           "| flux | M | `f_a` | predicted `CFL_max` | "
           + " | ".join(f"CFL {c}" for c in CFLSWEEP_CFL) + " |"]
    out.append("|---" * (4 + len(CFLSWEEP_CFL)) + "|")
    for f in CFLSWEEP_FLUXES:
        for m in VORTEX_MACH:
            cells = [cell(f, m, c, CFLSWEEP_N) for c in CFLSWEEP_CFL]
            fv = fa(float(m))
            out.append(f"| {f} | {m} | `{fv:.4f}` | `{2.8 * fv:.3f}` | "
                       + " | ".join(cells) + " |")
    out.append(f"\nRefinement at CFL {CFLREFINE_CFL}, inside the bound at every Mach "
               "number above — the L2 property (does `e_v` fall under refinement?) "
               "measured where arm (A)'s CFL-0.3 runs had already diverged. Three "
               f"rungs: {CFLSWEEP_N} -> {CFLREFINE_N} -> {CFLREFINE2_N}. `order` is "
               "the least-squares slope of `log e_v` against `log N` over whichever "
               "rungs REACHED THEIR OUTPUT TIME — first order would be 1.0. A rung "
               "cut off by its wall clock is marked INCOMPLETE and is excluded from "
               "the ratios and from the fit, because its `e_v` was measured at a "
               "different physical time from the rungs it would be compared against. "
               "This table is a **diagnostic**: arm (A)'s L2 verdict is still read "
               "off arm (A)'s own CFL-0.3 runs and still FAILs.\n")
    rungs = [CFLSWEEP_N, CFLREFINE_N, CFLREFINE2_N]
    out.append("| flux | M | " + " | ".join(f"{n}x{n}" for n in rungs)
               + " | ratios | order | falls? |")
    out.append("|---" * (5 + len(rungs)) + "|")
    for f in CFLSWEEP_FLUXES:
        for m in VORTEX_MACH:
            vals = []
            for n in rungs:
                r = bykey.get((f, m, CFLREFINE_CFL, n))
                vals.append(r.get("e_v_normalised") if usable(r) else None)
            cells = [cell(f, m, CFLREFINE_CFL, n) for n in rungs]
            ratios = [f"`{vals[i + 1] / vals[i]:.3f}`"
                      for i in range(len(rungs) - 1)
                      if vals[i] and vals[i + 1]]
            have = [(n, v) for n, v in zip(rungs, vals) if v]
            if len(have) >= 2:
                xs = [math.log(n) for n, _ in have]
                ys = [math.log(v) for _, v in have]
                xm = sum(xs) / len(xs)
                ym = sum(ys) / len(ys)
                den = sum((x - xm) ** 2 for x in xs)
                order = f"`{-sum((x - xm) * (y - ym) for x, y in zip(xs, ys)) / den:.3f}`"
                falls = "yes" if all(vals[i + 1] < vals[i]
                                     for i in range(len(rungs) - 1)
                                     if vals[i] and vals[i + 1]) else "**no**"
            else:
                order, falls = "—", "—"
            out.append(f"| {f} | {m} | " + " | ".join(cells) + " | "
                       + (" / ".join(ratios) if ratios else "—")
                       + f" | {order} | {falls} |")
    return "\n".join(out)


def carb_table(recs: list[dict]) -> str:
    duct = {r.get("flux_key"): r for r in recs if r.get("arm") == "quirk_duct"}
    cyl = {(r.get("flux_key"), r.get("mach"), r.get("cells_per_d")): r
           for r in recs if r.get("arm") == "cylinder"}
    out = []
    out.append("\n### (B) Merged carbuncle gate, AUSM+-up vs HLLC in the same build\n")
    out.append("Quirk odd–even duct, 20 x 800 unit cells, Ms = 6, centre-line ±1e-6, "
               "2000 steps. Band and diagnostic are `bench_carbuncle`'s own, unchanged.\n")
    out.append("| flux | `Dmax` | band | steps | stop_reason | wall [s] | verdict |")
    out.append("|---|---|---|---|---|---|---|")
    for f in CARB_FLUXES:
        r = duct.get(f)
        if not r:
            out.append(f"| {f} | — | `{BAND_DUCT_DMAX}` | — | no JSON | — | **NO_RESULT** |")
            continue
        d = r.get("dmax")
        out.append(f"| {f} | `{d:.6e}` | `{BAND_DUCT_DMAX}` | "
                   f"{r.get('steps_done', '?')}/{r.get('steps_requested', '?')} | "
                   f"{r.get('stop_reason')} | {r.get('wall_seconds', r.get('wall_s', '?')):.0f} | "
                   f"**{r.get('verdict')}** |")
    out.append("\nHypersonic cylinder bow shock. `N` = stagnation-line non-monotonicity "
               f"(band `{BAND_CYL_MONO}`); `P` = nose protrusion in cells (band "
               f"`{BAND_CYL_SPIKE}`); grade = Kitamura 2/1/0.\n")
    out.append("| flux | M | cells/D | `N` | `P` | grade | resid [orders] | "
               "`p_wall/p_t2 − 1` | steps | wall [s] | verdict |")
    out.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for f in CARB_FLUXES:
        for m in CARB_MACH:
            for n in CARB_CELLS:
                r = cyl.get((f, float(m), n))
                if not r:
                    out.append(f"| {f} | {m} | {n} | — | — | — | — | — | — | — | **NO_RESULT** |")
                    continue
                pw, pt = r.get("p_wall_over_pinf"), r.get("p_pitot_over_pinf")
                pws = "—" if not (pw and pt) else f"{100.0 * (pw / pt - 1.0):+.1f}%"
                out.append(
                    f"| {f} | {m} | {n} | `{r.get('N', float('nan')):.5f}` | "
                    f"`{r.get('P', float('nan')):.3f}` | {r.get('grade')} | "
                    f"{r.get('resid_orders', float('nan')):.2f} | {pws} | "
                    f"{r.get('steps_done', '?')}/{r.get('steps_requested', '?')} | "
                    f"{r.get('wall_seconds', r.get('wall_s', '?')):.0f} | "
                    f"**{r.get('verdict')}** |")
    # (C) Billig standoff. Prefers the sub-cell records written by --standoff;
    # falls back to the driver's own nearest-cell field when they are absent, so
    # the table is never silently empty.
    sub = {r.get("case"): r for r in recs if r.get("arm") == "standoff_subcell"}
    out.append("\n### (C) Billig (1967) standoff, sub-cell, on the same grids\n")
    if sub:
        out.append(
            "`Delta/R = 0.386 exp(4.67/M^2)`. Two locators on the **same committed** "
            "stagnation-line profiles, so the difference between the columns is the "
            "locator and nothing else:\n\n"
            "* **half-jump** is the cylinder driver's own rule (first cell whose "
            "pressure exceeds `p_inf + (p2-p_inf)/2`, reported at the cell centre) -- "
            "quantised to `dx` and biased upstream by half the captured shock's width, "
            "so a more dissipative scheme reports a larger standoff *because* it is "
            "more dissipative;\n"
            "* **grad-max** is `field_efvm_diag`'s `GradientMax` on density with parabolic "
            f"sub-cell refinement, floor `{STANDOFF_G_MIN} rho_inf/dx`, inside "
            "`SearchWindow::billig_blunt_body` -- `bench_billig_standoff`'s declared "
            "recipe, reused verbatim.\n\n"
            "`front` is the captured shock's width in cells, from the measured peak "
            "gradient and the exact Rankine-Hugoniot jump. `bias` is the locator's own "
            "systematic error at that width, measured by "
            "`field_efvm_diag::measure_subcell_noise` on a ramp probe of that width over 16 "
            "sub-cell phases, and `|err|` is that probe's worst case -- NOT subtracted "
            "from the measurement, reported beside it. `|err|` is the number to read "
            "before believing a flux-to-flux difference: it jumps by 5x once the "
            "captured front passes ~4 cells, which is the width at which "
            "`GradientMax`'s parabolic refinement stops having a single peak to "
            "refine. Band `{100.0 * BAND_STANDOFF_REL:.0f}%` on `Delta/R` is "
            "`bench_billig_standoff`'s, borrowed for reporting; this arm is **not "
            "gated** (see README section 3.5).\n"
        )
        out.append("| flux | M | cells/D | Billig `Delta` | half-jump `Delta` | rel err | "
                   "grad-max `Delta` | rel err | `front` [cells] | `bias` [cells] | "
                   f"`|err|` [cells] | within {100.0 * BAND_STANDOFF_REL:.0f}%? |")
        out.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for f in CARB_FLUXES:
            for m in CARB_MACH:
                for n in CARB_CELLS:
                    r = sub.get(f"cyl_{f}_m{m}_n{n}")
                    if not r:
                        out.append(f"| {f} | {m} | {n} | — | — | — | — | — | — | — | — | "
                                   "**NO_RESULT** |")
                        continue
                    def num(k, fmt="{:.5f}"):
                        v = r.get(k)
                        return "—" if v is None else fmt.format(v)
                    def pct(k):
                        v = r.get(k)
                        return "—" if v is None else f"{100.0 * v:+.1f}%"
                    g = r.get("rel_err_gradmax")
                    ok = "—" if g is None else ("yes" if abs(g) <= BAND_STANDOFF_REL else "**no**")
                    out.append(
                        f"| {f} | {m} | {n} | `{num('billig_standoff')}` | "
                        f"`{num('delta_halfjump')}` | {pct('rel_err_halfjump')} | "
                        f"`{num('delta_gradmax')}` | {pct('rel_err_gradmax')} | "
                        f"{num('front_width_cells', '{:.2f}')} | "
                        f"{num('locator_bias_cells', '{:+.3f}')} | "
                        f"{num('locator_err_cells', '{:.3f}')} | {ok} |")
        out.append("\nEvery half-jump column above was checked against the `standoff` "
                   "field the driver committed and is identical to it: the two locators "
                   "are being compared on the same data, not on two different runs.")
    else:
        out.append("`Delta/R = 0.386 exp(4.67/M^2)` — the correlation the cylinder driver "
                   "already evaluates per case, read to the nearest cell. Run "
                   "`sweep.py --standoff` for the sub-cell measurement.\n")
        out.append("| M | cells/D | Billig `Delta` | AUSM+-up `Delta` | rel err | "
                   "HLLC `Delta` | rel err |")
        out.append("|---|---|---|---|---|---|---|")
        for m in CARB_MACH:
            for n in CARB_CELLS:
                ra = cyl.get(("ausm", float(m), n))
                rh = cyl.get(("hllc", float(m), n))
                bil = (ra or rh or {}).get("billig_standoff")
                def fmt(r):
                    if not r or r.get("standoff") is None or bil in (None, 0):
                        return "—", "—"
                    sv = float(r["standoff"])
                    return f"`{sv:.5f}`", f"{100.0 * abs(sv - bil) / bil:.1f}%"
                a1, a2 = fmt(ra)
                h1, h2 = fmt(rh)
                bs = "—" if bil is None else f"`{bil:.5f}`"
                out.append(f"| {m} | {n} | {bs} | {a1} | {a2} | {h1} | {h2} |")
    return "\n".join(out)


def write_plots(info: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    series = info["series"]
    machs = [float(m) for m in VORTEX_MACH]

    # Fig 1: e_v vs Mach, one line per (flux, grid). The gated property is the
    # *slope*: flat = low-Mach consistent, 1/M = acoustically scaled.
    fig, axes = plt.subplots(1, len(VORTEX_N), figsize=(4.2 * len(VORTEX_N), 3.6),
                             sharey=True)
    for ax, n in zip(axes, VORTEX_N):
        for f in VORTEX_FLUXES:
            ys = series[(f, n)]
            xs = [m for m, y in zip(machs, ys) if y is not None]
            yy = [y for y in ys if y is not None]
            if xs:
                ax.loglog(xs, yy, "o-", label=f)
        if series[("ausm", n)][0] is not None:
            ref0 = series[("ausm", n)][0]
            ax.loglog(machs, [ref0 * machs[0] / m for m in machs], "k--", lw=0.9,
                      label="1/M reference")
        ax.set_title(f"{n}x{n}")
        ax.set_xlabel("peak vortex Mach number")
        ax.grid(True, which="both", alpha=0.3)
    axes[0].set_ylabel(r"$e_v = L_1|v-v_{exact}|/v_{max}$")
    axes[-1].legend(fontsize=8)
    fig.suptitle("Stationary low-Mach vortex: normalised velocity error vs Mach "
                 f"({VORTEX_TFRAC} turnover)")
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "low_mach_vortex_error_vs_mach.png", dpi=140)
    plt.close(fig)

    # Fig 2: refinement at the lowest Mach number.
    fig, ax = plt.subplots(figsize=(5.0, 3.8))
    k = VORTEX_MACH.index("0.01")
    for f in VORTEX_FLUXES:
        ys = [series[(f, n)][k] for n in VORTEX_N]
        xs = [n for n, y in zip(VORTEX_N, ys) if y is not None]
        yy = [y for y in ys if y is not None]
        if xs:
            ax.loglog(xs, yy, "o-", label=f)
    if series[("ausm", VORTEX_N[0])][k] is not None:
        y0 = series[("ausm", VORTEX_N[0])][k]
        ax.loglog(VORTEX_N, [y0 * VORTEX_N[0] / n for n in VORTEX_N], "k--", lw=0.9,
                  label="1st order")
    ax.set_xlabel("cells per side")
    ax.set_ylabel(r"$e_v$")
    ax.set_title("Refinement at M = 0.01")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "low_mach_vortex_refinement.png", dpi=140)
    plt.close(fig)


def stage_standoff() -> int:
    """Re-measure arm (C) to sub-cell precision from the COMMITTED cylinder JSON.

    No physics is re-run: every cylinder JSON already carries its stagnation-line
    profile (`stagline` = x, p/p_inf, rho/rho_inf), which is all a front locator
    needs. Each case is exported to a text profile and handed to
    `bench_ausm_standoff_subcell`, which calls `field_efvm_diag`'s audited locators --
    the same `GradientMax` + `billig_blunt_body` window + `0.1 rho_inf/dx` floor
    that `bench_billig_standoff` declared.

    This runs on linux-x86_64 rather than through mac-run on purpose: it is a
    few hundred microseconds of arithmetic per case on data that is already in
    the repository, so shipping a worktree to a Mac for it would cost more than
    it measures. Nothing it produces is a timing.
    """
    recs = [r for r in load_json() if r.get("arm") == "cylinder"]
    if not recs:
        print(f"[stand] no cylinder JSON in {OUT_JSON_SUB} -- run --run first")
        return 2
    # Tagged too: a cross-architecture re-measurement exports its OWN stagnation-
    # line profiles, so it never overwrites the primary run's scratch with another
    # architecture's data.
    prof_dir = HERE / "out" / (f"standoff_{TAG}" if TAG else "standoff")
    prof_dir.mkdir(parents=True, exist_ok=True)
    fails = 0
    for r in sorted(recs, key=lambda r: r.get("id", "")):
        cid = r.get("id", "unnamed")
        stag = r.get("stagline")
        if not stag:
            print(f"[stand] {cid:22} no `stagline` in the JSON -- skipped")
            fails += 1
            continue
        prof = prof_dir / f"{cid}.prof"
        with prof.open("w") as fh:
            fh.write(f"# stagnation-line profile of {cid}, from out/json/{cid}.json\n")
            fh.write("# x   p/p_inf   rho/rho_inf\n")
            for row in stag:
                fh.write(f"{row[0]!r} {row[1]!r} {row[2]!r}\n")
        out_json = JSON_DIR / f"standoff_{cid}.json"
        log = LOG_DIR / f"standoff_{cid}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        argv = ["cargo", "run", "--release", "--quiet", "--example", STANDOFF_BIN, "--",
                "--profile", str(prof), "--case", cid,
                "--flux", str(r.get("flux_key")), "--mach", str(r.get("mach")),
                "--cells-per-d", str(r.get("cells_per_d")), "--dx", repr(r.get("dx")),
                "--radius", repr(r.get("radius")), "--gamma", repr(r.get("gamma")),
                "--p-trigger", repr(r.get("p_trigger_over_pinf")),
                "--out", str(out_json)]
        if r.get("standoff") is not None:
            argv += ["--driver-standoff", repr(r["standoff"])]
        with log.open("w") as fh:
            rc = subprocess.call(argv, cwd=str(REPO), stdout=fh, stderr=subprocess.STDOUT)
        if rc != 0:
            print(f"[stand] {cid:22} rc={rc} -- see {log}")
            fails += 1
            continue
        rec = json.loads(out_json.read_text())
        rec["id"] = f"standoff_{cid}"
        rec["gated"] = False
        # Where this arithmetic ran, and on which run's data. Nothing here is a
        # timing, but the record still has to say where it came from.
        rec["host"] = host_label()
        rec["arch"] = platform.machine()
        rec["source_json"] = f"{OUT_JSON_SUB}/{cid}.json"
        rec["source_host"] = r.get("host")
        out_json.write_text(json.dumps(rec, indent=2) + "\n")
        print(f"[stand] {cid:22} half-jump {rec['delta_halfjump']:.5f} -> "
              f"grad-max {rec['delta_gradmax']:.5f}  "
              f"(Billig {rec['billig_standoff']:.5f}, "
              f"{100.0 * rec['rel_err_gradmax']:+.1f}%, "
              f"front {rec['front_width_cells']:.2f} cells, "
              f"locator bias {rec['locator_bias_cells']:+.3f} cell)")
    if fails:
        print(f"[stand] {fails} case(s) produced no record")
        return 1
    print("[stand] done -- run --plot to rewrite the results block")
    return 0


def stage_plot() -> int:
    ensure_plot_deps()
    recs = load_json()
    if not recs:
        print(f"[plot] no JSON in {OUT_JSON_SUB} — run --run first")
        return 2
    arches = sorted({(r.get("arch") or r.get("target")).split("-")[0] for r in recs
                     if r.get("arch") or r.get("target")})
    # Records from before the wall was a choice have a no-slip wall and no such field.
    walls = sorted({r.get("wall_velocity", "no-slip") for r in recs if r.get("case") == "cylinder"})
    vt, info = vortex_table(recs)
    dt_ = cfl_table(recs)
    ct = carb_table(recs)
    header = (
        f"Generated by `sweep.py --plot` from `{OUT_JSON_SUB}/*.json` — one JSON per case, "
        "written by the case itself the moment it finished. Release build on "
        + (", ".join(arches) or "an unknown platform")
        + f". Cylinder wall: {', '.join(walls)}. Regenerate with `sweep.py --build && sweep.py --run && "
          "sweep.py --plot`.\n"
    )
    body = header + "\n" + vt + "\n" + dt_ + "\n" + ct + "\n"
    if TAG:
        # A tagged run is a re-measurement of the same matrix somewhere else; it
        # gets its own results file and never rewrites the README's block, so
        # the two architectures' numbers can be diffed rather than one lost.
        side = HERE / f"out/results_{TAG}.md"
        side.write_text(
            f"<!-- generated by `sweep.py --tag {TAG} --plot`; do not edit by hand -->\n"
            f"# `bench_ausm_plus_up` results, tag `{TAG}`\n\n" + body)
        print(f"[plot] wrote {side}")
        write_plots(info)
        print(f"[plot] wrote {PLOT_DIR}/")
        print("[plot] gated verdicts:")
        for k, v in sorted(info["verdicts"].items()):
            print(f"[plot]   {k}: {v}")
        if any(v.startswith("NO_RESULT") for v in info["verdicts"].values()):
            return 1
        return 0
    readme = HERE / "README.md"
    if readme.exists():
        txt = readme.read_text()
        b, e = "<!-- RESULTS:BEGIN -->", "<!-- RESULTS:END -->"
        if b in txt and e in txt:
            pre, rest = txt.split(b, 1)
            _, post = rest.split(e, 1)
            readme.write_text(pre + b + "\n" + body + e + post)
            print(f"[plot] rewrote the results block in {readme}")
        else:
            print(f"[plot] {readme} has no RESULTS markers; results not injected")
    write_plots(info)
    print("[plot] wrote plots/")
    print("[plot] gated verdicts:")
    for k, v in sorted(info["verdicts"].items()):
        print(f"[plot]   {k}: {v}")
    failed = [k for k, v in info["verdicts"].items() if not v.startswith("PASS")]
    # Like the carbuncle gate, a FAIL is evidence and exits 0; only a missing
    # result is a harness problem.
    if any(v.startswith("NO_RESULT") for v in info["verdicts"].values()):
        return 1
    if failed:
        print(f"[plot] {len(failed)} gated property(ies) not PASS — recorded, exit 0")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--standoff", action="store_true",
                    help="re-measure arm (C) sub-cell from the committed cylinder JSON")
    ap.add_argument("--hosts", default="macos-arm64-a,macos-arm64-b")
    ap.add_argument("--per-host", type=int, default=2)
    ap.add_argument("--local", action="store_true",
                    help="run on linux-x86_64 instead of the Macs (mac-run exit 75)")
    ap.add_argument("--only", default="", help="comma-separated case ids")
    ap.add_argument("--tag", default="",
                    help="put this run's evidence in out/json_<tag>, out/log_<tag>, "
                         "plots/<tag> and out/results_<tag>.md instead of the "
                         "primary out/json and the README block")
    a = ap.parse_args()
    set_tag(a.tag)
    hosts = [h for h in a.hosts.split(",") if h]
    only = [s for s in a.only.split(",") if s] or None
    if a.plan:
        return stage_plan()
    if a.build:
        return stage_build(hosts)
    if a.run:
        return stage_run(hosts, a.per_host, only, a.local)
    if a.standoff:
        return stage_standoff()
    if a.plot:
        return stage_plot()
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
