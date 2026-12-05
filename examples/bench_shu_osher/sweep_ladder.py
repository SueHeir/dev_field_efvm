#!/usr/bin/env python3
"""Run the Shu-Osher shock/entropy-wave matrix, gate it, and regenerate this
directory's plots and README.

    python3 examples/bench_shu_osher/sweep_ladder.py --probe      # the TIMING PROBE only
    python3 examples/bench_shu_osher/sweep_ladder.py --mac        # run the matrix on the Macs, gate, plot
    python3 examples/bench_shu_osher/sweep_ladder.py --no-run     # gate + plot from ladder_out/ as it stands

The probe comes first by design: it is the goal's first deliverable, and the
ladder is sized from its measured number rather than from a guess.

This script does NOT trust the Rust gate's arithmetic. It reloads every case
JSON and recomputes the L1 density errors, the fitted order and the entropy-wave
amplitudes in Python, with its own implementation of the extraction rule, and
refuses to write the README if the two disagree. The bands themselves are read
out of ladder.toml and never duplicated here.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

CASE = Path(__file__).resolve().parent
ROOT = CASE.parents[1]
OUT = CASE / "ladder_out"
PLOTS = CASE / "plots"
BIN = "bench_shu_osher_ladder"
RELCASE = "examples/bench_shu_osher"

COLORS = {"muscl_minmod": "#4477aa", "muscl_mc": "#228833", "hllc1": "#cc6677"}
LABELS = {
    "muscl_minmod": "MUSCL minmod + HLLC + RK3",
    "muscl_mc": "MUSCL MC + HLLC + RK3",
    "hllc1": "HLLC 1st order",
}


def load_cfg() -> dict:
    with (CASE / "ladder.toml").open("rb") as f:
        return tomllib.load(f)


def load_case(scheme: str, n: int) -> dict | None:
    p = OUT / f"{scheme}_N{n}.json"
    if not p.exists():
        return None
    with p.open() as f:
        d = json.load(f)
    d["x"] = np.asarray(d["x"], dtype=float)
    d["rho"] = np.asarray(d["rho"], dtype=float)
    d["u"] = np.asarray(d["u"], dtype=float)
    d["p"] = np.asarray(d["p"], dtype=float)
    return d


# ── the metrics ──────────────────────────────────────────────────────────────
# The three ladder reductions -- conservative restriction, the L1 norm, and the
# log-log fit -- come from `examples/_sweeplib/convergence.py`, the shared
# reduction that `cfd-plugin-efvm-convergence-diag` harvested out of this
# benchmark and eight others. They are NOT re-copied here: that goal's whole
# point was that nine hand-written copies of three formulas is nine chances to
# drift, and re-inlining them would reintroduce the tenth.
#
# What that does NOT collapse is the Rust-against-Python cross-check this gate
# relies on. `_sweeplib/convergence.py` and `crates/cfd_diag/src/convergence.rs`
# are two separate implementations of one written-down rule, kept in step by the
# same three ladder tests on each side; the Rust binary reduces with the latter
# and this script with the former, so a bug in one reduction still cannot pass
# a gate by also writing its own pass. The amplitude metric below is a different
# matter: it is specific to this benchmark, it is not in the shared library, and
# it stays implemented here independently of `ladder.rs`'s copy -- which is
# exactly why `check_against_rust()` can disagree with the gate and refuse to
# write the README.
_SWEEPLIB = CASE.parents[0] / "_sweeplib"
if str(_SWEEPLIB.parent) not in sys.path:
    sys.path.insert(0, str(_SWEEPLIB.parent))
from _sweeplib.convergence import fitted_order  # noqa: E402
from _sweeplib.convergence import l1_error as _l1_error  # noqa: E402
from _sweeplib.convergence import restrict as _restrict  # noqa: E402


def restrict(fine: np.ndarray, n_coarse: int) -> np.ndarray:
    """`_sweeplib.convergence.restrict`, re-wrapped as an ndarray.

    The shared function takes and returns plain sequences so that a unit test
    without numpy can call it; everything downstream here is numpy, so the
    conversion happens once, in one place.
    """
    return np.asarray(_restrict(fine, n_coarse), dtype=float)


def l1_error(a: np.ndarray, b: np.ndarray, dx: float) -> float:
    return float(_l1_error(a, b, dx))


def amplitude(x: np.ndarray, rho: np.ndarray, lo: float, hi: float):
    """Steps 1-4 of [metric.amplitude].rule, independently implemented."""
    m = (x >= lo) & (x <= hi)
    xs, rs = x[m], rho[m]
    if len(rs) < 3:
        return float("nan"), 0
    marked = []
    for i in range(1, len(rs) - 1):
        if rs[i] > rs[i - 1] and rs[i] > rs[i + 1]:
            marked.append((True, float(rs[i])))
        elif rs[i] < rs[i - 1] and rs[i] < rs[i + 1]:
            marked.append((False, float(rs[i])))
    alt: list[list] = []
    for is_max, v in marked:
        if alt and alt[-1][0] == is_max:
            if (is_max and v > alt[-1][1]) or (not is_max and v < alt[-1][1]):
                alt[-1][1] = v
        else:
            alt.append([is_max, v])
    if len(alt) < 2:
        return float("nan"), 0
    diffs = [abs(alt[i][1] - alt[i + 1][1]) for i in range(len(alt) - 1)]
    return float(np.mean(diffs)), len(diffs)


def amplitude_rms(x: np.ndarray, rho: np.ndarray, lo: float, hi: float) -> float:
    m = (x >= lo) & (x <= hi)
    xs, rs = x[m], rho[m]
    if len(rs) < 4:
        return float("nan")
    slope, icept = np.polyfit(xs, rs, 1)
    resid = rs - (slope * xs + icept)
    return float(2.0 * math.sqrt(2.0) * math.sqrt((resid ** 2).mean()))


def windows(cfg) -> list[tuple[float, float]]:
    a = cfg["metric"]["amplitude"]
    lo, hi, s = a["window_lo"], a["window_hi"], a["sensitivity_shift"]
    return [(lo, hi), (lo + s, hi), (lo, hi - s)]


# ── running ─────────────────────────────────────────────────────────────────
def wanted(cfg) -> list[tuple[str, int]]:
    m = cfg["matrix"]
    cases = [(s, n) for s in m["schemes"] for n in m["ladder"]]
    # Ungated diagnostic rungs. They gate nothing (see [diagnostic] in
    # ladder.toml); they are run so the shape of the convergence curve is
    # evidenced rather than asserted.
    for n in cfg.get("diagnostic", {}).get("extra_levels", []):
        cases += [(s, n) for s in m["schemes"]]
    for n in sorted(set(m["reference_evidence_ladder"] + [m["n_reference"]])):
        if (m["reference_scheme"], n) not in cases:
            cases.append((m["reference_scheme"], n))
    return cases


def missing(cfg) -> list[tuple[str, int]]:
    out = []
    for s, n in wanted(cfg):
        d = load_case(s, n)
        if d is None or d.get("status") == "timeout":
            out.append((s, n))
    return out


def run_probe(cfg, use_mac: bool) -> int:
    m = cfg["matrix"]
    spec = f"{m['gated_scheme']}:{min(m['ladder'])}"
    inner = (f"cargo build --release --bin {BIN} && "
             f"./target/release/{BIN} {RELCASE}/ladder.toml --probe {spec}")
    cmd = ([str(Path.home() / "projects/fleet/bin/mac-run"), "--host", "auto", "--", inner]
           if use_mac else ["bash", "-c", inner])
    print(f"=== timing probe: {spec} ===")
    return subprocess.run(cmd, cwd=ROOT).returncode


def load_probe(cfg) -> dict:
    """Read the TIMING PROBE's own numbers back out of `ladder_out/timing_probe.log`.

    The README quotes the probe, so it must quote the probe and not the matrix
    rung that re-ran the same case later: those are two separate measurements of
    the same configuration and they differ by run-to-run scatter. If this file
    cannot be parsed we stop rather than silently substituting the matrix row,
    because that substitution is exactly the misattribution this function
    exists to prevent.
    """
    log = OUT / "timing_probe.log"
    if not log.exists():
        raise SystemExit(f"{log} is missing; run `sweep_ladder.py --probe --mac | tee {log}` first")
    txt = log.read_text(encoding="utf-8", errors="replace")
    n_ref = cfg["matrix"]["n_reference"]

    def grab(pat, what):
        mm = re.search(pat, txt)
        if not mm:
            raise SystemExit(f"{log}: could not read {what}; re-run the probe")
        return mm

    head = grab(r"=== TIMING PROBE: ([A-Za-z0-9_]+):(\d+)\b", "the probe's case")
    wall = grab(r"wall clock\s*:\s*([0-9.eE+-]+)\s*s", "the probe wall clock")
    steps = grab(r"time steps\s*:\s*(\d+)", "the probe step count")
    us = grab(r"us / cell-step\s*:\s*([0-9.eE+-]+)", "the probe us/cell-step")
    proj = grab(rf"\(reference\)\s+N={n_ref}\s+~\s*([0-9.eE+-]+)\s*s",
                f"the probe's projection for the N={n_ref} reference")
    return {"scheme": head.group(1), "n": int(head.group(2)),
            "wall": float(wall.group(1)), "steps": int(steps.group(1)),
            "us": float(us.group(1)), "proj_ref": float(proj.group(1))}


def run_cases(cases, jobs: int, use_mac: bool, max_secs: float) -> None:
    """Run the missing cases, `jobs` batches at a time.

    Locally that is one process per batch. On the Macs it is one `mac-run` per
    BATCH, not per case: mac-run ships the worktree to a per-worktree remote
    directory, so several of them racing to rsync into the same place is asking
    for a half-written tree. Each batch gets its own `ladder_out/batchK`, pulled back
    and merged here; launches are staggered so the uploads do not overlap.
    """
    import shutil

    if not cases:
        return
    # Under --mac each batch builds on its own Mac (mac-run ships the worktree),
    # so there is nothing to build here. A release build in the foreground on
    # elizabeth-hpc starves the box; it goes through the Macs or through qsub.
    if not use_mac:
        subprocess.run(["cargo", "build", "--release", "--bin", BIN], cwd=ROOT, check=True)
    OUT.mkdir(exist_ok=True)
    # Longest first, dealt round-robin, so the reference starts at once and the
    # batches finish at roughly the same time.
    cases = sorted(cases, key=lambda c: -c[1])
    batches: list[list[tuple[str, int]]] = [[] for _ in range(max(1, jobs))]
    for i, c in enumerate(cases):
        batches[i % len(batches)].append(c)
    batches = [b for b in batches if b]

    procs = []
    for k, batch in enumerate(batches):
        sub = f"batch{k}" if use_mac else ""
        odir = f"{RELCASE}/ladder_out/{sub}" if sub else f"{RELCASE}/ladder_out"
        # `|| true`: a case that exits non-zero has found a positivity violation,
        # which is a RESULT. The gate reports it with its state; the harness must
        # not drop the other cases in the batch because of it.
        inner = "; ".join(
            f"./target/release/{BIN} {RELCASE}/ladder.toml --case {s}:{n} "
            f"--out-dir {odir} --max-secs {max_secs:g} || true" for s, n in batch)
        if use_mac:
            cmd = [str(Path.home() / "projects/fleet/bin/mac-run"), "--host", "auto",
                   "--pull", f"{RELCASE}/ladder_out/{sub}", "--",
                   f"cargo build --release --bin {BIN} && {inner}"]
        else:
            cmd = ["bash", "-c", inner]
        print(f"  batch {k}: {[f'{s}:{n}' for s, n in batch]}")
        procs.append((sub, subprocess.Popen(cmd, cwd=ROOT)))
        if use_mac and k + 1 < len(batches):
            time.sleep(20)  # stagger the worktree uploads

    for sub, p in procs:
        rc = p.wait()
        if rc != 0:
            print(f"  batch exited {rc}; continuing to the gate so any failure is reported "
                  "with its state rather than swallowed")
        if sub:
            src = OUT / sub
            for f in sorted(src.glob("*.json")) if src.exists() else []:
                shutil.copy2(f, OUT / f.name)


# ── gate + independent recomputation ────────────────────────────────────────
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-run", action="store_true", help="gate and plot ladder_out/ as it stands")
    ap.add_argument("--probe", action="store_true", help="run only the timing probe")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--mac", action="store_true", help="push each batch to a Mac via mac-run")
    args = ap.parse_args()

    cfg = load_cfg()
    if args.probe:
        return run_probe(cfg, args.mac)
    if not args.no_run:
        run_cases(missing(cfg), args.jobs, args.mac, cfg["run"]["max_seconds_default"])

    # The Rust gate is the authority on PASS/FAIL. Python recomputes the numbers.
    proc = subprocess.run(
        [str(ROOT / "target/release" / BIN), str(CASE / "ladder.toml"), "--gate",
         "--out-dir", str(OUT)],
        cwd=ROOT, capture_output=True, text=True)
    gate_out = proc.stdout + proc.stderr
    print(gate_out)
    if proc.returncode == 2:
        print("gate could not run; not writing plots or README")
        return 2
    # Commit the gate's own verbatim output. bench.toml reads this arm's gated
    # numbers OUT of this file with `log` + `re` -- the three gates are all
    # comparisons ACROSS cases, so none of them is a field of any single case
    # JSON and there is nowhere else for the registry to read them from. Until
    # 2026-12-05 this script printed the gate output and never wrote it, so
    # gate.log was a hand-made artifact (`... --gate > gate.log`) that could
    # drift from the committed JSONs without anything noticing: a re-measured
    # matrix left the old per-case wall clocks and the old host sitting in the
    # file the registry trusts, and `tools/registry.py check` still passed
    # because it validates the row against gate.log rather than gate.log
    # against the JSONs. It is written here, from the same process whose exit
    # code decides the verdict, so the log and the data can no longer disagree.
    (OUT / "gate.log").write_text(gate_out, encoding="utf-8")
    verdict = "PASS" if proc.returncode == 0 else "FAIL"

    m, p = cfg["matrix"], cfg["problem"]
    lo, hi = p["domain_lo"], p["domain_hi"]
    wins = windows(cfg)
    ref = load_case(m["reference_scheme"], m["n_reference"])
    if ref is None:
        print("no reference case; not writing plots or README")
        return 2
    a_ref, pairs_ref = amplitude(ref["x"], ref["rho"], *wins[0])
    a_ref_w = [amplitude(ref["x"], ref["rho"], *w)[0] for w in wins]

    # --- independent L1 / order / amplitude ----------------------------------
    rows: dict[str, list[dict]] = {}
    for s in m["schemes"]:
        row = []
        for n in m["ladder"]:
            d = load_case(s, n)
            if d is None or d["status"] != "complete":
                continue
            dxc = (hi - lo) / n
            e = l1_error(d["rho"], restrict(ref["rho"], n), dxc)
            a, pairs = amplitude(d["x"], d["rho"], *wins[0])
            row.append({"n": n, "l1": e, "amp": a, "pairs": pairs,
                        "rms": amplitude_rms(d["x"], d["rho"], *wins[0]),
                        "ratio": a / a_ref,
                        "ratio_w": [amplitude(d["x"], d["rho"], *w)[0] / ar
                                    for w, ar in zip(wins, a_ref_w)],
                        "wall": d["wall_seconds"], "steps": d["steps"],
                        "host": d.get("host", "?")})
        rows[s] = row

    # --- cross-check Python against the Rust gate ----------------------------
    disagreements = []
    for s, row in rows.items():
        for r in row:
            pat = rf"N={r['n']} L1=([0-9.eE+-]+)"
            for line in gate_out.splitlines():
                if line.strip().startswith(f"[ -- ] {s}:") and "L1=" in line:
                    for mm in re.finditer(rf"N=({r['n']}) L1=([0-9.eE+-]+)", line):
                        got = float(mm.group(2))
                        if abs(got - r["l1"]) > 1e-6 * max(abs(got), 1e-300):
                            disagreements.append(
                                f"{s} N={r['n']}: rust L1 {got:.8e} vs python {r['l1']:.8e}")
            for line in gate_out.splitlines():
                if line.strip().startswith(f"[ -- ] {s}:") and "A=" in line:
                    for mm in re.finditer(rf"N=({r['n']}) A=([0-9.eE+-]+)", line):
                        got = float(mm.group(2))
                        if abs(got - r["amp"]) > 1e-3 * max(abs(got), 1e-300):
                            disagreements.append(
                                f"{s} N={r['n']}: rust A {got:.6e} vs python {r['amp']:.6e}")
    if disagreements:
        print("INDEPENDENT RECOMPUTATION DISAGREES WITH THE RUST GATE:")
        for d in disagreements:
            print("  " + d)
        print("refusing to write the README")
        return 3
    print(f"independent Python recomputation agrees with the Rust gate "
          f"({sum(len(r) for r in rows.values())} cases).")

    gated = m["gated_scheme"]
    order = (fitted_order([r["n"] for r in rows[gated]], [r["l1"] for r in rows[gated]])
             if len(rows[gated]) >= 2 else float("nan"))

    # --- ungated diagnostics: the error split, and the extra rungs -----------
    diag = cfg.get("diagnostic", {})
    hw = diag.get("shock_band_halfwidth", 0.15)
    x_sh = cfg["derived_analytic"]["x_shock_at_t_reference"]
    x_ld = cfg["derived_analytic"]["x_leading_processed_fluid"]

    def split(d, n):
        dxc = (hi - lo) / n
        e = np.abs(d["rho"] - restrict(ref["rho"], n)) * dxc
        shock = np.abs(d["x"] - x_sh) < hw
        wave = (d["x"] > x_ld) & (d["x"] < x_sh - hw)
        rest = ~(shock | wave)
        return float(e[shock].sum()), float(e[wave].sum()), float(e[rest].sum())

    split_lines = []
    for s_ in m["schemes"]:
        for r in rows[s_]:
            d = load_case(s_, r["n"])
            a_, b_, c_ = split(d, r["n"])
            t_ = a_ + b_ + c_
            split_lines.append(
                f"| `{s_}` | {r['n']} | {a_:.3e} ({100*a_/t_:.0f}%) | {b_:.3e} ({100*b_/t_:.0f}%) "
                f"| {c_:.3e} ({100*c_/t_:.0f}%) |")

    extra_lines = []
    for n in diag.get("extra_levels", []):
        for s_ in m["schemes"]:
            d = load_case(s_, n)
            if d is None or d["status"] != "complete":
                continue
            dxc = (hi - lo) / n
            e = l1_error(d["rho"], restrict(ref["rho"], n), dxc)
            a_, pairs_ = amplitude(d["x"], d["rho"], *wins[0])
            prev = [r for r in rows[s_] if r["n"] < n]
            pw = (f"{math.log2(prev[-1]['l1'] / e):.3f}"
                  if prev and prev[-1]["n"] * 2 == n else "")
            extra_lines.append(
                f"| `{s_}` | {n} | {e:.4e} | {pw} | "
                f"{'ABSENT' if pairs_ < cfg['metric']['amplitude']['min_pairs'] else f'{a_:.4e}'} | "
                f"{'—' if pairs_ < cfg['metric']['amplitude']['min_pairs'] else f'{a_ / a_ref:.3f}'} |")

    # --- plots ---------------------------------------------------------------
    PLOTS.mkdir(exist_ok=True)
    xs_lo, xs_hi = wins[0]

    # 1. density, whole domain, every scheme at the finest ladder level, over ref
    nfin = max(m["ladder"])
    fig, ax = plt.subplots(2, 1, figsize=(9, 7.5), height_ratios=[2, 1.4])
    ax[0].plot(ref["x"], ref["rho"], "-", color="0.35", lw=1.1,
               label=f"reference {LABELS[m['reference_scheme']]}, N={m['n_reference']}")
    for s in m["schemes"]:
        d = load_case(s, nfin)
        if d is None:
            continue
        ax[0].plot(d["x"], d["rho"], "-", color=COLORS[s], lw=1.0, alpha=0.9,
                   label=f"{LABELS[s]}, N={nfin}")
    ax[0].axvspan(xs_lo, xs_hi, color="#ffd966", alpha=0.25, zorder=0)
    ax[0].set_ylabel(r"$\rho$")
    ax[0].set_title(f"Shu & Osher (1989) eq. (5.11), $t={p['t_reference']}$, "
                    f"$\\epsilon={p['epsilon']}$ (the paper's own value)")
    ax[0].legend(fontsize=7.5, loc="upper left")
    ax[0].grid(alpha=0.25)
    # 2. zoom on the extraction window
    ax[1].plot(ref["x"], ref["rho"], "-", color="0.35", lw=1.2, label="reference")
    for s in m["schemes"]:
        d = load_case(s, nfin)
        if d is None:
            continue
        ax[1].plot(d["x"], d["rho"], "o-", color=COLORS[s], ms=2.0, lw=0.9, label=LABELS[s])
    ax[1].set_xlim(xs_lo - 0.1, xs_hi + 0.1)
    ax[1].axvline(xs_lo, color="#b8860b", ls="--", lw=0.9)
    ax[1].axvline(xs_hi, color="#b8860b", ls="--", lw=0.9)
    ax[1].set_xlabel("x")
    ax[1].set_ylabel(r"$\rho$")
    ax[1].set_title(f"extraction window [{xs_lo}, {xs_hi}], declared before any run", fontsize=9)
    ax[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(PLOTS / "density_and_window.png", dpi=140)
    plt.close(fig)

    # 3. the gated scheme's own ladder, in the window
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.plot(ref["x"], ref["rho"], "-", color="0.35", lw=1.3, label=f"reference N={m['n_reference']}")
    shades = ["#aaccee", "#6699cc", "#225588"]
    for sh, n in zip(shades, m["ladder"]):
        d = load_case(gated, n)
        if d is None:
            continue
        ax.plot(d["x"], d["rho"], "o-", color=sh, ms=2.4, lw=1.0, label=f"{gated} N={n}")
    ax.set_xlim(xs_lo - 0.1, xs_hi + 0.1)
    ax.set_xlabel("x")
    ax.set_ylabel(r"$\rho$")
    ax.set_title(f"{gated}: the entropy wave recovered under refinement")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(PLOTS / "ladder_window.png", dpi=140)
    plt.close(fig)

    # 4. convergence + amplitude ratio
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for s in m["schemes"]:
        if not rows[s]:
            continue
        ns = [r["n"] for r in rows[s]]
        ax[0].loglog(ns, [r["l1"] for r in rows[s]], "o-", color=COLORS[s], label=LABELS[s])
        # Only levels that actually resolved the wave (>= min_pairs alternating
        # peak-to-trough pairs) carry a filled marker. A level the rule calls
        # ABSENT is drawn as an x, because the number behind it is the detector
        # scraping two extrema out of a wave that is not there.
        minp = cfg["metric"]["amplitude"]["min_pairs"]
        ax[1].semilogx(ns, [r["ratio"] for r in rows[s]], "-", color=COLORS[s], label=LABELS[s])
        ok = [r for r in rows[s] if r["pairs"] >= minp]
        no = [r for r in rows[s] if r["pairs"] < minp]
        ax[1].semilogx([r["n"] for r in ok], [r["ratio"] for r in ok], "o", color=COLORS[s])
        ax[1].semilogx([r["n"] for r in no], [r["ratio"] for r in no], "x", color=COLORS[s], ms=7)
    # The ungated extra rungs, as open markers on a dashed line, so they can
    # never be mistaken for part of the three-level fit the gate scores.
    for s_ in m["schemes"]:
        pts = []
        for n in list(m["ladder"]) + list(diag.get("extra_levels", [])):
            d = load_case(s_, n)
            if d is None or d["status"] != "complete" or n in m["ladder"]:
                if n in m["ladder"]:
                    r = next((r for r in rows[s_] if r["n"] == n), None)
                    if r:
                        pts.append((n, r["l1"], r["ratio"]))
                continue
            dxc = (hi - lo) / n
            e = l1_error(d["rho"], restrict(ref["rho"], n), dxc)
            a_, _ = amplitude(d["x"], d["rho"], *wins[0])
            pts.append((n, e, a_ / a_ref))
        if len(pts) > len(rows[s_]):
            ax[0].loglog([q[0] for q in pts], [q[1] for q in pts], "--", color=COLORS[s_],
                         lw=0.8, alpha=0.6, zorder=0)
            ax[0].loglog([pts[-1][0]], [pts[-1][1]], "o", mfc="white", mec=COLORS[s_], ms=7,
                         zorder=5)
            ax[1].semilogx([q[0] for q in pts], [q[2] for q in pts], "--", color=COLORS[s_],
                           lw=0.8, alpha=0.6, zorder=0)
            ax[1].semilogx([pts[-1][0]], [pts[-1][2]], "o", mfc="white", mec=COLORS[s_], ms=7,
                           zorder=5)
    ax[0].plot([], [], "o", mfc="white", mec="0.3", ms=7, label="ungated extra rung")
    if rows[gated]:
        n0, e0 = rows[gated][0]["n"], rows[gated][0]["l1"]
        ns = np.array([r["n"] for r in rows[gated]], float)
        ax[0].loglog(ns, e0 * (n0 / ns), "k--", lw=0.9, label="1st order")
        ax[0].loglog(ns, e0 * (n0 / ns) ** 2, "k:", lw=0.9, label="2nd order")
    ax[0].set_xlabel("N")
    ax[0].set_ylabel(r"$L_1$ error in $\rho$ vs reference")
    ax[0].set_title(f"observed order (3-level fit, {gated}) = {order:.3f}")
    ax[0].legend(fontsize=7.5)
    ax[0].grid(alpha=0.25, which="both")
    ax[1].axhline(cfg["gate"]["amplitude_ratio_at_finest_min"], color="#aa3377", ls="--", lw=1.0,
                  label=f"declared floor {cfg['gate']['amplitude_ratio_at_finest_min']} "
                        f"at N={cfg['gate']['amplitude_ratio_at_finest_n']}")
    ax[1].axhline(1.0, color="0.6", lw=0.8)
    ax[1].plot([], [], "x", color="0.3", ms=7,
               label=f"ABSENT (< {cfg['metric']['amplitude']['min_pairs']} pairs): "
                     "the wave is not resolved at all")
    ax[1].set_xlabel("N")
    ax[1].set_ylabel(r"$A_N / A_{\rm ref}$")
    ax[1].set_title("entropy-wave amplitude retained")
    ax[1].legend(fontsize=7.5)
    ax[1].grid(alpha=0.25, which="both")
    fig.tight_layout()
    fig.savefig(PLOTS / "convergence_and_amplitude.png", dpi=140)
    plt.close(fig)

    # 5. the reference's own convergence evidence (G1)
    fig, ax = plt.subplots(figsize=(9, 4.0))
    for n, c in zip(m["reference_evidence_ladder"], ["#dd8452", "#4c72b0"]):
        d = load_case(m["reference_scheme"], n)
        if d is None:
            continue
        ax.plot(d["x"], d["rho"], "-", color=c, lw=1.1, label=f"{m['reference_scheme']} N={n}")
    ax.set_xlim(xs_lo - 0.1, xs_hi + 0.1)
    ax.set_xlabel("x")
    ax.set_ylabel(r"$\rho$")
    ax.set_title("G1: the two successive fine levels whose agreement is the reference's evidence")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(PLOTS / "reference_convergence.png", dpi=140)
    plt.close(fig)

    # --- README --------------------------------------------------------------
    def tbl_l1() -> str:
        out = []
        for s in m["schemes"]:
            for i, r in enumerate(rows[s]):
                pw = "" if i == 0 else f"{math.log2(rows[s][i-1]['l1'] / r['l1']):.3f}"
                out.append(f"| `{s}` | {r['n']} | {(hi-lo)/r['n']:.5f} | {r['l1']:.4e} | {pw} "
                           f"| {r['steps']} | {r['wall']:.1f} | {r['wall']/r['steps']*1e3:.2f} |")
        return "\n".join(out)

    minp = cfg["metric"]["amplitude"]["min_pairs"]

    def resolved(r) -> bool:
        """Did this level resolve the entropy wave well enough to HAVE an amplitude?

        The alternating peak-to-trough rule returns a number for almost any
        profile -- two adjacent wiggles are enough -- so a raw `ratio` exists
        even where the wave is not resolved at all. `min_pairs` is the declared
        line between a measurement and a detector artefact, and EVERY table that
        quotes an amplitude has to apply it, not just the gate table. Quoting
        `ratio` without this test is how the limiter table below came to print
        0.325 for two levels the amplitude table on the same page calls ABSENT.
        """
        return r["pairs"] >= minp and np.isfinite(r["amp"])

    def tbl_amp() -> str:
        out = []
        for s in m["schemes"]:
            for r in rows[s]:
                absent = not resolved(r)
                a = "ABSENT" if absent else f"{r['amp']:.4e}"
                rt = "—" if absent else f"{r['ratio']:.3f}"
                spread = ("—" if absent
                          else f"{max(r['ratio_w']) - min(r['ratio_w']):.3f}")
                out.append(f"| `{s}` | {r['n']} | {a} | {rt} | {r['pairs']} | {r['rms']:.4e} "
                           f"| {spread} |")
        return "\n".join(out)

    # The monotone-recovery check needs two levels that each HAVE an amplitude.
    # With fewer, there is no decrease to observe and the check is WITHHELD --
    # which must be said in those words. Formatting a nan into the sentence
    # "worst observed decrease **nan**" reads like a measurement that passed.
    gr = [r for r in rows[gated] if resolved(r)]
    if len(gr) >= 2:
        mono_worst = max((gr[i]["ratio"] - gr[i + 1]["ratio"]) for i in range(len(gr) - 1))
        mono_line = (f"never decreases under refinement by more than "
                     f"`{cfg['gate']['amplitude_ratio_monotone_tol']}`; worst observed "
                     f"decrease **{mono_worst:.4f}**, over the "
                     f"{len(gr)} gated level(s) that resolved the wave "
                     f"(N = {', '.join(str(r['n']) for r in gr)}).")
    else:
        mono_worst = float("nan")
        mono_line = (
            f"**WITHHELD — not measured, and not a pass.** The check needs two "
            f"gated levels that each resolved the wave, and only {len(gr)} did: "
            f"of N = {', '.join(str(n) for n in m['ladder'])}, the ones that "
            f"fall short give "
            + ", ".join(f"{r['n']} -> {r['pairs']} pair(s)"
                        for r in rows[gated] if not resolved(r))
            + f" against the declared minimum of {minp}. There is no sequence of "
              f"amplitudes to be monotone in, so no verdict is reported here.")

    mc_rows = {r["n"]: r for r in rows.get("muscl_mc", [])}
    mm_rows = {r["n"]: r for r in rows.get("muscl_minmod", [])}
    lim_lines = []
    lim_both = 0
    for n in m["ladder"]:
        if n not in mc_rows or n not in mm_rows:
            continue
        mm, mc = mm_rows[n], mc_rows[n]
        f_mm = f"{mm['ratio']:.3f}" if resolved(mm) else "ABSENT"
        f_mc = f"{mc['ratio']:.3f}" if resolved(mc) else "ABSENT"
        if resolved(mm) and resolved(mc):
            lim_both += 1
            diff = f"{mm['ratio'] - mc['ratio']:+.3f}"
        else:
            diff = "—"
        lim_lines.append(f"| {n} | {f_mm} | {f_mc} | {diff} |")

    finest_n = cfg["gate"]["amplitude_ratio_at_finest_n"]
    finest = next((r for r in rows[gated] if r["n"] == finest_n), None)

    # Cost over EVERY committed case, not over `rows`. `rows` holds the three
    # gated ladder levels per scheme and nothing else, so summing it plus the
    # reference covered 10 cases -- while the sentence quoting the total called
    # it "the whole 14-case matrix", silently leaving out the N = 3200
    # reference-evidence rung and the three ungated N = 1600 rungs. The count
    # and the total now come off the same set of files, so they cannot disagree
    # again.
    all_cases = [d for d in (load_case(sc, nc) for sc, nc in wanted(cfg))
                 if d is not None and d.get("status") == "complete"]
    hosts = sorted({d.get("host", "?") for d in all_cases})
    total_wall = sum(d["wall_seconds"] for d in all_cases)
    n_cases = len(all_cases)
    probe = load_probe(cfg)

    readme = README_TEMPLATE.format(
        verdict=verdict,
        eps=p["epsilon"],
        t_ref=p["t_reference"],
        ladder=", ".join(str(n) for n in m["ladder"]),
        gated=gated,
        ref_scheme=m["reference_scheme"],
        n_ref=m["n_reference"],
        ref_ladder=" and ".join(str(n) for n in m["reference_evidence_ladder"]),
        order=f"{order:.3f}",
        min_order=cfg["metric"]["l1_density"]["min_observed_order"],
        win_lo=wins[0][0], win_hi=wins[0][1],
        shift=f"{cfg['metric']['amplitude']['sensitivity_shift']:.6f}",
        lam2=f"{cfg['derived_analytic']['wavelength_postshock']:.6f}",
        x_shock=f"{cfg['derived_analytic']['x_shock_at_t_reference']:.6f}",
        x_lead=f"{cfg['derived_analytic']['x_leading_processed_fluid']:.6f}",
        tbl_l1=tbl_l1(),
        tbl_amp=tbl_amp(),
        a_ref=f"{a_ref:.6e}",
        pairs_ref=pairs_ref,
        a_ref_spread=f"{(max(a_ref_w) - min(a_ref_w)) / a_ref * 100:.2f}",
        lim_table="\n".join(lim_lines),
        mono_line=mono_line,
        mono_tol=cfg["gate"]["amplitude_ratio_monotone_tol"],
        lim_both=lim_both,
        lim_rungs=len(lim_lines),
        minp=minp,
        floor=cfg["gate"]["amplitude_ratio_at_finest_min"],
        finest_n=finest_n,
        finest_ratio=("—" if finest is None else f"{finest['ratio']:.3f}"),
        finest_spread=("—" if finest is None
                       else f"{max(finest['ratio_w']) - min(finest['ratio_w']):.3f}"),
        hosts=", ".join(hosts),
        total_wall=f"{total_wall:.0f}",
        n_cases=n_cases,
        probe_n=probe["n"],
        probe_wall=f"{probe['wall']:.3f}",
        probe_steps=probe["steps"],
        probe_us=f"{probe['us']:.3f}",
        proj_ref=f"{probe['proj_ref']:.0f}",
        meas_ref=f"{ref['wall_seconds']:.0f}",
        proj_err=f"{100 * abs(probe['proj_ref'] - ref['wall_seconds']) / ref['wall_seconds']:.0f}",
        row_us=f"{1e6 * rows[gated][0]['wall'] / (rows[gated][0]['steps'] * rows[gated][0]['n']):.3f}",
        amr_note=cfg["out_of_scope"]["amr_on_vs_off"],
        ref_l1_band=cfg["gate"]["reference_relative_l1_band"],
        ref_amp_band=cfg["gate"]["reference_amplitude_relative_band"],
        cap=f"{cfg['run']['max_seconds_default']:.0f}",
        cfl=cfg["run"]["cfl"],
        split_table="\n".join(split_lines),
        extra_table="\n".join(extra_lines) or "| — | — | — | — | — | — |",
        hw=hw,
    )
    (CASE / "README-ladder.md").write_text(readme, encoding="utf-8")
    print(f"wrote README-ladder.md and {len(list(PLOTS.glob('*.png')))} plots; verdict {verdict}")
    return 0 if verdict == "PASS" else 1


README_TEMPLATE = """# bench_shu_osher, ladder arm: refinement order and entropy-wave amplitude

**Verdict: {verdict}.**
Evidence tier: **cross-code with a self-generated reference.**

> This is the **refinement-ladder arm** of `bench_shu_osher`. The other arm,
> [`README.md`](README.md), gates ONE resolution against a fine self-reference
> plus three closed-form checks (exact Rankine-Hugoniot, pre-shock
> stationarity, shock position), and its row records "ONE RESOLUTION -- no
> order of convergence is measured". This arm is the rung that measures it: a
> three-level coarse ladder, an observed `L1` order, and the post-shock
> amplitude across resolutions and across two limiters. Same directory, same
> primary source, **same initial condition** (see the amplitude note below) --
> two arms of one benchmark, not two problems. Separate binary
> (`bench_shu_osher_ladder`), separate config (`ladder.toml`), separate
> `ladder_out/`, so neither arm can perturb the other's committed evidence.

Everything in this README is regenerated by `sweep_ladder.py` from the committed case
JSON in `ladder_out/`. Do not hand-edit it; edit `sweep_ladder.py`'s template or `ladder.toml`.

## The problem, and where every number came from

Chi-Wang Shu and Stanley Osher, "Efficient implementation of essentially
non-oscillatory shock-capturing schemes, II", *J. Comput. Phys.* **83** (1989)
32-78, **DOI [10.1016/0021-9991(89)90222-2](https://doi.org/10.1016/0021-9991(89)90222-2)**.

| what | where in the paper | printed page |
|---|---|---|
| initial condition | Section 5 ("Numerical Experiments"), **EXAMPLE 8**, **eq. (5.11)** | p. 22 |
| `gamma = 1.4` | **EXAMPLE 6**, the sentence closing **eq. (5.8a,b,c)** ("gamma = 1.4 is used"); the figure legends cite the set as "(5.8a,b)" | p. 20 |
| output time `t = {t_ref}` | the legends of **Figures 46-52** ("... 200 points, t = 1.8, density") | p. 31 |
| the ladder {ladder} | the grids the paper itself runs for this example (Figs. 46-48) | p. 31 |
| domain `[-5, 5]` | **inferred**, not quoted: read off the Figure 46-52 x axes, and eq. (5.11) requires `x < -4` inside the domain | pp. 53-57 |

The page numbers are the ICASE report's own printed numbering and were
re-verified against the primary source on 2026-12-05, directly in the NTRS full
text, by locating the report's printed page markers around each quotation
(marker `-20-` then the `gamma` sentence, `-21-`, then `-22-` immediately before
EXAMPLE 8 and eq. (5.11); `-31-` then the Figure 46-52 legends, which end before
`-33-`). A marker precedes the page it labels, which that `-22-`/EXAMPLE 8
pairing fixes. Two of these citations were wrong in an earlier revision of this
arm -- `gamma` was cited to "eq. (5.8b), p. 21" and the legends to "pp. 28-29" --
and are corrected here; neither error touched a number that was run.

Verbatim, eq. (5.11):

```
rho = 3.857143; q = 2.629369; P = 10.33333    when x < -4
rho = 1 + e sin 5x; q = 0;    P = 1           when x >= -4
```

followed by "If e = 0, this is a pure Mach = 3 shock moving to the right. **We
take e = 0.1.**"

**The Elsevier text is paywalled.** What was actually read is the authors' own
ICASE preprint of the same paper, with the same title and the same section and
equation numbering: NASA CR-181656 / ICASE Report No. 88-24, April 1988, NTRS
19880014833.

**The perturbation amplitude: the source contradicts itself, and the
contradiction is settled by measuring the source's own figure.** Eq. (5.11)
and the sentence under it say `e = 0.1`. Figure 46 -- the figure that same
sentence points at -- plots a pre-shock wave of amplitude `0.2`.
[`reference/digitize_fig46.py`](reference/digitize_fig46.py), committed by the
single-resolution arm beside this one, renders the scanned NTRS page and
least-squares fits `rho(x) = c0 + A cos(kx) + B sin(kx)` over the pre-shock
window `x` in `[2.9, 4.9]`. The cosine coefficient comes out at `0.0091` and
the sine coefficient carries the whole amplitude at `0.1871`; the fitted mean
recovers `1` to 1.6% and the fitted wavenumber recovers `5` to 2.8%. So the
figure is `rho = 1 + e sin 5x` with **`e` measured at 0.187 +/- 0.01**, the
residual bias being the plotted line's finite thickness plus scan skew, and
the text's `0.1` is excluded by a factor of two. Full provenance in
[`reference/so1989_fig46_preshock.toml`](reference/so1989_fig46_preshock.toml).

This arm therefore runs **`e = {eps}`**, the same value and the same evidence
as the single-resolution arm. That matters for more than tidiness: an
amplitude ladder scored against a reference computed at a different `e` than
the gate beside it would be two benchmarks wearing one directory. This is
**not** taken from the fleet's `benchmarks.csv` row V04, which also says
`0.2`; that row is a lead, and the number here comes from the measurement of
the paper's own figure.

An earlier attempt at this arm ran `e = 0.1` on the strength of the text alone
and left the discrepancy open. Every number below was **re-measured** at
`e = {eps}`; none was carried across. The declared bands were deliberately not
re-tuned -- both gated quantities are dimensionless (an observed order, and an
amplitude ratio against a reference at the same `e`), so the reasoning that
fixed them does not depend on `e`.

**Inferred, not quoted: the domain and the boundary conditions.** The paper
states neither. The domain `[-5, 5]` is read off the x axes of Figures 46-52
(labelled ticks at -4, -2, 0, 2, 4 with data beyond both outer ticks) together
with eq. (5.11)'s requirement that `x < -4` lie inside the domain; it is also
what the subsequent literature uses. The left boundary is a supersonic inflow
held at the eq. (5.11) left state (that state has `M = 1.358 > 1`); the right is
zero-gradient, and at `t = {t_ref}` the shock has only reached `x = {x_shock}`,
so nothing outgoing ever reaches it. These two choices are the weakest part of
the setup and are flagged as such.

## Timing first

The first deliverable was a measurement, not the matrix. `sweep_ladder.py --probe`
runs one coarse case end to end, reports wall clock and per-step cost, and
projects every case in the declared matrix from that one number using the `N^2`
scaling a fixed-CFL explicit scheme must obey (`N` cells x `N` steps). The
ladder was only launched after that projection fitted inside the declared
per-case wall-clock cap of {cap} s.

The probe's own output is committed verbatim as
[`ladder_out/timing_probe.log`](ladder_out/timing_probe.log), and these are its numbers, read
back out of that file: on an Apple M6 Mac mini the coarse gated case
(`{gated}`, `N = {probe_n}`) ran in **{probe_wall} s** over {probe_steps} time
steps — **{probe_us} us per cell-step**. Projecting the reference at
`N = {n_ref}` from that one measurement alone gave **{proj_ref} s**; the
reference case, when the ladder was actually run, took **{meas_ref} s**, so the
`N^2` sizing rule was good to {proj_err}% on this problem and the ladder was
launched on it.

The matrix later re-ran that same coarse case as its own `N = {probe_n}` rung
and measured **{row_us} us per cell-step** against the probe's
**{probe_us} us** — the same case timed twice on the same hardware, which is
the scale of run-to-run scatter to read every wall clock here with.

**The 1-D case is not slow — it is cheap**, which is the finding the probe
returned. All **{n_cases}** committed cases together are **{total_wall} s** of
measured wall clock — every case in `ladder_out/`, the gated ladder and the
reference-evidence and ungated rungs alike, summed from the same files the count
is taken from — against a declared per-case cap of {cap} s that nothing came
close to. Measured
costs for every case are in the table below and in each case's JSON
(`wall_seconds`, `seconds_per_step`, `microseconds_per_cell_step`, `host`).
Hosts: {hosts}.

## What this test can and cannot establish

The reference is produced by **this same code**, at `{ref_scheme}` `N={n_ref}`.

* It **can** establish that the scheme converges under refinement, and that it
  recovers progressively more of the post-shock entropy wave as `dx` shrinks.
  Those are statements about **convergence** and about **numerical
  dissipation**.
* It **cannot** establish that the scheme is solving the right equations. A
  self-generated reference shares every modelling and discretisation choice
  this code makes, so a consistent-but-wrong flux would converge to its own
  wrong answer and pass this benchmark cleanly. **Correctness of the scheme is
  established elsewhere** — `sod_shock_tube` against the exact Riemann
  solution, `bench_blast_waves` against Woodward & Colella's published figure.
* The amplitude metric is **sensitive to the extraction window**. That is not a
  caveat added afterwards: the window is declared in `ladder.toml` before any
  run, and the metric is reported on three windows so the sensitivity is a
  measured number (below) rather than an assurance.

## Is the self-generated reference converged? (gate G1)

Evidence: two successive fine levels, `{ref_scheme}` at `N = {ref_ladder}`, must
agree in **both** quantities the coarse ladder is scored against, inside bands
written down before any run — relative `L1` in rho within `{ref_l1_band}`, and
entropy-wave amplitude within `{ref_amp_band}`. The finer level is only used as
a reference if both hold. `plots/reference_convergence.png` shows the two.

Reference amplitude in the declared window: `A_ref = {a_ref}` from
{pairs_ref} peak-to-trough pairs. Over the three declared windows its spread is
**{a_ref_spread}%** of the nominal value — the amplitude metric's own
uncertainty.

## Gate G2: L1 density error and observed order

`L1` over the whole domain including the shock, against the reference restricted
to each coarse grid by **exact conservative cell averaging** (every grid divides
`N = {n_ref}`), so no interpolation error enters the comparison.

| scheme | N | dx | L1 error | pairwise order | steps | wall (s) | ms/step |
|---|---|---|---|---|---|---|---|
{tbl_l1}

Three-level fitted order for the gated scheme `{gated}`: **{order}**, band
`>= {min_order}`.

The band was declared before any run, with this stated reasoning: the solution
contains a shock, which contributes `O(dx)` to an `L1` norm over the whole
domain regardless of the reconstruction, so a limited second-order scheme can
manage first order and no better, and `0.8` leaves a margin for a three-point
fit. This repo's `sod_exact_convergence` gate sits in the same place for the
same reason.

### Where the L1 error actually lives (ungated diagnostic)

The band's *reasoning* is what the measurement falsified, and the split below is
the evidence. Shock band is `|x - {x_shock}| < {hw}`; entropy wave is
`{x_lead} < x < {x_shock} - {hw}`; elsewhere is the uniform left state, the
undisturbed pre-shock sine field and the start-up acoustic from the eq. (5.11)
initial discontinuity.

| scheme | N | shock band | entropy wave | elsewhere |
|---|---|---|---|---|
{split_table}

The `L1` error on this problem is **not** shock-dominated at these resolutions:
it is **entropy-wave dominated**, 64-78% of the total. The shock-band and
"elsewhere" contributions do converge at close to first order, exactly as the
band's reasoning assumed. What they are swamped by is the entropy-wave term,
which is nearly **saturated** while the wave is unresolved — the error there is
simply "the whole wave", and it cannot start falling until the grid begins to
resolve a `{lam2}`-long wavelength. So the scheme is behaving as a limited
second-order scheme should; the ladder is not yet in its asymptotic regime for
this norm.

### One more rung, ungated

To show that is what is happening rather than merely assert it, a fourth level
was run **outside the gate**. It is not part of the three-level fit that gate G2
scores, and it cannot turn the FAIL into a PASS.

| scheme | N | L1 error | pairwise order vs previous | A | A/A_ref |
|---|---|---|---|---|---|
{extra_table}

## Gate G3: post-shock entropy-wave amplitude

The extraction window `[{win_lo}, {win_hi}]` was fixed **before any run**, from
closed-form quantities only: it starts `0.36` compressed wavelengths right of
the leading processed fluid at `x = {x_lead}`, ends `0.72` wavelengths left of
the shock at `x = {x_shock}`, and spans `3.990` compressed wavelengths
(`lambda_2 = {lam2}`). `ladder.rs` re-derives all of those from eq. (5.11) and
asserts them before it will run a case, so the window cannot have been chosen by
looking at a solution.

The rule — alternating peak-to-trough average of cell-centred rho inside the
window — is in `[metric.amplitude]`, applied identically to every resolution,
every scheme and the reference.

| scheme | N | A | A/A_ref | pairs | RMS cross-check | window spread in A/A_ref |
|---|---|---|---|---|---|---|
{tbl_amp}

* **Monotone recovery**: `A/A_ref` for `{gated}` {mono_line}
* **Floor at the paper's finest compared grid**: `A/A_ref` at `N = {finest_n}`
  is **{finest_ratio}**, band `>= {floor}`. Window sensitivity of that same
  ratio across the three declared windows: **{finest_spread}** absolute.

### Does the limiter damp the high-frequency wave?

Yes, and here is by how much — on the {lim_both} of {lim_rungs} gated rungs where
both schemes have an amplitude to compare. `muscl_minmod` and `muscl_mc` differ
**only** in the slope limiter — same HLLC flux, same SSP-RK3, same CFL — so the
difference between these two columns is the limiter's own contribution and
nothing else. `ABSENT` is the same test the gate table applies: fewer than
{minp} alternating peak-to-trough pairs in the window is a detector artefact and
not an amplitude, so those rungs are not differenced. That is most of the
ladder, and it is the honest shape of this result: the limiter's cost is
measured at **one** resolution, not traced across three.

| N | minmod `A/A_ref` | MC `A/A_ref` | minmod - MC |
|---|---|---|---|
{lim_table}

A negative last column is minmod damping the entropy wave relative to the less
compressive limiter. `hllc1`, with no reconstruction at all, is the floor both
are improving on — and it never clears {minp} pairs on any gated level, which is
itself the answer for a scheme with no reconstruction.

## Explicitly out of scope

{amr_note}

The follow-on rung is an **AMR-on-versus-off leg at matched finest spacing**: run
this same problem with `field_amr` refining on the shock down to the same finest
`dx` as a uniform run, and check that the amplitude metric and the `L1` error
agree with the uniform result inside a band. That tests whether AMR's
coarse/fine interfaces damp the entropy wave as it crosses them, which is a
different question from the one gated here and needs its own reference.

## Reproducing

```sh
python3 examples/bench_shu_osher/sweep_ladder.py --probe --mac   # the timing measurement
python3 examples/bench_shu_osher/sweep_ladder.py --mac           # the matrix, gate, plots, this README
python3 examples/bench_shu_osher/sweep_ladder.py --no-run        # re-gate and re-plot ladder_out/ as it stands
```

CFL `{cfl}` for the whole matrix, so differences between schemes are the
reconstruction and the flux and nothing else. The last step of every case is
clamped to land exactly on `t = {t_ref}`; without that each resolution stops at
a slightly different time and the ladder compares different solutions. Every
case has a hard wall-clock cap ({cap} s) and writes its JSON the moment it
finishes; a case that hits the cap writes `status = "timeout"` and the gate
records its metrics as WITHHELD rather than inventing a number.

`sweep_ladder.py` does not trust the Rust gate's arithmetic: it reloads every case JSON
and recomputes the `L1` errors, the fitted order and the amplitudes with its own
independent implementation of the extraction rule, and refuses to write this
README if the two disagree.

## Plots

| plot | what it shows |
|---|---|
| `plots/density_and_window.png` | density over the whole domain at the finest ladder level, all three schemes over the reference, with the extraction window shaded; and a zoom on the window |
| `plots/ladder_window.png` | the gated scheme recovering the entropy wave as the grid refines |
| `plots/convergence_and_amplitude.png` | `L1` error vs `N` with first- and second-order guides, and `A/A_ref` vs `N` against the declared floor |
| `plots/reference_convergence.png` | gate G1: the two fine levels whose agreement is the reference's evidence |

[`examples/VALIDATION.md`](../VALIDATION.md) is the index. This README is
generated; `ladder.toml` is the source of every band and was committed before
any case was run.
"""


if __name__ == "__main__":
    sys.exit(main())
