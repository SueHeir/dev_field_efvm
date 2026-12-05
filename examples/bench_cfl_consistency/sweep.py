#!/usr/bin/env python3
"""Regenerate the bench_cfl_consistency plots, and independently re-check its gates.

By default this reads the committed ``results.json`` (so the figures can be
rebuilt on a box with no p4est). Pass ``--run`` to execute the gate binary first,
which needs ``--features mpi_backend`` and therefore a p4est install:

    P4EST_PREFIX=$HOME/.local/p4est-validation \
      python3 examples/bench_cfl_consistency/sweep.py --run

The bands are NOT duplicated here: they are read out of the JSON the binary
writes, which in turn writes the constants declared at the top of ``main.rs``.
What *is* duplicated on purpose is the arithmetic — the fitted orders and the
pass/fail decisions are recomputed from the raw L1 values, so a bug in the Rust
reduction cannot pass the gate by also writing a wrong verdict.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from math import log
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "bench_cfl_consistency"
RESULTS = CASE / "results.json"
PLOTS = CASE / "plots"


def fitted_order(ns: list[int], errs: list[float]) -> float:
    xs = [log(n) for n in ns]
    ys = [log(e) for e in errs]
    m = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    return -(m * sxy - sx * sy) / (m * sxx - sx * sx)


def run_gate() -> None:
    cmd = [
        "cargo", "run", "--release", "-p", "dev_field_efvm",
        "--features", "mpi_backend", "--example", "bench_cfl_consistency",
        "--", str(RESULTS.relative_to(ROOT)),
    ]
    run = subprocess.run(cmd, cwd=ROOT, text=True)
    if run.returncode != 0:
        raise SystemExit(f"gate binary exited {run.returncode}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true", help="run the gate binary first (needs p4est)")
    ap.add_argument("--results", type=Path, default=RESULTS)
    args = ap.parse_args()

    if args.run:
        run_gate()
    if not args.results.exists():
        raise SystemExit(f"no results at {args.results}; re-run with --run")
    r = json.loads(args.results.read_text())

    dt_tol = float(r["dt_rel_tol"])
    design = float(r["design_order"])
    otol = float(r["order_tol"])
    mtol = float(r["order_match_tol"])

    g1 = r["gate1_dt_consistency"]
    cases = g1["cases"]
    worst = max(float(c["rel_diff"]) for c in cases)
    gate1 = worst <= dt_tol

    g2 = r["gate2_order"]
    uni_n, uni_l1 = list(g2["uniform"]["n"]), [float(v) for v in g2["uniform"]["l1"]]
    for_n, for_l1 = list(g2["forest"]["base_n"]), [float(v) for v in g2["forest"]["l1"]]
    uni_order = fitted_order(uni_n, uni_l1)
    for_order = fitted_order(for_n, for_l1)
    gap = abs(uni_order - for_order)
    mono = all(b < a for a, b in zip(uni_l1, uni_l1[1:])) and all(
        b < a for a, b in zip(for_l1, for_l1[1:])
    )
    gate2 = (
        mono
        and design - otol <= uni_order <= design + otol
        and design - otol <= for_order <= design + otol
        and gap <= mtol
    )

    # The independent recomputation must agree with the binary's own verdict.
    if gate1 != bool(g1["pass"]) or gate2 != bool(g2["pass"]):
        raise SystemExit(
            "independent re-check disagrees with the binary: "
            f"gate1 {gate1} vs {g1['pass']}, gate2 {gate2} vs {g2['pass']}"
        )

    PLOTS.mkdir(exist_ok=True)

    # ── Figure 1: the two gates ─────────────────────────────────────────────
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.2), dpi=150)

    names = [c["aspect"] for c in cases]
    rels = [max(float(c["rel_diff"]), 1e-18) for c in cases]
    ax1.bar(names, rels, color="#4477aa", width=0.55, label="|dt_struct - dt_generic| / dt_struct")
    ax1.axhline(dt_tol, color="#cc3311", linestyle="--", label=f"band {dt_tol:.0e}")
    ax1.set_yscale("log")
    ax1.set_ylim(1e-18, max(dt_tol * 1e3, 1e-10))
    ax1.set_title("Gate 1 — structured vs generic dt,\nsame mesh and same state")
    ax1.set_xlabel("cell aspect ratio dx : dy : dz")
    ax1.set_ylabel("relative difference")
    ax1.grid(True, which="both", axis="y", alpha=0.25)
    ax1.legend(loc="upper right", fontsize=7.5)
    ax1.text(
        0.02, 0.06,
        f"worst {worst:.2e} <= {dt_tol:.0e}: {'PASS' if gate1 else 'FAIL'}\n"
        "(a missing bar is an exact zero difference)",
        transform=ax1.transAxes, fontsize=7.5,
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
    )

    ax2.loglog(uni_n, uni_l1, "o-", color="#4477aa", label=f"uniform (cfl_system), fit {uni_order:.3f}")
    ax2.loglog(for_n, for_l1, "s-", color="#ee7733", label=f"forest (cfl_generic_system), fit {for_order:.3f}")
    ref = [uni_l1[0] * (uni_n[0] / n) ** design for n in uni_n]
    lo = [uni_l1[0] * (uni_n[0] / n) ** (design - otol) for n in uni_n]
    hi = [uni_l1[0] * (uni_n[0] / n) ** (design + otol) for n in uni_n]
    ax2.loglog(uni_n, ref, "--", color="#66aa55", label=f"design O(N^-{design:g})")
    ax2.fill_between(uni_n, lo, hi, color="#66aa55", alpha=0.15,
                     label=f"accepted slope {design - otol:.2f}-{design + otol:.2f}")
    ax2.set_title("Gate 2 — Shu vortex order, both meshes,\nmatched CFL = %g" % float(r["vortex_cfl"]))
    ax2.set_xlabel("resolution N (forest: base N)")
    ax2.set_ylabel("L1 density error")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="lower left", fontsize=7.5, framealpha=0.9)
    ax2.text(
        0.97, 0.95,
        f"|fit gap| {gap:.3f} <= {mtol:.2f}: {'PASS' if gate2 else 'FAIL'}",
        transform=ax2.transAxes, fontsize=8, ha="right", va="top",
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
    )
    fig.tight_layout()
    fig.savefig(PLOTS / "gates.png")
    plt.close(fig)

    # ── Figure 2: the before/after audit (reported, not gated) ──────────────
    a = r["audit_matched_amr_vs_uniform"]
    fig, ax = plt.subplots(figsize=(5.6, 3.8), dpi=150)
    labels = ["AMR forest\n(before)", "AMR forest\n(after)", "uniform\n(unchanged)"]
    vals = [int(a["amr_steps_before"]), int(a["amr_steps_after"]), int(a["uniform_steps"])]
    colors = ["#cc6677", "#ee7733", "#4477aa"]
    bars = ax.bar(labels, vals, color=colors, width=0.6)
    ax.bar_label(bars, fmt="%d", fontsize=9)
    ax.axhline(vals[2], color="#4477aa", linestyle=":", linewidth=1)
    ax.set_ylim(0, max(vals) * 1.28)
    ax.set_ylabel("completed time steps to t = 1")
    ax.set_title("Matched AMR vs uniform step count\n(Shu vortex, same finest dx, same CFL)")
    ax.grid(True, axis="y", alpha=0.25)
    ax.text(
        0.02, 0.92,
        f"AMR/uniform ratio: before {float(a['ratio_before']):.3f}, "
        f"after {float(a['ratio_after']):.3f}",
        transform=ax.transAxes, va="top", fontsize=8,
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
    )
    fig.tight_layout()
    fig.savefig(PLOTS / "step_counts.png")
    plt.close(fig)

    print(
        f"GATE 1 dt consistency: {'PASS' if gate1 else 'FAIL'} (worst {worst:.3e} <= {dt_tol:.0e})\n"
        f"GATE 2 order: {'PASS' if gate2 else 'FAIL'} "
        f"(uniform {uni_order:.3f}, forest {for_order:.3f}, gap {gap:.3f} <= {mtol:.2f})\n"
        f"audit: AMR steps {a['amr_steps_before']} -> {a['amr_steps_after']}, "
        f"uniform {a['uniform_steps']}"
    )
    print(f"wrote {PLOTS / 'gates.png'} and {PLOTS / 'step_counts.png'}")
    return 0 if (gate1 and gate2) else 1


if __name__ == "__main__":
    sys.exit(main())
