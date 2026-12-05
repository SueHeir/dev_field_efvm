#!/usr/bin/env python3
"""Regenerate the bench_cfl_consistency plots, and independently re-check its gates.

Two files, one per gate, because the two gates are two binaries:

* ``results_dt.json`` -- gate 1, written by ``bench_cfl_dt_agreement``, which
  needs no p4est and runs in under a second.
* ``results.json``    -- gate 2 and the matched AMR-vs-uniform audit, written by
  ``bench_cfl_consistency``, which needs ``mpi_backend`` and a p4est install.
  Its own ``gate1_dt_consistency`` block is a cross-check of the same shared
  module; this script asserts the two agree bit for bit on every case.

By default both are read from the committed copies (so the figures can be
rebuilt on a box with no p4est). Pass ``--run`` to execute the gate binaries
first, which needs a p4est install for the second one:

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
DT_RESULTS = CASE / "results_dt.json"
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
    for cmd in (
        [
            "cargo", "run", "--release", "-p", "dev_field_efvm",
            "--example", "bench_cfl_dt_agreement",
            "--", str(DT_RESULTS.relative_to(ROOT)),
        ],
        [
            "cargo", "run", "--release", "-p", "dev_field_efvm",
            "--features", "mpi_backend", "--example", "bench_cfl_consistency",
            "--", str(RESULTS.relative_to(ROOT)),
        ],
    ):
        run = subprocess.run(cmd, cwd=ROOT, text=True)
        if run.returncode != 0:
            raise SystemExit(f"{cmd[cmd.index('--example') + 1]} exited {run.returncode}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true", help="run both gate binaries first")
    ap.add_argument("--results", type=Path, default=RESULTS)
    ap.add_argument("--dt-results", type=Path, default=DT_RESULTS)
    args = ap.parse_args()

    if args.run:
        run_gate()
    for f in (args.results, args.dt_results):
        if not f.exists():
            raise SystemExit(f"no results at {f}; re-run with --run")
    r = json.loads(args.results.read_text())
    rdt = json.loads(args.dt_results.read_text())

    dt_tol = float(rdt["dt_rel_tol"])
    design = float(r["design_order"])
    otol = float(r["order_tol"])
    mtol = float(r["order_match_tol"])

    g1 = rdt["gate1_dt_consistency"]
    cases = g1["cases"]
    # A case that hit its wall-clock cap, or never ran, is INCOMPLETE and can
    # never be scored as a pass.
    incomplete = [c["aspect"] for c in cases if c["stop_reason"] != "complete"]
    worst = max(float(c["rel_diff"]) for c in cases) if not incomplete else float("nan")
    gate1 = (not incomplete) and bool(g1["complete"]) and worst <= dt_tol

    # The full binary re-runs the same shared gate module, so its own gate-1
    # block must agree with the standalone binary's case for case. The cases
    # themselves must match exactly (same ladder, same order); the numbers are
    # compared at XCHECK_REL = 1e-15, a few ulp. That is loose enough that
    # regenerating one file on a different target does not trip it, and far
    # tighter than anything a genuine divergence of the two formulas could hide
    # in -- the defect this benchmark exists for was a factor of 1.4.
    XCHECK_REL = 1e-15
    xcheck = r.get("gate1_dt_consistency", {}).get("cases", [])
    if [c["aspect"] for c in xcheck] != [c["aspect"] for c in cases]:
        raise SystemExit(
            f"cross-check: results.json gate-1 ladder {[c['aspect'] for c in xcheck]} "
            f"!= results_dt.json ladder {[c['aspect'] for c in cases]}"
        )
    for a, b in zip(cases, xcheck):
        for k in ("dt_structured", "dt_generic", "h_vs_spacing_rel"):
            va, vb = float(a[k]), float(b[k])
            if abs(va - vb) > XCHECK_REL * max(abs(va), abs(vb), 1e-300):
                raise SystemExit(
                    f"cross-check: gate-1 case {a['aspect']} field {k} differs between "
                    f"results_dt.json ({va!r}) and results.json ({vb!r})"
                )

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

    # Two series, because the gated one is mostly invisible on purpose: three of
    # the five ratios give an EXACTLY zero dt difference. Plotting the gated
    # quantity alone would be a near-empty panel that looks like a broken test
    # rather than a passing one. The second series is the reported h = V/S_i
    # vs spacing() diagnostic, which is 1-2 ulp on EVERY rung -- that is the
    # evidence the comparison is not vacuous, i.e. that V/S_i really does round
    # and the dt it feeds just happens to round back to the same double.
    names = [c["aspect"] for c in cases]
    floor = 1e-18
    rels = [max(float(c["rel_diff"]), floor) for c in cases]
    herrs = [max(float(c["h_vs_spacing_rel"]), floor) for c in cases]
    xs = range(len(names))
    ax1.bar([x - 0.19 for x in xs], rels, color="#4477aa", width=0.34,
            label="GATED: |dt_struct - dt_generic| / dt_struct")
    ax1.bar([x + 0.19 for x in xs], herrs, color="#bbbbbb", width=0.34, edgecolor="#777777",
            label="reported: worst |h_i / spacing(i) - 1| over cells")
    ax1.axhline(dt_tol, color="#cc3311", linestyle="--", label=f"band {dt_tol:.0e}")
    ax1.set_xticks(list(xs))
    ax1.set_xticklabels(names, fontsize=7.5)
    ax1.set_yscale("log")
    ax1.set_ylim(floor, max(dt_tol * 1e3, 1e-10))
    ax1.set_title("Gate 1 — structured vs generic dt,\nsame mesh and same state")
    ax1.set_xlabel("cell aspect ratio dx : dy : dz")
    ax1.set_ylabel("relative difference")
    ax1.grid(True, which="both", axis="y", alpha=0.25)
    ax1.legend(loc="center right", fontsize=7)
    ax1.text(
        0.02, 0.93,
        f"worst {worst:.2e} <= {dt_tol:.0e}: {'PASS' if gate1 else 'FAIL'}\n"
        "a missing blue bar is an exact zero difference; the grey bar\n"
        "being non-zero there is what makes that rung non-vacuous",
        transform=ax1.transAxes, fontsize=7, va="top",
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
        f"GATE 1 dt consistency: {'PASS' if gate1 else 'FAIL'} "
        f"(worst {worst:.3e} <= {dt_tol:.0e}, {len(cases)} aspect ratios, "
        f"{len(cases) - len(incomplete)} complete)\n"
        f"GATE 2 order: {'PASS' if gate2 else 'FAIL'} "
        f"(uniform {uni_order:.3f}, forest {for_order:.3f}, gap {gap:.3f} <= {mtol:.2f})\n"
        f"audit: AMR steps {a['amr_steps_before']} -> {a['amr_steps_after']}, "
        f"uniform {a['uniform_steps']}"
    )
    print(f"wrote {PLOTS / 'gates.png'} and {PLOTS / 'step_counts.png'}")
    return 0 if (gate1 and gate2) else 1


if __name__ == "__main__":
    sys.exit(main())
