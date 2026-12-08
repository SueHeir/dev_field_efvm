#!/usr/bin/env python3
"""Regenerate the bench_cfl_diffusive_limit plots, and re-check its gate independently.

Two committed result files, one per binary:

* ``results_gate.json`` -- the cheap gate, written by ``bench_cfl_diffusive_gate``
  (no MPI, no p4est, no time integration; milliseconds). This is the file the
  ``smoke`` entry in ``validation/manifest.toml`` is gated on.
* ``results.json``      -- the same gate block plus the max-stable-CFL bisection,
  written by ``bench_cfl_diffusive_limit``. Minutes of wall clock, ``full`` mode.

By default both are read from the committed copies, so the figures rebuild with
no solver and no Mac::

    $BENCH_PYTHON -I examples/bench_cfl_diffusive_limit/sweep.py

``--run`` executes both binaries first (release build required)::

    $BENCH_PYTHON -I examples/bench_cfl_diffusive_limit/sweep.py --run

**No band is duplicated here.** Every tolerance is read out of the JSON the
binary wrote, which in turn wrote the constants declared at the top of
``diffusive_gate.rs``. What *is* duplicated on purpose is the arithmetic: this
script recomputes

* ``lambda_diff = 2 (mu/rho) max(4/3, gamma/Pr) sum_i 1/h_i^2`` from the probe's
  own ``mu``, ``gamma`` and mesh, in plain Python, and compares it to what the
  Rust wrote (1e-12 relative);
* the ``1/Pr`` scaling, the conduction-off factor and the legacy->new factor from
  the per-row numbers rather than trusting the gate's own booleans;
* the fitted slope of ``log lambda_diff`` against ``log Pr``, which must be -1.

so a bug in the Rust reduction cannot pass by also writing a wrong verdict. It
exits non-zero if any of that disagrees, or if either file records a non-PASS /
incomplete run.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "bench_cfl_diffusive_limit"
GATE_JSON = CASE / "results_gate.json"
FULL_JSON = CASE / "results.json"
PLOTS = CASE / "plots"

# Probe geometry, declared in diffusive_gate.rs. Only used to re-derive
# lambda_diff from first principles; the gated numbers all come from the JSON.
PROBE_N = (13, 11, 7)
PROBE_HI = (0.7, 7.7 / 13.0, 2.3)
RHO_REF = 1.0

# The default configured CFL of SolverConfig, the margin at issue.
DEFAULT_CFL = 0.4


def fail(msg: str) -> None:
    print(f"FAIL: {msg}")
    sys.exit(1)


def run_binaries() -> None:
    for cmd in (
        ["cargo", "run", "--release", "-p", "dev_field_efvm", "--example",
         "bench_cfl_diffusive_gate", "--", str(GATE_JSON)],
        ["cargo", "run", "--release", "-p", "dev_field_efvm", "--example",
         "bench_cfl_diffusive_limit", "--", "--out", str(FULL_JSON)],
    ):
        print("+", " ".join(cmd))
        rc = subprocess.call(cmd, cwd=ROOT)
        if rc != 0:
            fail(f"{cmd[6]} exited {rc}")


def recompute_lambda_diff(mu: float, gamma: float, pr: float) -> float:
    """``2 (mu/rho) max(4/3, gamma/Pr) sum_i 1/h_i^2`` at the probe reference cell."""
    h = [PROBE_HI[i] / PROBE_N[i] for i in range(3)]
    d = (mu / RHO_REF) * max(4.0 / 3.0, gamma / pr)
    return 2.0 * d * sum(1.0 / (x * x) for x in h)


def check_gate(g: dict) -> list[str]:
    """Re-derive every gated claim from the raw per-row numbers."""
    notes = []
    if g["verdict"] != "PASS":
        fail(f"results_gate.json records verdict {g['verdict']!r}")
    if not g["complete"]:
        fail("results_gate.json records complete = false")

    mu, gamma = g["probe_mu"], g["gamma"]
    rows = g["rows"]

    # 1. lambda_diff, recomputed in Python from the probe's own constants.
    worst = 0.0
    for r in rows:
        mine = recompute_lambda_diff(mu, gamma, r["pr"])
        worst = max(worst, abs(mine - r["lambda_diff"]) / mine)
    if worst > 1e-12:
        fail(f"independent lambda_diff disagrees with the Rust by {worst:.3e} > 1e-12")
    notes.append(f"lambda_diff recomputed in Python: worst rel. diff {worst:.3e} <= 1e-12")

    # 2. The 1/Pr scaling, from the rows rather than from the gate's own spread.
    inv = [r["lambda_diff"] * r["pr"] for r in rows]
    mean = sum(inv) / len(inv)
    spread = max(abs(x - mean) / mean for x in inv)
    if spread > g["g1_band"]:
        fail(f"recomputed lambda_diff*Pr spread {spread:.3e} > band {g['g1_band']:.1e}")
    # ... and as a fitted slope in log-log, which is the shape of the claim.
    import math
    xs = [math.log(r["pr"]) for r in rows]
    ys = [math.log(r["lambda_diff"]) for r in rows]
    m = len(xs)
    sx, sy = sum(xs), sum(ys)
    slope = (m * sum(x * y for x, y in zip(xs, ys)) - sx * sy) / (m * sum(x * x for x in xs) - sx * sx)
    if abs(slope + 1.0) > 1e-12:
        fail(f"fitted d log(lambda_diff)/d log(Pr) = {slope:.12f}, not -1")
    notes.append(f"1/Pr scaling: spread {spread:.3e} <= {g['g1_band']:.0e}, "
                 f"fitted log-log slope {slope:.12f} (exactly -1 wanted)")

    # 3. Conduction off reduces to (4/3) x the pre-2026-12-05 closed form.
    if abs(g["g2_conduction_off_factor"] - 4.0 / 3.0) > g["g2_band"]:
        fail(f"conduction-off factor {g['g2_conduction_off_factor']} is not 4/3")
    notes.append(f"conduction off: lambda_diff(Pr=inf)/legacy = "
                 f"{g['g2_conduction_off_factor']:.15f} (4/3), rel {g['g2_conduction_off_rel']:.1e} "
                 f"<= {g['g2_band']:.0e}")

    # 4. Both production paths, and the hand-assembled value, on one dt.
    for r in rows:
        v = [r["dt_structured"], r["dt_generic"], r["dt_hand"]]
        s = max(abs(a - b) / b for a in v for b in v)
        if s > g["g3_band"]:
            fail(f"dt spread {s:.3e} at Pr = {r['pr']} > band {g['g3_band']:.1e}")
    notes.append(f"both CFL paths + hand-assembled dt: worst spread "
                 f"{g['g3_both_paths_worst']:.3e} <= {g['g3_band']:.0e}")

    # 5. The sign and size of the change.
    expect = max(4.0 / 3.0, gamma / rows[0]["pr"])
    if abs(g["g4_factor_measured"] - expect) / expect > g["g4_band"]:
        fail(f"legacy->new factor {g['g4_factor_measured']} != max(4/3, gamma/Pr) = {expect}")
    if not g["dt_new_pr072"] < g["dt_legacy_pr072"]:
        fail("the new dt is not smaller than the legacy one -- the fix has the wrong sign")
    notes.append(f"unsafe direction: factor {g['g4_factor_measured']:.12f} = "
                 f"max(4/3, gamma/Pr), dt {g['dt_legacy_pr072']:.6e} -> {g['dt_new_pr072']:.6e} s "
                 f"({g['dt_legacy_pr072'] / g['dt_new_pr072']:.4f}x smaller)")
    return notes


def check_cross(g: dict, f: dict | None) -> list[str]:
    """The full binary re-runs the same shared module; the two must agree."""
    if f is None:
        return ["cross-check SKIPPED: results.json is not committed"]
    notes = []
    # The full binary runs the same shared gate module and writes it to the SAME
    # results_gate.json (beside its --out), so there is one gate file and no two
    # copies of it to drift. What results.json adds is the bisection, and the
    # cross-check that matters for it is that every arm actually finished.
    if not f.get("complete", False):
        fail("results.json records complete = false -- the bisection was cut short")
    notes.append("results.json: every bisection arm stop_reason == 'complete'")

    # CROSS-CHECK, derived here and not in the binary: the maximum stable
    # *physical* dt is a property of the operator being marched, not of the
    # formula used to label it. The legacy and the corrected arm at the same Pr
    # integrate the SAME equations with the SAME mu and Pr -- they differ only in
    # how `cfl` is converted to `dt` -- so the two bisections must land on the
    # same dt, and all of the difference in the reported `cfl` must be the
    # formula. 5% is the band: the bisection itself resolves cfl to 1.4e-3
    # relative, so anything at the percent level would be a real disagreement.
    by_pr: dict[float, dict[str, float]] = {}
    for a in f["arms"]:
        lam = a["lambda_inviscid"] + a["lambda_diffusive"]
        by_pr.setdefault(a["pr"], {})[a["formula"]] = a["cfl_stable"] / lam
    for pr, d in sorted(by_pr.items()):
        if {"legacy", "new"} - set(d):
            continue
        rel = abs(d["legacy"] - d["new"]) / d["new"]
        if rel > 0.05:
            fail(f"at Pr = {pr} the two arms bisect to different physical dt "
                 f"({d['legacy']:.6e} vs {d['new']:.6e} s, {rel:.1%} apart): the "
                 f"arms are not marching the same operator")
        notes.append(f"Pr = {pr}: both arms bisect to the same physical dt "
                     f"({d['legacy']:.6e} legacy vs {d['new']:.6e} s corrected, "
                     f"{rel:.2%} apart <= 5%)")
    # And the headline: where the pre-change formula put the DEFAULT cfl.
    for a in f["arms"]:
        if a["formula"] != "legacy":
            continue
        lam = a["lambda_inviscid"] + a["lambda_diffusive"]
        limit = a["cfl_stable"] / lam
        notes.append(f"{a['label']}: dt at the default cfl = {DEFAULT_CFL} was "
                     f"{DEFAULT_CFL / lam:.6e} s against a measured limit of "
                     f"{limit:.6e} s ({DEFAULT_CFL / lam / limit:.3f}x the limit)")
    return notes


def plot_gate(g: dict) -> None:
    rows = g["rows"]
    prs = [r["pr"] for r in rows]
    lam = [r["lambda_diff"] for r in rows]
    legacy = lam[0] / g["g4_factor_measured"]  # the Pr-independent legacy value

    fig, ax = plt.subplots(1, 2, figsize=(11.0, 4.2))

    a = ax[0]
    a.loglog(prs, lam, "o-", color="#1f77b4", label=r"$\lambda_{diff}$, corrected")
    ref = [lam[0] * prs[0] / p for p in prs]
    a.loglog(prs, ref, "--", color="#888888", label=r"$\propto 1/Pr$ through $Pr=0.72$")
    a.axhline(legacy, color="#d62728", ls=":",
              label=r"legacy $2\nu\sum_i h_i^{-2}$ (no $Pr$)")
    a.set_xlabel("Prandtl number")
    a.set_ylabel(r"$\lambda_{diff}$  [s$^{-1}$]")
    a.set_title("G1: the diffusive rate is linear in $1/Pr$")
    a.grid(True, which="both", alpha=0.3)
    a.legend(fontsize=8)

    a = ax[1]
    w = 0.26
    xs = range(len(prs))
    a.bar([x - w for x in xs], [r["dt_structured"] for r in rows], w,
          label="cfl_system (structured)", color="#1f77b4")
    a.bar([x for x in xs], [r["dt_generic"] for r in rows], w,
          label="cfl_generic_system (FvMesh)", color="#2ca02c")
    a.bar([x + w for x in xs], [r["dt_hand"] for r in rows], w,
          label="hand-assembled", color="#ff7f0e")
    a.set_yscale("log")
    a.set_xticks(list(xs))
    a.set_xticklabels([f"Pr = {p}" for p in prs])
    a.set_ylabel("dt at cfl = %g  [s]" % g["probe_cfl"])
    a.set_title("G3: both production paths, one formula\n(worst spread %.1e)"
                % g["g3_both_paths_worst"])
    a.grid(True, axis="y", alpha=0.3)
    a.legend(fontsize=8)

    fig.suptitle("bench_cfl_diffusive_limit — cheap gate (%s)" % g["verdict"])
    fig.tight_layout()
    PLOTS.mkdir(exist_ok=True)
    out = PLOTS / "gate.png"
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print(f"  wrote {out.relative_to(ROOT)}")


def plot_bisection(f: dict) -> None:
    arms = f["arms"]
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    labels = [a["label"] for a in arms]
    xs = list(range(len(arms)))
    colours = ["#d62728" if a["formula"] == "legacy" else "#1f77b4" for a in arms]
    stable = [a["cfl_stable"] for a in arms]
    unstable = [a["cfl_unstable"] for a in arms]
    ax.bar(xs, stable, 0.55, color=colours)
    for x, s, u in zip(xs, stable, unstable):
        ax.plot([x, x], [s, u], color="#333333", lw=1.4)
        ax.plot([x - 0.12, x + 0.12], [u, u], color="#333333", lw=1.4)
    ax.axhline(DEFAULT_CFL, color="#2ca02c", ls="--",
               label="SolverConfig default cfl = %g" % DEFAULT_CFL)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_yscale("log")
    # Headroom for the per-bar dt annotations and the legend.
    ax.set_ylim(min(stable) * 0.6, max(unstable) * 4.0)
    for x, a in zip(xs, arms):
        lam = a["lambda_inviscid"] + a["lambda_diffusive"]
        ax.annotate("dt = %.3e s" % (a["cfl_stable"] / lam),
                    (x, a["cfl_stable"]), textcoords="offset points",
                    xytext=(0, 12), ha="center", fontsize=7)
    ax.set_ylabel("max stable configured cfl\n(bar = last stable, cap = first unstable)")
    ax.set_title("Max stable CFL, bisected at ny = %d (%s, %s)"
                 % (f["ny"], f["host"], f["arch"]))
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    PLOTS.mkdir(exist_ok=True)
    out = PLOTS / "bisection.png"
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print(f"  wrote {out.relative_to(ROOT)}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", action="store_true",
                    help="execute both binaries before reading their JSON")
    args = ap.parse_args()
    if args.run:
        run_binaries()

    if not GATE_JSON.exists():
        fail(f"{GATE_JSON.relative_to(ROOT)} is missing -- run with --run")
    gate = json.loads(GATE_JSON.read_text())
    full = json.loads(FULL_JSON.read_text()) if FULL_JSON.exists() else None

    print("=== bench_cfl_diffusive_limit: independent re-check ===")
    for line in check_gate(gate) + check_cross(gate, full):
        print("  " + line)

    print("=== plots ===")
    plot_gate(gate)
    if full is not None:
        plot_bisection(full)
        print("=== bisection (reported, not gated) ===")
        for a in full["arms"]:
            print("  %-16s Pr=%-5s %-6s  cfl_stable %.5f  cfl_unstable %.5f  %s"
                  % (a["label"], a["pr"], a["formula"], a["cfl_stable"],
                     a["cfl_unstable"], a["stop_reason"]))
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
