#!/usr/bin/env python3
"""Independent verification & plotting driver for bench_axisym_viscous_mms.

Reads `results/gate.json` and `results/ladder.csv` (or runs the Rust binary
first if `--run` is passed), independently re-fits every least-squares and
finest-pair convergence order from the raw L2 errors in `ladder.csv`, asserts
agreement with the Rust report to < 1e-6, and regenerates the committed plots
under `plots/`:
  1. `plots/mms_convergence.png`      -- 3-panel log-log convergence for the
                                         3 Sutherland MMS ladders (annulus
                                         uniform, annulus stretched, axis-regular)
  2. `plots/exact_cylindrical.png`    -- log-log convergence for Hagen-Poiseuille
                                         work, axial & Taylor Couette, and
                                         constant-k / Sutherland radial conduction
  3. `plots/order_summary.png`        -- bar chart of all 25 fitted orders vs
                                         declared [1.75, 2.25] pass band +
                                         neg-no-hoop negative control
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
PLOTS = HERE / "plots"


def fit_order(hs: list[float], errs: list[float]) -> float:
    x = np.log(np.asarray(hs, dtype=float))
    y = np.log(np.maximum(np.asarray(errs, dtype=float), 1e-300))
    mx, my = x.mean(), y.mean()
    return float(np.sum((x - mx) * (y - my)) / np.sum((x - mx) ** 2))


def pair_order(h0: float, e0: float, h1: float, e1: float) -> float:
    return math.log(e0 / e1) / math.log(h0 / h1)


def verify_against_csv(gate: dict, csv_path: Path) -> None:
    grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
    with csv_path.open() as fh:
        for row in csv.DictReader(fh):
            grouped[(row["case"], row["quantity"])].append(row)

    for g in gate["order_gates"]:
        key = (g["case"], g["quantity"])
        rows = grouped[key]
        assert len(rows) == len(g["levels"]), f"row count mismatch for {key}"
        hs = [float(r["h"]) for r in rows]
        errs = [float(r["l2_abs"]) for r in rows]
        py_fit = fit_order(hs, errs)
        py_pair = pair_order(hs[-2], errs[-2], hs[-1], errs[-1])
        assert abs(py_fit - g["fitted_order"]) < 1e-6, (
            f"fit mismatch for {key}: py={py_fit} vs rs={g['fitted_order']}"
        )
        assert abs(py_pair - g["finest_pair_order"]) < 1e-6, (
            f"pair mismatch for {key}: py={py_pair} vs rs={g['finest_pair_order']}"
        )


def plot_mms_convergence(gate: dict) -> None:
    cases = [
        ("mms-annulus-uniform-sutherland", "Annulus Uniform (Sutherland)"),
        ("mms-annulus-stretched-sutherland", "Annulus Stretched (Sutherland)"),
        ("mms-axis-regular-sutherland", "Axis-Regular r=0 (Sutherland)"),
    ]
    styles = {
        "div_tau_r": ("tab:blue", "o", "-"),
        "div_tau_z": ("tab:orange", "s", "-"),
        "div_tau_theta": ("tab:green", "^", "-"),
        "work": ("tab:red", "D", "--"),
        "conduction": ("tab:purple", "v", "-."),
        "energy": ("tab:brown", "x", ":"),
    }

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.6), sharey=True)
    for ax, (case_id, title) in zip(axes, cases):
        gates = [g for g in gate["order_gates"] if g["case"] == case_id]
        for g in gates:
            hs = [r["h"] for r in g["levels"]]
            rels = [r["l2_rel"] for r in g["levels"]]
            col, mk, ls = styles[g["quantity"]]
            ax.loglog(
                hs,
                rels,
                color=col,
                marker=mk,
                linestyle=ls,
                lw=1.6,
                ms=5.5,
                label=f"{g['quantity']} (p={g['fitted_order']:.2f})",
            )
        # O(h^2) reference slope
        h_ref = np.array([gates[0]["levels"][0]["h"], gates[0]["levels"][-1]["h"]])
        y0 = gates[0]["levels"][0]["l2_rel"] * 2.2
        ax.loglog(h_ref, y0 * (h_ref / h_ref[0]) ** 2, "k--", lw=1.0, alpha=0.6, label=r"$O(h^2)$")
        ax.set_title(title, fontsize=10.5)
        ax.set_xlabel("Grid spacing h")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7.8, loc="lower right")

    axes[0].set_ylabel("Cylindrical-volume-weighted relative $L_2$ error")
    fig.suptitle(
        f"Axisymmetric (r, z) Viscous + Conductive Operator: 4-Level MMS Ladder "
        f"({gate['host']}, {gate['arch']}-{gate['os']})",
        fontsize=11.5,
    )
    fig.tight_layout()
    fig.savefig(PLOTS / "mms_convergence.png", dpi=160)
    plt.close(fig)


def plot_exact_cylindrical(gate: dict) -> None:
    exact_cases = [
        ("hagen-poiseuille", "work", "Hagen-Poiseuille work", "tab:blue", "o"),
        ("cylindrical-couette-axial", "div_tau_z", "Axial Couette div(tau)_z", "tab:orange", "s"),
        ("cylindrical-couette-axial", "energy", "Axial Couette energy (visc. heat)", "tab:green", "^"),
        ("cylindrical-couette-taylor", "div_tau_theta", "Taylor-Couette div(tau)_theta", "tab:red", "D"),
        ("radial-conduction-const-k", "conduction", "Radial conduction (const k)", "tab:purple", "v"),
        ("radial-conduction-const-k", "heat_rate_Qprime", "Radial heat rate Q' (const k)", "tab:cyan", "P"),
        ("radial-conduction-sutherland", "conduction", "Radial conduction (Sutherland k)", "tab:brown", "X"),
    ]
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    h_min, h_max = 1e9, 0.0
    for cid, qty, label, col, mk in exact_cases:
        g = next(x for x in gate["order_gates"] if x["case"] == cid and x["quantity"] == qty)
        hs = [r["h"] for r in g["levels"]]
        rels = [r["l2_rel"] for r in g["levels"]]
        h_min, h_max = min(h_min, min(hs)), max(h_max, max(hs))
        ax.loglog(
            hs,
            rels,
            color=col,
            marker=mk,
            lw=1.7,
            ms=6.0,
            label=f"{label} (p={g['fitted_order']:.2f})",
        )
    h_ref = np.array([h_max, h_min])
    ax.loglog(h_ref, 4e-3 * (h_ref / h_ref[0]) ** 2, "k--", lw=1.1, alpha=0.65, label=r"$O(h^2)$")
    ax.set_xlabel("Radial grid spacing $\\Delta r$")
    ax.set_ylabel("Normalized $L_2$ equilibrium / flux error")
    ax.set_title(
        f"Exact Cylindrical Benchmarks ({gate['host']}, {gate['arch']}-{gate['os']})",
        fontsize=11,
    )
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8.3, loc="lower right")
    fig.tight_layout()
    fig.savefig(PLOTS / "exact_cylindrical.png", dpi=160)
    plt.close(fig)


def order_title(gate: dict) -> str:
    """The verdicts of `gate.json`, for the title of the summary figure."""
    gates = gate["order_gates"]
    failed = sum(1 for g in gates if not g["pass"])
    orders = (f"{failed} of {len(gates)} Order Gates FAIL" if failed
              else f"All {len(gates)} Order Gates PASS")
    caught = "Caught" if gate["negative_control"]["detected_failure"] else "NOT Caught"
    return (f"{orders} + Negative Control {caught} "
            f"({gate['gates_passed']}/{gate['gates_total']} gates, {gate['host']})")


def plot_order_summary(gate: dict) -> None:
    labels = [f"{g['case'].replace('mms-', '').replace('-sutherland', '')}\n{g['quantity']}" for g in gate["order_gates"]]
    orders = [g["fitted_order"] for g in gate["order_gates"]]
    colors = ["tab:green" if g["pass"] else "tab:red" for g in gate["order_gates"]]

    # Append negative control bar
    nc = gate["negative_control"]
    labels.append("NEG CONTROL\nno hoop_r")
    orders.append(nc["fitted_order"])
    colors.append("tab:red")

    fig, ax = plt.subplots(figsize=(13.5, 4.6))
    x = np.arange(len(labels))
    ax.axhspan(gate["bands"]["order_fit_lo"], gate["bands"]["order_fit_hi"], color="tab:green", alpha=0.14, label="Pass band [1.75, 2.25]")
    ax.axhline(2.0, color="k", ls="--", lw=1.0, alpha=0.7, label="Formal order 2")
    ax.bar(x, orders, color=colors, width=0.68, edgecolor="black", linewidth=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=60, ha="right", fontsize=7.2)
    ax.set_ylabel("Fitted spatial convergence order $p$")
    ax.set_ylim(-0.25, 2.45)
    ax.set_title(
        order_title(gate),
        fontsize=11,
    )
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(loc="lower left", fontsize=9)
    fig.tight_layout()
    fig.savefig(PLOTS / "order_summary.png", dpi=160)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true", help="Run bench_axisym_viscous_mms before plotting")
    args = ap.parse_args()

    if args.run:
        subprocess.run(
            ["cargo", "run", "--release", "--example", "bench_axisym_viscous_mms"],
            check=True,
        )

    gate_path = RESULTS / "gate.json"
    csv_path = RESULTS / "ladder.csv"
    gate = json.loads(gate_path.read_text())
    verify_against_csv(gate, csv_path)

    PLOTS.mkdir(parents=True, exist_ok=True)
    plot_mms_convergence(gate)
    plot_exact_cylindrical(gate)
    plot_order_summary(gate)

    print(
        f"sweep.py: verified {len(gate['order_gates'])} order gates against ladder.csv "
        f"and wrote 3 plots to {PLOTS.relative_to(HERE.parent.parent)}"
    )
    return 0 if gate["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
