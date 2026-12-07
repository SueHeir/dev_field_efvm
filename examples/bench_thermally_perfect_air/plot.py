#!/usr/bin/env python3
"""Generate validation plot for bench_thermally_perfect_air from out/ CSV & JSON."""

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "out"
PLOTS = ROOT / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)


def main() -> None:
    with open(OUT / "summary.json") as f:
        summary = json.load(f)

    x, t_tp, t_cp, t_ex, rho_tp, rho_ex = [], [], [], [], [], []
    with open(OUT / "shock_tube_400.csv") as f:
        for row in csv.DictReader(f):
            x.append(float(row["x"]))
            t_tp.append(float(row["t_tp"]))
            t_cp.append(float(row["t_cp"]))
            t_ex.append(float(row["t_ex"]))
            rho_tp.append(float(row["rho_tp"]))
            rho_ex.append(float(row["rho_ex"]))

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

    # Panel 1: High-T shock tube temperature profile
    ax = axes[0]
    ax.plot(x, t_ex, "k-", lw=2.0, label="Exact TP (NASA-9)")
    ax.plot(x, t_tp, "C0--", lw=1.6, label="EFVM TP (N=400)")
    ax.plot(x, t_cp, "C3:", lw=1.6, label="EFVM CP (γ=1.4)")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("Temperature T [K]")
    ax.set_title("G1: High-T Shock Tube (3000 K → 300 K)")
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(alpha=0.3)

    # Panel 2: M = 6 normal shock jump ratios
    ax = axes[1]
    g2 = summary["g2_normal_shock_m6"]
    labels = ["ρ₂/ρ₁ (TP)", "ρ₂/ρ₁ (CP)", "T₂/T₁ (TP)", "T₂/T₁ (CP)"]
    sim_vals = [g2["tp_rho_ratio"], g2["cp_rho_ratio"], g2["tp_t_ratio"], g2["cp_t_ratio"]]
    ex_vals = [g2["tp_rho_exact"], g2["cp_rho_exact"], g2["tp_t_exact"], g2["cp_t_exact"]]
    idx = np.arange(len(labels))
    w = 0.35
    ax.bar(idx - w / 2, ex_vals, w, label="Exact RH", color="0.35")
    ax.bar(idx + w / 2, sim_vals, w, label="EFVM (N=200)", color="C0")
    ax.set_xticks(idx)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylabel("Post-shock jump ratio")
    ax.set_title("G2: M = 6 Normal Shock Jump")
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(axis="y", alpha=0.3)

    # Panel 3: High-T viscous heating (Couette M=10 + Reflected-shock stagnation)
    ax = axes[2]
    g3 = summary["g3_heating"]
    cats = ["Couette T_max\n(TP/CP)", "Couette q_w\n(TP/CP)", "Stag T_stag\n(TP/CP)", "Stag q_w\n(TP/CP)"]
    ratios = [
        g3["couette_tp_tmax"] / g3["couette_cp_tmax"],
        g3["couette_tp_qw"] / g3["couette_cp_qw"],
        g3["stag_tp_t"] / g3["stag_cp_t"],
        g3["stag_tp_qw"] / g3["stag_cp_qw"],
    ]
    colors = ["C0", "C0", "C2", "C2"]
    ax.bar(cats, ratios, color=colors, width=0.55)
    ax.axhline(1.0, color="k", ls="--", lw=1.0, label="Calorically perfect = 1.0")
    ax.set_ylim(0.75, 1.15)
    ax.set_ylabel("Thermally-perfect / Calorically-perfect")
    ax.set_title("G3: High-T Isothermal-Wall Heating Trend")
    for i, r in enumerate(ratios):
        ax.text(i, r + 0.012, f"{r:.3f}", ha="center", va="bottom", fontsize=8.5)
    ax.grid(axis="y", alpha=0.3)

    fig.suptitle(
        f"Thermally Perfect Air (NASA/TP-2002-211556) Validation — host: {summary['host']}",
        fontsize=11,
        fontweight="bold",
    )
    fig.tight_layout()
    out_png = PLOTS / "validation.png"
    fig.savefig(out_png, dpi=160)
    print(f"Wrote {out_png}")


if __name__ == "__main__":
    main()
