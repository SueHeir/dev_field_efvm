#!/usr/bin/env python3
"""Plot and summarize validation results for bench_equilibrium_air (NASA RP-1181).

Usage:
    uv run --quiet --with matplotlib --with numpy python3 examples/bench_equilibrium_air/sweep.py
"""

from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "out"
PLOTS = ROOT / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)


def read_csv(path: Path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main():
    g2 = read_csv(OUT / "g2_normal_shock_mach_sweep.csv")
    tube_ref = read_csv(OUT / "g3_tube_eq_n1200.csv")
    tube_hllc = read_csv(OUT / "g3_tube_eq_n200_hllc.csv")
    tube_rus = read_csv(OUT / "g3_tube_eq_n200_rusanov.csv")
    tube_ausm = read_csv(OUT / "g3_tube_eq_n200_ausm.csv")
    tube_tp = read_csv(OUT / "g3_tube_tp_n200_hllc.csv")
    tube_cp = read_csv(OUT / "g3_tube_cp_n200_hllc.csv")
    thermo = read_csv(OUT / "g1_thermo_surface.csv")

    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.0), dpi=150)

    # Panel 1: Post-shock temperature T2 vs Mach 4..15 (EQ vs TP vs CP)
    ax = axes[0, 0]
    m = np.array([float(r["M1"]) for r in g2])
    t2_eq_ex = np.array([float(r["T2_eq_exact"]) for r in g2])
    t2_eq_cfd = np.array([float(r["T2_eq_cfd"]) for r in g2])
    t2_tp = np.array([float(r["T2_tp"]) for r in g2])
    t2_cp = np.array([float(r["T2_cp"]) for r in g2])
    ax.plot(m, t2_cp / 1000.0, "k--", lw=1.6, label="IdealGas (NACA 1135)")
    ax.plot(m, t2_tp / 1000.0, "b-.", lw=1.6, label="ThermallyPerfectGas (NASA-9)")
    ax.plot(m, t2_eq_ex / 1000.0, "r-", lw=2.0, label="EquilibriumAir exact (RP-1181)")
    ax.scatter(m, t2_eq_cfd / 1000.0, color="red", s=40, zorder=5, label="EFVM CFD (N=200 HLLC)")
    ax.set_xlabel("Upstream Mach number $M_1$")
    ax.set_ylabel("Post-shock temperature $T_2$ (kK)")
    ax.set_title("G2: Normal-shock $T_2$ ($p_1=1$ kPa, $T_1=300$ K)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")

    # Panel 2: Post-shock density ratio rho2/rho1 vs Mach 4..15
    ax = axes[0, 1]
    r_eq_ex = np.array([float(r["rho_ratio_eq_exact"]) for r in g2])
    r_eq_cfd = np.array([float(r["rho_ratio_eq_cfd"]) for r in g2])
    r_tp = np.array([float(r["rho_ratio_tp"]) for r in g2])
    r_cp = np.array([float(r["rho_ratio_cp"]) for r in g2])
    ax.plot(m, r_cp, "k--", lw=1.6, label="IdealGas ($\\gamma=1.4$, limit 6)")
    ax.plot(m, r_tp, "b-.", lw=1.6, label="ThermallyPerfectGas")
    ax.plot(m, r_eq_ex, "r-", lw=2.0, label="EquilibriumAir exact (RP-1181)")
    ax.scatter(m, r_eq_cfd, color="red", s=40, zorder=5, label="EFVM CFD (N=200 HLLC)")
    ax.set_xlabel("Upstream Mach number $M_1$")
    ax.set_ylabel("Density ratio $\\rho_2 / \\rho_1$")
    ax.set_title("G2: Normal-shock compression ratio ($M_1 = 4..15$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")

    # Panel 3: G3 high-temperature shock tube temperature profile
    ax = axes[1, 0]
    ax.plot([float(r["x"]) for r in tube_ref], [float(r["T"]) / 1000.0 for r in tube_ref],
            "k-", lw=1.8, label="EqAir N=1200 HLLC ref")
    ax.plot([float(r["x"]) for r in tube_hllc], [float(r["T"]) / 1000.0 for r in tube_hllc],
            "r--", lw=1.3, label="EqAir N=200 HLLC")
    ax.plot([float(r["x"]) for r in tube_ausm], [float(r["T"]) / 1000.0 for r in tube_ausm],
            "g:", lw=1.5, label="EqAir N=200 AUSM+-up")
    ax.plot([float(r["x"]) for r in tube_rus], [float(r["T"]) / 1000.0 for r in tube_rus],
            "m-.", lw=1.1, alpha=0.8, label="EqAir N=200 Rusanov")
    ax.plot([float(r["x"]) for r in tube_tp], [float(r["T"]) / 1000.0 for r in tube_tp],
            "b--", lw=1.2, alpha=0.75, label="ThermallyPerfect N=200")
    ax.plot([float(r["x"]) for r in tube_cp], [float(r["T"]) / 1000.0 for r in tube_cp],
            color="gray", ls=":", lw=1.3, label="IdealGas N=200")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("Temperature T (kK)")
    ax.set_title("G3: High-T shock tube (6000 K / 10 bar → 300 K / 1 bar)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper right")

    # Panel 4: G1 equilibrium compressibility Z_comp(T) across densities
    ax = axes[1, 1]
    ys_unique = sorted({round(float(r["Y"]), 3) for r in thermo})
    for yv in ys_unique:
        pts = [(float(r["T"]), float(r["Z_comp"])) for r in thermo if abs(float(r["Y"]) - yv) < 1e-3]
        pts.sort()
        ts = [p[0] / 1000.0 for p in pts if p[0] <= 20000.0]
        zs = [p[1] for p in pts if p[0] <= 20000.0]
        ax.plot(ts, zs, lw=1.5, label=f"$\\log_{{10}}(\\rho/\\rho_0) = {yv:+.1f}$")
    ax.axhline(1.0, color="k", ls=":", lw=0.8)
    ax.set_xlabel("Temperature T (kK)")
    ax.set_ylabel("Compressibility $Z = p / (\\rho R T)$")
    ax.set_title("G1: Equilibrium air dissociation & ionization (RP-1181)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper left")

    fig.suptitle("NASA RP-1181 Equilibrium Air Validation (bench_equilibrium_air)", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out_png = PLOTS / "validation.png"
    fig.savefig(out_png)
    print(f"Wrote {out_png}")


if __name__ == "__main__":
    main()
