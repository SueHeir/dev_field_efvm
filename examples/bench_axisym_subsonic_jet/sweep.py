#!/usr/bin/env python3
"""NASA TMR Axisymmetric Subsonic Jet (ASJ, jetsubsonic_val.html) r-z sweep,
verification gate, and plotting harness.

Runs `bench_axisym_subsonic_jet` directly in cylindrical (z, r) coordinates via
AxisymmetricMesh + AxisymViscousPlugin + SstPlugin across a 3-level grid ladder
(L1: 130x48, L2: 195x72, L3: 260x96) for both baseline SST-Vm (pope=false) and
Pope (1978) round-jet correction (pope=true), and gates against verbatim primary
NASA TMR reference files in `reference/`:
  - `ARN-jet-lines-expt.dat` (Bridges & Wernet 2010/2011 PIV)
  - `jetsubsonic_wind_sstv.dat` (NASA TMR WIND SST-Vm)
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
REF_DIR = HERE / "reference"
OUT_DIR = HERE / "out"
PLOT_DIR = HERE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

# Declared pass bands (committed before running the sweep; never relaxed).
BANDS = {
    "wind_uc15_abs_err": 0.08,
    "wind_uc20_abs_err": 0.08,
    "base_spreading_rate_min": 0.095,
    "base_spreading_rate_max": 0.145,
    "pope_max_chi_min": 0.01,
    "pope_min_beta2_ratio_max": 0.90,
    "pope_uc20_min": 0.34,
    "pope_uc20_max": 0.50,
    "grid_conv_l2_l3_max": 0.03,
    "self_sim_l2_max": 0.05,
    "radial_wind_l2_max": 0.08,
    "max_mut_ratio_cap": 1.0e5,
    "last_duc_cap": 5.0e-3,
}

CASES = [
    ("asj_base_L1", False, 1, 300, 30000),
    ("asj_pope_L1", True, 1, 300, 30000),
    ("asj_base_L2", False, 2, 1200, 35000),
    ("asj_pope_L2", True, 2, 1200, 35000),
    ("asj_base_L3", False, 3, 2700, 45000),
    ("asj_pope_L3", True, 3, 2700, 45000),
]


def parse_tecplot_zones(path: Path) -> dict[str, list[list[float]]]:
    zones: dict[str, list[list[float]]] = {}
    cur = None
    for line in path.read_text(encoding="latin1").splitlines():
        s = line.strip()
        if s.upper().startswith("ZONE"):
            # Extract T="..."
            if 'T="' in s:
                name = s.split('T="', 1)[1].split('"', 1)[0]
            else:
                name = s
            cur = name
            zones[cur] = []
        elif cur is not None and s and (s[0].isdigit() or s[0] in "+-."):
            parts = s.split()
            if len(parts) >= 6:
                try:
                    zones[cur].append([float(x) for x in parts[:6]])
                except ValueError:
                    pass
    return zones


def interp_1d(xs: list[float], ys: list[float], xq: float) -> float:
    if not xs:
        return float("nan")
    if xq <= xs[0]:
        return ys[0]
    if xq >= xs[-1]:
        return ys[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= xq <= xs[i + 1]:
            t = (xq - xs[i]) / max(xs[i + 1] - xs[i], 1e-30)
            return ys[i] + t * (ys[i + 1] - ys[i])
    return ys[-1]


def radial_self_sim_l2(
    r1: list[float], u1: list[float], r2: list[float], u2: list[float], u_amb_ratio: float = 0.02
) -> float:
    """L2 difference between two radial u/u_c profiles on normalized r/r_{1/2} in [0, 2]."""
    def normalize(rs: list[float], us: list[float]) -> tuple[list[float], list[float]]:
        uc = us[0]
        uhalf = u_amb_ratio + 0.5 * (uc - u_amb_ratio)
        rh = float("nan")
        for i in range(len(rs) - 1):
            if us[i] >= uhalf >= us[i + 1] and abs(us[i] - us[i + 1]) > 1e-12:
                t = (us[i] - uhalf) / (us[i] - us[i + 1])
                rh = rs[i] + t * (rs[i + 1] - rs[i])
                break
        if not math.isfinite(rh) or rh <= 0:
            return [], []
        return [r / rh for r in rs], [(u - u_amb_ratio) / max(uc - u_amb_ratio, 1e-12) for u in us]

    e1, f1 = normalize(r1, u1)
    e2, f2 = normalize(r2, u2)
    if not e1 or not e2:
        return float("nan")
    etas = [2.0 * k / 40.0 for k in range(41)]
    sq = sum((interp_1d(e1, f1, e) - interp_1d(e2, f2, e)) ** 2 for e in etas)
    return math.sqrt(sq / len(etas))


def run_build() -> None:
    cmd = [str(MAC_RUN), "--", "cargo build --release --example bench_axisym_subsonic_jet"]
    print("+", " ".join(cmd))
    subprocess.run(cmd, cwd=REPO, check=True)


def run_sweep(levels: list[int]) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    selected = [c for c in CASES if c[2] in levels]
    # Launch independent pairs concurrently across macos-arm64-a and macos-arm64-b.
    procs: list[tuple[str, subprocess.Popen]] = []
    for name, pope, lvl, max_secs, max_steps in selected:
        rel_out = f"examples/bench_axisym_subsonic_jet/out/{name}.json"
        pope_s = "true" if pope else "false"
        remote_cmd = (
            f"cargo run --release --example bench_axisym_subsonic_jet -- "
            f"--pope {pope_s} --level {lvl} --max-secs {max_secs} --max-steps {max_steps} "
            f"--out {rel_out}"
        )
        cmd = [str(MAC_RUN), "--host", "auto", "--pull", rel_out, "--", remote_cmd]
        print(f"[launch] {name}: {' '.join(cmd)}")
        procs.append((name, subprocess.Popen(cmd, cwd=REPO)))

    rc_any = 0
    for name, p in procs:
        rc = p.wait()
        print(f"[done] {name}: exit={rc}")
        if rc != 0:
            rc_any = rc
    if rc_any != 0:
        sys.exit(rc_any)


def evaluate_gates() -> dict:
    expt = parse_tecplot_zones(REF_DIR / "ARN-jet-lines-expt.dat")
    wind = parse_tecplot_zones(REF_DIR / "jetsubsonic_wind_sstv.dat")

    expt_cl = expt["y/Dj=0"]
    expt_x = [r[0] for r in expt_cl]
    expt_u = [r[2] for r in expt_cl]
    wind_cl = wind["y/Dj=0 (centerline)"]
    wind_x = [r[0] for r in wind_cl]
    wind_u = [r[2] for r in wind_cl]

    wind_15 = interp_1d(wind_x, wind_u, 15.0)
    wind_20 = interp_1d(wind_x, wind_u, 20.0)
    expt_15 = interp_1d(expt_x, expt_u, 15.0)
    expt_20 = interp_1d(expt_x, expt_u, 20.0)

    # WIND radial profile at x/D = 15 (positive y/Dj half).
    wind_st15 = sorted([r for r in wind["x/Dj=15"] if r[1] >= 0.0], key=lambda r: r[1])
    wind_r15 = [r[1] for r in wind_st15]
    wind_u15 = [r[2] for r in wind_st15]

    runs: dict[str, dict] = {}
    for name, _, _, _, _ in CASES:
        p = OUT_DIR / f"{name}.json"
        if p.exists():
            runs[name] = json.loads(p.read_text())

    gates: list[dict] = []

    def add_gate(gid: str, desc: str, ok: bool, value: float, band: str) -> None:
        gates.append({
            "id": gid,
            "description": desc,
            "status": "PASS" if ok else "FAIL",
            "value": value,
            "band": band,
        })

    if "asj_base_L3" in runs and "asj_pope_L3" in runs:
        b3 = runs["asj_base_L3"]
        p3 = runs["asj_pope_L3"]

        err_w15 = abs(b3["uc_over_uj_15d"] - wind_15)
        err_w20 = abs(b3["uc_over_uj_20d"] - wind_20)
        add_gate(
            "base_L3_wind_uc15",
            "Baseline SST-Vm L3 u_c(15D)/U_j vs NASA TMR WIND SST-Vm",
            err_w15 <= BANDS["wind_uc15_abs_err"],
            err_w15,
            f"<= {BANDS['wind_uc15_abs_err']}",
        )
        add_gate(
            "base_L3_wind_uc20",
            "Baseline SST-Vm L3 u_c(20D)/U_j vs NASA TMR WIND SST-Vm",
            err_w20 <= BANDS["wind_uc20_abs_err"],
            err_w20,
            f"<= {BANDS['wind_uc20_abs_err']}",
        )
        s_b3 = b3["spreading_rate_10_20d"]
        add_gate(
            "base_L3_overspread",
            "Baseline SST-Vm L3 exhibits classic round-jet over-spreading",
            BANDS["base_spreading_rate_min"] <= s_b3 <= BANDS["base_spreading_rate_max"]
            and b3["uc_over_uj_20d"] < expt_20,
            s_b3,
            f"[{BANDS['base_spreading_rate_min']}, {BANDS['base_spreading_rate_max']}] & uc20 < {expt_20:.4f}",
        )
        add_gate(
            "pope_L3_chi_active",
            "Cylindrical hoop-strain Pope chi > 0 in r-z shear layer",
            p3["max_chi_omega"] > BANDS["pope_max_chi_min"]
            and p3["min_beta2_ratio"] < BANDS["pope_min_beta2_ratio_max"],
            p3["max_chi_omega"],
            f"> {BANDS['pope_max_chi_min']} & min_beta2_ratio < {BANDS['pope_min_beta2_ratio_max']}",
        )
        add_gate(
            "pope_L3_uc20_band",
            "Pope (1978) L3 u_c(20D)/U_j within physical round-jet band",
            BANDS["pope_uc20_min"] <= p3["uc_over_uj_20d"] <= BANDS["pope_uc20_max"],
            p3["uc_over_uj_20d"],
            f"[{BANDS['pope_uc20_min']}, {BANDS['pope_uc20_max']}] (expt={expt_20:.4f})",
        )

        # Self-similarity x/D=15 vs x/D=20 and radial profile vs WIND at x/D=15.
        ss_b = radial_self_sim_l2(
            b3["stations"]["x15"]["r_over_d"],
            b3["stations"]["x15"]["u_over_uj"],
            b3["stations"]["x20"]["r_over_d"],
            b3["stations"]["x20"]["u_over_uj"],
        )
        ss_p = radial_self_sim_l2(
            p3["stations"]["x15"]["r_over_d"],
            p3["stations"]["x15"]["u_over_uj"],
            p3["stations"]["x20"]["r_over_d"],
            p3["stations"]["x20"]["u_over_uj"],
        )
        rad_wind = radial_self_sim_l2(
            b3["stations"]["x15"]["r_over_d"],
            b3["stations"]["x15"]["u_over_uj"],
            wind_r15,
            wind_u15,
        )
        add_gate(
            "base_L3_self_similar",
            "Baseline SST-Vm L3 radial self-similarity L2 (x/D=15 vs 20)",
            math.isfinite(ss_b) and ss_b <= BANDS["self_sim_l2_max"],
            ss_b,
            f"<= {BANDS['self_sim_l2_max']}",
        )
        add_gate(
            "pope_L3_self_similar",
            "Pope SST-Vm L3 radial self-similarity L2 (x/D=15 vs 20)",
            math.isfinite(ss_p) and ss_p <= BANDS["self_sim_l2_max"],
            ss_p,
            f"<= {BANDS['self_sim_l2_max']}",
        )
        add_gate(
            "base_L3_radial_vs_wind",
            "Baseline SST-Vm L3 normalized radial profile L2 vs NASA TMR WIND (x/D=15)",
            math.isfinite(rad_wind) and rad_wind <= BANDS["radial_wind_l2_max"],
            rad_wind,
            f"<= {BANDS['radial_wind_l2_max']}",
        )

    for lvl in (1, 2, 3):
        kb, kp = f"asj_base_L{lvl}", f"asj_pope_L{lvl}"
        if kb in runs and kp in runs:
            rb, rp = runs[kb], runs[kp]
            ok = (
                rp["spreading_rate_10_20d"] < rb["spreading_rate_10_20d"]
                and rp["uc_over_uj_15d"] > rb["uc_over_uj_15d"]
                and rp["uc_over_uj_20d"] > rb["uc_over_uj_20d"]
            )
            add_gate(
                f"pope_reduces_spreading_L{lvl}",
                f"L{lvl}: Pope (1978) reduces spreading rate S and raises u_c(15D,20D)",
                ok,
                rp["uc_over_uj_20d"] - rb["uc_over_uj_20d"],
                "S_pope < S_base & uc_pope > uc_base",
            )

    for tag in ("base", "pope"):
        k2, k3 = f"asj_{tag}_L2", f"asj_{tag}_L3"
        if k2 in runs and k3 in runs:
            d15 = abs(runs[k3]["uc_over_uj_15d"] - runs[k2]["uc_over_uj_15d"])
            d20 = abs(runs[k3]["uc_over_uj_20d"] - runs[k2]["uc_over_uj_20d"])
            dmax = max(d15, d20)
            add_gate(
                f"grid_conv_{tag}_L2_L3",
                f"{tag} grid convergence L2 -> L3 max |Delta u_c(15D,20D)|",
                dmax <= BANDS["grid_conv_l2_l3_max"],
                dmax,
                f"<= {BANDS['grid_conv_l2_l3_max']}",
            )

    # Boundedness across all completed runs.
    all_bounded = bool(runs) and all(
        0.0 < r["max_mut_ratio"] < BANDS["max_mut_ratio_cap"]
        and r["last_duc"] < BANDS["last_duc_cap"]
        and math.isfinite(r["uc_over_uj_20d"])
        for r in runs.values()
    )
    max_duc = max((r["last_duc"] for r in runs.values()), default=float("nan"))
    add_gate(
        "boundedness_and_convergence",
        "All r-z runs finite, bounded mu_t/mu, and converged centerline",
        all_bounded,
        max_duc,
        f"last_duc < {BANDS['last_duc_cap']} & mu_t/mu < {BANDS['max_mut_ratio_cap']:.0e}",
    )

    n_pass = sum(1 for g in gates if g["status"] == "PASS")
    n_fail = sum(1 for g in gates if g["status"] == "FAIL")
    summary = {
        "benchmark": "bench_axisym_subsonic_jet",
        "reference": {
            "wind_sstv_uc_15d": wind_15,
            "wind_sstv_uc_20d": wind_20,
            "expt_piv_uc_15d": expt_15,
            "expt_piv_uc_20d": expt_20,
        },
        "n_pass": n_pass,
        "n_fail": n_fail,
        "n_withheld": 0,
        "overall": "PASS" if n_fail == 0 and n_pass > 0 else "FAIL",
        "bands": BANDS,
        "gates": gates,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    for g in gates:
        print(f"[{g['status']}] {g['id']}: {g['value']:.5g}  (band: {g['band']})")
    print(f"\nOVERALL: {summary['overall']} ({n_pass} PASS, {n_fail} FAIL)")
    return summary


def make_plots() -> None:
    import matplotlib.pyplot as plt

    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    expt = parse_tecplot_zones(REF_DIR / "ARN-jet-lines-expt.dat")
    wind = parse_tecplot_zones(REF_DIR / "jetsubsonic_wind_sstv.dat")
    expt_cl = expt["y/Dj=0"]
    wind_cl = wind["y/Dj=0 (centerline)"]
    wind_st15 = sorted([r for r in wind["x/Dj=15"] if r[1] >= 0.0], key=lambda r: r[1])
    expt_st15 = sorted([r for r in expt["x/Dj=15"] if r[1] >= 0.0], key=lambda r: r[1])

    b3 = json.loads((OUT_DIR / "asj_base_L3.json").read_text())
    p3 = json.loads((OUT_DIR / "asj_pope_L3.json").read_text())
    b2 = json.loads((OUT_DIR / "asj_base_L2.json").read_text())
    p2 = json.loads((OUT_DIR / "asj_pope_L2.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    # Panel 1: Centerline velocity decay u_c / U_j vs x / D_j
    ax = axes[0]
    ax.plot([r[0] for r in expt_cl], [r[2] for r in expt_cl], "ko", ms=2.5, label="Bridges & Wernet PIV (Expt)")
    ax.plot([r[0] for r in wind_cl], [r[2] for r in wind_cl], "k--", lw=1.6, label="NASA TMR WIND SST-Vm")
    ax.plot(b2["x_over_d"], b2["uc_over_uj"], color="C0", ls=":", lw=1.3, label="r-z SST-Vm L2 (195x72)")
    ax.plot(b3["x_over_d"], b3["uc_over_uj"], color="C0", lw=2.0, label="r-z SST-Vm L3 (260x96)")
    ax.plot(p2["x_over_d"], p2["uc_over_uj"], color="C3", ls=":", lw=1.3, label="r-z SST-Vm + Pope L2")
    ax.plot(p3["x_over_d"], p3["uc_over_uj"], color="C3", lw=2.0, label="r-z SST-Vm + Pope L3")
    ax.set_xlim(0, 22)
    ax.set_ylim(0.2, 1.05)
    ax.set_xlabel(r"$x / D_j$")
    ax.set_ylabel(r"$u_c / U_j$")
    ax.set_title("Centerline Velocity Decay (ASJ, $M_j=0.51$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="lower left")

    # Panel 2: Jet half-width growth r_{1/2}/D_j vs x/D_j
    ax = axes[1]
    ax.plot(b3["x_over_d"], b3["r_half_over_d"], color="C0", lw=2.0,
            label=f"r-z SST-Vm L3 ($S={b3['spreading_rate_10_20d']:.3f}$)")
    ax.plot(p3["x_over_d"], p3["r_half_over_d"], color="C3", lw=2.0,
            label=f"r-z SST-Vm + Pope L3 ($S={p3['spreading_rate_10_20d']:.3f}$)")
    ax.set_xlim(0, 22)
    ax.set_ylim(0, 3.0)
    ax.set_xlabel(r"$x / D_j$")
    ax.set_ylabel(r"$r_{1/2} / D_j$")
    ax.set_title("Jet Half-Width Growth ($r$-$z$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5)

    # Panel 3: Self-similar radial profiles at x/D = 15 & 20 vs TMR WIND & PIV
    ax = axes[2]
    def norm_prof(rs: list[float], us: list[float]) -> tuple[list[float], list[float]]:
        uc = us[0]
        uh = 0.02 + 0.5 * (uc - 0.02)
        rh = 1.0
        for i in range(len(rs) - 1):
            if us[i] >= uh >= us[i + 1] and abs(us[i] - us[i + 1]) > 1e-12:
                rh = rs[i] + (us[i] - uh) / (us[i] - us[i + 1]) * (rs[i + 1] - rs[i])
                break
        return [r / rh for r in rs], [(u - 0.02) / max(uc - 0.02, 1e-12) for u in us]

    e_r, e_u = norm_prof([r[1] for r in expt_st15], [r[2] for r in expt_st15])
    w_r, w_u = norm_prof([r[1] for r in wind_st15], [r[2] for r in wind_st15])
    b15_r, b15_u = norm_prof(b3["stations"]["x15"]["r_over_d"], b3["stations"]["x15"]["u_over_uj"])
    b20_r, b20_u = norm_prof(b3["stations"]["x20"]["r_over_d"], b3["stations"]["x20"]["u_over_uj"])
    p15_r, p15_u = norm_prof(p3["stations"]["x15"]["r_over_d"], p3["stations"]["x15"]["u_over_uj"])

    ax.plot(e_r, e_u, "ko", ms=2.5, label="Bridges & Wernet PIV ($x/D=15$)")
    ax.plot(w_r, w_u, "k--", lw=1.6, label="NASA TMR WIND SST-Vm ($x/D=15$)")
    ax.plot(b15_r, b15_u, color="C0", lw=2.0, label="r-z SST-Vm L3 ($x/D=15$)")
    ax.plot(b20_r, b20_u, color="C0", ls=":", lw=1.6, label="r-z SST-Vm L3 ($x/D=20$)")
    ax.plot(p15_r, p15_u, color="C3", lw=1.8, label="r-z SST-Vm + Pope L3 ($x/D=15$)")
    ax.set_xlim(0, 2.5)
    ax.set_ylim(-0.02, 1.05)
    ax.set_xlabel(r"$r / r_{1/2}$")
    ax.set_ylabel(r"$(u - u_\infty) / (u_c - u_\infty)$")
    ax.set_title("Normalized Radial Velocity Profile")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper right")

    fig.tight_layout()
    out_png = PLOT_DIR / "asj_tmr_sst.png"
    fig.savefig(out_png, dpi=160)
    print(f"Saved {out_png}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--levels", default="1,2,3")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--plot", action="store_true")
    args = ap.parse_args()

    if args.plan:
        for name, pope, lvl, ms, mst in CASES:
            print(f"{name:14s} pope={str(pope):5s} L{lvl} max_secs={ms} max_steps={mst}")
        print("Bands:", json.dumps(BANDS, indent=2))
        return
    if args.build:
        run_build()
    if args.run:
        lvls = [int(x) for x in args.levels.split(",") if x.strip()]
        run_sweep(lvls)
    if args.gate:
        summary = evaluate_gates()
        if summary["overall"] != "PASS":
            sys.exit(1)
    if args.plot:
        make_plots()


if __name__ == "__main__":
    main()
