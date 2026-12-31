#!/usr/bin/env python3
"""Mac-fleet sweep, gate evaluator, and plotter for `bench_noneq_5sp_0d_bath`.

Benchmarks N01 (0-D vibrational relaxation heat bath: Millikan-White 1963 +
Park 1993 high-T Landau-Teller) and N02 (0-D 5-species reacting air heat bath
at T0 = 4000, 6000, 10000 K: Park 1993 chemistry + NASA/TP-2002-211556 thermo +
independent Helmholtz/Gibbs free-energy minimization & Law of Mass Action).

All pass bands below are pre-declared and must never be relaxed.

Usage:
    python3 examples/bench_noneq_5sp_0d_bath/sweep.py --plan
    python3 examples/bench_noneq_5sp_0d_bath/sweep.py --build
    python3 examples/bench_noneq_5sp_0d_bath/sweep.py --run
    python3 examples/bench_noneq_5sp_0d_bath/sweep.py --gate
    uv run --with matplotlib python3 examples/bench_noneq_5sp_0d_bath/sweep.py --plot
"""

import argparse
import concurrent.futures
import json
import math
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import mac_host  # noqa: E402

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parent.parent
OUT_DIR = BENCH_DIR / "out"
PLOTS_DIR = BENCH_DIR / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

CASES = [
    # N01a: Isothermal Landau-Teller vs exact closed-form analytic solution
    "n01_iso_n2_ros2",
    "n01_iso_o2_ros2",
    "n01_iso_n2_pie",
    "n01_iso_n2_sdirk2",
    # N01b: Adiabatic coupled (T, Tv) heat bath (chemistry off)
    "n01_adiab_n2",
    "n01_adiab_o2",
    "n01_adiab_air",
    # N02: 5-species reacting air heat bath (T0 = 4000, 6000, 10000 K)
    "n02_air_4000k",
    "n02_air_6000k",
    "n02_air_10000k",
    # N02 cross-checks: SDIRK2 integrator & 16-cell SoA batch equivalence
    "n02_air_6000k_sdirk2",
    "n02_air_6000k_soa",
]

# Pre-declared pass bands (DIRT standard — NEVER relax)
BANDS = {
    "n01_iso_err_max": 1.0e-5,
    "n01_iso_order2_min": 1.90,
    "n01_iso_order1_min": 0.90,
    "n01_iso_order1_max": 1.15,
    "n01_adiab_energy_max": 1.0e-13,
    "n01_adiab_eq_temp_max": 1.0e-6,
    "n01_adiab_order_min": 1.85,
    "n02_mass_consv_max": 1.0e-13,
    "n02_elem_consv_max": 1.0e-13,
    "n02_energy_consv_max": 1.0e-12,
    "n02_thermal_eq_max": 1.0e-6,
    "n02_gibbs_t_rel_max": 1.0e-5,
    "n02_gibbs_dy_max": 1.0e-5,
    "n02_lma_res_max": 1.0e-5,
    "n02_dt_order_min": 1.80,
    "n02_sdirk2_diff_max": 1.0e-6,
    "n02_soa_diff_max": 1.0e-13,
}


def run_cmd(cmd, cwd=REPO_ROOT):
    proc = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True)
    return proc.returncode, proc.stdout, proc.stderr


def build_on_macs():
    print("[sweep] building release binary on macos-arm64-a and macos-arm64-b in parallel...")

    def _build(host):
        cmd = [
            str(MAC_RUN),
            "--host",
            mac_host(host),
            "--",
            "cargo build --release --example bench_noneq_5sp_0d_bath",
        ]
        rc, out, err = run_cmd(cmd)
        return host, rc, out, err

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        futs = [pool.submit(_build, h) for h in ("macos-arm64-a", "macos-arm64-b")]
        for fut in concurrent.futures.as_completed(futs):
            host, rc, out, err = fut.result()
            print(f"[sweep] build {host}: exit={rc}")
            if rc != 0:
                print(out)
                print(err, file=sys.stderr)
                sys.exit(rc)


def run_case_mac(case_id):
    rel_out = f"examples/bench_noneq_5sp_0d_bath/out/{case_id}.json"
    cmd = [
        str(MAC_RUN),
        "--host",
        "auto",
        "--pull",
        rel_out,
        "--",
        f"cargo run --release --example bench_noneq_5sp_0d_bath -- --case {case_id} --out {rel_out}",
    ]
    rc, out, err = run_cmd(cmd)
    return case_id, rc, out, err


def run_sweep():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"[sweep] launching {len(CASES)} independent cases across Mac minis (4 workers)...")
    failed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futs = {pool.submit(run_case_mac, cid): cid for cid in CASES}
        for fut in concurrent.futures.as_completed(futs):
            cid, rc, out, err = fut.result()
            if rc == 0:
                data = json.loads((OUT_DIR / f"{cid}.json").read_text())
                print(
                    f"  [OK] {cid:22s} host={data.get('host','?'):24s} wall={data.get('wall_s',0):.3f}s"
                )
            else:
                print(f"  [FAIL] {cid} exit={rc}", file=sys.stderr)
                print(err, file=sys.stderr)
                failed.append(cid)
    if failed:
        print(f"[sweep] FAILED cases: {failed}", file=sys.stderr)
        sys.exit(1)


def load_case(case_id):
    p = OUT_DIR / f"{case_id}.json"
    if not p.exists():
        raise FileNotFoundError(f"Missing case output: {p}")
    return json.loads(p.read_text())


def evaluate_gates():
    data = {cid: load_case(cid) for cid in CASES}
    gates = []

    def add_gate(gid, passed, measured, band):
        gates.append(
            {
                "id": gid,
                "verdict": "PASS" if passed else "FAIL",
                "measured": measured,
                "band": band,
            }
        )

    # --- N01a: Isothermal Landau-Teller vs exact analytic ---
    c = data["n01_iso_n2_ros2"]
    err = max(c["ev_err_n256"], c["tv_err_n256"])
    add_gate(
        "G01_n01_iso_n2_err_n256",
        err <= BANDS["n01_iso_err_max"],
        f"ev={c['ev_err_n256']:.3e}, tv={c['tv_err_n256']:.3e}",
        f"<= {BANDS['n01_iso_err_max']:.1e}",
    )

    c = data["n01_iso_o2_ros2"]
    err = max(c["ev_err_n256"], c["tv_err_n256"])
    add_gate(
        "G02_n01_iso_o2_err_n256",
        err <= BANDS["n01_iso_err_max"],
        f"ev={c['ev_err_n256']:.3e}, tv={c['tv_err_n256']:.3e}",
        f"<= {BANDS['n01_iso_err_max']:.1e}",
    )

    c = data["n01_iso_n2_ros2"]
    add_gate(
        "G03_n01_iso_n2_order_ros2",
        min(c["order_ev"], c["order_tv"]) >= BANDS["n01_iso_order2_min"],
        f"p_ev={c['order_ev']:.3f}, p_tv={c['order_tv']:.3f}",
        f">= {BANDS['n01_iso_order2_min']:.2f}",
    )

    c = data["n01_iso_o2_ros2"]
    add_gate(
        "G04_n01_iso_o2_order_ros2",
        min(c["order_ev"], c["order_tv"]) >= BANDS["n01_iso_order2_min"],
        f"p_ev={c['order_ev']:.3f}, p_tv={c['order_tv']:.3f}",
        f">= {BANDS['n01_iso_order2_min']:.2f}",
    )

    c = data["n01_iso_n2_pie"]
    add_gate(
        "G05_n01_iso_n2_order_pie",
        BANDS["n01_iso_order1_min"] <= c["order_ev"] <= BANDS["n01_iso_order1_max"],
        f"p_ev={c['order_ev']:.3f}, p_tv={c['order_tv']:.3f}",
        f"[{BANDS['n01_iso_order1_min']:.2f}, {BANDS['n01_iso_order1_max']:.2f}]",
    )

    c = data["n01_iso_n2_sdirk2"]
    add_gate(
        "G06_n01_iso_n2_order_sdirk2",
        min(c["order_ev"], c["order_tv"]) >= BANDS["n01_iso_order2_min"],
        f"p_ev={c['order_ev']:.3f}, p_tv={c['order_tv']:.3f}",
        f">= {BANDS['n01_iso_order2_min']:.2f}",
    )

    # --- N01b: Adiabatic coupled (T, Tv) heat bath ---
    adiab_cases = [data["n01_adiab_n2"], data["n01_adiab_o2"], data["n01_adiab_air"]]
    max_e_drift = max(x["max_energy_drift"] for x in adiab_cases)
    add_gate(
        "G07_n01_adiab_energy_consv",
        max_e_drift <= BANDS["n01_adiab_energy_max"],
        f"max_drift={max_e_drift:.3e}",
        f"<= {BANDS['n01_adiab_energy_max']:.1e}",
    )

    max_eq_err = max(max(x["t_eq_rel_err"], x["tv_eq_rel_err"]) for x in adiab_cases)
    add_gate(
        "G08_n01_adiab_eq_temp",
        max_eq_err <= BANDS["n01_adiab_eq_temp_max"],
        f"max_rel_err={max_eq_err:.3e}",
        f"<= {BANDS['n01_adiab_eq_temp_max']:.1e}",
    )

    min_adiab_order = min(min(x["order_t"], x["order_tv"]) for x in adiab_cases)
    add_gate(
        "G09_n01_adiab_dt_order",
        min_adiab_order >= BANDS["n01_adiab_order_min"],
        f"min_order={min_adiab_order:.3f}",
        f">= {BANDS['n01_adiab_order_min']:.2f}",
    )

    # --- N02: 5-species reacting air heat bath (4000, 6000, 10000 K) ---
    n02_cases = [data["n02_air_4000k"], data["n02_air_6000k"], data["n02_air_10000k"]]

    max_m = max(x["max_mass_drift"] for x in n02_cases)
    add_gate(
        "G10_n02_mass_consv",
        max_m <= BANDS["n02_mass_consv_max"],
        f"max_drift={max_m:.3e}",
        f"<= {BANDS['n02_mass_consv_max']:.1e}",
    )

    max_el = max(max(x["max_n_elem_drift"], x["max_o_elem_drift"]) for x in n02_cases)
    add_gate(
        "G11_n02_elem_consv",
        max_el <= BANDS["n02_elem_consv_max"],
        f"max_drift={max_el:.3e}",
        f"<= {BANDS['n02_elem_consv_max']:.1e}",
    )

    max_en = max(x["max_energy_drift"] for x in n02_cases)
    add_gate(
        "G12_n02_energy_consv",
        max_en <= BANDS["n02_energy_consv_max"],
        f"max_drift={max_en:.3e}",
        f"<= {BANDS['n02_energy_consv_max']:.1e}",
    )

    min_all = min(x["min_rho_s_all"] for x in n02_cases)
    min_fin = min(x["min_rho_s_final"] for x in n02_cases)
    add_gate(
        "G13_n02_positivity",
        (min_all >= 0.0) and (min_fin > 0.0),
        f"min_all={min_all:.3e}, min_final={min_fin:.3e}",
        "min_all >= 0 and min_final > 0",
    )

    max_teq = max(x["thermal_eq_rel"] for x in n02_cases)
    add_gate(
        "G14_n02_thermal_eq",
        max_teq <= BANDS["n02_thermal_eq_max"],
        f"max_|T-Tv|/T={max_teq:.3e}",
        f"<= {BANDS['n02_thermal_eq_max']:.1e}",
    )

    max_gt = max(x["gibbs_t_rel_err"] for x in n02_cases)
    max_gy = max(x["gibbs_max_dy"] for x in n02_cases)
    add_gate(
        "G15_n02_gibbs_eq",
        (max_gt <= BANDS["n02_gibbs_t_rel_max"]) and (max_gy <= BANDS["n02_gibbs_dy_max"]),
        f"max_dT/T={max_gt:.3e}, max_dY={max_gy:.3e}",
        f"dT/T <= {BANDS['n02_gibbs_t_rel_max']:.1e}, dY <= {BANDS['n02_gibbs_dy_max']:.1e}",
    )

    max_lma = max(x["max_lma_res"] for x in n02_cases)
    add_gate(
        "G16_n02_lma_residual",
        max_lma <= BANDS["n02_lma_res_max"],
        f"max_|Q/Kc-1|={max_lma:.3e}",
        f"<= {BANDS['n02_lma_res_max']:.1e}",
    )

    min_n02_ord = min(min(x["order_t"], x["order_state"]) for x in n02_cases)
    add_gate(
        "G17_n02_dt_convergence",
        min_n02_ord >= BANDS["n02_dt_order_min"],
        f"min_order={min_n02_ord:.3f} (4k:{n02_cases[0]['order_state']:.2f}, 6k:{n02_cases[1]['order_state']:.2f}, 10k:{n02_cases[2]['order_state']:.2f})",
        f">= {BANDS['n02_dt_order_min']:.2f}",
    )

    # Cross-check SDIRK2 & SoA
    c_ros = data["n02_air_6000k"]
    c_sd = data["n02_air_6000k_sdirk2"]
    sd_dt = abs(c_sd["t_final"] - c_ros["t_final"]) / c_ros["t_final"]
    sd_dy = max(abs(a - b) for a, b in zip(c_sd["y_final"], c_ros["y_final"]))
    c_soa = data["n02_air_6000k_soa"]
    soa_err = max(c_soa["max_t_rel_diff"], c_soa["max_tv_rel_diff"], c_soa["max_rho_rel_diff"])
    add_gate(
        "G18_n02_sdirk2_and_soa_crosscheck",
        (max(sd_dt, sd_dy) <= BANDS["n02_sdirk2_diff_max"]) and (soa_err <= BANDS["n02_soa_diff_max"]),
        f"sdirk2_dT={sd_dt:.3e}, sdirk2_dY={sd_dy:.3e}, soa_err={soa_err:.3e}",
        f"sdirk2 <= {BANDS['n02_sdirk2_diff_max']:.1e}, soa <= {BANDS['n02_soa_diff_max']:.1e}",
    )

    n_pass = sum(1 for g in gates if g["verdict"] == "PASS")
    n_fail = len(gates) - n_pass
    summary = {
        "benchmark": "bench_noneq_5sp_0d_bath",
        "overall": "PASS" if n_fail == 0 else "FAIL",
        "n_pass": n_pass,
        "n_fail": n_fail,
        "n_total": len(gates),
        "gates": gates,
    }
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print(f"\n=== GATE LEDGER: {n_pass} PASS, {n_fail} FAIL of {len(gates)} ===")
    for g in gates:
        print(f"  [{g['verdict']:4s}] {g['id']:34s} | {g['measured']:48s} | band: {g['band']}")

    if n_fail > 0:
        sys.exit(1)


def make_plots():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    data = {cid: load_case(cid) for cid in CASES}

    # --- Figure 1: N01 Vibrational Relaxation (Isothermal + Adiabatic + Convergence) ---
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), dpi=150)

    # Panel A: Isothermal Landau-Teller vs exact analytic
    ax = axes[0]
    for cid, label, color in [
        ("n01_iso_n2_ros2", "N2 (5000 K)", "#1f77b4"),
        ("n01_iso_o2_ros2", "O2 (5000 K)", "#d62728"),
    ]:
        h = data[cid]["history"]
        tau = data[cid]["tau_v"]
        t_norm = [row["t"] / tau for row in h]
        ax.plot(t_norm, [row["tv_exact"] for row in h], "-", color=color, lw=2.0, label=f"{label} exact")
        ax.plot(t_norm[::3], [row["tv_num"] for row in h[::3]], "o", color=color, ms=4.5, mfc="none", label=f"{label} ROS2")
    ax.set_xlabel(r"$t / \tau_v$")
    ax.set_ylabel(r"$T_v$ [K]")
    ax.set_title("N01a: Isothermal Landau–Teller vs Exact")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # Panel B: Adiabatic 79% N2 / 21% O2 (T, Tv) relaxation
    ax = axes[1]
    c_air = data["n01_adiab_air"]
    h = c_air["history"][1:]
    ts = [row["t"] * 1e6 for row in h]
    ax.semilogx(ts, [row["t_tr"] for row in h], "-", color="#1f77b4", lw=2.0, label=r"$T(t)$ (Air)")
    ax.semilogx(ts, [row["t_v"] for row in h], "--", color="#d62728", lw=2.0, label=r"$T_v(t)$ (Air)")
    ax.axhline(c_air["t_eq_exact"], color="k", ls=":", lw=1.2, label=rf"$T_{{\mathrm{{eq}}}} = {c_air['t_eq_exact']:.1f}$ K")
    ax.set_xlabel(r"Time [$\mu$s]")
    ax.set_ylabel("Temperature [K]")
    ax.set_title("N01b: Adiabatic 79% N2 / 21% O2 Relaxation")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    # Panel C: N01 Time-step convergence
    ax = axes[2]
    for cid, label, marker, color in [
        ("n01_iso_n2_ros2", f"N2 iso ROS2 (p={data['n01_iso_n2_ros2']['order_ev']:.2f})", "o", "#1f77b4"),
        ("n01_iso_o2_ros2", f"O2 iso ROS2 (p={data['n01_iso_o2_ros2']['order_ev']:.2f})", "s", "#d62728"),
        ("n01_iso_n2_sdirk2", f"N2 iso SDIRK2 (p={data['n01_iso_n2_sdirk2']['order_ev']:.2f})", "^", "#2ca02c"),
        ("n01_iso_n2_pie", f"N2 iso PIE (p={data['n01_iso_n2_pie']['order_ev']:.2f})", "d", "#ff7f0e"),
        ("n01_adiab_air", f"Air adiab ROS2 (p={data['n01_adiab_air']['order_tv']:.2f})", "v", "#9467bd"),
    ]:
        lad = data[cid]["ladder"]
        ns = [r["n_steps"] for r in lad]
        errs = [r.get("ev_rel_err", r.get("tv_rel_err")) for r in lad]
        ax.loglog(ns, errs, f"-{marker}", color=color, lw=1.6, ms=5, label=label)
    ax.set_xlabel("Time steps $N$")
    ax.set_ylabel("Relative error")
    ax.set_title("N01: Time-Step Convergence")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.5)

    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "n01_vibrational_relaxation.png")
    plt.close(fig)

    # --- Figure 2: N02 5-Species Reacting Air Heat Bath (4000, 6000, 10000 K) ---
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 8.5), dpi=150)
    sp_names = ["N2", "O2", "NO", "N", "O"]
    sp_colors = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e"]

    for col, (cid, t0_lbl) in enumerate([
        ("n02_air_4000k", "4,000 K"),
        ("n02_air_6000k", "6,000 K"),
        ("n02_air_10000k", "10,000 K"),
    ]):
        c = data[cid]
        h = c["history"][1:]
        ts = [row["t"] for row in h]

        # Top row: T(t), Tv(t) + Gibbs T_eq
        ax = axes[0, col]
        ax.semilogx(ts, [row["t_tr"] for row in h], "-", color="#1f77b4", lw=2.0, label=r"$T(t)$")
        ax.semilogx(ts, [row["t_v"] for row in h], "--", color="#d62728", lw=2.0, label=r"$T_v(t)$")
        ax.axhline(c["gibbs_t_eq"], color="k", ls=":", lw=1.4, label=rf"Gibbs $T_{{\mathrm{{eq}}}}={c['gibbs_t_eq']:.1f}$ K")
        ax.set_title(f"N02: $T_0 = {t0_lbl}$, $T_{{v,0}} = 300$ K")
        ax.set_ylabel("Temperature [K]" if col == 0 else "")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)

        # Bottom row: Species mass fractions Y_s(t) + Gibbs equilibrium markers
        ax = axes[1, col]
        for s_idx, (sp, col_s) in enumerate(zip(sp_names, sp_colors)):
            ys = [row["Y"][s_idx] for row in h]
            ax.semilogx(ts, ys, "-", color=col_s, lw=1.8, label=sp)
            ax.plot(ts[-1], c["gibbs_y_eq"][s_idx], "o", color=col_s, ms=6, mfc="white", mew=1.5)
        ax.set_xlabel("Time [s]")
        ax.set_ylabel("Mass fraction $Y_s$ (circles = Gibbs eq.)" if col == 0 else "")
        ax.set_ylim(-0.02, 0.85)
        ax.grid(True, which="both", alpha=0.3)
        if col == 0:
            ax.legend(fontsize=8, ncol=2)

    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "n02_reacting_air_5sp_bath.png")
    plt.close(fig)

    # --- Figure 3: N02 Time-Step Convergence ---
    fig, ax = plt.subplots(1, 1, figsize=(6.2, 4.4), dpi=150)
    for cid, lbl, m, col in [
        ("n02_air_4000k", f"T0=4000 K (p={data['n02_air_4000k']['order_state']:.2f})", "o", "#1f77b4"),
        ("n02_air_6000k", f"T0=6000 K (p={data['n02_air_6000k']['order_state']:.2f})", "s", "#2ca02c"),
        ("n02_air_10000k", f"T0=10000 K (p={data['n02_air_10000k']['order_state']:.2f})", "^", "#d62728"),
    ]:
        lad = data[cid]["ladder"]
        ax.loglog([r["n_steps"] for r in lad], [r["state_l2_err"] for r in lad], f"-{m}", color=col, lw=1.8, ms=6, label=lbl)
    # O(N^-2) guide line
    ax.loglog([64, 512], [2e-4, 2e-4 * (64 / 512) ** 2], "k--", lw=1.0, alpha=0.7, label=r"$O(\Delta t^2)$ slope")
    ax.set_xlabel("Fixed time steps $N$")
    ax.set_ylabel("State $L_2$ relative error vs fine ref ($N=4096$)")
    ax.set_title("N02: Stiff ROS2 Time-Step Convergence (5-Species Air)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "n02_timestep_convergence.png")
    plt.close(fig)

    print(f"[sweep] saved plots in {PLOTS_DIR}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--plot", action="store_true")
    args = ap.parse_args()

    if args.plan:
        print(f"Benchmark: bench_noneq_5sp_0d_bath ({len(CASES)} cases)")
        for cid in CASES:
            print(f"  - {cid}")
        print(f"Pre-declared bands: {json.dumps(BANDS, indent=2)}")
    if args.build:
        build_on_macs()
    if args.run:
        run_sweep()
    if args.gate:
        evaluate_gates()
    if args.plot:
        make_plots()


if __name__ == "__main__":
    main()
