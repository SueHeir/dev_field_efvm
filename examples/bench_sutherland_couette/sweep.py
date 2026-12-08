#!/usr/bin/env python3
"""Sweep, gate, and plot harness for bench_sutherland_couette.

Pre-declared pass bands (declared BEFORE running the solver; never relaxed):
  Case 1 (suth_conduction, ny in {16, 32, 64, 128}, T0=300 K, T1=1200 K, Pr=0.72):
    - All 4 levels stop_reason == "complete"
    - |q_lo / q_ex - 1| <= 1e-2 (ny=16), <= 5e-4 (ny=128)
    - |q_hi - q_lo| / |q_ex| <= 1e-7 at ny=128
    - L2(T) / (T1 - T0) <= 5e-4 at ny=128
    - Fitted spatial convergence order of L2(T) >= 1.85 (theory: 2.00)

  Case 2 (suth_couette, ny in {16, 32, 64, 128}, T0=300 K, T1=900 K, U=1400 m/s, Pr=0.72):
    - All 4 levels stop_reason == "complete"
    - Heat-flux sign reversal: q_lo < 0 and q_hi > 0 at every level
    - |tau_lo / tau_ex - 1| <= 1e-3 at ny=128
    - |q_lo / q_lo_ex - 1| <= 1e-3 at ny=128
    - |q_hi / q_hi_ex - 1| <= 5e-3 at ny=128
    - Energy balance |(q_hi - q_lo) - tau*U| / (tau*U) <= 1e-6 at ny=128
    - Fitted spatial convergence order of L2(u) >= 1.85 and L2(T) >= 1.85

  Case 3 (suth_couette_white, ny=64, White Table 1-2 constants, Pr=0.71 via Res<TransportModel>):
    - stop_reason == "complete"
    - |tau_lo / tau_ex - 1| <= 2e-3 and |q_lo / q_lo_ex - 1| <= 2e-3

  Negative Control (const_couette_control, ny=64, mu=mu(T0)=const vs Sutherland exact):
    - stop_reason == "complete"
    - MUST diverge from Sutherland exact by > 40% in tau_w AND > 40% in q_lo.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BENCH_DIR = Path(__file__).resolve().parent
OUT_DIR = BENCH_DIR / "out"
PLOT_DIR = BENCH_DIR / "plots"
MAC_RUN = Path.home() / "projects/fleet/bin/mac-run"

CASES = [
    ("suth_conduction_ny16", "suth_conduction", 16, 120),
    ("suth_conduction_ny32", "suth_conduction", 32, 180),
    ("suth_conduction_ny64", "suth_conduction", 64, 600),
    ("suth_conduction_ny128", "suth_conduction", 128, 1800),
    ("suth_couette_ny16", "suth_couette", 16, 120),
    ("suth_couette_ny32", "suth_couette", 32, 180),
    ("suth_couette_ny64", "suth_couette", 64, 600),
    ("suth_couette_ny128", "suth_couette", 128, 1200),
    ("suth_couette_white_ny64", "suth_couette_white", 64, 600),
    ("const_couette_control_ny64", "const_couette_control", 64, 600),
]

BANDS = {
    "cond_q_ny16_max": 1.0e-2,
    "cond_q_ny128_max": 5.0e-4,
    "cond_bal_ny128_max": 1.0e-7,
    "cond_l2_t_ny128_max": 5.0e-4,
    "cond_order_t_min": 1.85,
    "couette_tau_ny128_max": 1.0e-3,
    "couette_q_lo_ny128_max": 1.0e-3,
    "couette_q_hi_ny128_max": 5.0e-3,
    "couette_bal_ny128_max": 1.0e-6,
    "couette_order_u_min": 1.85,
    "couette_order_t_min": 1.85,
    "white_tau_ny64_max": 2.0e-3,
    "white_q_lo_ny64_max": 2.0e-3,
    "neg_ctrl_tau_min": 0.40,
    "neg_ctrl_q_lo_min": 0.40,
}


def fit_order(nys: list[int], errs: list[float]) -> float:
    xs = [math.log(1.0 / n) for n in nys]
    ys = [math.log(max(e, 1e-30)) for e in errs]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den if den > 0 else 0.0


def cmd_plan() -> None:
    print("bench_sutherland_couette — 10-case matrix:")
    for tag, case, ny, cap in CASES:
        print(f"  {tag:28s} case={case:22s} ny={ny:3d} cap={cap}s")
    print("\nPre-declared pass bands:")
    for k, v in BANDS.items():
        print(f"  {k:28s}: {v}")


def cmd_build() -> None:
    procs = []
    for host in ("mini-1", "mini-2"):
        p = subprocess.Popen(
            [str(MAC_RUN), "--host", host, "--", "cargo", "build", "--release", "--example", "bench_sutherland_couette"],
            cwd=ROOT,
        )
        procs.append((host, p))
    rc_all = 0
    for host, p in procs:
        rc = p.wait()
        print(f"[build {host}] exit={rc}")
        if rc != 0:
            rc_all = rc
    if rc_all != 0:
        sys.exit(rc_all)


def cmd_run(local: bool = False) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    # Run in parallel waves (up to 4 concurrent jobs).
    pending = list(CASES)
    running: list[tuple[str, subprocess.Popen]] = []
    max_par = 4
    failed = []
    while pending or running:
        while pending and len(running) < max_par:
            tag, case, ny, cap = pending.pop(0)
            rel_out = f"examples/bench_sutherland_couette/out/{tag}.json"
            if local:
                cmd = [
                    str(ROOT / "target/release/examples/bench_sutherland_couette"),
                    "--case", case,
                    "--ny", str(ny),
                    "--max-secs", str(cap),
                    "--out", rel_out,
                ]
            else:
                cmd = [
                    str(MAC_RUN),
                    "--host", "auto",
                    "--pull", rel_out,
                    "--",
                    f"./target/release/examples/bench_sutherland_couette --case {case} --ny {ny} --max-secs {cap} --out {rel_out}",
                ]
            p = subprocess.Popen(cmd, cwd=ROOT)
            running.append((tag, p))
        still = []
        for tag, p in running:
            rc = p.poll()
            if rc is None:
                still.append((tag, p))
            else:
                print(f"[run {tag}] exit={rc}")
                if rc != 0:
                    failed.append((tag, rc))
        running = still
        if running:
            import time
            time.sleep(2.0)
    if failed:
        print(f"FAILED runs: {failed}")
        sys.exit(1)


def load_results() -> dict[str, dict]:
    out = {}
    for tag, _, _, _ in CASES:
        p = OUT_DIR / f"{tag}.json"
        if not p.exists():
            raise FileNotFoundError(f"Missing result file: {p}")
        out[tag] = json.loads(p.read_text())
    return out


def evaluate_gates(res: dict[str, dict]) -> tuple[list[dict], dict]:
    gates = []

    def add(name: str, ok: bool, measured: str, band: str) -> None:
        gates.append({"gate": name, "verdict": "PASS" if ok else "FAIL", "measured": measured, "band": band})

    # Case 1: suth_conduction
    c_nys = [16, 32, 64, 128]
    c_rows = [res[f"suth_conduction_ny{n}"] for n in c_nys]
    add(
        "G1_cond_complete",
        all(r["stop_reason"] == "complete" for r in c_rows),
        ",".join(r["stop_reason"] for r in c_rows),
        "all complete",
    )
    add(
        "G2_cond_q_ny16",
        c_rows[0]["q_lo_rel_err"] <= BANDS["cond_q_ny16_max"],
        f"{c_rows[0]['q_lo_rel_err']:.3e}",
        f"<= {BANDS['cond_q_ny16_max']:.1e}",
    )
    add(
        "G3_cond_q_ny128",
        c_rows[-1]["q_lo_rel_err"] <= BANDS["cond_q_ny128_max"],
        f"{c_rows[-1]['q_lo_rel_err']:.3e}",
        f"<= {BANDS['cond_q_ny128_max']:.1e}",
    )
    add(
        "G4_cond_flux_balance",
        c_rows[-1]["flux_balance_rel"] <= BANDS["cond_bal_ny128_max"],
        f"{c_rows[-1]['flux_balance_rel']:.3e}",
        f"<= {BANDS['cond_bal_ny128_max']:.1e}",
    )
    add(
        "G5_cond_l2_t_ny128",
        c_rows[-1]["l2_t_err"] <= BANDS["cond_l2_t_ny128_max"],
        f"{c_rows[-1]['l2_t_err']:.3e}",
        f"<= {BANDS['cond_l2_t_ny128_max']:.1e}",
    )
    cond_order_t = fit_order(c_nys, [r["l2_t_err"] for r in c_rows])
    add(
        "G6_cond_order_t",
        cond_order_t >= BANDS["cond_order_t_min"],
        f"{cond_order_t:.3f}",
        f">= {BANDS['cond_order_t_min']:.2f}",
    )

    # Case 2: suth_couette
    k_rows = [res[f"suth_couette_ny{n}"] for n in c_nys]
    add(
        "G7_couette_complete",
        all(r["stop_reason"] == "complete" for r in k_rows),
        ",".join(r["stop_reason"] for r in k_rows),
        "all complete",
    )
    add(
        "G8_couette_sign_reversal",
        all(r["q_lo"] < 0.0 and r["q_hi"] > 0.0 for r in k_rows),
        f"q_lo={k_rows[-1]['q_lo']:.1f}, q_hi={k_rows[-1]['q_hi']:.1f}",
        "q_lo < 0 and q_hi > 0 at all levels",
    )
    add(
        "G9_couette_tau_ny128",
        k_rows[-1]["tau_lo_rel_err"] <= BANDS["couette_tau_ny128_max"],
        f"{k_rows[-1]['tau_lo_rel_err']:.3e}",
        f"<= {BANDS['couette_tau_ny128_max']:.1e}",
    )
    add(
        "G10_couette_q_lo_ny128",
        k_rows[-1]["q_lo_rel_err"] <= BANDS["couette_q_lo_ny128_max"],
        f"{k_rows[-1]['q_lo_rel_err']:.3e}",
        f"<= {BANDS['couette_q_lo_ny128_max']:.1e}",
    )
    add(
        "G11_couette_q_hi_ny128",
        k_rows[-1]["q_hi_rel_err"] <= BANDS["couette_q_hi_ny128_max"],
        f"{k_rows[-1]['q_hi_rel_err']:.3e}",
        f"<= {BANDS['couette_q_hi_ny128_max']:.1e}",
    )
    add(
        "G12_couette_energy_balance",
        k_rows[-1]["energy_bal_rel"] <= BANDS["couette_bal_ny128_max"],
        f"{k_rows[-1]['energy_bal_rel']:.3e}",
        f"<= {BANDS['couette_bal_ny128_max']:.1e}",
    )
    couette_order_u = fit_order(c_nys, [r["l2_u_err"] for r in k_rows])
    couette_order_t = fit_order(c_nys, [r["l2_t_err"] for r in k_rows])
    add(
        "G13_couette_order_u",
        couette_order_u >= BANDS["couette_order_u_min"],
        f"{couette_order_u:.3f}",
        f">= {BANDS['couette_order_u_min']:.2f}",
    )
    add(
        "G14_couette_order_t",
        couette_order_t >= BANDS["couette_order_t_min"],
        f"{couette_order_t:.3f}",
        f">= {BANDS['couette_order_t_min']:.2f}",
    )

    # Case 3: White Sutherland constants via Res<TransportModel>
    w = res["suth_couette_white_ny64"]
    add(
        "G15_white_sutherland_override",
        w["stop_reason"] == "complete"
        and w["tau_lo_rel_err"] <= BANDS["white_tau_ny64_max"]
        and w["q_lo_rel_err"] <= BANDS["white_q_lo_ny64_max"],
        f"tau_err={w['tau_lo_rel_err']:.3e}, q_lo_err={w['q_lo_rel_err']:.3e}",
        f"<= {BANDS['white_tau_ny64_max']:.1e}",
    )

    # Negative control: constant mu(T0) must fail Sutherland reference by > 40%
    nc = res["const_couette_control_ny64"]
    add(
        "G16_negative_control_const_mu",
        nc["stop_reason"] == "complete"
        and nc["tau_lo_rel_err"] >= BANDS["neg_ctrl_tau_min"]
        and nc["q_lo_rel_err"] >= BANDS["neg_ctrl_q_lo_min"],
        f"tau_err={nc['tau_lo_rel_err']*100:.1f}%, q_lo_err={nc['q_lo_rel_err']*100:.1f}%",
        f">= {BANDS['neg_ctrl_tau_min']*100:.0f}% (rejects constant mu)",
    )

    summary = {
        "n_pass": sum(1 for g in gates if g["verdict"] == "PASS"),
        "n_fail": sum(1 for g in gates if g["verdict"] == "FAIL"),
        "n_total": len(gates),
        "cond_order_t": cond_order_t,
        "couette_order_u": couette_order_u,
        "couette_order_t": couette_order_t,
        "gates": gates,
    }
    return gates, summary


def cmd_gate() -> None:
    res = load_results()
    gates, summary = evaluate_gates(res)
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    for g in gates:
        print(f"  [{g['verdict']:4s}] {g['gate']:32s} measured={g['measured']:32s} band={g['band']}")
    print(f"\nOverall: {summary['n_pass']} PASS, {summary['n_fail']} FAIL of {summary['n_total']} gates")
    if summary["n_fail"] > 0:
        sys.exit(1)


def cmd_plot() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    res = load_results()
    gates, summary = evaluate_gates(res)
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    PLOT_DIR.mkdir(parents=True, exist_ok=True)

    c128 = res["suth_conduction_ny128"]
    k128 = res["suth_couette_ny128"]
    nc64 = res["const_couette_control_ny64"]
    nys = [16, 32, 64, 128]

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5), dpi=150)

    # Panel 1: Case 1 T(y) nonlinear Sutherland conduction vs linear constant-k
    ax = axes[0, 0]
    y_norm = [y / 1e-3 for y in c128["y"]]
    ax.plot(c128["T_exact"], y_norm, "k-", lw=2.0, label="Exact Sutherland $k(T)$")
    ax.plot(c128["T"][::4], y_norm[::4], "o", ms=4, color="#1f77b4", label="EFVM SoA ($N_y=128$)")
    ax.plot([300.0, 1200.0], [0.0, 1.0], "--", color="#888888", lw=1.2, label="Constant-$k$ linear")
    ax.set_xlabel("Temperature $T$ [K]")
    ax.set_ylabel("$y / H$")
    ax.set_title("Case 1: Variable-$k(T)$ Conduction ($T_1/T_0 = 4$)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # Panel 2: Case 2 u(y) curved Sutherland Couette vs constant-mu negative control
    ax = axes[0, 1]
    y_k = [y / 1e-3 for y in k128["y"]]
    y_nc = [y / 1e-3 for y in nc64["y"]]
    ax.plot(k128["u_exact"], y_k, "k-", lw=2.0, label="Exact Crocco-Busemann + Sutherland")
    ax.plot(k128["u"][::4], y_k[::4], "o", ms=4, color="#1f77b4", label="EFVM Sutherland ($N_y=128$)")
    ax.plot(nc64["u"], y_nc, "--", color="#d62728", lw=1.5, label="Negative control: const $\\mu(T_0)$")
    ax.set_xlabel("Velocity $u$ [m/s]")
    ax.set_ylabel("$y / H$")
    ax.set_title("Case 2: Heated Couette $u(y)$ ($U=1400$ m/s)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # Panel 3: Case 2 T(y) with viscous heating peak > T1 (heat-flux sign reversal)
    ax = axes[1, 0]
    ax.plot(k128["T_exact"], y_k, "k-", lw=2.0, label="Exact $T(y)$ ($\\mathrm{Br}_{\\mathrm{eff}}=2.34$)")
    ax.plot(k128["T"][::4], y_k[::4], "o", ms=4, color="#2ca02c", label="EFVM Sutherland ($N_y=128$)")
    ax.plot(nc64["T"], y_nc, "--", color="#d62728", lw=1.5, label="Negative control: const $\\mu(T_0)$")
    ax.axvline(900.0, color="#888888", ls=":", lw=1.0, label="$T_1 = 900$ K (wall)")
    ax.set_xlabel("Temperature $T$ [K]")
    ax.set_ylabel("$y / H$")
    ax.set_title("Case 2: Heated Couette $T(y)$ & Flux Sign Reversal")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # Panel 4: O(h^2) grid convergence ladder
    ax = axes[1, 1]
    hs = [1.0 / n for n in nys]
    c_t = [res[f"suth_conduction_ny{n}"]["l2_t_err"] for n in nys]
    k_u = [res[f"suth_couette_ny{n}"]["l2_u_err"] for n in nys]
    k_t = [res[f"suth_couette_ny{n}"]["l2_t_err"] for n in nys]
    ax.loglog(hs, c_t, "o-", label=f"Cond $L_2(T)$ (p={summary['cond_order_t']:.2f})")
    ax.loglog(hs, k_u, "s-", label=f"Couette $L_2(u)$ (p={summary['couette_order_u']:.2f})")
    ax.loglog(hs, k_t, "^-", label=f"Couette $L_2(T)$ (p={summary['couette_order_t']:.2f})")
    ref_h2 = [c_t[0] * (h / hs[0]) ** 2 for h in hs]
    ax.loglog(hs, ref_h2, "k--", lw=1.0, alpha=0.6, label="$O(h^2)$ reference")
    ax.set_xlabel("Normalized grid spacing $h / H = 1 / N_y$")
    ax.set_ylabel("Relative $L_2$ error")
    ax.set_title("Grid Convergence ($N_y \\in \\{16, 32, 64, 128\\}$)")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)

    fig.suptitle(
        f"bench_sutherland_couette — Variable-Property Sutherland Transport Verification ({summary['n_pass']}/{summary['n_total']} PASS)",
        fontsize=12,
        fontweight="bold",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out_png = PLOT_DIR / "sutherland_conduction_and_couette.png"
    fig.savefig(out_png)
    print(f"Wrote {out_png}")
    if summary["n_fail"] > 0:
        sys.exit(1)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--local", action="store_true", help="Run locally (for qsub fallback when mac-run exits 75)")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--plot", action="store_true")
    args = ap.parse_args()
    if args.plan:
        cmd_plan()
    if args.build:
        cmd_build()
    if args.run:
        cmd_run(local=args.local)
    if args.gate:
        cmd_gate()
    if args.plot:
        cmd_plot()


if __name__ == "__main__":
    main()
