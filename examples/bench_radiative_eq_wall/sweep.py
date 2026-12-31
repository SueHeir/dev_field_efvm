#!/usr/bin/env python3
"""`bench_radiative_eq_wall` sweep, gating, and plotting driver.

Stages:
    sweep.py --plan     # print the case matrix and pre-declared pass bands
    sweep.py --build    # cargo build --release --example bench_radiative_eq_wall on each Mac
    sweep.py --run      # run all cases in parallel across macos-arm64-a and macos-arm64-b
    sweep.py --gate     # gate committed JSONs (exit 0 iff all gated checks PASS)
    sweep.py --plot     # gate committed JSONs, generate plots, write summary

All pass bands below are declared BEFORE running the solver and must NEVER be
widened to make a failing case pass.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
JSON_DIR = HERE / "out" / "json"
LOG_DIR = HERE / "out" / "log"
PLOT_DIR = HERE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
BIN = "bench_radiative_eq_wall"

# ── Physical constants (independent Python verification reference) ───────────
GAMMA = 1.4
R_GAS = 287.058
PR = 0.71
SIGMA = 5.670374419e-8  # 2019 SI exact CODATA Stefan-Boltzmann [W/(m^2 K^4)]
H_CHANNEL = 1.0
T_HOT = 2000.0
MU_DEFAULT = 0.2

# ── Four-level mesh ladders & emissivity sweep ───────────────────────────────
LADDER_NY = [8, 16, 32, 64]
EMISSIVITY_SWEEP = [0.0, 0.05, 0.25, 0.85, 1.0]

# ── Pre-declared pass bands (FIXED before running; never relax) ──────────────
BAND_TW_REL = 1.0e-5          # |T_w / T_w_exact - 1|
BAND_Q_REL = 1.0e-5           # max |q_wall / q_exact - 1|
BAND_RAD_BAL = 1.0e-5         # |q_conv / (eps * sigma * (T_w^4 - T_amb^4)) - 1|
BAND_T_PROF = 1.0e-5          # max |T(y) - T_exact(y)| / T_hot
BAND_IBM_DIAG = 1.0e-10       # |q_ibm_staircase / q_solver - 1|
BAND_ADIABATIC_TW = 1.0e-6    # |T_w - T_hot| / T_hot when eps == 0
BAND_ADIABATIC_Q = 1.0e-3     # |q_lo| [W/m^2] when eps == 0


def exact_radiative_eq(t_hot: float, t_amb: float, mu: float, h_eff: float, eps: float) -> tuple[float, float]:
    """Independent Python analytic solution for (T_w^*, q^*)."""
    cp = GAMMA * R_GAS / (GAMMA - 1.0)
    kappa = mu * cp / PR
    if eps == 0.0 or abs(t_hot - t_amb) == 0.0:
        return t_hot, 0.0
    a = eps * SIGMA
    b = kappa / h_eff
    c = b * t_hot + a * (t_amb ** 4)
    lo = min(t_hot, t_amb)
    hi = max(t_hot, t_amb)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if a * (mid ** 4) + b * mid - c > 0.0:
            hi = mid
        else:
            lo = mid
    tw = 0.5 * (lo + hi)
    q = kappa * (t_hot - tw) / h_eff
    return tw, q


def cases() -> list[dict]:
    out: list[dict] = []
    # Case 1a: Body-fitted RadiativeEquilibriumWall 4-level ladder (eps=0.85, T_amb=0)
    for ny in LADDER_NY:
        out.append(dict(
            id=f"bc_ny{ny}",
            group="bc_ladder",
            case="bc",
            ny=ny,
            eps=0.85,
            t_amb=0.0,
            gated=True,
            cap=1200 if ny == 64 else 300,
            args=["--case", "bc", "--ny", str(ny), "--eps", "0.85", "--t-hot", str(T_HOT), "--t-amb", "0.0", "--mu", str(MU_DEFAULT)],
        ))
    # Case 1b: Face-aligned RadiativeEquilibriumGhostCellIbmPlugin 4-level ladder
    for ny in LADDER_NY:
        out.append(dict(
            id=f"ibm_ny{ny}",
            group="ibm_ladder",
            case="ibm",
            ny=ny,
            eps=0.85,
            t_amb=0.0,
            gated=True,
            cap=1200 if ny == 64 else 300,
            args=["--case", "ibm", "--ny", str(ny), "--eps", "0.85", "--t-hot", str(T_HOT), "--t-amb", "0.0", "--mu", str(MU_DEFAULT)],
        ))
    # Case 2: Emissivity regime sweep at ny=16 (body-fitted BC; eps=0.85 shared with bc_ny16)
    for eps in [0.0, 0.05, 0.25, 1.0]:
        tag = f"{int(round(eps * 100)):03d}"
        out.append(dict(
            id=f"bc_eps{tag}",
            group="eps_sweep_bc",
            case="bc",
            ny=16,
            eps=eps,
            t_amb=0.0,
            gated=True,
            cap=300,
            args=["--case", "bc", "--ny", "16", "--eps", f"{eps:.6g}", "--t-hot", str(T_HOT), "--t-amb", "0.0", "--mu", str(MU_DEFAULT)],
        ))
    # Case 2b: IBM adiabatic (eps=0) and blackbody (eps=1) limits at ny=16
    for eps in [0.0, 1.0]:
        tag = f"{int(round(eps * 100)):03d}"
        out.append(dict(
            id=f"ibm_eps{tag}",
            group="eps_sweep_ibm",
            case="ibm",
            ny=16,
            eps=eps,
            t_amb=0.0,
            gated=True,
            cap=300,
            args=["--case", "ibm", "--ny", "16", "--eps", f"{eps:.6g}", "--t-hot", str(T_HOT), "--t-amb", "0.0", "--mu", str(MU_DEFAULT)],
        ))
    # Case 2c: Finite ambient sink temperature (T_amb = 500 K, eps = 0.85) on both BC and IBM
    for arm in ["bc", "ibm"]:
        out.append(dict(
            id=f"{arm}_amb500",
            group="finite_amb",
            case=arm,
            ny=16,
            eps=0.85,
            t_amb=500.0,
            gated=True,
            cap=300,
            args=["--case", arm, "--ny", "16", "--eps", "0.85", "--t-hot", str(T_HOT), "--t-amb", "500.0", "--mu", str(MU_DEFAULT)],
        ))
    # Case 3 (diagnostic): Non-body-fitted offset IBM wall (y_w = 0.25 dy)
    for ny in LADDER_NY:
        out.append(dict(
            id=f"ibm_offset_ny{ny}",
            group="ibm_offset_diag",
            case="ibm_offset",
            ny=ny,
            eps=0.85,
            t_amb=0.0,
            gated=False,
            cap=1200 if ny == 64 else 300,
            args=["--case", "ibm_offset", "--ny", str(ny), "--eps", "0.85", "--t-hot", str(T_HOT), "--t-amb", "0.0", "--mu", str(MU_DEFAULT), "--offset-frac", "0.25"],
        ))
    return out


# ───────────────────────────── stage: --plan ──────────────────────────────────

def stage_plan() -> int:
    cs = cases()
    print(f"{len(cs)} cases ({sum(1 for c in cs if c['gated'])} gated, {sum(1 for c in cs if not c['gated'])} diagnostic). bin = {BIN}")
    print(f"{'id':22} {'group':16} {'gated':6} {'cap[s]':7} args")
    for c in cs:
        print(f"{c['id']:22} {c['group']:16} {str(c['gated']):6} {c['cap']:<7} {' '.join(c['args'])}")
    print("\nPre-declared pass bands:")
    print(f"  BAND_TW_REL       = {BAND_TW_REL:g}")
    print(f"  BAND_Q_REL        = {BAND_Q_REL:g}")
    print(f"  BAND_RAD_BAL      = {BAND_RAD_BAL:g}")
    print(f"  BAND_T_PROF       = {BAND_T_PROF:g}")
    print(f"  BAND_IBM_DIAG     = {BAND_IBM_DIAG:g}")
    print(f"  BAND_ADIABATIC_TW = {BAND_ADIABATIC_TW:g}")
    print(f"  BAND_ADIABATIC_Q  = {BAND_ADIABATIC_Q:g} W/m^2")
    return 0


# ───────────────────────────── stage: --build ─────────────────────────────────

def stage_build(hosts: list[str], local: bool = False) -> int:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    if local:
        log = LOG_DIR / "build_local.log"
        cmd = ["cargo", "build", "--release", "--example", BIN]
        with log.open("w") as f:
            p = subprocess.run(cmd, cwd=REPO, stdout=f, stderr=subprocess.STDOUT)
        print(f"[build local] exit={p.returncode} ({log.relative_to(REPO)})", flush=True)
        return p.returncode

    rcs: dict[str, int] = {}

    def build_one(h: str) -> None:
        log = LOG_DIR / f"build_{h}.log"
        cmd = [str(MAC_RUN), "--host", sweeplib.mac_host(h), "--", "cargo", "build", "--release", "--example", BIN]
        with log.open("w") as f:
            p = subprocess.run(cmd, cwd=REPO, stdout=f, stderr=subprocess.STDOUT)
        rcs[h] = p.returncode
        print(f"[build {h}] exit={p.returncode} ({log.relative_to(REPO)})", flush=True)

    threads = [threading.Thread(target=build_one, args=(h,)) for h in hosts]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    return 0 if all(rc == 0 for rc in rcs.values()) else 1


# ───────────────────────────── stage: --run ───────────────────────────────────

def stage_run(only: list[str] | None, max_parallel: int, local: bool = False) -> int:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    cs = cases()
    if only:
        cs = [c for c in cs if any(tok in c["id"] for tok in only)]
    if not cs:
        print("No cases matched filter.")
        return 1

    # Run largest meshes first so workers stay evenly loaded.
    cs.sort(key=lambda c: -c["ny"])

    sem = threading.Semaphore(max_parallel)
    results: dict[str, int] = {}

    def run_one(c: dict) -> None:
        with sem:
            cid = c["id"]
            rel_json = f"examples/bench_radiative_eq_wall/out/json/{cid}.json"
            log = LOG_DIR / f"{cid}.log"
            if local:
                cmd = [
                    str(REPO / "target" / "release" / "examples" / BIN),
                    *c["args"],
                    "--max-secs", str(c["cap"]),
                    "--out", rel_json,
                ]
            else:
                remote_cmd = (
                    f"./target/release/examples/{BIN} "
                    + " ".join(c["args"])
                    + f" --max-secs {c['cap']} --out {rel_json}"
                )
                cmd = [
                    str(MAC_RUN),
                    "--host", "auto",
                    "--pull", rel_json,
                    "--",
                    remote_cmd,
                ]
            t0 = time.monotonic()
            with log.open("w") as f:
                p = subprocess.run(cmd, cwd=REPO, stdout=f, stderr=subprocess.STDOUT)
            dt = time.monotonic() - t0
            results[cid] = p.returncode
            print(f"[run {cid}] exit={p.returncode} wall={dt:.1f}s", flush=True)

    threads = [threading.Thread(target=run_one, args=(c,)) for c in cs]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    bad = [cid for cid, rc in results.items() if rc != 0]
    if bad:
        print(f"FAILED runs: {bad}")
        return 1
    return 0


# ───────────────────────────── stage: --gate ──────────────────────────────────

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
import sweeplib


def load_json(cid: str) -> dict | None:
    return sweeplib.load_json(JSON_DIR / f"{cid}.json")


def evaluate_gates() -> tuple[list[dict], dict]:
    gates: list[dict] = []
    summary: dict = {"cases": {}}

    def add(gid: str, desc: str, measured: str, band: str, ok: bool, withheld: bool = False) -> None:
        verdict = "WITHHELD" if withheld else ("PASS" if ok else "FAIL")
        gates.append(dict(id=gid, desc=desc, measured=measured, band=band, verdict=verdict))

    for c in cases():
        cid = c["id"]
        d = load_json(cid)
        if not c["gated"]:
            if d is not None:
                summary["cases"][cid] = {
                    "stop_reason": d.get("stop_reason"),
                    "t_wall_rel_err": d.get("t_wall_rel_err"),
                    "q_ibm_rel_err": d.get("q_ibm_rel_err"),
                    "host": d.get("host"),
                    "wall_secs": d.get("wall_secs"),
                }
            continue

        if d is None or d.get("stop_reason") != "complete":
            add(f"G-{cid}", f"{cid}: complete run", "missing/incomplete", "complete", False, withheld=True)
            continue

        # Cross-check against independent Python reference!
        tw_ref, q_ref = exact_radiative_eq(T_HOT, c["t_amb"], MU_DEFAULT, H_CHANNEL, c["eps"])
        tw_err = abs(d["t_wall_num"] - tw_ref) / tw_ref
        t_prof_err = d["max_rel_t_err"]

        if c["eps"] == 0.0:
            q_abs = abs(d["q_lo"])
            add(f"{cid}-Tw", f"{cid}: |T_w - T_hot|/T_hot (adiabatic limit)", f"{tw_err:.3e}", f"<= {BAND_ADIABATIC_TW:g}", tw_err <= BAND_ADIABATIC_TW)
            add(f"{cid}-q", f"{cid}: |q_lo| [W/m^2] (adiabatic limit)", f"{q_abs:.3e}", f"<= {BAND_ADIABATIC_Q:g}", q_abs <= BAND_ADIABATIC_Q)
            add(f"{cid}-T", f"{cid}: max rel T profile err", f"{t_prof_err:.3e}", f"<= {BAND_T_PROF:g}", t_prof_err <= BAND_T_PROF)
        else:
            q_lo_err = abs(d["q_lo"] / q_ref - 1.0)
            q_hi_err = abs(d["q_hi"] / q_ref - 1.0)
            q_err = max(q_lo_err, q_hi_err)
            rad_bal = d["rad_balance_rel_err"]
            add(f"{cid}-Tw", f"{cid}: |T_w/T_w_exact - 1|", f"{tw_err:.3e}", f"<= {BAND_TW_REL:g}", tw_err <= BAND_TW_REL)
            add(f"{cid}-q", f"{cid}: max |q_wall/q_exact - 1|", f"{q_err:.3e}", f"<= {BAND_Q_REL:g}", q_err <= BAND_Q_REL)
            add(f"{cid}-bal", f"{cid}: |q_conv/(eps*sigma*(T_w^4-T_amb^4)) - 1|", f"{rad_bal:.3e}", f"<= {BAND_RAD_BAL:g}", rad_bal <= BAND_RAD_BAL)
            add(f"{cid}-T", f"{cid}: max rel T profile err", f"{t_prof_err:.3e}", f"<= {BAND_T_PROF:g}", t_prof_err <= BAND_T_PROF)
            if c["case"] == "ibm":
                diag_rel = d["diag_vs_face_rel"]
                add(f"{cid}-diag", f"{cid}: compute_wall_heat_flux vs solver", f"{diag_rel:.3e}", f"<= {BAND_IBM_DIAG:g}", diag_rel <= BAND_IBM_DIAG)

        summary["cases"][cid] = {
            "stop_reason": d["stop_reason"],
            "steps": d["steps"],
            "t_wall_num": d["t_wall_num"],
            "t_wall_exact": tw_ref,
            "t_wall_rel_err": tw_err,
            "q_lo": d["q_lo"],
            "q_exact": q_ref,
            "rad_balance_rel_err": d["rad_balance_rel_err"],
            "max_rel_t_err": t_prof_err,
            "host": d["host"],
            "arch": d["arch"],
            "wall_secs": d["wall_secs"],
        }

    # Monotonicity across emissivity sweep (BC arm)
    eps_tws = []
    for eps, cid in [(0.0, "bc_eps000"), (0.05, "bc_eps005"), (0.25, "bc_eps025"), (0.85, "bc_ny16"), (1.0, "bc_eps100")]:
        d = load_json(cid)
        if d is not None and d.get("stop_reason") == "complete":
            eps_tws.append((eps, d["t_wall_num"]))
    if len(eps_tws) == 5:
        mono = all(eps_tws[i][1] > eps_tws[i + 1][1] for i in range(4))
        add(
            "eps-mono",
            "emissivity sweep: T_w strictly decreases with eps (0 -> 1)",
            " -> ".join(f"{t:.1f}K" for _, t in eps_tws),
            "strictly decreasing",
            mono,
        )
    else:
        add("eps-mono", "emissivity sweep monotonicity", "incomplete", "strictly decreasing", False, withheld=True)

    return gates, summary


def stage_gate() -> int:
    gates, summary = evaluate_gates()
    n_pass = sum(1 for g in gates if g["verdict"] == "PASS")
    n_fail = sum(1 for g in gates if g["verdict"] == "FAIL")
    n_wh = sum(1 for g in gates if g["verdict"] == "WITHHELD")
    print(f"Gate tally: {n_pass} PASS, {n_fail} FAIL, {n_wh} WITHHELD")
    for g in gates:
        print(f"  [{g['verdict']:8}] {g['id']:16} {g['desc']}: {g['measured']} (band {g['band']})")
    out_summary = {
        "n_pass": n_pass,
        "n_fail": n_fail,
        "n_withheld": n_wh,
        "gates": gates,
        "summary": summary,
    }
    (HERE / "out").mkdir(parents=True, exist_ok=True)
    (HERE / "out" / "gate_summary.json").write_text(json.dumps(out_summary, indent=2) + "\n")
    return 0 if (n_fail == 0 and n_wh == 0) else 1


# ───────────────────────────── stage: --plot ──────────────────────────────────

def stage_plot() -> int:
    rc = stage_gate()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOT_DIR.mkdir(parents=True, exist_ok=True)

    # Figure 1: 1-D temperature profile + mesh-refinement convergence (BC, IBM, IBM-offset)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=150)

    # Panel A: Temperature profiles at ny=32 (eps=0.85, T_amb=0 and T_amb=500, plus eps=0)
    ax = axes[0]
    for cid, label, style in [
        ("bc_ny32", "BC (eps=0.85, T_amb=0 K)", "o"),
        ("ibm_ny32", "IBM aligned (eps=0.85, T_amb=0 K)", "s"),
        ("bc_amb500", "BC (eps=0.85, T_amb=500 K)", "^"),
        ("bc_eps000", "BC adiabatic limit (eps=0.0)", "d"),
    ]:
        d = load_json(cid)
        if d is None:
            continue
        ys = d["y"]
        ts = d["T"]
        tex = d["T_exact"]
        ax.plot(ys, tex, "-", linewidth=1.6, alpha=0.75)
        ax.plot(ys, ts, style, markersize=4.5, fillstyle="none", label=label)
    ax.set_xlabel("y [m]")
    ax.set_ylabel("Temperature T [K]")
    ax.set_title("Steady 1-D Conduction–Radiation Profiles (T_hot = 2000 K)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")

    # Panel B: Mesh ladder errors for BC, aligned IBM, and offset IBM
    ax = axes[1]
    for prefix, label, marker in [
        ("bc_ny", "BC |T_w/T_w,ex - 1|", "o-"),
        ("ibm_ny", "IBM aligned |T_w/T_w,ex - 1|", "s--"),
        ("ibm_offset_ny", "IBM offset (0.25 dy) |T_w/T_w,ex - 1|", "^:"),
    ]:
        nys, errs = [], []
        for ny in LADDER_NY:
            d = load_json(f"{prefix}{ny}")
            if d is not None:
                nys.append(ny)
                errs.append(max(d["t_wall_rel_err"], 1e-16))
        if nys:
            ax.loglog(nys, errs, marker, linewidth=1.6, markersize=6, label=label)
    ax.axhline(BAND_TW_REL, color="tab:red", linestyle="-.", linewidth=1.2, label=f"Pass band ({BAND_TW_REL:g})")
    ax.set_xlabel("Grid resolution N_y")
    ax.set_ylabel("Relative wall-temperature error")
    ax.set_title("Mesh-Refinement Verification (eps = 0.85)")
    ax.set_xticks(LADDER_NY)
    ax.set_xticklabels([str(n) for n in LADDER_NY])
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, loc="best")

    fig.tight_layout()
    p1 = PLOT_DIR / "conduction_radiation_ladder.png"
    fig.savefig(p1)
    plt.close(fig)
    print(f"Wrote {p1.relative_to(REPO)}")

    # Figure 2: Emissivity sweep T_w(eps) and q_w(eps) against exact quartic curve
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=150)
    eps_dense = [i / 200.0 for i in range(201)]
    tw_dense, q_dense = zip(*(exact_radiative_eq(T_HOT, 0.0, MU_DEFAULT, H_CHANNEL, e) for e in eps_dense))

    bc_map = [(0.0, "bc_eps000"), (0.05, "bc_eps005"), (0.25, "bc_eps025"), (0.85, "bc_ny16"), (1.0, "bc_eps100")]
    ibm_map = [(0.0, "ibm_eps000"), (0.85, "ibm_ny16"), (1.0, "ibm_eps100")]

    ax = axes[0]
    ax.plot(eps_dense, tw_dense, "k-", linewidth=1.8, label="Exact quartic T_w*(eps)")
    bc_e, bc_t, bc_q = [], [], []
    for e, cid in bc_map:
        d = load_json(cid)
        if d is not None:
            bc_e.append(e)
            bc_t.append(d["t_wall_num"])
            bc_q.append(d["q_lo"] * 1e-3)
    ibm_e, ibm_t, ibm_q = [], [], []
    for e, cid in ibm_map:
        d = load_json(cid)
        if d is not None:
            ibm_e.append(e)
            ibm_t.append(d["t_wall_num"])
            ibm_q.append(d["q_ibm_staircase"] * 1e-3)
    ax.plot(bc_e, bc_t, "o", markersize=7, label="RadiativeEquilibriumWall (BC)")
    ax.plot(ibm_e, ibm_t, "s", markersize=7, fillstyle="none", markeredgewidth=1.8, label="RadiativeEquilibrium IBM")
    ax.set_xlabel("Surface emissivity ε")
    ax.set_ylabel("Equilibrium wall temperature T_w [K]")
    ax.set_title("Wall Temperature vs Emissivity (N_y = 16)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.plot(eps_dense, [q * 1e-3 for q in q_dense], "k-", linewidth=1.8, label="Exact q*(eps) [kW/m²]")
    ax.plot(bc_e, bc_q, "o", markersize=7, label="Solver face flux (BC)")
    ax.plot(ibm_e, ibm_q, "s", markersize=7, fillstyle="none", markeredgewidth=1.8, label="compute_wall_heat_flux (IBM)")
    ax.set_xlabel("Surface emissivity ε")
    ax.set_ylabel("Wall heat flux q_w [kW/m²]")
    ax.set_title("Convective = Radiative Wall Heat Flux vs Emissivity")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    fig.tight_layout()
    p2 = PLOT_DIR / "emissivity_regime_sweep.png"
    fig.savefig(p2)
    plt.close(fig)
    print(f"Wrote {p2.relative_to(REPO)}")

    return rc


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--hosts", nargs="+", default=["macos-arm64-a", "macos-arm64-b"])
    ap.add_argument("--only", nargs="+", default=None)
    ap.add_argument("--max-parallel", type=int, default=4)
    ap.add_argument("--local", action="store_true", help="Run locally instead of via mac-run (for qsub fallback)")
    args = ap.parse_args()

    if not any([args.plan, args.build, args.run, args.gate, args.plot]):
        ap.print_help()
        return 0
    if args.plan:
        return stage_plan()
    if args.build:
        return stage_build(args.hosts, local=args.local)
    if args.run:
        return stage_run(args.only, args.max_parallel, local=args.local)
    if args.plot:
        return stage_plot()
    if args.gate:
        return stage_gate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
