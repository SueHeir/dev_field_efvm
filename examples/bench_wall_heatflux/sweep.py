#!/usr/bin/env python3
"""`bench_wall_heatflux` sweep, gating, and plotting driver.

Four explicit stages:
    sweep.py --plan     # print the case matrix and pre-declared pass bands
    sweep.py --build    # cargo build --release --example bench_wall_heatflux on each Mac
    sweep.py --run      # run all cases in parallel across macos-arm64-a and macos-arm64-b
    sweep.py --plot     # gate committed JSONs, generate plots, write summary
    sweep.py --gate     # gate committed JSONs only (exit 0 iff all gated checks PASS)

All pass bands below are declared BEFORE running the solver and must not be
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
BIN = "bench_wall_heatflux"

# ── Four-level mesh ladders ──────────────────────────────────────────────────
COND_NY = [16, 32, 64, 128]
IBM_NY = [16, 32, 64, 128]
COUETTE_NY = [16, 32, 64, 128]
FP_LEVELS = [1, 2, 3, 4]  # 40x20, 80x40, 160x80, 320x160 (incl. 1/4-L upstream symmetry buffer)

# ── Pre-declared pass bands (fixed before running) ───────────────────────────
BAND_COND_Q = 1.0e-5          # Case 1a: max |q_wall/q_exact - 1|, each level
BAND_COND_T = 1.0e-5          # Case 1a: max |T - T_exact|/(T1-T0), each level
BAND_IBM_Q = 1.0e-5           # Case 1b: aligned IBM |q_ibm/q_exact - 1|, each level
BAND_IBM_T = 1.0e-5           # Case 1b: aligned IBM max |T - T_exact|/(T1-T0), each level
BAND_IBM_DIAG = 1.0e-12       # Case 1b: compute_wall_heat_flux vs solver face flux
BAND_COUETTE_Q = 1.0e-4       # Case 2: max |q_wall/q_exact - 1| at both walls
BAND_COUETTE_T_FINEST = 1.0e-4  # Case 2: max rel T error at finest ny=128
BAND_COUETTE_T_ORDER = 1.8    # Case 2: fitted spatial order of max_rel_t_err (>= 1.8)
BAND_COUETTE_U = 1.0e-5       # Case 2: max rel velocity error, each level
BAND_COUETTE_EBAL = 1.0e-4    # Case 2: |(q_hi - q_lo)/(tau*U) - 1|, each level
BAND_FP_L2_NU_FINEST = 0.06   # Case 3: L2 rel Nu_x error over Re_x in [4000, 40000] at L4
BAND_FP_L2_CF_FINEST = 0.06   # Case 3: L2 rel Cf_x error over Re_x in [4000, 40000] at L4
BAND_FP_GCI_L3_L4 = 0.03      # Case 3: |mean_tp0(L4) - mean_tp0(L3)| / mean_tp0(L4) <= 3%


def cases() -> list[dict]:
    out: list[dict] = []
    for ny in COND_NY:
        out.append(dict(
            id=f"conduction_ny{ny}",
            case="conduction",
            ny=ny,
            gated=True,
            cap=300,
            args=["--case", "conduction", "--ny", str(ny)],
        ))
    for ny in IBM_NY:
        out.append(dict(
            id=f"conduction_ibm_ny{ny}",
            case="conduction_ibm",
            ny=ny,
            gated=True,
            cap=300,
            args=["--case", "conduction_ibm", "--ny", str(ny)],
        ))
    # Diagnostic non-body-fitted offset IBM wall (reports staircase error, not gated to 1e-5)
    for ny in IBM_NY:
        out.append(dict(
            id=f"conduction_ibm_offset_ny{ny}",
            case="conduction_ibm_offset",
            ny=ny,
            gated=False,
            cap=300,
            args=["--case", "conduction_ibm_offset", "--ny", str(ny)],
        ))
    for ny in COUETTE_NY:
        cap = 1200 if ny == 128 else 600
        out.append(dict(
            id=f"couette_ny{ny}",
            case="couette",
            ny=ny,
            gated=True,
            cap=cap,
            args=["--case", "couette", "--ny", str(ny)],
        ))
    for lvl in FP_LEVELS:
        cap = {1: 300, 2: 600, 3: 1800, 4: 10800}[lvl]
        out.append(dict(
            id=f"flat_plate_L{lvl}",
            case="flat_plate",
            level=lvl,
            gated=True,
            cap=cap,
            args=["--case", "flat_plate", "--level", str(lvl)],
        ))
    return out


# ───────────────────────────── stage: --plan ──────────────────────────────────

def stage_plan() -> int:
    cs = cases()
    print(f"{len(cs)} cases ({sum(1 for c in cs if c['gated'])} gated, {sum(1 for c in cs if not c['gated'])} diagnostic). bin = {BIN}")
    print(f"{'id':30} {'gated':6} {'cap[s]':7} args")
    for c in cs:
        print(f"{c['id']:30} {str(c['gated']):6} {c['cap']:<7} {' '.join(c['args'])}")
    print("\nPre-declared pass bands:")
    print(f"  BAND_COND_Q            = {BAND_COND_Q:g}")
    print(f"  BAND_COND_T            = {BAND_COND_T:g}")
    print(f"  BAND_IBM_Q             = {BAND_IBM_Q:g}")
    print(f"  BAND_IBM_T             = {BAND_IBM_T:g}")
    print(f"  BAND_IBM_DIAG          = {BAND_IBM_DIAG:g}")
    print(f"  BAND_COUETTE_Q         = {BAND_COUETTE_Q:g}")
    print(f"  BAND_COUETTE_T_FINEST  = {BAND_COUETTE_T_FINEST:g}")
    print(f"  BAND_COUETTE_T_ORDER   >= {BAND_COUETTE_T_ORDER:g}")
    print(f"  BAND_COUETTE_U         = {BAND_COUETTE_U:g}")
    print(f"  BAND_COUETTE_EBAL      = {BAND_COUETTE_EBAL:g}")
    print(f"  BAND_FP_L2_NU_FINEST   = {BAND_FP_L2_NU_FINEST:g}")
    print(f"  BAND_FP_L2_CF_FINEST   = {BAND_FP_L2_CF_FINEST:g}")
    print(f"  BAND_FP_GCI_L3_L4      = {BAND_FP_GCI_L3_L4:g}")
    return 0


# ───────────────────────────── stage: --build ─────────────────────────────────

def stage_build(hosts: list[str]) -> int:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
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

def stage_run(only: list[str] | None, max_parallel: int) -> int:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    cs = cases()
    if only:
        cs = [c for c in cs if any(tok in c["id"] for tok in only)]
    if not cs:
        print("No cases matched filter.")
        return 1

    # Launch slowest cases first so both Macs stay loaded evenly
    cs.sort(key=lambda c: -c["cap"])

    sem = threading.Semaphore(max_parallel)
    results: dict[str, int] = {}

    def run_one(c: dict) -> None:
        with sem:
            cid = c["id"]
            rel_json = f"examples/bench_wall_heatflux/out/json/{cid}.json"
            log = LOG_DIR / f"{cid}.log"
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


# ───────────────────────────── stage: --gate / --plot ─────────────────────────

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
import sweeplib


def load_json(cid: str) -> dict | None:
    return sweeplib.load_json(JSON_DIR / f"{cid}.json")


def fit_loglog_slope(xs: list[float], ys: list[float]) -> float:
    """Ordinary least squares slope of log(y) vs log(x)."""
    lx = [math.log(x) for x in xs]
    ly = [math.log(max(y, 1e-30)) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = sum((a - mx) ** 2 for a in lx)
    return num / den if den > 0 else float("nan")


def evaluate_gates() -> tuple[list[dict], dict]:
    gates: list[dict] = []
    summary: dict = {}

    def add(gid: str, desc: str, measured: str, band: str, ok: bool, withheld: bool = False):
        verdict = "WITHHELD" if withheld else ("PASS" if ok else "FAIL")
        gates.append(dict(id=gid, desc=desc, measured=measured, band=band, verdict=verdict))

    # ── Case 1a: Conduction (body-fitted) ──
    for ny in COND_NY:
        d = load_json(f"conduction_ny{ny}")
        if d is None or d.get("stop_reason") != "complete":
            add(f"C1a-ny{ny}", f"conduction ny={ny}", "missing/incomplete", f"<= {BAND_COND_Q:g}", False, withheld=True)
            continue
        q_err = d["q_max_rel_err"]
        t_err = d["max_rel_t_err"]
        signs_ok = d["q_lo"] < 0.0 and d["q_hi"] < 0.0
        add(f"C1a-q-ny{ny}", f"conduction ny={ny}: max |q_wall/q_exact - 1|", f"{q_err:.3e}", f"<= {BAND_COND_Q:g}", q_err <= BAND_COND_Q)
        add(f"C1a-T-ny{ny}", f"conduction ny={ny}: max rel T err", f"{t_err:.3e}", f"<= {BAND_COND_T:g}", t_err <= BAND_COND_T)
        add(f"C1a-sgn-ny{ny}", f"conduction ny={ny}: sign q_lo, q_hi < 0", f"lo={d['q_lo']:.2f}, hi={d['q_hi']:.2f}", "both < 0", signs_ok)

    # ── Case 1b: Conduction IBM (aligned) ──
    for ny in IBM_NY:
        d = load_json(f"conduction_ibm_ny{ny}")
        if d is None or d.get("stop_reason") != "complete":
            add(f"C1b-ny{ny}", f"conduction_ibm ny={ny}", "missing/incomplete", f"<= {BAND_IBM_Q:g}", False, withheld=True)
            continue
        add(f"C1b-q-ny{ny}", f"conduction_ibm ny={ny}: |q_ibm/q_exact - 1|", f"{d['q_ibm_rel_err']:.3e}", f"<= {BAND_IBM_Q:g}", d["q_ibm_rel_err"] <= BAND_IBM_Q)
        add(f"C1b-T-ny{ny}", f"conduction_ibm ny={ny}: max rel T err", f"{d['max_rel_t_err']:.3e}", f"<= {BAND_IBM_T:g}", d["max_rel_t_err"] <= BAND_IBM_T)
        add(f"C1b-diag-ny{ny}", f"conduction_ibm ny={ny}: compute_wall_heat_flux vs solver", f"{d['diag_vs_face_rel']:.3e}", f"<= {BAND_IBM_DIAG:g}", d["diag_vs_face_rel"] <= BAND_IBM_DIAG)

    # ── Case 2: Compressible Couette with viscous heating ──
    c_dys, c_terrs = [], []
    for ny in COUETTE_NY:
        d = load_json(f"couette_ny{ny}")
        if d is None or d.get("stop_reason") != "complete":
            add(f"C2-ny{ny}", f"couette ny={ny}", "missing/incomplete", f"<= {BAND_COUETTE_Q:g}", False, withheld=True)
            continue
        c_dys.append(d["dy"])
        c_terrs.append(d["max_rel_t_err"])
        add(f"C2-q-ny{ny}", f"couette ny={ny}: max |q_wall/q_exact - 1|", f"{d['q_max_rel_err']:.3e}", f"<= {BAND_COUETTE_Q:g}", d["q_max_rel_err"] <= BAND_COUETTE_Q)
        add(f"C2-u-ny{ny}", f"couette ny={ny}: max rel u err", f"{d['max_rel_u_err']:.3e}", f"<= {BAND_COUETTE_U:g}", d["max_rel_u_err"] <= BAND_COUETTE_U)
        add(f"C2-eb-ny{ny}", f"couette ny={ny}: |(q_hi - q_lo)/(tau U) - 1|", f"{d['energy_balance_rel_err']:.3e}", f"<= {BAND_COUETTE_EBAL:g}", d["energy_balance_rel_err"] <= BAND_COUETTE_EBAL)
        signs_ok = d["q_lo"] < 0.0 and d["q_hi"] > 0.0
        add(f"C2-sgn-ny{ny}", f"couette ny={ny}: sign reversal (Br>2: q_lo<0, q_hi>0)", f"lo={d['q_lo']:.1f}, hi={d['q_hi']:.1f}", "lo<0, hi>0", signs_ok)

    if len(c_dys) == len(COUETTE_NY):
        slope_t = fit_loglog_slope(c_dys, c_terrs)
        summary["couette_t_order"] = slope_t
        add("C2-T-finest", f"couette ny={COUETTE_NY[-1]}: max rel T err", f"{c_terrs[-1]:.3e}", f"<= {BAND_COUETTE_T_FINEST:g}", c_terrs[-1] <= BAND_COUETTE_T_FINEST)
        add("C2-T-order", "couette 4-level ladder: fitted spatial order of T err", f"{slope_t:.3f}", f">= {BAND_COUETTE_T_ORDER:g}", slope_t >= BAND_COUETTE_T_ORDER)
    else:
        add("C2-T-order", "couette 4-level ladder: fitted spatial order of T err", "incomplete", f">= {BAND_COUETTE_T_ORDER:g}", False, withheld=True)

    # ── Case 3: Laminar flat plate (Blasius-Pohlhausen at Pr = 0.71) ──
    fp_data = [load_json(f"flat_plate_L{lvl}") for lvl in FP_LEVELS]
    if all(d is not None and d.get("stop_reason") == "complete" for d in fp_data):
        d1, d2, d3, d4 = fp_data
        l2_nu_4 = d4["l2_nu_rel_err"]
        l2_cf_4 = d4["l2_cf_rel_err"]
        gci_34 = abs(d4["measured_mean_theta_prime_0"] - d3["measured_mean_theta_prime_0"]) / abs(d4["measured_mean_theta_prime_0"])
        monotone = d4["l2_nu_rel_err"] < d1["l2_nu_rel_err"]
        summary["fp_l2_nu_L4"] = l2_nu_4
        summary["fp_l2_cf_L4"] = l2_cf_4
        summary["fp_gci_L3_L4"] = gci_34
        add("C3-Nu-L4", "flat_plate L4 (320x160; 256x160 plate): L2 rel Nu_x err over Re_x in [4000,40000]", f"{l2_nu_4:.4f}", f"<= {BAND_FP_L2_NU_FINEST:g}", l2_nu_4 <= BAND_FP_L2_NU_FINEST)
        add("C3-Cf-L4", "flat_plate L4 (320x160; 256x160 plate): L2 rel Cf_x err over Re_x in [4000,40000]", f"{l2_cf_4:.4f}", f"<= {BAND_FP_L2_CF_FINEST:g}", l2_cf_4 <= BAND_FP_L2_CF_FINEST)
        add("C3-GCI", "flat_plate L3->L4 grid convergence in mean Nu_x/sqrt(Re_x)", f"{gci_34:.4f}", f"<= {BAND_FP_GCI_L3_L4:g}", gci_34 <= BAND_FP_GCI_L3_L4)
        add("C3-refine", "flat_plate L4 L2 Nu_x err < L1 L2 Nu_x err", f"L4={l2_nu_4:.4f} vs L1={d1['l2_nu_rel_err']:.4f}", "L4 < L1", monotone)
    else:
        for lvl, d in zip(FP_LEVELS, fp_data):
            if d is None or d.get("stop_reason") != "complete":
                add(f"C3-L{lvl}", f"flat_plate L{lvl}", "missing/incomplete", "complete", False, withheld=True)

    return gates, summary


def stage_gate() -> int:
    gates, summary = evaluate_gates()
    n_pass = sum(1 for g in gates if g["verdict"] == "PASS")
    n_fail = sum(1 for g in gates if g["verdict"] == "FAIL")
    n_wh = sum(1 for g in gates if g["verdict"] == "WITHHELD")
    print(f"Gate tally: {n_pass} PASS, {n_fail} FAIL, {n_wh} WITHHELD")
    for g in gates:
        print(f"  [{g['verdict']:8}] {g['id']:16} {g['desc']}: {g['measured']} (band {g['band']})")
    # Write gate summary JSON for bench.toml
    out_summary = {
        "n_pass": n_pass,
        "n_fail": n_fail,
        "n_withheld": n_wh,
        "overall": "PASS" if (n_fail == 0 and n_wh == 0) else ("WITHHELD" if n_fail == 0 else "FAIL"),
        **summary,
        "gates": gates,
    }
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    (JSON_DIR / "gate_summary.json").write_text(json.dumps(out_summary, indent=2) + "\n")
    return 0 if (n_fail == 0 and n_wh == 0) else 1


def stage_plot() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    rc = stage_gate()

    # ── Figure 1: Case 1 (Conduction) + Case 2 (Compressible Couette) ──
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5), dpi=150)

    # (0,0) Conduction T(y) profile (body-fitted + IBM)
    ax = axes[0, 0]
    d_c = load_json("conduction_ny128")
    d_ibm = load_json("conduction_ibm_ny128")
    if d_c:
        ax.plot(d_c["y"], d_c["T_exact"], "k-", lw=2.0, label="Exact Fourier")
        ax.plot(d_c["y"][::4], d_c["T"][::4], "o", ms=4.5, label="IsothermalWall (ny=128)")
    if d_ibm:
        ax.plot(d_ibm["y"][::4], d_ibm["T"][::4], "x", ms=5.0, label="Isothermal IBM (ny=128)")
    ax.set_xlabel("y [m]")
    ax.set_ylabel("Temperature T [K]")
    ax.set_title("Case 1: Quiescent Channel Conduction")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # (0,1) Case 1b IBM aligned vs non-body-fitted offset (staircase weakness)
    ax = axes[0, 1]
    dys_ibm, qerr_al, qerr_off = [], [], []
    for ny in IBM_NY:
        da = load_json(f"conduction_ibm_ny{ny}")
        do = load_json(f"conduction_ibm_offset_ny{ny}")
        if da and do:
            dys_ibm.append(da["dy"])
            qerr_al.append(max(da["q_ibm_rel_err"], 1e-16))
            qerr_off.append(max(do["q_ibm_rel_err"], 1e-16))
    if dys_ibm:
        ax.loglog(dys_ibm, qerr_off, "s-", label="Offset IBM (0.25 dy, non-body-fitted)")
        ax.loglog(dys_ibm, qerr_al, "o-", label="Aligned IBM (0.00 dy)")
        # O(h) reference line
        ref_h = [qerr_off[0] * (dy / dys_ibm[0]) for dy in dys_ibm]
        ax.loglog(dys_ibm, ref_h, "k--", alpha=0.6, label="O(h) reference")
    ax.set_xlabel("dy [m]")
    ax.set_ylabel("|q_ibm / q_exact - 1|")
    ax.set_title("Case 1b: IBM Wall Heat Flux (Aligned vs Offset Staircase)")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)

    # (1,0) Case 2 Compressible Couette T(y) profile (Br = 2.261 > 2)
    ax = axes[1, 0]
    d_cu = load_json("couette_ny128")
    if d_cu:
        ax.plot(d_cu["y"], d_cu["T_exact"], "k-", lw=2.0, label="White Eq. (3-11), Br=2.261")
        ax.plot(d_cu["y"][::4], d_cu["T"][::4], "o", ms=4.5, color="tab:red", label="Solver (ny=128)")
        ax.axhline(350.0, color="gray", ls=":", lw=1.0, label="T_1 = 350 K (T_max > T_1)")
    ax.set_xlabel("y [m]")
    ax.set_ylabel("Temperature T [K]")
    ax.set_title("Case 2: Compressible Couette with Viscous Heating")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # (1,1) Case 2 Couette 4-level convergence of T error
    ax = axes[1, 1]
    c_dys, c_terr, c_qerr = [], [], []
    for ny in COUETTE_NY:
        d = load_json(f"couette_ny{ny}")
        if d:
            c_dys.append(d["dy"])
            c_terr.append(max(d["max_rel_t_err"], 1e-16))
            c_qerr.append(max(d["q_max_rel_err"], 1e-16))
    if c_dys:
        slope = fit_loglog_slope(c_dys, c_terr)
        ax.loglog(c_dys, c_terr, "o-", label=f"max rel T err (slope={slope:.2f})")
        ax.loglog(c_dys, c_qerr, "s--", label="max rel q_wall err")
        ref2 = [c_terr[0] * (dy / c_dys[0]) ** 2 for dy in c_dys]
        ax.loglog(c_dys, ref2, "k:", label="O(h^2) reference")
    ax.set_xlabel("dy [m]")
    ax.set_ylabel("Relative error")
    ax.set_title("Case 2: Couette 4-Level Mesh Convergence")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(PLOT_DIR / "conduction_and_couette.png")
    plt.close(fig)

    # ── Figure 2: Case 3 (Blasius-Pohlhausen flat plate at Pr = 0.71) ──
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), dpi=150)

    # (0) Nu_x vs Re_x across the decade [4000, 40000]
    ax = axes[0]
    for lvl, style in zip(FP_LEVELS, [":", "--", "-.", "-"]):
        d = load_json(f"flat_plate_L{lvl}")
        if d:
            ax.loglog(d["Re_x"], d["Nu_x"], ls=style, lw=1.6, label=f"L{lvl} ({d['nx']}x{d['ny']})")
    d4 = load_json("flat_plate_L4")
    if d4:
        ax.loglog(d4["Re_x"], d4["Nu_x_exact"], "k-", lw=2.0, alpha=0.7, label="Blasius-Pohlhausen exact")
    ax.axvspan(4000, 40000, color="gold", alpha=0.12, label="Gate decade [4000, 40000]")
    ax.set_xlim(1500, 55000)
    ax.set_xlabel("Re_x")
    ax.set_ylabel("Local Nusselt number Nu_x")
    ax.set_title("Case 3: Flat-Plate Nu_x (Pr = 0.71)")
    ax.legend(fontsize=7.5)
    ax.grid(True, which="both", alpha=0.3)

    # (1) Normalized Nu_x / sqrt(Re_x) vs Re_x (flat line = theta'(0) = 0.29416)
    ax = axes[1]
    for lvl, style in zip(FP_LEVELS, [":", "--", "-.", "-"]):
        d = load_json(f"flat_plate_L{lvl}")
        if d:
            norm_nu = [nu / math.sqrt(re) for nu, re in zip(d["Nu_x"], d["Re_x"])]
            ax.semilogx(d["Re_x"], norm_nu, ls=style, lw=1.6, label=f"L{lvl} ({d['nx']}x{d['ny']})")
    tp0 = 0.29416490499561254
    ax.axhline(tp0, color="k", lw=1.8, label=f"Exact Pohlhausen ({tp0:.5f})")
    ax.axhspan(tp0 * (1 - BAND_FP_L2_NU_FINEST), tp0 * (1 + BAND_FP_L2_NU_FINEST), color="green", alpha=0.12, label=f"±{int(BAND_FP_L2_NU_FINEST*100)}% band")
    ax.axvspan(4000, 40000, color="gold", alpha=0.12)
    ax.set_xlim(2000, 50000)
    ax.set_ylim(0.24, 0.36)
    ax.set_xlabel("Re_x")
    ax.set_ylabel(r"$\mathrm{Nu}_x / \mathrm{Re}_x^{1/2}$")
    ax.set_title("Similarity Collapse Over Decade of Re_x")
    ax.legend(fontsize=7.5)
    ax.grid(True, which="both", alpha=0.3)

    # (2) 4-level grid convergence of L2 Nu_x and Cf_x errors
    ax = axes[2]
    dxs_fp, nu_errs, cf_errs = [], [], []
    for lvl in FP_LEVELS:
        d = load_json(f"flat_plate_L{lvl}")
        if d:
            dxs_fp.append(d["dy_wall"])
            nu_errs.append(d["l2_nu_rel_err"])
            cf_errs.append(d["l2_cf_rel_err"])
    if dxs_fp:
        ax.loglog(dxs_fp, nu_errs, "o-", lw=1.8, label="L2 rel Nu_x err")
        ax.loglog(dxs_fp, cf_errs, "s--", lw=1.6, label="L2 rel Cf_x err")
        ax.axhline(BAND_FP_L2_NU_FINEST, color="red", ls=":", lw=1.4, label=f"Pass band ({BAND_FP_L2_NU_FINEST*100:.0f}%)")
    ax.set_xlabel("Wall cell thickness dy_wall [m]")
    ax.set_ylabel("L2 relative error over Re_x in [4000, 40000]")
    ax.set_title("Case 3: 4-Level Mesh Convergence")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(PLOT_DIR / "flat_plate_blasius_pohlhausen.png")
    plt.close(fig)

    print(f"Wrote plots to {PLOT_DIR}")
    return rc


def main() -> int:
    ap = argparse.ArgumentParser(description="bench_wall_heatflux driver")
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--hosts", default="macos-arm64-a,macos-arm64-b")
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--parallel", type=int, default=6)
    args = ap.parse_args()

    if args.plan:
        return stage_plan()
    if args.build:
        return stage_build([h.strip() for h in args.hosts.split(",") if h.strip()])
    if args.run:
        return stage_run(args.only, args.parallel)
    if args.gate:
        return stage_gate()
    if args.plot:
        return stage_plot()
    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
