#!/usr/bin/env python3
"""Sweep runner, pre-declared gate evaluator, and plotter for bench_turbulence_sst.

Usage:
  python3 examples/bench_turbulence_sst/sweep.py --plan
  python3 examples/bench_turbulence_sst/sweep.py --build
  python3 examples/bench_turbulence_sst/sweep.py --run
  uv run --with matplotlib python3 examples/bench_turbulence_sst/sweep.py --plot
"""

import argparse
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BENCH_DIR = os.path.join(REPO_ROOT, "examples", "bench_turbulence_sst")
OUT_DIR = os.path.join(BENCH_DIR, "out")
PLOT_DIR = os.path.join(BENCH_DIR, "plots")
REF_DIR = os.path.join(BENCH_DIR, "reference")
MAC_RUN = os.path.expanduser("~/projects/fleet/bin/mac-run")

# ── Primary-source NASA TMR reference values (flatplate_sst.html) ────────────
TMR_CF_097_CFL3D_FINE = 0.269085355e-2
TMR_CF_097_FUN3D_FINE = 0.269054633e-2
TMR_CF_097_REF = 0.5 * (TMR_CF_097_CFL3D_FINE + TMR_CF_097_FUN3D_FINE)

TMR_CD_CFL3D_FINE = 0.285332397e-2
TMR_CD_FUN3D_FINE = 0.2844174e-2
TMR_CD_REF = 0.5 * (TMR_CD_CFL3D_FINE + TMR_CD_FUN3D_FINE)

# ── Pre-declared pass bands (declared BEFORE running the solver) ─────────────
BANDS = {
    "mms_order_k_min": 1.90,
    "mms_order_omega_min": 1.90,
    "fp_L1_cf097_rel_max": 0.12,
    "fp_L2_cf097_rel_max": 0.08,
    "fp_L3_cf097_rel_max": 0.05,
    "fp_L3_cd_rel_max": 0.06,
    "fp_L3_cf_profile_l2_max": 0.06,
    "fp_variant_diff_max": 0.05,
    "wf_on_cf097_rel_max": 0.12,
    "wf_on_yplus_min": 20.0,
    "wf_on_yplus_max": 100.0,
    "ml_c_omega_min": 0.13,
    "ml_c_omega_max": 0.21,
    "ml_selfsim_l2_max": 0.05,
}

CASES = [
    {
        "id": "mms",
        "args": ["mms"],
        "max_secs": 120,
        "host": "auto",
    },
    {
        "id": "flatplate_L1_sst_vm",
        "args": ["flatplate", "--level", "1", "--variant", "sst-vm"],
        "max_secs": 300,
        "host": "auto",
    },
    {
        "id": "flatplate_L2_sst_vm",
        "args": ["flatplate", "--level", "2", "--variant", "sst-vm"],
        "max_secs": 900,
        "host": "auto",
    },
    {
        "id": "flatplate_L3_sst_vm",
        "args": ["flatplate", "--level", "3", "--variant", "sst-vm"],
        "max_secs": 2400,
        "host": "auto",
    },
    {
        "id": "flatplate_L2_sst_2003m",
        "args": ["flatplate", "--level", "2", "--variant", "sst-2003m"],
        "max_secs": 900,
        "host": "auto",
    },
    {
        "id": "flatplate_wf_on",
        "args": ["flatplate-wf", "--mode", "on"],
        "max_secs": 600,
        "host": "auto",
    },
    {
        "id": "flatplate_wf_off",
        "args": ["flatplate-wf", "--mode", "off"],
        "max_secs": 600,
        "host": "auto",
    },
    {
        "id": "mixing_layer_L1",
        "args": ["mixing-layer", "--level", "1"],
        "max_secs": 300,
        "host": "auto",
    },
    {
        "id": "mixing_layer_L2",
        "args": ["mixing-layer", "--level", "2"],
        "max_secs": 900,
        "host": "auto",
    },
    {
        "id": "mixing_layer_L3",
        "args": ["mixing-layer", "--level", "3"],
        "max_secs": 1800,
        "host": "auto",
    },
]


def out_relpath(case_id: str) -> str:
    return f"examples/bench_turbulence_sst/out/{case_id}.json"


def run_build():
    print("Building bench_turbulence_sst --release on macos-arm64-a and macos-arm64-b...")
    def build_host(h):
        cmd = [MAC_RUN, "--host", sweeplib.mac_host(h), "--", "cargo", "build", "--release", "--example", "bench_turbulence_sst"]
        r = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True)
        return h, r.returncode, r.stdout + r.stderr

    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(build_host, h) for h in ("macos-arm64-a", "macos-arm64-b")]
        for f in as_completed(futs):
            h, rc, out = f.result()
            print(f"[{h}] build rc={rc}")
            if rc != 0:
                print(out)
                sys.exit(rc)


def run_one_case(case):
    cid = case["id"]
    rel = out_relpath(cid)
    bin_cmd = (
        f"cargo run --release --example bench_turbulence_sst -- {' '.join(case['args'])} "
        f"--max-secs {case['max_secs']} --out {rel}"
    )
    cmd = [MAC_RUN, "--host", sweeplib.mac_host(case["host"]), "--pull", rel, "--", bin_cmd]
    r = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True)
    return cid, r.returncode, r.stdout, r.stderr


def run_all_cases(filter_ids=None):
    os.makedirs(OUT_DIR, exist_ok=True)
    selected = [c for c in CASES if not filter_ids or c["id"] in filter_ids]
    print(f"Launching {len(selected)} cases across macos-arm64-a & macos-arm64-b (max_workers=4)...")
    failed = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(run_one_case, c): c["id"] for c in selected}
        for f in as_completed(futs):
            cid, rc, out, err = f.result()
            lines = [ln for ln in (out + "\n" + err).splitlines() if ln.strip()]
            tail = lines[-1] if lines else ""
            print(f"[{cid}] rc={rc} | {tail}")
            if rc != 0:
                print(out)
                print(err)
                failed.append(cid)
    if failed:
        print(f"FAILED cases: {failed}")
        sys.exit(1)


sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "_sweeplib"))
import sweeplib


def load_json(case_id: str):
    return sweeplib.load_json(os.path.join(OUT_DIR, f"{case_id}.json"))


def parse_tmr_two_col_zone(path: str, zone_prefix: str):
    xs, ys = [], []
    in_zone = False
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#") or s.lower().startswith("variables"):
                continue
            if s.lower().startswith("zone"):
                in_zone = zone_prefix.lower() in s.lower()
                continue
            if in_zone:
                parts = s.split()
                if len(parts) >= 2:
                    xs.append(float(parts[0]))
                    ys.append(float(parts[1]))
    return xs, ys


def interp_1d(xs, ys, xq):
    if xq <= xs[0]:
        return ys[0]
    if xq >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= xq:
            lo = mid
        else:
            hi = mid
    w = (xq - xs[lo]) / (xs[hi] - xs[lo])
    return (1.0 - w) * ys[lo] + w * ys[hi]


def evaluate_gates():
    gates = []

    def add(name, value, band, passed, status=None):
        gates.append({
            "gate": name,
            "value": value,
            "band": band,
            "status": status if status else ("PASS" if passed else "FAIL"),
        })

    # 1. MMS & Positivity
    mms = load_json("mms")
    if mms:
        add("mms_order_k", f"{mms['order_k']:.4f}", f">= {BANDS['mms_order_k_min']}", mms["order_k"] >= BANDS["mms_order_k_min"])
        add("mms_order_omega", f"{mms['order_omega']:.4f}", f">= {BANDS['mms_order_omega_min']}", mms["order_omega"] >= BANDS["mms_order_omega_min"])
        add("mms_positivity", str(mms["positivity_ok"]), "True", bool(mms["positivity_ok"]))
    else:
        add("mms_suite", "missing", "present", False, "WITHHELD")

    # 2a. NASA TMR 2DZP Flat Plate (SST-Vm)
    cfl3d_x, cfl3d_cf = parse_tmr_two_col_zone(os.path.join(REF_DIR, "cf_plate_sstv.dat"), "CFL3D")
    fp_errs = {}
    for lvl, band_key in [(1, "fp_L1_cf097_rel_max"), (2, "fp_L2_cf097_rel_max"), (3, "fp_L3_cf097_rel_max")]:
        d = load_json(f"flatplate_L{lvl}_sst_vm")
        if d:
            rel = abs(d["cf_097"] / TMR_CF_097_REF - 1.0)
            fp_errs[lvl] = rel
            add(f"flatplate_L{lvl}_cf097", f"{d['cf_097']:.6e} (err {100*rel:.2f}%)", f"<= {100*BANDS[band_key]:.1f}%", rel <= BANDS[band_key])
            if lvl == 3:
                cd_rel = abs(d["cd"] / TMR_CD_REF - 1.0)
                add("flatplate_L3_cd", f"{d['cd']:.6e} (err {100*cd_rel:.2f}%)", f"<= {100*BANDS['fp_L3_cd_rel_max']:.1f}%", cd_rel <= BANDS["fp_L3_cd_rel_max"])
                # Profile L2 error over x in [0.2, 1.9]
                sq, cnt = 0.0, 0
                for x, cf in zip(d["x"], d["cf"]):
                    if 0.2 <= x <= 1.9:
                        cf_ref = interp_1d(cfl3d_x, cfl3d_cf, x)
                        sq += ((cf - cf_ref) / cf_ref) ** 2
                        cnt += 1
                l2_prof = math.sqrt(sq / max(cnt, 1))
                add("flatplate_L3_cf_profile_l2", f"{100*l2_prof:.2f}%", f"<= {100*BANDS['fp_L3_cf_profile_l2_max']:.1f}%", l2_prof <= BANDS["fp_L3_cf_profile_l2_max"])
        else:
            add(f"flatplate_L{lvl}_cf097", "missing", f"<= {100*BANDS[band_key]:.1f}%", False, "WITHHELD")

    if 1 in fp_errs and 3 in fp_errs:
        add("flatplate_grid_refinement", f"L1={100*fp_errs[1]:.2f}% -> L3={100*fp_errs[3]:.2f}%", "L3 < L1 or both < 5%", fp_errs[3] < fp_errs[1] or (fp_errs[1] < 0.05 and fp_errs[3] < 0.05))

    # Variant cross-check (SST-2003m vs SST-Vm on L2)
    fp2_vm = load_json("flatplate_L2_sst_vm")
    fp2_03 = load_json("flatplate_L2_sst_2003m")
    if fp2_vm and fp2_03:
        vdiff = abs(fp2_03["cf_097"] / fp2_vm["cf_097"] - 1.0)
        add("flatplate_L2_sst2003m_vs_vm", f"{100*vdiff:.2f}%", f"<= {100*BANDS['fp_variant_diff_max']:.1f}%", vdiff <= BANDS["fp_variant_diff_max"])

    # 2b. Wall-Function Flat Plate
    wf_on = load_json("flatplate_wf_on")
    wf_off = load_json("flatplate_wf_off")
    if wf_on:
        rel_on = abs(wf_on["cf_097"] / TMR_CF_097_REF - 1.0)
        add("wf_on_cf097", f"{wf_on['cf_097']:.6e} (err {100*rel_on:.2f}%)", f"<= {100*BANDS['wf_on_cf097_rel_max']:.1f}%", rel_on <= BANDS["wf_on_cf097_rel_max"])
        yp = wf_on["y_plus_1_at_097"]
        add("wf_on_yplus_log_layer", f"{yp:.2f}", f"[{BANDS['wf_on_yplus_min']}, {BANDS['wf_on_yplus_max']}]", BANDS["wf_on_yplus_min"] <= yp <= BANDS["wf_on_yplus_max"])
        if wf_off:
            rel_off = abs(wf_off["cf_097"] / TMR_CF_097_REF - 1.0)
            add("wf_beats_coarse_integrate_control", f"wf_on={100*rel_on:.2f}% vs wf_off={100*rel_off:.2f}%", "wf_on < wf_off", rel_on < rel_off)

    # 3. 2-D Planar Mixing Layer
    ml3 = load_json("mixing_layer_L3")
    if ml3:
        cw = ml3["c_omega"]
        add("mixing_layer_L3_c_omega", f"{cw:.4f}", f"[{BANDS['ml_c_omega_min']}, {BANDS['ml_c_omega_max']}]", BANDS["ml_c_omega_min"] <= cw <= BANDS["ml_c_omega_max"])
        # Self-similar profile collapse between x=0.6 and x=0.8 over eta in [-1.5, 1.5]
        sq, cnt = 0.0, 0
        for e, u6 in zip(ml3["eta_06"], ml3["u_norm_06"]):
            if -1.5 <= e <= 1.5:
                u8 = interp_1d(ml3["eta_08"], ml3["u_norm_08"], e)
                sq += (u6 - u8) ** 2
                cnt += 1
        l2_ss = math.sqrt(sq / max(cnt, 1))
        add("mixing_layer_L3_selfsim_collapse", f"{l2_ss:.4f}", f"<= {BANDS['ml_selfsim_l2_max']}", l2_ss <= BANDS["ml_selfsim_l2_max"])
    else:
        add("mixing_layer_L3_c_omega", "missing", f"[{BANDS['ml_c_omega_min']}, {BANDS['ml_c_omega_max']}]", False, "WITHHELD")

    return gates


def make_plots():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(PLOT_DIR, exist_ok=True)

    # ── Plot 1: NASA TMR 2DZP Flat Plate (Cf(x), Grid Convergence, u+(y+)) ──
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    # Panel A: Cf(x) vs CFL3D NASA TMR
    ax = axes[0]
    cfl3d_x, cfl3d_cf = parse_tmr_two_col_zone(os.path.join(REF_DIR, "cf_plate_sstv.dat"), "CFL3D")
    mask_x = [x for x, c in zip(cfl3d_x, cfl3d_cf) if x > 0.02]
    mask_c = [c for x, c in zip(cfl3d_x, cfl3d_cf) if x > 0.02]
    ax.plot(mask_x, [1e3 * c for c in mask_c], "k-", lw=2.0, label="NASA TMR CFL3D (545x385)")
    for lvl, col, ls in [(1, "#1f77b4", ":"), (2, "#ff7f0e", "--"), (3, "#2ca02c", "-")]:
        d = load_json(f"flatplate_L{lvl}_sst_vm")
        if d:
            xs = [x for x in d["x"] if x > 0.02]
            cs = [1e3 * c for x, c in zip(d["x"], d["cf"]) if x > 0.02]
            ax.plot(xs, cs, color=col, ls=ls, lw=1.6, label=f"EFVM SST-Vm L{lvl} ({d['nx']}x{d['ny']})")
    wf_on = load_json("flatplate_wf_on")
    if wf_on:
        xs = [x for x in wf_on["x"] if x > 0.05]
        cs = [1e3 * c for x, c in zip(wf_on["x"], wf_on["cf"]) if x > 0.05]
        ax.plot(xs, cs, color="#9467bd", ls="-.", lw=1.6, label=f"EFVM WallFunc (y+~{wf_on['y_plus_1_at_097']:.0f})")
    wf_off = load_json("flatplate_wf_off")
    if wf_off:
        xs = [x for x in wf_off["x"] if x > 0.05]
        cs = [1e3 * c for x, c in zip(wf_off["x"], wf_off["cf"]) if x > 0.05]
        ax.plot(xs, cs, color="#d62728", ls=":", lw=1.3, label="Coarse Integrate (ctrl)")
    ax.set_xlabel("x [m] (Re_x = 5e6 * x)")
    ax.set_ylabel("C_f x 10^3")
    ax.set_title("NASA TMR 2DZP Flat Plate: C_f(x)")
    ax.set_xlim(0.0, 2.0)
    ax.set_ylim(1.8, 4.5)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    # Panel B: Grid convergence of Cf(x=0.97008) vs h = 1/sqrt(N)
    ax = axes[1]
    cfl3d_h = [2.18794e-3, 4.37588e-3, 8.75175e-3, 1.75035e-2, 3.50070e-2]
    cfl3d_v = [0.269085e-2, 0.268299e-2, 0.266477e-2, 0.262625e-2, 0.255183e-2]
    fun3d_v = [0.269055e-2, 0.268166e-2, 0.265845e-2, 0.260951e-2, 0.251562e-2]
    ax.plot(cfl3d_h, [1e3 * v for v in cfl3d_v], "ko-", ms=4, label="TMR CFL3D (SST-Vm)")
    ax.plot(cfl3d_h, [1e3 * v for v in fun3d_v], "ks--", ms=4, mfc="none", label="TMR FUN3D (SST-Vm)")
    eh, ev = [], []
    for lvl in (1, 2, 3):
        d = load_json(f"flatplate_L{lvl}_sst_vm")
        if d:
            eh.append(1.0 / math.sqrt(d["n_cells"]))
            ev.append(1e3 * d["cf_097"])
    if eh:
        ax.plot(eh, ev, "r^-", ms=7, lw=1.8, label="EFVM SST-Vm (L1-L3)")
    fp2_03 = load_json("flatplate_L2_sst_2003m")
    if fp2_03:
        ax.plot([1.0 / math.sqrt(fp2_03["n_cells"])], [1e3 * fp2_03["cf_097"]], "bd", ms=7, label="EFVM SST-2003m (L2)")
    ax.set_xlabel("h = 1 / sqrt(N)")
    ax.set_ylabel("C_f(x = 0.97008) x 10^3")
    ax.set_title("Grid Convergence at x = 0.97008")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    # Panel C: Law of the wall u+(y+) at x = 0.97008
    ax = axes[2]
    ly_ref, up_ref = parse_tmr_two_col_zone(os.path.join(REF_DIR, "flatplate_uplus_yplus_sstv.dat"), "0.97")
    ax.plot([10.0 ** v for v in ly_ref], up_ref, "k-", lw=2.0, label="NASA TMR SST-Vm (545x385)")
    y_lin = [10.0 ** (-0.5 + 0.1 * i) for i in range(18)]
    ax.plot(y_lin, y_lin, "k:", lw=1.0, alpha=0.6, label="u+ = y+")
    y_log = [10.0 ** (1.2 + 0.1 * i) for i in range(28)]
    ax.plot(y_log, [math.log(y) / 0.41 + 5.0 for y in y_log], "k--", lw=1.0, alpha=0.6, label="Log law (k=0.41, B=5.0)")
    for lvl, col in [(2, "#ff7f0e"), (3, "#2ca02c")]:
        d = load_json(f"flatplate_L{lvl}_sst_vm")
        if d:
            ax.plot(d["y_plus"], d["u_plus"], "o", color=col, ms=3, alpha=0.85, label=f"EFVM SST-Vm L{lvl}")
    ax.set_xscale("log")
    ax.set_xlim(0.3, 1e4)
    ax.set_ylim(0, 30)
    ax.set_xlabel("y+")
    ax.set_ylabel("u+")
    ax.set_title("Velocity Profile u+(y+) at x = 0.97")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(PLOT_DIR, "flatplate_tmr_sst.png"), dpi=160)
    plt.close(fig)

    # ── Plot 2: 2-D Planar Mixing Layer & MMS Convergence ───────────────────
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    # Panel A: Vorticity thickness growth delta_omega(x)
    ax = axes[0]
    for lvl, col, ls in [(1, "#1f77b4", ":"), (2, "#ff7f0e", "--"), (3, "#2ca02c", "-")]:
        d = load_json(f"mixing_layer_L{lvl}")
        if d:
            ax.plot(d["x"], d["delta_omega"], color=col, ls=ls, lw=1.7,
                    label=f"L{lvl} ({d['nx']}x{d['ny']}): C_w={d['c_omega']:.3f}")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("Vorticity thickness delta_omega [m]")
    ax.set_title("2-D Planar Mixing Layer Growth")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # Panel B: Self-similar velocity profile collapse on L3
    ax = axes[1]
    ml3 = load_json("mixing_layer_L3")
    if ml3:
        ax.plot(ml3["eta_04"], ml3["u_norm_04"], "b-", lw=1.5, label="x = 0.4 m")
        ax.plot(ml3["eta_06"], ml3["u_norm_06"], "g--", lw=1.7, label="x = 0.6 m")
        ax.plot(ml3["eta_08"], ml3["u_norm_08"], "r:", lw=2.0, label="x = 0.8 m")
        # Error-function reference: 0.5*(1 + erf(sqrt(pi)*eta))
        etas = [-2.0 + 0.04 * i for i in range(101)]
        uerf = [0.5 * (1.0 + math.erf(math.sqrt(math.pi) * e)) for e in etas]
        ax.plot(etas, uerf, "k-", lw=1.0, alpha=0.6, label="0.5(1 + erf(sqrt(pi) eta))")
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlabel("eta = (y - y_0.5) / delta_omega")
    ax.set_ylabel("(u - U_2) / (U_1 - U_2)")
    ax.set_title("Self-Similar Profile Collapse (L3)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # Panel C: MMS 2nd-order convergence
    ax = axes[2]
    mms = load_json("mms")
    if mms:
        ax.loglog(mms["h"], mms["l2_err_k"], "bo-", lw=1.8, label=f"k-eq L2 (p={mms['order_k']:.2f})")
        ax.loglog(mms["h"], mms["l2_err_omega"], "rs-", lw=1.8, label=f"omega-eq L2 (p={mms['order_omega']:.2f})")
        h0 = mms["h"][0]
        ref_k = [mms["l2_err_k"][0] * (h / h0) ** 2 for h in mms["h"]]
        ax.loglog(mms["h"], ref_k, "k--", lw=1.0, alpha=0.6, label="O(h^2) slope")
    ax.set_xlabel("Grid spacing h")
    ax.set_ylabel("Operator L2 error")
    ax.set_title("MMS Spatial Convergence (SST Operator)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(PLOT_DIR, "mixing_layer_and_mms.png"), dpi=160)
    plt.close(fig)
    print(f"Wrote plots to {PLOT_DIR}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args()

    if args.plan:
        print("Cases:")
        for c in CASES:
            print(f"  {c['id']:25s} max_secs={c['max_secs']:4d} args={' '.join(c['args'])}")
        print("\nPre-declared pass bands:")
        for k, v in BANDS.items():
            print(f"  {k:30s}: {v}")
        return

    if args.build:
        run_build()
    if args.run:
        run_all_cases(args.only)
    if args.plot:
        gates = evaluate_gates()
        n_pass = sum(1 for g in gates if g["status"] == "PASS")
        n_fail = sum(1 for g in gates if g["status"] == "FAIL")
        n_wh = sum(1 for g in gates if g["status"] == "WITHHELD")
        print(f"\n=== GATE SUMMARY: {n_pass} PASS, {n_fail} FAIL, {n_wh} WITHHELD ===")
        for g in gates:
            print(f"  [{g['status']:8s}] {g['gate']:38s} val={g['value']:30s} band={g['band']}")
        os.makedirs(OUT_DIR, exist_ok=True)
        with open(os.path.join(OUT_DIR, "summary.json"), "w") as f:
            json.dump({"bands": BANDS, "gates": gates, "pass": n_pass, "fail": n_fail, "withheld": n_wh}, f, indent=2)
        make_plots()


if __name__ == "__main__":
    main()
