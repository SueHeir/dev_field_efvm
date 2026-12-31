#!/usr/bin/env python3
"""Sweep, gate, and plot harness for examples/bench_curved_ibm_heatflux/.

Validates isothermal ghost-cell IBM wall heat flux on a Mach 6-8 perfect-gas
circular cylinder across a 4-level grid ladder (R/dx in {10, 20, 40, 80}):

  Arm A (Kitamura et al. 2010, AIAA J 48(4):763-776 Sec. IV exact conditions):
    M_inf = 8.1, P_inf = 370.7 Pa, T_inf = 63.73 K, T_w = 300 K (T_0/T_w = 3.0),
    r = 20 mm, Re_r = 1.255e5, Pr = 0.72, gamma = 1.4, Sutherland air.
  Arm B (Warm-wall Klopfer-Yee-resolved Mach 6.0 cylinder):
    M_inf = 6.0, T_inf = 100 K, T_w = 550 K (T_0/T_w = 1.491, unclamped ghost),
    r = 20 mm, Re_r = 240 -> Re_cell = {24, 12, 6, 3} crossing Klopfer & Yee (1988)
    Re_cell <= 3 on L4 (R/dx = 80).

All pass bands below are fixed BEFORE running the solver and are NEVER widened.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import mac_host  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
MAC_RUN = Path.home() / "projects/fleet/bin/mac-run"
REF_JSON = HERE / "reference_table.json"
OUT_JSON_DIR = HERE / "out/json"
OUT_PROF_DIR = HERE / "out/profiles"
OUT_STAIR_DIR = HERE / "out/staircase"
PLOTS_DIR = HERE / "plots"

# ── Pre-declared pass bands (fixed before any solver run) ───────────────────
BANDS = {
    # Arm A: Kitamura et al. (2010) Sec. IV exact cold-wall Mach 8.1 cylinder
    "A1_sym_p_max": 0.02,
    "A1_sym_q_max": 0.05,
    "A2_p0_rel_rp": 0.05,
    "A3_q0_rel_fr": 0.15,
    "A3_q_grid_inc": 0.10,
    "A4_re_cell_max": 3.0,  # Klopfer & Yee (1988), AIAA 88-0233
    "A5_shoulder_q_rms": 0.12,
    "A5_marker_ripple_rms": 0.05,
    # Arm B: Warm-wall Klopfer-Yee-resolved Mach 6.0 cylinder (Re_r = 240)
    "B1_sym_p_max": 0.02,
    "B1_sym_q_max": 0.05,
    "B2_p0_rel_rp": 0.08,
    "B2_p_grid_inc": 0.03,
    "B3_re_cell_max": 3.0,  # Klopfer & Yee (1988), AIAA 88-0233
    "B4_marker_ripple_rms": 0.05,
    "B4_staircase_face_ripple_rms": 0.15,
    "B5_shoulder_p_rms": 0.08,
    "B5_shoulder_q_rms": 0.12,
    "B6_q_grid_inc": 0.10,
    "B6_q0_rel_fr": 0.25,
}

# 12-case matrix: two 4-level grid ladders + flux-scheme cross-checks at L3 (R/dx=40)
CASES = [
    # Arm A: Kitamura et al. (2010) exact cold-wall Mach 8.1
    {"tag": "kit_ausm_r10", "arm": "kitamura", "scheme": "ausm_fo", "r": 10, "cfl": 0.4, "min_ft": 8.0, "max_secs": 600},
    {"tag": "kit_ausm_r20", "arm": "kitamura", "scheme": "ausm_fo", "r": 20, "cfl": 0.4, "min_ft": 8.0, "max_secs": 600},
    {"tag": "kit_ausm_r40", "arm": "kitamura", "scheme": "ausm_fo", "r": 40, "cfl": 0.4, "min_ft": 8.0, "max_secs": 6000},
    {"tag": "kit_ausm_r80", "arm": "kitamura", "scheme": "ausm_fo", "r": 80, "cfl": 0.4, "min_ft": 8.0, "max_secs": 9000},
    {"tag": "kit_rusanov_r40", "arm": "kitamura", "scheme": "rusanov_fo", "r": 40, "cfl": 0.4, "min_ft": 8.0, "max_secs": 6000},
    {"tag": "kit_hllc_r40", "arm": "kitamura", "scheme": "hllc_fo", "r": 40, "cfl": 0.4, "min_ft": 8.0, "max_secs": 6000},
    # Arm B: Warm-wall Klopfer-Yee-resolved Mach 6.0 (Re_r = 240, T_w = 550 K)
    {"tag": "warm_ausm_r10", "arm": "warm", "scheme": "ausm_fo", "r": 10, "cfl": 0.4, "min_ft": 8.0, "max_secs": 600},
    {"tag": "warm_ausm_r20", "arm": "warm", "scheme": "ausm_fo", "r": 20, "cfl": 0.4, "min_ft": 8.0, "max_secs": 600},
    {"tag": "warm_ausm_r40", "arm": "warm", "scheme": "ausm_fo", "r": 40, "cfl": 0.4, "min_ft": 8.0, "max_secs": 6000},
    {"tag": "warm_ausm_r80", "arm": "warm", "scheme": "ausm_fo", "r": 80, "cfl": 0.4, "min_ft": 8.0, "max_secs": 72000},
    {"tag": "warm_rusanov_r40", "arm": "warm", "scheme": "rusanov_fo", "r": 40, "cfl": 0.4, "min_ft": 8.0, "max_secs": 6000},
    {"tag": "warm_hllc_r40", "arm": "warm", "scheme": "hllc_fo", "r": 40, "cfl": 0.4, "min_ft": 8.0, "max_secs": 6000},
]


def print_plan() -> None:
    print(f"bench_curved_ibm_heatflux: {len(CASES)} cases (two 4-level ladders + L3 flux cross-checks)")
    print(f"{'Tag':<18} {'Arm':<9} {'Scheme':<11} {'R/dx':>4} {'Cap[s]':>6}")
    for c in CASES:
        print(f"{c['tag']:<18} {c['arm']:<9} {c['scheme']:<11} {c['r']:>4} {c['max_secs']:>6}")
    print("\nPre-declared pass bands:")
    for k, v in BANDS.items():
        print(f"  {k:<30} <= {v}")


def build_macs() -> None:
    def _build_one(host: str) -> tuple[str, int, str]:
        cmd = [str(MAC_RUN), "--host", mac_host(host), "--", "cargo build --release --example bench_curved_ibm_heatflux"]
        p = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
        return host, p.returncode, p.stdout + "\n" + p.stderr

    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_build_one, h) for h in ("macos-arm64-a", "macos-arm64-b")]
        for fut in as_completed(futs):
            host, rc, out = fut.result()
            print(f"[build {host}] rc={rc}")
            if rc != 0:
                print(out[-2000:])
                sys.exit(rc)


def run_case(c: dict, host: str = "auto") -> tuple[str, int, str]:
    tag = c["tag"]
    rel_json = f"examples/bench_curved_ibm_heatflux/out/json/{tag}.json"
    rel_prof = f"examples/bench_curved_ibm_heatflux/out/profiles/{tag}.csv"
    rel_stair = f"examples/bench_curved_ibm_heatflux/out/staircase/{tag}.csv"
    bin_cmd = (
        f"target/release/examples/bench_curved_ibm_heatflux"
        f" --arm {c['arm']}"
        f" --cells-per-radius {c['r']}"
        f" --scheme {c['scheme']}"
        f" --cfl {c['cfl']}"
        f" --min-flowthroughs {c['min_ft']}"
        f" --max-secs {c['max_secs']}"
        f" --tag {tag}"
        f" --out-json {rel_json}"
        f" --out-profile-csv {rel_prof}"
        f" --out-staircase-csv {rel_stair}"
    )
    cmd = [
        str(MAC_RUN),
        "--host",
        mac_host(host),
        "--pull",
        rel_json,
        "--pull",
        rel_prof,
        "--pull",
        rel_stair,
        "--",
        bin_cmd,
    ]
    p = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
    return tag, p.returncode, p.stderr.strip().splitlines()[-3:] if p.stderr.strip() else []


def run_all(only: set[str] | None = None, host: str = "auto", workers: int = 4) -> None:
    OUT_JSON_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PROF_DIR.mkdir(parents=True, exist_ok=True)
    OUT_STAIR_DIR.mkdir(parents=True, exist_ok=True)
    selected = [c for c in CASES if only is None or c["tag"] in only]
    # Run finest cases first so slots stay loaded evenly
    selected.sort(key=lambda c: -c["r"])
    failures = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(run_case, c, host): c["tag"] for c in selected}
        for fut in as_completed(futs):
            tag, rc, tail = fut.result()
            print(f"[run {tag}] rc={rc}", flush=True)
            for line in tail:
                print(f"    {line}", flush=True)
            if rc != 0:
                failures.append((tag, rc))
    if failures:
        print(f"ERROR: failed cases: {failures}", flush=True)
        sys.exit(1)


def load_profile_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    rows = []
    with path.open() as f:
        for r in csv.DictReader(f):
            rows.append({k: float(v) for k, v in r.items()})
    return rows


def load_staircase_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    rows = []
    with path.open() as f:
        for r in csv.DictReader(f):
            rows.append(
                {
                    "theta_deg": float(r["theta_deg"]),
                    "face_dim": int(r["face_dim"]),
                    "q_face_wm2": float(r["q_face_wm2"]),
                    "q_face_over_q0": float(r["q_face_over_q0"]),
                    "t_fluid_k": float(r["t_fluid_k"]),
                    "t_solid_k": float(r["t_solid_k"]),
                }
            )
    return rows


def compute_shoulder_metrics(prof_rows: list[dict], ref_arm: dict) -> dict:
    ref_map = {int(r["theta_deg"]): r for r in ref_arm["profile_0_to_75_deg"]}
    p_errs = []
    q_errs = []
    q_bias_30_75 = []
    for r in prof_rows:
        deg = abs(int(round(r["theta_deg"])))
        if deg not in ref_map:
            continue
        ref = ref_map[deg]
        pr = r["p_over_p0"]
        qr = r["q_over_q0"]
        if math.isfinite(pr):
            p_errs.append(pr - ref["p_over_p0_newtonian"])
        if math.isfinite(qr):
            dq = qr - ref["q_over_q0_lees_krd"]
            q_errs.append(dq)
            if deg >= 30:
                q_bias_30_75.append(dq)
    return {
        "shoulder_p_rms": math.sqrt(sum(e * e for e in p_errs) / len(p_errs)) if p_errs else None,
        "shoulder_q_rms": math.sqrt(sum(e * e for e in q_errs) / len(q_errs)) if q_errs else None,
        "shoulder_q_bias_30_75": sum(q_bias_30_75) / len(q_bias_30_75) if q_bias_30_75 else None,
    }


def is_num(x) -> bool:
    return isinstance(x, (int, float)) and math.isfinite(x)


def evaluate_and_plot() -> None:
    ref = json.loads(REF_JSON.read_text())
    results: dict[str, dict] = {}
    profiles: dict[str, list[dict]] = {}
    stairs: dict[str, list[dict]] = {}

    for c in CASES:
        tag = c["tag"]
        jp = OUT_JSON_DIR / f"{tag}.json"
        if not jp.exists():
            raise FileNotFoundError(f"Missing result JSON: {jp}")
        d = json.loads(jp.read_text())
        prof = load_profile_csv(OUT_PROF_DIR / f"{tag}.csv")
        st = load_staircase_csv(OUT_STAIR_DIR / f"{tag}.csv")
        sh = compute_shoulder_metrics(prof, ref["arms"][c["arm"]])
        d.update(sh)
        results[tag] = d
        profiles[tag] = prof
        stairs[tag] = st

    # ── Gate evaluation (pre-declared bands, never relaxed) ─────────────────
    ref_a = ref["arms"]["kitamura"]["analytical"]
    ref_b = ref["arms"]["warm"]["analytical"]

    a80 = results["kit_ausm_r80"]
    a40 = results["kit_ausm_r40"]
    b80 = results["warm_ausm_r80"]
    b40 = results["warm_ausm_r40"]

    def rel_err(val, target):
        if is_num(val) and is_num(target) and abs(target) > 0:
            return abs(val - target) / abs(target)
        return None

    def grid_inc(v80, v40):
        if is_num(v80) and is_num(v40) and abs(v80) > 1e-12:
            return abs(v80 - v40) / abs(v80)
        return None

    a_p0_rel = rel_err(a80["p0_pa"], ref_a["p02_pa_rp"])
    a_q0_rel = rel_err(a80["q0_wm2"], ref_a["q0_fr_2d_wm2"])
    a_q_inc = grid_inc(a80["q0_wm2"], a40["q0_wm2"])

    b_p0_rel = rel_err(b80["p0_pa"], ref_b["p02_pa_rp"])
    b_p_inc = grid_inc(b80["p0_pa"], b40["p0_pa"])
    b_q0_rel = rel_err(b80["q0_wm2"], ref_b["q0_fr_2d_wm2"])
    b_q_inc = grid_inc(b80["q0_wm2"], b40["q0_wm2"])

    arm_a_gates = {
        "A1_steadiness_and_symmetry": {
            "pass": (
                a80["stop_reason"] == "steady"
                and is_num(a80["sym_p_max"])
                and a80["sym_p_max"] <= BANDS["A1_sym_p_max"]
                and is_num(a80["sym_q_max"])
                and a80["sym_q_max"] <= BANDS["A1_sym_q_max"]
            ),
            "measured": {
                "stop_reason": a80["stop_reason"],
                "sym_p_max": a80["sym_p_max"],
                "sym_q_max": a80["sym_q_max"],
            },
            "band": {"stop_reason": "steady", "sym_p_max": BANDS["A1_sym_p_max"], "sym_q_max": BANDS["A1_sym_q_max"]},
        },
        "A2_stagnation_pressure": {
            "pass": is_num(a_p0_rel) and a_p0_rel <= BANDS["A2_p0_rel_rp"],
            "measured": {"p0_pa": a80["p0_pa"], "rel_err_rp": a_p0_rel},
            "band": {"rel_err_rp": BANDS["A2_p0_rel_rp"]},
        },
        "A3_stagnation_heatflux_fr": {
            "pass": (
                is_num(a_q0_rel)
                and a_q0_rel <= BANDS["A3_q0_rel_fr"]
                and is_num(a_q_inc)
                and a_q_inc <= BANDS["A3_q_grid_inc"]
            ),
            "measured": {"q0_wm2": a80["q0_wm2"], "rel_err_fr": a_q0_rel, "grid_inc_40_80": a_q_inc},
            "band": {"rel_err_fr": BANDS["A3_q0_rel_fr"], "grid_inc_40_80": BANDS["A3_q_grid_inc"]},
        },
        "A4_klopfer_yee_re_cell": {
            "pass": is_num(a80["re_cell_inf"]) and a80["re_cell_inf"] <= BANDS["A4_re_cell_max"],
            "measured": {"re_cell_inf": a80["re_cell_inf"]},
            "band": {"re_cell_max": BANDS["A4_re_cell_max"]},
        },
        "A5_shoulder_expansion_and_ripple": {
            "pass": (
                is_num(a80["shoulder_q_rms"])
                and a80["shoulder_q_rms"] <= BANDS["A5_shoulder_q_rms"]
                and is_num(a80["marker_ripple_rms"])
                and a80["marker_ripple_rms"] <= BANDS["A5_marker_ripple_rms"]
            ),
            "measured": {
                "shoulder_q_rms": a80["shoulder_q_rms"],
                "marker_ripple_rms": a80["marker_ripple_rms"],
            },
            "band": {
                "shoulder_q_rms": BANDS["A5_shoulder_q_rms"],
                "marker_ripple_rms": BANDS["A5_marker_ripple_rms"],
            },
        },
    }

    arm_b_gates = {
        "B1_steadiness_and_symmetry": {
            "pass": (
                b80["stop_reason"] == "steady"
                and is_num(b80["sym_p_max"])
                and b80["sym_p_max"] <= BANDS["B1_sym_p_max"]
                and is_num(b80["sym_q_max"])
                and b80["sym_q_max"] <= BANDS["B1_sym_q_max"]
                and b80["clamped_ghosts"] == 0
            ),
            "measured": {
                "stop_reason": b80["stop_reason"],
                "sym_p_max": b80["sym_p_max"],
                "sym_q_max": b80["sym_q_max"],
                "clamped_ghosts": b80["clamped_ghosts"],
            },
            "band": {
                "stop_reason": "steady",
                "sym_p_max": BANDS["B1_sym_p_max"],
                "sym_q_max": BANDS["B1_sym_q_max"],
                "clamped_ghosts": 0,
            },
        },
        "B2_stagnation_pressure": {
            "pass": (
                is_num(b_p0_rel)
                and b_p0_rel <= BANDS["B2_p0_rel_rp"]
                and is_num(b_p_inc)
                and b_p_inc <= BANDS["B2_p_grid_inc"]
            ),
            "measured": {"p0_pa": b80["p0_pa"], "rel_err_rp": b_p0_rel, "grid_inc_40_80": b_p_inc},
            "band": {"rel_err_rp": BANDS["B2_p0_rel_rp"], "grid_inc_40_80": BANDS["B2_p_grid_inc"]},
        },
        "B3_klopfer_yee_re_cell": {
            "pass": is_num(b80["re_cell_inf"]) and b80["re_cell_inf"] <= BANDS["B3_re_cell_max"],
            "measured": {"re_cell_inf": b80["re_cell_inf"]},
            "band": {"re_cell_max": BANDS["B3_re_cell_max"]},
        },
        "B4_staircase_ripple": {
            "pass": (
                is_num(b80["marker_ripple_rms"])
                and b80["marker_ripple_rms"] <= BANDS["B4_marker_ripple_rms"]
                and is_num(b80["staircase_face_ripple_rms"])
                and b80["staircase_face_ripple_rms"] <= BANDS["B4_staircase_face_ripple_rms"]
            ),
            "measured": {
                "marker_ripple_rms": b80["marker_ripple_rms"],
                "staircase_face_ripple_rms": b80["staircase_face_ripple_rms"],
            },
            "band": {
                "marker_ripple_rms": BANDS["B4_marker_ripple_rms"],
                "staircase_face_ripple_rms": BANDS["B4_staircase_face_ripple_rms"],
            },
        },
        "B5_shoulder_expansion_profile": {
            "pass": (
                is_num(b80["shoulder_p_rms"])
                and b80["shoulder_p_rms"] <= BANDS["B5_shoulder_p_rms"]
                and is_num(b80["shoulder_q_rms"])
                and b80["shoulder_q_rms"] <= BANDS["B5_shoulder_q_rms"]
            ),
            "measured": {
                "shoulder_p_rms": b80["shoulder_p_rms"],
                "shoulder_q_rms": b80["shoulder_q_rms"],
                "shoulder_q_bias_30_75": b80["shoulder_q_bias_30_75"],
            },
            "band": {
                "shoulder_p_rms": BANDS["B5_shoulder_p_rms"],
                "shoulder_q_rms": BANDS["B5_shoulder_q_rms"],
            },
        },
        "B6_stagnation_heatflux_and_grid_conv": {
            "pass": (
                is_num(b_q_inc)
                and b_q_inc <= BANDS["B6_q_grid_inc"]
                and is_num(b_q0_rel)
                and b_q0_rel <= BANDS["B6_q0_rel_fr"]
            ),
            "measured": {"q0_wm2": b80["q0_wm2"], "rel_err_fr": b_q0_rel, "grid_inc_40_80": b_q_inc},
            "band": {"rel_err_fr": BANDS["B6_q0_rel_fr"], "grid_inc_40_80": BANDS["B6_q_grid_inc"]},
        },
    }

    n_a_pass = sum(1 for g in arm_a_gates.values() if g["pass"])
    n_b_pass = sum(1 for g in arm_b_gates.values() if g["pass"])
    summary = {
        "n_cases": len(CASES),
        "n_gates_total": len(arm_a_gates) + len(arm_b_gates),
        "n_gates_pass": n_a_pass + n_b_pass,
        "n_gates_fail": (len(arm_a_gates) - n_a_pass) + (len(arm_b_gates) - n_b_pass),
        "arm_a": {
            "n_gates": len(arm_a_gates),
            "n_pass": n_a_pass,
            "n_fail": len(arm_a_gates) - n_a_pass,
            "gates": arm_a_gates,
        },
        "arm_b": {
            "n_gates": len(arm_b_gates),
            "n_pass": n_b_pass,
            "n_fail": len(arm_b_gates) - n_b_pass,
            "gates": arm_b_gates,
        },
        "bands": BANDS,
        "cases": results,
    }
    summary_path = OUT_JSON_DIR / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote {summary_path}")
    print(f"Arm A (Kitamura M=8.1 cold wall): {n_a_pass}/{len(arm_a_gates)} PASS")
    for k, g in arm_a_gates.items():
        print(f"  [{'PASS' if g['pass'] else 'FAIL'}] {k}: {g['measured']}")
    print(f"Arm B (Warm M=6.0 Klopfer-Yee):   {n_b_pass}/{len(arm_b_gates)} PASS")
    for k, g in arm_b_gates.items():
        print(f"  [{'PASS' if g['pass'] else 'FAIL'}] {k}: {g['measured']}")

    # ── Plots ───────────────────────────────────────────────────────────────
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.3})

    # Plot 1: Staircase ripple (Arm B)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    st80 = stairs["warm_ausm_r80"]
    pr80 = profiles["warm_ausm_r80"]
    if st80:
        x_faces = [s for s in st80 if s["face_dim"] == 0 and math.isfinite(s["q_face_over_q0"])]
        y_faces = [s for s in st80 if s["face_dim"] == 1 and math.isfinite(s["q_face_over_q0"])]
        ax1.scatter(
            [s["theta_deg"] for s in x_faces],
            [s["q_face_over_q0"] for s in x_faces],
            s=14, alpha=0.75, color="#1f77b4", label="Staircase x-faces (n_x)",
        )
        ax1.scatter(
            [s["theta_deg"] for s in y_faces],
            [s["q_face_over_q0"] for s in y_faces],
            s=14, alpha=0.75, color="#d62728", marker="^", label="Staircase y-faces (n_y)",
        )
    if pr80:
        ax1.plot(
            [r["theta_deg"] for r in pr80],
            [r["q_over_q0"] for r in pr80],
            color="black", lw=1.6, label="Marker q(theta)/q0 (1.5 dx)",
        )
    ax1.set_xlabel("Angle from stagnation, theta [deg]")
    ax1.set_ylabel("q / q0")
    ax1.set_title("Arm B (M=6, R/dx=80): Staircase Face Sawtooth vs Marker Profile")
    ax1.set_xlim(-75, 75)
    ax1.legend(loc="upper right", fontsize=8)

    r_vals = [10, 20, 40, 80]
    m_rip = [results[f"warm_ausm_r{r}"]["marker_ripple_rms"] for r in r_vals]
    s_rip = [results[f"warm_ausm_r{r}"]["staircase_face_ripple_rms"] for r in r_vals]
    ax2.loglog(r_vals, [v if is_num(v) else np.nan for v in m_rip], "o-", color="#2ca02c", lw=1.8, label="Marker ripple RMS")
    ax2.loglog(r_vals, [v if is_num(v) else np.nan for v in s_rip], "s-", color="#d62728", lw=1.8, label="Staircase-face ripple RMS")
    ax2.axhline(BANDS["B4_marker_ripple_rms"], color="#2ca02c", ls="--", lw=1.1, label=f"Band B4 marker <= {BANDS['B4_marker_ripple_rms']}")
    ax2.axhline(BANDS["B4_staircase_face_ripple_rms"], color="#d62728", ls="--", lw=1.1, label=f"Band B4 face <= {BANDS['B4_staircase_face_ripple_rms']}")
    ax2.set_xticks(r_vals)
    ax2.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax2.set_xlabel("Grid resolution, R / dx")
    ax2.set_ylabel("Normalized angular ripple RMS ( / q0 )")
    ax2.set_title("Arm B: Staircase Ripple Across 4-Level Grid Ladder")
    ax2.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "staircase_ripple.png", dpi=160)
    plt.close(fig)

    # Plot 2: Shoulder-expansion error (p/p0 and q/q0 vs analytical)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ref_prof_b = ref["arms"]["warm"]["profile_0_to_75_deg"]
    th_ref = [r["theta_deg"] for r in ref_prof_b]
    th_ref_full = [-t for t in reversed(th_ref[1:])] + th_ref
    p_ref_full = [r["p_over_p0_newtonian"] for r in reversed(ref_prof_b[1:])] + [r["p_over_p0_newtonian"] for r in ref_prof_b]
    q_ref_full = [r["q_over_q0_lees_krd"] for r in reversed(ref_prof_b[1:])] + [r["q_over_q0_lees_krd"] for r in ref_prof_b]

    ax1.plot(th_ref_full, p_ref_full, "k--", lw=1.6, label="Modified Newtonian")
    ax2.plot(th_ref_full, q_ref_full, "k--", lw=1.6, label="Lees (1956) / KRD (1959)")

    colors = {10: "#9467bd", 20: "#1f77b4", 40: "#ff7f0e", 80: "#2ca02c"}
    for r in r_vals:
        pr = profiles[f"warm_ausm_r{r}"]
        if pr:
            ax1.plot([x["theta_deg"] for x in pr], [x["p_over_p0"] for x in pr], color=colors[r], lw=1.3, label=f"AUSM+-up R/dx={r}")
            ax2.plot([x["theta_deg"] for x in pr], [x["q_over_q0"] for x in pr], color=colors[r], lw=1.3, label=f"AUSM+-up R/dx={r}")
    for tag, lbl, col in [("warm_rusanov_r40", "Rusanov R/dx=40", "#8c564b"), ("warm_hllc_r40", "HLLC R/dx=40", "#d62728")]:
        pr = profiles[tag]
        if pr:
            ax2.plot([x["theta_deg"] for x in pr], [x["q_over_q0"] for x in pr], color=col, lw=1.1, ls=":", label=lbl)

    ax1.set_xlabel("Angle from stagnation, theta [deg]")
    ax1.set_ylabel("p(theta) / p0")
    ax1.set_title("Arm B: Forebody & Shoulder Pressure vs Modified Newtonian")
    ax1.set_xlim(-75, 75)
    ax1.legend(loc="upper right", fontsize=8)

    ax2.set_xlabel("Angle from stagnation, theta [deg]")
    ax2.set_ylabel("q(theta) / q0")
    ax2.set_title("Arm B: Forebody & Shoulder Heating vs Lees / KRD")
    ax2.set_xlim(-75, 75)
    ax2.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "shoulder_expansion.png", dpi=160)
    plt.close(fig)

    # Plot 3: Grid ladder convergence vs Klopfer-Yee Re_cell and Arm A vs Arm B
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    re_cells_b = [results[f"warm_ausm_r{r}"]["re_cell_inf"] for r in r_vals]
    q_ratio_b = [
        results[f"warm_ausm_r{r}"]["q0_wm2"] / ref_b["q0_fr_2d_wm2"]
        if is_num(results[f"warm_ausm_r{r}"]["q0_wm2"])
        else np.nan
        for r in r_vals
    ]
    ax1.semilogx(re_cells_b, q_ratio_b, "o-", color="#1f77b4", lw=2.0, markersize=7, label="Arm B: AUSM+-up (M=6, Tw=550K)")
    for r, rc_val, qr_val in zip(r_vals, re_cells_b, q_ratio_b):
        if math.isfinite(qr_val):
            d_r = results[f"warm_ausm_r{r}"]
            lbl = f"R/dx={r}"
            if d_r["stop_reason"] == "wall_cap":
                lbl += f"\n(cap {d_r['flowthroughs']:.1f} FT)"
            xytext = (-62, -16) if r == 80 else (6, 6)
            ax1.annotate(lbl, (rc_val, qr_val), textcoords="offset points", xytext=xytext, fontsize=7.5)
    ax1.axvline(3.0, color="#d62728", ls="--", lw=1.4, label="Klopfer & Yee (1988): Re_cell = 3")
    ax1.axhspan(1.0 - BANDS["B6_q0_rel_fr"], 1.0 + BANDS["B6_q0_rel_fr"], color="#2ca02c", alpha=0.14, label="Band B6: q0/q_FR in 1 +/- 0.25")
    ax1.axhline(1.0, color="black", ls=":", lw=1.2)
    ax1.invert_xaxis()
    ax1.set_xlabel("Wall cell Reynolds number, Re_cell = Re_r / (R/dx)")
    ax1.set_ylabel("Stagnation heat flux ratio, q0 / q_FR")
    ax1.set_title("Arm B: Convergence Across Klopfer & Yee Re_cell Criterion")
    ax1.legend(loc="best", fontsize=8)

    # Panel 2: Arm A (Kitamura M=8.1) vs Arm B (Warm M=6.0) summary bars of Re_cell & ghost rho jump
    labels = ["Kitamura L4\n(M=8.1, Tw=300K)", "Kitamura Rusanov L3\n(M=8.1, Tw=300K)", "Warm L4\n(M=6.0, Tw=550K)"]
    keys = ["kit_ausm_r80", "kit_rusanov_r40", "warm_ausm_r80"]
    x_pos = np.arange(len(labels))
    re_vals = [results[k]["re_cell_inf"] for k in keys]
    rho_vals = [results[k]["max_ghost_rho_ratio"] if is_num(results[k]["max_ghost_rho_ratio"]) else 0.0 for k in keys]
    w = 0.35
    ax2.bar(x_pos - w / 2, re_vals, width=w, color="#1f77b4", label="Re_cell (Klopfer-Yee <= 3)")
    ax2.bar(x_pos + w / 2, rho_vals, width=w, color="#ff7f0e", label="Max ghost rho_g / rho_i")
    ax2.set_yscale("log")
    ax2.axhline(3.0, color="#d62728", ls="--", lw=1.2, label="Re_cell = 3 threshold")
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(labels, fontsize=8)
    ax2.set_ylabel("Value (log scale)")
    ax2.set_title("Arm A vs Arm B: Cell-Reynolds & Ghost-Density Regimes")
    ax2.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "grid_ladder_and_re_cell.png", dpi=160)
    plt.close(fig)

    print(f"Wrote 3 plots to {PLOTS_DIR}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--only", type=str, default=None, help="Comma-separated case tags")
    ap.add_argument("--host", type=str, default="auto", help="mac-run host, or auto")
    ap.add_argument("--workers", type=int, default=4, help="Max concurrent mac-run jobs")
    ap.add_argument("--plot", action="store_true")
    args = ap.parse_args()

    if args.plan:
        print_plan()
    if args.build:
        build_macs()
    if args.run:
        only = set(args.only.split(",")) if args.only else None
        run_all(only, host=args.host, workers=args.workers)
    if args.plot:
        evaluate_and_plot()
    if not (args.plan or args.build or args.run or args.plot):
        ap.print_help()


if __name__ == "__main__":
    main()
