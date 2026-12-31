#!/usr/bin/env python3
"""Sweep driver, grader, and plotter for bench_thermally_perfect_cylinder.

Compares thermally-perfect NASA-9 dry air (NASA/TP-2002-211556, p. 284,
`ThermallyPerfectGasPlugin::air()`) against calorically-perfect air
(`IdealGasPlugin`, gamma = 1.4) on a 2-D hypersonic cold-wall cylinder at
Wieting (1987, NASA TM-100484) Run 37 conditions (M_inf = 6.47,
P_inf = 648.11 Pa, T_inf = 241.50 K, T_w = 294.44 K, R = 0.0381 m) on top of
the fixed `field_efvm_ibm::IsothermalGhostCellIbmPlugin`.

Case matrix (10 cases = 5 Thermally-Perfect + 5 Calorically-Perfect controls):
  - Multi-resolution AUSM+-up 1st-order ladder: R/dx = 10, 20, 40, 80
  - Flux-scheme cross-check at R/dx = 40: Rusanov 1st-order

Usage:
  python3 examples/bench_thermally_perfect_cylinder/sweep.py --plan
  python3 examples/bench_thermally_perfect_cylinder/sweep.py --build
  python3 examples/bench_thermally_perfect_cylinder/sweep.py --run [--filter SUBSTR] [--workers N]
  python3 examples/bench_thermally_perfect_cylinder/sweep.py --grade
  uv run --with matplotlib --with numpy python3 examples/bench_thermally_perfect_cylinder/sweep.py --plot
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import mac_host  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MAC_RUN = Path.home() / "projects/fleet/bin/mac-run"
WIETING_REF = REPO / "examples/bench_wieting_cylinder/reference_table.json"
OUT_DIR = HERE / "out"
JSON_DIR = OUT_DIR / "json"
PROF_DIR = OUT_DIR / "profiles"
STAG_DIR = OUT_DIR / "stagline"
LOG_DIR = OUT_DIR / "log"
PLOTS_DIR = HERE / "plots"

# Seconds. Only a safety net against a run that hangs: a case should end by being steady or
# at its `max_steps`, so that its verdict does not depend on the speed of the machine.
MAX_SECS = 340000

# The steadiness test: length of its window, and when a run counts as never settling.
STEADY_WINDOW_FT = 5.0
MAX_FLOWTHROUGHS = 100.0

# Pre-declared 10-case matrix (5 TP + 5 CP control).
CASES = [
    # Thermally-perfect NASA-9 dry air
    {"tag": "tp_ausm_r10", "eos": "tp", "scheme": "ausm_fo", "r_cells": 10, "cfl": 0.4, "min_ft": 8.0, "max_steps": 60000, "max_secs": MAX_SECS, "sample_every": 100},
    {"tag": "tp_ausm_r20", "eos": "tp", "scheme": "ausm_fo", "r_cells": 20, "cfl": 0.4, "min_ft": 8.0, "max_steps": 100000, "max_secs": MAX_SECS, "sample_every": 150},
    {"tag": "tp_ausm_r40", "eos": "tp", "scheme": "ausm_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "tp_ausm_r80", "eos": "tp", "scheme": "ausm_fo", "r_cells": 80, "cfl": 0.4, "min_ft": 8.0, "max_steps": 250000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "tp_rusanov_r40", "eos": "tp", "scheme": "rusanov_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    # Calorically-perfect ideal-gas control (gamma = 1.4)
    {"tag": "cp_ausm_r10", "eos": "cp", "scheme": "ausm_fo", "r_cells": 10, "cfl": 0.4, "min_ft": 8.0, "max_steps": 60000, "max_secs": MAX_SECS, "sample_every": 100},
    {"tag": "cp_ausm_r20", "eos": "cp", "scheme": "ausm_fo", "r_cells": 20, "cfl": 0.4, "min_ft": 8.0, "max_steps": 100000, "max_secs": MAX_SECS, "sample_every": 150},
    {"tag": "cp_ausm_r40", "eos": "cp", "scheme": "ausm_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "cp_ausm_r80", "eos": "cp", "scheme": "ausm_fo", "r_cells": 80, "cfl": 0.4, "min_ft": 8.0, "max_steps": 250000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "cp_rusanov_r40", "eos": "cp", "scheme": "rusanov_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
]

# Pre-declared pass bands (fixed before running the solver; never widened).
BANDS = {
    "G1_sym_p_max": 0.02,
    "G1_clamped_max": 0,
    "G2_t0_rel_err": 0.03,
    "G2_t0_ratio_lo": 0.86,
    "G2_t0_ratio_hi": 0.92,
    "G3_standoff_ratio_lo": 0.80,
    "G3_standoff_ratio_hi": 0.95,
    "G4_p0_rel_err": 0.05,
    "G4_p_norm_rms_clean": 0.08,
    "G4_p0_grid_inc": 0.03,
    "G5_q0_ratio_lo": 0.88,
    "G5_q0_ratio_hi": 1.12,
    "G6_q0_rel_fr": 0.15,
    "G6_q0_rel_tm": 0.30,
    "G6_q0_grid_inc": 0.10,
    "G6_q_norm_rms": 0.12,
}


def cmd_plan() -> None:
    print("bench_thermally_perfect_cylinder — NASA-9 TP Air vs CP Air on Mach 6.47 Cold-Wall Cylinder")
    print(f"\nCases ({len(CASES)} total):")
    for c in CASES:
        nx = int(round(2.3 * c["r_cells"]))
        ny = int(round(5.0 * c["r_cells"]))
        print(
            f"  {c['tag']:16s} eos={c['eos']:2s} scheme={c['scheme']:10s} "
            f"R/dx={c['r_cells']:2d} mesh={nx:3d}x{ny:3d} cfl={c['cfl']} cap={c['max_secs']}s"
        )
    print("\nPre-declared pass bands:")
    for k, v in BANDS.items():
        print(f"  {k:24s} : {v}")


def cmd_build() -> None:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    procs = []
    for host in ("macos-arm64-a", "macos-arm64-b"):
        log_path = LOG_DIR / f"build_{host}.log"
        lf = log_path.open("w")
        p = subprocess.Popen(
            [str(MAC_RUN), "--host", mac_host(host), "--", "cargo build --release --example bench_thermally_perfect_cylinder"],
            cwd=REPO,
            stdout=lf,
            stderr=subprocess.STDOUT,
        )
        procs.append((host, p, lf, log_path))
    bad = 0
    for host, p, lf, log_path in procs:
        rc = p.wait()
        lf.close()
        print(f"[build {host}] rc={rc} log={log_path.relative_to(REPO)}")
        if rc != 0:
            bad += 1
            tail = log_path.read_text().splitlines()[-30:]
            print("\n".join(tail))
    if bad == len(procs):
        sys.exit(1)


def run_one_case(case: dict, host: str = "auto") -> tuple[str, int]:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)
    STAG_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    tag = case["tag"]
    rel_json = f"examples/bench_thermally_perfect_cylinder/out/json/{tag}.json"
    rel_prof = f"examples/bench_thermally_perfect_cylinder/out/profiles/{tag}.csv"
    rel_stag = f"examples/bench_thermally_perfect_cylinder/out/stagline/{tag}.csv"
    log_path = LOG_DIR / f"{tag}.log"

    inner = (
        f"target/release/examples/bench_thermally_perfect_cylinder "
        f"--eos {case['eos']} "
        f"--cells-per-radius {case['r_cells']} "
        f"--scheme {case['scheme']} "
        f"--cfl {case['cfl']} "
        f"--min-flowthroughs {case['min_ft']} "
        f"--max-steps {case['max_steps']} "
        f"--max-secs {case['max_secs']} "
        f"--steady-window-ft {STEADY_WINDOW_FT} --max-flowthroughs {MAX_FLOWTHROUGHS} "
        f"--sample-every {case['sample_every']} "
        f"--tag {tag} "
        f"--out-json {rel_json} "
        f"--out-profile-csv {rel_prof} "
        f"--out-stagline-csv {rel_stag}"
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
        rel_stag,
        "--",
        inner,
    ]
    with log_path.open("w") as lf:
        p = subprocess.run(cmd, cwd=REPO, stdout=lf, stderr=subprocess.STDOUT)
    print(f"[run {tag:16s}] host={host} rc={p.returncode}")
    if p.returncode != 0:
        tail = log_path.read_text().splitlines()[-15:]
        print("\n".join(f"  {line}" for line in tail))
    return tag, p.returncode


def cmd_run(filter_str: str | None, workers: int, host: str) -> None:
    selected = [c for c in CASES if not filter_str or filter_str in c["tag"]]
    if not selected:
        print(f"No cases matched filter {filter_str!r}")
        sys.exit(1)

    print(f"Running {len(selected)} case(s) with workers={workers}, host={host}...")
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {}
        for idx, c in enumerate(selected):
            # Alternate macos-arm64-a / macos-arm64-b if host == "split", else use requested host.
            h = ("macos-arm64-a" if idx % 2 == 0 else "macos-arm64-b") if host == "split" else host
            futs[ex.submit(run_one_case, c, h)] = c["tag"]
        for fut in concurrent.futures.as_completed(futs):
            tag, rc = fut.result()
            if rc != 0:
                failures.append((tag, rc))
    if failures:
        print(f"FAILURES: {failures}")
        sys.exit(1)


def load_profile_csv(path: Path) -> dict[float, dict[str, float]]:
    out: dict[float, dict[str, float]] = {}
    with path.open() as f:
        for row in csv.DictReader(f):
            th = float(row["theta_deg"])
            out[th] = {k: float(v) for k, v in row.items() if k != "theta_deg"}
    return out


def interp_profile(prof: dict[float, dict[str, float]], theta: float, key: str) -> float:
    th_lo = math.floor(theta)
    th_hi = math.ceil(theta)
    if th_lo in prof and th_hi in prof:
        if th_lo == th_hi:
            return prof[float(th_lo)][key]
        frac = (theta - th_lo) / (th_hi - th_lo)
        return (1.0 - frac) * prof[float(th_lo)][key] + frac * prof[float(th_hi)][key]
    return float("nan")


def profile_rms_vs_wieting(prof_path: Path, ref_rows: list[dict]) -> tuple[float, float, float]:
    prof = load_profile_csv(prof_path)
    p_sq_clean, p_sq_all, q_sq = [], [], []
    for row in ref_rows:
        th = row["theta_deg"]
        if row["p_p0"] is not None:
            sim_p = interp_profile(prof, th, "p_over_p0_sim")
            if math.isfinite(sim_p):
                err2 = (sim_p - row["p_p0"]) ** 2
                p_sq_all.append(err2)
                if not row["pressure_anomalous"]:
                    p_sq_clean.append(err2)
        if row["q_q0_cw"] is not None:
            sim_q = interp_profile(prof, th, "q_over_q0_sim")
            if math.isfinite(sim_q):
                q_sq.append((sim_q - row["q_q0_cw"]) ** 2)
    rms_p_clean = math.sqrt(sum(p_sq_clean) / len(p_sq_clean)) if p_sq_clean else float("nan")
    rms_p_all = math.sqrt(sum(p_sq_all) / len(p_sq_all)) if p_sq_all else float("nan")
    rms_q = math.sqrt(sum(q_sq) / len(q_sq)) if q_sq else float("nan")
    return rms_p_clean, rms_p_all, rms_q


def grade_all() -> dict:
    ref_data = json.loads(WIETING_REF.read_text())
    r37_rows = ref_data["run37_table"]
    q0_tm = ref_data["normalization_tm"]["q0_wm2"]
    p0_tm = ref_data["normalization_tm"]["p0_pa"]

    records: dict[str, dict] = {}
    for c in CASES:
        tag = c["tag"]
        jp = JSON_DIR / f"{tag}.json"
        if not jp.exists():
            continue
        rec = json.loads(jp.read_text())
        pp = PROF_DIR / f"{tag}.csv"
        lost = rec["stop_reason"] == "non_finite"
        if lost:  # It has no results: every comparison with NaN fails its gate.
            rec = {k: float("nan") if v is None else v for k, v in rec.items()}
        if pp.exists() and not lost:
            rms_p_clean, rms_p_all, rms_q = profile_rms_vs_wieting(pp, r37_rows)
        else:
            rms_p_clean = rms_p_all = rms_q = float("nan")
        rec["p_norm_rms_clean"] = rms_p_clean
        rec["p_norm_rms_all"] = rms_p_all
        rec["q_norm_rms"] = rms_q
        rec["t_stag_rel_err"] = abs(rec["t_stag_peak_k"] - rec["ref_t0_k"]) / rec["ref_t0_k"]
        rec["p0_rel_err_ref"] = abs(rec["p0_pa"] - rec["ref_p02_pa"]) / rec["ref_p02_pa"]
        rec["p0_rel_err_tm"] = abs(rec["p0_pa"] - p0_tm) / p0_tm
        rec["q0_rel_err_fr"] = abs(rec["q0_wm2"] - rec["ref_q0_fr_wm2"]) / rec["ref_q0_fr_wm2"]
        rec["q0_rel_err_tm"] = abs(rec["q0_wm2"] - q0_tm) / q0_tm
        records[tag] = rec

    def pair_metrics(tp_tag: str, cp_tag: str) -> dict | None:
        if tp_tag not in records or cp_tag not in records:
            return None
        tp, cp = records[tp_tag], records[cp_tag]
        return {
            "t_stag_ratio": tp["t_stag_peak_k"] / cp["t_stag_peak_k"],
            "standoff_midrho_ratio": tp["standoff_midrho_over_r"] / cp["standoff_midrho_over_r"],
            "standoff_grad_ratio": tp["standoff_grad_over_r"] / cp["standoff_grad_over_r"],
            "p0_ratio": tp["p0_pa"] / cp["p0_pa"],
            "q0_ratio": tp["q0_wm2"] / cp["q0_wm2"],
            "q_wall_ratio": tp["q_total_wall_w"] / cp["q_total_wall_w"]
            if tp["q_total_wall_w"] and cp["q_total_wall_w"]
            else None,
        }

    pairs = {
        "r10": pair_metrics("tp_ausm_r10", "cp_ausm_r10"),
        "r20": pair_metrics("tp_ausm_r20", "cp_ausm_r20"),
        "r40": pair_metrics("tp_ausm_r40", "cp_ausm_r40"),
        "r80": pair_metrics("tp_ausm_r80", "cp_ausm_r80"),
        "rusanov_r40": pair_metrics("tp_rusanov_r40", "cp_rusanov_r40"),
    }

    grid_conv = {}
    for prefix in ("tp", "cp"):
        t40, t80 = f"{prefix}_ausm_r40", f"{prefix}_ausm_r80"
        if t40 in records and t80 in records:
            r40, r80 = records[t40], records[t80]
            grid_conv[prefix] = {
                "p0_inc_40_80": abs(r80["p0_pa"] - r40["p0_pa"]) / abs(r80["p0_pa"]),
                "q0_inc_40_80": abs(r80["q0_wm2"] - r40["q0_wm2"]) / abs(r80["q0_wm2"]),
                "t_stag_inc_40_80": abs(r80["t_stag_peak_k"] - r40["t_stag_peak_k"]) / abs(r80["t_stag_peak_k"]),
                "standoff_inc_40_80": abs(r80["standoff_midrho_over_r"] - r40["standoff_midrho_over_r"]) / abs(r80["standoff_midrho_over_r"]),
            }

    # Evaluate the 7 pre-declared gates.
    gates: dict[str, dict] = {}
    tp80 = records.get("tp_ausm_r80")
    cp80 = records.get("cp_ausm_r80")
    tp40 = records.get("tp_ausm_r40")
    cp40 = records.get("cp_ausm_r40")
    tp_rus = records.get("tp_rusanov_r40")
    cp_rus = records.get("cp_rusanov_r40")

    if tp80 and cp80:
        p80 = pairs["r80"]
        p40 = pairs["r40"]
        gc_tp = grid_conv.get("tp", {})

        # G1: Steadiness, symmetry, and zero ghost clamping on both r80 runs
        g1_ok = (
            tp80["stop_reason"] == "steady"
            and cp80["stop_reason"] == "steady"
            and tp80["sym_p_max"] <= BANDS["G1_sym_p_max"]
            and cp80["sym_p_max"] <= BANDS["G1_sym_p_max"]
            and tp80["ghost_clamped_count"] <= BANDS["G1_clamped_max"]
            and cp80["ghost_clamped_count"] <= BANDS["G1_clamped_max"]
        )
        gates["G1_steadiness_symmetry_and_hygiene"] = {
            "verdict": "PASS" if g1_ok else "FAIL",
            "tp_stop": tp80["stop_reason"],
            "cp_stop": cp80["stop_reason"],
            "tp_sym_p_max": tp80["sym_p_max"],
            "cp_sym_p_max": cp80["sym_p_max"],
            "tp_clamped": tp80["ghost_clamped_count"],
            "cp_clamped": cp80["ghost_clamped_count"],
        }

        # G2: Stagnation temperature accuracy and TP-vs-CP vibrational cooling shift
        g2_ok = (
            tp80["t_stag_rel_err"] <= BANDS["G2_t0_rel_err"]
            and cp80["t_stag_rel_err"] <= BANDS["G2_t0_rel_err"]
            and BANDS["G2_t0_ratio_lo"] <= p80["t_stag_ratio"] <= BANDS["G2_t0_ratio_hi"]
        )
        gates["G2_stagnation_temperature_tp_and_shift"] = {
            "verdict": "PASS" if g2_ok else "FAIL",
            "tp_t_stag_k": tp80["t_stag_peak_k"],
            "tp_ref_t0_k": tp80["ref_t0_k"],
            "tp_rel_err": tp80["t_stag_rel_err"],
            "cp_t_stag_k": cp80["t_stag_peak_k"],
            "cp_ref_t0_k": cp80["ref_t0_k"],
            "cp_rel_err": cp80["t_stag_rel_err"],
            "tp_over_cp_ratio": p80["t_stag_ratio"],
        }

        # G3: Bow-shock standoff compression (TP < CP at r40 and r80, ratio in [0.80, 0.95])
        g3_ok = (
            p40 is not None
            and p40["standoff_midrho_ratio"] < 1.0
            and BANDS["G3_standoff_ratio_lo"] <= p80["standoff_midrho_ratio"] <= BANDS["G3_standoff_ratio_hi"]
        )
        gates["G3_bow_shock_standoff_compression"] = {
            "verdict": "PASS" if g3_ok else "FAIL",
            "tp_standoff_r80": tp80["standoff_midrho_over_r"],
            "cp_standoff_r80": cp80["standoff_midrho_over_r"],
            "ratio_r80": p80["standoff_midrho_ratio"],
            "ratio_r40": p40["standoff_midrho_ratio"] if p40 else None,
        }

        # G4: Stagnation pressure, TP > CP, clean Wieting profile RMS, and grid increment
        p_inc = gc_tp.get("p0_inc_40_80", float("nan"))
        g4_ok = (
            tp80["p0_rel_err_ref"] <= BANDS["G4_p0_rel_err"]
            and tp80["p0_pa"] > cp80["p0_pa"]
            and tp80["p_norm_rms_clean"] <= BANDS["G4_p_norm_rms_clean"]
            and p_inc <= BANDS["G4_p0_grid_inc"]
        )
        gates["G4_stagnation_pressure_and_profile"] = {
            "verdict": "PASS" if g4_ok else "FAIL",
            "tp_p0_pa": tp80["p0_pa"],
            "tp_ref_p02_pa": tp80["ref_p02_pa"],
            "tp_p0_rel_err": tp80["p0_rel_err_ref"],
            "cp_p0_pa": cp80["p0_pa"],
            "tp_p_norm_rms_clean": tp80["p_norm_rms_clean"],
            "tp_p0_inc_40_80": p_inc,
        }

        # G5: Enthalpy-driven stagnation heat-flux invariance (TP/CP near 1 despite -10.9% T0)
        g5_ok = (
            tp80["q0_wm2"] > 0.0
            and cp80["q0_wm2"] > 0.0
            and p40 is not None
            and BANDS["G5_q0_ratio_lo"] <= p40["q0_ratio"] <= BANDS["G5_q0_ratio_hi"]
            and BANDS["G5_q0_ratio_lo"] <= p80["q0_ratio"] <= BANDS["G5_q0_ratio_hi"]
        )
        gates["G5_enthalpy_driven_heatflux_ratio"] = {
            "verdict": "PASS" if g5_ok else "FAIL",
            "tp_q0_r80_wm2": tp80["q0_wm2"],
            "cp_q0_r80_wm2": cp80["q0_wm2"],
            "q0_ratio_r80": p80["q0_ratio"],
            "q0_ratio_r40": p40["q0_ratio"] if p40 else None,
        }

        # G6: Absolute Fay-Riddell / Wieting heat flux, grid convergence, and q/q0 RMS
        q_inc = gc_tp.get("q0_inc_40_80", float("nan"))
        g6_ok = (
            tp80["q0_rel_err_fr"] <= BANDS["G6_q0_rel_fr"]
            and tp80["q0_rel_err_tm"] <= BANDS["G6_q0_rel_tm"]
            and q_inc <= BANDS["G6_q0_grid_inc"]
            and tp80["q_norm_rms"] <= BANDS["G6_q_norm_rms"]
        )
        gates["G6_absolute_heatflux_fay_riddell_wieting"] = {
            "verdict": "PASS" if g6_ok else "FAIL",
            "tp_q0_wm2": tp80["q0_wm2"],
            "tp_ref_q0_fr_wm2": tp80["ref_q0_fr_wm2"],
            "q0_rel_err_fr": tp80["q0_rel_err_fr"],
            "q0_rel_err_tm": tp80["q0_rel_err_tm"],
            "q0_inc_40_80": q_inc,
            "q_norm_rms": tp80["q_norm_rms"],
        }

    if tp_rus and cp_rus:
        p_rus = pairs["rusanov_r40"]
        g7_ok = (
            tp_rus["stop_reason"] == "steady"
            and cp_rus["stop_reason"] == "steady"
            and tp_rus["ghost_clamped_count"] == 0
            and cp_rus["ghost_clamped_count"] == 0
            and BANDS["G2_t0_ratio_lo"] <= p_rus["t_stag_ratio"] <= BANDS["G2_t0_ratio_hi"]
            and p_rus["standoff_midrho_ratio"] < 1.0
        )
        gates["G7_flux_scheme_crosscheck_r40"] = {
            "verdict": "PASS" if g7_ok else "FAIL",
            "tp_stop": tp_rus["stop_reason"],
            "cp_stop": cp_rus["stop_reason"],
            "t_stag_ratio": p_rus["t_stag_ratio"],
            "standoff_ratio": p_rus["standoff_midrho_ratio"],
            "q0_ratio": p_rus["q0_ratio"],
        }

    # A gate that reads a run which did not end as steady fails, and says which.
    fine, medium = ["tp_ausm_r80", "cp_ausm_r80"], ["tp_ausm_r40", "cp_ausm_r40"]
    reads = {
        "G1": fine,
        "G2": fine,
        "G3": fine + medium,
        "G4": fine + ["tp_ausm_r40"],
        "G5": fine + medium,
        "G6": ["tp_ausm_r80", "tp_ausm_r40"],
        "G7": ["tp_rusanov_r40", "cp_rusanov_r40"],
    }
    for name, gate in gates.items():
        stops = {t: records[t]["stop_reason"] for t in reads[name[:2]] if t in records}
        not_settled = {t: stop for t, stop in stops.items() if stop != "steady"}
        if not_settled:
            gate["verdict"] = "FAIL"
            gate["not_settled"] = not_settled

    n_pass = sum(1 for g in gates.values() if g["verdict"] == "PASS")
    n_total = len(gates)
    summary = {
        "n_pass": n_pass,
        "n_total": n_total,
        "bands": BANDS,
        "gates": gates,
        "pairs": pairs,
        "grid_convergence": grid_conv,
        "records": records,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def cmd_grade() -> None:
    s = grade_all()
    print(f"=== bench_thermally_perfect_cylinder Gate Ledger ({s['n_pass']}/{s['n_total']} PASS) ===")
    for name, g in s["gates"].items():
        print(f"  {g['verdict']:4s}  {name}: {json.dumps(g)}")
    print("\nTP/CP Pair Ratios:")
    for k, v in s["pairs"].items():
        if v:
            print(
                f"  {k:12s}: T_ratio={v['t_stag_ratio']:.4f}  "
                f"Delta_ratio={v['standoff_midrho_ratio']:.4f}  "
                f"p0_ratio={v['p0_ratio']:.4f}  q0_ratio={v['q0_ratio']:.4f}"
            )


def cmd_plot() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    s = grade_all()
    records = s["records"]
    ref_data = json.loads(WIETING_REF.read_text())
    r37_rows = ref_data["run37_table"]
    q0_tm = ref_data["normalization_tm"]["q0_wm2"]
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    # ── Figure 1: Stagnation-line T(x/R) and rho/rho_inf(x/R) TP vs CP ───────
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8))
    plot_specs = [
        ("cp_ausm_r40", "CP Air (R/dx=40)", "#1f77b4", "--", 1.4),
        ("cp_ausm_r80", "CP Air (R/dx=80)", "#1f77b4", "-", 2.2),
        ("tp_ausm_r40", "TP NASA-9 Air (R/dx=40)", "#d62728", "--", 1.4),
        ("tp_ausm_r80", "TP NASA-9 Air (R/dx=80)", "#d62728", "-", 2.2),
    ]
    for tag, label, color, ls, lw in plot_specs:
        sp = STAG_DIR / f"{tag}.csv"
        if not sp.exists() or records.get(tag, {}).get("stop_reason") == "non_finite":
            continue
        xs, ts, rhos = [], [], []
        with sp.open() as f:
            for row in csv.DictReader(f):
                xs.append(-1.0 - float(row["x_over_r"]))  # distance ahead of nose: (-x - R)/R
                ts.append(float(row["t_k"]))
                rhos.append(float(row["rho_over_rho_inf"]))
        ax1.plot(xs, ts, label=label, color=color, linestyle=ls, linewidth=lw)
        ax2.plot(xs, rhos, label=label, color=color, linestyle=ls, linewidth=lw)

    if "cp_ausm_r80" in records and "tp_ausm_r80" in records:
        ax1.axhline(records["cp_ausm_r80"]["ref_t0_k"], color="#1f77b4", ls=":", lw=1.2,
                    label=f"Exact CP T0 = {records['cp_ausm_r80']['ref_t0_k']:.0f} K")
        ax1.axhline(records["tp_ausm_r80"]["ref_t0_k"], color="#d62728", ls=":", lw=1.2,
                    label=f"Exact TP T0 = {records['tp_ausm_r80']['ref_t0_k']:.0f} K")
        ax2.axhline(records["cp_ausm_r80"]["ref_rho2_over_rho1"], color="#1f77b4", ls=":", lw=1.2,
                    label=f"Exact CP rho2/rho1 = {records['cp_ausm_r80']['ref_rho2_over_rho1']:.2f}")
        ax2.axhline(records["tp_ausm_r80"]["ref_rho2_over_rho1"], color="#d62728", ls=":", lw=1.2,
                    label=f"Exact TP rho2/rho1 = {records['tp_ausm_r80']['ref_rho2_over_rho1']:.2f}")

    ax1.set_xlim(0.0, 0.9)
    ax1.set_xlabel("Distance ahead of nose, $(-x - R) / R$")
    ax1.set_ylabel("Static Temperature $T$ [K]")
    ax1.set_title("Stagnation-Line Temperature: Vibrational Cooling (-10.9%)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=8, loc="upper right")

    ax2.set_xlim(0.0, 0.9)
    ax2.set_xlabel("Distance ahead of nose, $(-x - R) / R$")
    ax2.set_ylabel("Density Ratio $\\rho / \\rho_\\infty$")
    ax2.set_title("Stagnation-Line Density: Bow-Shock Layer Compression")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8, loc="upper right")

    fig.suptitle("Mach 6.47 Cold-Wall Cylinder: Thermally-Perfect NASA-9 vs Calorically-Perfect Air", fontsize=12)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "stagnation_line_tp_vs_cp.png", dpi=160)
    plt.close(fig)

    # ── Figure 2: Forebody p(theta)/p0 and q(theta)/q0 vs Wieting TM-100484 ──
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8))
    th_p_clean = [r["theta_deg"] for r in r37_rows if r["p_p0"] is not None and not r["pressure_anomalous"]]
    val_p_clean = [r["p_p0"] for r in r37_rows if r["p_p0"] is not None and not r["pressure_anomalous"]]
    th_q = [r["theta_deg"] for r in r37_rows if r["q_q0_cw"] is not None]
    val_q = [r["q_q0_cw"] for r in r37_rows if r["q_q0_cw"] is not None]

    ax1.scatter(th_p_clean, val_p_clean, color="black", s=22, zorder=5, label="Wieting TM-100484 Run 37 (clean)")
    ax2.scatter(th_q, val_q, color="black", s=22, zorder=5, label="Wieting TM-100484 Run 37 (cold-wall)")

    for tag, label, color, ls, lw in [
        ("cp_ausm_r40", "CP Air (R/dx=40)", "#1f77b4", "--", 1.3),
        ("cp_ausm_r80", "CP Air (R/dx=80)", "#1f77b4", "-", 2.0),
        ("tp_ausm_r40", "TP NASA-9 (R/dx=40)", "#d62728", "--", 1.3),
        ("tp_ausm_r80", "TP NASA-9 (R/dx=80)", "#d62728", "-", 2.0),
    ]:
        pp = PROF_DIR / f"{tag}.csv"
        if not pp.exists() or records.get(tag, {}).get("stop_reason") == "non_finite":
            continue
        prof = load_profile_csv(pp)
        ths = sorted(prof.keys())
        ax1.plot(ths, [prof[t]["p_over_p0_sim"] for t in ths], label=label, color=color, ls=ls, lw=lw)
        ax2.plot(ths, [prof[t]["q_over_q0_sim"] for t in ths], label=label, color=color, ls=ls, lw=lw)

    ax1.set_xlim(-100, 90)
    ax1.set_xlabel("Angle $\\theta$ [deg]")
    ax1.set_ylabel("Normalized Surface Pressure $p(\\theta)/p_0$")
    ax1.set_title("Forebody Surface Pressure vs Wieting (1987)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=8)

    ax2.set_xlim(-100, 90)
    ax2.set_xlabel("Angle $\\theta$ [deg]")
    ax2.set_ylabel("Normalized Cold-Wall Heat Flux $q(\\theta)/q_0$")
    ax2.set_title("Forebody Cold-Wall Heat Flux vs Wieting (1987)")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8)

    fig.suptitle("Forebody Surface Profiles on Fixed IsothermalGhostCellIbmPlugin ($T_w = 294.4$ K)", fontsize=12)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "surface_profiles_wieting.png", dpi=160)
    plt.close(fig)

    # ── Figure 3: 4-Panel Multi-Resolution Grid Convergence (TP vs CP) ───────
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 9.0))
    r_vals = [10, 20, 40, 80]

    def series(prefix: str, key: str, scale: float = 1.0):
        xs, ys = [], []
        for r in r_vals:
            t = f"{prefix}_ausm_r{r}"
            if t in records:
                xs.append(r)
                ys.append(records[t][key] * scale)
        return xs, ys

    # Panel A: Stagnation peak temperature
    ax = axes[0, 0]
    for prefix, label, col, mk in [("cp", "CP Air (AUSM+-up)", "#1f77b4", "o"), ("tp", "TP NASA-9 (AUSM+-up)", "#d62728", "s")]:
        xs, ys = series(prefix, "t_stag_peak_k")
        ax.plot(xs, ys, marker=mk, color=col, lw=2.0, label=label)
        rt = f"{prefix}_rusanov_r40"
        if rt in records:
            ax.scatter([40], [records[rt]["t_stag_peak_k"]], color=col, marker="^", s=70, zorder=6, label=f"{prefix.upper()} Rusanov (R/dx=40)")
    if "cp_ausm_r80" in records:
        ax.axhline(records["cp_ausm_r80"]["ref_t0_k"], color="#1f77b4", ls=":", lw=1.3, label="Exact CP $T_0$")
    if "tp_ausm_r80" in records:
        ax.axhline(records["tp_ausm_r80"]["ref_t0_k"], color="#d62728", ls=":", lw=1.3, label="Exact TP $T_0$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(r_vals)
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel("Resolution $R / \\Delta x$")
    ax.set_ylabel("Peak Stagnation-Line $T$ [K]")
    ax.set_title("(a) Stagnation Temperature Convergence")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    # Panel B: Bow-shock standoff Delta/R
    ax = axes[0, 1]
    for prefix, label, col, mk in [("cp", "CP Air (AUSM+-up)", "#1f77b4", "o"), ("tp", "TP NASA-9 (AUSM+-up)", "#d62728", "s")]:
        xs, ys = series(prefix, "standoff_midrho_over_r")
        ax.plot(xs, ys, marker=mk, color=col, lw=2.0, label=label)
        rt = f"{prefix}_rusanov_r40"
        if rt in records:
            ax.scatter([40], [records[rt]["standoff_midrho_over_r"]], color=col, marker="^", s=70, zorder=6, label=f"{prefix.upper()} Rusanov (R/dx=40)")
    billig = 0.386 * math.exp(4.67 / (6.47 ** 2))
    ax.axhline(billig, color="black", ls=":", lw=1.3, label=f"Billig (1967) CP $\\Delta/R = {billig:.3f}$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(r_vals)
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel("Resolution $R / \\Delta x$")
    ax.set_ylabel("Bow-Shock Standoff $\\Delta / R$ (mid-$\\rho$)")
    ax.set_title("(b) Bow-Shock Standoff Compression")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    # Panel C: Stagnation pressure p0
    ax = axes[1, 0]
    for prefix, label, col, mk in [("cp", "CP Air (AUSM+-up)", "#1f77b4", "o"), ("tp", "TP NASA-9 (AUSM+-up)", "#d62728", "s")]:
        xs, ys = series(prefix, "p0_pa", 1e-3)
        ax.plot(xs, ys, marker=mk, color=col, lw=2.0, label=label)
        rt = f"{prefix}_rusanov_r40"
        if rt in records:
            ax.scatter([40], [records[rt]["p0_pa"] * 1e-3], color=col, marker="^", s=70, zorder=6)
    if "cp_ausm_r80" in records:
        ax.axhline(records["cp_ausm_r80"]["ref_p02_pa"] * 1e-3, color="#1f77b4", ls=":", lw=1.3, label="Exact CP Rayleigh-Pitot")
    if "tp_ausm_r80" in records:
        ax.axhline(records["tp_ausm_r80"]["ref_p02_pa"] * 1e-3, color="#d62728", ls=":", lw=1.3, label="Exact TP $p_{02}$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(r_vals)
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel("Resolution $R / \\Delta x$")
    ax.set_ylabel("Stagnation Pressure $p_0$ [kPa]")
    ax.set_title("(c) Stagnation Pressure Convergence")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    # Panel D: Stagnation heat flux q0
    ax = axes[1, 1]
    for prefix, label, col, mk in [("cp", "CP Air (AUSM+-up)", "#1f77b4", "o"), ("tp", "TP NASA-9 (AUSM+-up)", "#d62728", "s")]:
        xs, ys = series(prefix, "q0_wm2", 1e-3)
        ax.plot(xs, ys, marker=mk, color=col, lw=2.0, label=label)
        rt = f"{prefix}_rusanov_r40"
        if rt in records:
            ax.scatter([40], [records[rt]["q0_wm2"] * 1e-3], color=col, marker="^", s=70, zorder=6)
    if "tp_ausm_r80" in records:
        ax.axhline(records["tp_ausm_r80"]["ref_q0_fr_wm2"] * 1e-3, color="#2ca02c", ls="--", lw=1.3,
                   label=f"2-D Fay-Riddell ({records['tp_ausm_r80']['ref_q0_fr_wm2']/1e3:.1f} kW/m²)")
    ax.axhline(q0_tm * 1e-3, color="black", ls=":", lw=1.3, label=f"Wieting TM-100484 ({q0_tm/1e3:.1f} kW/m²)")
    ax.set_xscale("log", base=2)
    ax.set_xticks(r_vals)
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel("Resolution $R / \\Delta x$")
    ax.set_ylabel("Stagnation Heat Flux $q_0$ [kW/m²]")
    ax.set_title("(d) Cold-Wall Heating (Uniform-Grid BL Limit)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)

    fig.suptitle("Multi-Resolution Grid Convergence: TP NASA-9 Air vs CP Air (x86_64-linux)", fontsize=12)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "grid_convergence_and_gates.png", dpi=160)
    plt.close(fig)

    print(f"Wrote 3 plots to {PLOTS_DIR.relative_to(REPO)}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--grade", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--filter", type=str, default=None)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--host", type=str, default="auto")
    args = ap.parse_args()

    if args.plan:
        cmd_plan()
    if args.build:
        cmd_build()
    if args.run:
        cmd_run(args.filter, args.workers, args.host)
    if args.grade:
        cmd_grade()
    if args.plot:
        cmd_plot()
    if not any([args.plan, args.build, args.run, args.grade, args.plot]):
        ap.print_help()


if __name__ == "__main__":
    main()
