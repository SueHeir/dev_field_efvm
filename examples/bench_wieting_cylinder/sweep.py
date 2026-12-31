#!/usr/bin/env python3
"""Sweep driver, grader, and plotter for bench_wieting_cylinder.

Two arms are executed on the exact NASA TM-100484 Run 37 conditions:
  - Arm A (Primary, cold isothermal wall via stock `IsothermalGhostCellIbmPlugin`
    at T_w = 530 R = 294.44 K): 4-level grid ladder (R/dx = 10, 20, 40, 80) with
    AUSM+-up 1st-order + 3 scheme cross-checks at R/dx = 40 (AUSM+-up MUSCL,
    Rusanov 1st, HLLC 1st).
  - Arm B (Diagnostic control, adiabatic viscous wall via stock
    `GhostCellIbmPlugin`, Sutherland viscosity, Pr = 0.72): same 7 cases, to
    isolate the cold-wall ghost-density defect and validate the underlying
    hypersonic surface-pressure distribution p(theta)/p0, stagnation pressure
    p0, and bow-shock standoff Delta/R against TM-100484 with grid convergence.

Usage:
  python3 examples/bench_wieting_cylinder/sweep.py --plan
  python3 examples/bench_wieting_cylinder/sweep.py --build
  python3 examples/bench_wieting_cylinder/sweep.py --run
  uv run --with matplotlib --with numpy python3 examples/bench_wieting_cylinder/sweep.py --plot
"""

from __future__ import annotations

import argparse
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
OUT_DIR = HERE / "out"
JSON_DIR = OUT_DIR / "json"
PROF_DIR = OUT_DIR / "profiles"
LOG_DIR = OUT_DIR / "log"
PLOTS_DIR = HERE / "plots"

# Seconds. Only a safety net against a run that hangs: a case should end by being steady or
# at its `max_steps`, so that its verdict does not depend on the speed of the machine.
MAX_SECS = 340000

# The steadiness test: length of its window, and when a run counts as never settling.
STEADY_WINDOW_FT = 5.0
MAX_FLOWTHROUGHS = 100.0

# Pre-declared case matrix (14 cases: 7 Arm A isothermal + 7 Arm B adiabatic).
CASES = [
    # Arm A: Primary cold isothermal wall (T_w = 530 R = 294.44 K)
    {"tag": "iso_ausm_fo_r10", "wall": "isothermal", "scheme": "ausm_fo", "r_cells": 10, "cfl": 0.4, "min_ft": 8.0, "max_steps": 60000, "max_secs": MAX_SECS, "sample_every": 100},
    {"tag": "iso_ausm_fo_r20", "wall": "isothermal", "scheme": "ausm_fo", "r_cells": 20, "cfl": 0.4, "min_ft": 8.0, "max_steps": 100000, "max_secs": MAX_SECS, "sample_every": 150},
    {"tag": "iso_ausm_fo_r40", "wall": "isothermal", "scheme": "ausm_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "iso_ausm_fo_r80", "wall": "isothermal", "scheme": "ausm_fo", "r_cells": 80, "cfl": 0.4, "min_ft": 8.0, "max_steps": 250000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "iso_ausm_muscl_r40", "wall": "isothermal", "scheme": "ausm_muscl", "r_cells": 40, "cfl": 0.3, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "iso_rusanov_fo_r40", "wall": "isothermal", "scheme": "rusanov_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "iso_hllc_fo_r40", "wall": "isothermal", "scheme": "hllc_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    # Arm B: Diagnostic control (adiabatic viscous wall, Sutherland + Pr=0.72)
    {"tag": "adi_ausm_fo_r10", "wall": "adiabatic", "scheme": "ausm_fo", "r_cells": 10, "cfl": 0.4, "min_ft": 8.0, "max_steps": 60000, "max_secs": MAX_SECS, "sample_every": 100},
    {"tag": "adi_ausm_fo_r20", "wall": "adiabatic", "scheme": "ausm_fo", "r_cells": 20, "cfl": 0.4, "min_ft": 8.0, "max_steps": 100000, "max_secs": MAX_SECS, "sample_every": 150},
    {"tag": "adi_ausm_fo_r40", "wall": "adiabatic", "scheme": "ausm_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "adi_ausm_fo_r80", "wall": "adiabatic", "scheme": "ausm_fo", "r_cells": 80, "cfl": 0.4, "min_ft": 8.0, "max_steps": 250000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "adi_ausm_muscl_r40", "wall": "adiabatic", "scheme": "ausm_muscl", "r_cells": 40, "cfl": 0.3, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "adi_rusanov_fo_r40", "wall": "adiabatic", "scheme": "rusanov_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    {"tag": "adi_hllc_fo_r40", "wall": "adiabatic", "scheme": "hllc_fo", "r_cells": 40, "cfl": 0.4, "min_ft": 8.0, "max_steps": 160000, "max_secs": MAX_SECS, "sample_every": 200},
    # Arm C: Wall-clustered stretched UniformMesh (x_edges/y_edges) cold isothermal wall
    # pushing stagnation Re_cell from 487 (uniform R/dx=80) toward Klopfer & Yee (Re_cell <= 3).
    {"tag": "str_ausm_fo_re100", "wall": "isothermal", "scheme": "ausm_fo", "r_cells": 0, "stretched_re_cell": 100.0, "stretch_ratio": 1.10, "dx_max_r": 40.0, "dy_min_r": 80.0, "dy_max_r": 20.0, "cfl": 0.4, "min_ft": 8.0, "max_steps": 300000, "max_secs": MAX_SECS, "sample_every": 250},
    {"tag": "str_ausm_fo_re30", "wall": "isothermal", "scheme": "ausm_fo", "r_cells": 0, "stretched_re_cell": 30.0, "stretch_ratio": 1.10, "dx_max_r": 40.0, "dy_min_r": 80.0, "dy_max_r": 20.0, "cfl": 0.4, "min_ft": 8.0, "max_steps": 600000, "max_secs": MAX_SECS, "sample_every": 500},
    {"tag": "str_ausm_fo_re10", "wall": "isothermal", "scheme": "ausm_fo", "r_cells": 0, "stretched_re_cell": 10.0, "stretch_ratio": 1.10, "dx_max_r": 40.0, "dy_min_r": 80.0, "dy_max_r": 20.0, "cfl": 0.4, "min_ft": 8.0, "max_steps": 1500000, "max_secs": MAX_SECS, "sample_every": 1000},
    {"tag": "str_ausm_fo_re3", "wall": "isothermal", "scheme": "ausm_fo", "r_cells": 0, "stretched_re_cell": 3.0, "stretch_ratio": 1.10, "dx_max_r": 40.0, "dy_min_r": 80.0, "dy_max_r": 20.0, "cfl": 0.4, "min_ft": 8.0, "max_steps": 3000000, "max_secs": MAX_SECS, "sample_every": 2000},
]

# Pre-declared pass bands (fixed before running the solver; never widened).
BANDS = {
    "G1_sym_p_max": 0.02,
    "G1_ptp_tol": 5e-3,
    "G2_p_norm_rms_clean": 0.08,
    "G3_p0_rel_rp": 0.05,
    "G3_p0_rel_tm": 0.12,
    "G4_p0_grid_inc": 0.03,
    "G5_q_norm_rms": 0.12,
    "G6_q0_grid_inc": 0.10,
    "G6_q0_rel_fr": 0.15,
    "G6_q0_rel_tm": 0.30,
}


def cmd_plan() -> None:
    print("bench_wieting_cylinder — Wieting (1987, NASA TM-100484) Mach 6.47 cylinder")
    print(f"\nCases ({len(CASES)} total):")
    for c in CASES:
        if "stretched_re_cell" in c:
            print(
                f"  {c['tag']:20s} wall={c['wall']:10s} scheme={c['scheme']:10s} "
                f"stretched Re_cell={c['stretched_re_cell']:5.1f} r={c['stretch_ratio']} "
                f"cfl={c['cfl']} cap={c['max_secs']}s"
            )
        else:
            nx = int(round(2.3 * c["r_cells"]))
            ny = int(round(5.0 * c["r_cells"]))
            print(
                f"  {c['tag']:20s} wall={c['wall']:10s} scheme={c['scheme']:10s} "
                f"R/dx={c['r_cells']:2d} mesh={nx:3d}x{ny:3d} cfl={c['cfl']} cap={c['max_secs']}s"
            )
    print("\nPre-declared pass bands:")
    for k, v in BANDS.items():
        print(f"  {k:24s} <= {v}")


def cmd_build() -> None:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    procs = []
    for host in ("macos-arm64-a", "macos-arm64-b"):
        log_path = LOG_DIR / f"build_{host}.log"
        lf = log_path.open("w")
        p = subprocess.Popen(
            [str(MAC_RUN), "--host", mac_host(host), "--", "cargo build --release --example bench_wieting_cylinder"],
            cwd=REPO,
            stdout=lf,
            stderr=subprocess.STDOUT,
        )
        procs.append((host, p, lf, log_path))
    rc_any = 0
    for host, p, lf, log_path in procs:
        rc = p.wait()
        lf.close()
        print(f"build on {host}: exit={rc} (log: {log_path})")
        if rc != 0:
            rc_any = rc
            print(log_path.read_text()[-1500:])
    if rc_any != 0:
        sys.exit(rc_any)


def launch_case(c: dict, host: str = "auto") -> tuple[dict, subprocess.Popen, object, Path]:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    PROF_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    rel_json = f"examples/bench_wieting_cylinder/out/json/{c['tag']}.json"
    rel_csv = f"examples/bench_wieting_cylinder/out/profiles/{c['tag']}.csv"
    log_path = LOG_DIR / f"{c['tag']}.log"
    lf = log_path.open("w")

    if "stretched_re_cell" in c:
        mesh_flags = (
            f"--stretched-re-cell {c['stretched_re_cell']} "
            f"--stretch-ratio {c['stretch_ratio']} "
            f"--dx-max-r {c['dx_max_r']} "
            f"--dy-min-r {c['dy_min_r']} "
            f"--dy-max-r {c['dy_max_r']} "
        )
    else:
        mesh_flags = f"--cells-per-radius {c['r_cells']} "

    remote_cmd = (
        f"target/release/examples/bench_wieting_cylinder "
        f"--tag {c['tag']} "
        f"--wall {c['wall']} "
        f"--scheme {c['scheme']} "
        f"{mesh_flags}"
        f"--cfl {c['cfl']} "
        f"--min-flowthroughs {c['min_ft']} "
        f"--max-steps {c['max_steps']} "
        f"--max-secs {c['max_secs']} "
        f"--steady-window-ft {STEADY_WINDOW_FT} --max-flowthroughs {MAX_FLOWTHROUGHS} "
        f"--sample-every {c['sample_every']} "
        f"--out-json {rel_json} "
        f"--out-profile-csv {rel_csv}"
    )
    p = subprocess.Popen(
        [
            str(MAC_RUN),
            "--host",
            mac_host(host),
            "--pull",
            rel_json,
            "--pull",
            rel_csv,
            "--",
            remote_cmd,
        ],
        cwd=REPO,
        stdout=lf,
        stderr=subprocess.STDOUT,
    )
    return (c, p, lf, log_path)


def cmd_run(only_tags: list[str] | None = None) -> None:
    selected = [c for c in CASES if (only_tags is None or c["tag"] in only_tags)]
    # Schedule longest cases first so both Macs finish together.
    selected.sort(key=lambda c: -c["max_steps"])
    active = []
    queue = list(selected)
    rc_any = 0
    while queue or active:
        while queue and len(active) < 4:
            c = queue.pop(0)
            host = "auto"
            print(f"[launch] {c['tag']} (host={host})", flush=True)
            active.append(launch_case(c, host=host))
        still = []
        finished_one = False
        for item in active:
            c, p, lf, log_path = item
            ret = p.poll()
            if ret is not None:
                lf.close()
                finished_one = True
                print(f"[done] {c['tag']}: exit={ret}", flush=True)
                if ret != 0:
                    rc_any = ret
                    print(log_path.read_text()[-1200:], flush=True)
            else:
                still.append(item)
        active = still
        if not finished_one and active:
            c, p, lf, log_path = active.pop(0)
            ret = p.wait()
            lf.close()
            print(f"[done] {c['tag']}: exit={ret}", flush=True)
            if ret != 0:
                rc_any = ret
                print(log_path.read_text()[-1200:], flush=True)
    if rc_any != 0:
        sys.exit(rc_any)


def load_profile(tag: str) -> dict[int, dict]:
    p = PROF_DIR / f"{tag}.csv"
    out = {}
    if not p.exists():
        return out
    with p.open() as f:
        for row in csv.DictReader(f):
            deg = int(round(float(row["theta_deg"])))
            out[deg] = {k: float(v) for k, v in row.items()}
    return out


def eval_rms(profile: dict[int, dict], ref_rows: list[dict], field: str, skip_anom: bool = False) -> tuple[float, int]:
    errs = []
    for r in ref_rows:
        val = r[field]
        if val is None:
            continue
        if skip_anom and r.get("pressure_anomalous", False):
            continue
        deg = int(round(r["theta_deg"]))
        if deg not in profile:
            continue
        sim_val = profile[deg]["p_over_p0_sim" if field == "p_p0" else "q_over_q0_sim"]
        if math.isfinite(sim_val):
            errs.append(sim_val - val)
    if not errs:
        return (float("nan"), 0)
    return (math.sqrt(sum(e * e for e in errs) / len(errs)), len(errs))


def richardson_gci(f1: float, f2: float, f3: float, r: float = 2.0) -> tuple[float, float]:
    if not (math.isfinite(f1) and math.isfinite(f2) and math.isfinite(f3)):
        return (float("nan"), float("nan"))
    e21 = f2 - f1
    e32 = f3 - f2
    if e21 == 0.0 or e32 == 0.0 or (e21 * e32) <= 0.0:
        return (float("nan"), float("nan"))
    p_obs = math.log(abs(e21 / e32)) / math.log(r)
    if p_obs <= 0.05:
        return (p_obs, float("nan"))
    gci_fine = 1.25 * abs(e32 / f3) / (r**p_obs - 1.0)
    return (p_obs, gci_fine)


def finite_or_none(v: float) -> float | None:
    return v if (v is not None and math.isfinite(v)) else None


def require_settled(gate: dict, runs: list[dict]) -> dict:
    """Fail `gate` if a run that it reads did not end as steady, and say which."""
    open_runs = [f"{r['tag']} stop={r['stop_reason']}" for r in runs if r["stop_reason"] != "steady"]
    if open_runs:
        gate["verdict"] = "FAIL"
        gate["measured"] += "; NOT SETTLED: " + ", ".join(open_runs)
    return gate


def grade_arm(prefix: str, records: dict, ref: dict, include_heat: bool) -> tuple[dict, dict]:
    p0_tm = ref["normalization_tm"]["p0_pa"]
    q0_tm = ref["normalization_tm"]["q0_wm2"]
    p_t2_rp = ref["calorically_perfect_air_ref"]["p_t2_rayleigh_pitot_pa"]
    q0_fr = ref["calorically_perfect_air_ref"]["q0_fay_riddell_2d_wm2"]

    tags = [f"{prefix}_ausm_fo_r10", f"{prefix}_ausm_fo_r20", f"{prefix}_ausm_fo_r40", f"{prefix}_ausm_fo_r80"]
    if not all(t in records for t in tags):
        return ({}, {})

    r20, r40, r80 = records[tags[1]], records[tags[2]], records[tags[3]]
    p_obs_p0, gci_p0 = richardson_gci(
        r20["p0_pa"] or float("nan"),
        r40["p0_pa"] or float("nan"),
        r80["p0_pa"] or float("nan"),
    )
    p_obs_q0, gci_q0 = richardson_gci(
        r20["q0_wm2"] or float("nan"),
        r40["q0_wm2"] or float("nan"),
        r80["q0_wm2"] or float("nan"),
    )
    p0_inc = (
        abs(r80["p0_pa"] - r40["p0_pa"]) / abs(r80["p0_pa"])
        if (r80["p0_pa"] and r40["p0_pa"])
        else float("nan")
    )
    q0_inc = (
        abs(r80["q0_wm2"] - r40["q0_wm2"]) / abs(r80["q0_wm2"])
        if (r80["q0_wm2"] and r40["q0_wm2"])
        else float("nan")
    )
    gc = {
        "p_obs_p0": finite_or_none(p_obs_p0),
        "gci_p0": finite_or_none(gci_p0),
        "p0_inc_40_80": finite_or_none(p0_inc),
        "p_obs_q0": finite_or_none(p_obs_q0),
        "gci_q0": finite_or_none(gci_q0),
        "q0_inc_40_80": finite_or_none(q0_inc),
    }

    fin = r80
    gates = {}
    g1_ok = (
        fin["stop_reason"] == "steady"
        and fin["sym_p_max"] is not None
        and fin["sym_p_max"] <= BANDS["G1_sym_p_max"]
    )
    sym_s = f"{fin['sym_p_max']:.3e}" if fin["sym_p_max"] is not None else "NaN"
    gates["G1_steadiness_and_symmetry"] = {
        "verdict": "PASS" if g1_ok else "FAIL",
        "measured": f"stop={fin['stop_reason']}, sym_p_max={sym_s}",
        "band": f"stop=steady and sym_p_max <= {BANDS['G1_sym_p_max']}",
    }
    p_rms_c = fin["p_norm_rms_clean"]
    g2_ok = math.isfinite(p_rms_c) and p_rms_c <= BANDS["G2_p_norm_rms_clean"]
    gates["G2_pressure_profile_norm"] = {
        "verdict": "PASS" if g2_ok else "FAIL",
        "measured": f"RMS(clean)={p_rms_c:.4f} (n={fin['n_p_clean']}), RMS(all)={fin['p_norm_rms_all']:.4f}",
        "band": f"RMS(clean) <= {BANDS['G2_p_norm_rms_clean']}",
    }
    p0_rp_err = fin["p0_rel_err_rp"]
    p0_tm_err = fin["p0_rel_err_tm"]
    g3_ok = (
        math.isfinite(p0_rp_err)
        and abs(p0_rp_err) <= BANDS["G3_p0_rel_rp"]
        and abs(p0_tm_err) <= BANDS["G3_p0_rel_tm"]
    )
    p0_str = f"{fin['p0_pa']:.1f} Pa" if fin["p0_pa"] is not None else "NaN"
    gates["G3_stagnation_pressure_abs"] = {
        "verdict": "PASS" if g3_ok else "FAIL",
        "measured": f"p0={p0_str} (vs RP {p0_rp_err*100:+.2f}%, vs TM {p0_tm_err*100:+.2f}%)",
        "band": f"|vs RP| <= {BANDS['G3_p0_rel_rp']*100:.0f}% and |vs TM| <= {BANDS['G3_p0_rel_tm']*100:.0f}%",
    }
    g4_ok = math.isfinite(p0_inc) and p0_inc <= BANDS["G4_p0_grid_inc"]
    gates["G4_pressure_grid_convergence"] = {
        "verdict": "PASS" if g4_ok else "FAIL",
        "measured": f"|p80-p40|/p80={p0_inc*100:.2f}%, p_obs={p_obs_p0:.2f}, GCI={gci_p0*100:.2f}%",
        "band": f"|p80-p40|/p80 <= {BANDS['G4_p0_grid_inc']*100:.0f}%",
    }
    if include_heat:
        q_rms = fin["q_norm_rms"]
        g5_ok = math.isfinite(q_rms) and q_rms <= BANDS["G5_q_norm_rms"]
        gates["G5_heatflux_profile_norm"] = {
            "verdict": "PASS" if g5_ok else "FAIL",
            "measured": f"RMS={q_rms:.4f} (n={fin['n_q']})",
            "band": f"RMS <= {BANDS['G5_q_norm_rms']}",
        }
        q0_fr_err = fin["q0_rel_err_fr"]
        q0_tm_err = fin["q0_rel_err_tm"]
        g6_ok = (
            math.isfinite(q0_inc)
            and q0_inc <= BANDS["G6_q0_grid_inc"]
            and math.isfinite(q0_fr_err)
            and abs(q0_fr_err) <= BANDS["G6_q0_rel_fr"]
            and abs(q0_tm_err) <= BANDS["G6_q0_rel_tm"]
        )
        q0_str = f"{fin['q0_wm2']/1e3:.2f} kW/m2" if fin["q0_wm2"] is not None else "NaN"
        gates["G6_stagnation_heatflux_abs_and_gci"] = {
            "verdict": "PASS" if g6_ok else "FAIL",
            "measured": f"q0={q0_str} (vs FR {q0_fr_err*100:+.1f}%, vs TM {q0_tm_err*100:+.1f}%, |q80-q40|/q80={q0_inc*100:.1f}%)",
            "band": f"|q80-q40|/q80 <= {BANDS['G6_q0_grid_inc']*100:.0f}%, |vs FR| <= {BANDS['G6_q0_rel_fr']*100:.0f}%, |vs TM| <= {BANDS['G6_q0_rel_tm']*100:.0f}%",
        }
    for name, gate in gates.items():
        reads = {"G4": [r20, r40, r80], "G6": [r20, r40, r80]}.get(name[:2], [r80])
        require_settled(gate, reads)
    return (gates, gc)


def grade_arm_stretched(records: dict, ref: dict) -> tuple[dict, dict]:
    """Grade Arm C (wall-clustered stretched UniformMesh) against the exact
    same pre-declared BANDS (no bands relaxed)."""
    str_tags = ["str_ausm_fo_re100", "str_ausm_fo_re30", "str_ausm_fo_re10", "str_ausm_fo_re3"]
    avail = [t for t in str_tags if t in records]
    if len(avail) < 2:
        return ({}, {})

    # Select the finest stretched case with finite p0/q0 (or the finest available).
    fin_tag = avail[-1]
    prev_tag = avail[-2]
    fin = records[fin_tag]
    prev = records[prev_tag]

    p0_inc = (
        abs(fin["p0_pa"] - prev["p0_pa"]) / abs(fin["p0_pa"])
        if (fin.get("p0_pa") and prev.get("p0_pa"))
        else float("nan")
    )
    q0_inc = (
        abs(fin["q0_wm2"] - prev["q0_wm2"]) / abs(fin["q0_wm2"])
        if (fin.get("q0_wm2") and prev.get("q0_wm2"))
        else float("nan")
    )
    gc = {
        "finest_tag": fin_tag,
        "prev_tag": prev_tag,
        "p0_inc_fine": finite_or_none(p0_inc),
        "q0_inc_fine": finite_or_none(q0_inc),
        "re_cell_finest": finite_or_none(fin.get("re_cell")),
    }

    gates = {}
    g1_ok = (
        fin["stop_reason"] == "steady"
        and fin["sym_p_max"] is not None
        and fin["sym_p_max"] <= BANDS["G1_sym_p_max"]
    )
    sym_s = f"{fin['sym_p_max']:.3e}" if fin["sym_p_max"] is not None else "NaN"
    gates["G1_steadiness_and_symmetry"] = {
        "verdict": "PASS" if g1_ok else "FAIL",
        "measured": f"tag={fin_tag}, stop={fin['stop_reason']}, sym_p_max={sym_s}",
        "band": f"stop=steady and sym_p_max <= {BANDS['G1_sym_p_max']}",
    }
    p_rms_c = fin["p_norm_rms_clean"]
    g2_ok = math.isfinite(p_rms_c) and p_rms_c <= BANDS["G2_p_norm_rms_clean"]
    gates["G2_pressure_profile_norm"] = {
        "verdict": "PASS" if g2_ok else "FAIL",
        "measured": f"RMS(clean)={p_rms_c:.4f} (n={fin['n_p_clean']}), RMS(all)={fin['p_norm_rms_all']:.4f}",
        "band": f"RMS(clean) <= {BANDS['G2_p_norm_rms_clean']}",
    }
    p0_rp_err = fin["p0_rel_err_rp"]
    p0_tm_err = fin["p0_rel_err_tm"]
    g3_ok = (
        math.isfinite(p0_rp_err)
        and abs(p0_rp_err) <= BANDS["G3_p0_rel_rp"]
        and abs(p0_tm_err) <= BANDS["G3_p0_rel_tm"]
    )
    p0_str = f"{fin['p0_pa']:.1f} Pa" if fin["p0_pa"] is not None else "NaN"
    gates["G3_stagnation_pressure_abs"] = {
        "verdict": "PASS" if g3_ok else "FAIL",
        "measured": f"p0={p0_str} (vs RP {p0_rp_err*100:+.2f}%, vs TM {p0_tm_err*100:+.2f}%)",
        "band": f"|vs RP| <= {BANDS['G3_p0_rel_rp']*100:.0f}% and |vs TM| <= {BANDS['G3_p0_rel_tm']*100:.0f}%",
    }
    g4_ok = math.isfinite(p0_inc) and p0_inc <= BANDS["G4_p0_grid_inc"]
    gates["G4_pressure_grid_convergence"] = {
        "verdict": "PASS" if g4_ok else "FAIL",
        "measured": f"|p_fin-p_prev|/p_fin={p0_inc*100:.2f}% ({prev_tag}->{fin_tag})",
        "band": f"<= {BANDS['G4_p0_grid_inc']*100:.0f}%",
    }
    q_rms = fin["q_norm_rms"]
    g5_ok = math.isfinite(q_rms) and q_rms <= BANDS["G5_q_norm_rms"]
    gates["G5_heatflux_profile_norm"] = {
        "verdict": "PASS" if g5_ok else "FAIL",
        "measured": f"RMS={q_rms:.4f} (n={fin['n_q']})",
        "band": f"RMS <= {BANDS['G5_q_norm_rms']}",
    }
    q0_fr_err = fin["q0_rel_err_fr"]
    q0_tm_err = fin["q0_rel_err_tm"]
    g6_ok = (
        math.isfinite(q0_inc)
        and q0_inc <= BANDS["G6_q0_grid_inc"]
        and math.isfinite(q0_fr_err)
        and abs(q0_fr_err) <= BANDS["G6_q0_rel_fr"]
        and abs(q0_tm_err) <= BANDS["G6_q0_rel_tm"]
    )
    q0_str = f"{fin['q0_wm2']/1e3:.2f} kW/m2" if fin["q0_wm2"] is not None else "NaN"
    gates["G6_stagnation_heatflux_abs_and_gci"] = {
        "verdict": "PASS" if g6_ok else "FAIL",
        "measured": f"q0={q0_str} (vs FR {q0_fr_err*100:+.1f}%, vs TM {q0_tm_err*100:+.1f}%, |q_fin-q_prev|/q_fin={q0_inc*100:.1f}%)",
        "band": f"inc <= {BANDS['G6_q0_grid_inc']*100:.0f}%, |vs FR| <= {BANDS['G6_q0_rel_fr']*100:.0f}%, |vs TM| <= {BANDS['G6_q0_rel_tm']*100:.0f}%",
    }
    for name, gate in gates.items():
        require_settled(gate, [prev, fin] if name[:2] in ("G4", "G6") else [fin])
    return (gates, gc)


def cmd_plot() -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    ref = json.loads((HERE / "reference_table.json").read_text())
    r37_rows = ref["run37_table"]
    r38_rows = ref["run38_table"]
    p0_tm = ref["normalization_tm"]["p0_pa"]
    q0_tm = ref["normalization_tm"]["q0_wm2"]
    p_t2_rp = ref["calorically_perfect_air_ref"]["p_t2_rayleigh_pitot_pa"]
    q0_fr = ref["calorically_perfect_air_ref"]["q0_fay_riddell_2d_wm2"]
    billig_dr = ref["calorically_perfect_air_ref"]["billig_delta_over_r"]

    records = {}
    profiles = {}
    for c in CASES:
        jp = JSON_DIR / f"{c['tag']}.json"
        if jp.exists():
            rec = json.loads(jp.read_text())
            prof = load_profile(c["tag"])
            if rec["stop_reason"] == "non_finite":  # A lost run has no results to plot or grade.
                rec["p0_pa"] = rec["q0_wm2"] = None
                prof = {}
            p_rms_clean, n_p_clean = eval_rms(prof, r37_rows, "p_p0", skip_anom=True)
            p_rms_all, n_p_all = eval_rms(prof, r37_rows, "p_p0", skip_anom=False)
            q_rms, n_q = eval_rms(prof, r37_rows, "q_q0_cw", skip_anom=False)
            rec["p_norm_rms_clean"] = p_rms_clean
            rec["n_p_clean"] = n_p_clean
            rec["p_norm_rms_all"] = p_rms_all
            rec["n_p_all"] = n_p_all
            rec["q_norm_rms"] = q_rms
            rec["n_q"] = n_q
            rec["p0_rel_err_rp"] = (rec["p0_pa"] / p_t2_rp - 1.0) if rec["p0_pa"] else float("nan")
            rec["p0_rel_err_tm"] = (rec["p0_pa"] / p0_tm - 1.0) if rec["p0_pa"] else float("nan")
            rec["q0_rel_err_fr"] = (rec["q0_wm2"] / q0_fr - 1.0) if rec["q0_wm2"] else float("nan")
            rec["q0_rel_err_tm"] = (rec["q0_wm2"] / q0_tm - 1.0) if rec["q0_wm2"] else float("nan")
            records[c["tag"]] = rec
            profiles[c["tag"]] = prof

    iso_gates, iso_gc = grade_arm("iso", records, ref, include_heat=True)
    adi_gates, adi_gc = grade_arm("adi", records, ref, include_heat=False)
    str_gates, str_gc = grade_arm_stretched(records, ref)

    summary = {
        "arm_a_isothermal_gates": iso_gates,
        "arm_a_isothermal_grid_convergence": iso_gc,
        "arm_b_adiabatic_control_gates": adi_gates,
        "arm_b_adiabatic_control_grid_convergence": adi_gc,
        "arm_c_stretched_isothermal_gates": str_gates,
        "arm_c_stretched_isothermal_grid_convergence": str_gc,
        "records": records,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print("\n=== ARM A (PRIMARY — COLD ISOTHERMAL WALL, UNIFORM MESH) ===")
    for k, g in iso_gates.items():
        print(f"  [{g['verdict']:4s}] {k:34s} | {g['measured']}  (band: {g['band']})")
    print(f"Arm A tally: {sum(g['verdict']=='PASS' for g in iso_gates.values())} PASS, {sum(g['verdict']=='FAIL' for g in iso_gates.values())} FAIL of {len(iso_gates)}")

    print("\n=== ARM B (DIAGNOSTIC CONTROL — ADIABATIC VISCOUS WALL, UNIFORM MESH) ===")
    for k, g in adi_gates.items():
        print(f"  [{g['verdict']:4s}] {k:34s} | {g['measured']}  (band: {g['band']})")
    print(f"Arm B tally: {sum(g['verdict']=='PASS' for g in adi_gates.values())} PASS, {sum(g['verdict']=='FAIL' for g in adi_gates.values())} FAIL of {len(adi_gates)}")

    if str_gates:
        print("\n=== ARM C (WALL-CLUSTERED STRETCHED UNIFORMMESH — COLD ISOTHERMAL WALL) ===")
        for k, g in str_gates.items():
            print(f"  [{g['verdict']:4s}] {k:34s} | {g['measured']}  (band: {g['band']})")
        print(f"Arm C tally: {sum(g['verdict']=='PASS' for g in str_gates.values())} PASS, {sum(g['verdict']=='FAIL' for g in str_gates.values())} FAIL of {len(str_gates)}")

    # ── Plots ────────────────────────────────────────────────────────────────
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    th_grid = np.arange(-100, 101, 1)

    r37_p_clean = [(r["theta_deg"], r["p_p0"]) for r in r37_rows if r["p_p0"] is not None and not r["pressure_anomalous"]]
    r37_p_anom = [(r["theta_deg"], r["p_p0"]) for r in r37_rows if r["p_p0"] is not None and r["pressure_anomalous"]]
    r38_p_clean = [(r["theta_deg"], r["p_p0"]) for r in r38_rows if r["p_p0"] is not None and not r["pressure_anomalous"]]
    r37_q = [(r["theta_deg"], r["q_q0_cw"]) for r in r37_rows if r["q_q0_cw"] is not None]
    r38_q = [(r["theta_deg"], r["q_q0_cw"]) for r in r38_rows if r["q_q0_cw"] is not None]

    # Plot 1: Surface Pressure Distribution (Arm A grid convergence + scheme cross-check vs Arm B)
    iso_ladder = ["iso_ausm_fo_r10", "iso_ausm_fo_r20", "iso_ausm_fo_r40", "iso_ausm_fo_r80"]
    adi_ladder = ["adi_ausm_fo_r10", "adi_ausm_fo_r20", "adi_ausm_fo_r40", "adi_ausm_fo_r80"]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), sharey=True)
    ax = axes[0]
    ax.scatter([x for x, _ in r37_p_clean], [y for _, y in r37_p_clean], s=28, c="black", marker="o", label="TM-100484 Run 37 (clean taps)", zorder=5)
    ax.scatter([x for x, _ in r37_p_anom], [y for _, y in r37_p_anom], s=28, facecolors="none", edgecolors="gray", marker="o", label="Run 37 (6 lagged taps)", zorder=4)
    ax.scatter([x for x, _ in r38_p_clean], [y for _, y in r38_p_clean], s=18, c="tab:gray", marker="^", alpha=0.6, label="TM-100484 Run 38 (repeat)", zorder=3)
    ax.plot(th_grid, np.cos(np.radians(th_grid)) ** 2, "k:", lw=1.1, label=r"Newtonian $\cos^2\theta$")
    colors = ["#6baed6", "#3182bd", "#08519c", "#d95f0e"]
    for tag, col in zip(iso_ladder, colors):
        if tag in profiles and profiles[tag] and records[tag]["p0_pa"] is not None:
            ys = [profiles[tag][d]["p_over_p0_sim"] for d in th_grid]
            rc = records[tag]["cells_per_radius"]
            ax.plot(th_grid, ys, color=col, lw=1.8 if rc == 80 else 1.2, label=f"Arm A Isothermal AUSM+-up 1st (R/dx={rc})")
    if "adi_ausm_fo_r80" in profiles and profiles["adi_ausm_fo_r80"] and records["adi_ausm_fo_r80"]["p0_pa"] is not None:
        ys = [profiles["adi_ausm_fo_r80"][d]["p_over_p0_sim"] for d in th_grid]
        ax.plot(th_grid, ys, color="#2ca02c", ls="--", lw=1.3, label="Arm B Adiabatic AUSM+-up 1st (R/dx=80)")
    ax.set_xlabel(r"Circumferential angle $\theta$ [deg]")
    ax.set_ylabel(r"Normalized surface pressure $p / p_0$")
    ax.set_title("Arm A (cold isothermal wall): Grid convergence")
    ax.set_xlim(-105, 95)
    ax.set_ylim(-0.02, 1.15)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2, loc="lower center")

    ax = axes[1]
    ax.scatter([x for x, _ in r37_p_clean], [y for _, y in r37_p_clean], s=28, c="black", marker="o", label="TM-100484 Run 37", zorder=5)
    ax.plot(th_grid, np.cos(np.radians(th_grid)) ** 2, "k:", lw=1.1, label=r"Newtonian $\cos^2\theta$")
    scheme_styles = [
        ("iso_ausm_fo_r40", "Arm A AUSM+-up 1st (R/dx=40)", "#08519c", "-"),
        ("iso_ausm_muscl_r40", "Arm A AUSM+-up MUSCL (R/dx=40)", "#2ca02c", "-."),
        ("iso_rusanov_fo_r40", "Arm A Rusanov 1st (R/dx=40)", "#9467bd", "--"),
        ("iso_hllc_fo_r40", "Arm A HLLC 1st (R/dx=40)", "#d62728", "-"),
        ("adi_ausm_fo_r40", "Arm B Adiabatic AUSM+-up 1st (R/dx=40)", "#ff7f0e", ":"),
    ]
    for tag, lbl, col, ls in scheme_styles:
        if tag in profiles and profiles[tag] and records[tag]["p0_pa"] is not None:
            ys = [profiles[tag][d]["p_over_p0_sim"] for d in th_grid]
            ax.plot(th_grid, ys, color=col, ls=ls, lw=1.6, label=lbl)
    ax.set_xlabel(r"Circumferential angle $\theta$ [deg]")
    ax.set_title("Scheme cross-check at R/dx = 40 (Arm A vs Arm B)")
    ax.set_xlim(-105, 95)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="lower center")
    fig.suptitle(r"Wieting (1987, NASA TM-100484) Mach 6.47 Cylinder — Surface Pressure", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "surface_pressure.png", dpi=160)
    plt.close(fig)

    # Plot 2: Cold-Wall Heat Flux (Arm A grid ladder vs TM-100484 & 2-D Fay-Riddell)
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))
    ax = axes[0]
    ax.scatter([x for x, _ in r37_q], [y for _, y in r37_q], s=28, c="black", marker="o", label="TM-100484 Run 37 Q/Q0[cw]", zorder=5)
    ax.scatter([x for x, _ in r38_q], [y for _, y in r38_q], s=18, c="tab:gray", marker="^", alpha=0.6, label="TM-100484 Run 38 Q/Q0[cw]", zorder=4)
    for tag, col in zip(iso_ladder, colors):
        if tag in profiles and profiles[tag] and records[tag]["q0_wm2"] is not None:
            ys = [profiles[tag][d]["q_over_q0_sim"] for d in th_grid]
            rc = records[tag]["cells_per_radius"]
            ax.plot(th_grid, ys, color=col, lw=1.8 if rc == 80 else 1.2, label=f"Arm A AUSM+-up 1st (R/dx={rc})")
    if "iso_rusanov_fo_r40" in profiles and profiles["iso_rusanov_fo_r40"] and records["iso_rusanov_fo_r40"]["q0_wm2"]:
        ys = [profiles["iso_rusanov_fo_r40"][d]["q_over_q0_sim"] for d in th_grid]
        ax.plot(th_grid, ys, color="#9467bd", ls="--", lw=1.4, label="Arm A Rusanov 1st (R/dx=40)")
    ax.set_xlabel(r"Circumferential angle $\theta$ [deg]")
    ax.set_ylabel(r"Normalized cold-wall heat flux $q / q_0$")
    ax.set_title("Normalized cold-wall heat flux vs TM-100484")
    ax.set_xlim(-105, 95)
    ax.set_ylim(-0.1, 1.3)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper right")

    ax = axes[1]
    ax.scatter([x for x, _ in r37_q], [y * q0_tm / 1e3 for _, y in r37_q], s=28, c="black", marker="o", label=f"TM-100484 Run 37 (Q0={q0_tm/1e3:.0f} kW/m²)", zorder=5)
    ax.axhline(q0_fr / 1e3, color="tab:green", ls="--", lw=1.4, label=f"2-D Fay-Riddell (air, {q0_fr/1e3:.0f} kW/m²)")
    for tag, col in zip(iso_ladder, colors):
        if tag in profiles and profiles[tag] and records[tag]["q0_wm2"] is not None:
            ys = [profiles[tag][d]["q_wm2"] / 1e3 for d in th_grid]
            rc = records[tag]["cells_per_radius"]
            q0_kw = records[tag]["q0_wm2"] / 1e3
            ax.plot(th_grid, ys, color=col, lw=1.8 if rc == 80 else 1.2, label=f"Arm A AUSM+-up R/dx={rc} (q0={q0_kw:.1f} kW/m²)")
    if "iso_rusanov_fo_r40" in profiles and profiles["iso_rusanov_fo_r40"] and records["iso_rusanov_fo_r40"]["q0_wm2"]:
        ys = [profiles["iso_rusanov_fo_r40"][d]["q_wm2"] / 1e3 for d in th_grid]
        ax.plot(th_grid, ys, color="#9467bd", ls="--", lw=1.4, label=f"Arm A Rusanov R/dx=40 (q0={records['iso_rusanov_fo_r40']['q0_wm2']/1e3:.1f} kW/m²)")
    ax.set_xlabel(r"Circumferential angle $\theta$ [deg]")
    ax.set_ylabel(r"Cold-wall heat flux $q_w$ [kW/m²]")
    ax.set_title("Dimensional cold-wall heat flux [kW/m²]")
    ax.set_xlim(-105, 95)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2, loc="upper right")
    fig.suptitle(r"Wieting (1987, NASA TM-100484) Mach 6.47 Cylinder — Cold-Wall Heat Flux ($T_w = 530^\circ$R = 294.4 K)", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "surface_heatflux.png", dpi=160)
    plt.close(fig)

    # Plot 3: Grid Convergence & Scheme Comparison (Arm A & Arm B)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    iso_ok = [t for t in iso_ladder if t in records and records[t]["p0_pa"] is not None]
    r_iso = [records[t]["cells_per_radius"] for t in iso_ok]
    p0_iso = [records[t]["p0_pa"] / 1e3 for t in iso_ok]
    dr_iso = [records[t]["standoff_over_r"] for t in iso_ok]
    sym_iso = [max(records[t]["sym_p_max"], 1e-16) for t in iso_ok]

    adi_ok = [t for t in adi_ladder if t in records and records[t]["p0_pa"] is not None]
    r_adi = [records[t]["cells_per_radius"] for t in adi_ok]
    p0_adi = [records[t]["p0_pa"] / 1e3 for t in adi_ok]
    dr_adi = [records[t]["standoff_over_r"] for t in adi_ok]
    sym_adi = [max(records[t]["sym_p_max"], 1e-16) for t in adi_ok]

    ax = axes[0]
    if r_iso:
        ax.plot(r_iso, p0_iso, "o-", color="#d95f0e", lw=2, label="Arm A Isothermal AUSM+-up")
    if r_adi:
        ax.plot(r_adi, p0_adi, "s--", color="#08519c", lw=1.5, alpha=0.8, label="Arm B Adiabatic AUSM+-up")
    ax.axhline(p_t2_rp / 1e3, color="tab:green", ls="--", label=f"Rayleigh-Pitot ({p_t2_rp/1e3:.2f} kPa)")
    ax.axhline(p0_tm / 1e3, color="black", ls=":", label=f"TM-100484 P0 ({p0_tm/1e3:.2f} kPa)")
    for tag, lbl, mk, col in [("iso_rusanov_fo_r40", "Arm A Rusanov", "^", "#9467bd"), ("iso_hllc_fo_r40", "Arm A HLLC", "x", "#d62728")]:
        if tag in records and records[tag]["p0_pa"]:
            ax.scatter([40], [records[tag]["p0_pa"] / 1e3], marker=mk, s=60, color=col, label=lbl, zorder=5)
    ax.set_xscale("log", base=2)
    ax.set_xticks([10, 20, 40, 80])
    ax.set_xticklabels(["10", "20", "40", "80"])
    ax.set_xlabel(r"Resolution $R / \Delta x$")
    ax.set_ylabel(r"Stagnation pressure $p_0$ [kPa]")
    ax.set_title("Stagnation pressure convergence")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2)

    ax = axes[1]
    if r_iso:
        ax.plot(r_iso, dr_iso, "o-", color="#d95f0e", lw=2, label="Arm A Isothermal AUSM+-up")
    if r_adi:
        ax.plot(r_adi, dr_adi, "s--", color="#08519c", lw=1.5, alpha=0.8, label="Arm B Adiabatic AUSM+-up")
    ax.axhline(billig_dr, color="black", ls=":", label=f"Billig (1967) ({billig_dr:.3f})")
    for tag, lbl, mk, col in [("iso_rusanov_fo_r40", "Arm A Rusanov", "^", "#9467bd"), ("iso_hllc_fo_r40", "Arm A HLLC", "x", "#d62728")]:
        if tag in records and records[tag]["standoff_over_r"]:
            ax.scatter([40], [records[tag]["standoff_over_r"]], marker=mk, s=60, color=col, label=lbl, zorder=5)
    ax.set_xscale("log", base=2)
    ax.set_xticks([10, 20, 40, 80])
    ax.set_xticklabels(["10", "20", "40", "80"])
    ax.set_xlabel(r"Resolution $R / \Delta x$")
    ax.set_ylabel(r"Bow-shock standoff $\Delta / R$")
    ax.set_title("Bow-shock standoff convergence")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2)

    ax = axes[2]
    if r_iso:
        ax.semilogy(r_iso, sym_iso, "o-", color="#d95f0e", lw=2, label="Arm A Isothermal AUSM+-up")
    if r_adi:
        ax.semilogy(r_adi, sym_adi, "s--", color="#08519c", lw=1.5, alpha=0.8, label="Arm B Adiabatic AUSM+-up")
    ax.axhline(BANDS["G1_sym_p_max"], color="red", ls="--", label=f"Carbuncle band ({BANDS['G1_sym_p_max']})")
    for tag, lbl, mk, col in [("iso_rusanov_fo_r40", "Arm A Rusanov", "^", "#9467bd"), ("iso_hllc_fo_r40", "Arm A HLLC", "x", "#d62728")]:
        if tag in records and records[tag]["stop_reason"] != "non_finite" and records[tag]["sym_p_max"] is not None:
            ax.scatter([40], [max(records[tag]["sym_p_max"], 1e-16)], marker=mk, s=60, color=col, label=lbl, zorder=5)
    ax.set_xscale("log", base=2)
    ax.set_xticks([10, 20, 40, 80])
    ax.set_xticklabels(["10", "20", "40", "80"])
    ax.set_xlabel(r"Resolution $R / \Delta x$")
    ax.set_ylabel(r"Max $+y/-y$ pressure asymmetry / $p_0$")
    ax.set_title("Symmetry / carbuncle check")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.2)

    fig.suptitle("Wieting (1987) Mach 6.47 Cylinder — Grid Convergence & Flux Cross-Check", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "grid_convergence.png", dpi=160)
    plt.close(fig)

    # Plot 4: Arm C Stretched-Grid Stagnation Re_cell Convergence (Klopfer & Yee criterion)
    str_ladder = ["str_ausm_fo_re100", "str_ausm_fo_re30", "str_ausm_fo_re10", "str_ausm_fo_re3"]
    str_ok = [t for t in str_ladder if t in records and records[t].get("q0_wm2") is not None]
    if str_ok:
        fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4))
        re_iso = [records[t]["re_cell"] for t in iso_ok]
        q0_iso = [records[t]["q0_wm2"] / 1e3 for t in iso_ok]
        qrms_iso = [records[t]["q_norm_rms"] for t in iso_ok]

        re_str = [records[t]["re_cell"] for t in str_ok]
        q0_str = [records[t]["q0_wm2"] / 1e3 for t in str_ok]
        p0_str = [records[t]["p0_pa"] / 1e3 for t in str_ok]
        qrms_str = [records[t]["q_norm_rms"] for t in str_ok]

        ax = axes[0]
        if re_iso:
            ax.plot(re_iso, q0_iso, "o--", color="#08519c", lw=1.6, label="Arm A Uniform (R/dx = 10..80)")
        ax.plot(re_str, q0_str, "s-", color="#d95f0e", lw=2.0, label="Arm C Stretched (x/y clustered)")
        ax.axhline(q0_fr / 1e3, color="tab:green", ls="--", lw=1.4, label=f"2-D Fay-Riddell ({q0_fr/1e3:.0f} kW/m²)")
        ax.axhline(q0_tm / 1e3, color="black", ls=":", lw=1.4, label=f"TM-100484 Q0 ({q0_tm/1e3:.0f} kW/m²)")
        ax.axvline(3.0, color="red", ls="-.", lw=1.2, label="Klopfer & Yee (Re_cell = 3)")
        ax.set_xscale("log")
        ax.invert_xaxis()
        ax.set_xlabel(r"Stagnation cell Reynolds number $\mathrm{Re}_{\mathrm{cell}}$")
        ax.set_ylabel(r"Stagnation heat flux $q_0$ [kW/m²]")
        ax.set_title(r"$q_0$ vs $\mathrm{Re}_{\mathrm{cell}}$")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.2)

        ax = axes[1]
        if re_iso:
            ax.plot(re_iso, p0_iso, "o--", color="#08519c", lw=1.6, label="Arm A Uniform")
        ax.plot(re_str, p0_str, "s-", color="#d95f0e", lw=2.0, label="Arm C Stretched")
        ax.axhline(p_t2_rp / 1e3, color="tab:green", ls="--", lw=1.4, label=f"Rayleigh-Pitot ({p_t2_rp/1e3:.2f} kPa)")
        ax.axhline(p0_tm / 1e3, color="black", ls=":", lw=1.4, label=f"TM-100484 P0 ({p0_tm/1e3:.2f} kPa)")
        ax.axvline(3.0, color="red", ls="-.", lw=1.2, label="Klopfer & Yee (Re_cell = 3)")
        ax.set_xscale("log")
        ax.invert_xaxis()
        ax.set_xlabel(r"Stagnation cell Reynolds number $\mathrm{Re}_{\mathrm{cell}}$")
        ax.set_ylabel(r"Stagnation pressure $p_0$ [kPa]")
        ax.set_title(r"$p_0$ vs $\mathrm{Re}_{\mathrm{cell}}$")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.2)

        ax = axes[2]
        ax.scatter([x for x, _ in r37_q], [y * q0_tm / 1e3 for _, y in r37_q], s=24, c="black", marker="o", label="TM-100484 Run 37", zorder=5)
        ax.axhline(q0_fr / 1e3, color="tab:green", ls="--", lw=1.2, label="2-D Fay-Riddell")
        str_cols = ["#fdae6b", "#fd8d3c", "#e6550d", "#a63603"]
        for tag, col in zip(str_ok, str_cols):
            if tag in profiles and profiles[tag]:
                ys = [profiles[tag][d]["q_wm2"] / 1e3 for d in th_grid]
                re_c = records[tag]["re_cell"]
                q0_kw = records[tag]["q0_wm2"] / 1e3
                ax.plot(th_grid, ys, color=col, lw=1.6, label=f"Re_cell={re_c:.0f} (q0={q0_kw:.0f} kW/m²)")
        ax.set_xlabel(r"Circumferential angle $\theta$ [deg]")
        ax.set_ylabel(r"Cold-wall heat flux $q_w$ [kW/m²]")
        ax.set_title("Arm C stretched-grid heat-flux profiles")
        ax.set_xlim(-105, 95)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7.0, loc="upper right")

        fig.suptitle(r"Wieting (1987) Mach 6.47 Cylinder — Arm C Wall-Clustered Stretched Grid ($\mathrm{Re}_{\mathrm{cell}} \to 3$)", fontsize=11)
        fig.tight_layout()
        fig.savefig(PLOTS_DIR / "stretched_recell_convergence.png", dpi=160)
        plt.close(fig)

    print(f"Wrote plots to {PLOTS_DIR}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--only", nargs="+", default=None)
    ap.add_argument("--plot", action="store_true")
    args = ap.parse_args()

    if args.plan:
        cmd_plan()
    if args.build:
        cmd_build()
    if args.run:
        cmd_run(only_tags=args.only)
    if args.plot:
        cmd_plot()


if __name__ == "__main__":
    main()
