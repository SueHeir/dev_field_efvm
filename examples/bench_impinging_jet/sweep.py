#!/usr/bin/env python3
"""Evaluate all validation gates, generate out/report.md, and regenerate plots
for examples/bench_impinging_jet/ from committed JSON records and digitised
primary-paper data.

All pass bands below were declared BEFORE running the sweep and are NEVER
widened to make a case pass.

Gates:
  G1. Normal-force coefficient C_F vs Lamont & Hunt (1980) Eq. (2):
      |C_F - C_F,theory| / C_F,theory <= 0.10 (10%) at every plate station.
      WITHHELD in the Euler arm, as G5 is: see FORCE_WITHHELD.
  G2. Plate-shock standoff height (z_TS/z_TM) vs Lamont & Hunt (1980) Fig. 8
      (Semiletenko & Uskov 1972 correlation + Snedeker & Donaldson 1965 sonic):
      |z_TS/z_TM - (z_TS/z_TM)_SU| <= 0.12 for first-shock-cell stations
      (0.3 <= z_TP/z_TM <= 2.4); N/A beyond the first shock cell.
  G3. Centreline stagnation pressure p_stag/p_0 vs Donaldson & Snedeker (1971)
      Fig. 15 (p. 300): |p_stag/p_0 - ref| <= 0.12 at every plate station.
  G4. Radial wall-pressure profile vs Donaldson & Snedeker (1971) Fig. 14(a)
      (PR=1.42, z/D=1.96 & 7.32) and Fig. 13 (PR=3.57, z/D=7.32):
      RMS normalised pressure error <= 0.15 over the digitised radial range.
  G5. Grid self-convergence at z/D = 1.96 (16 vs 24 cells/D):
      |Delta p_stag|/p_stag <= 0.05 and |Delta C_F|/C_F <= 0.05.

Stagnation-bubble occurrence is RECORDED ONLY and NEVER GATED (Kalghatgi &
Hunt 1976; Chief of Staff review 2026-12-05).

Usage:
    python3 examples/bench_impinging_jet/sweep.py          # report + plots
"""

from __future__ import annotations

import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
JSON_DIR = HERE / "out" / "json"
JSON_RANS_DIR = HERE / "out" / "json_rans"
REPORT_PATH = HERE / "out" / "report.md"
PLOT_DIR = HERE / "plots"
REF_PATH = HERE / "reference" / "digitised_reference.json"

# ─── Pre-run declared pass bands ─────────────────────────────────────────────

BAND_CF_REL = 0.10        # Gate 1: |C_F - C_F_theory| / C_F_theory <= 10%
BAND_SHOCK_ZTM = 0.12     # Gate 2: |z_TS/z_TM - z_TS/z_TM_SU| <= 0.12
BAND_PSTAG_ABS = 0.12     # Gate 3: |p_stag/p0 - ref| <= 0.12
BAND_RADIAL_RMS = 0.15    # Gate 4: RMS radial profile error <= 0.15
BAND_GRID_REL = 0.05      # Gate 5: 16 vs 24 cells/D relative change <= 5%

# Gates that use the plate force are not graded in the Euler arm.
FORCE_WITHHELD = "the Euler plate force does not settle and its verdict depends on the averaging window"


def force_window_table(recs: dict[str, dict]) -> list[str]:
    """The Euler plate-force check for two averaging windows, from the recorded histories."""
    lines = [
        "The force check over two windows, from the histories in `out/json` (every 100 steps, so "
        "the means differ slightly from the recorded ones):",
        "",
        "| Station | 3 to 10 crossings | 5 to 10 crossings |",
        "|---|---|---|",
    ]
    changed = 0
    for cid, rec in sorted(recs.items()):
        if not cid.endswith("_n16") or rec["c_f"] is None:
            continue
        cells, within = [], []
        for start in (3.0, 5.0):
            force = [h["c_f"] for h in rec["history"] if h["crossings"] >= start]
            mean, theory = sum(force) / len(force), rec["c_f_theory"]
            err = abs(mean - theory) / theory
            within.append(err <= BAND_CF_REL)
            cells.append(f"{mean:.3f}, {100 * err:.1f}% off, {'inside' if within[-1] else 'outside'} the band")
        changed += within[0] != within[1]
        lines.append(f"| `{cid}` | {cells[0]} | {cells[1]} |")
    return [*lines, "", f"{changed} of these checks change with the window.", ""]


def interp_linear(xs: list[float], ys: list[float], x: float) -> float | None:
    if not xs or x < xs[0] - 1e-9 or x > xs[-1] + 1e-9:
        return None
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            t = (x - xs[i]) / max(xs[i + 1] - xs[i], 1e-15)
            return ys[i] + t * (ys[i + 1] - ys[i])
    return None


def is_dead(rec: dict) -> bool:
    pos = rec.get("positivity", {})
    if pos.get("worst_bad_cells", 0) > 0:
        return True
    min_rho = pos.get("min_rho")
    min_p = pos.get("min_p")
    if min_rho is None or min_p is None:
        return True
    if not (math.isfinite(min_rho) and math.isfinite(min_p)):
        return True
    return min_rho <= 0.0 or min_p <= 0.0


def load_records(directory: pathlib.Path = JSON_DIR) -> dict[str, dict]:
    recs = {}
    if not directory.exists():
        return recs
    for p in sorted(directory.glob("*.json")):
        d = json.loads(p.read_text())
        recs[d["case_id"]] = d
    return recs


def eval_gates(recs: dict[str, dict], ref: dict, prefix: str = "") -> tuple[list[dict], list[dict]]:
    # Free-jet Mach disk locations from our free-jet runs (for Fig. 8 normalisation)
    xm_by_pr: dict[float, float] = {}
    for rec in recs.values():
        if rec["mode"] == "free_jet" and not is_dead(rec) and rec.get("xm_over_d"):
            xm_by_pr[round(rec["pr_exit"], 2)] = float(rec["xm_over_d"])

    # Digitised Semiletenko & Uskov curve (Lamont & Hunt Fig. 8)
    su_pts = sorted(
        [p for p in ref["lamont_hunt_1980_fig8"]["points"] if p["series"] == "Semiletenko_Uskov_1972_curve"],
        key=lambda q: q["z_tp_over_z_tm"],
    )
    su_x = [p["z_tp_over_z_tm"] for p in su_pts]
    su_y = [p["z_ts_over_z_tm"] for p in su_pts]

    # Digitised Donaldson & Snedeker Fig. 15
    fig15_by_pr: dict[float, tuple[list[float], list[float]]] = {}
    for pr in (1.42, 3.57):
        pts = sorted(
            [p for p in ref["donaldson_snedeker_1971_fig15"]["points"] if abs(p["pr_exit"] - pr) < 0.05],
            key=lambda q: q["z_over_d"],
        )
        fig15_by_pr[pr] = ([p["z_over_d"] for p in pts], [p["p_stag_over_p0"] for p in pts])

    # Digitised radial profiles
    fig14a_pts = ref["donaldson_snedeker_1971_fig14a"]["points"]
    fig13_pts = ref["donaldson_snedeker_1971_fig13"]["points"]

    force_settles = prefix != ""
    gate_rows: list[dict] = []
    station_rows: list[dict] = []

    # Primary n=16 stations
    primary_stations = [
        (1.42, 1.96, f"{prefix}pr1.42_z1.96_n16"),
        (1.42, 5.00, f"{prefix}pr1.42_z5.00_n16"),
        (1.42, 7.32, f"{prefix}pr1.42_z7.32_n16"),
        (1.42, 10.00, f"{prefix}pr1.42_z10.00_n16"),
        (3.57, 1.96, f"{prefix}pr3.57_z1.96_n16"),
        (3.57, 5.00, f"{prefix}pr3.57_z5.00_n16"),
        (3.57, 7.32, f"{prefix}pr3.57_z7.32_n16"),
        (3.57, 10.00, f"{prefix}pr3.57_z10.00_n16"),
    ]

    for pr, zd, cid in primary_stations:
        rec = recs.get(cid)
        if rec is None:
            station_rows.append({"case_id": cid, "pr": pr, "zd": zd, "status": "MISSING"})
            for g in ("G1_CF", "G2_Standoff", "G3_Pstag"):
                gate_rows.append({"gate": g, "station": cid, "measured": "—", "reference": "—", "band": "—", "verdict": "WITHHELD"})
            continue

        dead = is_dead(rec)
        cf = rec["c_f"]
        cf_th = rec["c_f_theory"]
        cf_err = abs(cf - cf_th) / cf_th if cf is not None else float("nan")
        g1_v = "WITHHELD" if dead or not force_settles else ("PASS" if cf_err <= BAND_CF_REL else "FAIL")
        gate_rows.append({
            "gate": "G1_CF",
            "station": cid,
            "measured": f"{cf:.4f} (rel {100*cf_err:.1f}%)",
            "reference": f"{cf_th:.4f} (LH80 Eq. 2)",
            "band": f"<= {100*BAND_CF_REL:.0f}%",
            "verdict": g1_v,
        })

        # G2: Plate-shock standoff (first shock cell only, 0.3 <= z_TP/z_TM <= 2.4)
        xm = xm_by_pr.get(pr)
        zs = rec.get("z_shock_over_d")
        if dead or xm is None:
            g2_v, g2_m, g2_r = "WITHHELD", "—", "—"
        else:
            ztp_ztm = zd / xm
            if 0.30 <= ztp_ztm <= 2.40 and zs is not None:
                zts_ztm = zs / xm
                ref_zts = interp_linear(su_x, su_y, ztp_ztm)
                if ref_zts is not None:
                    diff = abs(zts_ztm - ref_zts)
                    g2_v = "PASS" if diff <= BAND_SHOCK_ZTM else "FAIL"
                    g2_m = f"zTS/zTM={zts_ztm:.3f}, Δ/zTM={ztp_ztm - zts_ztm:.3f}"
                    g2_r = f"{ref_zts:.3f} (LH80 Fig. 8, zTP/zTM={ztp_ztm:.2f})"
                else:
                    g2_v, g2_m, g2_r = "N/A", f"zTP/zTM={ztp_ztm:.2f}", "outside Fig. 8"
            else:
                g2_v = "N/A"
                g2_m = f"Δ/D={rec['standoff_over_d']:.2f}" if rec.get("standoff_over_d") is not None else "no supersonic shock"
                g2_r = f"zTP/zTM={ztp_ztm:.2f} > 2.4 (past 1st cell)"
        gate_rows.append({
            "gate": "G2_Standoff",
            "station": cid,
            "measured": g2_m,
            "reference": g2_r,
            "band": f"|Δ(zTS/zTM)| <= {BAND_SHOCK_ZTM:.2f}",
            "verdict": g2_v,
        })

        # G3: Centreline stagnation pressure vs DS71 Fig. 15
        p_stag = rec["p_stag_over_p0"]
        f15_x, f15_y = fig15_by_pr[pr]
        p_ref = interp_linear(f15_x, f15_y, zd)
        if dead or p_stag is None or p_ref is None:
            g3_v, g3_m, g3_r = "WITHHELD", "—", "—"
        else:
            dp = abs(p_stag - p_ref)
            g3_v = "PASS" if dp <= BAND_PSTAG_ABS else "FAIL"
            g3_m = f"{p_stag:.4f} (|Δ|={dp:.4f})"
            g3_r = f"{p_ref:.4f} (DS71 Fig. 15)"
        gate_rows.append({
            "gate": "G3_Pstag",
            "station": cid,
            "measured": g3_m,
            "reference": g3_r,
            "band": f"|Δ(p/p0)| <= {BAND_PSTAG_ABS:.2f}",
            "verdict": g3_v,
        })

        station_rows.append({
            "case_id": cid,
            "pr": pr,
            "zd": zd,
            "status": "!dead" if dead else ("OK" if rec["converged"] else "!cap"),
            "rec": rec,
            "g1": g1_v,
            "g2": g2_v,
            "g3": g3_v,
        })

    # G4: Radial wall-pressure profiles at the 3 published stations
    radial_checks = [
        (f"{prefix}pr1.42_z1.96_n16", "p_norm_gauge",
         [(p["r_over_d"], p["p_norm_gauge"]) for p in fig14a_pts if abs(p["z_over_d"] - 1.96) < 0.05],
         "DS71 Fig. 14(a) z/D=1.96"),
        (f"{prefix}pr1.42_z7.32_n16", "p_norm_gauge",
         [(p["r_over_d"], p["p_norm_gauge"]) for p in fig14a_pts if abs(p["z_over_d"] - 7.32) < 0.05],
         "DS71 Fig. 14(a) z/D=7.32"),
        (f"{prefix}pr3.57_z7.32_n16", "p_over_p_stag",
         [(p["r_over_d"], p["p_over_p_stag"]) for p in fig13_pts],
         "DS71 Fig. 13 z/D=7.32"),
    ]
    for cid, field, ref_pts, label in radial_checks:
        rec = recs.get(cid)
        if rec is None or is_dead(rec):
            gate_rows.append({
                "gate": "G4_Radial",
                "station": cid,
                "measured": "—",
                "reference": label,
                "band": f"RMS <= {BAND_RADIAL_RMS:.2f}",
                "verdict": "WITHHELD",
            })
            continue
        prof = rec["radial_profile"]
        sim_r = [p["r_over_d"] for p in prof]
        sim_v = [p[field] for p in prof]
        sq_errs = []
        for rr, rv in ref_pts:
            sv = interp_linear(sim_r, sim_v, rr)
            if sv is not None:
                sq_errs.append((sv - rv) ** 2)
        rms = math.sqrt(sum(sq_errs) / len(sq_errs)) if sq_errs else float("nan")
        verdict = "PASS" if rms <= BAND_RADIAL_RMS else "FAIL"
        gate_rows.append({
            "gate": "G4_Radial",
            "station": cid,
            "measured": f"RMS={rms:.4f} ({len(sq_errs)} pts)",
            "reference": label,
            "band": f"RMS <= {BAND_RADIAL_RMS:.2f}",
            "verdict": verdict,
        })

    # G5: Grid self-convergence (16 vs 24 cells/D at z/D=1.96)
    for pr in (1.42, 3.57):
        c16 = f"{prefix}pr{pr:.2f}_z1.96_n16"
        c24 = f"{prefix}pr{pr:.2f}_z1.96_n24"
        r16, r24 = recs.get(c16), recs.get(c24)
        if r16 is None or r24 is None or is_dead(r16) or is_dead(r24):
            gate_rows.append({
                "gate": "G5_GridConv",
                "station": f"{prefix}pr{pr:.2f}_z1.96 (16 vs 24)",
                "measured": "—",
                "reference": "self-convergence",
                "band": f"<= {100*BAND_GRID_REL:.0f}%",
                "verdict": "WITHHELD",
            })
            continue
        dp = abs(r24["p_stag_over_p0"] - r16["p_stag_over_p0"]) / max(abs(r24["p_stag_over_p0"]), 1e-9)
        dc = abs(r24["c_f"] - r16["c_f"]) / max(abs(r24["c_f"]), 1e-9)
        verdict = "PASS" if (dp <= BAND_GRID_REL and dc <= BAND_GRID_REL) else "FAIL"
        if not force_settles:
            verdict = "WITHHELD"
        gate_rows.append({
            "gate": "G5_GridConv",
            "station": f"{prefix}pr{pr:.2f}_z1.96 (16 vs 24)",
            "measured": f"Δp_stag={100*dp:.2f}%, ΔC_F={100*dc:.2f}%",
            "reference": "n=16 vs n=24",
            "band": f"<= {100*BAND_GRID_REL:.0f}%",
            "verdict": verdict,
        })

    return station_rows, gate_rows


def _format_run_table(recs: dict[str, dict], show_rans: bool) -> list[str]:
    if show_rans:
        lines = [
            "| case_id | host | arch | grid (nx×ny) | steps | cross | avg | wall (s) | conv | min_rho | min_p (Pa) | bad_cells | p_stag/p0 | C_F | C_F(r≤2D) | C_F_th | z_shock/D | Δ/D | max(μ_t/μ) | max(χ) | min(β2*/β2) | y+_max | bubble (rec only) |",
            "|---|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
        ]
    else:
        lines = [
            "| case_id | host | arch | grid (nx×ny) | steps | cross | avg | wall (s) | conv | min_rho | min_p (Pa) | bad_cells | p_stag/p0 | C_F | C_F_th | z_shock/D | Δ/D | bubble (rec only) |",
            "|---|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|",
        ]
    for cid, rec in sorted(recs.items()):
        pos = rec["positivity"]
        avg = rec.get("avg_samples", 0)
        p_s = f"{rec['p_stag_over_p0']:.4f}" if rec["p_stag_over_p0"] is not None else "—"
        cf = f"{rec['c_f']:.4f}" if rec["c_f"] is not None else "—"
        cf2 = f"{rec['c_f_core_2d']:.4f}" if rec.get("c_f_core_2d") is not None else "—"
        zs = f"{rec['z_shock_over_d']:.3f}" if rec["z_shock_over_d"] is not None else (
            f"xM={rec['xm_over_d']:.3f}" if rec.get("xm_over_d") is not None else "—"
        )
        st = f"{rec['standoff_over_d']:.3f}" if rec["standoff_over_d"] is not None else "—"
        bub = "—"
        if rec.get("stagnation_bubble_detected") is not None:
            bub = f"{'YES' if rec['stagnation_bubble_detected'] else 'no'} (pmax/ps={rec['p_max_over_p_stag']:.3f}, inw={rec['has_inward_flow']})"
        conv = "yes" if rec["converged"] else ("!cap" if rec["hit_wall_cap"] else "max_x")
        if show_rans:
            mut = f"{rec['max_mut_ratio']:.1f}" if rec.get("max_mut_ratio") is not None else "—"
            chi = f"{rec['max_chi_omega']:.3e}" if rec.get("max_chi_omega") is not None else "—"
            b2 = f"{rec['min_beta2_ratio']:.4f}" if rec.get("min_beta2_ratio") is not None else "—"
            yp = f"{rec['plate_y_plus_max']:.1f}" if rec.get("plate_y_plus_max") is not None else "—"
            lines.append(
                f"| `{cid}` | {rec['host']} | {rec['arch']} | {rec['nx']}×{rec['ny']} | {rec['steps']} | "
                f"{rec['crossings']:.2f} | {avg} | {rec['wall_secs']:.1f} | {conv} | {pos['min_rho']:.3e} | "
                f"{pos['min_p']:.2e} | {pos['worst_bad_cells']} | {p_s} | {cf} | {cf2} | {rec['c_f_theory']:.4f} | "
                f"{zs} | {st} | {mut} | {chi} | {b2} | {yp} | {bub} |"
            )
        else:
            lines.append(
                f"| `{cid}` | {rec['host']} | {rec['arch']} | {rec['nx']}×{rec['ny']} | {rec['steps']} | "
                f"{rec['crossings']:.2f} | {avg} | {rec['wall_secs']:.1f} | {conv} | {pos['min_rho']:.3e} | "
                f"{pos['min_p']:.2e} | {pos['worst_bad_cells']} | {p_s} | {cf} | {rec['c_f_theory']:.4f} | "
                f"{zs} | {st} | {bub} |"
            )
    return lines


def _format_gate_table(gate_rows: list[dict]) -> tuple[list[str], dict[str, int]]:
    lines = [
        "| Gate | Station | Measured | Reference | Band | Verdict |",
        "|---|---|---|---|---|---|",
    ]
    counts = {"PASS": 0, "FAIL": 0, "N/A": 0, "WITHHELD": 0}
    for g in gate_rows:
        counts[g["verdict"]] = counts.get(g["verdict"], 0) + 1
        lines.append(
            f"| {g['gate']} | `{g['station']}` | {g['measured']} | {g['reference']} | {g['band']} | **{g['verdict']}** |"
        )
    lines += [
        "",
        f"**Totals:** {counts['PASS']} PASS, {counts['FAIL']} FAIL, {counts['N/A']} N/A, {counts['WITHHELD']} WITHHELD.",
        "",
    ]
    return lines, counts


def write_report(
    euler_recs: dict[str, dict],
    euler_gates: list[dict],
    rans_recs: dict[str, dict],
    rans_gates: list[dict],
) -> None:
    REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# `bench_impinging_jet` — Machine-Generated Sweep Report",
        "",
        "## 1. Inviscid Euler Arm — Run Summary & Positivity Record",
        "",
    ]
    lines += _format_run_table(euler_recs, show_rans=False)
    lines += ["", "## 2. Inviscid Euler Arm — Gate Verdicts (Pre-Run Declared Bands)", ""]
    g_lines, _ = _format_gate_table(euler_gates)
    lines += g_lines
    lines += [f"`G1_CF` and `G5_GridConv` are WITHHELD, passes and fails alike, because {FORCE_WITHHELD}.", ""]
    lines += force_window_table(euler_recs)

    if rans_recs:
        lines += [
            "## 3. RANS SST-Pope Arm (`AxisymmetricMesh` + `AxisymViscousPlugin` + `SstPlugin`, `pope_round_jet = true`) — Run Summary & Turbulence Record",
            "",
        ]
        lines += _format_run_table(rans_recs, show_rans=True)
        lines += ["", "## 4. RANS SST-Pope Arm — Gate Verdicts (Same Pre-Run Declared Bands)", ""]
        rg_lines, _ = _format_gate_table(rans_gates)
        lines += rg_lines

    REPORT_PATH.write_text("\n".join(lines) + "\n")


def make_plots(euler_recs: dict[str, dict], rans_recs: dict[str, dict], ref: dict) -> bool:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("[plots skipped: matplotlib/numpy not available]")
        return False

    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    has_rans = bool(rans_recs)

    # ── Plot 1: Centreline stagnation pressure vs Donaldson & Snedeker Fig. 15 ─
    fig, ax = plt.subplots(figsize=(8.8, 5.4), dpi=150)
    for pr, col, mk, lbl in [
        (1.42, "#1f77b4", "o", r"$p_e/p_a = 1.42$ ($p_a/p_0 = 0.372$)"),
        (3.57, "#d62728", "s", r"$p_e/p_a = 3.57$ ($p_a/p_0 = 0.148$)"),
    ]:
        pts = sorted(
            [p for p in ref["donaldson_snedeker_1971_fig15"]["points"] if abs(p["pr_exit"] - pr) < 0.05],
            key=lambda q: q["z_over_d"],
        )
        rx = [p["z_over_d"] for p in pts]
        ry = [p["p_stag_over_p0"] for p in pts]
        ax.plot(rx, ry, "--", color=col, lw=1.6, alpha=0.85, label=f"DS71 Fig. 15 {lbl}")
        ax.fill_between(rx, [y - BAND_PSTAG_ABS for y in ry], [y + BAND_PSTAG_ABS for y in ry],
                        color=col, alpha=0.10)

        sx, sy = [], []
        for zd in (1.96, 5.00, 7.32, 10.00):
            r = euler_recs.get(f"pr{pr:.2f}_z{zd:.2f}_n16")
            if r and not is_dead(r) and r["p_stag_over_p0"] is not None:
                sx.append(zd)
                sy.append(r["p_stag_over_p0"])
        if sx:
            ax.plot(sx, sy, mk, color=col, ms=7.5, mfc="white", mec=col, mew=1.6,
                    label=f"Euler r–z (16/D) PR={pr}")

        if has_rans:
            tx, ty = [], []
            for zd in (1.96, 5.00, 7.32, 10.00):
                r = rans_recs.get(f"sst_pope_pr{pr:.2f}_z{zd:.2f}_n16")
                if r and not is_dead(r) and r["p_stag_over_p0"] is not None:
                    tx.append(zd)
                    ty.append(r["p_stag_over_p0"])
            if tx:
                ax.plot(tx, ty, mk + "-", color=col, ms=7.5, mfc=col, mec="k", mew=0.9, lw=1.4,
                        label=f"RANS SST-Pope (16/D) PR={pr}")

    ax.set_xlabel(r"Nozzle-to-plate spacing $z / D$")
    ax.set_ylabel(r"Centreline stagnation pressure $p_{\mathrm{stag}} / p_0$")
    ax.set_title("Centreline Stagnation Pressure vs. Donaldson & Snedeker (1971) Fig. 15")
    ax.set_xlim(0.5, 13.0)
    ax.set_ylim(0.15, 1.05)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.0, loc="best", ncol=2 if has_rans else 1)
    plt.tight_layout()
    plt.savefig(PLOT_DIR / "stagnation_pressure.png")
    plt.close()

    # ── Plot 2: Radial wall-pressure profiles (DS71 Fig. 14a & Fig. 13) ──────
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.6), dpi=150)

    # Panel A: PR=1.42, z/D=1.96
    ax = axes[0]
    ref14_196 = sorted([p for p in ref["donaldson_snedeker_1971_fig14a"]["points"] if abs(p["z_over_d"] - 1.96) < 0.05], key=lambda q: q["r_over_d"])
    ax.plot([p["r_over_d"] for p in ref14_196], [p["p_norm_gauge"] for p in ref14_196], "ko-", ms=4, lw=1.4, label="DS71 Fig. 14(a)")
    r_eu = euler_recs.get("pr1.42_z1.96_n16")
    if r_eu and not is_dead(r_eu):
        ax.plot([p["r_over_d"] for p in r_eu["radial_profile"]], [p["p_norm_gauge"] for p in r_eu["radial_profile"]],
                "--", color="#7f7f7f", lw=1.5, label="Euler n=16/D")
    if has_rans:
        for n, ls, col in [(8, ":", "#ff7f0e"), (16, "-", "#1f77b4"), (24, "-.", "#2ca02c")]:
            r = rans_recs.get(f"sst_pope_pr1.42_z1.96_n{n}")
            if r and not is_dead(r):
                ax.plot([p["r_over_d"] for p in r["radial_profile"]], [p["p_norm_gauge"] for p in r["radial_profile"]],
                        ls, color=col, lw=1.7, label=f"SST-Pope n={n}/D")
    else:
        for n, ls, col in [(8, ":", "#888"), (24, "--", "#2ca02c")]:
            r = euler_recs.get(f"pr1.42_z1.96_n{n}")
            if r and not is_dead(r):
                ax.plot([p["r_over_d"] for p in r["radial_profile"]], [p["p_norm_gauge"] for p in r["radial_profile"]],
                        ls, color=col, lw=1.5, label=f"Euler n={n}/D")
    ax.set_xlim(0, 2.5)
    ax.set_ylim(-0.05, 1.15)
    ax.set_xlabel(r"$r / D$")
    ax.set_ylabel(r"$(p - p_a)/(p_{\mathrm{stag}} - p_a)$")
    ax.set_title(r"$p_e/p_a=1.42,\ z/D=1.96$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8)

    # Panel B: PR=1.42, z/D=7.32
    ax = axes[1]
    ref14_732 = sorted([p for p in ref["donaldson_snedeker_1971_fig14a"]["points"] if abs(p["z_over_d"] - 7.32) < 0.05], key=lambda q: q["r_over_d"])
    ax.plot([p["r_over_d"] for p in ref14_732], [p["p_norm_gauge"] for p in ref14_732], "ko-", ms=4, lw=1.4, label="DS71 Fig. 14(a)")
    r_eu = euler_recs.get("pr1.42_z7.32_n16")
    if r_eu and not is_dead(r_eu):
        ax.plot([p["r_over_d"] for p in r_eu["radial_profile"]], [p["p_norm_gauge"] for p in r_eu["radial_profile"]],
                "--", color="#7f7f7f", lw=1.5, label="Euler n=16/D")
    r_rn = rans_recs.get("sst_pope_pr1.42_z7.32_n16")
    if r_rn and not is_dead(r_rn):
        ax.plot([p["r_over_d"] for p in r_rn["radial_profile"]], [p["p_norm_gauge"] for p in r_rn["radial_profile"]],
                "-", color="#1f77b4", lw=1.9, label="SST-Pope n=16/D")
    ax.set_xlim(0, 3.5)
    ax.set_ylim(-0.05, 1.15)
    ax.set_xlabel(r"$r / D$")
    ax.set_ylabel(r"$(p - p_a)/(p_{\mathrm{stag}} - p_a)$")
    ax.set_title(r"$p_e/p_a=1.42,\ z/D=7.32$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    # Panel C: PR=3.57, z/D=7.32
    ax = axes[2]
    ref13 = sorted(ref["donaldson_snedeker_1971_fig13"]["points"], key=lambda q: q["r_over_d"])
    ax.plot([p["r_over_d"] for p in ref13], [p["p_over_p_stag"] for p in ref13], "ko-", ms=4, lw=1.4, label="DS71 Fig. 13")
    r_eu = euler_recs.get("pr3.57_z7.32_n16")
    if r_eu and not is_dead(r_eu):
        ax.plot([p["r_over_d"] for p in r_eu["radial_profile"]], [p["p_over_p_stag"] for p in r_eu["radial_profile"]],
                "--", color="#7f7f7f", lw=1.5, label="Euler n=16/D")
    r_rn = rans_recs.get("sst_pope_pr3.57_z7.32_n16")
    if r_rn and not is_dead(r_rn):
        ax.plot([p["r_over_d"] for p in r_rn["radial_profile"]], [p["p_over_p_stag"] for p in r_rn["radial_profile"]],
                "-", color="#d62728", lw=1.9, label="SST-Pope n=16/D")
    ax.set_xlim(0, 2.0)
    ax.set_ylim(0.2, 1.35)
    ax.set_xlabel(r"$r / D$")
    ax.set_ylabel(r"$p / p_{\mathrm{stag}}$")
    ax.set_title(r"$p_e/p_a=3.57,\ z/D=7.32$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(PLOT_DIR / "radial_wall_pressure.png")
    plt.close()

    # ── Plot 3: Normal-force coefficient C_F & Plate-shock standoff (LH80) ───
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8), dpi=150)

    # Left: C_F vs z/D
    for pr, col, mk in [(1.42, "#1f77b4", "o"), (3.57, "#d62728", "s")]:
        sx, sy, tx, ty = [], [], [], []
        cf_th = None
        for zd in (1.96, 5.00, 7.32, 10.00):
            r = euler_recs.get(f"pr{pr:.2f}_z{zd:.2f}_n16")
            if r and not is_dead(r) and r["c_f"] is not None:
                sx.append(zd)
                sy.append(r["c_f"])
                cf_th = r["c_f_theory"]
            rr = rans_recs.get(f"sst_pope_pr{pr:.2f}_z{zd:.2f}_n16")
            if rr and not is_dead(rr) and rr["c_f"] is not None:
                tx.append(zd)
                ty.append(rr["c_f"])
                cf_th = rr["c_f_theory"]
        if cf_th is not None:
            ax1.axhline(cf_th, color=col, ls="--", lw=1.3, label=f"LH80 Eq. (2) PR={pr} ({cf_th:.3f})")
            ax1.axhspan(cf_th * (1 - BAND_CF_REL), cf_th * (1 + BAND_CF_REL), color=col, alpha=0.08)
        if sx:
            ax1.plot(sx, sy, mk + ":", color=col, ms=6.5, mfc="white", mec=col, mew=1.4, lw=1.1, label=f"Euler PR={pr}")
        if tx:
            ax1.plot(tx, ty, mk + "-", color=col, ms=7.0, mfc=col, mec="k", mew=0.8, lw=1.6, label=f"SST-Pope PR={pr}")
    ax1.set_xlabel(r"Nozzle-to-plate spacing $z / D$")
    ax1.set_ylabel(r"Normal-force coefficient $C_F = F_P / (p_0 A_N)$")
    ax1.set_title("Integral Normal-Force Gate (Lamont & Hunt 1980 Eq. 2)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=7.5, ncol=2 if has_rans else 1)

    # Right: Plate-shock location z_TS/z_TM vs z_TP/z_TM (LH80 Fig. 8)
    su = sorted([p for p in ref["lamont_hunt_1980_fig8"]["points"] if p["series"] == "Semiletenko_Uskov_1972_curve"], key=lambda q: q["z_tp_over_z_tm"])
    sd = [p for p in ref["lamont_hunt_1980_fig8"]["points"] if p["series"] == "Snedeker_Donaldson_1965_sonic"]
    gh = [p for p in ref["lamont_hunt_1980_fig8"]["points"] if p["series"] == "Gummer_Hunt_1971_sonic"]
    sux = [p["z_tp_over_z_tm"] for p in su]
    suy = [p["z_ts_over_z_tm"] for p in su]
    ax2.plot(sux, suy, "k-", lw=1.6, label="Semiletenko & Uskov (1972)")
    ax2.fill_between(sux, [y - BAND_SHOCK_ZTM for y in suy], [y + BAND_SHOCK_ZTM for y in suy], color="k", alpha=0.10, label=f"±{BAND_SHOCK_ZTM:.2f} gate band")
    ax2.plot([p["z_tp_over_z_tm"] for p in sd], [p["z_ts_over_z_tm"] for p in sd], "ko", ms=5.5, label="Snedeker & Donaldson (1965) sonic")
    ax2.plot([p["z_tp_over_z_tm"] for p in gh], [p["z_ts_over_z_tm"] for p in gh], "k^", ms=5.5, label="Gummer & Hunt (1971) sonic")

    for pr, col, mk in [(1.42, "#1f77b4", "o"), (3.57, "#d62728", "s")]:
        fj = euler_recs.get(f"pr{pr:.2f}_freejet_n16")
        r = euler_recs.get(f"pr{pr:.2f}_z1.96_n16")
        if fj and r and not is_dead(fj) and not is_dead(r) and fj.get("xm_over_d") and r.get("z_shock_over_d"):
            xm = fj["xm_over_d"]
            if 0.3 <= 1.96 / xm <= 2.4:
                ax2.plot(1.96 / xm, r["z_shock_over_d"] / xm, mk, color=col, ms=8.5, mfc="white", mec=col, mew=1.6, label=f"Euler PR={pr}, z/D=1.96")
        fj_r = rans_recs.get(f"sst_pope_pr{pr:.2f}_freejet_n16")
        r_r = rans_recs.get(f"sst_pope_pr{pr:.2f}_z1.96_n16")
        if fj_r and r_r and not is_dead(fj_r) and not is_dead(r_r) and fj_r.get("xm_over_d") and r_r.get("z_shock_over_d"):
            xm = fj_r["xm_over_d"]
            if 0.3 <= 1.96 / xm <= 2.4:
                ax2.plot(1.96 / xm, r_r["z_shock_over_d"] / xm, mk, color=col, ms=9.0, mfc=col, mec="k", mew=1.0, label=f"SST-Pope PR={pr}, z/D=1.96")
    ax2.set_xlabel(r"$z_{TP} / z_{TM}$")
    ax2.set_ylabel(r"$z_{TS} / z_{TM}$")
    ax2.set_title("Plate-Shock Location in First Shock Cell (LH80 Fig. 8)")
    ax2.set_xlim(0.2, 2.5)
    ax2.set_ylim(0.0, 1.1)
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=7.3, loc="lower right")

    plt.tight_layout()
    plt.savefig(PLOT_DIR / "normal_force_and_standoff.png")
    plt.close()
    return True


def main() -> int:
    ref = json.loads(REF_PATH.read_text())
    euler_recs = load_records(JSON_DIR)
    rans_recs = load_records(JSON_RANS_DIR)
    _, euler_gates = eval_gates(euler_recs, ref, prefix="")
    _, rans_gates = eval_gates(rans_recs, ref, prefix="sst_pope_") if rans_recs else ([], [])
    write_report(euler_recs, euler_gates, rans_recs, rans_gates)
    plotted = make_plots(euler_recs, rans_recs, ref)

    print(REPORT_PATH.read_text())
    if plotted:
        print(f"Plots written to {PLOT_DIR}")

    all_gates = euler_gates + rans_gates
    n_fail = sum(1 for g in all_gates if g["verdict"] == "FAIL")
    n_withheld = sum(1 for g in all_gates if g["verdict"] == "WITHHELD")
    return 1 if (n_fail > 0 or n_withheld > 0) else 0


if __name__ == "__main__":
    sys.exit(main())
