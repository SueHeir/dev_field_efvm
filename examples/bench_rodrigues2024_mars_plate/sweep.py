#!/usr/bin/env python3
"""Evaluate pre-run validation gates and generate plots + report for
`bench_rodrigues2024_mars_plate` (Rodrigues et al. 2024, NASA NTRS 20240007236).

Reads committed JSON run records from `out/json/` and optional 2-D field
snapshots from `out/fields/`, compares against the digitised Fig. 5 data in
`reference/digitised_reference.json`, writes `out/report.md`, and regenerates:
  - plots/plate_pressure_vs_altitude.png
  - plots/radial_plate_pressure.png
  - plots/shock_structure_vs_plif.png

Run:
    ~/.venvs/bench/bin/python examples/bench_rodrigues2024_mars_plate/sweep.py
"""

from __future__ import annotations

import gzip
import json
import math
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REF_JSON = HERE / "reference" / "digitised_reference.json"
JSON_DIR = HERE / "out" / "json"
FIELD_DIR = HERE / "out" / "fields"
PLOTS_DIR = HERE / "plots"
REPORT_MD = HERE / "out" / "report.md"

ALTITUDES = [10, 8, 5, 4, 3, 2]
GRIDS = [8, 16, 24]

# Pre-run declared pass bands
QUANT_REL_BAND = 0.30          # G3: |P_sim - P_exp| / P_exp <= 30%
NON_MONO_MIN_RATIO = 1.20      # G1: P(h/De=10) / P(h/De=8) > 1.20
GRID_CONV_BAND = 0.10          # G4: |P(n=24) - P(n=16)| / P(n=24) <= 10%


def load_runs() -> dict[tuple[int, int], dict]:
    runs: dict[tuple[int, int], dict] = {}
    if not JSON_DIR.exists():
        return runs
    for p in sorted(JSON_DIR.glob("*.json")):
        rec = json.loads(p.read_text())
        key = (int(rec["h_over_de"]), int(rec["cells_per_de"]))
        runs[key] = rec
    return runs


def is_alive(rec: dict) -> bool:
    pos = rec.get("positivity", {})
    return (
        pos.get("worst_bad_cells", 1) == 0
        and math.isfinite(pos.get("min_rho", float("nan")))
        and pos.get("min_rho", 0.0) > 0.0
        and math.isfinite(pos.get("min_p", float("nan")))
        and pos.get("min_p", 0.0) > 0.0
        and math.isfinite(rec.get("p_plate_at_1p4_pa", float("nan")))
    )


def plot_plate_pressure_vs_altitude(runs: dict, ref_map: dict[int, dict]) -> None:
    fig, ax = plt.subplots(figsize=(8.5, 5.2))

    # Experimental Fig. 5 with +/-20.2 Pa error bars and +/-30% pass band
    h_exp = np.array(sorted(ref_map.keys()), dtype=float)
    p_exp = np.array([ref_map[int(h)]["p_plate_pa"] for h in h_exp])
    p_unc = np.array([ref_map[int(h)]["p_unc_pa"] for h in h_exp])

    ax.fill_between(
        h_exp,
        p_exp * (1.0 - QUANT_REL_BAND),
        p_exp * (1.0 + QUANT_REL_BAND),
        color="#d9d9d9",
        alpha=0.45,
        label=f"±{int(QUANT_REL_BAND * 100)}% pre-run pass band",
    )
    ax.errorbar(
        h_exp,
        p_exp,
        yerr=p_unc,
        fmt="ks--",
        mfc="white",
        ms=7.5,
        mew=1.5,
        lw=1.3,
        capsize=3,
        label="Rodrigues et al. (2024) Fig. 5 (digitised ±20 Pa)",
        zorder=5,
    )

    styles = {
        8:  {"color": "#2ca02c", "marker": "^", "ls": ":",  "label": "EFVM r–z (8 cells/De)"},
        16: {"color": "#1f77b4", "marker": "o", "ls": "-.", "label": "EFVM r–z (16 cells/De)"},
        24: {"color": "#d62728", "marker": "D", "ls": "-",  "label": "EFVM r–z (24 cells/De, finest)"},
    }
    for n in GRIDS:
        hs, ps, errs = [], [], []
        for h in sorted(ALTITUDES):
            rec = runs.get((h, n))
            if rec and is_alive(rec):
                hs.append(h)
                ps.append(rec["p_plate_at_1p4_pa"])
                errs.append(rec.get("p_plate_at_1p4_std_pa") or 0.0)
        if hs:
            st = styles[n]
            ax.errorbar(
                hs,
                ps,
                yerr=errs if any(e > 0 for e in errs) else None,
                color=st["color"],
                marker=st["marker"],
                ls=st["ls"],
                lw=1.8 if n == 24 else 1.2,
                ms=6.5 if n == 24 else 5.5,
                capsize=2.5,
                label=st["label"],
                zorder=6 if n == 24 else 4,
            )

    ax.axhline(620.0, color="gray", ls=":", lw=1.0, label="Ambient Pa ≈ 620 Pa")
    ax.set_xlabel(r"Dimensionless altitude $h / D_e$ [-]", fontsize=11)
    ax.set_ylabel(r"Time-averaged plate pressure at $x'/D_e = 1.4$ [Pa]", fontsize=11)
    ax.set_title(
        "Rodrigues et al. (2024) Mars-pressure PSI: Plate Pressure at $x'/D_e = 1.4$ vs $h/D_e$",
        fontsize=11.5,
    )
    ax.set_xlim(1.3, 10.7)
    ax.set_ylim(0.0, max(7800.0, float(max(p_exp)) * 1.25))
    ax.set_xticks([2, 3, 4, 5, 6, 7, 8, 9, 10])
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=8.5, framealpha=0.92)
    fig.tight_layout()
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PLOTS_DIR / "plate_pressure_vs_altitude.png", dpi=180)
    plt.close(fig)


def plot_radial_plate_pressure(runs: dict, ref_map: dict[int, dict]) -> None:
    fig, axes = plt.subplots(3, 2, figsize=(11.5, 10.5), sharex=True, sharey=True)
    labels = ["(a)", "(b)", "(c)", "(d)", "(e)", "(f)"]
    colors = {8: "#2ca02c", 16: "#1f77b4", 24: "#d62728"}
    lss = {8: ":", 16: "-.", 24: "-"}

    for ax, h, lbl in zip(axes.flat, ALTITUDES, labels):
        for n in GRIDS:
            rec = runs.get((h, n))
            if not rec or not is_alive(rec):
                continue
            prof = rec.get("radial_profile", [])
            if not prof:
                continue
            r = np.array([pt["r_over_de"] for pt in prof])
            p = np.array([pt["p_pa"] for pt in prof])
            mask = r <= 5.2
            ax.plot(
                r[mask],
                p[mask],
                color=colors[n],
                ls=lss[n],
                lw=1.8 if n == 24 else 1.2,
                label=f"n={n}",
            )
            if n == 24:
                ax.axhline(rec["pa_pa"], color="gray", ls=":", lw=0.9, label="Pa" if h == 10 else None)

        ref = ref_map[h]
        ax.errorbar(
            [1.4],
            [ref["p_plate_pa"]],
            yerr=[ref["p_unc_pa"]],
            fmt="ks",
            mfc="white",
            ms=7.0,
            mew=1.5,
            capsize=3,
            label="Fig. 5 (x'/De=1.4)" if h == 10 else None,
            zorder=6,
        )
        ax.axvline(1.4, color="black", ls="--", lw=0.7, alpha=0.4)
        ax.set_title(f"{lbl}  h/De = {h}", fontsize=10.5)
        ax.grid(True, alpha=0.25)
        ax.set_xlim(0.0, 5.0)
        ax.set_ylim(0.0, 8000.0)
        if h == 10:
            ax.legend(loc="upper right", fontsize=8.0, framealpha=0.9)

    for ax in axes[-1, :]:
        ax.set_xlabel(r"Radial distance $r / D_e$ [-]", fontsize=10.5)
    for ax in axes[:, 0]:
        ax.set_ylabel("Time-averaged plate pressure [Pa]", fontsize=10.5)

    fig.suptitle(
        "Axisymmetric r–z Radial Plate Pressure Profiles vs Rodrigues et al. (2024) Fig. 5 Marker",
        fontsize=12,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(PLOTS_DIR / "radial_plate_pressure.png", dpi=180)
    plt.close(fig)


def plot_shock_structure_vs_plif() -> None:
    fig, axes = plt.subplots(3, 2, figsize=(11.0, 11.5))
    labels = ["(a)", "(b)", "(c)", "(d)", "(e)", "(f)"]
    any_plotted = False

    for ax, h, lbl in zip(axes.flat, ALTITUDES, labels):
        fpath_gz = FIELD_DIR / f"h{h:02d}_n24_field.json.gz"
        fpath_raw = FIELD_DIR / f"h{h:02d}_n24_field.json"
        if fpath_gz.exists():
            with gzip.open(fpath_gz, "rt", encoding="utf-8") as f:
                snap = json.load(f)
        elif fpath_raw.exists():
            snap = json.loads(fpath_raw.read_text())
        else:
            ax.text(0.5, 0.5, f"h/De={h}\n(no n=24 field dump)", ha="center", va="center", transform=ax.transAxes)
            ax.set_title(f"{lbl}  h/De = {h}")
            continue
        nx, ny = int(snap["nx"]), int(snap["ny"])
        z = np.array(snap["z_over_de"])
        r = np.array(snap["r_over_de"])
        rho = np.array(snap["rho"]).reshape((nx, ny))
        mach = np.array(snap["mach"]).reshape((nx, ny))

        # Compute numerical Schlieren magnitude |grad(rho)|
        dz = float(z[1] - z[0]) if nx > 1 else 1.0
        dr = float(r[1] - r[0]) if ny > 1 else 1.0
        drho_dz, drho_dr = np.gradient(rho, dz, dr)
        grad_rho = np.hypot(drho_dz, drho_dr)
        schl = np.log1p(grad_rho / (np.percentile(grad_rho, 95) + 1e-12) * 10.0)

        # Mirror symmetrically across r = 0 so the image matches Fig. 3 PLIF layout:
        # nozzle exit at top (z = 0), impingement plate at bottom (z = h/De).
        r_mask = r <= 4.5
        r_sub = r[r_mask]
        schl_sub = schl[:, r_mask]
        mach_sub = mach[:, r_mask]

        r_full = np.concatenate([-r_sub[::-1], r_sub])
        # Left half: numerical Schlieren (log |grad rho|), Right half: Mach / density
        # Better: full symmetric numerical Schlieren (matches PLIF shock visibility)
        # with M = 1 sonic contour overlaid in cyan!
        schl_full = np.concatenate([schl_sub[:, ::-1], schl_sub], axis=1)
        mach_full = np.concatenate([mach_sub[:, ::-1], mach_sub], axis=1)

        # Plot with z = 0 at top and z = h at bottom (plate at bottom, nozzle at top)
        ax.imshow(
            schl_full,
            origin="upper",
            extent=[float(r_full[0]), float(r_full[-1]), float(z[-1]), float(z[0])],
            cmap="gray",
            aspect="equal",
        )
        ax.contour(
            r_full,
            z,
            mach_full,
            levels=[1.0],
            colors=["#00e5ff"],
            linewidths=0.9,
            linestyles="--",
        )
        ax.axhline(h, color="#ff5252", lw=2.0)
        ax.plot([-0.5, 0.5], [0.0, 0.0], color="#ffeb3b", lw=3.0)
        ax.set_title(f"{lbl}  h/De = {h} (n=24, log|∇ρ|, cyan: M=1)", fontsize=10)
        ax.set_xlabel(r"$r / D_e$ [-]", fontsize=9)
        ax.set_ylabel(r"$z / D_e$ [-]", fontsize=9)
        any_plotted = True

    if any_plotted:
        fig.suptitle(
            "Axisymmetric r–z Shock Structure (Numerical Schlieren + M=1 Contour) — cf. Rodrigues et al. (2024) Fig. 3",
            fontsize=11.5,
        )
        fig.tight_layout(rect=[0, 0, 1, 0.97])
        fig.savefig(PLOTS_DIR / "shock_structure_vs_plif.png", dpi=180)
    plt.close(fig)


def evaluate_and_report(runs: dict, ref: dict) -> tuple[int, int, int]:
    ref_map = {int(pt["h_over_de_nominal"]): pt for pt in ref["fig5_points"]}

    lines: list[str] = []
    lines.append("# `bench_rodrigues2024_mars_plate` — Machine-Generated Validation Report\n")
    lines.append(f"Primary reference: {ref['source']['citation']}\n")
    cal = ref["calibration"]
    lines.append(
        f"Fig. 5 native raster (`xref={ref['source']['pdf_image_xref']}`, "
        f"{ref['source']['native_image_size_px'][0]}×{ref['source']['native_image_size_px'][1]} px): "
        f"axis residuals `{cal['x_tick_max_residual_h_over_de']:.5f}` in `h/De`, "
        f"`{cal['y_tick_max_residual_pa']:.2f} Pa` in pressure; combined uncertainty "
        f"`±{cal['combined_p_unc_pa']:.1f} Pa`.\n"
    )

    # Full run table
    lines.append("## 1. All Runs (6 Altitudes × 3 Grids)\n")
    lines.append(
        "| case_id | h/De | n | host | arch | steps | cross | wall [s] | bad | "
        "P(1.4) [Pa] | Fig.5 [Pa] | rel err | P_stag [Pa] | P_max [Pa] @ r/De | P_min [Pa] @ r/De | C_F / C_F,th |"
    )
    lines.append("|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|")

    n_pass = 0
    n_fail = 0
    n_withheld = 0

    for h in ALTITUDES:
        p_exp = ref_map[h]["p_plate_pa"]
        for n in GRIDS:
            rec = runs.get((h, n))
            if rec is None:
                lines.append(f"| h{h:02d}_n{n:02d} | {h} | {n} | — | — | — | — | — | — | WITHHELD | {p_exp:.1f} | — | — | — | — | — |")
                continue
            alive = is_alive(rec)
            p14 = rec["p_plate_at_1p4_pa"]
            rel = (p14 - p_exp) / p_exp * 100.0
            cf_ratio = rec["c_f"] / rec["c_f_theory"] if rec["c_f_theory"] else float("nan")
            bad = rec["positivity"]["worst_bad_cells"]
            flag = "" if alive else " !dead"
            lines.append(
                f"| {rec['case_id']}{flag} | {h} | {n} | {rec['host']} | {rec['arch']} | "
                f"{rec['steps']} | {rec['crossings']:.2f} | {rec['wall_secs']:.1f} | {bad} | "
                f"{p14:.1f} | {p_exp:.1f} | {rel:+.1f}% | {rec['p_stag_pa']:.1f} | "
                f"{rec['p_max_pa']:.1f} @ {rec['r_pmax_over_de']:.2f} | "
                f"{rec['p_min_pa']:.1f} @ {rec['r_pmin_over_de']:.2f} | {cf_ratio:.3f} |"
            )

    lines.append("\n## 2. Gate Verdicts (Pre-Run Declared Bands)\n")
    lines.append("| Gate | Description | Measured | Reference / Band | Verdict |")
    lines.append("|---|---|---|---|---|")

    # G0: Positivity across all present runs
    all_present = [runs[(h, n)] for h in ALTITUDES for n in GRIDS if (h, n) in runs]
    all_alive = len(all_present) == len(ALTITUDES) * len(GRIDS) and all(is_alive(r) for r in all_present)
    if len(all_present) < len(ALTITUDES) * len(GRIDS):
        v = "WITHHELD"
        n_withheld += 1
    elif all_alive:
        v = "PASS"
        n_pass += 1
    else:
        v = "FAIL"
        n_fail += 1
    lines.append(
        f"| G0 | Positivity & completeness (18 runs) | {sum(is_alive(r) for r in all_present)}/{len(ALTITUDES)*len(GRIDS)} alive | 18/18, worst_bad_cells=0 | **{v}** |"
    )

    # G1: Non-monotonic rise at h/De = 10 vs h/De = 8 on finest grid (n=24)
    r10 = runs.get((10, 24))
    r8 = runs.get((8, 24))
    if r10 and r8 and is_alive(r10) and is_alive(r8):
        ratio = r10["p_plate_at_1p4_pa"] / max(r8["p_plate_at_1p4_pa"], 1e-6)
        v = "PASS" if ratio > NON_MONO_MIN_RATIO else "FAIL"
        n_pass += int(v == "PASS")
        n_fail += int(v == "FAIL")
        lines.append(
            f"| G1 | Non-monotonic jump P(10) > P(8) at x'/De=1.4 (n=24) | "
            f"{r10['p_plate_at_1p4_pa']:.1f} vs {r8['p_plate_at_1p4_pa']:.1f} Pa (ratio {ratio:.2f}×) | "
            f"exp 4789 vs 1060 Pa (4.52×); ratio > {NON_MONO_MIN_RATIO:.2f} | **{v}** |"
        )
    else:
        n_withheld += 1
        lines.append("| G1 | Non-monotonic jump P(10) > P(8) at x'/De=1.4 (n=24) | missing | ratio > 1.20 | **WITHHELD** |")

    # G2: Monotonic rise for h/De = 8 -> 5 -> 4 -> 3 -> 2 on finest grid (n=24)
    mono_hs = [8, 5, 4, 3, 2]
    mono_recs = [runs.get((h, 24)) for h in mono_hs]
    if all(r is not None and is_alive(r) for r in mono_recs):
        vals = [r["p_plate_at_1p4_pa"] for r in mono_recs]
        ok = all(vals[i] < vals[i + 1] for i in range(len(vals) - 1))
        v = "PASS" if ok else "FAIL"
        n_pass += int(ok)
        n_fail += int(not ok)
        seq_str = " < ".join(f"{x:.0f}" for x in vals)
        lines.append(
            f"| G2 | Monotonic rise h/De = 8→5→4→3→2 (n=24) | {seq_str} Pa | strictly increasing | **{v}** |"
        )
    else:
        n_withheld += 1
        lines.append("| G2 | Monotonic rise h/De = 8→5→4→3→2 (n=24) | missing | strictly increasing | **WITHHELD** |")

    # G3: Quantitative match at each altitude (n=24) within +/-30%
    for h in ALTITUDES:
        rec = runs.get((h, 24))
        p_exp = ref_map[h]["p_plate_pa"]
        if rec and is_alive(rec):
            p_sim = rec["p_plate_at_1p4_pa"]
            rel = abs(p_sim - p_exp) / p_exp
            ok = rel <= QUANT_REL_BAND
            v = "PASS" if ok else "FAIL"
            n_pass += int(ok)
            n_fail += int(not ok)
            lines.append(
                f"| G3-h{h:02d} | Plate pressure at x'/De=1.4, h/De={h} (n=24) | "
                f"{p_sim:.1f} Pa ({(p_sim - p_exp)/p_exp*100:+.1f}%) | "
                f"{p_exp:.1f} ± 20.2 Pa (±30%) | **{v}** |"
            )
        else:
            n_withheld += 1
            lines.append(f"| G3-h{h:02d} | Plate pressure at x'/De=1.4, h/De={h} (n=24) | missing | {p_exp:.1f} Pa (±30%) | **WITHHELD** |")

    # G4: Grid self-convergence (n=16 vs n=24) at each altitude
    for h in ALTITUDES:
        r16 = runs.get((h, 16))
        r24 = runs.get((h, 24))
        if r16 and r24 and is_alive(r16) and is_alive(r24):
            p16 = r16["p_plate_at_1p4_pa"]
            p24 = r24["p_plate_at_1p4_pa"]
            shift = abs(p24 - p16) / max(abs(p24), 1.0)
            ok = shift <= GRID_CONV_BAND
            v = "PASS" if ok else "FAIL"
            n_pass += int(ok)
            n_fail += int(not ok)
            lines.append(
                f"| G4-h{h:02d} | Grid convergence n=16 vs n=24, h/De={h} | "
                f"{p16:.1f} → {p24:.1f} Pa ({shift*100:.1f}%) | ≤ 10% | **{v}** |"
            )
        else:
            n_withheld += 1
            lines.append(f"| G4-h{h:02d} | Grid convergence n=16 vs n=24, h/De={h} | missing | ≤ 10% | **WITHHELD** |")

    # G5: Suction region presence (p_min < 0.95 Pa for r/De <= 5) across all 6 altitudes (n=24)
    suction_recs = [runs.get((h, 24)) for h in ALTITUDES]
    if all(r is not None and is_alive(r) for r in suction_recs):
        n_suc = sum(1 for r in suction_recs if r["has_suction_region"])
        ok = n_suc == len(ALTITUDES)
        v = "PASS" if ok else "FAIL"
        n_pass += int(ok)
        n_fail += int(not ok)
        lines.append(
            f"| G5 | Low-pressure suction region (p_min < 0.95 Pa, r/De≤5, n=24) | "
            f"{n_suc}/6 altitudes | 6/6 (Rodrigues Fig. 4) | **{v}** |"
        )
    else:
        n_withheld += 1
        lines.append("| G5 | Low-pressure suction region (p_min < 0.95 Pa, r/De≤5, n=24) | missing | 6/6 | **WITHHELD** |")

    lines.append(f"\n**Summary:** `{n_pass} PASS`, `{n_fail} FAIL`, `{n_withheld} WITHHELD`.\n")

    REPORT_MD.parent.mkdir(parents=True, exist_ok=True)
    REPORT_MD.write_text("\n".join(lines))
    return n_pass, n_fail, n_withheld


def main() -> None:
    ref = json.loads(REF_JSON.read_text())
    ref_map = {int(pt["h_over_de_nominal"]): pt for pt in ref["fig5_points"]}
    runs = load_runs()
    if not runs:
        print("No run JSON files found in out/json/.", file=sys.stderr)
        sys.exit(1)

    n_pass, n_fail, n_withheld = evaluate_and_report(runs, ref)
    plot_plate_pressure_vs_altitude(runs, ref_map)
    plot_radial_plate_pressure(runs, ref_map)
    plot_shock_structure_vs_plif()

    print(f"Wrote {REPORT_MD} and plots in {PLOTS_DIR}/")
    print(f"Verdicts: {n_pass} PASS, {n_fail} FAIL, {n_withheld} WITHHELD")


if __name__ == "__main__":
    main()
