#!/usr/bin/env python3
"""Digitise Rodrigues et al. (2024) Fig. 5 directly from the NASA NTRS PDF.

Primary source (public NASA NTRS document 20240007236; PDF not committed):
  Rodrigues, N. S., Tyrrell, O. K., Eberhart, C. J., McDougal, K. J.,
  Korzun, A. M., & Danehy, P. M. (2024), "Flow Visualization for Plume-Surface
  Interaction at Martian-relevant Lander Environments", NASA NTRS 20240007236.
    - Table 1 (p. 3): test conditions (underexpanded 8.1 g/s at h/De = 10, 8,
      5, 4, 3, 2; overexpanded 0.32 g/s at h/De = 10, 3 marked out of scope
      due to nozzle-exit separation).
    - Fig. 5 (p. 7, embedded native raster xref=35, 1377x462 px): time-averaged
      measured plate pressure [Pa] vs dimensionless altitude h/De at x'/De = 1.4
      for the underexpanded flow condition.

Calibration method:
  1. Extract the native embedded raster image of Fig. 5 (xref=35, 1377x462 px)
     directly from the PDF without resampling.
  2. Locate the printed x-axis (row 372.5) and y-axis (col 115.0) and all 13
     major x-ticks (h/De = 0..12) and 8 major y-ticks (P = 0..7000 Pa).
  3. Fit linear pixel-to-data maps and record the max tick residuals.
  4. Detect each hollow-square marker centroid at h/De in {2, 3, 4, 5, 8, 10}
     and compute quadrature uncertainty from axis-fit residual + +/-1.0 px
     marker centroid localization uncertainty.

Run:
  uv run --quiet --with pymupdf --with numpy --with pillow --with matplotlib \\
      python examples/bench_rodrigues2024_mars_plate/reference/digitise_rodrigues2024.py \\
      /path/to/ntrs_20240007236.pdf [--verify-out path/to/overlay.png]
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import pathlib
from datetime import datetime, timezone

import numpy as np
import pymupdf
from PIL import Image

FIG5_XREF = 35
TARGET_H_OVER_DE = [2, 3, 4, 5, 8, 10]

# Table 1 (p. 3) exact transcribed values for underexpanded 8.1 g/s condition.
TABLE1_UNDEREXPANDED = [
    {"h_over_de": 10, "mdot_g_s": 8.1, "p0_pa": 9.68e5, "t0_k": 504.0, "pa_lo_pa": 605.0, "pa_hi_pa": 641.0},
    {"h_over_de": 8,  "mdot_g_s": 8.1, "p0_pa": 9.67e5, "t0_k": 504.0, "pa_lo_pa": 599.0, "pa_hi_pa": 635.0},
    {"h_over_de": 5,  "mdot_g_s": 8.1, "p0_pa": 9.64e5, "t0_k": 505.0, "pa_lo_pa": 598.0, "pa_hi_pa": 640.0},
    {"h_over_de": 4,  "mdot_g_s": 8.1, "p0_pa": 9.64e5, "t0_k": 503.0, "pa_lo_pa": 602.0, "pa_hi_pa": 638.0},
    {"h_over_de": 3,  "mdot_g_s": 8.1, "p0_pa": 9.67e5, "t0_k": 501.0, "pa_lo_pa": 597.0, "pa_hi_pa": 635.0},
    {"h_over_de": 2,  "mdot_g_s": 8.1, "p0_pa": 9.65e5, "t0_k": 503.0, "pa_lo_pa": 601.0, "pa_hi_pa": 639.0},
]

# Overexpanded 0.32 g/s condition from Table 1 (p. 3) -- OUT OF SCOPE because
# PLIF images (Figs. 6-7) show significant flow separation upstream of the
# nozzle exit, invalidating a uniform supersonic nozzle-exit inflow model.
TABLE1_OVEREXPANDED_OUT_OF_SCOPE = [
    {"h_over_de": 10, "mdot_g_s": 0.32, "p0_pa": 3.80e4, "t0_k": 502.0, "pa_lo_pa": 586.0, "pa_hi_pa": 604.0},
    {"h_over_de": 3,  "mdot_g_s": 0.32, "p0_pa": 3.83e4, "t0_k": 503.0, "pa_lo_pa": 586.0, "pa_hi_pa": 602.0},
]


def find_runs(mask: np.ndarray) -> list[float]:
    idx = np.where(mask)[0]
    if len(idx) == 0:
        return []
    splits = np.where(np.diff(idx) > 1)[0] + 1
    return [float(g.mean()) for g in np.split(idx, splits)]


def digitise_fig5(pdf_path: pathlib.Path, verify_out: pathlib.Path | None = None) -> dict:
    doc = pymupdf.open(str(pdf_path))
    raw = doc.extract_image(FIG5_XREF)["image"]
    im = Image.open(io.BytesIO(raw)).convert("RGB")
    arr = np.array(im)
    height, width, _ = arr.shape
    gray = arr.mean(axis=2)
    dark = gray < 100

    y0 = float(np.where(dark.sum(axis=1) > 1000)[0].mean())
    x0 = float(np.where(dark.sum(axis=0) > 300)[0].mean())

    xt = [v for v in find_runs(dark[int(y0) + 5 : int(y0) + 10, :].mean(axis=0) > 0.5) if v >= x0 - 2]
    yt = find_runs(dark[:, int(x0) - 9 : int(x0) - 3].mean(axis=1) > 0.5)

    assert len(xt) == 13, f"expected 13 x-ticks (0..12), got {len(xt)}"
    assert len(yt) == 8, f"expected 8 y-ticks (0..7000), got {len(yt)}"

    x_vals = np.arange(0, 13, dtype=float)
    y_vals = np.linspace(7000.0, 0.0, 8)
    px_per_x, x_intercept = np.polyfit(x_vals, xt, 1)
    px_per_y, y_intercept = np.polyfit(y_vals, yt, 1)

    x_res = np.abs(np.polyval([px_per_x, x_intercept], x_vals) - xt)
    y_res = np.abs(np.polyval([px_per_y, y_intercept], y_vals) - yt)

    max_x_res_px = float(x_res.max())
    max_y_res_px = float(y_res.max())
    max_x_res_data = max_x_res_px / abs(float(px_per_x))
    max_y_res_data = max_y_res_px / abs(float(px_per_y))

    # Conservative +/-1.0 px centroid localisation uncertainty combined in
    # quadrature with the axis linear-fit max residual.
    sigma_x_data = math.hypot(1.0 / abs(float(px_per_x)), max_x_res_data)
    sigma_p_pa = math.hypot(1.0 / abs(float(px_per_y)), max_y_res_data)

    points = []
    for hd in TARGET_H_OVER_DE:
        xc = int(round(x_intercept + px_per_x * hd))
        best_score = -1e9
        best_yx = None
        for y in range(15, int(y0) - 10):
            for x in range(xc - 4, xc + 5):
                if gray[y - 1 : y + 2, x - 1 : x + 2].mean() < 200:
                    continue
                top = gray[y - 7 : y - 3, x - 5 : x + 6].min(axis=0).mean()
                bot = gray[y + 4 : y + 8, x - 5 : x + 6].min(axis=0).mean()
                lft = gray[y - 5 : y + 6, x - 7 : x - 3].min(axis=1).mean()
                rgt = gray[y - 5 : y + 6, x + 4 : x + 8].min(axis=1).mean()
                border = (top + bot + lft + rgt) / 4.0
                score = (255.0 - border) - 2.0 * abs(x - xc)
                if score > best_score:
                    best_score = score
                    best_yx = (y, x)
        assert best_yx is not None, f"failed to locate marker at h/De={hd}"
        y, x = best_yx
        patch = dark[y - 8 : y + 9, x - 8 : x + 9]
        rows_d = np.where(patch.sum(axis=1) >= 5)[0]
        cols_d = np.where(patch.sum(axis=0) >= 5)[0]
        y_ref = float(y - 8 + 0.5 * (rows_d[0] + rows_d[-1]))
        x_ref = float(x - 8 + 0.5 * (cols_d[0] + cols_d[-1]))
        hd_meas = (x_ref - float(x_intercept)) / float(px_per_x)
        p_meas = (y_ref - float(y_intercept)) / float(px_per_y)
        points.append(
            {
                "h_over_de_nominal": hd,
                "h_over_de_digitised": round(hd_meas, 4),
                "x_prime_over_de": 1.4,
                "p_plate_pa": round(p_meas, 1),
                "p_unc_pa": round(sigma_p_pa, 1),
                "h_over_de_unc": round(sigma_x_data, 4),
                "px_x": round(x_ref, 2),
                "px_y": round(y_ref, 2),
                "marker_box_px": [int(len(cols_d)), int(len(rows_d))],
            }
        )

    if verify_out is not None:
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(14, 5))
        ax.imshow(arr)
        for v in xt:
            ax.plot(v, y0, "b|", ms=10)
        for v in yt:
            ax.plot(x0, v, "b_", ms=10)
        for pt in points:
            ax.plot(pt["px_x"], pt["px_y"], "r+", ms=14, mew=1.8)
            ax.text(
                pt["px_x"] + 12,
                pt["px_y"] - 8,
                f"h/De={pt['h_over_de_nominal']}: {pt['p_plate_pa']:.0f} Pa",
                color="red",
                fontsize=9,
                weight="bold",
            )
        ax.set_title("Rodrigues et al. (2024) Fig. 5 — Native Raster Digitisation Verification")
        plt.tight_layout()
        verify_out.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(verify_out, dpi=150)
        plt.close(fig)

    return {
        "source": {
            "citation": "Rodrigues, N. S., Tyrrell, O. K., Eberhart, C. J., McDougal, K. J., Korzun, A. M., & Danehy, P. M. (2024), 'Flow Visualization for Plume-Surface Interaction at Martian-relevant Lander Environments', NASA NTRS 20240007236.",
            "pdf_filename": pdf_path.name,
            "figure": "Fig. 5 (p. 7): Time-averaged measured plate pressure vs. dimensionless altitude h/De for the underexpanded flow condition at x'/De = 1.4",
            "pdf_image_xref": FIG5_XREF,
            "native_image_size_px": [width, height],
            "digitised_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "script": "examples/bench_rodrigues2024_mars_plate/reference/digitise_rodrigues2024.py",
        },
        "calibration": {
            "x_axis_y_px": round(y0, 2),
            "y_axis_x_px": round(x0, 2),
            "px_per_h_over_de": round(float(px_per_x), 4),
            "px_per_pa": round(float(px_per_y), 6),
            "pa_per_px": round(1.0 / abs(float(px_per_y)), 3),
            "x_tick_max_residual_px": round(max_x_res_px, 3),
            "y_tick_max_residual_px": round(max_y_res_px, 3),
            "x_tick_max_residual_h_over_de": round(max_x_res_data, 5),
            "y_tick_max_residual_pa": round(max_y_res_data, 2),
            "combined_h_over_de_unc": round(sigma_x_data, 4),
            "combined_p_unc_pa": round(sigma_p_pa, 1),
        },
        "fig5_points": points,
        "table1_underexpanded": TABLE1_UNDEREXPANDED,
        "table1_overexpanded_out_of_scope": TABLE1_OVEREXPANDED_OUT_OF_SCOPE,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("pdf", type=pathlib.Path, help="Path to ntrs_20240007236.pdf")
    ap.add_argument("--verify-out", type=pathlib.Path, default=None)
    args = ap.parse_args()

    out_dir = pathlib.Path(__file__).resolve().parent
    data = digitise_fig5(args.pdf, args.verify_out)

    json_path = out_dir / "digitised_reference.json"
    json_path.write_text(json.dumps(data, indent=2) + "\n")

    fig5_csv = out_dir / "rodrigues2024_fig5.csv"
    with fig5_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "h_over_de_nominal",
                "h_over_de_digitised",
                "x_prime_over_de",
                "p_plate_pa",
                "p_unc_pa",
                "h_over_de_unc",
                "px_x",
                "px_y",
            ]
        )
        for pt in data["fig5_points"]:
            w.writerow(
                [
                    pt["h_over_de_nominal"],
                    pt["h_over_de_digitised"],
                    pt["x_prime_over_de"],
                    pt["p_plate_pa"],
                    pt["p_unc_pa"],
                    pt["h_over_de_unc"],
                    pt["px_x"],
                    pt["px_y"],
                ]
            )

    t1_csv = out_dir / "rodrigues2024_table1.csv"
    with t1_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["regime", "h_over_de", "mdot_g_s", "p0_pa", "t0_k", "pa_lo_pa", "pa_hi_pa", "pa_mid_pa"])
        for row in TABLE1_UNDEREXPANDED:
            w.writerow(
                [
                    "underexpanded",
                    row["h_over_de"],
                    row["mdot_g_s"],
                    row["p0_pa"],
                    row["t0_k"],
                    row["pa_lo_pa"],
                    row["pa_hi_pa"],
                    0.5 * (row["pa_lo_pa"] + row["pa_hi_pa"]),
                ]
            )
        for row in TABLE1_OVEREXPANDED_OUT_OF_SCOPE:
            w.writerow(
                [
                    "overexpanded_out_of_scope",
                    row["h_over_de"],
                    row["mdot_g_s"],
                    row["p0_pa"],
                    row["t0_k"],
                    row["pa_lo_pa"],
                    row["pa_hi_pa"],
                    0.5 * (row["pa_lo_pa"] + row["pa_hi_pa"]),
                ]
            )

    print(f"Wrote {json_path}, {fig5_csv}, {t1_csv}")
    print(f"Calibration: {data['calibration']}")
    for pt in data["fig5_points"]:
        print(
            f"  h/De={pt['h_over_de_nominal']:2d} (meas {pt['h_over_de_digitised']:.4f}): "
            f"P = {pt['p_plate_pa']:6.1f} +/- {pt['p_unc_pa']:.1f} Pa"
        )


if __name__ == "__main__":
    main()
