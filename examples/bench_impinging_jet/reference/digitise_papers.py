#!/usr/bin/env python3
"""Digitise primary experimental data from Donaldson & Snedeker (1971) and
Lamont & Hunt (1980) directly from the publisher PDF scans.

All curves and markers are extracted from 300-dpi crops using calibrated pixel
axes detected from the printed axis lines and tick marks, and verified visually
by overlaying the extracted points onto the source scans.

Primary sources (copyrighted PDFs are not committed):
  1. Donaldson, C. duP. & Snedeker, R. S. (1971), "A study of free jet
     impingement. Part 1. Mean properties of free and impinging jets",
     J. Fluid Mech. 45(2), 281-319.
       - Fig. 13 (p. 298): flat-plate radial pressure p/p_P^0 vs r/r_N,
         p_1/p_inf = 3.57 (p_inf/p_0 = 0.148), z/d_N = 7.32.
       - Fig. 14(a) (p. 299): flat-plate radial pressure (p-p_inf)/(p_P^0-p_inf)
         vs r/r_w (r_w/d_N = 4.71/0.511 = 9.2172), p_1/p_inf = 1.42
         (p_inf/p_0 = 0.372), z/d_N = 1.96 and 7.32.
       - Fig. 15 (p. 300): flat-plate centreline stagnation pressure p_P^0/p_0
         vs z/d_N for p_1/p_inf = 1.42 and 3.57.
  2. Lamont, P. J. & Hunt, B. L. (1980), "The impingement of underexpanded,
     axisymmetric jets on perpendicular and inclined flat plates",
     J. Fluid Mech. 100(3), 471-511.
       - Fig. 8 (p. 484): central plate-shock location z_TS/z_TM vs z_TP/z_TM
         within the first shock cell (Semiletenko & Uskov 1972 correlation +
         Snedeker & Donaldson 1965 & Gummer & Hunt 1971 sonic-orifice points).

Run:
    uv run --quiet --with pymupdf --with numpy --with matplotlib \\
        python -I digitise_papers.py <ds71.pdf> <lh80.pdf> [--verify-dir DIR]
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys

import numpy as np
import pymupdf

DPI = 300

# Donaldson & Snedeker (1971), p. 295:
# nozzle diameter d_N = 0.511 in., flat plate wetted diameter d_w = 9.42 in.
DS71_D_N_IN = 0.511
DS71_R_W_IN = 9.42 / 2.0
DS71_RW_OVER_DN = DS71_R_W_IN / DS71_D_N_IN  # 9.217221...


def render_clip(doc: pymupdf.Document, page_1based: int, clip_frac: tuple[float, float, float, float], rot90_cw: bool = False) -> np.ndarray:
    page = doc[page_1based - 1]
    r = page.rect
    clip = pymupdf.Rect(
        r.x0 + clip_frac[0] * r.width,
        r.y0 + clip_frac[1] * r.height,
        r.x0 + clip_frac[2] * r.width,
        r.y0 + clip_frac[3] * r.height,
    )
    pix = page.get_pixmap(dpi=DPI, clip=clip)
    arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    if rot90_cw:
        arr = np.rot90(arr, k=-1)
    return arr


def grey(arr: np.ndarray) -> np.ndarray:
    return arr[:, :, :3].mean(axis=2)


def find_dark_line(g: np.ndarray, axis: int, lo: int, hi: int, band_lo: int, band_hi: int) -> float:
    """Locate the pixel centre of a dark axis line within [lo, hi] along `axis`
    (0 = horizontal line -> return y; 1 = vertical line -> return x)."""
    if axis == 0:
        sub = g[lo:hi, band_lo:band_hi]
        prof = (sub < 140).mean(axis=1)
        idx = int(np.argmax(prof))
        # Centroid of nearby pixels above 50% of peak
        mask = prof >= 0.5 * prof[idx]
        ys = np.arange(lo, hi)[mask]
        return float(np.average(ys, weights=prof[mask]))
    else:
        sub = g[band_lo:band_hi, lo:hi]
        prof = (sub < 140).mean(axis=0)
        idx = int(np.argmax(prof))
        mask = prof >= 0.5 * prof[idx]
        xs = np.arange(lo, hi)[mask]
        return float(np.average(xs, weights=prof[mask]))


def find_tick_x(g: np.ndarray, x_guess: int, y_axis: float, half_w: int = 18, tick_h: int = 16, above: bool = True) -> float:
    """Refine a vertical tick mark on a horizontal axis."""
    y0 = int(round(y_axis)) - tick_h if above else int(round(y_axis)) + 2
    y1 = int(round(y_axis)) - 2 if above else int(round(y_axis)) + tick_h
    x0 = max(0, x_guess - half_w)
    x1 = min(g.shape[1], x_guess + half_w)
    sub = g[y0:y1, x0:x1]
    prof = (sub < 140).mean(axis=0)
    idx = int(np.argmax(prof))
    mask = prof >= 0.5 * prof[idx]
    xs = np.arange(x0, x1)[mask]
    return float(np.average(xs, weights=prof[mask]))


def find_tick_y(g: np.ndarray, y_guess: int, x_axis: float, half_h: int = 18, tick_w: int = 16, right: bool = True) -> float:
    """Refine a horizontal tick mark on a vertical axis."""
    x0 = int(round(x_axis)) + 2 if right else int(round(x_axis)) - tick_w
    x1 = int(round(x_axis)) + tick_w if right else int(round(x_axis)) - 2
    y0 = max(0, y_guess - half_h)
    y1 = min(g.shape[0], y_guess + half_h)
    sub = g[y0:y1, x0:x1]
    prof = (sub < 140).mean(axis=1)
    idx = int(np.argmax(prof))
    mask = prof >= 0.5 * prof[idx]
    ys = np.arange(y0, y1)[mask]
    return float(np.average(ys, weights=prof[mask]))


def fit_linear(pixels: list[float], values: list[float]) -> tuple[float, float, float]:
    """Fit value = a * pixel + b, returning (a, b, max_abs_resid)."""
    p = np.asarray(pixels, dtype=float)
    v = np.asarray(values, dtype=float)
    a, b = np.polyfit(p, v, 1)
    resid = float(np.max(np.abs(a * p + b - v)))
    return float(a), float(b), resid


def trace_curve_y_at_x(g: np.ndarray, x_px: float, y_min: int, y_max: int, thresh: float = 150.0, half_x: int = 2) -> float | None:
    """Find dark curve pixel y-centroid in vertical window [y_min, y_max] around x_px."""
    xc = int(round(x_px))
    sub = g[y_min:y_max, max(0, xc - half_x):min(g.shape[1], xc + half_x + 1)]
    dark = np.maximum(0.0, thresh - sub).mean(axis=1)
    if dark.max() < 20.0:
        return None
    # Take the darkest contiguous cluster
    idx = int(np.argmax(dark))
    lo = idx
    while lo > 0 and dark[lo - 1] > 0.25 * dark[idx]:
        lo -= 1
    hi = idx
    while hi + 1 < len(dark) and dark[hi + 1] > 0.25 * dark[idx]:
        hi += 1
    ys = np.arange(y_min + lo, y_min + hi + 1, dtype=float)
    return float(np.average(ys, weights=dark[lo:hi + 1]))


def digitise_lh80_fig8(doc: pymupdf.Document, verify_dir: pathlib.Path | None) -> dict:
    """Lamont & Hunt (1980) Fig. 8 (p. 484): z_TS/z_TM vs z_TP/z_TM."""
    arr = render_clip(doc, 14, (0.15, 0.10, 0.80, 0.42))
    g = grey(arr)

    x_axis = find_dark_line(g, axis=1, lo=240, hi=290, band_lo=120, band_hi=820)
    y_axis = find_dark_line(g, axis=0, lo=820, hi=880, band_lo=300, band_hi=1250)

    # X ticks: 0.4, 0.8, 1.2, 1.6, 2.0, 2.4
    x_guesses = [(0.0, int(round(x_axis))), (0.4, 417), (0.8, 574), (1.2, 729), (1.6, 886), (2.0, 1041), (2.4, 1196)]
    x_px = [x_axis] + [find_tick_x(g, xg, y_axis, above=True) for _, xg in x_guesses[1:]]
    x_val = [v for v, _ in x_guesses]
    ax, bx, x_res = fit_linear(x_px, x_val)

    # Y ticks: 0.0, 0.2, 0.4, 0.6, 0.8, 1.0
    y_guesses = [(0.0, int(round(y_axis))), (0.2, 700), (0.4, 548), (0.6, 395), (0.8, 242), (1.0, 89)]
    y_px = [y_axis] + [find_tick_y(g, yg, x_axis, right=True) for _, yg in y_guesses[1:]]
    y_val = [v for v, _ in y_guesses]
    ay, by, y_res = fit_linear(y_px, y_val)

    def x_to_px(v: float) -> float:
        return (v - bx) / ax

    def y_to_px(v: float) -> float:
        return (v - by) / ay

    # Semiletenko & Uskov (1972) solid curve: sample at clean x stations,
    # avoiding overlapping markers by narrow y-windows around the smooth curve.
    curve_targets = [
        (0.30, 680, 770),
        (0.40, 590, 660),
        (0.50, 490, 560),
        (0.60, 430, 490),
        (0.70, 380, 440),
        (0.80, 340, 400),
        (1.00, 294, 330),
        (1.20, 230, 290),
        (1.40, 190, 240),
        (1.60, 155, 205),
        (1.80, 130, 175),
        (2.00, 110, 155),
        (2.20, 100, 140),
        (2.40, 95, 135),
    ]
    curve_pts = []
    for xv, ylo, yhi in curve_targets:
        xp = x_to_px(xv)
        yp = trace_curve_y_at_x(g, xp, ylo, yhi, thresh=140.0, half_x=2)
        if yp is not None:
            yv = ay * yp + by
            curve_pts.append({
                "series": "Semiletenko_Uskov_1972_curve",
                "z_tp_over_z_tm": round(xv, 4),
                "z_ts_over_z_tm": round(yv, 4),
                "standoff_over_z_tm": round(xv - yv, 4),
                "px_x": round(xp, 1),
                "px_y": round(yp, 1),
            })

    # Sonic-orifice data points plotted on Fig. 8:
    # 3 filled circles: Snedeker & Donaldson (1965)
    # 3 filled triangles: Gummer & Hunt (1971)
    marker_windows = [
        ("Snedeker_Donaldson_1965_sonic", 705, 740, 315, 345),
        ("Snedeker_Donaldson_1965_sonic", 860, 890, 225, 260),
        ("Snedeker_Donaldson_1965_sonic", 1170, 1200, 135, 165),
        ("Gummer_Hunt_1971_sonic", 355, 385, 760, 795),
        ("Gummer_Hunt_1971_sonic", 450, 485, 480, 515),
        ("Gummer_Hunt_1971_sonic", 720, 755, 325, 360),
    ]
    marker_pts = []
    for series, x0, x1, y0, y1 in marker_windows:
        sub = g[y0:y1, x0:x1]
        mask = sub < 80  # filled black symbols
        ys, xs = np.where(mask)
        if len(xs) > 0:
            xp = x0 + float(xs.mean())
            yp = y0 + float(ys.mean())
            xv = ax * xp + bx
            yv = ay * yp + by
            marker_pts.append({
                "series": series,
                "z_tp_over_z_tm": round(xv, 4),
                "z_ts_over_z_tm": round(yv, 4),
                "standoff_over_z_tm": round(xv - yv, 4),
                "px_x": round(xp, 1),
                "px_y": round(yp, 1),
            })

    # Digitisation error: +/- 2 px line/marker half-width + axis calibration residual
    err_x = round(2.0 * abs(ax) + x_res, 4)
    err_y = round(2.0 * abs(ay) + y_res, 4)

    if verify_dir is not None:
        import matplotlib.pyplot as plt
        fig, axp = plt.subplots(figsize=(9, 7), dpi=150)
        axp.imshow(arr)
        axp.plot([p["px_x"] for p in curve_pts], [p["px_y"] for p in curve_pts], "ro-", ms=4, lw=1, label="S&U curve")
        axp.plot([p["px_x"] for p in marker_pts], [p["px_y"] for p in marker_pts], "cs", ms=6, mfc="none", mew=1.5, label="sonic markers")
        axp.legend()
        plt.tight_layout()
        plt.savefig(verify_dir / "lh80_fig8_verify.png")
        plt.close()

    return {
        "source": "Lamont & Hunt (1980), JFM 100(3), Fig. 8, p. 484",
        "digitisation_error_z_tp_over_z_tm": err_x,
        "digitisation_error_z_ts_over_z_tm": err_y,
        "axis_fit_max_resid": {"x": round(x_res, 5), "y": round(y_res, 5)},
        "points": curve_pts + marker_pts,
    }


def digitise_ds71_fig15(doc: pymupdf.Document, verify_dir: pathlib.Path | None) -> dict:
    """Donaldson & Snedeker (1971) Fig. 15 (p. 300): flat-plate centreline
    stagnation pressure p_P^0/p^0 vs z/d_N for p_1/p_inf = 1.42 and 3.57."""
    arr = render_clip(doc, 20, (0.18, 0.10, 0.82, 0.86), rot90_cw=True)
    g = grey(arr)

    x_axis = find_dark_line(g, axis=1, lo=95, hi=130, band_lo=120, band_hi=1120)
    y_axis = find_dark_line(g, axis=0, lo=1135, hi=1185, band_lo=130, band_hi=1500)

    # X ticks: z/d_N = 0, 5, 10, 15, 20
    x_guesses = [(0.0, int(round(x_axis))), (5.0, 376), (10.0, 640), (15.0, 905), (20.0, 1170)]
    x_px = [x_axis] + [find_tick_x(g, xg, y_axis, above=True, tick_h=20) for _, xg in x_guesses[1:]]
    x_val = [v for v, _ in x_guesses]
    ax, bx, x_res = fit_linear(x_px, x_val)

    # Y ticks: p_P^0/p^0 = 0.0, 0.1, ..., 1.0
    y_guesses = [
        (0.0, int(round(y_axis))),
        (0.1, 1054), (0.2, 949), (0.3, 843), (0.4, 738),
        (0.5, 632), (0.6, 527), (0.7, 421), (0.8, 315), (0.9, 210), (1.0, 104),
    ]
    y_px = [y_axis] + [find_tick_y(g, yg, x_axis, right=True, tick_w=20) for _, yg in y_guesses[1:]]
    y_val = [v for v, _ in y_guesses]
    ay, by, y_res = fit_linear(y_px, y_val)

    def x_to_px(v: float) -> float:
        return (v - bx) / ax

    # Trace solid flat-plate curves at key z/d_N stations:
    # PR = 1.42 (p_inf/p_0 = 0.372): upper-middle solid curve with circles
    targets_142 = [
        (1.96, 130, 195),
        (2.50, 130, 195),
        (3.00, 135, 195),
        (4.00, 130, 185),
        (5.00, 155, 215),
        (6.00, 185, 245),
        (7.32, 245, 310),
        (8.00, 290, 360),
        (9.00, 355, 430),
        (10.00, 420, 500),
        (12.00, 520, 595),
        (15.00, 620, 680),
    ]
    # PR = 3.57 (p_inf/p_0 = 0.148): lower solid curve with triangles
    targets_357 = [
        (1.50, 660, 740),
        (1.96, 760, 835),
        (2.50, 825, 885),
        (3.00, 865, 920),
        (3.50, 895, 945),
        (4.00, 905, 950),
        (5.00, 865, 920),
        (5.32, 830, 885),
        (6.00, 755, 815),
        (7.32, 700, 750),
        (8.00, 635, 690),
        (10.00, 610, 660),
        (12.00, 625, 675),
        (15.00, 680, 730),
    ]

    pts = []
    for pr_exit, pa_p0, targets in [(1.42, 0.372, targets_142), (3.57, 0.148, targets_357)]:
        for z_d, ylo, yhi in targets:
            xp = x_to_px(z_d)
            yp = trace_curve_y_at_x(g, xp, ylo, yhi, thresh=145.0, half_x=3)
            if yp is not None:
                pv = ay * yp + by
                pts.append({
                    "pr_exit": pr_exit,
                    "pa_over_p0": pa_p0,
                    "z_over_d": z_d,
                    "p_stag_over_p0": round(pv, 4),
                    "px_x": round(xp, 1),
                    "px_y": round(yp, 1),
                })

    err_z = round(2.5 * abs(ax) + x_res, 4)
    err_p = round(2.5 * abs(ay) + y_res, 4)

    if verify_dir is not None:
        import matplotlib.pyplot as plt
        fig, axp = plt.subplots(figsize=(11, 8), dpi=150)
        axp.imshow(arr[:, :1250])
        for pr_exit, col in [(1.42, "ro"), (3.57, "bs")]:
            sub = [p for p in pts if p["pr_exit"] == pr_exit]
            axp.plot([p["px_x"] for p in sub], [p["px_y"] for p in sub], col, ms=5, mfc="none", mew=1.5, label=f"PR={pr_exit}")
        axp.legend()
        plt.tight_layout()
        plt.savefig(verify_dir / "ds71_fig15_verify.png")
        plt.close()

    return {
        "source": "Donaldson & Snedeker (1971), JFM 45(2), Fig. 15, p. 300",
        "digitisation_error_z_over_d": err_z,
        "digitisation_error_p_stag_over_p0": err_p,
        "axis_fit_max_resid": {"z_over_d": round(x_res, 5), "p_stag_over_p0": round(y_res, 5)},
        "points": pts,
    }


def digitise_ds71_fig14a(doc: pymupdf.Document, verify_dir: pathlib.Path | None) -> dict:
    """Donaldson & Snedeker (1971) Fig. 14(a) (p. 299): flat-plate radial
    pressure (p - p_inf)/(p_P^0 - p_inf) vs r/r_w for p_1/p_inf = 1.42,
    z/d_N = 1.96 (solid) and z/d_N = 7.32 (dashed)."""
    arr = render_clip(doc, 19, (0.22, 0.21, 0.72, 0.54))
    g = grey(arr)

    x_axis = find_dark_line(g, axis=1, lo=135, hi=165, band_lo=100, band_hi=820)
    y_axis = find_dark_line(g, axis=0, lo=840, hi=880, band_lo=180, band_hi=920)

    x_guesses = [(0.0, int(round(x_axis))), (0.2, 306), (0.4, 470), (0.6, 625), (0.8, 783), (1.0, 940)]
    x_px = [x_axis] + [find_tick_x(g, xg, y_axis, above=True, tick_h=22) for _, xg in x_guesses[1:]]
    x_val = [v for v, _ in x_guesses]
    ax, bx, x_res = fit_linear(x_px, x_val)

    y_guesses = [(0.0, int(round(y_axis))), (0.2, 703), (0.4, 546), (0.6, 390), (0.8, 232), (1.0, 75)]
    y_px = [y_axis] + [find_tick_y(g, yg, x_axis, right=True, tick_w=22) for _, yg in y_guesses[1:]]
    y_val = [v for v, _ in y_guesses]
    ay, by, y_res = fit_linear(y_px, y_val)

    def x_to_px(v: float) -> float:
        return (v - bx) / ax

    def y_to_px(v: float) -> float:
        return (v - by) / ay

    pts = []
    # z/d_N = 1.96 (solid curve): steep drop near r/r_w = 0..0.10, small bump at 0.15
    # For steep vertical section, trace x at fixed y, then y at fixed x for the tail.
    pts.append({"z_over_d": 1.96, "r_over_rw": 0.0, "r_over_d": 0.0, "p_norm_gauge": 1.0, "px_x": round(x_axis, 1), "px_y": round(y_to_px(1.0), 1)})
    for yv, xlo, xhi in [(0.90, 172, 195), (0.80, 180, 200), (0.60, 190, 210), (0.40, 198, 218), (0.20, 205, 225), (0.10, 208, 228)]:
        yp = int(round(y_to_px(yv)))
        sub = g[yp - 2:yp + 3, xlo:xhi]
        dark = np.maximum(0.0, 150.0 - sub).mean(axis=0)
        if dark.max() > 20.0:
            # Solid curve is the rightmost of the two steep curves near y>0.4 (dashed is to the left)
            idx = int(np.argmax(dark))
            xp = xlo + float(idx)
            rv = ax * xp + bx
            pts.append({
                "z_over_d": 1.96,
                "r_over_rw": round(rv, 4),
                "r_over_d": round(rv * DS71_RW_OVER_DN, 4),
                "p_norm_gauge": round(yv, 4),
                "px_x": round(xp, 1),
                "px_y": round(float(yp), 1),
            })
    for rv, ylo, yhi in [(0.10, 815, 855), (0.13, 810, 845), (0.16, 805, 840), (0.20, 820, 855), (0.25, 835, 860)]:
        xp = x_to_px(rv)
        yp = trace_curve_y_at_x(g, xp, ylo, yhi, thresh=150.0, half_x=2)
        if yp is not None:
            yv = max(0.0, ay * yp + by)
            pts.append({
                "z_over_d": 1.96,
                "r_over_rw": round(rv, 4),
                "r_over_d": round(rv * DS71_RW_OVER_DN, 4),
                "p_norm_gauge": round(yv, 4),
                "px_x": round(xp, 1),
                "px_y": round(yp, 1),
            })

    # z/d_N = 7.32 (dashed curve): drops slightly faster at small r, then crosses solid curve at r/r_w~0.075
    pts.append({"z_over_d": 7.32, "r_over_rw": 0.0, "r_over_d": 0.0, "p_norm_gauge": 1.0, "px_x": round(x_axis, 1), "px_y": round(y_to_px(1.0), 1)})
    for yv, xlo, xhi in [(0.80, 152, 175), (0.60, 160, 185), (0.40, 180, 212), (0.20, 215, 255), (0.10, 235, 280)]:
        yp = int(round(y_to_px(yv)))
        sub = g[yp - 4:yp + 5, xlo:xhi]
        dark = np.maximum(0.0, 150.0 - sub).mean(axis=0)
        if dark.max() > 15.0:
            idx = int(np.argmax(dark))
            xp = xlo + float(idx)
            rv = ax * xp + bx
            pts.append({
                "z_over_d": 7.32,
                "r_over_rw": round(rv, 4),
                "r_over_d": round(rv * DS71_RW_OVER_DN, 4),
                "p_norm_gauge": round(yv, 4),
                "px_x": round(xp, 1),
                "px_y": round(float(yp), 1),
            })
    for rv, ylo, yhi in [(0.18, 825, 855), (0.25, 835, 860), (0.35, 842, 860)]:
        xp = x_to_px(rv)
        yp = trace_curve_y_at_x(g, xp, ylo, yhi, thresh=150.0, half_x=3)
        if yp is not None:
            yv = max(0.0, ay * yp + by)
            pts.append({
                "z_over_d": 7.32,
                "r_over_rw": round(rv, 4),
                "r_over_d": round(rv * DS71_RW_OVER_DN, 4),
                "p_norm_gauge": round(yv, 4),
                "px_x": round(xp, 1),
                "px_y": round(yp, 1),
            })

    err_r = round(3.0 * abs(ax) * DS71_RW_OVER_DN + x_res * DS71_RW_OVER_DN, 4)
    err_p = round(3.0 * abs(ay) + y_res, 4)

    if verify_dir is not None:
        import matplotlib.pyplot as plt
        fig, axp = plt.subplots(figsize=(8, 8), dpi=150)
        axp.imshow(arr[:, :450])
        for zd, col in [(1.96, "ro-"), (7.32, "bs--")]:
            sub = sorted([p for p in pts if p["z_over_d"] == zd], key=lambda q: q["r_over_rw"])
            axp.plot([p["px_x"] for p in sub], [p["px_y"] for p in sub], col, ms=4, lw=1, label=f"z/dN={zd}")
        axp.legend()
        plt.tight_layout()
        plt.savefig(verify_dir / "ds71_fig14a_verify.png")
        plt.close()

    return {
        "source": "Donaldson & Snedeker (1971), JFM 45(2), Fig. 14(a), p. 299 (p_1/p_inf = 1.42, r_w/d_N = 9.2172)",
        "digitisation_error_r_over_d": err_r,
        "digitisation_error_p_norm_gauge": err_p,
        "axis_fit_max_resid": {"r_over_rw": round(x_res, 5), "p_norm_gauge": round(y_res, 5)},
        "points": pts,
    }


def digitise_ds71_fig13(doc: pymupdf.Document, verify_dir: pathlib.Path | None) -> dict:
    """Donaldson & Snedeker (1971) Fig. 13 (p. 298): flat-plate radial
    pressure p/p_P^0 vs r/r_N for p_1/p_inf = 3.57, z/d_N = 7.32."""
    arr = render_clip(doc, 18, (0.15, 0.19, 0.85, 0.48))
    g = grey(arr)

    x_axis = find_dark_line(g, axis=1, lo=150, hi=185, band_lo=100, band_hi=740)
    y_axis = find_dark_line(g, axis=0, lo=740, hi=775, band_lo=200, band_hi=1280)

    x_guesses = [(0.0, int(round(x_axis))), (1.0, 452), (2.0, 734), (3.0, 1016), (4.0, 1296)]
    x_px = [x_axis] + [find_tick_x(g, xg, y_axis, above=True, tick_h=22) for _, xg in x_guesses[1:]]
    x_val = [v for v, _ in x_guesses]
    ax, bx, x_res = fit_linear(x_px, x_val)

    y_guesses = [(0.2, int(round(y_axis))), (0.4, 646), (0.6, 531), (0.8, 417), (1.0, 303), (1.2, 189), (1.4, 75)]
    y_px = [y_axis] + [find_tick_y(g, yg, x_axis, right=True, tick_w=22) for _, yg in y_guesses[1:]]
    y_val = [v for v, _ in y_guesses]
    ay, by, y_res = fit_linear(y_px, y_val)

    def x_to_px(v: float) -> float:
        return (v - bx) / ax

    # Flat plate is the solid curve starting at (0, 1.0), rising gently to ~1.07 at r/r_N ~ 1.2,
    # then dropping to ~0.35 at r/r_N ~ 2.85 and rising slightly to ~0.38 at 3.15.
    targets = [
        (0.00, 290, 315),
        (0.40, 290, 310),
        (0.80, 275, 298),
        (1.00, 265, 285),
        (1.20, 255, 278),
        (1.40, 260, 290),
        (1.60, 305, 345),
        (1.80, 402, 445),
        (2.00, 470, 515),
        (2.20, 550, 595),
        (2.40, 610, 650),
        (2.60, 645, 668),
        (2.80, 662, 690),
        (3.00, 655, 685),
    ]
    pts = []
    for r_rn, ylo, yhi in targets:
        xp = x_to_px(r_rn)
        yp = trace_curve_y_at_x(g, xp, ylo, yhi, thresh=150.0, half_x=2)
        if yp is not None:
            pv = ay * yp + by
            pts.append({
                "r_over_rn": r_rn,
                "r_over_d": round(0.5 * r_rn, 4),
                "p_over_p_stag": round(pv, 4),
                "px_x": round(xp, 1),
                "px_y": round(yp, 1),
            })

    err_r = round(2.0 * abs(ax) * 0.5 + x_res * 0.5, 4)
    err_p = round(2.0 * abs(ay) + y_res, 4)

    if verify_dir is not None:
        import matplotlib.pyplot as plt
        fig, axp = plt.subplots(figsize=(10, 7), dpi=150)
        axp.imshow(arr)
        axp.plot([p["px_x"] for p in pts], [p["px_y"] for p in pts], "ro-", ms=4, lw=1, label="Flat plate")
        axp.legend()
        plt.tight_layout()
        plt.savefig(verify_dir / "ds71_fig13_verify.png")
        plt.close()

    return {
        "source": "Donaldson & Snedeker (1971), JFM 45(2), Fig. 13, p. 298 (p_1/p_inf = 3.57, z/d_N = 7.32)",
        "digitisation_error_r_over_d": err_r,
        "digitisation_error_p_over_p_stag": err_p,
        "axis_fit_max_resid": {"r_over_rn": round(x_res, 5), "p_over_p_stag": round(y_res, 5)},
        "points": pts,
    }


def write_csv(path: pathlib.Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ds71_pdf", type=pathlib.Path)
    ap.add_argument("lh80_pdf", type=pathlib.Path)
    ap.add_argument("--out-dir", type=pathlib.Path, default=pathlib.Path(__file__).parent)
    ap.add_argument("--verify-dir", type=pathlib.Path, default=None)
    args = ap.parse_args()

    if args.verify_dir is not None:
        args.verify_dir.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    ds = pymupdf.open(str(args.ds71_pdf))
    lh = pymupdf.open(str(args.lh80_pdf))

    d_lh8 = digitise_lh80_fig8(lh, args.verify_dir)
    d_ds15 = digitise_ds71_fig15(ds, args.verify_dir)
    d_ds14a = digitise_ds71_fig14a(ds, args.verify_dir)
    d_ds13 = digitise_ds71_fig13(ds, args.verify_dir)

    write_csv(args.out_dir / "lamont_hunt_1980_fig8.csv", d_lh8["points"],
              ["series", "z_tp_over_z_tm", "z_ts_over_z_tm", "standoff_over_z_tm"])
    write_csv(args.out_dir / "donaldson_snedeker_1971_fig15.csv", d_ds15["points"],
              ["pr_exit", "pa_over_p0", "z_over_d", "p_stag_over_p0"])
    write_csv(args.out_dir / "donaldson_snedeker_1971_fig14a.csv", d_ds14a["points"],
              ["z_over_d", "r_over_rw", "r_over_d", "p_norm_gauge"])
    write_csv(args.out_dir / "donaldson_snedeker_1971_fig13.csv", d_ds13["points"],
              ["r_over_rn", "r_over_d", "p_over_p_stag"])

    summary = {
        "lamont_hunt_1980_fig8": d_lh8,
        "donaldson_snedeker_1971_fig15": d_ds15,
        "donaldson_snedeker_1971_fig14a": d_ds14a,
        "donaldson_snedeker_1971_fig13": d_ds13,
    }
    (args.out_dir / "digitised_reference.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("Digitisation complete:")
    for k, v in summary.items():
        print(f"  {k}: {len(v['points'])} points, axis_resid={v['axis_fit_max_resid']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
