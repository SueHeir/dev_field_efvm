#!/usr/bin/env python3
"""Digitize Fig. 2h of Woodward & Colella (1984) -- the converged PPMLR density
profile of the interacting-blast-wave problem at t = 0.038 -- and apply the SAME
feature-detection rule the Rust gate applies to the solver output.

    uv run --quiet --with pymupdf --with numpy --with pillow python -I \
        reference/digitize_fig2h.py /path/to/woodward_colella_1984.pdf

Writes, next to this script:
  wc1984_fig2h_density.csv    x, rho   (one row per pixel column of the figure)
  wc1984_fig2h_features.toml  the detected discontinuity positions + peak density

Why a pixel digitizer and not a table: the paper publishes this profile only as a
figure (Fig. 2h, p. 128). Table I publishes the *errors* of each scheme, not the
profile, so wave positions can only be read off the plot. Everything about that
reading is recorded here so a reviewer can redo it.

Calibration is taken from the plot's own inward tick marks, not by eye:
  x ticks at 0.0,0.2,...,1.0 and y ticks at rho = 0,2,4,6 are located as the short
  ink runs just inside the frame; the affine map between pixel and data
  coordinates is fitted to them.
The curve is read as the MIDLINE of the ink in each pixel column (the plotted
line has finite thickness, ~0.15 in rho; that thickness is the dominant
uncertainty and is reported as `rho_line_halfwidth`).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
# Fig. 2h is the lower-right panel of journal page 128 (0-based PDF page 13 of the
# cs.lbl.gov scan). Clip is in fractions of the page box.
PAGE = 13
CLIP = (660 / 1300, 540 / 1798, 1000 / 1300, 900 / 1798)
DPI = 900

# --- the shared detection rule (mirrored in main.rs::detect_features) ---------
W_PHYS = 0.008   # half-width of the jump window, in domain units
J_MIN = 0.25     # minimum |rho(x+w) - rho(x-w)| for a feature
S_MIN = 0.35     # and minimum |jump| / max(rho(x-w), rho(x+w))
# Why both: the absolute bound rejects wiggles in the rho ~ 0.17 gas on the left,
# and the relative bound rejects the smooth post-shock decline (|jump| ~ 0.33 over
# 2w but only 0.06 relative) while keeping the weakest real feature, the
# right-moving shock at x ~ 0.865 (|jump| ~ 0.59, 0.69 relative).


def render(pdf: Path) -> np.ndarray:
    import pymupdf
    from PIL import Image

    page = pymupdf.open(pdf)[PAGE]
    r = page.rect
    clip = pymupdf.Rect(r.width * CLIP[0], r.height * CLIP[1],
                        r.width * CLIP[2], r.height * CLIP[3])
    pix = page.get_pixmap(dpi=DPI, clip=clip)
    png = HERE / "_fig2h_render.png"
    pix.save(png)
    img = np.asarray(Image.open(png).convert("L"), dtype=float)
    png.unlink()
    return img < 128  # ink mask


def runs(mask1d: np.ndarray, thresh: float) -> list[tuple[float, int]]:
    out, cur = [], []
    for i, v in enumerate(mask1d):
        if v > thresh:
            cur.append(i)
        elif cur:
            out.append((float(np.mean(cur)), len(cur)))
            cur = []
    if cur:
        out.append((float(np.mean(cur)), len(cur)))
    return out


def calibrate(ink: np.ndarray) -> tuple[float, float, float, float]:
    """Return (x_px_at_0, x_px_at_1, y_px_at_rho0, y_px_at_rho6)."""
    h, w = ink.shape
    # The frame strokes are slightly broken in the scan, so the thresholds are set
    # below their nominal 0.72 (cols) / 0.75 (rows) coverage; a tall
    # vertical stroke of the curve can also clear it, but taking min/max is immune.
    frame_cols = [i for i in range(w) if ink[:, i].sum() > 0.5 * h]
    frame_rows = [j for j in range(h) if ink[j, :].sum() > 0.6 * w]
    left, right = min(frame_cols), max(frame_cols)
    top, bottom = min(frame_rows), max(frame_rows)
    # Inward ticks: short ink runs in a thin band just inside the frame.
    # Ticks are short strokes (<= 10 px) strictly inside the frame; the length
    # bound is what separates them from the plotted curve, which also crosses
    # these thin bands.
    xt = [c for c, n in runs(ink[bottom - 12:bottom - 1, :].sum(axis=0), 5)
          if left + 5 <= c <= right - 5 or abs(c - left) < 5 or abs(c - right) < 5]
    yt = [r for r, n in runs(ink[:, left + 2:left + 13].sum(axis=1), 5)
          if top + 5 <= r <= bottom - 5 and 2 <= n <= 10]
    if len(xt) != 6:
        raise SystemExit(f"expected 6 x ticks (0,.2,..,1.0), found {xt}")
    if len(yt) != 4:
        raise SystemExit(f"expected 4 y ticks (0,2,4,6), found {yt}")
    yt = sorted(yt)  # rho = 6, 4, 2, 0 from the top
    # Least-squares affine fit through the tick values.
    ax, bx = np.polyfit([0.0, 0.2, 0.4, 0.6, 0.8, 1.0], sorted(xt), 1)
    ay, by = np.polyfit([6.0, 4.0, 2.0, 0.0], yt, 1)
    return bx, ax + bx, by, 6.0 * ay + by


def trace(ink: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    x0px, x1px, y0px, y6px = calibrate(ink)
    h, w = ink.shape
    frame_rows = [j for j in range(h) if ink[j, :].sum() > 0.6 * w]
    top, bottom = min(frame_rows) + 12, max(frame_rows) - 8
    xs, mids, spans = [], [], []
    # Start/end clear of the inward tick marks on the left and right frame, which
    # would otherwise be read as curve ink.
    for c in range(int(round(x0px)) + 16, int(round(x1px)) - 15):
        rows = np.flatnonzero(ink[top:bottom, c]) + top
        if rows.size == 0:
            continue
        lo, hi = rows.max(), rows.min()
        rho = lambda py: (y0px - py) * 6.0 / (y0px - y6px)
        xs.append((c - x0px) / (x1px - x0px))
        mids.append(0.5 * (rho(lo) + rho(hi)))
        spans.append(rho(hi) - rho(lo))
    return np.array(xs), np.array(mids), float(np.median(spans)) / 2.0


def detect(xs: np.ndarray, rho: np.ndarray) -> list[dict]:
    """The shared rule. See main.rs::detect_features for the Rust twin."""
    n = len(xs)
    dx = (xs[-1] - xs[0]) / (n - 1)
    w = max(1, int(round(W_PHYS / dx)))
    jump = np.full(n, np.nan)
    jump[w:n - w] = rho[2 * w:] - rho[:n - 2 * w]
    cand = []
    for i in range(w, n - w):
        if not np.isfinite(jump[i]) or abs(jump[i]) < J_MIN:
            continue
        scale = max(abs(rho[i - w]), abs(rho[i + w]))
        if scale <= 0.0 or abs(jump[i]) / scale < S_MIN:
            continue
        lo, hi = max(w, i - w), min(n - w, i + w + 1)
        if abs(jump[i]) >= np.nanmax(np.abs(jump[lo:hi])) - 1e-12:
            cand.append(i)
    # Merge candidates closer than 2w, keeping the strongest.
    kept: list[int] = []
    for i in cand:
        if kept and (i - kept[-1]) < 2 * w:
            if abs(jump[i]) > abs(jump[kept[-1]]):
                kept[-1] = i
        else:
            kept.append(i)
    feats = []
    for i in kept:
        rl = float(np.median(rho[max(0, i - 2 * w):i - w + 1]))
        rr = float(np.median(rho[i + w:min(n, i + 2 * w + 1)]))
        half = 0.5 * (rl + rr)
        pos = float(xs[i])
        for k in range(max(0, i - w), min(n - 1, i + w)):
            a, b = rho[k], rho[k + 1]
            if (a - half) * (b - half) <= 0.0 and a != b:
                pos = float(xs[k] + (xs[k + 1] - xs[k]) * (half - a) / (b - a))
                break
        feats.append({"x": pos, "rho_left": rl, "rho_right": rr,
                      "jump": float(jump[i])})
    return feats


# W&C p. 146: "from left to right, the contact discontinuity which originally
# formed at x = 0.1, the shock which originally formed at x = 0.9, the contact
# discontinuity which formed when the two shocks collided, the contact
# discontinuity which originally formed at x = 0.9, and the shock which
# originally formed at x = 0.1."
NAMES = ["contact_from_x0.1", "shock_from_x0.9", "contact_from_collision",
         "contact_from_x0.9", "shock_from_x0.1"]


def main() -> int:
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    ink = render(Path(sys.argv[1]))
    xs, rho, halfwidth = trace(ink)
    np.savetxt(HERE / "wc1984_fig2h_density.csv", np.vstack([xs, rho]).T,
               delimiter=",", header="x,rho", comments="", fmt="%.6f")
    feats = detect(xs, rho)
    if len(feats) != 5:
        raise SystemExit(f"expected 5 discontinuities, detected {len(feats)}: {feats}")
    imax = int(np.argmax(rho))
    # Width of the density plateau within 0.3 of the peak (the spike is flat-topped,
    # so a bare argmax is not a stable location).
    near = np.flatnonzero(rho >= rho[imax] - 0.3)
    lines = [
        "# Woodward & Colella, J. Comput. Phys. 54 (1984) 115-173, Fig. 2h (p. 128):",
        "# converged PPMLR density profile of the interacting-blast-wave problem at",
        "# t = 0.038, read off the published figure by reference/digitize_fig2h.py.",
        "# Regenerate with that script; do not hand-edit.",
        "",
        "[digitization]",
        f'rule = "midline of the plotted ink per pixel column; axes calibrated on the plot\'s own inward tick marks"',
        f"dpi = {DPI}",
        f"rho_line_halfwidth = {halfwidth:.4f}   # printed line thickness -> rho uncertainty",
        f"x_pixel_size = {float(xs[1] - xs[0]):.6f}",
        "",
        "[detection]",
        f"w_phys = {W_PHYS}",
        f"j_min = {J_MIN}",
        f"s_min = {S_MIN}",
        'rule = "local extrema of jump(x) = rho(x+w)-rho(x-w) with |jump| >= j_min AND |jump|/max(rho(x-w),rho(x+w)) >= s_min, merged within 2w, keeping the strongest; position = where rho crosses the midpoint of the median left and right states"',
        "",
        f"[peak]",
        f"rho = {float(rho[imax]):.4f}",
        f"x = {float(xs[imax]):.4f}",
        f"x_plateau_lo = {float(xs[near.min()]):.4f}",
        f"x_plateau_hi = {float(xs[near.max()]):.4f}",
        "",
    ]
    for name, f in zip(NAMES, feats):
        lines += [
            "[[feature]]",
            f'name = "{name}"',
            f"x = {f['x']:.4f}",
            f"rho_left = {f['rho_left']:.4f}",
            f"rho_right = {f['rho_right']:.4f}",
            "",
        ]
    (HERE / "wc1984_fig2h_features.toml").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
