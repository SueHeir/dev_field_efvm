#!/usr/bin/env python3
"""Measure the pre-shock density wave in Shu & Osher's own Figure 46.

WHY THIS EXISTS
---------------
The primary source states the initial condition twice and the two statements
disagree about one number.

  Shu, C.-W. and Osher, S., "Efficient Implementation of Essentially
  Non-Oscillatory Shock Capturing Schemes, II", ICASE Report No. 88-24 /
  NASA CR-181656, April 1988 (published as J. Comput. Phys. 83(1):32-78, 1989,
  DOI 10.1016/0021-9991(89)90222-2). NTRS ID 19880014833.

* Equation (5.11), printed page 23, gives  rho = 1 + eps*sin(5x)  ahead of the
  shock, and the sentence immediately below it says "We take eps = 0.1."
* Figure 46, printed page 54 -- the figure that same sentence points at
  ("The results are in Figures 46-52") -- plots the density at t = 1.8 with a
  pre-shock wave that is plainly 1 +/- 0.2.

The whole downstream literature uses eps = 0.2, and so does the fleet's
benchmarks.csv row V04; but benchmarks.csv is a lead, not a source, and this
benchmark is required to take its numbers from the paper. So we measure the
paper's figure instead of believing either secondary account.

WHAT IT DOES
------------
Downloads the scanned report from NTRS, renders the page carrying Figure 46,
locates the plot box from its own axis lines, converts pixels to (x, rho) using
the axis limits printed on the figure (x in [-5, 5], rho in [0, 5]), traces the
centre line of the pre-shock wave over x in [2.9, 4.9] -- clear of the shock at
x ~ 2.39 and of the right frame -- and least-squares fits

    rho(x) = c0 + A*cos(k x) + B*sin(k x)

both at the paper's stated k = 5 and with k free.

Run:  uv run --quiet --with pymupdf --with numpy python -I digitize_fig46.py

Measured 2026-12-05 (values recorded in so1989_fig46_preshock.toml):

    k fixed at 5 :  mean 0.9844   amplitude 0.1873   (A 0.0091, B 0.1871)  rms 0.0336
    k free       :  mean 0.9830   amplitude 0.1874   k 5.140               rms 0.0321

The fitted mean is 1.00 to within 1.6%, the fitted wavenumber is 5 to within
2.8%, the cosine coefficient is ~0 and the sine coefficient carries the whole
amplitude -- i.e. the figure is rho = 1 + eps*sin(5x) with eps = 0.19 +/- 0.01,
where the residual bias is the finite thickness of the plotted line and the
~2% scan skew. eps = 0.1 is excluded by a factor of two. This benchmark
therefore uses eps = 0.2.
"""

from __future__ import annotations

import pathlib
import sys
import urllib.request

import numpy as np
import pymupdf

URL = "https://ntrs.nasa.gov/api/citations/19880014833/downloads/19880014833.pdf"
PDF = pathlib.Path(__file__).with_name("ntrs_19880014833.pdf")

# Page of the PDF (0-based) carrying Figure 46; printed page number is 54.
PAGE = 58
# Vertical slice of that page occupied by Figure 46.
SLICE = (0.48, 1.00)
# Axis limits printed on Figure 46.
X_LIMITS = (-5.0, 5.0)
RHO_LIMITS = (0.0, 5.0)
# Pre-shock fit window: right of the shock (x ~ 2.39) and left of the frame.
FIT_X = (2.9, 4.9)
# Rows of the image to search for the wave, in density units: wide enough for
# 1 +/- 0.3, narrow enough to exclude the post-shock plateau and the axes.
BAND_RHO = (0.4, 1.8)
DPI = 400


def fetch() -> pathlib.Path:
    if not PDF.exists():
        print(f"downloading {URL}", file=sys.stderr)
        urllib.request.urlopen(URL, timeout=120)  # noqa: S310 - fixed NTRS URL
        with urllib.request.urlopen(URL, timeout=120) as r, PDF.open("wb") as f:  # noqa: S310
            f.write(r.read())
    return PDF


def render(pdf: pathlib.Path) -> np.ndarray:
    doc = pymupdf.open(pdf)
    page = doc[PAGE]
    r = page.rect
    clip = pymupdf.Rect(r.x0, r.y0 + SLICE[0] * r.height, r.x1, r.y0 + SLICE[1] * r.height)
    pix = page.get_pixmap(dpi=DPI, clip=clip, colorspace=pymupdf.csGRAY)
    a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width)
    return a < 128  # ink mask


def plot_box(ink: np.ndarray) -> tuple[int, int, int, int]:
    """Top, bottom, left, right of Figure 46's frame, found from its own axis
    lines rather than from hardcoded pixel offsets.

    The scanned frame lines are broken -- a true frame row carries ink across
    only about half the box width -- so they are found by thresholding against
    the box width and then clustering adjacent rows. The rendered slice also
    catches the bottom frame of Figure 45 above, so of the row clusters we take
    the LAST TWO: Figure 46 is the lower figure on the page.
    """
    h = ink.shape[0]
    cols = np.nonzero(ink.sum(axis=0) > 0.35 * h)[0]
    left, right = int(cols.min()), int(cols.max())
    rows = np.nonzero(ink.sum(axis=1) > 0.40 * (right - left))[0]

    clusters, run = [], [int(rows[0])]
    for i in rows[1:]:
        if int(i) - run[-1] <= 4:
            run.append(int(i))
        else:
            clusters.append(int(round(float(np.mean(run)))))
            run = [int(i)]
    clusters.append(int(round(float(np.mean(run)))))
    if len(clusters) < 2:
        raise SystemExit(f"found {len(clusters)} frame row(s); expected at least 2")
    top, bottom = clusters[-2], clusters[-1]
    if not 1.2 < (right - left) / (bottom - top) < 1.7:
        raise SystemExit(f"frame aspect {(right-left)/(bottom-top):.2f} is not Figure 46's")
    return top, bottom, left, right


def main() -> int:
    ink = render(fetch())
    top, bot, left, right = plot_box(ink)
    print(f"plot box: rows {top}..{bot}, cols {left}..{right}")

    def rho_of(row: float) -> float:
        f = (bot - row) / (bot - top)
        return RHO_LIMITS[0] + f * (RHO_LIMITS[1] - RHO_LIMITS[0])

    def row_of(rho: float) -> int:
        f = (rho - RHO_LIMITS[0]) / (RHO_LIMITS[1] - RHO_LIMITS[0])
        return int(round(bot - f * (bot - top)))

    def col_of(x: float) -> int:
        f = (x - X_LIMITS[0]) / (X_LIMITS[1] - X_LIMITS[0])
        return int(round(left + f * (right - left)))

    r_lo, r_hi = row_of(BAND_RHO[1]), row_of(BAND_RHO[0])
    xs, mid = [], []
    for x in np.arange(FIT_X[0], FIT_X[1], 0.005):
        c = col_of(x)
        if c >= right - 8:
            continue
        idx = np.nonzero(ink[r_lo:r_hi, c])[0]
        if len(idx) == 0:
            continue
        xs.append(x)
        mid.append(0.5 * (rho_of(r_lo + idx.min()) + rho_of(r_lo + idx.max())))
    xs, mid = np.array(xs), np.array(mid)
    print(f"{len(xs)} traced samples, rho in [{mid.min():.4f}, {mid.max():.4f}]")

    def fit(k: float):
        M = np.column_stack([np.ones_like(xs), np.cos(k * xs), np.sin(k * xs)])
        c, *_ = np.linalg.lstsq(M, mid, rcond=None)
        return c, float(np.sqrt(np.mean((mid - M @ c) ** 2)))

    c5, rms5 = fit(5.0)
    print(f"k = 5 (paper):  mean {c5[0]:.4f}  amplitude {np.hypot(c5[1], c5[2]):.4f}  "
          f"A {c5[1]:.4f}  B {c5[2]:.4f}  rms {rms5:.4f}")

    ks = np.arange(4.0, 6.001, 0.005)
    best_k = min(ks, key=lambda k: fit(k)[1])
    cb, rmsb = fit(best_k)
    print(f"k free:         mean {cb[0]:.4f}  amplitude {np.hypot(cb[1], cb[2]):.4f}  "
          f"k {best_k:.3f}  rms {rmsb:.4f}")

    eps = np.hypot(c5[1], c5[2])
    print()
    print(f"=> the figure shows eps = {eps:.3f}; the text on printed p.23 says 0.1.")
    print("=> this benchmark uses eps = 0.2 (config.toml problem.rho_right_eps).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
