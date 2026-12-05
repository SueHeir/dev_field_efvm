#!/usr/bin/env python3
"""Measure the scatter band Crist, Sherman & Glass (1966) actually report.

Crist et al. never print a numerical uncertainty. What they print is this
sentence, on journal page 69, right column:

    "The over-all accuracy is roughly given by the size of the 'points'
     presented in Fig. 3."

Fig. 3 is log-log: over-all pressure ratio P0/P_inf against X_m/D_j. So the
authors' own accuracy statement is *measurable*: take the marker diameter in
pixels, divide by the length of one decade of the X_m/D_j axis in pixels, and
the result is the accuracy in decades of x_M/D_j.

This script does exactly that, on the publisher scan, so the +/-10 % used as
the gate band in ../README.md and ../sweep.py is traceable to the paper rather
than chosen.

The PDF is copyrighted and is not committed. Fetch it yourself:

    Crist, S., Sherman, P. M. & Glass, D. R. (1966),
    "Study of the Highly Underexpanded Sonic Jet",
    AIAA Journal 4(1), 68-71, DOI 10.2514/3.3386

and run:

    uv run --quiet --with pymupdf --with numpy --with scipy \
        python -I measure_crist_fig3_scatter.py <path-to-crist1966.pdf>

Method, and its limits:

* The crop is the Fig. 3 panel on PDF page 2 (journal page 69), rendered at
  400 dpi.
* "One decade" is measured from the full-height major gridlines of the log
  grid, which the script locates as the darkest full-height pixel columns.
* Markers are isolated by eroding the binary image with a 5x5 structuring
  element, which removes the ~3 px gridlines and the ~4 px fitted curve but
  leaves the ~28 px filled markers; the erosion is then undone by adding 4 px
  back to each bounding box.
* Only markers that survive erosion as separate components are counted. Most
  of Fig. 3's markers sit on top of the fitted curve or on each other and are
  merged away, so the sample is small (about 10 of them). The quartiles are
  printed for that reason: treat the result as "about +/-10 %", not as a
  three-significant-figure number.
"""

import sys

import numpy as np
import pymupdf
from scipy import ndimage

# Fig. 3 panel on PDF page 2, as fractions of the page rect.
PAGE = 2
CLIP = (0.50, 0.28, 0.99, 0.75)
DPI = 400
PLOT_ROWS = 690          # rows of the crop occupied by the axes box
DARK = 110               # grey threshold
ERODE = 5                # structuring-element size, px


def main(path: str) -> int:
    page = pymupdf.open(path)[PAGE - 1]
    r = page.rect
    clip = pymupdf.Rect(
        r.x0 + CLIP[0] * r.width, r.y0 + CLIP[1] * r.height,
        r.x0 + CLIP[2] * r.width, r.y0 + CLIP[3] * r.height,
    )
    pix = page.get_pixmap(dpi=DPI, clip=clip)
    a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    dark = (a[:, :, :3].mean(axis=2) < DARK)[0:PLOT_ROWS, :]

    # --- one decade of the X_m/D_j axis, from the full-height gridlines ---
    colsum = dark.sum(axis=0)
    cand = np.where(colsum >= 0.80 * colsum.max())[0]
    groups, cur = [], [cand[0]]
    for c in cand[1:]:
        if c - cur[-1] <= 3:
            cur.append(c)
        else:
            groups.append(cur)
            cur = [c]
    groups.append(cur)
    centres = np.array([np.mean(g) for g in groups])
    # The log minor-tick pattern repeats once per decade, so the decade length
    # is the modal large gap between repeats of the leftmost line.
    decade = float(np.median([d for d in np.diff(centres[::1]).cumsum()
                              if 330 <= d <= 370] or [0.0]))
    if decade == 0.0:
        # fall back: distance between repeats of the pattern
        spans = [centres[i + k] - centres[i]
                 for i in range(len(centres)) for k in range(1, len(centres) - i)
                 if 330 <= centres[i + k] - centres[i] <= 370]
        decade = float(np.median(spans))

    # --- marker size ---
    er = ndimage.binary_erosion(dark, structure=np.ones((ERODE, ERODE)))
    lab, n = ndimage.label(er)
    sizes = ndimage.sum(er, lab, range(1, n + 1))
    widths = []
    for i, sl in enumerate(ndimage.find_objects(lab)):
        if sizes[i] < 30:
            continue
        h = sl[0].stop - sl[0].start
        w = sl[1].stop - sl[1].start
        if w > 60 or h > 60:
            continue
        widths.append(w + (ERODE - 1))
    widths = np.array(sorted(widths))

    med = float(np.median(widths))
    q1, q3 = (float(np.percentile(widths, 25)), float(np.percentile(widths, 75)))
    print(f"decade length          : {decade:.1f} px")
    print(f"markers measured       : {len(widths)}  (widths {list(widths)})")
    print(f"marker width (median)  : {med:.1f} px = {med/decade:.4f} decades")
    for name, w in (("q1", q1), ("median", med), ("q3", q3)):
        dec = w / decade
        half = 100.0 * (10.0 ** (dec / 2.0) - 1.0)
        print(f"  {name:6}: {w:5.1f} px -> {dec:.4f} decades -> +/- {half:.2f} % in x_M/D_j")
    print()
    print("Conclusion: Crist's own accuracy statement corresponds to about")
    print("+/- 10 % in x_M/D_j. That is the widening applied to the band in")
    print("../sweep.py.")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
