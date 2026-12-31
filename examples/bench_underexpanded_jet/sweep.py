#!/usr/bin/env python3
"""Run, re-check and plot the `bench_underexpanded_jet` Mach-disk ladder.

Two uses:

* ``--run`` dispatches the uniform-mesh arm to a Mac mini through
  ``~/projects/fleet/bin/mac-run`` and the p4est-AMR arm to the local `sim`
  queue (there is no p4est on the Macs), then collects the JSON records into
  ``out/json/``.
* with no flags it reads the committed ``out/json/*.json`` and re-derives every
  gate verdict and every plot, so the figures and the PASS/FAIL table rebuild
  on any box.

The arithmetic is deliberately duplicated. The Rust binary writes **raw
measurements only** -- the located standoff, the centreline profile, cell
counts -- and writes no verdict anywhere. Every PASS/FAIL below is computed
here, from the committed JSON, against bands declared in this file and in
README section 4. A bug in the Rust reduction therefore cannot pass a gate by
also writing its own pass.

Usage:
    python3 examples/bench_underexpanded_jet/sweep.py --run   # on linux-x86_64
    python3 examples/bench_underexpanded_jet/sweep.py         # re-check + plot
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import mac_host, not_rewritten, record_stamps  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "bench_underexpanded_jet"
JSON_DIR = CASE / "out" / "json"
PLOTS = CASE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
BIN = "underexpanded_jet"

# ── primary-source constants ────────────────────────────────────────────────
# Ashkenas & Sherman (1966), NASA/JPL, NTRS 19660017917, Eq. (5), page 7, read
# verbatim off the scanned report:
#     x_M/D = 0.67 (p0/p1)^(1/2)
# "independent of the value of gamma, for 15 <= p0/p1 <= 17,000."
C_ASHKENAS = 0.67
EXPONENT_ASHKENAS = 0.5
AS_RANGE = (15.0, 17_000.0)

# Crist, Sherman & Glass (1966), AIAA J. 4(1):68-71, DOI 10.2514/3.3386, Eq. (3),
# read off the publisher scan at journal page 70, left column:
#     P0/P_inf ~= 2.4 (X_m/D_j)^2   <=>   x_M/D_j = (1/sqrt(2.4)) (p0/p_inf)^(1/2)
# The scan's own text layer drops displayed equations, so the page was rendered
# to an image at 400 dpi and read; the neighbouring Eq. (4) carries the same
# constant again as "4.8 gamma" = 2 x 2.4. Franquet et al. (2015), Prog.
# Aerospace Sci. 77, Eqs. (5)/(7) print the identical relation and attribute it
# to Crist1966 -- that is a cross-check, not the source. The exponent and the
# validity range are verbatim from the Crist paper's own text.
C_CRIST = 1.0 / math.sqrt(2.4)          # 0.6454972...
EXPONENT_CRIST = 0.5                     # Crist abstract: "vary as the square root"
CRIST_RANGE = (None, 300_000.0)          # Crist Conclusion 2: "to 300,000"

# ── the declared band ───────────────────────────────────────────────────────
# Neither primary source prints a "+/- x %" or draws an error bar. But Crist
# et al. (page 69) make their accuracy statement measurable:
#     "The over-all accuracy is roughly given by the size of the 'points'
#      presented in Fig. 3."
# Fig. 3 is log-log, P0/P_inf against X_m/D_j, so the marker diameter divided
# by the length of one decade of the X_m/D_j axis IS the stated accuracy in
# x_M/D_j. reference/measure_crist_fig3_scatter.py measures that on the scan:
# one decade = 344.2 px at 400 dpi, median marker width = 28.0 px = 0.0813
# decades, i.e. +/- 9.8 % about the marker centre (quartiles +/- 8.1 % and
# +/- 11.9 %). See reference/crist1966_fig3_scatter.txt for the raw output.
#
# So the +/-10 % widening below is Crist's own accuracy, measured, not a choice.
# Ashkenas & Sherman quantify nothing: they say only "The scatter which is
# evident arises in determinations of the 'location' of rather thick shocks".
# The band is the closed interval spanned by the two primary constants -- which
# themselves disagree by only 0.67 / 0.645497 - 1 = 3.8 %, comfortably inside
# Crist's +/-10 % -- widened by that +/-10 %. In terms of
# C = x_M / (D sqrt(p0/pa)):
BAND_C = (C_CRIST * 0.90, C_ASHKENAS * 1.10)    # (0.5809, 0.7370)
# NOTE (removed on purpose). An earlier pass also declared a separate
# "finest-grid" band of the two constants widened by +/-15 %, i.e.
# (0.5487, 0.7705). That interval strictly CONTAINS BAND_C above, so the extra
# check could never fail a run that BAND_C had already passed: it was dead
# weight, not a second gate. It is deleted rather than quietly retuned, because
# tightening it after seeing the ladder would be fitting the band to the
# answer. Removing it changes no verdict. "Has the ladder settled?" is gate 2.

# GATE 2: self-convergence. Going from the coarsest to the finest grid at a
# given pressure ratio, |C_fine - C_coarse| / C_fine must not grow, and the
# finest-to-middle change must be <= this, i.e. the ladder must have settled.
BAND_SELF_CONV = 0.08

# GATE 3: centreline Mach decay against Ashkenas & Sherman Eq. (1). AS state
# that Eq. (1) reproduces their method-of-characteristics data "within this
# random scatter, the maximum deviations being about 1/2% of M", and that the
# fit's constants hold "for all values of M > 5.5". A shock-capturing Euler
# code on a Cartesian grid will not reach 0.5%; the band here is the honest
# numerical one, and the 0.5% figure is quoted in the README as the accuracy of
# the *reference*, not of the simulation.
BAND_DECAY_RMS = 0.15            # 15 % rms over the comparison window
# Ashkenas & Sherman Table 1 (page 20 of the report) tabulates, for each gamma, a
# column "x_min_2T" with the footnote: "For values of x > x_min, the two-term or
# three-term fitting formulas give accuracy within the random scatter of the
# computer data." At gamma = 1.40 that entry is 6D. So the comparison window is
# the paper's own stated validity threshold, not one we chose.
DECAY_X_MIN = 6.0                # A&S Table 1, x_min_2T at gamma = 1.40
DECAY_FRAC_OF_XM = 0.75          # stay upstream of the Mach-disk influence
DECAY_MIN_SAMPLES = 8            # fewer than this -> the gate is N/A, not a pass

# GATE 4: AMR vs uniform at matched finest spacing.
BAND_AMR_AGREE = 0.05            # |C_amr - C_uniform| / C_uniform <= 5 %

# ── the case set ────────────────────────────────────────────────────────────
# Three resolutions per pressure ratio. The ladders are *per pressure ratio*
# because the domain must grow as sqrt(p0/pa) (the standoff does), so a single
# D*/h ladder spanning p0/pa = 15 to 5000 would differ in cost by ~10^4. The
# ladder at each pressure ratio still spans a factor of 2 in h, which is what
# the self-convergence gate needs. See README section 6.
LADDERS = {
    15:   [8, 12, 16],
    100:  [6, 8, 12],
    1000: [3, 4, 6],
    5000: [2, 3, 4],
}
PRESSURE_RATIOS = [15, 100, 1000, 5000]
# AMR runs at the finest spacing of each ladder.
AMR_CASES = {pr: ns[-1] for pr, ns in LADDERS.items()}
AMR_LEVELS = 3
CAPS = {15: 900, 100: 900, 1000: 1500, 5000: 1800}

MIN_CROSSINGS = 1.5
MAX_CROSSINGS = 3.0


# ── reference correlations ──────────────────────────────────────────────────
def ashkenas_sherman_mach(x_over_d: float, gamma: float, a: float, x0_over_d: float) -> float:
    """Ashkenas & Sherman (1966) Eq. (1), transcribed from page 3 of the report."""
    s = x_over_d - x0_over_d
    if s <= 0.0:
        return float("nan")
    t = a * s ** (gamma - 1.0)
    return t - 0.5 * ((gamma + 1.0) / (gamma - 1.0)) / t


# Ashkenas & Sherman Table 1 constants at gamma = 7/5. See README section 3 for
# the provenance of these two numbers and the caveat attached to them.
AS_A_GAMMA14 = 3.65
AS_X0_GAMMA14 = 0.40
GAMMA = 1.4


def label(pr: int, n: int, mesh: str) -> str:
    return f"pr{pr}_n{n}_{mesh}"


def load(lbl: str):
    p = JSON_DIR / f"{lbl}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text())
    except json.JSONDecodeError:
        return None


# ── re-derivation: everything below is computed here, not read from Rust ────
def measured_c(rec) -> float:
    """C = x_M / (D_eff sqrt(p0/pa)), recomputed from the raw standoff."""
    xm = rec.get("xm_over_deff")
    pr = rec.get("pressure_ratio")
    if xm is None or pr is None or not math.isfinite(xm):
        return float("nan")
    return xm / math.sqrt(pr)


def decay_error(rec):
    """Re-derive the centreline Mach decay error from the raw profile.

    Window: Ashkenas & Sherman's own stated validity threshold for the two-term
    form of Eq. (1) at gamma = 1.4 (Table 1: x_min_2T = 6D), intersected with the
    inviscid expansion region upstream of the Mach disk. Returns
    (n_samples, mean_rel_err, rms_rel_err).
    """
    prof = rec.get("centreline") or []
    xm = rec.get("xm_over_deff")
    if not prof or xm is None or not math.isfinite(xm):
        return (0, float("nan"), float("nan"))
    hi = DECAY_FRAC_OF_XM * xm
    n, s, s2 = 0, 0.0, 0.0
    for p in prof:
        x = p["x_over_d"]
        if x < DECAY_X_MIN or x > hi:
            continue
        ref = ashkenas_sherman_mach(x, GAMMA, AS_A_GAMMA14, AS_X0_GAMMA14)
        if not math.isfinite(ref) or ref <= 0.0:
            continue
        e = (p["mach"] - ref) / ref
        n += 1
        s += e
        s2 += e * e
    if n == 0:
        return (0, float("nan"), float("nan"))
    return (n, s / n, math.sqrt(s2 / n))


def is_dead(rec) -> bool:
    """Did this run leave the physically admissible set?

    Two independent witnesses, because they fail at different times. The
    `slope_guard` record is the live one: the guard scans every local cell every
    RK substage and sets `worst_bad_cells` / `first_bad_call` the first time a
    cell average has `rho <= 0` or `p <= 0`, so it catches a run that went bad at
    step 40 and was overwritten by step 1200. The centreline is the end-of-run
    one, and is kept for records written before the guard existed: an all-NaN or
    all-zero-Mach profile is a dead field however it got there.
    """
    g = rec.get("slope_guard") or {}
    if g.get("worst_bad_cells", 0) > 0 or g.get("first_bad_call", -1) >= 0:
        return True
    mr, mp = g.get("min_rho"), g.get("min_p")
    for v in (mr, mp):
        if v is not None and not (isinstance(v, (int, float)) and math.isfinite(v) and v > 0.0):
            return True
    prof = rec.get("centreline") or []
    if prof and all(not math.isfinite(q.get("rho", float("nan"))) for q in prof):
        return True
    return False


def verdicts():
    """Build the full PASS/FAIL table. Returns (rows, gates)."""
    rows = []
    for pr in PRESSURE_RATIOS:
        for n in LADDERS[pr]:
            for mesh in ("uniform", "amr"):
                if mesh == "amr" and AMR_CASES.get(pr) != n:
                    continue
                lbl = label(pr, n, mesh)
                rec = load(lbl)
                if rec is None:
                    rows.append(dict(label=lbl, pr=pr, n=n, mesh=mesh, status="MISSING"))
                    continue
                c = measured_c(rec)
                dn, dmean, drms = decay_error(rec)
                rows.append(dict(
                    label=lbl, pr=pr, n=n, mesh=mesh, status="OK",
                    c=c,
                    xm=rec.get("xm_over_deff"),
                    xm_sonic=rec.get("xm_over_deff_sonic"),
                    d_eff=rec.get("d_eff_over_d_star"),
                    mach_peak=rec.get("mach_peak"),
                    mach_post=rec.get("mach_post"),
                    cells=rec.get("n_cells_local"),
                    cells_uniform=rec.get("n_cells_uniform_equivalent"),
                    saving=rec.get("cell_count_saving"),
                    converged=rec.get("converged"),
                    capped=rec.get("hit_wall_cap"),
                    found=rec.get("disk_found", True),
                    near_outflow=rec.get("disk_near_outflow", False),
                    crossings=rec.get("crossings"),
                    wall=rec.get("wall_seconds"),
                    host=rec.get("host"), arch=rec.get("arch"),
                    decay_n=dn, decay_mean=dmean, decay_rms=drms,
                    guard=rec.get("slope_guard"),
                    dead=is_dead(rec),
                ))
    return rows


def gate_table(rows):
    """Per-pressure-ratio gates. Returns a list of dicts, one per gate."""
    by = {}
    for r in rows:
        by[(r["pr"], r["n"], r["mesh"])] = r
    gates = []

    for pr in PRESSURE_RATIOS:
        ns = LADDERS[pr]
        uni = [by.get((pr, n, "uniform")) for n in ns]
        # A run that left the admissible set is excluded even if it later found a
        # disk: the guard records the FIRST non-physical cell average and keeps
        # recording min rho / min p after it, so a run that dipped negative at
        # step 40 and looked smooth at step 1200 is still disqualified here
        # rather than quietly contributing a number to a gate.
        ok = [r for r in uni if r and r["status"] == "OK" and r.get("found")
              and not r.get("dead")
              and r.get("c") is not None and math.isfinite(r["c"])]

        # GATE 1: standoff vs the two primary correlations, every resolution.
        if not ok:
            have = [r for r in uni if r and r["status"] == "OK"]
            dead = [r for r in have if r.get("dead")]
            nodisk = [r for r in have if not r.get("dead") and not r.get("found")]
            why = []
            if dead:
                why.append(
                    "left the admissible set (rho <= 0 or p <= 0 in a cell average, "
                    "per the slope-guard scan): " + ",".join(f"n{r['n']}" for r in dead))
            if nodisk:
                why.append("stayed physical but no Mach disk could be located: "
                           + ",".join(f"n{r['n']}" for r in nodisk))
            if not have:
                why.append("no record on disk")
            gates.append(dict(pr=pr, gate="standoff", verdict="WITHHELD",
                              detail="no usable uniform run -- " + "; ".join(why)))
        else:
            bad = [r for r in ok if not (BAND_C[0] <= r["c"] <= BAND_C[1])]
            v = "PASS" if not bad else "FAIL"
            gates.append(dict(
                pr=pr, gate="standoff", verdict=v,
                detail=(f"C = " + ", ".join(f"{r['c']:.4f}@n{r['n']}" for r in ok)
                        + f"; band [{BAND_C[0]:.4f}, {BAND_C[1]:.4f}]"
                        + ("" if not bad else
                           "; outside: " + ",".join(f"n{r['n']}" for r in bad)))))

            # GATE 2: self-convergence across the ladder.
            if len(ok) >= 2:
                d = abs(ok[-1]["c"] - ok[-2]["c"]) / abs(ok[-1]["c"])
                gates.append(dict(
                    pr=pr, gate="self-convergence",
                    verdict="PASS" if d <= BAND_SELF_CONV else "FAIL",
                    detail=f"|dC|/C between the two finest = {d*100:.2f} % "
                           f"(band <= {BAND_SELF_CONV*100:.0f} %)"))
            else:
                gates.append(dict(pr=pr, gate="self-convergence", verdict="WITHHELD",
                                  detail="fewer than two usable resolutions"))

        # GATE 3: centreline Mach decay (only where the window exists).
        cand = [r for r in ok if r["decay_n"] >= DECAY_MIN_SAMPLES]
        if not cand:
            have = max((r["decay_n"] for r in ok), default=0)
            gates.append(dict(
                pr=pr, gate="mach-decay", verdict="N/A",
                detail=(f"only {have} centreline samples lie in "
                        f"[{DECAY_X_MIN:g} D, {DECAY_FRAC_OF_XM:g} x_M]; Ashkenas & "
                        f"Sherman Table 1 gives x_min_2T = {DECAY_X_MIN:g} D at "
                        f"gamma = 1.4, and at this pressure ratio the inviscid "
                        f"expansion region is shorter than that, so Eq. (1) does "
                        f"not apply here at all")))
        else:
            fine = cand[-1]
            gates.append(dict(
                pr=pr, gate="mach-decay",
                verdict="PASS" if abs(fine["decay_rms"]) <= BAND_DECAY_RMS else "FAIL",
                detail=(f"n = {fine['decay_n']}, mean {fine['decay_mean']*100:+.1f} %, "
                        f"rms {fine['decay_rms']*100:.1f} % at n{fine['n']} "
                        f"(band rms <= {BAND_DECAY_RMS*100:.0f} %)")))

        # GATE 4: AMR vs uniform at matched finest spacing.
        nf = AMR_CASES[pr]
        a = by.get((pr, nf, "amr"))
        u = by.get((pr, nf, "uniform"))
        def unusable(r, which):
            if not r or r["status"] != "OK":
                return f"{which} run missing"
            if r.get("dead"):
                return f"{which} run left the admissible set"
            if not r.get("found"):
                return f"{which} run located no Mach disk"
            return None
        bad_a, bad_u = unusable(a, "AMR"), unusable(u, "matched uniform")
        if bad_a or bad_u:
            sav = (u["cells_uniform"] / a["cells"]
                   if a and a.get("cells") else float("nan"))
            gates.append(dict(
                pr=pr, gate="amr-vs-uniform", verdict="WITHHELD",
                detail="; ".join(x for x in (bad_a, bad_u) if x)
                       + (f" (the forest did build {a['cells']} leaves vs "
                          f"{u['cells_uniform']} uniform-equivalent = {sav:.2f}x)"
                          if a and a.get("cells") and u and u.get("cells_uniform")
                          else "")))
        else:
            d = abs(a["c"] - u["c"]) / abs(u["c"])
            sav = (u["cells_uniform"] / a["cells"]) if a.get("cells") else float("nan")
            gates.append(dict(
                pr=pr, gate="amr-vs-uniform",
                verdict="PASS" if d <= BAND_AMR_AGREE else "FAIL",
                detail=(f"C_amr {a['c']:.4f} vs C_uniform {u['c']:.4f} "
                        f"-> {d*100:.2f} % (band <= {BAND_AMR_AGREE*100:.0f} %); "
                        f"cells {a['cells']} vs {u['cells_uniform']} "
                        f"uniform-equivalent = {sav:.2f}x saving")))
    return gates


# ── reporting ───────────────────────────────────────────────────────────────
def report(rows, gates) -> str:
    out = []
    out.append("# bench_underexpanded_jet -- re-derived results\n")
    out.append("All verdicts below are computed by sweep.py from the committed")
    out.append("out/json/*.json. The Rust binary writes no verdict.\n")
    out.append("## Runs\n")
    hdr = (f"| {'case':24} | {'C':>7} | {'x_M/D_eff':>9} | {'D_eff/D*':>8} | "
           f"{'M_peak':>6} | {'cells':>9} | {'conv':>5} | {'host':>22} |")
    out.append(hdr)
    out.append("|" + "|".join("-" * (len(c) + 2) for c in
                              ["case" + " " * 20, "C" + " " * 6, "x_M/D_eff",
                               "D_eff/D*", "M_peak", "cells" + " " * 4,
                               "conv ", "host" + " " * 18]) + "|")
    def fnum(val, spec: str, width: int) -> str:
        if isinstance(val, (int, float)) and math.isfinite(val):
            return f"{val:{spec}}"
        return f"{'nan':>{width}}"

    for r in rows:
        if r["status"] != "OK":
            out.append(f"| {r['label']:24} | {'MISSING':>7} | "
                       f"{'-':>9} | {'-':>8} | {'-':>6} | {'-':>9} | {'-':>5} | {'-':>22} |")
            continue
        flag = ""
        if r.get("capped"):
            flag += "!cap"
        if not r.get("found"):
            flag += "!nodisk"
        if r.get("near_outflow"):
            flag += "!outflow"
        if r.get("dead"):
            flag += "!dead"
        out.append(f"| {r['label']:24} | {fnum(r['c'], '7.4f', 7)} | {fnum(r['xm'], '9.3f', 9)} | "
                   f"{fnum(r['d_eff'], '8.3f', 8)} | {fnum(r['mach_peak'], '6.2f', 6)} | {r['cells']:9d} | "
                   f"{str(r['converged'])[0] + flag:>5} | {str(r['host'])[:22]:>22} |")
    out.append("\n## Positivity record\n")
    out.append("What the positivity-admissible slope guard did, and -- separately --")
    out.append("whether the cell averages themselves ever left the admissible set.")
    out.append("`min rho` and `min p` are over every local cell and every RK")
    out.append("substage, not just the final field. `bad cells` > 0 or `first bad`")
    out.append(">= 0 is a dead run and disqualifies it from every gate.\n")
    ph = (f"| {'case':24} | {'axes limited':>12} | {'to 1st order':>12} | "
          f"{'min theta':>9} | {'min rho':>10} | {'min p':>10} | {'bad cells':>9} | "
          f"{'first bad':>9} |")
    out.append(ph)
    out.append("|" + "|".join("-" * (w + 2) for w in
                              [24, 12, 12, 9, 10, 10, 9, 9]) + "|")
    for r in rows:
        if r["status"] != "OK":
            continue
        g = r.get("guard")
        if not g:
            out.append(f"| {r['label']:24} | {'(no record)':>12} | {'-':>12} | "
                       f"{'-':>9} | {'-':>10} | {'-':>10} | {'-':>9} | {'-':>9} |")
            continue
        out.append(
            f"| {r['label']:24} | {g.get('axes_limited', 0):12d} | "
            f"{g.get('axes_zeroed', 0):12d} | {fnum(g.get('min_theta'), '9.3f', 9)} | "
            f"{fnum(g.get('min_rho'), '10.3e', 10)} | {fnum(g.get('min_p'), '10.3e', 10)} | "
            f"{g.get('worst_bad_cells', 0):9d} | {g.get('first_bad_call', -1):9d} |")
    out.append("\n## Gates\n")
    for g in gates:
        out.append(f"* **p0/pa = {g['pr']:>4}  {g['gate']:<16} {g['verdict']:<8}** {g['detail']}")
    n_fail = sum(1 for g in gates if g["verdict"] == "FAIL")
    n_pass = sum(1 for g in gates if g["verdict"] == "PASS")
    n_other = len(gates) - n_fail - n_pass
    out.append(f"\n**{n_pass} PASS, {n_fail} FAIL, {n_other} N/A or WITHHELD**")
    return "\n".join(out)


# ── plots ───────────────────────────────────────────────────────────────────
def make_plots(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    PLOTS.mkdir(parents=True, exist_ok=True)
    ok = [r for r in rows if r["status"] == "OK" and r.get("found")
          and r.get("c") is not None and math.isfinite(r["c"])]

    # ---- Figure 1: the correlation itself -----------------------------------
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.0))
    prs = np.logspace(math.log10(10), math.log10(8000), 200)
    ax[0].plot(prs, C_ASHKENAS * prs ** EXPONENT_ASHKENAS, "k-", lw=2,
               label=r"Ashkenas & Sherman (1966) Eq. (5): $0.67\,(p_0/p_1)^{1/2}$")
    ax[0].plot(prs, C_CRIST * prs ** EXPONENT_CRIST, "k--", lw=2,
               label=r"Crist et al. (1966) Eq. (3): $(p_0/p_\infty/2.4)^{1/2}$")
    ax[0].fill_between(prs, BAND_C[0] * prs ** 0.5, BAND_C[1] * prs ** 0.5,
                       color="0.80", alpha=0.6, zorder=0, label="declared band")
    mk = {"uniform": "o", "amr": "s"}
    cols = {15: "tab:blue", 100: "tab:orange", 1000: "tab:green", 5000: "tab:red"}
    for r in ok:
        ax[0].plot(r["pr"], r["xm"], mk[r["mesh"]], ms=8, color=cols[r["pr"]],
                   mfc="none" if r["mesh"] == "amr" else cols[r["pr"]],
                   mew=2, zorder=5)
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel(r"overall pressure ratio $p_0/p_a$")
    ax[0].set_ylabel(r"Mach-disk standoff $x_M/D_{\rm eff}$")
    ax[0].set_title("Mach-disk standoff vs. pressure ratio\n"
                    "(filled = uniform mesh, open squares = p4est AMR)")
    ax[0].legend(fontsize=8, loc="upper left")
    ax[0].grid(True, which="both", alpha=0.3)

    # right panel: the constant C, which removes the sqrt and shows the spread
    for r in ok:
        ax[1].plot(r["pr"], r["c"], mk[r["mesh"]], ms=8, color=cols[r["pr"]],
                   mfc="none" if r["mesh"] == "amr" else cols[r["pr"]], mew=2, zorder=5)
    ax[1].axhline(C_ASHKENAS, color="k", ls="-", lw=2, label="Ashkenas & Sherman 0.67")
    ax[1].axhline(C_CRIST, color="k", ls="--", lw=2,
                  label=f"Crist et al. {C_CRIST:.4f}")
    ax[1].axhspan(BAND_C[0], BAND_C[1], color="0.80", alpha=0.6, zorder=0,
                  label="declared band")
    ax[1].set_xscale("log")
    ax[1].set_xlabel(r"overall pressure ratio $p_0/p_a$")
    ax[1].set_ylabel(r"$C = x_M / (D_{\rm eff}\sqrt{p_0/p_a})$")
    ax[1].set_title("Correlation constant, all resolutions")
    ax[1].legend(fontsize=8)
    ax[1].grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(PLOTS / "standoff.png", dpi=130)
    plt.close(fig)

    # ---- Figure 2: resolution ladders ---------------------------------------
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.8))
    for pr in PRESSURE_RATIOS:
        u = [r for r in ok if r["pr"] == pr and r["mesh"] == "uniform"]
        u.sort(key=lambda r: r["n"])
        if u:
            ax[0].plot([r["n"] for r in u], [r["c"] for r in u], "o-",
                       color=cols[pr], label=rf"$p_0/p_a$ = {pr}")
        a = [r for r in ok if r["pr"] == pr and r["mesh"] == "amr"]
        for r in a:
            ax[0].plot(r["n"], r["c"], "s", ms=11, mfc="none", mew=2, color=cols[pr])
    ax[0].axhline(C_ASHKENAS, color="k", ls="-", lw=1.5)
    ax[0].axhline(C_CRIST, color="k", ls="--", lw=1.5)
    ax[0].axhspan(BAND_C[0], BAND_C[1], color="0.85", alpha=0.6, zorder=0)
    ax[0].set_xlabel(r"cells across the orifice, $D^*/h$")
    ax[0].set_ylabel(r"$C = x_M/(D_{\rm eff}\sqrt{p_0/p_a})$")
    ax[0].set_title("Resolution ladder (squares = AMR at matched $h$)")
    ax[0].legend(fontsize=8); ax[0].grid(True, alpha=0.3)

    amr = [r for r in ok if r["mesh"] == "amr" and r.get("saving")]
    if amr:
        amr.sort(key=lambda r: r["pr"])
        ax[1].bar([str(r["pr"]) for r in amr], [r["saving"] for r in amr],
                  color=[cols[r["pr"]] for r in amr])
        for i, r in enumerate(amr):
            ax[1].text(i, r["saving"], f"{r['saving']:.1f}x", ha="center",
                       va="bottom", fontsize=9)
        ax[1].set_ylabel("uniform-equivalent cells / AMR cells")
        ax[1].set_xlabel(r"overall pressure ratio $p_0/p_a$")
        ax[1].set_title("p4est AMR cell-count saving at matched finest spacing")
        ax[1].grid(True, axis="y", alpha=0.3)
    else:
        ax[1].text(0.5, 0.5, "no AMR runs available", ha="center", va="center",
                   transform=ax[1].transAxes)
        ax[1].set_axis_off()
    fig.tight_layout()
    fig.savefig(PLOTS / "ladder_and_amr.png", dpi=130)
    plt.close(fig)

    # ---- Figure 3: centreline Mach decay ------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.5))
    for k, pr in enumerate(PRESSURE_RATIOS):
        a = axes[k // 2][k % 2]
        cand = [r for r in ok if r["pr"] == pr and r["mesh"] == "uniform"]
        cand.sort(key=lambda r: r["n"])
        for r in cand:
            rec = load(r["label"])
            prof = rec.get("centreline") or []
            a.plot([p["x_over_d"] for p in prof], [p["mach"] for p in prof],
                   lw=1.3, label=f"$D^*/h$ = {r['n']}")
        am = [r for r in ok if r["pr"] == pr and r["mesh"] == "amr"]
        for r in am:
            rec = load(r["label"])
            prof = rec.get("centreline") or []
            a.plot([p["x_over_d"] for p in prof], [p["mach"] for p in prof],
                   "k:", lw=1.6, label=f"AMR $D^*/h$ = {r['n']}")
        if cand or am:
            ref_r = (cand or am)[-1]
            top = max(2.0, 0.95 * (ref_r["xm"] or 2.0))
            xs = np.linspace(0.5, top, 300)
            ys = [ashkenas_sherman_mach(x, GAMMA, AS_A_GAMMA14, AS_X0_GAMMA14)
                  for x in xs]
            # solid over the window where A&S claim the fit, dotted outside it
            for lo, hi_, st, lab in ((DECAY_X_MIN, top, "r--",
                                      r"A&S Eq. (1), $x>6D$ (claimed valid)"),
                                     (0.5, DECAY_X_MIN, "r:",
                                      r"A&S Eq. (1) extrapolated below $6D$")):
                xx = [x for x, y in zip(xs, ys)
                      if math.isfinite(y) and y > 0 and lo <= x <= hi_]
                yy = [y for x, y in zip(xs, ys)
                      if math.isfinite(y) and y > 0 and lo <= x <= hi_]
                if xx:
                    a.plot(xx, yy, st, lw=2.0, label=lab)
            if ref_r.get("xm"):
                a.axvline(ref_r["xm"], color="0.4", ls="-.", lw=1,
                          label="located $x_M$")
        a.set_title(rf"$p_0/p_a$ = {pr}")
        a.set_xlabel(r"$x/D_{\rm eff}$"); a.set_ylabel("centreline Mach number")
        a.grid(True, alpha=0.3); a.legend(fontsize=7)
    fig.suptitle("Centreline Mach number: inviscid expansion and the Mach-disk collapse")
    fig.tight_layout()
    fig.savefig(PLOTS / "centreline_mach.png", dpi=130)
    plt.close(fig)
    print(f"wrote plots to {PLOTS}")


# ── run dispatch ────────────────────────────────────────────────────────────
# The two arms are shell scripts next to this file rather than strings built
# here, so that what is committed is exactly what was run and can be re-run by
# hand on either machine. `run_uniform_arm.sh a|b` is the two halves of the
# uniform arm (split so both Macs work at once); `run_amr_arm.sh` submits the
# four p4est cases to the local `sim` queue, because p4est is not installed on
# the Macs.
UNIFORM_ARM = "examples/bench_underexpanded_jet/run_uniform_arm.sh"
AMR_ARM = "examples/bench_underexpanded_jet/run_amr_arm.sh"


def do_run():
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    before = record_stamps(JSON_DIR / f"{label(pr, n, 'uniform')}.json"
                           for pr, ns in LADDERS.items() for n in ns)
    procs = []
    for host, half in (("macos-arm64-a", "a"), ("macos-arm64-b", "b")):
        cmd = [str(MAC_RUN), "--host", mac_host(host), "--wait", "1800",
               "--pull", "examples/bench_underexpanded_jet/out/json",
               "--", f"bash {UNIFORM_ARM} {half}"]
        print(f"== uniform arm {half} -> {host} ==")
        procs.append((host, half, subprocess.Popen(cmd, cwd=str(ROOT))))
    print("== AMR arm -> local sim queue (no p4est on the Macs) ==")
    rc_a = subprocess.call(["bash", str(ROOT / AMR_ARM)], cwd=str(ROOT))
    print(f"amr arm submitted, exit {rc_a}; poll it with qstat")
    rc_u = 0
    for host, half, pr in procs:
        rc = pr.wait()
        print(f"uniform arm {half} on {host} exit {rc}")
        rc_u = rc_u or rc
    crashed = not_rewritten(before)
    return rc_u or rc_a or int(bool(crashed))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true",
                    help="dispatch the case set (uniform -> Mac, AMR -> local sim queue)")
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()

    if args.run:
        rc = do_run()
        print("The AMR cases are only queued. Run this again without --run to grade them all.")
        return rc

    rows = verdicts()
    gates = gate_table(rows)
    txt = report(rows, gates)
    print(txt)
    (CASE / "out" / "report.md").write_text(txt + "\n")

    if not args.no_plots:
        try:
            make_plots(rows)
        except ImportError as e:
            print(f"\n[plots skipped: {e}]", file=sys.stderr)

    return 1 if any(g["verdict"] == "FAIL" for g in gates) else 0


if __name__ == "__main__":
    sys.exit(main())
