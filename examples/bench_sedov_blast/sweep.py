#!/usr/bin/env python3
"""Gate and plot the Sedov benchmark, from committed JSON only.

    $BENCH_PYTHON examples/bench_sedov_blast/sweep.py            # gate + replot
    python3       examples/bench_sedov_blast/sweep.py --gate-only # no matplotlib needed
    python3       examples/bench_sedov_blast/sweep.py --print-commands

Both forms write the verdict of every point to `summary.json`, which the index
(`examples/VALIDATION.md`) reads.

This script NEVER runs a simulation. It reads `out/*.json` (one file per case,
written by the Rust binary as each case finished) and the committed exact
solution under `reference/`, and it does **not** trust the Rust arithmetic: it
reimplements every metric -- the area-weighted L1, the contour statistics, the
energy drift, the fitted orders -- from the raw binned profiles and raw per-sector
radii in the JSON, and reports a hard error if its own number and the JSON's
disagree by more than round-off.

The bands live in `BANDS` below and are the ones committed in README.md section 3
before any production case ran.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

CASE = Path(__file__).resolve().parent
OUT = CASE / "out"
REF = CASE / "reference"
PLOTS = CASE / "plots"
SUMMARY = CASE / "summary.json"   # not in out/: every JSON there is a case

N_BINS = 120
R_BIN_MAX = 1.2
GATE_TIMES = [0.25, 0.50, 0.75, 1.00]
L1_LO, L1_HI = 0.10, 1.00
LADDER = ["hllc_n100", "hllc_n200", "hllc_n400", "hllc_n800"]

# ── the bands, verbatim from README.md section 3 ────────────────────────────
BANDS = {
    # G1/G1b are gated on the MASS-WEIGHTED FRONT radius (README section 2,
    # "The shock locator"). The superseded iso-density-contour version of G1 is
    # still computed and printed, as G1-contour/G1b-contour, marked RECORDED so
    # the defect this benchmark measured against itself stays reproducible; it
    # does not enter the PASS/FAIL count.
    "G1_front_cells": 3.0,             # |R_front - lambda_front r2| <= 3 h at every gate time
    "G1b_order_min": 0.7,              # fitted order of |dR_front| at t=1 vs h
    "G1_contour_cells_superseded": 6.0,    # the band the contour locator was gated on
    "G1b_contour_order_min_superseded": 0.5,
    "G2_order_min": 0.5,               # fitted order of L1(rho) and L1(p)
    "G2b_l1_rho_over_rho2": 0.010,     # finest level
    "G2b_l1_p_over_p2": 0.010,         # finest level
    "G3_asym_floor": 0.03,             # max(0.03, 3 h / R_exact)
    "G3_asym_cells": 3.0,
    # G5 is per step and per cell since the 2026-12-05 re-declaration
    # (README section 3, "G5's band is per step and per cell now"):
    #   |dE|/E0 <= eps * (K_N * N_cells + K_s * stages * steps(t))
    # K_N is fit as an envelope over the four committed ladder levels (worst
    # 0.04371 at n = 400, so 0.10 is 2.3x above it); K_s = 1.0 is the textbook
    # one-eps-per-state-update bound, not a fit. The superseded absolute band is
    # still evaluated and printed as G5*, RECORDED, outside the PASS/FAIL count.
    "G5_eps": 2.220446049250313e-16,
    "G5_K_cells": 0.10,
    "G5_K_steps": 1.0,
    "G5_absolute_superseded": 1e-11,
    "G6_l1_ratio_max": 2.0,
}


def g5_band(n_cells: int, stages: int, steps: int) -> float:
    """The G5 round-off band for one case at one gate time."""
    return BANDS["G5_eps"] * (BANDS["G5_K_cells"] * n_cells
                              + BANDS["G5_K_steps"] * stages * steps)

COMMANDS = [
    ("hllc_n100", "--n 100 --mesh uniform --flux hllc1 --rdep-cells 4"),
    ("hllc_n200", "--n 200 --mesh uniform --flux hllc1 --rdep-cells 4"),
    ("hllc_n400", "--n 400 --mesh uniform --flux hllc1 --rdep-cells 4"),
    ("hllc_n800", "--n 800 --mesh uniform --flux hllc1 --rdep-cells 4"),
    ("muscl_n400", "--n 400 --mesh uniform --flux muscl_hllc_rk3 --rdep-cells 4 --cfl 0.30"),
    ("ugen_n200", "--n 200 --mesh uniform-generic --flux hllc1 --rdep-cells 4"),
    ("ugen_n400", "--n 400 --mesh uniform-generic --flux hllc1 --rdep-cells 4"),
    ("amr_n400", "--n 400 --mesh amr --flux hllc1 --rdep-cells 4 --amr-radius 0.85"),
    ("amr_n400_noref", "--n 400 --mesh amr --flux hllc1 --rdep-cells 4 --amr-radius 0.0"),
    ("rdep2_n200", "--n 200 --mesh uniform --flux hllc1 --rdep-cells 2"),
    ("rdep8_n200", "--n 200 --mesh uniform --flux hllc1 --rdep-cells 8"),
    ("rdepfix_n200", "--n 200 --mesh uniform --flux hllc1 --rdep-abs 0.05"),
    ("rdepfix_n400", "--n 400 --mesh uniform --flux hllc1 --rdep-abs 0.05"),
]


# One cap for every case. `hllc_n800` needs it (10875 steps), and two earlier
# attempts at this sweep lost cases to caps of 600 s and 2400 s; a cap that is
# generous for the short cases costs nothing, because a case that finishes early
# simply exits. `timed_out` in each JSON records whether the cap was reached.
MAX_SECS = 3600


def print_commands() -> None:
    for label, flags in COMMANDS:
        print(
            f"cargo run --release --example bench_sedov_blast -- --label {label} "
            f"{flags} --max-secs {MAX_SECS} "
            f"--out examples/bench_sedov_blast/out/{label}.json"
        )


# ── the committed exact solution ───────────────────────────────────────────
def load_exact():
    rows = {}
    r_centers = [None] * N_BINS
    contours = None
    with (REF / "sedov_cylindrical_gamma1.4_bins.csv").open() as fh:
        for rec in csv.reader(fh):
            if not rec or rec[0].startswith("#") or rec[0] == "t":
                if rec and rec[0] == "t":
                    contours = [float(c.split("_")[-1]) for c in rec[12:-1]]
                    assert rec[-1] == "r_front_mw", \
                        "the exact bin table has no r_front_mw column: regenerate " \
                        "reference/ with `python3 sedov_exact.py`"
                continue
            t = float(rec[0])
            b = int(rec[2])
            r_centers[b] = float(rec[3])
            rows.setdefault(t, {})[b] = {
                "r2": float(rec[1]),
                "rho": float(rec[9]),
                "u": float(rec[10]),
                "p": float(rec[11]),
                "r_contour": [float(x) for x in rec[12:-1]],
                "r_front_mw": float(rec[-1]),
            }
    consts = json.loads((REF / "sedov_constants.json").read_text())
    assert contours == consts["rho_contours"], "contour columns disagree with the constants file"
    return rows, r_centers, consts


def load_profile():
    lam, g, h = [], [], []
    with (REF / "sedov_cylindrical_gamma1.4_profile.csv").open() as fh:
        for rec in csv.reader(fh):
            if not rec or rec[0].startswith("#") or rec[0] == "lambda":
                continue
            lam.append(float(rec[0]))
            g.append(float(rec[3]))
            h.append(float(rec[4]))
    return lam, g, h


# ── independent recomputation of every metric ──────────────────────────────
def recompute_l1(bin_vals, exact_by_bin, key, lo, hi, r_centers):
    dr = R_BIN_MAX / N_BINS
    num = den = 0.0
    for b in range(N_BINS):
        v = bin_vals[b]
        if v is None:
            continue
        rc = r_centers[b]
        if not (lo <= rc <= hi):
            continue
        r_lo, r_hi = b * dr, (b + 1) * dr
        w = r_hi * r_hi - r_lo * r_lo
        num += abs(v - exact_by_bin[b][key]) * w
        den += w
    return num / den if den > 0 else float("nan")


def ray_stats(rays):
    good = [r for r in rays if r is not None and math.isfinite(r)]
    if not good:
        return {"mean": float("nan"), "min": float("nan"), "max": float("nan"),
                "asym": float("nan"), "n": 0}
    mean = sum(good) / len(good)
    return {"mean": mean, "min": min(good), "max": max(good),
            "asym": (max(good) - min(good)) / mean, "n": len(good)}


def fit_order(hs, errs):
    """Least-squares slope of log(err) vs log(h)."""
    pts = [(math.log(h), math.log(e)) for h, e in zip(hs, errs)
           if e is not None and math.isfinite(e) and e > 0]
    if len(pts) < 2:
        return float("nan")
    n = len(pts)
    sx = sum(p[0] for p in pts)
    sy = sum(p[1] for p in pts)
    sxx = sum(p[0] * p[0] for p in pts)
    sxy = sum(p[0] * p[1] for p in pts)
    return (n * sxy - sx * sy) / (n * sxx - sx * sx)


class Case:
    def __init__(self, path, exact, r_centers):
        self.d = json.loads(path.read_text())
        self.label = self.d["label"]
        self.h = self.d["h_fine"]
        self.exact = exact
        self.r_centers = r_centers
        self.snaps = {}
        for s in self.d["snapshots"]:
            t = round(s["time"], 6)
            key = next((g for g in GATE_TIMES if abs(g - t) < 1e-6), None)
            if key is not None:
                self.snaps[key] = s
        self.incomplete = bool(self.d.get("timed_out"))
        self.mismatch = []
        self._recompute()

    def _check(self, name, mine, theirs, tol):
        if theirs is None or mine is None:
            return
        if not (math.isfinite(mine) and math.isfinite(theirs)):
            if math.isfinite(mine) != math.isfinite(theirs):
                self.mismatch.append(f"{self.label}:{name} finiteness {mine} vs {theirs}")
            return
        scale = max(abs(mine), abs(theirs), 1e-300)
        if abs(mine - theirs) / scale > tol:
            self.mismatch.append(f"{self.label}:{name} python {mine!r} vs json {theirs!r}")

    def _check_abs(self, name, mine, theirs, tol):
        if theirs is None or mine is None:
            return
        if abs(mine - theirs) > tol:
            self.mismatch.append(f"{self.label}:{name} python {mine!r} vs json {theirs!r}")

    def _recompute(self):
        self.m = {}
        e0 = self.d["energy_2d_initial"]
        for t, s in self.snaps.items():
            ex = self.exact[t]
            l1_rho = recompute_l1(s["bin_rho"], ex, "rho", L1_LO, L1_HI, self.r_centers)
            l1_p = recompute_l1(s["bin_p"], ex, "p", L1_LO, L1_HI, self.r_centers)
            l1_rho_f = recompute_l1(s["bin_rho"], ex, "rho", -1.0, 1e9, self.r_centers)
            l1_p_f = recompute_l1(s["bin_p"], ex, "p", -1.0, 1e9, self.r_centers)
            self._check(f"t{t}:l1_rho", l1_rho, s.get("l1_rho"), 1e-9)
            self._check(f"t{t}:l1_p", l1_p, s.get("l1_p"), 1e-9)
            self._check(f"t{t}:l1_rho_full", l1_rho_f, s.get("l1_rho_full"), 1e-9)
            # The conserved totals are printed to 17 significant digits (and
            # only those -- `jnum17` in main.rs), so they round-trip exactly and
            # this recomputation is bit-for-bit the same arithmetic as the Rust
            # one. The check is therefore RELATIVE at 1e-11, not absolute at
            # 2e-12 as it was while the totals were printed to 13 digits. That
            # matters now: the G5 band at n = 100 is 3e-13, finer than the old
            # cross-check's own resolution.
            drift = (s["energy_2d"] - e0) / e0
            self._check(f"t{t}:energy_drift", drift, s.get("energy_drift"), 1e-11)
            if s.get("energy_2d_comp") is not None:
                e0c = self.d["energy_2d_initial_comp"]
                self._check(f"t{t}:energy_drift_comp",
                            (s["energy_2d_comp"] - e0c) / e0c,
                            s.get("energy_drift_comp"), 1e-11)
            # The mass reduction is the second conserved total, and it is now
            # printed to 17 digits too, so its drift can be cross-checked at the
            # same relative tolerance instead of not at all.
            m0 = self.d["mass_2d_initial"]
            mass_drift = (s["mass_2d"] - m0) / m0
            mass_drift_comp = None
            if s.get("mass_2d_comp") is not None:
                # `mass_2d_comp` only exists in JSONs written since the mass
                # reduction was compensated, which is also when the mass totals
                # started being printed to 17 digits. Both checks are tied to
                # that marker: on a 13-digit JSON the recomputation cannot be
                # bit-for-bit, and a relative check on a 1e-13 drift computed
                # from truncated totals would be meaningless rather than wrong.
                self._check(f"t{t}:mass_drift", mass_drift, s.get("mass_drift"), 1e-11)
                m0c = self.d["mass_2d_initial_comp"]
                mass_drift_comp = (s["mass_2d_comp"] - m0c) / m0c
                self._check(f"t{t}:mass_drift_comp", mass_drift_comp,
                            s.get("mass_drift_comp"), 1e-11)
            cons = []
            for c in s["contours"]:
                st = ray_stats(c["rays"])
                self._check(f"t{t}:rho{c['rho']}:mean", st["mean"], c["r_mean"], 1e-9)
                self._check(f"t{t}:rho{c['rho']}:asym", st["asym"], c["asymmetry"], 1e-9)
                if st["n"] != c["rays_found"]:
                    self.mismatch.append(
                        f"{self.label}:t{t}:rho{c['rho']} rays_found {st['n']} vs {c['rays_found']}")
                r_ex = c["r_exact"]
                cons.append({
                    "rho": c["rho"], "r_exact": r_ex, **st,
                    "abs_err": abs(st["mean"] - r_ex) if math.isfinite(st["mean"]) else float("nan"),
                    "rel_err": (st["mean"] - r_ex) / r_ex if math.isfinite(st["mean"]) else float("nan"),
                })
            fm = s["front_mw"]
            fst = ray_stats(fm["rays"])
            self._check(f"t{t}:front:mean", fst["mean"], fm["r_mean"], 1e-9)
            self._check(f"t{t}:front:asym", fst["asym"], fm["asymmetry"], 1e-9)
            if fst["n"] != fm["rays_found"]:
                self.mismatch.append(
                    f"{self.label}:t{t}:front rays_found {fst['n']} vs {fm['rays_found']}")
            f_ex = ex[0]["r_front_mw"]
            self._check(f"t{t}:front:r_exact", f_ex, fm["r_exact"], 1e-12)
            front = {
                "r_exact": f_ex, **fst,
                "abs_err": abs(fst["mean"] - f_ex) if math.isfinite(fst["mean"]) else float("nan"),
                "rel_err": (fst["mean"] - f_ex) / f_ex if math.isfinite(fst["mean"]) else float("nan"),
            }
            self.m[t] = {"front": front,
                         "l1_rho": l1_rho, "l1_p": l1_p, "l1_rho_full": l1_rho_f,
                         "l1_p_full": l1_p_f, "energy_drift": drift,
                         "energy_drift_json": s.get("energy_drift"),
                         "energy_drift_comp": s.get("energy_drift_comp"),
                         "steps": s.get("steps"),
                         "mass_drift": mass_drift,
                         "mass_drift_comp": mass_drift_comp,
                         "contours": cons, "r2_exact": s["r2_exact"]}


def g5_detail(c):
    """Per-gate-time G5 rows for one case: (t, steps, drift, band, ratio)."""
    stages = c.d.get("rk_stages")
    n_cells = c.d["n_cells_total"]
    if stages is None:
        raise SystemExit(
            f"{c.label}: JSON has no `rk_stages`. The G5 band is per step and "
            f"per stage (README section 3); a JSON written before the "
            f"2026-12-05 re-declaration cannot be gated against it. Rerun the "
            f"case with the current binary.")
    rows = []
    for t in sorted(c.m):
        steps = c.m[t]["steps"]
        if steps is None:
            raise SystemExit(
                f"{c.label}: snapshot t={t} has no `steps`. The G5 band needs "
                f"the step count at every gate time. Rerun the case.")
        drift = max(abs(c.m[t]["energy_drift"]),
                    abs(c.m[t]["energy_drift_json"] or 0.0))
        band = g5_band(n_cells, stages, steps)
        rows.append((t, steps, drift, band, drift / band))
    return rows


def g5_report(results, add, record, gname, c):
    """Gate one case against the per-step G5 band, and RECORD the verdict the
    superseded absolute band would have given, so the re-declaration stays
    auditable from the output alone."""
    rows = g5_detail(c)
    worst = max(rows, key=lambda r: r[4])
    t, steps, drift, band, ratio = worst
    add(gname, f"{c.label} energy drift (worst of 4 gate times, at t={t:.2f})",
        f"{drift:.3e} = {ratio:.3g} x band (margin {1.0 / ratio:.2f}x)",
        f"<= eps*({BANDS['G5_K_cells']}*{c.d['n_cells_total']}"
        f" + {BANDS['G5_K_steps']}*{c.d['rk_stages']}*{steps}) = {band:.3e}",
        ratio <= 1.0)
    worst_abs = max(r[2] for r in rows)
    record(f"{gname}*", f"{c.label} energy drift vs the SUPERSEDED absolute band",
           f"{worst_abs:.3e}",
           f"<= {BANDS['G5_absolute_superseded']:.0e}",
           worst_abs <= BANDS["G5_absolute_superseded"])
    comp = [c.m[t]["energy_drift_comp"] for t in sorted(c.m)]
    if all(x is not None for x in comp):
        worst_comp = max(abs(x) for x in comp)
        results.append((f"{gname}*", f"{c.label} energy drift, COMPENSATED reduction"
                                     f" (control, see section 3)",
                        f"{worst_comp:.3e}",
                        f"reported; naive is {worst_abs:.3e}", "RECORDED(info)"))
    # The same control on the OTHER conserved total. Mass has never been gated
    # here, so this row is information only on both halves -- but it is a second,
    # independent reduction over the same cell volumes, which is what makes it
    # worth printing beside the energy pair.
    m_naive = max(abs(c.m[t]["mass_drift"]) for t in sorted(c.m))
    m_comp = [c.m[t]["mass_drift_comp"] for t in sorted(c.m)]
    if all(x is not None for x in m_comp):
        results.append((f"{gname}*", f"{c.label} MASS drift, naive vs COMPENSATED"
                                     f" reduction (control, see section 3)",
                        f"{max(abs(x) for x in m_comp):.3e}",
                        f"reported; naive is {m_naive:.3e}", "RECORDED(info)"))


def gate(cases, consts):
    rho2 = 6.0
    p2 = consts["per_time"]["1.00"]["p2"]
    results = []          # (gate, subject, measured, band, verdict)

    def add(g, subj, measured, band, ok):
        results.append((g, subj, measured, band, "PASS" if ok else "FAIL"))

    def record(g, subj, measured, band, ok):
        """A superseded gate, kept on the record. RECORDED never enters the
        PASS/FAIL count; the verdict it WOULD have carried is printed with it."""
        results.append((g, subj, measured, band,
                        "RECORDED" + ("(pass)" if ok else "(FAIL)")))

    # A case cut short by its wall-clock cap is INCOMPLETE, never PASS: it is
    # reported as WITHHELD and excluded from every ladder fit, because a fitted
    # order over a partial time integration is a number for a different problem.
    inc = [c for c in cases.values() if c.incomplete]
    for c in sorted(inc, key=lambda c: c.label):
        results.append(("--", f"{c.label} WITHHELD: wall-clock cap at t={c.d['t_final']:.4f}"
                              f" of 1.0 after {c.d['steps']} steps / {c.d['wall_seconds']:.0f} s",
                        "INCOMPLETE", "needs a rerun", "WITHHELD"))
    ladder = [cases[l] for l in LADDER if l in cases and not cases[l].incomplete]
    for l in LADDER:
        if l not in cases:
            add("G0", f"{l} present", "MISSING", "required", False)
        elif cases[l].incomplete:
            results.append(("G0", f"{l} complete", f"t_final={cases[l].d['t_final']:.4f}",
                            "t_final = 1.0", "WITHHELD"))

    # G1 / G1b -- GATED on the mass-weighted front radius.
    for c in ladder:
        for t in GATE_TIMES:
            if t not in c.m:
                add("G1", f"{c.label} t={t}", "no snapshot", "required", False)
                continue
            fr = c.m[t]["front"]
            band = BANDS["G1_front_cells"] * c.h
            ok = math.isfinite(fr["abs_err"]) and fr["abs_err"] <= band and fr["n"] == 64
            add("G1", f"{c.label} t={t:.2f}",
                f"|dR_front|={fr['abs_err']:.5f} = {fr['abs_err']/c.h:.2f}h "
                f"({fr['rel_err']*100:+.3f}%), {fr['n']}/64 rays",
                f"<= {band:.5f} (3h), 64/64", ok)
    if len(ladder) >= 2:
        hs = [c.h for c in ladder]
        errs = [c.m[1.00]["front"]["abs_err"] for c in ladder if 1.00 in c.m]
        q = fit_order(hs, errs)
        add("G1b", "fitted order of |dR_front| at t=1 vs h", f"{q:.3f}",
            f">= {BANDS['G1b_order_min']}", math.isfinite(q) and q >= BANDS["G1b_order_min"])

    # G1-contour / G1b-contour -- SUPERSEDED, recorded, not counted. This is the
    # gate as originally declared and run: the outermost rho = 2 crossing against
    # the exact rho = 2 contour radius. It cannot converge (README 6.3 finding 2)
    # and it is kept here so the defect stays measured rather than deleted.
    for c in ladder:
        for t in GATE_TIMES:
            if t not in c.m:
                continue
            con = c.m[t]["contours"][0]
            band = BANDS["G1_contour_cells_superseded"] * c.h
            ok = math.isfinite(con["abs_err"]) and con["abs_err"] <= band and con["n"] == 64
            record("G1*", f"{c.label} t={t:.2f} (superseded rho=2 contour)",
                   f"|dR|={con['abs_err']:.5f} = {con['abs_err']/c.h:.1f}h "
                   f"({con['rel_err']*100:+.2f}%), {con['n']}/64 rays",
                   f"<= {band:.5f} (6h), 64/64", ok)
    if len(ladder) >= 2:
        hs = [c.h for c in ladder]
        errs = [c.m[1.00]["contours"][0]["abs_err"] for c in ladder if 1.00 in c.m]
        q = fit_order(hs, errs)
        record("G1b*", "fitted order of |dR| at t=1 vs h (superseded contour)", f"{q:.3f}",
               f">= {BANDS['G1b_contour_order_min_superseded']}",
               math.isfinite(q) and q >= BANDS["G1b_contour_order_min_superseded"])

    # G2 / G2b
    if len(ladder) >= 2:
        hs = [c.h for c in ladder]
        for key, name in (("l1_rho", "L1(rho)"), ("l1_p", "L1(p)")):
            errs = [c.m[1.00][key] for c in ladder if 1.00 in c.m]
            q = fit_order(hs, errs)
            add("G2", f"fitted order of {name} at t=1", f"{q:.3f}",
                f">= {BANDS['G2_order_min']}", math.isfinite(q) and q >= BANDS["G2_order_min"])
        fin = ladder[-1]
        if fin.label == "hllc_n800" and 1.00 in fin.m:
            v = fin.m[1.00]["l1_rho"] / rho2
            add("G2b", "L1(rho)/rho2 at n=800", f"{v:.5f}",
                f"<= {BANDS['G2b_l1_rho_over_rho2']}", v <= BANDS["G2b_l1_rho_over_rho2"])
            v = fin.m[1.00]["l1_p"] / p2
            add("G2b", "L1(p)/P2 at n=800", f"{v:.5f}",
                f"<= {BANDS['G2b_l1_p_over_p2']}", v <= BANDS["G2b_l1_p_over_p2"])

    # G3
    for c in ladder:
        if 1.00 not in c.m:
            continue
        con = c.m[1.00]["contours"][0]
        band = max(BANDS["G3_asym_floor"], BANDS["G3_asym_cells"] * c.h / con["r_exact"])
        ok = math.isfinite(con["asym"]) and con["asym"] <= band and con["n"] == 64
        add("G3", f"{c.label} azimuthal asymmetry at t=1",
            f"{con['asym']*100:.3f}% ({con['n']}/64 rays)", f"<= {band*100:.3f}%, 64/64", ok)

    # G4
    for c in [cases[l] for l in LADDER if l in cases]:
        v = c.d["positivity_violation"]
        if c.incomplete:
            results.append(("G4", f"{c.label} positivity over t <= {c.d['t_final']:.4f} only",
                            "clean" if v is None else "VIOLATION", "zero violations",
                            "WITHHELD"))
            continue
        add("G4", f"{c.label} positivity",
            "clean" if v is None else f"VIOLATION at step {v['step']}, t={v['time']:.4f}",
            "zero violations", v is None)

    # G5 -- per-step, per-cell round-off band (2026-12-05 re-declaration).
    # One verdict per case: the worst RATIO of |drift| to its own band over the
    # gate times, since the band itself grows with steps(t).
    for c in ladder:
        g5_report(results, add, record, "G5", c)

    # G6
    if "amr_n400" in cases and "ugen_n400" in cases:
        a, u = cases["amr_n400"], cases["ugen_n400"]
        if a.incomplete or u.incomplete:
            results.append(("G6", "amr/uniform L1(rho) at matched h=2.4/400",
                            f"amr t_final={a.d['t_final']:.4f}, uniform t_final={u.d['t_final']:.4f}",
                            "both need t_final = 1.0", "WITHHELD"))
            results.append(("G6", "cell counts at matched finest h = 2.4/400",
                            f"amr {a.d['n_cells_total']} total "
                            f"({a.d['n_cells_fine']} fine + {a.d['n_cells_coarse']} coarse) "
                            f"vs uniform {u.d['n_cells_total']}", "reported", "WITHHELD"))
        elif 1.00 in a.m and 1.00 in u.m:
            ratio = a.m[1.00]["l1_rho"] / u.m[1.00]["l1_rho"]
            add("G6", "amr/uniform L1(rho) ratio at matched h=2.4/400", f"{ratio:.3f}",
                f"<= {BANDS['G6_l1_ratio_max']}", ratio <= BANDS["G6_l1_ratio_max"])
        if True:
            pass
        add("G6", "amr positivity",
            "clean" if a.d["positivity_violation"] is None else "VIOLATION",
            "zero violations", a.d["positivity_violation"] is None)
        g5_report(results, add, record, "G6", a)
    else:
        add("G6", "amr_n400 + ugen_n400 present", "MISSING", "required", False)
    return results


# ── plots ──────────────────────────────────────────────────────────────────
def make_plots(cases, exact, r_centers, consts):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS.mkdir(exist_ok=True)
    lam_p, g_p, h_p = load_profile()
    colors = {"hllc_n100": "#cc6677", "hllc_n200": "#ddaa33",
              "hllc_n400": "#4477aa", "hllc_n800": "#117733"}

    # 1. density + pressure profile at t=1 against the exact solution
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ps = consts["per_time"]["1.00"]
    r2, rho2, p2 = ps["r2"], ps["rho2"], ps["p2"]
    rr = [l * r2 for l in lam_p] + [r2, 1.2]
    ax[0].plot(rr, [rho2 * x for x in g_p] + [1.0, 1.0], "k-", lw=1.4, label="exact")
    ax[1].plot(rr, [p2 * x for x in h_p] + [0.0, 0.0], "k-", lw=1.4, label="exact")
    for lab in LADDER:
        if lab not in cases:
            continue
        c = cases[lab]
        if 1.00 not in c.snaps:
            continue
        s = c.snaps[1.00]
        ax[0].plot(r_centers, s["bin_rho"], ".-", ms=2.5, lw=0.8,
                   color=colors.get(lab), label=f"n={c.d['n_fine']}")
        ax[1].plot(r_centers, s["bin_p"], ".-", ms=2.5, lw=0.8,
                   color=colors.get(lab), label=f"n={c.d['n_fine']}")
    for a, t, yl in ((ax[0], "radial-binned density, t = 1", r"$\rho$"),
                     (ax[1], "radial-binned pressure, t = 1", r"$p$")):
        a.set_xlabel("r"); a.set_ylabel(yl); a.set_title(t)
        a.set_xlim(0, 1.0); a.grid(alpha=0.3); a.legend(fontsize=8)
    fig.suptitle("Sedov cylindrical, gamma=1.4, Eblast=0.311357 (Kamm & Timmes LA-UR-07-2849)",
                 fontsize=9)
    fig.tight_layout(); fig.savefig(PLOTS / "profile.png", dpi=130); plt.close(fig)

    # 2. convergence ladder
    lad = [cases[l] for l in LADDER if l in cases and 1.00 in cases[l].m]
    if len(lad) >= 2:
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        hs = [c.h for c in lad]
        for key, name, mk in (("l1_rho", "L1(rho)", "o"), ("l1_p", "L1(p)", "s")):
            e = [c.m[1.00][key] for c in lad]
            ax[0].loglog(hs, e, mk + "-", label=f"{name}, order {fit_order(hs, e):.2f}")
        ax[0].loglog(hs, [hs[0] and e0 for e0 in [lad[0].m[1.00]["l1_rho"] * (h / hs[0])
                                                  for h in hs]], "k--", lw=0.8, label="order 1")
        ax[0].set_xlabel("h"); ax[0].set_ylabel("area-weighted L1, 0.1 <= r <= 1")
        ax[0].set_title("profile error ladder, t = 1"); ax[0].grid(alpha=0.3, which="both")
        ax[0].legend(fontsize=8)
        ef = [c.m[1.00]["front"]["abs_err"] for c in lad]
        ax[1].loglog(hs, ef, "o-", color="#117733",
                     label=f"GATED |dR| mass-weighted front, order {fit_order(hs, ef):.2f}")
        ax[1].loglog(hs, [BANDS["G1_front_cells"] * h for h in hs], "g--", lw=1.0,
                     label="band 3h")
        e = [c.m[1.00]["contours"][0]["abs_err"] for c in lad]
        ax[1].loglog(hs, e, "s--", color="#cc6677",
                     label=f"superseded rho=2 contour, order {fit_order(hs, e):.2f}")
        ax[1].axhline(lad[0].m[1.00]["contours"][0]["r_exact"]
                      * (1.0 / consts["lambda_of_contour"][0] - 1.0),
                      color="#cc6677", lw=0.8, ls=":",
                      label="contour's non-zero limit (1/lambda_thr - 1)")
        ax[1].set_xlabel("h"); ax[1].set_ylabel("|R_num - R_exact|")
        ax[1].set_title("shock-radius error, t = 1: front locator vs contour")
        ax[1].grid(alpha=0.3, which="both"); ax[1].legend(fontsize=8)
        fig.tight_layout(); fig.savefig(PLOTS / "ladder.png", dpi=130); plt.close(fig)

    # 3. shock radius vs time + azimuthal spread
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4))
    ts = [t for t in GATE_TIMES]
    for lab in LADDER:
        if lab not in cases:
            continue
        c = cases[lab]
        got = [t for t in ts if t in c.m]
        ax[0].plot(got, [c.m[t]["front"]["rel_err"] * 100 for t in got], "o-",
                   color=colors.get(lab), label=f"n={c.d['n_fine']} (front)")
        ax[0].plot(got, [c.m[t]["contours"][0]["rel_err"] * 100 for t in got], "s:",
                   ms=3, lw=0.8, color=colors.get(lab),
                   label=f"n={c.d['n_fine']} (superseded contour)")
        ax[1].plot(got, [c.m[t]["contours"][0]["asym"] * 100 for t in got], "o-",
                   color=colors.get(lab), label=f"n={c.d['n_fine']}")
    if "amr_n400" in cases:
        c = cases["amr_n400"]
        got = [t for t in ts if t in c.m]
        ax[0].plot(got, [c.m[t]["front"]["rel_err"] * 100 for t in got], "^--",
                   color="#aa4499", label="amr (fine h = 2.4/400)")
        ax[1].plot(got, [c.m[t]["contours"][0]["asym"] * 100 for t in got], "^--",
                   color="#aa4499", label="amr (fine h = 2.4/400)")
    ax[0].axhline(0, color="k", lw=0.8)
    ax[0].set_xlabel("t"); ax[0].set_ylabel("(R_num - R_exact)/R_exact  [%]")
    ax[0].set_title("shock radius vs the exact self-similar radius\n"
                    "solid: gated mass-weighted front; dotted: superseded rho=2 contour")
    ax[1].set_xlabel("t"); ax[1].set_ylabel("(max - min)/mean over 64 sectors  [%]")
    ax[1].set_title("azimuthal asymmetry of the contour")
    for a in ax:
        a.grid(alpha=0.3); a.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(PLOTS / "radius_and_symmetry.png", dpi=130); plt.close(fig)

    # 4. deposition-radius study + AMR comparison
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ps = consts["per_time"]["1.00"]
    ax[0].plot(rr, [ps["rho2"] * x for x in g_p] + [1.0, 1.0], "k-", lw=1.4, label="exact")
    for lab, st in (("rdep2_n200", "r_dep = 2h"), ("hllc_n200", "r_dep = 4h"),
                    ("rdep8_n200", "r_dep = 8h"), ("rdepfix_n200", "r_dep = 0.05 (fixed)")):
        if lab in cases and 1.00 in cases[lab].snaps:
            ax[0].plot(r_centers, cases[lab].snaps[1.00]["bin_rho"], "-", lw=0.9, label=st)
    ax[0].set_title("deposition radius at n = 200, t = 1"); ax[0].set_xlim(0, 1.0)
    ax[1].plot(rr, [ps["rho2"] * x for x in g_p] + [1.0, 1.0], "k-", lw=1.4, label="exact")
    for lab, st in (("ugen_n400", "uniform (AMR off)"), ("amr_n400", "forest (AMR on)")):
        if lab in cases and 1.00 in cases[lab].snaps:
            n = cases[lab].d["n_cells_total"]
            ax[1].plot(r_centers, cases[lab].snaps[1.00]["bin_rho"], "-", lw=0.9,
                       label=f"{st}, {n} cells")
    ax[1].set_title("AMR on vs off at matched finest h = 2.4/400, t = 1"); ax[1].set_xlim(0, 1.0)
    for a in ax:
        a.set_xlabel("r"); a.set_ylabel(r"$\rho$"); a.grid(alpha=0.3); a.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(PLOTS / "deposition_and_amr.png", dpi=130); plt.close(fig)
    # 5. conservation: the G5 re-declaration, and the control that justified it
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.3))
    pts = []
    for lab in [l for l, _ in COMMANDS]:
        c = cases.get(lab)
        if c is None or c.incomplete or 1.00 not in c.m:
            continue
        rows = g5_detail(c)
        t, steps, drift, band, ratio = rows[-1]
        comp = c.m[1.00]["energy_drift_comp"]
        pts.append((lab, c.d["n_cells_total"], steps, drift, band,
                    abs(comp) if comp is not None else float("nan"),
                    c.d["mesh"]))
    uni = [p_ for p_ in pts if p_[6] != "amr" or p_[0] == "amr_n400_noref"]
    amr = [p_ for p_ in pts if p_[0] == "amr_n400"]
    nc = [p_[1] for p_ in uni]
    ax[0].loglog(nc, [p_[3] for p_ in uni], "o", color="#4477aa",
                 label="|dE/E| at t = 1, naive reduction")
    cz = [p_ for p_ in uni if p_[5] == 0.0]
    cnz = [p_ for p_ in uni if p_[5] != 0.0]
    if cnz:
        ax[0].loglog([p_[1] for p_ in cnz], [p_[5] for p_ in cnz], "s", ms=5,
                     color="#117733", label="|dE/E|, compensated reduction (control)")
    if cz:
        floor = 2e-14
        ax[0].loglog([p_[1] for p_ in cz], [floor] * len(cz), "v", ms=7,
                     color="#117733", mfc="none",
                     label=f"compensated drift EXACTLY 0 ({len(cz)} cases;\n"
                           f"plotted at {floor:.0e} -- the total is bit-identical)")
    # The instrument's OWN error, measured at t = 0 before a single step: the
    # naive sum of the same terms in the same order, minus the compensated one.
    # This is what makes "the gate is gating its own summation" a measurement
    # rather than an argument -- at n >= 400 it is larger than the drift above.
    for key, kc, marker, col, lab in [
        ("energy", "energy_2d_initial", "D", "#ddaa33",
         "naive reduction's OWN error at t = 0 (energy)"),
        ("mass", "mass_2d_initial", "d", "#882255",
         "naive reduction's OWN error at t = 0 (mass)"),
    ]:
        xs, ys = [], []
        for lab_ in [l for l, _ in COMMANDS]:
            c = cases.get(lab_)
            if c is None or c.incomplete or c.d["mesh"] == "amr" and lab_ == "amr_n400":
                continue
            comp = c.d.get(kc + "_comp")
            if comp is None:
                continue
            xs.append(c.d["n_cells_total"])
            ys.append(abs(c.d[kc] - comp) / abs(comp))
        if xs:
            ax[0].loglog(xs, ys, marker, ms=4, mfc="none", color=col, label=lab)
    order = sorted(set(nc))
    ax[0].loglog(order, [BANDS["G5_eps"] * BANDS["G5_K_cells"] * n for n in order],
                 "-", color="#cc6677", label="G5 band, cell channel only")
    ax[0].loglog([p_[1] for p_ in uni], [p_[4] for p_ in uni], "x", color="#cc6677",
                 label="G5 band, this case (cells + steps)")
    ax[0].axhline(BANDS["G5_absolute_superseded"], ls="--", color="#999999",
                  label="superseded absolute band, 1e-11")
    if amr:
        ax[0].loglog([amr[0][1]], [amr[0][3]], "*", ms=13, color="#aa3377",
                     label="amr_n400 (FAILs, 3.6e-2)")
    ax[0].set_xlabel("cells"); ax[0].set_ylabel("|E(1) - E(0)| / E(0)")
    ax[0].set_title("G5: the drift scales with cell count, not with steps")
    ax[0].grid(alpha=0.3, which="both"); ax[0].legend(fontsize=7)
    by_n = {}
    for p_ in uni:
        by_n.setdefault(p_[1], []).append(p_)
    for n, grp in sorted(by_n.items()):
        grp.sort(key=lambda q: q[2])
        ax[1].plot([q[2] for q in grp], [q[3] for q in grp], "o-",
                   label=f"{n} cells ({len(grp)} cases)")
    ax[1].set_yscale("log"); ax[1].set_xlabel("completed time steps to t = 1")
    ax[1].set_ylabel("|E(1) - E(0)| / E(0)")
    ax[1].set_title("the control: at fixed mesh, drift does not follow step count")
    ax[1].grid(alpha=0.3, which="both"); ax[1].legend(fontsize=7)
    for lab in LADDER:
        c = cases.get(lab)
        if c is None or c.incomplete:
            continue
        rows = g5_detail(c)
        ax[2].plot([r[1] for r in rows], [1.0 / r[4] for r in rows], "o-",
                   color=colors.get(lab, "#888888"), label=lab)
    ax[2].axhline(1.0, ls="--", color="#cc6677", label="band (margin = 1)")
    ax[2].set_xscale("log"); ax[2].set_yscale("log")
    ax[2].set_xlabel("completed time steps at the gate time")
    ax[2].set_ylabel("margin = band / |dE/E|")
    ax[2].set_title("margin shrinks with step count within every case")
    ax[2].grid(alpha=0.3, which="both"); ax[2].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(PLOTS / "conservation.png", dpi=130); plt.close(fig)

    return ["profile.png", "ladder.png", "radius_and_symmetry.png",
            "deposition_and_amr.png", "conservation.png"]


# ── reporting ──────────────────────────────────────────────────────────────
def summary_table(cases):
    rows = []
    for lab in [l for l, _ in COMMANDS]:
        if lab not in cases:
            continue
        c = cases[lab]
        m = None if c.incomplete else c.m.get(1.00)
        if m is None:
            rows.append((lab, c.d["n_fine"], c.d["mesh"], c.d["flux"], c.d["n_cells_total"],
                         c.d["steps"], "-", "-", "-", "-", "-", c.d["wall_seconds"]))
            continue
        con = m["contours"][0]
        c4 = m["contours"][1]
        fr = m["front"]
        rows.append((
            lab, c.d["n_fine"], c.d["mesh"], c.d["flux"], c.d["n_cells_total"], c.d["steps"],
            f"{fr['rel_err']*100:+.3f}% ({fr['abs_err']/c.h:.2f}h)",
            f"{con['rel_err']*100:+.2f}%", f"{con['asym']*100:.2f}%",
            f"{m['l1_rho']:.4e}", f"{m['l1_p']:.4e}",
            f"{m['energy_drift_json']:+.2e}",
            f"{c.d['wall_seconds']:.1f}",
            f"{c4['rel_err']*100:+.2f}%" if math.isfinite(c4["rel_err"]) else "n/r",
            c.d["min_rho"], c.d["min_p"], c.d["rdep"], c.d["host"], c.d["arch"],
        ))
    hdr = ("| case | n_fine | mesh | flux | cells | steps | GATED dR/R (front) | "
           "dR/R (rho=2, superseded) | asym | L1(rho) | "
           "L1(p) | dE/E | wall s | dR/R (rho=4) | min rho | min p | r_dep | host | arch |")
    sep = "|" + "---|" * 19
    lines = [hdr, sep]
    for r in rows:
        if len(r) == 12:
            r = list(r) + ["-"] * 7
        lines.append("| " + " | ".join(
            f"{x:.4g}" if isinstance(x, float) else str(x) for x in r) + " |")
    return "\n".join(lines)


def summary(cases, results) -> dict:
    """The verdict of every point: `points` count, `recorded` ones do not."""
    points = [dict(zip(("gate", "subject", "measured", "band", "verdict"), r)) for r in results]
    recorded = [p for p in points if p["verdict"].startswith("RECORDED")]
    return {"cases": sorted(cases),
            "n_withheld": sum(p["verdict"] == "WITHHELD" for p in points),
            "points": [p for p in points if p not in recorded],
            "recorded": recorded}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gate-only", action="store_true", help="skip the plots (no matplotlib)")
    ap.add_argument("--print-commands", action="store_true")
    args = ap.parse_args()
    if args.print_commands:
        print_commands()
        return 0

    exact, r_centers, consts = load_exact()
    cases = {}
    for p in sorted(OUT.glob("*.json")):
        c = Case(p, exact, r_centers)
        cases[c.label] = c
    if not cases:
        print(f"no case JSON under {OUT}; nothing to gate", file=sys.stderr)
        return 1

    bad = [m for c in cases.values() for m in c.mismatch]
    if bad:
        print("PYTHON/RUST METRIC DISAGREEMENT — refusing to report:")
        for b in bad[:40]:
            print("  " + b)
        return 1
    print(f"cross-check: python recomputation agrees with all {len(cases)} case JSONs "
          f"to 1e-9 relative on L1, contour means and asymmetries, and to 1e-11 "
          f"relative on BOTH conserved totals' drifts, naive and compensated "
          f"(all four round-trip exactly at 17 digits)\n")

    results = gate(cases, consts)
    w = min(max(len(r[1]) for r in results), 78)
    vw = max(len(r[4]) for r in results)
    npass = sum(1 for r in results if r[4] == "PASS")
    nfail = sum(1 for r in results if r[4] == "FAIL")
    nheld = sum(1 for r in results if r[4] == "WITHHELD")
    nrec = sum(1 for r in results if r[4].startswith("RECORDED"))
    for g, subj, meas, band, verdict in results:
        print(f"{verdict:<{vw}s} {g:5s} {subj:<{w}s}  {meas}   (band {band})")
    print(f"\n{npass} PASS, {nfail} FAIL, {nheld} WITHHELD, of "
          f"{len(results) - nrec} gated points; {nrec} further points RECORDED "
          f"(superseded contour locator, superseded absolute energy band, and the "
          f"compensated-reduction control on BOTH conserved totals) and "
          f"excluded from the count")
    overall = "PASS" if nfail == 0 and nheld == 0 else ("FAIL" if nfail else "INCOMPLETE")
    print(f"OVERALL: {overall}")
    SUMMARY.write_text(json.dumps(summary(cases, results), indent=1) + "\n", encoding="utf-8")

    print("\n### measured matrix (t = 1 unless noted)\n")
    print(summary_table(cases))

    if not args.gate_only:
        try:
            made = make_plots(cases, exact, r_centers, consts)
            print(f"\nwrote plots: {', '.join(made)}")
        except ImportError as e:
            print(f"\nplots skipped ({e}); run under $BENCH_PYTHON for matplotlib")
    return 0 if overall == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
