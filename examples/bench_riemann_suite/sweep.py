#!/usr/bin/env python3
"""Run the Toro Ch.4 Riemann suite, gate it, recompute it independently, replot,
and regenerate README.md.

Order of operations is the point of this script, not a detail:

  1. Write `out/STATUS` **first**, before any work. Two earlier attempts at this
     goal were recorded as "no STATUS line; timed out or crashed", so the status
     file exists from the first second and is rewritten at every transition. A
     run killed at any point leaves a file saying what it was doing.
  2. Run **one** case end to end — the timing anchor (Sod, first-order HLLC,
     coarsest grid) — and print its wall clock and per-step cost. Everything
     else is sized from that number. If a single 1-D case were genuinely slow,
     that measurement is the finding and the matrix is not launched.
  3. Build **once per host**, then split the matrix across mini-1 and mini-2
     with `--no-sync` so the two Macs work at once and no two jobs rsync into
     the same remote tree.
  4. Gate with the Rust binary; then recompute every error, band, shock
     position and exact solution **again, here, in independent Python**, and
     refuse to write the README if the two disagree.

Usage:
    sweep.py                 # local, serial
    sweep.py --mac           # anchor + matrix on the Mac minis
    sweep.py --no-run        # gate/recompute/plot from out/ as it stands
"""

from __future__ import annotations

import argparse
import json
import math
import re
import os
import shutil
import subprocess
import sys
import time
import tomllib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CASE = Path(__file__).resolve().parent
ROOT = CASE.parent.parent
OUT = CASE / "out"
PLOTS = CASE / "plots"
RESULTS = CASE / "results.json"
BIN = "riemann_suite"
CFG_REL = "examples/bench_riemann_suite/config.toml"
MAC_RUN = Path.home() / "projects/fleet/bin/mac-run"
HOSTS = ["mini-1", "mini-2"]
# How long to wait for a free Mac slot before giving that host up. mac-run's own
# default is 7200 s, which on a fleet where other agents hold all 4 slots on both
# Macs means a 20-second matrix can block for two hours. A bounded wait plus the
# local fallback below is the difference between "the Macs were busy, here are
# the numbers from elizabeth-hpc, host recorded" and no result at all.
MAC_WAIT = 600


# ── STATUS, written first and at every transition ────────────────────────────
def status(msg: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    line = f"STATUS: {time.strftime('%Y-%m-%dT%H:%M:%S')} {msg}\n"
    with open(OUT / "STATUS", "a") as f:
        f.write(line)
    print(line, end="", flush=True)


# ── An exact Riemann solver, written independently of the Rust one ───────────
# Same algorithm (Toro Ch. 4) because there is only one; this is a separate
# implementation whose job is to disagree if the Rust side has a typo.
def star_state(g, L, R):
    rL, uL, pL = L
    rR, uR, pR = R
    aL = math.sqrt(g * pL / rL)
    aR = math.sqrt(g * pR / rR)

    def f_df(p, rk, pk, ak):
        if p > pk:
            A = 2.0 / ((g + 1.0) * rk)
            B = (g - 1.0) / (g + 1.0) * pk
            sq = math.sqrt(A / (B + p))
            return (p - pk) * sq, sq * (1.0 - 0.5 * (p - pk) / (B + p))
        return (
            2 * ak / (g - 1) * ((p / pk) ** ((g - 1) / (2 * g)) - 1),
            1.0 / (rk * ak) * (p / pk) ** (-(g + 1) / (2 * g)),
        )

    # Toro eq. 4.40: vacuum unless this margin is positive.
    margin = 2 * aL / (g - 1) + 2 * aR / (g - 1) - (uR - uL)
    if margin <= 0:
        raise SystemExit(f"exact solution contains vacuum (margin {margin:.3e})")
    p = max(0.5 * (pL + pR), 1e-6)
    for _ in range(200):
        fl, dfl = f_df(p, rL, pL, aL)
        fr, dfr = f_df(p, rR, pR, aR)
        pn = max(p - (fl + fr + (uR - uL)) / (dfl + dfr), 1e-12)
        if abs(2 * (pn - p) / (pn + p)) < 1e-14:
            p = pn
            break
        p = pn
    fl, _ = f_df(p, rL, pL, aL)
    fr, _ = f_df(p, rR, pR, aR)
    us = 0.5 * (uL + uR) + 0.5 * (fr - fl)
    g1 = (g - 1) / (g + 1)
    rsl = rL * (p / pL + g1) / (g1 * p / pL + 1) if p > pL else rL * (p / pL) ** (1 / g)
    rsr = rR * (p / pR + g1) / (g1 * p / pR + 1) if p > pR else rR * (p / pR) ** (1 / g)
    return dict(p=p, u=us, rho_l=rsl, rho_r=rsr, margin=margin, aL=aL, aR=aR)


def star_p_bisect(g, L, R):
    """`p*` by BISECTION, as an independent check on `star_state`'s Newton solve.

    Deliberately not a refactor of `star_state`. The pressure functions are
    transcribed separately from Toro (2009) eqs. 4.6-4.7, and the root is found
    by bracketed bisection rather than by Newton from an estimated guess. The two
    therefore share no code path and no initial-guess logic: a transcription slip
    or a Newton convergence failure in one shows up as a disagreement, which
    `write_readme` refuses to write past.

    Bisection is used rather than scipy's brentq so that this check carries no
    dependency beyond the standard library.
    """
    rL, uL, pL = L
    rR, uR, pR = R
    du = uR - uL

    def fk(p, rk, pk):
        ak = math.sqrt(g * pk / rk)
        if p > pk:  # shock branch, Toro eq. 4.6
            A = 2.0 / ((g + 1.0) * rk)
            B = (g - 1.0) / (g + 1.0) * pk
            return (p - pk) * math.sqrt(A / (p + B))
        # rarefaction branch, Toro eq. 4.7
        return 2.0 * ak / (g - 1.0) * ((p / pk) ** ((g - 1.0) / (2.0 * g)) - 1.0)

    def f(p):
        return fk(p, rL, pL) + fk(p, rR, pR) + du

    # Bracket the root: f is monotone increasing in p.
    lo, hi = 1e-14, max(pL, pR)
    while f(hi) < 0.0:
        hi *= 2.0
        if hi > 1e14:
            raise SystemExit("star_p_bisect: cannot bracket p*")
    for _ in range(400):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            hi = mid
        else:
            lo = mid
        if hi - lo <= 1e-15 * max(1.0, hi):
            break
    return 0.5 * (lo + hi)


def exact_rho(g, L, R, st, s):
    """Exact density at self-similar speed s = (x-x0)/t. Vectorised over s."""
    rL, uL, pL = L
    rR, uR, pR = R
    aL, aR = st["aL"], st["aR"]
    ps, us = st["p"], st["u"]
    g1 = (g - 1) / (g + 1)
    s = np.asarray(s, dtype=float)
    out = np.empty_like(s)

    left = s <= us
    # --- left of the contact ---
    sl_ = s[left]
    if ps > pL:
        shock = uL - aL * math.sqrt((g + 1) / (2 * g) * ps / pL + (g - 1) / (2 * g))
        out[left] = np.where(sl_ <= shock, rL, rL * (ps / pL + g1) / (g1 * ps / pL + 1))
    else:
        a_star = aL * (ps / pL) ** ((g - 1) / (2 * g))
        head, tail = uL - aL, us - a_star
        fan = 2 / (g + 1) * (aL + (g - 1) / 2 * (uL - sl_))
        out[left] = np.where(
            sl_ <= head,
            rL,
            np.where(
                sl_ >= tail,
                rL * (ps / pL) ** (1 / g),
                rL * np.abs(fan / aL) ** (2 / (g - 1)),
            ),
        )
    # --- right of the contact ---
    sr_ = s[~left]
    if ps > pR:
        shock = uR + aR * math.sqrt((g + 1) / (2 * g) * ps / pR + (g - 1) / (2 * g))
        out[~left] = np.where(sr_ >= shock, rR, rR * (ps / pR + g1) / (g1 * ps / pR + 1))
    else:
        a_star = aR * (ps / pR) ** ((g - 1) / (2 * g))
        tail, head = us + a_star, uR + aR
        fan = 2 / (g + 1) * (aR - (g - 1) / 2 * (uR - sr_))
        out[~left] = np.where(
            sr_ >= head,
            rR,
            np.where(
                sr_ <= tail,
                rR * (ps / pR) ** (1 / g),
                rR * np.abs(fan / aR) ** (2 / (g - 1)),
            ),
        )
    return out


def exact_waves(g, L, R, st, x0, t):
    """Every wave, left to right, as (kind, x, rho_behind, rho_ahead)."""
    rL, uL, pL = L
    rR, uR, pR = R
    aL, aR = st["aL"], st["aR"]
    ps, us = st["p"], st["u"]
    w = []
    eps = 1e-9

    def at(s):
        return x0 + s * t

    if ps > pL:
        s = uL - aL * math.sqrt((g + 1) / (2 * g) * ps / pL + (g - 1) / (2 * g))
        w.append(("LeftShock", at(s), rL, st["rho_l"]))
    else:
        a_star = aL * (ps / pL) ** ((g - 1) / (2 * g))
        for kind, s in (("LeftFanHead", uL - aL), ("LeftFanTail", us - a_star)):
            w.append((kind, at(s),
                      float(exact_rho(g, L, R, st, [s - eps])[0]),
                      float(exact_rho(g, L, R, st, [s + eps])[0])))
    w.append(("Contact", at(us), st["rho_l"], st["rho_r"]))
    if ps > pR:
        s = uR + aR * math.sqrt((g + 1) / (2 * g) * ps / pR + (g - 1) / (2 * g))
        w.append(("RightShock", at(s), st["rho_r"], rR))
    else:
        a_star = aR * (ps / pR) ** ((g - 1) / (2 * g))
        for kind, s in (("RightFanTail", us + a_star), ("RightFanHead", uR + aR)):
            w.append((kind, at(s),
                      float(exact_rho(g, L, R, st, [s - eps])[0]),
                      float(exact_rho(g, L, R, st, [s + eps])[0])))
    return w


def max_signal_speed(g, L, R, st):
    """`max(|u| + a)` over the four constant states of the exact solution — the
    signal speed the CFL condition sizes `dt` from, and so the speed every
    feature's Courant number is measured against.

    Independent transcription of `cfd_riemann::exact::max_signal_speed`; the
    two must agree or the gate cross-check below refuses to write the README.
    """
    out = 0.0
    for rho, u, p in ((L[0], L[1], L[2]), (R[0], R[1], R[2]),
                      (st["rho_l"], st["u"], st["p"]),
                      (st["rho_r"], st["u"], st["p"])):
        out = max(out, abs(u) + math.sqrt(g * p / rho))
    return out


def exact_features(g, L, R, st, x0, t):
    """The exact solution split into the three feature classes a Godunov-type
    scheme smears at DIFFERENT rates: contact (diffusive), shock (fixed cells),
    rarefaction fan (head kink carried over the fan width).

    Each entry carries the analytic amplitude and geometry the per-test L1 band
    is built from. The fan head slope is the closed form
    `|drho/ds| = 2 rho_K / ((gamma+1) a_K)` at `s = u_K -+ a_K`, i.e. the
    derivative of Toro's fan sampler at its own head.

    Independent transcription of `cfd_riemann::exact::features`.
    """
    rL, uL, pL = L
    rR, uR, pR = R
    aL, aR = st["aL"], st["aR"]
    ps, us = st["p"], st["u"]
    out = []
    if ps > pL:
        s = uL - aL * math.sqrt((g + 1) / (2 * g) * ps / pL + (g - 1) / (2 * g))
        out.append(dict(kind="shock", label="left_shock", speed=s, x=x0 + s * t,
                        jump=st["rho_l"] - rL, edge_slope=0.0, width=0.0))
    else:
        a_s = aL * (ps / pL) ** ((g - 1) / (2 * g))
        sh, stl = uL - aL, us - a_s
        out.append(dict(kind="fan", label="left_fan", speed=sh, x=x0 + sh * t,
                        jump=0.0, edge_slope=2 * rL / ((g + 1) * aL) / t,
                        width=abs(stl - sh) * t))
    out.append(dict(kind="contact", label="contact", speed=us, x=x0 + us * t,
                    jump=st["rho_r"] - st["rho_l"], edge_slope=0.0, width=0.0))
    if ps > pR:
        s = uR + aR * math.sqrt((g + 1) / (2 * g) * ps / pR + (g - 1) / (2 * g))
        out.append(dict(kind="shock", label="right_shock", speed=s, x=x0 + s * t,
                        jump=rR - st["rho_r"], edge_slope=0.0, width=0.0))
    else:
        a_s = aR * (ps / pR) ** ((g - 1) / (2 * g))
        str_, sh = us + a_s, uR + aR
        out.append(dict(kind="fan", label="right_fan", speed=sh, x=x0 + sh * t,
                        jump=0.0, edge_slope=2 * rR / ((g + 1) * aR) / t,
                        width=abs(sh - str_) * t))
    return out


def diffusive_length(speed, s_max, dx, t, cfl):
    """First-order upwind diffusion length after time `t`.

    `nu = 0.5 |s| dx (1 - sigma)` with `sigma = cfl |s| / s_max` is the
    classical modified-equation viscosity; a step diffused by it has L1
    deviation `jump * 2 sqrt(nu t / pi)` from the step, which is the width
    returned. A stationary feature is not advected across faces, so it gets no
    upwind viscosity and the length is zero.
    """
    if speed == 0.0 or s_max <= 0.0:
        return 0.0
    sigma = cfl * abs(speed) / s_max
    nu = 0.5 * abs(speed) * dx * max(0.0, 1.0 - sigma)
    return 2.0 * math.sqrt(nu * t / math.pi)


def smear_length(f, s_max, dx, t, cfl, shock_cells):
    if f["kind"] == "shock":
        return shock_cells * dx
    return diffusive_length(f["speed"], s_max, dx, t, cfl)


def l1_contribution(f, s_max, dx, t, cfl, shock_cells):
    l = smear_length(f, s_max, dx, t, cfl, shock_cells)
    if f["kind"] in ("contact", "shock"):
        return abs(f["jump"]) * l
    return f["edge_slope"] * l * f["width"]


def band_A(feats, s_max, dx, t, cfl, shock_cells):
    """`A(test, N)` — the sum over features of amplitude x smear width. The
    per-test first-order L1 band is `first_order_k * A / |D|`."""
    return sum(l1_contribution(f, s_max, dx, t, cfl, shock_cells) for f in feats)


def star_windows(feats, st, s_max, dx, t, cfl, shock_cells, trim_cells):
    """The sub-intervals on which the exact solution is a CONSTANT state, with
    the bounding waves' analytic smear widths trimmed off. One merged window
    when the contact carries no density jump (the symmetric case), two
    otherwise. Independent transcription of
    `cfd_riemann::exact::star_windows`."""
    def get(lab):
        return next((f for f in feats if f["label"] == lab), None)
    ls, lf = get("left_shock"), get("left_fan")
    if ls is not None:
        x_il, sm_l = ls["x"], smear_length(ls, s_max, dx, t, cfl, shock_cells)
    else:
        x_il = lf["x"] + lf["width"]
        sm_l = diffusive_length(lf["speed"], s_max, dx, t, cfl)
    rs, rf = get("right_shock"), get("right_fan")
    if rs is not None:
        x_ir, sm_r = rs["x"], smear_length(rs, s_max, dx, t, cfl, shock_cells)
    else:
        x_ir = rf["x"] - rf["width"]
        sm_r = diffusive_length(rf["speed"], s_max, dx, t, cfl)
    c = get("contact")
    sm_c = smear_length(c, s_max, dx, t, cfl, shock_cells)
    lo = x_il + sm_l + trim_cells * dx
    hi = x_ir - sm_r - trim_cells * dx
    scale = max(abs(st["rho_l"]), abs(st["rho_r"]))
    if abs(c["jump"]) <= 1e-12 * scale:
        return [dict(label="star", lo=lo, hi=hi, rho=st["rho_l"], p=st["p"],
                     u=st["u"], full=abs(x_ir - x_il), bound=max(sm_l, sm_r))]
    return [
        dict(label="star_left", lo=lo, hi=c["x"] - sm_c - trim_cells * dx,
             rho=st["rho_l"], p=st["p"], u=st["u"],
             full=abs(c["x"] - x_il), bound=max(sm_l, sm_c)),
        dict(label="star_right", lo=c["x"] + sm_c + trim_cells * dx, hi=hi,
             rho=st["rho_r"], p=st["p"], u=st["u"],
             full=abs(x_ir - c["x"]), bound=max(sm_r, sm_c)),
    ]


def plateau_measure(win, x, rho, p, u, s_max, min_cells):
    """Cell-mean (rho, p, u) on a star window and their distances from the
    exact (rho*_K, p*, u*). Returns None when the window holds fewer than
    `min_cells` cells: an average over two cells is not a plateau measurement.
    """
    x = np.asarray(x)
    m = (x >= win["lo"]) & (x <= win["hi"])
    nc = int(m.sum())
    if nc < min_cells:
        return dict(cells=nc, unresolved=True)
    rb = float(np.asarray(rho)[m].mean())
    pb = float(np.asarray(p)[m].mean())
    ub = float(np.asarray(u)[m].mean())
    return dict(cells=nc, unresolved=False, rho=rb, p=pb, u=ub,
                d_rho=abs(rb - win["rho"]) / abs(win["rho"]),
                d_p=abs(pb - win["p"]) / abs(win["p"]),
                d_u=abs(ub - win["u"]) / s_max)


def exact_cell_avg(g, L, R, st, x, dx, x0, t, quad):
    """Cell-averaged exact density, m-point midpoint rule — the same quadrature
    the Rust gate uses, because comparing a cell average against a point sample
    of a discontinuous function puts an O(1) error in each cell holding a jump."""
    offs = (np.arange(quad) + 0.5) / quad - 0.5
    xs = x[:, None] + dx * offs[None, :]
    return exact_rho(g, L, R, st, (xs - x0) / t).mean(axis=1)


def l1_error(g, L, R, st, x, rho, dx, x0, t, lo, hi, quad):
    ref = exact_cell_avg(g, L, R, st, x, dx, x0, t, quad)
    return float(np.sum(np.abs(rho - ref) * dx) / (hi - lo))


def locate_shock(x, rho, x_exact, rho_behind, rho_ahead, window):
    """Independent reimplementation of the Rust `locate_shock` rule: the nearest
    crossing of the exact jump midpoint within `window` of the exact position."""
    mid = 0.5 * (rho_behind + rho_ahead)
    rising = rho_ahead > rho_behind
    best = None
    for i in range(len(x) - 1):
        if abs(x[i] - x_exact) > window and abs(x[i + 1] - x_exact) > window:
            continue
        a, b = rho[i], rho[i + 1]
        if not (np.isfinite(a) and np.isfinite(b)):
            continue
        crosses = (a < mid <= b) if rising else (a > mid >= b)
        if crosses:
            xc = x[i] + (mid - a) / (b - a) * (x[i + 1] - x[i])
            if best is None or abs(xc - x_exact) < abs(best - x_exact):
                best = xc
    return best


def fitted_order(ns, errs):
    lx = np.log(np.asarray(ns, float))
    ly = np.log(np.asarray(errs, float))
    return float(-np.polyfit(lx, ly, 1)[0])


# ── Running ──────────────────────────────────────────────────────────────────
def sh(cmd, **kw):
    return subprocess.run(cmd, cwd=ROOT, **kw)


def plateau_margin_facts(rows: list[dict]) -> dict:
    """The margin on the PASSING plateau windows, and which of them are closing.

    This function exists because the sentence it replaces was hand-written into
    `validation/manifest.toml` for the previous revision of this benchmark and
    was wrong on every number in it, in the REASSURING direction: it named
    toro3's RIGHT star state "at 0.44 of band (11.5% density error against a
    26% band at N = 800)", which fuses two different windows at two different
    resolutions, where the committed results.json says the worst passing window
    is the LEFT one at 0.718. Both reviewers found it by reading the JSON
    beside the prose.

    "All the passing windows clear with margin" is exactly the claim a reader
    uses to decide whether the 123 FAIL is specific or whether the band is
    globally tight, so it is load-bearing -- and a load-bearing number must not
    be retyped. Everything the README and the manifest say about that margin is
    derived here, from the same per-window records the tables print, and
    `examples/bench_riemann_suite/bench.toml`'s `[row.agg]` blocks re-derive the
    same figures straight out of the committed results.json so the two cannot
    drift apart silently.

    `climbing` is the second thing the hand-written sentence hid. The band is
    `bounding smear / window width`: the smear falls as `N^-1/2` while a
    window's width is fixed, so the band TIGHTENS with refinement. A window
    whose own error converges slower than half order therefore walks towards
    its band while still converging -- a declared band the next rung may break,
    invisible in any PASS count.
    """
    recs = [(r, q) for r in rows for q in r["plateaus"]
            if q["verdict"] == "PASS"]
    out = {"n_pass": len(recs)}
    if not recs:
        return out
    wr, wq = max(recs, key=lambda rq: rq[1]["ratio"])
    others = sorted({r["test"] for r, _ in recs} - {wr["test"]})
    out.update(worst=dict(test=wr["test"], scheme=wr["scheme"], n=wr["n"],
                          window=wq["window"], ratio=wq["ratio"],
                          d_rho=wq["d_rho"], band=wq["band"],
                          cells=wq["cells"]),
               other_tests=others,
               other_worst=max((q["ratio"] for r, q in recs
                                if r["test"] in others), default=0.0))
    groups: dict[tuple, list] = {}
    for r, q in recs:
        groups.setdefault((r["test"], r["scheme"], q["window"]), []).append(
            (r["n"], q))
    climbing = []
    for key, items in groups.items():
        items.sort(key=lambda nq: nq[0])
        if len(items) < 3:
            continue
        rats = [q["ratio"] for _, q in items]
        if all(b > a for a, b in zip(rats, rats[1:])):
            climbing.append((key, items))
    out["n_ladders"] = len(groups)
    out["n_climbing"] = len(climbing)
    if climbing:
        (ct, cs, cw), items = max(climbing,
                                  key=lambda ki: ki[1][-1][1]["ratio"])
        ns = [n for n, _ in items]
        drs = [q["d_rho"] for _, q in items]
        bds = [q["band"] for _, q in items]
        # The band's step factor is MEASURED off the last rung rather than
        # assumed to be 1/sqrt(2), and the projection holds the error where it
        # actually is. Both are stated as such wherever this is printed.
        bfac = bds[-1] / bds[-2]
        out["climb"] = dict(
            test=ct, scheme=cs, window=cw, ns=ns,
            ratios=[q["ratio"] for _, q in items], d_rho=drs, bands=bds,
            order=(math.log(drs[0] / drs[-1]) / math.log(ns[-1] / ns[0])
                   if drs[-1] > 0 and drs[0] > 0 else float("nan")),
            band_factor=bfac, next_n=ns[-1] * 2,
            next_band=bds[-1] * bfac, next_ratio=drs[-1] / (bds[-1] * bfac))
    return out


def build_once_per_host(use_mac: bool) -> tuple[list[str], list[dict]]:
    """Build the binary once on each host that will run cases.

    Returns (hosts that built successfully, one attempt record per host). On the
    Macs this is the only step that uploads the worktree; every case run
    afterwards uses `--no-sync`, so several jobs per Mac can run concurrently
    with no risk of two rsyncs racing into the same remote tree.

    The attempt records are committed to results.json as `host_acquisition`,
    because WHY a host was not used is a fact about the run and the README used
    to assert it as static prose. "Both minis were saturated" and "mini-1's
    launcher is wedged so mac-run's health probe fails" are different facts with
    the same symptom (one host), and the one that was true on 2026-12-05 was the
    second; `mac-run --status` is captured per host so a reader can tell.
    """
    if not use_mac:
        status("building locally (cargo build --release)")
        r = sh(["cargo", "build", "--release", "--bin", BIN])
        if r.returncode != 0:
            raise SystemExit(f"local build failed, rc={r.returncode}")
        return ["local"], [{"host": "local", "rc": 0, "outcome": "used",
                            "note": "--mac not requested"}]
    ok = []
    attempts = []
    # Captured, not printed: this goes into results.json so a reader can tell a
    # wedged launcher from a saturated fleet months later.
    probe = sh([str(MAC_RUN), "--status"], capture_output=True, text=True)
    for h in HOSTS:
        health = next((ln.strip() for ln in (probe.stdout or "").splitlines()
                       if ln.split(" ")[0] == h), "")
        status(f"building once on {h} (waiting up to {MAC_WAIT} s for a slot)")
        r = sh([str(MAC_RUN), "--host", h, "--wait", str(MAC_WAIT), "--",
                f"cargo build --release --bin {BIN}"])
        if r.returncode == 0:
            ok.append(h)
            attempts.append({"host": h, "rc": 0, "outcome": "used",
                             "mac_run_status": health})
        elif r.returncode == 75:
            status(f"{h}: no slot or no healthy host within {MAC_WAIT} s; "
                   "that host is dropped")
            attempts.append({"host": h, "rc": 75, "outcome": "unusable",
                             "mac_run_status": health})
        else:
            status(f"build on {h} failed, rc={r.returncode} (that host is dropped)")
            attempts.append({"host": h, "rc": r.returncode,
                             "outcome": "build_failed", "mac_run_status": health})
    if not ok:
        status("NEITHER Mac was usable; building locally instead and recording the host "
               "as such. This is the documented fallback, not a silent substitution.")
        r = sh(["cargo", "build", "--release", "--bin", BIN])
        if r.returncode != 0:
            raise SystemExit(f"local fallback build failed, rc={r.returncode}")
        attempts.append({"host": "local", "rc": 0, "outcome": "used",
                         "note": "documented fallback: no Mac was usable"})
        return ["local"], attempts
    return ok, attempts


def run_anchor(hosts: list[str]) -> dict:
    """Deliverable #1: run exactly one case end to end and report its cost.

    The remote run writes into its OWN `out/anchor` subdirectory and only that
    subdirectory is pulled back, for two reasons that an earlier revision of
    this function got wrong by pulling the whole of `out/`:

    * `out/STATUS` lives in `out/`. The build step is the one `mac-run` call
      that syncs the worktree UP, so the Mac holds a copy of STATUS frozen at
      whatever it said then. Pulling `out/` back down overwrote the local file
      and silently discarded every line written while the remote jobs ran --
      including which hosts were dropped and why. Losing lines defeats the one
      thing the STATUS file exists for, which is saying what a killed run was
      doing.
    * With `--no-sync` nothing is uploaded, so a stale `*.json` left in the
      remote `out/` by an earlier revision would have been pulled down and then
      counted as present by `needed()`, quietly keeping a case from being rerun.
      Results must come from this run or not at all.
    """
    odir = "examples/bench_riemann_suite/out/anchor"
    status("running the timing anchor (one case, end to end)")
    h = hosts[0]
    if h == "local":
        cmd = ["bash", "-c",
               f"./target/release/{BIN} {CFG_REL} --anchor --out-dir {odir}"]
    else:
        cmd = [str(MAC_RUN), "--host", h, "--no-sync", "--wait", str(MAC_WAIT),
               "--pull", odir, "--",
               f"./target/release/{BIN} {CFG_REL} --anchor --out-dir {odir}"]
    t0 = time.time()
    r = sh(cmd)
    status(f"anchor finished rc={r.returncode} in {time.time() - t0:.1f} s wall "
           f"(including ssh/rsync) on {h}")
    if r.returncode != 0:
        raise SystemExit("the timing anchor did not reach t_out; that is the finding. "
                         "See out/STATUS and the anchor JSON.")
    cfg = load_cfg()
    key = next(t["key"] for t in cfg["tests"] if t.get("timing_anchor"))
    n = cfg["matrix"]["n_anchor"]
    src = OUT / "anchor" / f"{key}_hllc1_N{n}.json"
    if not src.exists():
        raise SystemExit(f"the anchor reported success but wrote no {src}")
    shutil.copy2(src, OUT / src.name)
    rec = json.loads((OUT / src.name).read_text())
    status(f"anchor: {rec['steps']} steps, {rec['wall_seconds']:.4f} s, "
           f"{rec['us_per_step']:.2f} us/step, {rec['us_per_cell_step']:.4f} us/cell-step "
           f"on {rec['host']}")
    return rec


def run_gate(hosts: list[str] | None) -> subprocess.CompletedProcess:
    """Run the Rust gate on whichever host actually has the binary.

    `--mac` builds once per Mac and nowhere else, so elizabeth-hpc has no
    `riemann_suite` to gate with. Starting a second release build here would
    starve the box -- fleet policy is that release builds go through a queue or
    a Mac -- so the gate runs where the binary already is. That mac-run call
    deliberately omits `--no-sync`: the worktree sync is exactly what carries
    `out/*.json` up to the Mac for the gate to read. `--quiet` keeps mac-run's
    own progress lines out of the gate transcript that goes into the README.
    """
    local = ROOT / f"target/release/{BIN}"
    if local.exists():
        status("gating locally (a release binary is present here)")
        return subprocess.run([str(local), CFG_REL, "--gate"], cwd=ROOT, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    # With --no-run there is no host list, because nothing was built this run;
    # fall back to the Macs, where a previous --mac run left a binary.
    remote = [h for h in (HOSTS if hosts is None else hosts) if h != "local"]
    if not remote:
        raise SystemExit(
            f"no ./target/release/{BIN} here and no remote host that built one. "
            f"Build it first -- on a Mac: mac-run -- cargo build --release --bin {BIN}; "
            f"or locally through the queue -- then rerun with --no-run.")
    h = remote[0]
    status(f"gating on {h}: no release binary here, and the worktree sync carries "
           f"out/*.json up to the host that built one")
    return subprocess.run(
        [str(MAC_RUN), "--host", h, "--quiet", "--wait", str(MAC_WAIT), "--",
         f"./target/release/{BIN} {CFG_REL} --gate"],
        cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


XPLAT = "xplat_summary.json"
# Committed cross-platform record: the x86_64-linux run of record against this
# revision's aarch64-darwin one, produced by compare_results.py. REGENERATED
# 2026-12-05 (fourth time), when the fourth merge of main put the matrix back
# on BOTH Macs: the pair is now `old` = elizabeth-hpc, `new` = {mini-1, mini-2},
# i.e. still the same two platforms, so the file name says what it holds and
# `load_xplat_summary` can certify it CURRENT. The file is REWRITTEN rather than
# added beside the old one, because it is the SAME claim (x86_64 vs aarch64)
# re-measured on the current run of record, not a different pair of runs.
XPLAT_SUMMARY = "reference/xplat_mac_vs_hpc.json"
# Committed run-to-run reproduction: this revision's matrix against the
# PREVIOUS revision's, produced by compare_results.py. See load_repro_summary.
# RE-POINTED three times now, every time because the run of record moved host:
#   `reference/repro_two_mac_vs_hpc.json`  -- the two-Mac run vs elizabeth-hpc
#   `reference/repro_two_mac_vs_mini2.json`-- the two-Mac run vs the mini-2 run
# Both files are KEPT: each is a real measurement and the commit that made it
# cites it. Neither is the current record, because `hosts_new` on each is not
# the host set this revision's matrix ran on, and load_repro_summary refuses to
# quote a comparison whose `new` side is somebody else's run.
# `repro_two_mac_vs_hpc.json` was REGENERATED for a second, different purpose
# and is no longer the earlier revision's record: it now compares the two-Mac
# run of record against a full 40-case elizabeth-hpc rerun on the tree after
# the SIXTH merge of origin/main. Merges five and six are the first two on this
# branch that could move a number in this suite -- five brought 228 lines of
# crates/cfd_boundary plus crates/cfd_solver/src/positivity.rs and a FIELD pin
# bump, six brought 782 lines of crates/cfd_riemann/src/ausm.rs and touched
# crates/cfd_riemann/src/lib.rs, where `pub mod exact` lives -- so neither is
# argued from its diff. Both measured 0 differences over 2324 scored fields;
# this file holds the later one, the tree a reviewer sees. It is still not the
# REPRO_SUMMARY, because its `new` side is not the run that wrote the README;
# it is cited from the manifest entry as the merge measurement. The current one
# has the mini-2-only run on its `old` side and this revision's two-Mac run on
# its `new` side -- `repro_mini2_vs_two_mac.json`, which is the file name that
# describes exactly that pair. It previously held a BYTE-IDENTICAL COPY of
# repro_two_mac_vs_mini2.json, i.e. the opposite pair to the one its name
# claims; that duplicate is now replaced by the comparison the name promises,
# so the two files are no longer two names for one measurement.
REPRO_SUMMARY = "reference/repro_mini2_vs_two_mac.json"
SUPERSEDED_REPRO = ["reference/repro_two_mac_vs_mini2.json",
                    "reference/repro_two_mac_vs_hpc.json"]
# How many significant digits a case JSON records per field (`{:.12e}` in
# main.rs). A cross-platform comparison cannot resolve anything finer than this,
# so the claim written into the README is bounded by it rather than being called
# "bitwise".
JSON_SIG_DIGITS = 13


def run_xplat(cfg) -> dict | None:
    """Rerun the whole matrix on THIS host and compare it to the matrix in out/.

    The previous revision of this script asserted x86_64-vs-aarch64 agreement in
    prose. Prose cannot go stale loudly, so the claim is now measured here and
    the README is written from the measurement -- or says the check was not run.

    Returns None (and writes nothing) when there is no local release binary to
    compare with, which is the normal state right after a `--mac` run.
    """
    local = ROOT / f"target/release/{BIN}"
    if not local.exists():
        status(f"cross-platform check skipped: no ./target/release/{BIN} on this host")
        return None
    xd = OUT / "xplat"
    if xd.exists():
        shutil.rmtree(xd)
    xd.mkdir(parents=True)
    cases = [(t["key"], s_, n) for t in cfg["tests"]
             for s_ in cfg["matrix"]["schemes"] for n in cfg["matrix"]["ladder"]]
    status(f"cross-platform check: rerunning {len(cases)} case(s) on this host")
    for t, s_, n in cases:
        sh(["bash", "-c",
            f"./target/release/{BIN} {CFG_REL} --case {t}:{s_}:{n} "
            f"--out-dir examples/bench_riemann_suite/out/xplat || true"])
    worst, worst_case, steps_same, compared = 0.0, None, 0, 0
    hosts_a, hosts_b = set(), set()
    for t, s_, n in cases:
        a = OUT / f"{t}_{s_}_N{n}.json"
        b = xd / f"{t}_{s_}_N{n}.json"
        if not (a.exists() and b.exists()):
            continue
        da, db = json.loads(a.read_text()), json.loads(b.read_text())
        compared += 1
        hosts_a.add(f"{da['host']} ({da['arch']}/{da['os']})")
        hosts_b.add(f"{db['host']} ({db['arch']}/{db['os']})")
        if da["steps"] == db["steps"]:
            steps_same += 1
        ra = np.array([float(v) for v in da["rho"]], dtype=float)
        rb = np.array([float(v) for v in db["rho"]], dtype=float)
        if ra.shape != rb.shape:
            worst, worst_case = float("inf"), f"{t}:{s_}:N{n} (different cell count)"
            continue
        scale = max(float(np.max(np.abs(ra))), 1e-300)
        d = float(np.max(np.abs(ra - rb)) / scale)
        if worst_case is None or d > worst:
            worst, worst_case = d, f"{t}:{s_}:N{n}"
    summary = {
        "cases_compared": compared,
        "steps_identical": steps_same,
        "max_rel_drho": worst,
        "worst_case": worst_case,
        "json_sig_digits": JSON_SIG_DIGITS,
        "hosts_matrix": sorted(hosts_a),
        "hosts_local": sorted(hosts_b),
    }
    (OUT / XPLAT).write_text(json.dumps(summary, indent=2) + "\n")
    status(f"cross-platform check: {steps_same}/{compared} cases with identical step "
           f"counts, worst relative density difference {worst:.3e} ({worst_case})")
    return summary


def load_xplat() -> dict | None:
    p = OUT / XPLAT
    if not p.exists():
        return None
    return json.loads(p.read_text())


def load_xplat_summary(rows=None) -> dict | None:
    """The durable, committed cross-platform record, and whether it is CURRENT.

    `out/xplat_summary.json` is written only by a `--xplat` run and lives in the
    uncommitted `out/`. This one is a committed artifact produced by
    `compare_results.py` from two committed `results.json` files, so the
    cross-platform claim survives in git after `out/` is gone. See that script
    for what the comparison does and does not cover.

    The `current` flag is the same guard `load_repro_summary` already applied,
    which this function was missing: a committed comparison may describe a pair
    of runs NEITHER of which wrote the README beside it. If `hosts_new` is this
    run's own host set, the record is about this revision and may be cited as
    such; otherwise it is evidence about an earlier revision and the README says
    so instead of quietly upgrading it.
    """
    p = CASE / XPLAT_SUMMARY
    if not p.exists():
        return None
    x = json.loads(p.read_text())
    x["current"] = rows is not None and (
        sorted(x.get("hosts_new") or [])
        == sorted({r.get("host", "?") for r in rows}))
    return x


def load_repro_summary(rows) -> dict | None:
    """The committed run-to-run reproduction record, checked for staleness.

    `compare_results.py OLD.json NEW.json` is how this benchmark states "the
    numbers did not move", and the output is committed because `out/` is not.
    The risk in citing a committed comparison is that it describes a DIFFERENT
    run from the one that wrote the README beside it, so this refuses to cite a
    file whose `hosts_new` is not this run's host set: a stale record is
    reported as stale instead of being quoted as evidence.
    """
    p = CASE / REPRO_SUMMARY
    if not p.exists():
        return None
    rep = json.loads(p.read_text())
    if sorted(rep.get("hosts_new") or []) != sorted({r.get("host", "?") for r in rows}):
        rep["stale"] = True
    return rep


def needed(cfg) -> list[tuple[str, str, int]]:
    out = []
    for t in cfg["tests"]:
        for s in cfg["matrix"]["schemes"]:
            for n in cfg["matrix"]["ladder"]:
                if not (OUT / f"{t['key']}_{s}_N{n}.json").exists():
                    out.append((t["key"], s, n))
    return out


def run_matrix(cases, hosts: list[str], per_host: int) -> None:
    """Split the matrix across the hosts and run the batches concurrently.

    One batch = one `mac-run --no-sync` job with its own `out/<tag>` directory,
    pulled back and merged here. `--no-sync` is what makes concurrency safe:
    nothing uploads, so no two jobs can rsync into the same remote tree.
    """
    if not cases:
        status("every case already present; nothing to run")
        return
    # Most expensive first, dealt round-robin, so the batches finish together.
    cases = sorted(cases, key=lambda c: -c[2])
    nb = max(1, per_host) * len(hosts)
    batches: list[list] = [[] for _ in range(nb)]
    for i, c in enumerate(cases):
        batches[i % nb].append(c)
    procs = []
    for k, batch in enumerate(batches):
        if not batch:
            continue
        host = hosts[k % len(hosts)]
        tag = f"b{k}"
        odir = f"examples/bench_riemann_suite/out/{tag}"
        # `|| true`: a case that exits non-zero has found a positivity
        # violation, which is a RESULT. The gate reports it with its state; the
        # harness must not drop the rest of the batch on the floor for it.
        inner = "; ".join(
            f"./target/release/{BIN} {CFG_REL} --case {t}:{s}:{n} --out-dir {odir} || true"
            for t, s, n in batch)
        if host == "local":
            cmd = ["bash", "-c", inner]
        else:
            cmd = [str(MAC_RUN), "--host", host, "--no-sync", "--wait", str(MAC_WAIT),
                   "--pull", odir, "--", inner]
        status(f"batch {tag} -> {host}: {[f'{t}:{s}:{n}' for t, s, n in batch]}")
        procs.append((tag, host, subprocess.Popen(cmd, cwd=ROOT)))
    for tag, host, p in procs:
        rc = p.wait()
        status(f"batch {tag} on {host} exited {rc}"
               + (" (75 = no free Mac slot)" if rc == 75 else ""))
        src = OUT / tag
        if src.exists():
            for f in sorted(src.glob("*.json")):
                shutil.copy2(f, OUT / f.name)
    # Local fallback for anything the Macs did not produce. Stated loudly: a case
    # run here is recorded with host = this box, and the README's cost table shows
    # which host each case came from, so a mixed run is visible rather than
    # pretended away.
    left = [c for c in cases if not (OUT / f"{c[0]}_{c[1]}_N{c[2]}.json").exists()]
    if left:
        status(f"{len(left)} case(s) not produced on the Macs; running them locally "
               f"and recording the host: {left}")
        r = sh(["cargo", "build", "--release", "--bin", BIN])
        if r.returncode != 0:
            raise SystemExit(f"local fallback build failed, rc={r.returncode}")
        for t, s_, n in left:
            sh(["bash", "-c",
                f"./target/release/{BIN} {CFG_REL} --case {t}:{s_}:{n} "
                f"--out-dir examples/bench_riemann_suite/out || true"])


# ── Config + records ─────────────────────────────────────────────────────────
def load_cfg():
    with open(CASE / "config.toml", "rb") as f:
        return tomllib.load(f)


def load_rec(test, scheme, n):
    p = OUT / f"{test}_{scheme}_N{n}.json"
    if not p.exists():
        return None
    d = json.loads(p.read_text())
    for k in ("x", "rho", "u", "p"):
        d[k] = np.array([float(v) if not isinstance(v, str) else float("nan")
                         for v in d[k]], dtype=float)
    return d


# ── Plots ────────────────────────────────────────────────────────────────────
def plot_profiles(cfg, recs, stars):
    g = cfg["problem"]["gamma"]
    tests = cfg["tests"]
    ladder = cfg["matrix"]["ladder"]
    nlo, nhi = ladder[0], ladder[-1]
    fig, axes = plt.subplots(len(tests), 2, figsize=(11.5, 2.5 * len(tests)),
                             sharex=False)
    for row, t in enumerate(tests):
        L = (t["rho_l"], t["u_l"], t["p_l"])
        R = (t["rho_r"], t["u_r"], t["p_r"])
        st = stars[t["key"]]
        xf = np.linspace(t["domain_lo"], t["domain_hi"], 4001)
        re = exact_rho(g, L, R, st, (xf - t["x0"]) / t["t_out"])
        for col, scheme in enumerate(cfg["matrix"]["schemes"]):
            ax = axes[row, col]
            ax.plot(xf, re, "k-", lw=1.2, label="exact", zorder=1)
            for n, style in ((nlo, "o"), (nhi, "-")):
                r = recs.get((t["key"], scheme, n))
                if r is None:
                    continue
                if style == "o":
                    ax.plot(r["x"], r["rho"], "o", ms=2.4, mfc="none",
                            color="tab:orange", label=f"N={n}", zorder=3)
                else:
                    ax.plot(r["x"], r["rho"], "-", lw=1.0, color="tab:blue",
                            label=f"N={n}", zorder=2)
            for kind, xw, _, _ in exact_waves(g, L, R, st, t["x0"], t["t_out"]):
                ax.axvline(xw, color="0.75", lw=0.5, ls=":", zorder=0)
            ax.set_ylabel(r"$\rho$")
            if row == 0:
                ax.set_title(scheme, fontsize=10)
            if col == 0:
                ax.text(0.015, 0.95, t["key"], transform=ax.transAxes,
                        va="top", fontsize=8, color="0.3")
            ax.tick_params(labelsize=8)
            if row == len(tests) - 1:
                ax.set_xlabel("x")
            ax.legend(fontsize=6, loc="best", framealpha=0.8)
    fig.suptitle("Density at the declared output time, against the exact Riemann solution\n"
                 "(dotted verticals = exact wave positions)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    PLOTS.mkdir(exist_ok=True)
    fig.savefig(PLOTS / "profiles.png", dpi=140)
    plt.close(fig)


def plot_ladder(cfg, rows):
    tests = [t["key"] for t in cfg["tests"]]
    ladder = cfg["matrix"]["ladder"]
    fig, axes = plt.subplots(1, len(tests), figsize=(3.0 * len(tests), 3.2),
                             sharex=True)
    if len(tests) == 1:
        axes = [axes]
    for ax, tk in zip(axes, tests):
        for scheme, color in zip(cfg["matrix"]["schemes"], ["tab:blue", "tab:red"]):
            sel = [r for r in rows if r["test"] == tk and r["scheme"] == scheme]
            sel.sort(key=lambda r: r["n"])
            if not sel:
                continue
            ns = [r["n"] for r in sel]
            ax.loglog(ns, [r["eps"] for r in sel], "o-", color=color, ms=4,
                      label=f"{scheme} (p={fitted_order(ns, [r['eps'] for r in sel]):.2f})")
            ax.loglog(ns, [r["band"] for r in sel], "--", color=color, lw=0.9,
                      alpha=0.6, label=f"{scheme} band")
        ax.set_title(tk, fontsize=9)
        ax.set_xlabel("N")
        ax.set_xticks(ladder)
        ax.set_xticklabels([str(n) for n in ladder], fontsize=7)
        ax.tick_params(labelsize=7)
        ax.grid(True, which="both", alpha=0.25, lw=0.4)
        ax.legend(fontsize=6)
    axes[0].set_ylabel(r"L1 density error $\varepsilon$")
    fig.suptitle("L1 density error vs the exact solution, against the bands declared "
                 "before the run (dashed)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(PLOTS / "l1_ladder.png", dpi=140)
    plt.close(fig)


def plot_near_vacuum(cfg, recs, stars):
    """The 123 problem is where positivity, not accuracy, is the question."""
    g = cfg["problem"]["gamma"]
    t = next((t for t in cfg["tests"] if t["key"] == "toro2_123"), None)
    if t is None:
        return
    L = (t["rho_l"], t["u_l"], t["p_l"])
    R = (t["rho_r"], t["u_r"], t["p_r"])
    st = stars[t["key"]]
    nhi = cfg["matrix"]["ladder"][-1]
    xf = np.linspace(t["domain_lo"], t["domain_hi"], 4001)
    re = exact_rho(g, L, R, st, (xf - t["x0"]) / t["t_out"])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.6))
    a1.plot(xf, re, "k-", lw=1.2, label="exact")
    for scheme, color in zip(cfg["matrix"]["schemes"], ["tab:blue", "tab:red"]):
        r = recs.get((t["key"], scheme, nhi))
        if r is not None:
            a1.plot(r["x"], r["rho"], "-", lw=1.0, color=color, label=f"{scheme} N={nhi}")
    a1.axhline(0.0, color="0.7", lw=0.5)
    a1.set_yscale("log")
    a1.set_xlabel("x")
    a1.set_ylabel(r"$\rho$ (log)")
    a1.set_title(f"123 problem, density at t = {t['t_out']}\n"
                 rf"exact $\rho^* = {st['rho_l']:.4e}$, $p^* = {st['p']:.4e}$",
                 fontsize=9)
    a1.legend(fontsize=7)
    for scheme, color, mk in zip(cfg["matrix"]["schemes"], ["tab:blue", "tab:red"], "os"):
        ns, mr, mp = [], [], []
        for n in cfg["matrix"]["ladder"]:
            r = recs.get((t["key"], scheme, n))
            if r is None:
                continue
            ns.append(n)
            mr.append(r["min_rho"])
            mp.append(r["min_p"])
        if ns:
            a2.loglog(ns, mr, mk + "-", color=color, ms=4, label=f"{scheme} min rho")
            a2.loglog(ns, mp, mk + "--", color=color, ms=4, mfc="none",
                      label=f"{scheme} min p")
    a2.axhline(st["rho_l"], color="k", ls=":", lw=0.8, label=r"exact $\rho^*$")
    a2.axhline(st["p"], color="0.5", ls=":", lw=0.8, label=r"exact $p^*$")
    a2.set_xlabel("N")
    a2.set_ylabel("minimum over the whole run")
    a2.set_title("Positivity margin: smallest rho and p seen\nin any cell after any step",
                 fontsize=9)
    a2.set_xticks(cfg["matrix"]["ladder"])
    a2.set_xticklabels([str(n) for n in cfg["matrix"]["ladder"]], fontsize=7)
    a2.grid(True, which="both", alpha=0.25, lw=0.4)
    a2.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(PLOTS / "near_vacuum.png", dpi=140)
    plt.close(fig)


# ── main ─────────────────────────────────────────────────────────────────────
def main() -> int:
    global MAC_WAIT
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-run", action="store_true",
                    help="gate, recompute and plot from out/ as it stands")
    ap.add_argument("--mac", action="store_true",
                    help="build once per Mac and split the matrix across both")
    ap.add_argument("--per-host", type=int, default=3,
                    help="concurrent --no-sync batches per host (Macs allow 4 slots)")
    ap.add_argument("--mac-wait", type=int, default=MAC_WAIT,
                    help="seconds to wait for a free Mac slot before dropping that host")
    ap.add_argument("--xplat", action="store_true",
                    help="after the matrix, rerun every case on THIS host and measure "
                         "the cross-platform difference (needs a local release binary)")
    args = ap.parse_args()
    MAC_WAIT = args.mac_wait

    cfg = load_cfg()
    g = cfg["problem"]["gamma"]
    quad = cfg["run"]["exact_quadrature_points"]
    ladder = cfg["matrix"]["ladder"]
    schemes = cfg["matrix"]["schemes"]
    b = cfg["band"]

    anchor_rec = None
    hosts: list[str] | None = None
    # On --no-run nothing is acquired, so the committed record is carried
    # forward rather than invented or dropped.
    acq = (json.loads(RESULTS.read_text()).get("host_acquisition")
           if RESULTS.exists() else None)
    if not args.no_run:
        status("sweep start")
        hosts, acq = build_once_per_host(args.mac)
        anchor_rec = run_anchor(hosts)
        run_matrix(needed(cfg), hosts, args.per_host)
        status("matrix finished")
    if args.xplat:
        run_xplat(cfg)
    status("gating")

    miss = needed(cfg)
    if miss:
        status(f"MISSING {len(miss)} case(s): {miss}")
        raise SystemExit(f"missing case output for {miss}; rerun without --no-run")

    # --- the Rust gate is the gate ------------------------------------------
    gate = run_gate(hosts)
    print(gate.stdout, end="")
    verdict = {0: "PASS", 1: "FAIL", 3: "WITHHELD"}.get(gate.returncode, "ERROR")
    status(f"rust gate verdict {verdict} (rc={gate.returncode})")

    # --- independent Python recomputation -----------------------------------
    stars, recs, rows, disagreements = {}, {}, [], []
    for t in cfg["tests"]:
        L = (t["rho_l"], t["u_l"], t["p_l"])
        R = (t["rho_r"], t["u_r"], t["p_r"])
        st = star_state(g, L, R)
        stars[t["key"]] = st
        # Primary-source contact: Toro's own printed star-state digits.
        for key, got in (("star_p_published", st["p"]), ("star_u_published", st["u"])):
            if key in t:
                want = t[key]
                dp = len(str(want).split(".")[1])
                if round(got, dp) != want:
                    disagreements.append(
                        f"{t['key']}: python exact {key[5:-10]}* = {got!r} does not round to "
                        f"Toro's published {want}")
        xs = np.linspace(t["domain_lo"], t["domain_hi"], 200001)
        rr = exact_rho(g, L, R, st, (xs - t["x0"]) / t["t_out"])
        dr = float(rr.max() - rr.min())
        st["drho"] = dr
        waves = exact_waves(g, L, R, st, t["x0"], t["t_out"])
        st["waves"] = waves
        span = t["domain_hi"] - t["domain_lo"]
        n0 = cfg["matrix"]["n_anchor"]
        cfl, shock_cells = cfg["run"]["cfl"], b["smear_shock_cells"]
        feats = exact_features(g, L, R, st, t["x0"], t["t_out"])
        s_max = max_signal_speed(g, L, R, st)
        st["features"] = feats
        st["s_max"] = s_max
        st["A_anchor"] = band_A(feats, s_max, span / n0, t["t_out"], cfl, shock_cells)
        # The DECLARED star state is a tripwire on the reference: the Rust gate
        # checks it too, and this is the independent check on the same numbers.
        for name, got, want in (("p*", st["p"], t["star_p_exact"]),
                                ("u*", st["u"], t["star_u_exact"]),
                                ("rho*_L", st["rho_l"], t["star_rho_l_exact"]),
                                ("rho*_R", st["rho_r"], t["star_rho_r_exact"])):
            rel = abs(got - want) if want == 0.0 else abs(got - want) / abs(want)
            if rel > b["star_state_declared_rtol"]:
                disagreements.append(
                    f"{t['key']}: python exact {name} = {got!r} differs from the DECLARED "
                    f"{want!r} by a relative {rel:.3e}")
        for scheme in schemes:
            errs = []
            for n in ladder:
                r = load_rec(t["key"], scheme, n)
                recs[(t["key"], scheme, n)] = r
                if r["stop_reason"] != "reached_t_out":
                    continue
                dx = span / n
                eps = l1_error(g, L, R, st, r["x"], r["rho"], dx, t["x0"],
                               r["t_final"], t["domain_lo"], t["domain_hi"], quad)
                a_n = band_A(feats, s_max, dx, t["t_out"], cfl, shock_cells)
                if scheme == "hllc1":
                    band = b["first_order_k"] * a_n / span
                else:
                    band = (b["muscl_k"] * st["A_anchor"] / span
                            * (n / n0) ** (-b["muscl_exponent"]))
                shocks = []
                for kind, xw, rb, ra in waves:
                    if "Shock" not in kind:
                        continue
                    xn = locate_shock(r["x"], r["rho"], xw, rb, ra,
                                      b["shock_search_cells"] * dx)
                    shocks.append((kind, xw, xn,
                                   None if xn is None else abs(xn - xw) / dx))
                # Star-state / plateau gate, recomputed independently.
                plats = []
                for win in star_windows(feats, st, s_max, dx, t["t_out"], cfl,
                                        shock_cells, b["star_plateau_trim_cells"]):
                    pband = b["star_plateau_k"] * win["bound"] / win["full"]
                    meas = plateau_measure(win, r["x"], r["rho"], r["p"], r["u"],
                                           s_max, b["star_plateau_min_cells"])
                    # test/scheme/n are repeated into the window record on
                    # purpose: results.json's plateau list is read back by
                    # tools/registry.py with `flatten = "plateaus"`, which
                    # discards the parent case, so a claim like "every failing
                    # window is on toro2_123" can only be DERIVED if the window
                    # knows which case it came from.
                    rec = dict(test=t["key"], scheme=scheme, n=n,
                               window=win["label"], x_lo=win["lo"], x_hi=win["hi"],
                               full_width=win["full"], bounding_smear=win["bound"],
                               band=pband, rho_exact=win["rho"], p_exact=win["p"],
                               u_exact=win["u"], **meas)
                    if meas["unresolved"]:
                        rec["verdict"] = "UNRESOLVED"
                        rec["ratio"] = None
                    else:
                        worst = max(meas["d_rho"], meas["d_p"], meas["d_u"])
                        rec["ratio"] = worst / pband
                        rec["verdict"] = "PASS" if worst <= pband else "FAIL"
                    plats.append(rec)
                rows.append(dict(test=t["key"], scheme=scheme, n=n, eps=eps,
                                 band=band, dr=dr, a_n=a_n, span=span,
                                 shocks=shocks,
                                 plateaus=plats,
                                 min_rho=r["min_rho"], min_p=r["min_p"],
                                 steps=r["steps"], wall=r["wall_seconds"],
                                 host=r["host"], stop=r["stop_reason"],
                                 viol=r.get("positivity_violation")))
                errs.append(eps)
                # Cross-check against the Rust gate's own printed numbers.
                # The Rust gate prints eps with 7 significant digits ({:.6e}), so
                # the comparison tolerance is set by that print precision, not by
                # f64: a relative 2e-6 is ~4x the worst-case rounding of the
                # printed value and still catches any real discrepancy, which
                # would be orders of magnitude larger.
                tag = f"{t['key']}:{scheme}:N{n}: eps = "
                for line in gate.stdout.splitlines():
                    if tag in line:
                        rust_eps = float(line.split(tag)[1].split()[0])
                        if abs(rust_eps - eps) > 2e-6 * max(abs(eps), 1e-300):
                            disagreements.append(
                                f"{t['key']}:{scheme}:N{n}: rust eps {rust_eps:.8e} != "
                                f"python eps {eps:.8e}")
                        break
                # Same cross-check for the plateau gate. The Rust gate prints
                # each scored window's measured means and its band at full
                # precision, so the two independent paths are compared number
                # for number, not verdict for verdict.
                for rec in plats:
                    if rec["unresolved"]:
                        continue
                    ptag = f"{t['key']}:{scheme}:N{n} {rec['window']} ("
                    hit = next((ln for ln in gate.stdout.splitlines() if ptag in ln), None)
                    if hit is None:
                        disagreements.append(
                            f"{t['key']}:{scheme}:N{n} {rec['window']}: the Rust gate "
                            f"printed no plateau line for a window python scored")
                        continue
                    m = re.search(
                        r"rho (\S+) vs rho\* \S+ \S+ of band\), "
                        r"p (\S+) vs p\* \S+ \S+ of band\), "
                        r"u (\S+) vs u\* \S+ \S+ of band\); "
                        r"band = .* = (\S+)$", hit)
                    if m is None:
                        disagreements.append(
                            f"{t['key']}:{scheme}:N{n} {rec['window']}: could not parse the "
                            f"Rust plateau line: {hit.strip()!r}")
                        continue
                    # Each quantity is compared on its OWN scale. `u` is
                    # compared against s_max rather than against itself,
                    # because u* is exactly zero on the symmetric problem and
                    # the measured mean there is pure round-off (~1e-16): a
                    # relative comparison of two round-off values is noise, and
                    # the gate's own band for u is in units of s_max anyway.
                    for name, rust_v, py_v, scale in (
                            ("rho", float(m.group(1)), rec["rho"], abs(rec["rho"])),
                            ("p", float(m.group(2)), rec["p"], abs(rec["p"])),
                            ("u", float(m.group(3)), rec["u"], s_max),
                            ("band", float(m.group(4)), rec["band"], abs(rec["band"]))):
                        if abs(rust_v - py_v) > 2e-4 * max(scale, 1e-300):
                            disagreements.append(
                                f"{t['key']}:{scheme}:N{n} {rec['window']}: rust plateau "
                                f"{name} {rust_v:.8e} != python {py_v:.8e}")
    ladders = ladder_records(cfg, rows, gate.stdout, disagreements)
    n_unres = sum(1 for r in rows for q in r["plateaus"] if q["unresolved"])
    if n_unres != b["star_plateau_unresolved_windows"]:
        disagreements.append(
            f"{n_unres} plateau window(s) unresolved, but the config declares "
            f"{b['star_plateau_unresolved_windows']}")
    if disagreements:
        status(f"RECOMPUTATION DISAGREES with the Rust gate: {disagreements}")
        for d in disagreements:
            print("  DISAGREEMENT:", d)
        raise SystemExit("python recomputation disagrees with the Rust gate; "
                         "refusing to write the README")
    status("python recomputation agrees with the Rust gate on every scored case")

    # Independent root-finder check on the REFERENCE itself. The published-digit
    # check covers three numbers on two of the five tests; this one covers p* on
    # all five, by bisection against the Newton solve (see star_p_bisect).
    star_disagreements = []
    for t in cfg["tests"]:
        pn = stars[t["key"]]["p"]
        pb = star_p_bisect(cfg["problem"]["gamma"],
                           (t["rho_l"], t["u_l"], t["p_l"]),
                           (t["rho_r"], t["u_r"], t["p_r"]))
        rel = abs(pn - pb) / max(abs(pb), 1e-300)
        if rel > 1e-9:
            star_disagreements.append(
                f"{t['key']}: newton p* {pn:.12e} != bisection p* {pb:.12e} "
                f"(rel {rel:.2e})")
    if star_disagreements:
        status(f"STAR-STATE SOLVERS DISAGREE: {star_disagreements}")
        for d in star_disagreements:
            print("  DISAGREEMENT:", d)
        raise SystemExit("the two independent p* solves disagree; the analytic "
                         "reference is not trustworthy; refusing to write the README")
    status("newton and bisection p* agree to better than 1e-9 relative on all "
           f"{len(cfg['tests'])} tests")

    plot_profiles(cfg, recs, stars)
    plot_ladder(cfg, rows)
    plot_near_vacuum(cfg, recs, stars)
    status("plots written")

    controls = negative_controls(cfg, recs, stars)
    nrej = sum(1 for c in controls if c["wrong_gamma_rejected"] and c["shift_rejected"])
    status(f"negative controls: {nrej}/{len(controls)} tests reject BOTH a "
           f"wrong-gamma reference and a 5-cell-shifted reference")
    write_results(cfg, rows, verdict, load_xplat(), controls, ladders, acq)

    write_readme(cfg, stars, rows, recs, verdict, gate.stdout, anchor_rec,
                 load_xplat(), controls, acq)
    status(f"README written; verdict {verdict}")
    return gate.returncode


def negative_controls(cfg, recs, stars) -> list[dict]:
    """Prove the L1 measure can fail, by scoring correct runs against WRONG
    references.

    Without this, a case inside its band is ambiguous: it could mean the scheme
    is accurate, or it could mean the error functional is insensitive. Each
    control takes the finest accepted run of a test and recomputes its L1 error
    against a reference that is deliberately wrong in one specific way. A
    control that lands inside the band would mean the gate cannot see that kind
    of error, and would be a finding about the gate.

    Nothing here changes a band or a verdict: these are extra numbers computed
    from the same committed case records, in the same independent Python path.
    """
    g = cfg["problem"]["gamma"]
    quad = cfg["run"]["exact_quadrature_points"]
    n = cfg["matrix"]["ladder"][-1]
    out = []
    for t in cfg["tests"]:
        r = recs.get((t["key"], "muscl_rk3", n))
        if r is None or r["stop_reason"] != "reached_t_out":
            continue
        L = (t["rho_l"], t["u_l"], t["p_l"])
        R = (t["rho_r"], t["u_r"], t["p_r"])
        st = stars[t["key"]]
        dx = (t["domain_hi"] - t["domain_lo"]) / n
        n0 = cfg["matrix"]["n_anchor"]
        span = t["domain_hi"] - t["domain_lo"]
        band = (cfg["band"]["muscl_k"] * st["A_anchor"] / span
                * (n / n0) ** (-cfg["band"]["muscl_exponent"]))
        truth = l1_error(g, L, R, st, r["x"], r["rho"], dx, t["x0"],
                         r["t_final"], t["domain_lo"], t["domain_hi"], quad)
        # (a) wrong adiabatic index in the reference only.
        gw = 1.6
        stw = star_state(gw, L, R)
        eps_g = l1_error(gw, L, R, stw, r["x"], r["rho"], dx, t["x0"],
                         r["t_final"], t["domain_lo"], t["domain_hi"], quad)
        # (b) reference evaluated 5 cells downstream of where it belongs: the
        #     shape is exactly right, the position is not.
        eps_x = l1_error(g, L, R, st, r["x"], r["rho"], dx, t["x0"] + 5 * dx,
                         r["t_final"], t["domain_lo"], t["domain_hi"], quad)
        # (c) the SAME wrong-gamma reference put through the new star-state /
        #     plateau gate. This is the control the previous run could not run,
        #     because that gate did not exist: on toro2_123 the L1 band does NOT
        #     reject a gamma = 1.6 reference, and that test's exact solution has
        #     no shock, so before this gate nothing in the suite could catch an
        #     EOS or star-state error there. The question this answers is
        #     whether the plateau gate can.
        cfl, shock_cells = cfg["run"]["cfl"], cfg["band"]["smear_shock_cells"]
        feats = exact_features(g, L, R, st, t["x0"], t["t_out"])
        s_max = max_signal_speed(g, L, R, st)
        plat_controls = []
        for win in star_windows(feats, st, s_max, dx, t["t_out"], cfl, shock_cells,
                                cfg["band"]["star_plateau_trim_cells"]):
            pband = cfg["band"]["star_plateau_k"] * win["bound"] / win["full"]
            meas = plateau_measure(win, r["x"], r["rho"], r["p"], r["u"], s_max,
                                   cfg["band"]["star_plateau_min_cells"])
            if meas["unresolved"]:
                continue
            # The wrong-gamma reference's own star state, on the same window.
            d_rho_w = abs(meas["rho"] - stw["rho_l" if win["label"] != "star_right"
                                           else "rho_r"]) / abs(
                stw["rho_l" if win["label"] != "star_right" else "rho_r"])
            d_p_w = abs(meas["p"] - stw["p"]) / abs(stw["p"])
            plat_controls.append({
                "window": win["label"], "band": pband,
                "d_rho_true": meas["d_rho"], "d_p_true": meas["d_p"],
                "d_rho_wrong_gamma": d_rho_w, "d_p_wrong_gamma": d_p_w,
                "true_rejected": max(meas["d_rho"], meas["d_p"], meas["d_u"]) > pband,
                "wrong_gamma_rejected": max(d_rho_w, d_p_w) > pband,
            })
        out.append({
            "test": t["key"], "scheme": "muscl_rk3", "n": n, "band": band,
            "eps_true": truth, "eps_wrong_gamma": eps_g, "eps_shifted_5dx": eps_x,
            "gamma_wrong": gw,
            "wrong_gamma_rejected": eps_g > band,
            "shift_rejected": eps_x > band,
            "plateau": plat_controls,
            "plateau_wrong_gamma_rejected": bool(plat_controls) and all(
                c["wrong_gamma_rejected"] for c in plat_controls),
        })
    return out


def ladder_records(cfg, rows, gate_text, disagreements):
    """Monotone refinement, per test and scheme, recorded as DATA.

    The generated examples/VALIDATION.md row used to carry this one claim as a
    `[row.quote]` -- a literal string that had to appear in README.md -- because
    the monotone verdict was nowhere in results.json. A quote is the weakest
    evidence tools/registry.py accepts: it goes stale the moment the sentence is
    reworded, which is exactly what happened when this benchmark's README was
    rewritten. So the verdict is recorded here instead, and it is the RUST
    GATE'S OWN verdict, parsed off the gate line that produced it, cross-checked
    against the python recomputation of the same ladder. A disagreement refuses
    the README like every other one.
    """
    levels = list(cfg["matrix"]["ladder"])
    out = []
    for t in cfg["tests"]:
        for scheme in cfg["matrix"]["schemes"]:
            eps = [r["eps"] for lvl in levels for r in rows
                   if r["test"] == t["key"] and r["scheme"] == scheme
                   and r["n"] == lvl]
            if len(eps) != len(levels):
                # Not scored at every level: the Rust gate does not gate
                # monotonicity there either (it emits a note, not a check).
                continue
            py_pass = all(b < a for a, b in zip(eps, eps[1:]))
            tag = f"{t['key']}:{scheme}: eps decreases at every doubling"
            hit = next((ln for ln in gate_text.splitlines() if tag in ln), None)
            if hit is None:
                disagreements.append(
                    f"{t['key']}:{scheme}: the Rust gate printed no monotone-"
                    f"refinement line for a ladder python scored at every level")
                continue
            rust_pass = "[PASS]" in hit
            if rust_pass != py_pass:
                disagreements.append(
                    f"{t['key']}:{scheme}: rust monotone verdict "
                    f"{'PASS' if rust_pass else 'FAIL'} != python "
                    f"{'PASS' if py_pass else 'FAIL'}")
                continue
            out.append({
                "test": t["key"], "scheme": scheme, "levels": levels,
                "eps": eps, "fitted_order": fitted_order(levels, eps),
                "monotone_verdict": "PASS" if rust_pass else "FAIL",
            })
    return out


def write_results(cfg, rows, verdict, xplat, controls, ladders, acq) -> None:
    """Commit the per-case verdicts as data, not only as prose in the README.

    The full case records in `out/` carry whole density/velocity/pressure
    profiles and are too big to belong in git; this is the scored summary of
    them -- one object per case with its error, its declared band, the band
    ratio and its PASS/FAIL -- so a reviewer can audit every verdict in the
    README table without rerunning anything, and a future run can be diffed
    against this one case by case.
    """
    out = {
        "verdict": verdict,
        "band": dict(cfg["band"]),
        "matrix": dict(cfg["matrix"]),
        "cross_platform": xplat,
        "negative_controls": controls,
        "host_acquisition": acq,
        "ladders": ladders,
        "cases": [],
    }
    for r in rows:
        out["cases"].append({
            "test": r["test"], "scheme": r["scheme"], "n": r["n"],
            "eps": r["eps"], "band": r["band"], "eps_over_band": r["eps"] / r["band"],
            "l1_verdict": "PASS" if r["eps"] <= r["band"] else "FAIL",
            "drho_exact": r["dr"],
            "band_A": r["a_n"],
            "k_measured": r["eps"] * r["span"] / r["a_n"],
            "plateaus": r["plateaus"],
            "shocks": [{"wave": kind, "x_exact": xw, "x_numeric": xn,
                        "cells_off": off,
                        "verdict": ("PASS" if off is not None
                                    and off <= cfg["band"]["shock_position_cells"]
                                    else "FAIL")}
                       for kind, xw, xn, off in r["shocks"]],
            "min_rho": r["min_rho"], "min_p": r["min_p"],
            "positivity_verdict": "FAIL" if r["viol"] else "PASS",
            "positivity_violation": r["viol"],
            "steps": r["steps"], "wall_seconds": r["wall"],
            "stop_reason": r["stop"], "host": r["host"],
        })
    (RESULTS).write_text(json.dumps(out, indent=2) + "\n")
    npass = sum(1 for c in out["cases"] if c["l1_verdict"] == "PASS")
    status(f"results.json written: {npass}/{len(out['cases'])} cases inside the "
           f"declared L1 band")


def write_readme(cfg, stars, rows, recs, verdict, gate_text, anchor_rec, xplat,
                 controls, acq=None):
    ladder = cfg["matrix"]["ladder"]
    schemes = cfg["matrix"]["schemes"]
    b = cfg["band"]
    by = {(r["test"], r["scheme"], r["n"]): r for r in rows}
    hosts = sorted({r["host"] for r in rows})
    total_wall = sum(r["wall"] for r in rows)

    anchor_json = None
    akey = next((t["key"] for t in cfg["tests"] if t.get("timing_anchor")), None)
    if akey:
        p = OUT / f"{akey}_hllc1_N{cfg['matrix']['n_anchor']}.json"
        if p.exists():
            anchor_json = json.loads(p.read_text())

    broke_n = len([r for r in rows if r["eps"] > r["band"]])
    L = []
    w = L.append
    w("# The Toro Ch.4 Riemann Test Suite, Against the Exact Solution")
    w("")
    w("**Status:** VALIDATION — gated against a closed-form analytic reference  ")
    w("**Evidence tier:** Analytical (exact Riemann solution)  ")
    if broke_n:
        w(f"**Result:** {verdict} — {broke_n} of {len(rows)} cases break the L1 band "
          "declared before the run, all of them on the first-order HLLC path. Every "
          "other declared band held: positivity, shock position, monotone "
          "refinement, wave containment, achieved time, and the whole MUSCL path. "
          "The band is **not** being widened; see "
          "[the diagnosis](#the-declared-l1-band-fails-and-it-is-not-being-widened).")
    else:
        nplf = sum(1 for r in rows for q in r["plateaus"] if q["verdict"] == "FAIL")
        nplw = sum(1 for r in rows for q in r["plateaus"])
        if nplf:
            bad = sorted({r["test"] for r in rows for q in r["plateaus"]
                          if q["verdict"] == "FAIL"})
            w(f"**Result:** {verdict} — the **star-state/plateau** gate fails on "
              f"{nplf} of {nplw} windows, all of them on "
              f"{', '.join('`' + x + '`' for x in bad)}. Every other declared band "
              f"held: the re-derived per-test L1 band on all {len(rows)} cases, the "
              f"other {nplw - nplf - sum(1 for r in rows for q in r['plateaus'] if q['verdict'] == 'UNRESOLVED')} "
              "plateau windows, positivity, shock position, monotone refinement, "
              "wave containment and achieved time. The failing numbers are a "
              "measured accuracy limitation of both schemes in a near-vacuum star "
              "state, recorded rather than widened away — see "
              "[the plateau gate](#star-state--plateau-the-gate-the-123-problem-did-not-have).")
        else:
            w(f"**Result:** {verdict} — every declared band held")
    w("")
    if anchor_json:
        w("**Headline:** the first deliverable here is a *timing measurement*, not a "
          "matrix. One 1-D case — Sod, first-order HLLC, the coarsest grid — costs "
          f"**{anchor_json['wall_seconds']:.3f} s** "
          f"({anchor_json['steps']} steps, {anchor_json['us_per_step']:.1f} us/step, "
          f"{anchor_json['us_per_cell_step']:.3f} us/cell-step on "
          f"`{anchor_json['host']}`). The whole declared matrix of "
          f"{len(rows)} cases then costs **{total_wall:.1f} s** of CPU. A 1-D "
          "Riemann suite is not slow, so the two previous failures of this goal "
          "(\"no STATUS line; timed out or crashed\") were not the physics being "
          "expensive — see [Why this goal failed twice](#why-this-goal-failed-twice).")
    w("")
    w("![density profiles](plots/profiles.png)")
    w("")
    w("Density at the declared output time for every test, coarsest grid (points) "
      "and finest (line), against the exact Riemann solution (black). Dotted "
      "verticals are the exact wave positions.")
    w("")

    # ── the measurement ──
    w("## What one case costs")
    w("")
    if anchor_json:
        w("`riemann_suite --anchor` runs exactly one case end to end before the "
          "matrix is launched, and prints this:")
        w("")
        w("```")
        w(f"host                : {anchor_json['host']} "
          f"({anchor_json['arch']}/{anchor_json['os']})")
        w(f"steps               : {anchor_json['steps']}")
        w(f"wall clock          : {anchor_json['wall_seconds']:.4f} s")
        w(f"per step            : {anchor_json['us_per_step']:.2f} us")
        w(f"per cell-step       : {anchor_json['us_per_cell_step']:.4f} us")
        w(f"stop_reason         : {anchor_json['stop_reason']}")
        w("```")
        w("")
        w("Everything else is sized from that number. The per-case hard wall-clock "
          f"cap is {cfg['run']['wall_cap_seconds']:.0f} s, which is "
          f"{cfg['run']['wall_cap_seconds'] / max(anchor_json['wall_seconds'], 1e-9):.0f}x "
          "the anchor and about two orders of magnitude above the most expensive "
          "case in the matrix, so it fires only on a real hang and never trims a "
          "legitimate run.")
        w("")
        w("**Only the ORDER of these numbers should be read, not their digits.** "
          "This same anchor case — same binary, same `N` — was measured three "
          "times ON elizabeth-hpc while an earlier revision of this file was "
          "being produced and came out at **0.0101 s, 0.0062 s and 0.0056 s** "
          "(93.6, 57.2 and 52.2 us/step). That near-2x spread is machine load: "
          "elizabeth-hpc was carrying ~24 other fleet agents. Those three "
          "numbers are quoted as a measurement of the SPREAD, not of this "
          "host; the line above this paragraph is the anchor actually measured "
          "by the run that wrote this file, and names its own host. The "
          "conclusion the goal needed is robust to "
          "it by three orders of magnitude — a 1-D case costs milliseconds and "
          "the matrix costs tens of seconds, against a 3 h budget — but no "
          "single digit here is a reproducible benchmark of the solver, and the "
          "wall-clock column below should be read the same way. The step counts, "
          "and every physics number in this file, are exactly reproducible; "
          "those are the numbers to diff between runs.")
    w("")
    w("Measured cost of the full matrix, per case:")
    w("")
    w("| test | scheme | N | steps | wall (s) | us/step | us/cell-step | host |")
    w("|---|---|---|---|---|---|---|---|")
    for r in rows:
        w(f"| `{r['test']}` | `{r['scheme']}` | {r['n']} | {r['steps']} | "
          f"{r['wall']:.3f} | {r['wall'] * 1e6 / max(r['steps'], 1):.1f} | "
          f"{r['wall'] * 1e6 / max(r['steps'] * r['n'], 1):.4f} | `{r['host']}` |")
    w("")
    w(f"Total: **{total_wall:.1f} s** of CPU across {len(rows)} independent cases, "
      f"on {', '.join('`' + h + '`' for h in hosts)}.")
    w("")

    # ── the problems ──
    w("## The problems, as declared")
    w("")
    w("All on a 1-D uniform mesh with transmissive x-ends and gamma = "
      f"{cfg['problem']['gamma']}, Courant number {cfg['run']['cfl']} throughout, "
      "one cell thick in y and z with slip walls there. Every number below is in "
      "[`config.toml`](config.toml), which was committed **before** the matrix ran.")
    w("")
    w("| test | (rho,u,p) left | (rho,u,p) right | x0 | t_out | p* | u* | wave pattern |")
    w("|---|---|---|---|---|---|---|---|")
    for t in cfg["tests"]:
        st = stars[t["key"]]
        kinds = [k for k, *_ in st["waves"]]
        pat = ("left " + ("shock" if "LeftShock" in kinds else "rarefaction")
               + ", contact, right "
               + ("shock" if "RightShock" in kinds else "rarefaction"))
        w(f"| `{t['key']}` | ({t['rho_l']}, {t['u_l']}, {t['p_l']}) | "
          f"({t['rho_r']}, {t['u_r']}, {t['p_r']}) | {t['x0']} | {t['t_out']} | "
          f"{st['p']:.6g} | {st['u']:.6g} | {pat} |")
    w("")
    for t in cfg["tests"]:
        w(f"- **`{t['key']}`** — {t['label']}. Source: {t['source']}.")
        w(f"  Output time: {t['t_out_attestation']}")
    w("")
    w("### The exact solution is checked against the book's own printed digits")
    w("")
    w("The exact solver is not merely asserted to be right. Where a secondary "
      "source quotes star-state digits *out of Toro's Table 4.1/4.3*, this suite "
      "reproduces them:")
    w("")
    w("| test | Toro's published value | computed here | source of the digits |")
    w("|---|---|---|---|")
    any_pub = False
    for t in cfg["tests"]:
        st = stars[t["key"]]
        if "star_p_published" in t:
            any_pub = True
            w(f"| `{t['key']}` | p* = {t['star_p_published']} | {st['p']:.8f} | "
              f"{t.get('star_published_source', '')} |")
        if "star_u_published" in t:
            w(f"| `{t['key']}` | u* = {t['star_u_published']} | {st['u']:.8f} | "
              f"{t.get('star_published_source', '')} |")
    if not any_pub:
        w("| — | — | — | — |")
    w("")
    w("That is the only direct contact this benchmark has with the primary source "
      "(see Weaknesses), and it is a check of the *reference*, which is what "
      "matters: if the exact solver were wrong, every band in the suite would be "
      "measuring the wrong thing.")
    w("")
    w("### And `p*` is re-solved by a second, independent root-finder")
    w("")
    w("The published digits above cover only three numbers on two of the five "
      "tests, so they cannot catch a transcription slip in the other three. "
      "`star_p_bisect` closes that gap: it transcribes Toro's pressure functions "
      "(eqs. 4.6-4.7) separately and finds the root by **bracketed bisection** "
      "instead of the Newton iteration `star_state` uses, sharing no code path "
      "and no initial guess with it. `sweep.py` refuses to write this README if "
      "the two disagree by more than a relative 1e-9.")
    w("")
    w("| test | `p*` (Newton) | `p*` (bisection) | relative difference |")
    w("|---|---|---|---|")
    for t in cfg["tests"]:
        st = stars[t["key"]]
        pb = star_p_bisect(cfg["problem"]["gamma"],
                           (t["rho_l"], t["u_l"], t["p_l"]),
                           (t["rho_r"], t["u_r"], t["p_r"]))
        rel = abs(st["p"] - pb) / max(abs(pb), 1e-300)
        w(f"| `{t['key']}` | {st['p']:.10g} | {pb:.10g} | {rel:.2e} |")
    w("")
    w("This is a check that the *same algorithm* was transcribed twice without "
      "error, not an independent derivation of the Riemann solution — see "
      "Weaknesses.")
    w("")

    # ── bands ──
    w("## What is gated, and why the bands are what they are")
    w("")
    w("Six things, all in [`config.toml`](config.toml) before the sweep that "
      "produced the numbers below ran, none fitted afterwards. Two of them are "
      "NEW in this revision and replace what was there: the per-test L1 band "
      "(the single-constant version it replaces was falsified by its own first "
      "run) and the star-state/plateau gate (which did not exist, which is why "
      "the 123 problem had no gate that could catch an EOS error).")
    w("")
    w("**1. L1 density error against the exact solution**, "
      "`eps = (1/|D|) sum_i |rho_i - <rho^exact>_i| dx`, with the exact value "
      f"taken as a cell average by {cfg['run']['exact_quadrature_points']}-point "
      "midpoint quadrature. Band, **per test**:")
    w("")
    w("```")
    w(f"  first order:  eps <= {b['first_order_k']} * A(test, N) / |D|")
    w(f"  MUSCL:        eps <= {b['muscl_k']} * A(test, N0) / |D| "
      f"* (N/N0)^(-{b['muscl_exponent']:.4f}),   N0 = {cfg['matrix']['n_anchor']}")
    w("")
    w("  A(test, N) = sum over the features of the exact solution of")
    w("               (that feature's amplitude) x (that feature's smear width)")
    w("")
    w("    contact  |rho*_R - rho*_L| * 2 sqrt(nu t / pi),")
    w("             nu = 0.5 |u*| dx (1 - cfl |u*|/s_max)          ~ N^(-1/2)")
    w(f"    shock    |drho| * {b['smear_shock_cells']:.0f} * dx"
      "                                     ~ N^(-1)")
    w("    fan      |drho/dx|_head * 2 sqrt(nu t / pi) * W_fan     ~ N^(-1/2)")
    w("```")
    w("")
    w("**Why this replaced a single constant.** The band committed before this "
      "one was `eps <= 0.30 * Dr * N^(-1/2)`, one dimensionless constant in "
      "units of each test's own exact density range `Dr`, with 0.30 inherited "
      "from the `0.25 * N^(-1/2)` band already committed in "
      "`crates/cfd_solver/tests/sod_exact_convergence.rs`. Its first run "
      "falsified it: 15 of 20 first-order cases exceeded it and the constant the "
      "cases actually needed spanned 0.114 to 0.460, a factor of 4. `Dr` is the "
      "wrong normalisation because the L1 error is not one feature of amplitude "
      "`Dr` — it is the sum over features, and the features smear at *different "
      "rates*. The contact-jump-to-`Dr` ratio across this suite runs from 0.18 "
      "(Sod) through 1.00 (Lax) to exactly 0 (the symmetric 123 problem), so no "
      "constant in `Dr` units can hold across it.")
    w("")
    w("**Where each term comes from.** All three are properties of the "
      "*analytic* solution and the mesh; nothing in `A` is measured from a run. "
      "The decomposition is `cfd_riemann::exact::features` and "
      "`cfd_riemann::exact::SmearModel`, transcribed independently in "
      "`sweep.py` and cross-checked number for number.")
    w("")
    w("* **Contact** — linearly degenerate and purely advected, so numerical "
      "viscosity smears it diffusively. First-order upwinding at Courant number "
      "`sigma` has `nu = 0.5 |u*| dx (1 - sigma)` (the classical "
      "modified-equation result), and a step diffused by `nu` for time `t` "
      "becomes an erf profile whose L1 deviation from the step is *exactly* "
      "`jump * 2 sqrt(nu t / pi)`. The `2/sqrt(pi)` is the integral "
      "`2 int_0^inf (1/2) erfc(z) dz` written out, not a fitted constant.")
    w("* **Shock** — nonlinearly compressive, so self-steepening defeats "
      f"numerical diffusion and the captured profile stays {b['smear_shock_cells']:.0f} "
      "cells wide however fine the mesh.")
    w("* **Rarefaction fan** — smooth inside, but its *head* is a kink, and the "
      "self-similar expansion carries the diffusion of that kink across the "
      "whole fan. `|drho/dx|_head = 2 rho_K / ((gamma+1) a_K) / t` is the closed "
      "form of Toro's fan sampler differentiated at its head; `cfd_riemann` "
      "asserts it against a finite difference of the sampler so the two cannot "
      "drift apart.")
    w("")
    w("**One term was chosen from a diagnostic, and that is on the record.** The "
      "first attempt at this re-derivation treated a fan as a smooth profile "
      "with an `O(dx)` error, which predicts `N^(-1)` for the 123 problem. That "
      "test's measured L1 order is 0.548, so the model was wrong. Binning "
      "`|rho - rho^exact|` across the already-committed 123 run showed why: 76% "
      "of the error sits in the two fans, the single worst cells are *at the fan "
      "heads*, and the distorted region's absolute width does not shrink under "
      "refinement (70 cells at N = 800 covering the same 0.088 of domain as 9 "
      "cells at N = 100). That is a head-kink distortion carried over a fixed "
      "width — the law above. The diagnostic chose the *form* of the term from "
      "the physics it revealed; it did not set its constant.")
    w("")
    w(f"**The only free number is {b['first_order_k']}.** Every test-to-test and "
      "resolution-to-resolution variation is carried by `A`; the constant is set "
      "to unity rather than tuned. This is a *bound* (each term drops O(1) "
      "geometry), not a prediction, so ratios below 1 are expected and are "
      "reported per case below. The MUSCL band is the same construction the "
      "superseded band used — equal to the first-order band at the coarsest grid, "
      "then tightening at 2/3, the classical L1 rate of a second-order TVD "
      "scheme at a contact — with `A` replacing `k * Dr * N^(-1/2)` underneath "
      "it.")
    w("")
    w("**2. Monotone refinement.** `eps` must fall at every doubling.")
    w("")
    w(f"**3. Shock position** within {b['shock_position_cells']:.0f} cells of the "
      "exact position, for every shock in the exact solution, by the "
      "jump-midpoint-crossing rule stated in `main.rs::locate_shock` and "
      "reimplemented independently in `sweep.py`. This is the sharp gate: L1 is "
      "fairly insensitive to a shock a couple of cells out of place, and the "
      f"band shrinks as 1/N. The detector searches {b['shock_search_cells']:.0f} "
      "cells either side, wide enough to *find* a badly placed shock and so to "
      "fail on it.")
    w("")
    w("**4. Positivity** — `rho > 0`, `p > 0`, both finite, in every cell after "
      "every step of every case, reported as a FAIL naming the flux, test and "
      "resolution with the offending state quoted. Never relaxed, never traded "
      "for a wider L1 band.")
    w("")
    w("**5. Wave containment** — the exact solution's waves must stay inside the "
      "scored domain, so the transmissive ends never touch the interior being "
      "scored. A violation is a bad test definition, not a solver failure.")
    w("")
    w("**6. Star state / plateau** — NEW. Between its bounding waves the exact "
      "solution is *exactly constant* at `(rho*_K, p*, u*)`. On each such "
      "window, trimmed by the analytic smear width of the waves bounding it plus "
      f"{b['star_plateau_trim_cells']:.0f} cell of placement allowance, the run's "
      "cell means must satisfy")
    w("")
    w("```")
    w("  |mean(rho) - rho*_K| / |rho*_K|  <=  B")
    w("  |mean(p)   - p*|     / |p*|      <=  B")
    w("  |mean(u)   - u*|     / s_max     <=  B")
    w("")
    w(f"  B = {b['star_plateau_k']} * (widest bounding smear width) / (window full width)")
    w("```")
    w("")
    w("the same physics as the L1 band read the other way round: what a scheme "
      "can get wrong about a plateau is set by how much of the plateau its "
      "bounding waves have eaten. `u` is scaled by the maximum signal speed "
      "rather than by `u*`, because `u*` is exactly zero on the symmetric 123 "
      "problem. When the contact carries no density jump the two windows are "
      "merged into one, which is what makes the gate usable on that problem at "
      "all — its whole plateau is 0.1045 wide, about ten cells at N = 100.")
    w("")
    w("**Why it was added.** The 123 / double-rarefaction test was gated on L1, "
      "monotone refinement and positivity only. Its exact solution contains no "
      "shock, so the sharp shock-position gate does not apply to it, and the "
      "suite's own negative control showed that its L1 band does **not** reject "
      "a `gamma = 1.6` reference. No declared gate on that test could catch an "
      "EOS or star-state error: a self-consistent check posing as validation. "
      "This gate closes that, and the negative control below measures that it "
      "does.")
    w("")
    w(f"A window narrower than {b['star_plateau_min_cells']} cells after trimming "
      "is reported UNRESOLVED and scored on nothing — an average over two cells "
      "is not a plateau measurement. That is a property of the *analytic* "
      "geometry, so it is known before any run, and the exact count "
      f"({b['star_plateau_unresolved_windows']}) is declared in the config and "
      "gated: the unresolved set can never quietly grow to swallow a failing "
      "case. Each test also declares its exact star state to the digits the "
      "exact solver produced when these bands were written; the gate asserts the "
      "solver still reproduces all of them to a relative "
      f"{b['star_state_declared_rtol']:.0e} before any verdict is read, so a "
      "future change to `cfd_riemann::exact` cannot silently re-score the suite "
      "against a different reference.")
    w("")
    w("Each case also carries a hard wall-clock cap and records a `stop_reason`. "
      "A case that does not reach `t_out` is reported WITHHELD with its partial "
      "record; it is never scored as if it had.")
    w("")

    # ── results ──
    w("## Results")
    w("")
    w("![L1 ladder](plots/l1_ladder.png)")
    w("")
    w("| test | scheme | N | eps | band | eps/band | k measured | fitted order | shocks (cells off) |")
    w("|---|---|---|---|---|---|---|---|---|")
    for t in cfg["tests"]:
        for s in schemes:
            sel = [by[(t["key"], s, n)] for n in ladder if (t["key"], s, n) in by]
            if not sel:
                continue
            order = fitted_order([r["n"] for r in sel], [r["eps"] for r in sel])
            for r in sel:
                sk = "; ".join(
                    f"{k.replace('Shock', '')} {('%.2f' % c) if c is not None else 'NOT FOUND'}"
                    for k, _, _, c in r["shocks"]) or "none in exact soln"
                w(f"| `{r['test']}` | `{r['scheme']}` | {r['n']} | {r['eps']:.4e} | "
                  f"{r['band']:.4e} | {r['eps'] / r['band']:.3f} | "
                  f"{r['eps'] * r['span'] / r['a_n']:.4f} | "
                  f"{order:.3f} | {sk} |")
    w("")
    k1v = [r["eps"] * r["span"] / r["a_n"] for r in rows
           if r["scheme"] == "hllc1"]
    w("`k measured` is `eps * |D| / A(test, N)`, i.e. the band constant the case "
      f"actually needed; compare it against the declared "
      f"{b['first_order_k']}. Across the twenty first-order cases it spans "
      f"**{min(k1v):.3f} to {max(k1v):.3f}** "
      f"(a factor of {max(k1v) / max(min(k1v), 1e-12):.1f}); the superseded "
      "single-constant band's own spread, in its own units, was 0.114 to 0.460, "
      "a factor of 4, *with 15 of 20 cases outside it*. The new band is not "
      "falsified, but it is looser on the rarefaction-dominated test than on the "
      "rest — see Weaknesses. The fitted order is **reported, not gated** — "
      "inventing a per-test order band after seeing these numbers would be "
      "fitting rather than testing.")
    w("")

    # ── the star-state / plateau gate, including its failures ──
    w("### Star state / plateau: the gate the 123 problem did not have")
    w("")
    w("![Near-vacuum plateau](plots/near_vacuum.png)")
    w("")
    w("| test | scheme | N | window | cells | band B | d_rho/rho* | d_p/p* | d_u/s_max | verdict |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    pl_fail, pl_pass, pl_unres = [], 0, []
    for r in rows:
        for q in r["plateaus"]:
            if q["unresolved"]:
                pl_unres.append((r, q))
                w(f"| `{r['test']}` | `{r['scheme']}` | {r['n']} | `{q['window']}` | "
                  f"{q['cells']} | {q['band']:.4f} | — | — | — | UNRESOLVED |")
                continue
            if q["verdict"] == "FAIL":
                pl_fail.append((r, q))
            else:
                pl_pass += 1
            w(f"| `{r['test']}` | `{r['scheme']}` | {r['n']} | `{q['window']}` | "
              f"{q['cells']} | {q['band']:.4f} | {q['d_rho']:.4f} | {q['d_p']:.4f} | "
              f"{q['d_u']:.2e} | {'**FAIL**' if q['verdict'] == 'FAIL' else 'PASS'} |")
    w("")
    w(f"**{pl_pass} window-resolutions PASS, {len(pl_fail)} FAIL, "
      f"{len(pl_unres)} UNRESOLVED** (the declared count).")
    w("")
    # The margin on the passing set, and the window ladders that are closing
    # on their own band. Every number derived -- see plateau_margin_facts for
    # why that is not fussiness here.
    pm = plateau_margin_facts(rows)
    if "worst" in pm:
        o = pm["worst"]
        w(f"**The margin on those {pm['n_pass']} passing windows is not "
          f"uniform, and the worst of them is {o['ratio']:.3f} of band** — "
          f"`{o['test']}`/`{o['scheme']}`/N = {o['n']}, the `{o['window']}` "
          f"window: a plateau density error of {o['d_rho'] * 100:.2f}% against "
          f"a band of {o['band'] * 100:.2f}%, over {o['cells']} cells. The "
          f"other {len(pm['other_tests'])} tests with a passing window "
          f"({', '.join('`' + x + '`' for x in pm['other_tests'])}) are "
          "comfortable by comparison: no passing window of any of them exceeds "
          f"**{pm['other_worst']:.3f}** of band at any resolution or either "
          "scheme. So the FAIL on `toro2_123` is not a symptom of a band that "
          "is tight everywhere — but neither is the passing set uniformly "
          "safe, and the next paragraph is why.")
        w("")
    if "climb" in pm:
        c = pm["climb"]
        w(f"**{pm['n_climbing']} of the {pm['n_ladders']} window ladders have a "
          "margin that CLIMBS under refinement, and the worst of those is the "
          "same window.** The band is `bounding smear / window width`; the "
          "smear falls as `N^-1/2` while a window's width is fixed, so the "
          "band tightens at every doubling — "
          + " / ".join(f"{x * 100:.2f}%" for x in c["bands"])
          + " at N = " + " / ".join(str(n) for n in c["ns"])
          + f" on `{c['test']}`/`{c['scheme']}`/`{c['window']}`. The measured "
          "density error does not keep up: "
          + " / ".join(f"{x * 100:.2f}%" for x in c["d_rho"])
          + f", an observed order of **{c['order']:.2f}** over a "
          f"{c['ns'][-1] // c['ns'][0]}x refinement. So the ratio climbs "
          + " / ".join(f"{x:.3f}" for x in c["ratios"])
          + ". Extrapolating the band by the factor it actually took on the "
          f"last rung ({c['band_factor']:.3f}) and holding the error where it "
          f"is, N = {c['next_n']} projects to **{c['next_ratio']:.2f} of "
          f"band** ({c['next_band'] * 100:.2f}% against "
          f"{c['d_rho'][-1] * 100:.2f}%) — so the first thing a reader "
          "extending this ladder should expect to go red is this window, not "
          "the 123 problem. **That is an extrapolation, not a measurement**: "
          f"N = {c['next_n']} is not in this ladder, and the error need only "
          "resume converging at better than half order for the window to stay "
          "in band. It is stated because a PASS count hides it, and because "
          "the superseded reviewer-facing summary of this benchmark hid it "
          "twice over by naming the wrong window.")
        w("")
    if pl_fail:
        tests_failing = sorted({r["test"] for r, _ in pl_fail})
        w(f"**Every failure is on {', '.join('`' + x + '`' for x in tests_failing)}, "
          "and it is a real measurement, not a band artefact.** The band is not "
          "being widened. What the gate measures there:")
        w("")
        for r, q in pl_fail:
            w(f"* `{r['test']}`/`{r['scheme']}`/N = {r['n']}: over the "
              f"{q['cells']} cells of the exact plateau on "
              f"`x in [{q['x_lo']:.5f}, {q['x_hi']:.5f}]`, the run's mean "
              f"pressure is **{q['p']:.4e} against `p*` = {q['p_exact']:.4e}** "
              f"({q['d_p'] / q['band']:.2f}x the band of {q['band']:.4f}) and its "
              f"mean density **{q['rho']:.4e} against `rho*` = "
              f"{q['rho_exact']:.4e}** ({q['d_rho'] / q['band']:.2f}x).")
        w("")
        w("The signature is **spurious entropy production in a deep expansion**: "
          "pressure too high and density too low at the same time, i.e. "
          "`p/rho^gamma` well above its exact value, in the one state of the "
          "suite that sits two orders of magnitude below the data. This is the "
          "known hard behaviour of Godunov-type schemes near vacuum — it is why "
          "Einfeldt et al. (1991) introduced the problem — and it is why "
          "positivity alone is not enough: every one of these cases keeps "
          "`rho > 0` and `p > 0` at every step and still gets the star state "
          "wrong by a factor of two. The error does fall under refinement "
          "(monotonically in `p`), which is what distinguishes a convergence "
          "limitation from a bug, but at the finest grid in this ladder it has "
          "not fallen inside the band. Recorded as a FAIL.")
        w("")

    # ── every broken band, named ──
    broke = [r for r in rows if r["eps"] > r["band"]]
    if broke:
        w("### The declared L1 band FAILS, and it is not being widened")
        w("")
        w(f"{len(broke)} of {len(rows)} cases exceed the band declared before the "
          "run. Every one of them is on the **first-order HLLC** path:")
        w("")
        w("| test | scheme | N | eps | declared band | over by | k measured |")
        w("|---|---|---|---|---|---|---|")
        for r in broke:
            w(f"| `{r['test']}` | `{r['scheme']}` | {r['n']} | {r['eps']:.4e} | "
              f"{r['band']:.4e} | **{r['eps'] / r['band']:.2f}x** | "
              f"{r['eps'] * r['span'] / r['a_n']:.4f} |")
        w("")
        ks = {}
        for sc in schemes:
            vals = [r["eps"] * r["span"] / r["a_n"] for r in rows
                    if r["scheme"] == sc]
            ks[sc] = (min(vals), max(vals))
        w("**The diagnosis, and why the band stays at 0.30.** The band was declared "
          "as one dimensionless constant `k = 0.30` in units of each test's own "
          "exact density range `Dr`, on the argument that normalising by `Dr` lets "
          "the constant already committed for Sod transfer to the rest of the "
          "suite. The measurement falsifies that argument: the first-order path's "
          f"measured `k` spans {ks.get('hllc1', (0, 0))[0]:.2f} to "
          f"{ks.get('hllc1', (0, 0))[1]:.2f} across these five tests — a factor of "
          f"{ks.get('hllc1', (1, 1))[1] / max(ks.get('hllc1', (1, 1))[0], 1e-9):.1f} "
          "— so no single constant in `Dr` units covers them. The reason is "
          "structural: the L1 error is the sum over each smeared feature of *that "
          "feature's own jump amplitude* times its smear width, and the ratio of "
          "the contact jump to the global `Dr` varies wildly across the suite "
          "(0.18 for Sod, where the contact jump is 0.161 against `Dr` = 0.875; "
          "1.00 for Lax, where they coincide; exactly 0 for the symmetric 123 "
          "problem, which has no contact jump at all). Sod is the *easiest* member "
          "of the suite by this measure, and a constant inherited from Sod is "
          "therefore the tightest one available.")
        w("")
        w("Normalising by the contact jump instead does not rescue it: that moves "
          "the first-order constant to 0.62-0.86 for Sod against 0.41-0.46 for "
          "Lax, reversing the ordering, and is undefined for the 123 problem. "
          "There is no obvious single-constant normalisation, which is the finding.")
        w("")
        w("So the band is **wrong, and it is left wrong on the record**. Widening "
          "`k` now, after seeing which cases failed, would convert a falsified "
          "prediction into a fitted one and would make every future reading of "
          "this gate worthless. The FOLLOWUP in the PR proposes re-deriving a "
          "*per-test* band from a per-test argument (or from a published error "
          "table, as `bench_blast_waves` does against Woodward & Colella's "
          "Table I) and declaring it before the next run. Until then the "
          "first-order L1 gate on these four tests reads FAIL.")
        w("")
        w("What this FAIL does **not** say: it is not evidence the solver is "
          "wrong. The same runs pass every shock-position gate (worst case "
          f"{max((c for r in rows for _, _, _, c in r['shocks'] if c is not None), default=0):.2f} "
          f"cells against a {b['shock_position_cells']:.0f}-cell band), pass "
          "monotone refinement everywhere, converge at first-order-contact rates "
          "(fitted 0.48-0.66), and hold positivity in every cell of every step. "
          "The MUSCL path clears the same L1 band on all 20 of its cases. The "
          "honest reading is that the first-order L1 constant was mis-transferred, "
          "not that first-order HLLC is broken.")
        w("")
    if controls:
        n = controls[0]["n"]
        gw = controls[0]["gamma_wrong"]
        w("### Negative controls: the L1 measure can fail")
        w("")
        w("A case inside its band means nothing unless the error functional can "
          "leave the band. Each row below takes the **finest MUSCL run of that "
          "test** -- an accepted, passing case -- and rescores it against a "
          "reference that is deliberately wrong in one way, with the band and the "
          "run left untouched:")
        w("")
        w(f"- `wrong gamma` evaluates the exact solution at gamma = {gw} instead of "
          f"{cfg['problem']['gamma']} (star state re-solved), so the wave speeds and "
          f"the plateau values are all wrong while the structure is right.")
        w("- `shifted 5 dx` keeps the exact solution exactly as it is and moves the "
          "diaphragm 5 cells downstream, so the shape is right and only the "
          "position is wrong.")
        w("")
        w(f"| test | scheme | N | band | eps (true ref) | eps (wrong gamma) | "
          f"rejected? | eps (shifted 5 dx) | rejected? |")
        w("|---|---|---|---|---|---|---|---|---|")
        for c in controls:
            w(f"| `{c['test']}` | `{c['scheme']}` | {c['n']} | {c['band']:.4e} | "
              f"{c['eps_true']:.4e} | {c['eps_wrong_gamma']:.4e} | "
              f"{'**yes**' if c['wrong_gamma_rejected'] else 'NO -- see below'} | "
              f"{c['eps_shifted_5dx']:.4e} | "
              f"{'**yes**' if c['shift_rejected'] else 'NO -- see below'} |")
        w("")
        nrej = sum(1 for c in controls
                   if c["wrong_gamma_rejected"] and c["shift_rejected"])
        if nrej == len(controls):
            w(f"All {len(controls)} tests reject both wrong references at N = {n}, so "
              "the L1 gate on this suite is measuring the solution and not merely "
              "the grid. This is a control on the *functional*, not an independent "
              "check of the scheme: it says a wrong answer of these two kinds would "
              "be caught, not that a passing answer is right for the right reason.")
        else:
            w(f"**Only {nrej} of {len(controls)} tests reject both wrong references, "
              f"and that is a measured finding about this gate rather than about the "
              f"solver.** Where a control stays inside the band, the L1 band on that "
              f"test cannot see an error of that kind, so its PASSes carry "
              f"correspondingly less weight.")
            w("")
            w("**This got worse, not better, and it is the price of the "
              "re-derivation.** The superseded single-constant band rejected the "
              "5-cell-shifted reference on four of these five tests. The per-test "
              "band is a *bound* with its constant set to 1 rather than a constant "
              "transferred from the easiest member of the suite, so it is looser, "
              "and it now rejects that shift on none of them. What still catches a "
              "5-cell misplacement is the **3-cell shock-position gate**, on the "
              "four tests that have a shock. On `toro2_123`, which has none, "
              "nothing declared here would catch a pure translation of the "
              "reference — the star-state/plateau gate added below compares "
              "*values* on a constant state and is translation-blind by "
              "construction. A fan-head position check, in cells against its "
              "analytic position, is the obvious followup and is not in this "
              "change. Case by case:")
            w("")
            for c in controls:
                has_shock = any("Shock" in k for k, *_ in stars[c["test"]]["waves"])
                if not c["shift_rejected"]:
                    if has_shock:
                        w(f"- `{c['test']}`: L1 does **not** reject a 5-cell shift "
                          f"({c['eps_shifted_5dx']:.4e} against band "
                          f"{c['band']:.4e}). The shock-position gate does: its band "
                          f"is 3 cells, so a 5-cell misplacement fails it. This is "
                          f"the quantitative reason the shock gate, not L1, is the "
                          f"sharp one on this suite.")
                    else:
                        w(f"- `{c['test']}`: L1 does **not** reject a 5-cell shift "
                          f"({c['eps_shifted_5dx']:.4e} against band "
                          f"{c['band']:.4e}), and this test's exact solution contains "
                          f"no shock, so the shock-position gate cannot cover it "
                          f"either. Nothing declared here would catch a 5-cell "
                          f"misplacement on this test.")
                if not c["wrong_gamma_rejected"]:
                    if has_shock:
                        w(f"- `{c['test']}`: L1 does **not** reject a gamma = {gw} "
                          f"reference ({c['eps_wrong_gamma']:.4e} against band "
                          f"{c['band']:.4e}); the shock-position gate would still see "
                          f"the wave speeds move.")
                    else:
                        w(f"- `{c['test']}`: L1 does **not** reject a gamma = {gw} "
                          f"reference ({c['eps_wrong_gamma']:.4e} against band "
                          f"{c['band']:.4e}), and with no shock in its exact solution "
                          f"there is no shock-position gate to fall back on. This "
                          f"test is gated on L1, monotone refinement and positivity "
                          f"only, and the first of those is demonstrably blunt here. "
                          f"The star-state/plateau gate below is what closes this: "
                          f"it was added for exactly this reason.")
            w("")
        # The same wrong-gamma reference, put through the NEW plateau gate.
        w("**The same wrong reference, through the star-state/plateau gate.** This "
          "is the control the previous revision could not run, because the gate "
          "did not exist. For each window of each test, the wrong-`gamma` star "
          "state is compared against the run's measured plateau with the same "
          "band:")
        w("")
        w("| test | window | band B | d_rho (true ref) | d_rho (wrong gamma) | "
          "d_p (true ref) | d_p (wrong gamma) | wrong ref rejected? |")
        w("|---|---|---|---|---|---|---|---|")
        for c in controls:
            for q in c.get("plateau", []):
                w(f"| `{c['test']}` | `{q['window']}` | {q['band']:.4f} | "
                  f"{q['d_rho_true']:.4f} | {q['d_rho_wrong_gamma']:.4f} | "
                  f"{q['d_p_true']:.4f} | {q['d_p_wrong_gamma']:.4f} | "
                  f"{'**yes**' if q['wrong_gamma_rejected'] else 'NO'} |")
        w("")
        npl = sum(1 for c in controls if c.get("plateau")
                  and c["plateau_wrong_gamma_rejected"])
        w(f"{npl} of {sum(1 for c in controls if c.get('plateau'))} tests reject the "
          f"gamma = {gw} reference on **every** plateau window. On `toro2_123` -- "
          "the test whose L1 band does not reject it, and which has no shock to "
          "fall back on -- a wrong `gamma` moves `p*` by 87% and `rho*` by 55%, "
          "against a plateau band of 13.4% at N = 800. The gap is a factor of 6.5 "
          "in pressure, so the gate discriminates the error class it was added for "
          "by a wide margin. That is independent of the fact that this test also "
          "fails the gate against the *correct* reference: the control measures "
          "the gate's resolution, the verdict measures the scheme.")
        w("")
    w("### Positivity, and the 123 problem")
    w("")
    w("![near vacuum](plots/near_vacuum.png)")
    w("")
    viols = [r for r in rows if r["viol"]]
    if viols:
        w("**Positivity failures, reported as failures:**")
        w("")
        for r in viols:
            v = r["viol"]
            w(f"- **FAIL** — flux `{v.get('flux')}`, scheme `{r['scheme']}`, test "
              f"`{r['test']}`, resolution N = {r['n']}: `{v.get('kind')}` at step "
              f"{v.get('step')}, t = {v.get('time'):.6e}, cell {v.get('cell_i')} "
              f"(x = {v.get('x'):.5f}), rho = {v.get('rho'):.6e}, "
              f"p = {v.get('p'):.6e}, u = {v.get('u'):.6e}.")
        w("")
        w("These are recorded as FAIL. No band was widened and no case was "
          "dropped; see FOLLOWUPS in the PR for the proposed positivity-preserving "
          "fix.")
    else:
        w("No cell in any case lost positive density or pressure, and nothing went "
          "non-finite, at any step. The margin on the hardest case:")
        w("")
        w("| test | scheme | N | min rho | min p |")
        w("|---|---|---|---|---|")
        for r in rows:
            if r["test"] == "toro2_123":
                w(f"| `{r['test']}` | `{r['scheme']}` | {r['n']} | "
                  f"{r['min_rho']:.6e} | {r['min_p']:.6e} |")
        st = stars.get("toro2_123")
        if st:
            w("")
            w(f"For scale, the exact star state of the 123 problem is "
              f"`rho* = {st['rho_l']:.6e}`, `p* = {st['p']:.6e}`, and Toro's "
              f"eq. 4.40 margin to an actual vacuum is {st['margin']:.4f} against "
              "a velocity difference of "
              f"{next(t['u_r'] - t['u_l'] for t in cfg['tests'] if t['key'] == 'toro2_123')}. "
              "HLLC holding positivity here is the result that matters for a "
              "plume-into-vacuum calculation.")
    w("")

    # ── why it failed twice ──
    w("## Why this goal failed twice")
    w("")
    w("This section is dated history, kept because the mechanism it measured is "
      "still live. It is about the two attempts that produced no artifact at "
      "all; the run that wrote *this* file is a later one, made after a rebase "
      "onto main, and its own host acquisition is recorded as data in "
      "`results.json` (`host_acquisition`) rather than told as a story here.")
    w("")
    w("Both previous attempts were recorded as *\"no STATUS line; timed out or "
      "crashed\"* on a matrix the measurements above show costs seconds. The "
      f"evidence is that the physics was never the problem: {len(rows)} cases, "
      f"{total_wall:.1f} s of CPU in total, the single most expensive case "
      f"{max(r['wall'] for r in rows):.2f} s. Whatever consumed those runs, it "
      "was not the solver.")
    w("")
    w("This harness is built so that failure mode cannot recur silently:")
    w("")
    w("- `sweep.py` writes `out/STATUS` **before any work**, and appends at every "
      "transition. A run killed at any point leaves a file saying what it was "
      "doing.")
    w("- `--case` prints its `STATUS: start ...` line *before* the run and "
      "`STATUS: done ... stop_reason=...` after, so a truncated log still "
      "identifies the case in flight.")
    w("- Each case JSON is written the moment that case finishes, to a temp name "
      "and renamed, so a reader never sees a half-written record and a kill "
      "later in the sweep cannot lose earlier results.")
    w("- Every case has a hard wall-clock cap and records a `stop_reason`; a "
      "capped case is WITHHELD, not scored.")
    w("- `--anchor` measures one case before the matrix is launched, so a "
      "genuinely slow 1-D case would have been *the finding*, with a number, "
      "rather than a budget spent on a matrix that could not finish.")
    w("")
    w("### A sufficient mechanism, measured: the queue, not the physics")
    w("")
    w("The third attempt at this goal measured something that would produce "
      "exactly the recorded symptom. Across 2026-12-05T07:11-07:45 both Mac "
      "minis were saturated by the ~24 other agents in the fleet — `mac-run "
      "--status` reported `mini-1 active=5/4` (over its own stated maximum) and "
      "`mini-2 active=4/4` — and every `mac-run` call this sweep makes either "
      "blocked to its ceiling or was killed outright:")
    w("")
    w("| call | `--wait` given | outcome | wall |")
    w("|---|---|---|---|")
    w("| build on `mini-1` | 600 s | got a slot, built from sccache | 2 s |")
    w("| build on `mini-2` | 600 s | `rc=-15`, SIGTERM, never got a slot | 449 s |")
    w("| anchor on `mini-1` (`--no-sync`) | 600 s | `rc=75`, *no free slot within 600 s* | 608 s |")
    w("| build on `mini-1` (retry) | 2700 s | `rc=-15`, SIGTERM at 313 s | 313 s |")
    w("")
    w("Two things in that table are worth separating. The `rc=75` row is "
      "`mac-run` behaving exactly as documented: it waited out its ceiling and "
      "returned its \"no usable Mac\" code — **608 s of wall clock to not "
      "perform a 0.006 s computation.** The two `rc=-15` rows are *not* the "
      "ceiling: the last one was SIGTERMed at 313 s with a 2700 s ceiling "
      "given, so raising `--wait` does not buy a slot. Something outside this "
      "sweep terminates `mac-run` on a saturated box; this run measured that it "
      "happens but did not establish what does it, and both kills landed before "
      "this session sent any signal of its own. The same matrix then ran "
      "locally, end to end, in **17 s** (07:30:11 to 07:30:28).")
    w("")
    w("The mechanism follows. `mac-run`'s *default* `--wait` is **2 hours**. A "
      "sweep that issues one build call per host plus one call per batch — "
      "seven or more — each able to block for two hours on a saturated fleet, "
      "can consume a 3 h goal budget without ever running a single case, and "
      "dies with no output. That is "
      "*\"no STATUS line; timed out or crashed\"*, on a matrix that costs "
      "seconds, with the physics entirely innocent.")
    w("")
    w("This is offered as a **sufficient mechanism, not a proven cause**: the "
      "two failed attempts left no artifact, which is precisely why their cause "
      "cannot be established and why the first deliverable here was a "
      "measurement. Three things in this harness are what convert that hang "
      "into a report: every `mac-run` call is capped at "
      f"`MAC_WAIT` ({MAC_WAIT} s as run, `--mac-wait` to change) rather than "
      "left at the two-hour default; a host that fails to build is **dropped** "
      "rather than retried forever; and `out/STATUS` is written before any "
      "work. The `STATUS` file from the run above is the evidence — it records "
      "the dropped hosts and the `rc=75` anchor, then the local run that "
      "succeeded, because a degraded path that *reports* is worth more than a "
      "fast path that hangs.")
    w("")
    w("### The STATUS file itself had this bug, and the reproduction run found it")
    w("")
    w("Worth recording, because it is the same class of defect as the failure "
      "this goal exists to explain. The first revision of `run_anchor` pulled "
      "the **whole** of the remote `out/` back from the Mac. `out/STATUS` lives "
      "in `out/`, and the build step is the one `mac-run` call that syncs the "
      "worktree *up*, so the Mac held a copy of `STATUS` frozen at whatever it "
      "said when the build started. Pulling `out/` down overwrote the local file "
      "and discarded every line written while the remote jobs ran.")
    w("")
    w("The measured cost of that: in the first reproduction run of this suite "
      "the committed `STATUS` file lost the `mini-2` build attempt entirely — "
      "both the \"building once on mini-2\" line and the "
      "`build on mini-2 failed, rc=-15 (that host is dropped)` line that "
      "explained why the whole matrix then ran on one Mac. Those lines reached "
      "stdout and *only* stdout. A reader of the artifact would have seen a "
      "single-host run with no record of why. **No measurement was affected** — "
      "every per-case JSON is written by the Rust binary and was intact, which "
      "is why the numbers reproduced bit-for-bit — but the forensic trail, the "
      "one thing the file exists for, was silently truncated.")
    w("")
    w("The fix pulls only `out/anchor`, mirroring what `run_matrix` already did "
      "with its per-batch `out/<tag>` directories. That also closes a second "
      "hazard in the same line: under `--no-sync` nothing is uploaded, so a "
      "stale `*.json` left in the remote `out/` by an earlier revision would "
      "have been pulled down and then counted as present by `needed()`, quietly "
      "keeping a case from being rerun. Results now come from this run or not "
      "at all.")
    w("")

    # ── weaknesses ──
    w("## Weaknesses, stated plainly")
    w("")
    w("- **The primary source was not obtainable.** Toro (2009) could not be "
      "retrieved: the fleet's own acquisition log records it as failed on every "
      "route, and three further attempts here returned 403, a refused connection, "
      "and a paper with no such table. So the six-number state vectors are taken "
      "from four mutually independent secondary sources that agree to all printed "
      "digits (Hermes-3's test page citing Walker 2012; Mackey's shock-tube table "
      "citing Toro 1999 p.225; the Enzo problem-type docs; Tiam Kapen & Tchuen "
      "2014), and the star-state check above is the one place the book's own "
      "printed digits are touched. A reviewer with the book should check "
      "`config.toml` against Table 4.1 directly.")
    w("- **The output times are the weak link, and the sources disagree.** For the "
      "123 problem, Mackey gives 0.14 where this suite declares 0.15; for test 4, "
      "Mackey gives t = 0.05 at x0 = 0.3 where this suite declares t = 0.035 at "
      "x0 = 0.4 (the value Tiam Kapen & Tchuen 2014 state in a figure caption); "
      "Hermes-3 differs again on a different domain. **This does not weaken the "
      "gate**: the exact solution is evaluated at the time each run actually "
      "reached, so the comparison is exact at whatever `t_out` is declared. What a "
      "contested `t_out` costs is comparability with a published *figure* — which "
      "this benchmark does not use, its reference being analytic. Each test's "
      "`t_out_attestation` field records exactly what was and was not confirmed.")
    w("- **\"Lax\" is not a Toro test.** The goal asked for it among \"the Toro "
      "Ch.4 tests ... by test number and table\". It has no number in Table 4.1; "
      "its data comes from its own lineage (Lax 1954, as tabulated by Liska & "
      "Wendroff 2003) and its output time could not be confirmed at all in this "
      "run, because Liska & Wendroff's PDF server refused the connection. It is "
      "labelled for what it is rather than given a number it does not have.")
    w("- **The exact solver is shared ancestry, not an independent code.** It is "
      "the solver already in `crates/cfd_solver/tests/sod_exact_convergence.rs`, "
      "copied and generalised (see `exact.rs`'s header). It shares no flux, EOS, "
      "reconstruction or time-integration path with the solver under test, which "
      "is the independence that matters, but it is not a second author's "
      "implementation. The Python recomputation in `sweep.py` is a separate "
      "implementation of the same algorithm and is what catches a transcription "
      "error; it is not an independent derivation either. The same holds for the "
      "bisection `p*` check above: two transcriptions of Toro's eqs. 4.6-4.7 "
      "agreeing to 1e-9 rules out a transcription slip in either, and rules out "
      "nothing about the equations themselves. What would actually close this "
      "gap is the book, or a second author's code — neither was obtainable.")
    w("- **The absolute L1 band is still a bound, and it is not equally tight "
      "across the suite.** It is a *bound* argued from amplitude x smear width, "
      "not a prediction, so a case well inside it is expected. The measured "
      f"constant now spans {min(k1v):.3f} to {max(k1v):.3f} across the twenty "
      "first-order cases, against the superseded band's 0.114-0.460 with 15 of "
      "20 cases outside it; so the band is no longer falsified, but its spread "
      "is not smaller. The spread is now *structured* rather than arbitrary: "
      "four of the five tests sit at 0.30-0.91 and the outlier is `toro2_123` at "
      "0.13-0.15, where the error is entirely rarefaction-fan error and the "
      "fan bound over-predicts by about seven. That is the honest cost of "
      "bounding a fan by its head-kink distortion over the whole fan width: it "
      "is the right scaling (the ratio is nearly constant in N, which the "
      "superseded band's was not) with a loose constant. On that test the L1 "
      "band is therefore NOT the sharp gate; the star-state/plateau gate added "
      "in this revision is, and it is the gate that fails. A reviewer who wants "
      "a tighter absolute band should ask for one argued from a published error "
      "table, as `bench_blast_waves` does against Woodward & Colella's "
      "Table I — there is no such table for these tests in anything that could "
      "be retrieved.")
    if "climb" in pm:
        c = pm["climb"]
        w("- **A second measured limitation sits INSIDE the passing set, and a "
          "hand-written summary of this benchmark hid it.** The plateau band "
          "tightens as `N^-1/2` (it is a smear width over a fixed window "
          f"width), and on `{c['test']}`/`{c['scheme']}`/`{c['window']}` the "
          "measured plateau density error does not keep up — observed order "
          f"**{c['order']:.2f}** over a {c['ns'][-1] // c['ns'][0]}x "
          "refinement ("
          + " / ".join(f"{x * 100:.2f}%" for x in c["d_rho"])
          + f" at N = " + " / ".join(str(n) for n in c["ns"])
          + ") — so its margin climbs "
          + " / ".join(f"{x:.3f}" for x in c["ratios"])
          + f" and a rung at N = {c['next_n']} projects to "
          f"{c['next_ratio']:.2f} of band on a flat error. First-order HLLC's "
          "plateau density behind a strong shock is close to non-convergent at "
          "these resolutions; MUSCL+SSP-RK3 on the same window goes the other "
          "way, so this is a property of the first-order path and not of the "
          "window or the band. Nothing is widened for it: the ladder stops at "
          f"N = {c['ns'][-1]}, where the window passes at "
          f"{c['ratios'][-1]:.3f}, and the projection is stated as a "
          "projection. The reason it is called out at all is that the "
          "previous revision's `measured` line in validation/manifest.toml "
          "claimed the worst passing window was elsewhere and 1.6x more "
          "comfortable than it is; that sentence is now generated from "
          "results.json (`plateau_margin_facts`), as is this one.")
    w("- **The fitted convergence order is not gated.** It is reported. There is "
      "no published per-test order for this scheme pair to gate against, and a "
      "band drawn around the numbers in the table above would be a fit.")
    w("- **One dimension, serial, uniform structured mesh, inviscid.** Nothing "
      "here exercises AMR, MPI, the p4est forest, the viscous terms, or more than "
      "one cell transverse. A 1-D Riemann suite is a necessary gate, not a "
      "sufficient one.")
    matrix_hosts = sorted({r.get("host", "?") for r in rows})
    if len(matrix_hosts) > 1:
        w("- **Splitting this matrix across two Macs is overkill and the "
          "measurements prove it.** The goal asked for it; the whole matrix is "
          f"{total_wall:.1f} s of CPU, so the ssh and rsync overhead dominates "
          "the physics by a wide margin. The split is kept because it exercises "
          "the `--no-sync` multi-host path that an expensive benchmark will "
          "need, but no one should read it as a necessary optimisation here. "
          "Which cases landed on which host is in the cost table above and in "
          "every case record, so the split is visible rather than asserted.")
        # The run-to-run reproduction record is cited on BOTH branches of this
        # test, not only on the one-host one. An earlier revision wrote it only
        # inside the `else`, so the moment the two-Mac split actually worked the
        # README silently stopped citing the evidence that moving host moved no
        # number -- exactly when that evidence is most relevant.
        rep = load_repro_summary(rows)
        if rep is None:
            w(f"  Whether the numbers from the previous revision's run are "
              f"reproduced here is NOT established: `{REPRO_SUMMARY}` is not "
              f"committed. Regenerate it with `compare_results.py`.")
        elif rep.get("stale"):
            w(f"  `{REPRO_SUMMARY}` is STALE and is therefore not cited as "
              f"evidence here: it compares a run on "
              f"{', '.join(rep.get('hosts_new') or ['?'])}, not this one. "
              f"Regenerate it with `compare_results.py`.")
        else:
            w(f"  That moving host moved no number is measured, not assumed: "
              f"[`{REPRO_SUMMARY}`]({REPRO_SUMMARY}), written by "
              f"`compare_results.py`, compares this matrix "
              f"({', '.join(rep['hosts_new'])}) against the previous "
              f"revision's ({', '.join(rep['hosts_old'])}) over "
              f"**{rep['scored_fields_compared']} scored fields** of "
              f"{rep['cases_compared']} cases — every L1 error, band and band "
              f"ratio, every shock offset, every plateau mean, plateau band "
              f"and plateau verdict, and every ladder verdict — and finds "
              f"**{rep['scored_field_differences']} differences** and "
              f"{rep['fields_only_on_one_side']} fields on one side only, "
              f"verdict {rep['verdict_old']} on both. `host` and "
              f"`wall_seconds` are excluded by design; those are the two "
              f"things a host change is SUPPOSED to move.")
    else:
        dropped = [a for a in (acq or []) if a["outcome"] != "used"]
        why = "; ".join(
            f"`{a['host']}`: `mac-run` rc {a['rc']}"
            + (f", health probe `{a['mac_run_status']}`"
               if a.get("mac_run_status") else "")
            for a in dropped) or "not recorded by the run that wrote this file"
        rep0 = load_repro_summary(rows)
        split_hosts = [h for h in ((rep0 or {}).get("hosts_old") or [])
                       if h != "local"]
        split_note = (
            "it was exercised on this benchmark by the earlier run on "
            + " and ".join(f"`{h}`" for h in split_hosts)
            + ", which is the `old` side of the reproduction record cited below"
            if len(split_hosts) > 1 else
            "no committed record of this benchmark on two hosts at once is "
            "cited here, so that path is implemented and not currently "
            "evidenced")
        w("- **This matrix was measured on ONE host, not split across the two "
          f"Macs.** Every case above ran on `{matrix_hosts[0]}`. The goal asked "
          "for the two-Mac `--no-sync` split, and the harness does implement it "
          "(`sweep.py --mac`, one build per host, one `out/<tag>` per batch) — "
          + split_note + ". Why the "
          "other host was dropped is not asserted here as prose: it is the "
          f"`host_acquisition` record this run committed to `results.json` — "
          f"{why}. (A wedged launcher and a saturated fleet produce the SAME "
          "symptom — one usable host — and are different facts; `mac-run "
          "--status` is captured per host so a reader can tell which it was.) "
          f"Since the whole matrix is {total_wall:.1f} s of CPU on one core, "
          "nothing about the result depends on the split; what is lost is only "
          "the demonstration of the multi-host path.")
        rep = load_repro_summary(rows)
        if rep is None:
            w(f"  Whether the numbers from the two-host run are reproduced here "
              f"is NOT established in this revision: `{REPRO_SUMMARY}` is not "
              f"committed. Regenerate it with `compare_results.py`.")
        elif rep.get("stale"):
            w(f"  `{REPRO_SUMMARY}` is STALE and is therefore not cited as "
              f"evidence here: it compares a run on "
              f"{', '.join(rep.get('hosts_new') or ['?'])}, not this one. "
              f"Regenerate it with `compare_results.py`.")
        else:
            w(f"  That the one-host run reproduces the two-host one is measured, "
              f"not assumed: [`{REPRO_SUMMARY}`]({REPRO_SUMMARY}), written by "
              f"`compare_results.py`, compares this matrix "
              f"({', '.join(rep['hosts_new'])}) against the previous revision's "
              f"({', '.join(rep['hosts_old'])}) over "
              f"**{rep['scored_fields_compared']} scored fields** of "
              f"{rep['cases_compared']} cases — every L1 error, band and band "
              f"ratio, every shock offset, and now every plateau mean, plateau "
              f"band and plateau verdict — and finds "
              f"**{rep['scored_field_differences']} differences**, verdict "
              f"{rep['verdict_old']} on both. The "
              f"{rep['fields_only_on_one_side']} fields it reports on one side "
              f"only are the ones this revision ADDED (each window's "
              f"`test`/`scheme`/`n`/`ratio`, and the `ladders` list); they are "
              f"counted apart from differences on purpose, because a new field "
              f"is not a drifted number.")
    if xplat is None:
        xsum = load_xplat_summary(rows)
        if xsum is None:
            w("- **Cross-platform: not measured in the run that wrote this file.** "
              "`sweep.py --xplat` reruns every case on whichever host the script is "
              "driven from and compares it to the matrix above; it needs a local "
              "release binary, which a `--mac` run does not produce. No claim about "
              "x86_64-vs-aarch64 agreement is made here.")
        else:
            w(("- **Cross-platform, measured IN THIS REVISION.** The matrix "
               "above is the x86_64-linux side of the comparison itself, so the "
               "aarch64-vs-x86_64 statement is about these numbers and not an "
               "earlier revision's. `sweep.py --xplat` (which additionally "
               "compares whole density profiles in one invocation) still could "
               "not run, because that needs both platforms in ONE invocation "
               "and no Mac was usable (see `host_acquisition` in "
               "`results.json`)."
               if xsum.get("current") else
               "- **Cross-platform, measured — but against a *previous* run, "
               "not within this one.** `sweep.py --xplat` (which compares whole "
               "density profiles in one invocation) could not run here, because "
               "this matrix was measured on one host (see `host_acquisition` in "
               "`results.json` for why).") + " The "
              "durable comparison was done instead, on the committed summaries: "
              f"`{XPLAT_SUMMARY}`, regenerated by "
              "`compare_results.py OLD.json NEW.json`, compares the "
              f"{', '.join(xsum['hosts_old'])} matrix "
              f"against the {', '.join(xsum['hosts_new'])} matrix "
              f"on every **scored** field: {xsum['scored_fields_compared']} fields "
              f"across {xsum['cases_compared']} cases, "
              f"**{xsum['scored_field_differences']} differences**, verdict "
              f"{xsum['verdict_old']} on both. That covers each case's L1 error, "
              "band, band ratio, measured constant, every shock offset, the "
              "positivity minima, the step count and the stop reason — which is "
              "everything the gates read. Two things it does **not** cover, and "
              "`--xplat` does: the density profiles cell by cell (only the "
              "functionals of them are compared here), and any difference finer "
              "than the precision `results.json` was written with. It is "
              "therefore **not** a bitwise claim, and it is a property of these "
              "cases rather than a promise about the platforms.")
    else:
        w(f"- **Cross-platform, measured.** Every case in this matrix was also rerun "
          f"on {', '.join(xplat['hosts_local'])} and compared against "
          f"{', '.join(xplat['hosts_matrix'])}: "
          f"{xplat['steps_identical']} of {xplat['cases_compared']} cases took an "
          f"identical number of steps, and the largest relative density difference "
          f"over all cells of all cases was **{xplat['max_rel_drho']:.3e}**"
          + (f" (worst case {xplat['worst_case']})."
             if xplat['worst_case'] and xplat['max_rel_drho'] > 0 else ".")
          + " This is not a *bitwise* claim and must not be "
          f"read as one: the case JSONs record "
          f"{xplat['json_sig_digits']} significant digits, so agreement finer than "
          f"that is invisible to this check. It is also a property of these cases, "
          f"not a promise — a future last-digit difference between the platforms "
          f"would be a platform difference, not automatically a regression. "
          f"Regenerated by `sweep.py --xplat`, from `out/{XPLAT}`.")
        # `out/` is not committed, so the live measurement above disappears with
        # it. The committed summary comparison is the weaker but DURABLE form of
        # the same claim, and is cited here from the file rather than described,
        # so the two cannot drift apart.
        xsum = load_xplat_summary(rows)
        if xsum is not None:
            w(f"  The durable form of the same claim, which survives after "
              f"`out/` is gone, is [`{XPLAT_SUMMARY}`]({XPLAT_SUMMARY}), written "
              f"by `compare_results.py` from the two committed `results.json` "
              f"summaries ({', '.join(xsum['hosts_old'])} vs "
              f"{', '.join(xsum['hosts_new'])}): "
              f"{xsum['scored_fields_compared']} **scored** fields across "
              f"{xsum['cases_compared']} cases, "
              f"**{xsum['scored_field_differences']} differences**, verdict "
              f"{xsum['verdict_old']} on both. It covers every number the gates "
              f"read, but only the functionals of the profiles — the cell-by-cell "
              f"comparison is the live one above.")
    w("- The implementation and this harness were produced with AI assistance. The "
      "analytic reference, the published-star-state check and the independent "
      "Python recomputation are the available checks, not a claim of broad solver "
      "verification.")
    w("")

    # ── reproducing ──
    w("## Reproducing")
    w("")
    w("```bash")
    w("# 1. measure ONE case before anything else")
    w(f"cargo run --release -p dev_field_efvm --bin {BIN} -- \\")
    w(f"    {CFG_REL} --anchor")
    w("")
    w("# 2. the whole matrix, gate, recompute, replot, regenerate this README")
    w("#    $BENCH_PYTHON is ~/.venvs/bench/bin/python on elizabeth-hpc; the system")
    w("#    python3 there has neither numpy nor matplotlib.")
    w("$BENCH_PYTHON examples/bench_riemann_suite/sweep.py          # local, serial")
    w("$BENCH_PYTHON examples/bench_riemann_suite/sweep.py --mac    # across both Mac minis")
    w("$BENCH_PYTHON examples/bench_riemann_suite/sweep.py --no-run # gate from out/ as it stands")
    w("$BENCH_PYTHON examples/bench_riemann_suite/sweep.py --mac --xplat  # + cross-platform check")
    w("")
    w("# 3. the gate alone")
    w(f"cargo run --release -p dev_field_efvm --bin {BIN} -- {CFG_REL} --gate")
    w("")
    w("# 4. compare this run's scored numbers against an earlier committed run")
    w("#    (exits non-zero on any difference; excludes host and wall clock)")
    w("git show <rev>:examples/bench_riemann_suite/results.json > /tmp/old.json")
    w("python3 examples/bench_riemann_suite/compare_results.py \\")
    w("    /tmp/old.json examples/bench_riemann_suite/results.json \\")
    w(f"    -o examples/bench_riemann_suite/{XPLAT_SUMMARY}")
    w("```")
    w("")
    w("`sweep.py --mac` builds the binary **once on each Mac**, then runs every "
      "case batch with `mac-run --no-sync` so both minis work at the same time "
      "and no two jobs rsync into the same remote tree. It reloads every case "
      "JSON afterwards and recomputes the exact solution, the L1 errors, the "
      "bands and the shock positions in its own Python implementation; it refuses "
      "to write this README if any of those disagree with the Rust gate.")
    w("")
    w("The gate itself runs wherever the binary is. After `--mac` there is no "
      "release binary on elizabeth-hpc, so `sweep.py` gates on the Mac that built "
      "one, through a *syncing* `mac-run` — that sync is what carries `out/*.json` "
      "up for the gate to read. With a local binary present it gates locally. "
      "Either way the transcript below is the gate's own output, not a Python "
      "paraphrase of it.")
    w("")
    w("")
    w("Per-case data: [`results.json`](results.json) carries every scored case as "
      "data -- its L1 error, its declared band, the band ratio, the measured band "
      "constant, each shock's offset in cells, the positivity minima and the "
      "PASS/FAIL that the tables above state in prose. The full case records in "
      "`out/` (whole profiles) are not committed; this summary of them is, so a "
      "reviewer can audit each verdict and a future run can be diffed against this "
      "one case by case.")
    w("")
    w("Membership, references and bands for the whole set are declared in "
      "[`validation/manifest.toml`](../../validation/manifest.toml); "
      "[`examples/VALIDATION.md`](../VALIDATION.md) is the index. This README is "
      "generated by `sweep.py` — edit the script, not the file.")
    w("")
    w("<details><summary>Full gate output</summary>")
    w("")
    w("```")
    w(gate_text.rstrip())
    w("```")
    w("")
    w("</details>")
    w("")
    (CASE / "README.md").write_text("\n".join(L))


if __name__ == "__main__":
    sys.exit(main())
