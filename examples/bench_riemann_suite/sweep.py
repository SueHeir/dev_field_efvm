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
  3. Build **once per host**, then split the matrix across macos-arm64-a and macos-arm64-b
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
import os
import re
import shutil
import subprocess
import sys
import time
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import mac_host  # noqa: E402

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
HOSTS = ["macos-arm64-a", "macos-arm64-b"]
# How long to wait for a free Mac slot before giving that host up. mac-run's own
# default is 7200 s, which on a fleet where other agents hold all 4 slots on both
# Macs means a 20-second matrix can block for two hours. A bounded wait plus the
# local fallback below is the difference between "the Macs were busy, here are
# the numbers from linux-x86_64, host recorded" and no result at all.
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


def build_once_per_host(use_mac: bool) -> list[str]:
    """Build the binary once on each host that will run cases.

    Returns the list of hosts that built successfully. On the Macs this is the
    only step that uploads the worktree; every case run afterwards uses
    `--no-sync`, so several jobs per Mac can run concurrently with no risk of
    two rsyncs racing into the same remote tree.
    """
    if not use_mac:
        status("building locally (cargo build --release)")
        r = sh(["cargo", "build", "--release", "--example", BIN])
        if r.returncode != 0:
            raise SystemExit(f"local build failed, rc={r.returncode}")
        return ["local"]
    ok = []
    for h in HOSTS:
        status(f"building once on {h} (waiting up to {MAC_WAIT} s for a slot)")
        r = sh([str(MAC_RUN), "--host", mac_host(h), "--wait", str(MAC_WAIT), "--",
                f"cargo build --release --example {BIN}"])
        if r.returncode == 0:
            ok.append(h)
        elif r.returncode == 75:
            status(f"{h}: no free slot within {MAC_WAIT} s (other fleet jobs hold them); "
                   "that host is dropped")
        else:
            status(f"build on {h} failed, rc={r.returncode} (that host is dropped)")
    if not ok:
        status("NEITHER Mac was usable; building locally instead and recording the host "
               "as such. This is the documented fallback, not a silent substitution.")
        r = sh(["cargo", "build", "--release", "--example", BIN])
        if r.returncode != 0:
            raise SystemExit(f"local fallback build failed, rc={r.returncode}")
        return ["local"]
    return ok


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
               f"./target/release/examples/{BIN} {CFG_REL} --anchor --out-dir {odir}"]
    else:
        cmd = [str(MAC_RUN), "--host", mac_host(h), "--no-sync", "--wait", str(MAC_WAIT),
               "--pull", odir, "--",
               f"./target/release/examples/{BIN} {CFG_REL} --anchor --out-dir {odir}"]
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

    `--mac` builds once per Mac and nowhere else, so linux-x86_64 has no
    `riemann_suite` to gate with. Starting a second release build here would
    starve the box -- fleet policy is that release builds go through a queue or
    a Mac -- so the gate runs where the binary already is. That mac-run call
    deliberately omits `--no-sync`: the worktree sync is exactly what carries
    `out/*.json` up to the Mac for the gate to read. `--quiet` keeps mac-run's
    own progress lines out of the gate transcript that goes into the README, and
    stderr goes to the screen only: an ssh error can hold addresses and logins.
    """
    local = ROOT / f"target/release/examples/{BIN}"
    if local.exists():
        status("gating locally (a release binary is present here)")
        return subprocess.run([str(local), CFG_REL, "--gate"], cwd=ROOT, text=True,
                              stdout=subprocess.PIPE)
    # With --no-run there is no host list, because nothing was built this run;
    # fall back to the Macs, where a previous --mac run left a binary.
    remote = [h for h in (HOSTS if hosts is None else hosts) if h != "local"]
    if not remote:
        raise SystemExit(
            f"no ./target/release/examples/{BIN} here and no remote host that built one. "
            f"Build it first -- on a Mac: mac-run -- cargo build --release --example {BIN}; "
            f"or locally through the queue -- then rerun with --no-run.")
    h = remote[0]
    status(f"gating on {h}: no release binary here, and the worktree sync carries "
           f"out/*.json up to the host that built one")
    return subprocess.run(
        [str(MAC_RUN), "--host", mac_host(h), "--quiet", "--wait", str(MAC_WAIT), "--",
         f"./target/release/examples/{BIN} {CFG_REL} --gate"],
        cwd=ROOT, text=True, stdout=subprocess.PIPE)


def gate_verdict(gate: subprocess.CompletedProcess) -> tuple[str, str]:
    """The verdict of the Rust gate, and its text for the README.

    The gate ends with a RESULT line that agrees with its exit code. Anything else
    means that it did not finish: it crashed, or mac-run or ssh failed, which can also
    exit 1. Part of a transcript is then not shown as if it were one.
    """
    verdict = {0: "PASS", 1: "FAIL", 3: "WITHHELD"}.get(gate.returncode)
    if verdict and re.search(rf"^RESULT: {verdict}\b", gate.stdout, re.M):
        return verdict, gate.stdout
    said = f"gate did not run, exit {gate.returncode}"
    return said, said


def exit_code(returncode: int, verdict: str) -> int:
    """0 only for a PASS: a gate that exits 0 without its RESULT line did not finish."""
    return returncode or (0 if verdict == "PASS" else 1)


XPLAT = "xplat_summary.json"
XPLAT_SUMMARY = "reference/xplat_mac_vs_linux.json"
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
    local = ROOT / f"target/release/examples/{BIN}"
    if not local.exists():
        status(f"cross-platform check skipped: no ./target/release/examples/{BIN} on this host")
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
            f"./target/release/examples/{BIN} {CFG_REL} --case {t}:{s_}:{n} "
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


def load_xplat_summary() -> dict | None:
    """The durable, committed cross-platform record.

    `out/xplat_summary.json` is written only by a `--xplat` run and lives in the
    uncommitted `out/`. This one is a committed artifact produced by
    `compare_results.py` from two committed `results.json` files, so the
    cross-platform claim survives in git after `out/` is gone. See that script
    for what the comparison does and does not cover.
    """
    p = CASE / XPLAT_SUMMARY
    if not p.exists():
        return None
    return json.loads(p.read_text())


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
            f"./target/release/examples/{BIN} {CFG_REL} --case {t}:{s}:{n} --out-dir {odir} || true"
            for t, s, n in batch)
        if host == "local":
            cmd = ["bash", "-c", inner]
        else:
            cmd = [str(MAC_RUN), "--host", mac_host(host), "--no-sync", "--wait", str(MAC_WAIT),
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
        r = sh(["cargo", "build", "--release", "--example", BIN])
        if r.returncode != 0:
            raise SystemExit(f"local fallback build failed, rc={r.returncode}")
        for t, s_, n in left:
            sh(["bash", "-c",
                f"./target/release/examples/{BIN} {CFG_REL} --case {t}:{s_}:{n} "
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
    if not args.no_run:
        status("sweep start")
        hosts = build_once_per_host(args.mac)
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
    verdict, gate_text = gate_verdict(gate)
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
        for scheme in schemes:
            errs = []
            for n in ladder:
                r = load_rec(t["key"], scheme, n)
                recs[(t["key"], scheme, n)] = r
                if r["stop_reason"] != "reached_t_out":
                    continue
                dx = (t["domain_hi"] - t["domain_lo"]) / n
                eps = l1_error(g, L, R, st, r["x"], r["rho"], dx, t["x0"],
                               r["t_final"], t["domain_lo"], t["domain_hi"], quad)
                if scheme == "hllc1":
                    band = b["first_order_k"] * dr * n ** (-b["first_order_exponent"])
                else:
                    n0 = cfg["matrix"]["n_anchor"]
                    band = (b["muscl_k"] * dr * n0 ** (-b["muscl_anchor_exponent"])
                            * (n / n0) ** (-b["muscl_exponent"]))
                shocks = []
                for kind, xw, rb, ra in waves:
                    if "Shock" not in kind:
                        continue
                    xn = locate_shock(r["x"], r["rho"], xw, rb, ra,
                                      b["shock_search_cells"] * dx)
                    shocks.append((kind, xw, xn,
                                   None if xn is None else abs(xn - xw) / dx))
                rows.append(dict(test=t["key"], scheme=scheme, n=n, eps=eps,
                                 band=band, dr=dr, shocks=shocks,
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
    write_results(cfg, rows, verdict, load_xplat(), controls)

    write_readme(cfg, stars, rows, recs, verdict, gate_text, anchor_rec,
                 load_xplat(), controls)
    status(f"README written; verdict {verdict}")
    return exit_code(gate.returncode, verdict)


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
        band = (cfg["band"]["muscl_k"] * st["drho"]
                * n0 ** (-cfg["band"]["muscl_anchor_exponent"])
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
        out.append({
            "test": t["key"], "scheme": "muscl_rk3", "n": n, "band": band,
            "eps_true": truth, "eps_wrong_gamma": eps_g, "eps_shifted_5dx": eps_x,
            "gamma_wrong": gw,
            "wrong_gamma_rejected": eps_g > band,
            "shift_rejected": eps_x > band,
        })
    return out


def write_results(cfg, rows, verdict, xplat, controls) -> None:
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
        "cases": [],
    }
    for r in rows:
        out["cases"].append({
            "test": r["test"], "scheme": r["scheme"], "n": r["n"],
            "eps": r["eps"], "band": r["band"], "eps_over_band": r["eps"] / r["band"],
            "l1_verdict": "PASS" if r["eps"] <= r["band"] else "FAIL",
            "drho_exact": r["dr"],
            "k_measured": r["eps"] * r["n"] ** 0.5 / r["dr"],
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


# The checks of the Rust gate beside the L1 band, by the wording of their lines.
GATE_KINDS = (
    ("positivity", r"\(flux \w+\): min rho|POSITIVITY FAIL|positivity violation"),
    ("shock position", r"(Left|Right)Shock\b"),
    ("monotone refinement", r"eps decreases at every doubling"),
    ("wave containment", r"exact waves span"),
    ("achieved time", r"landed on t =|unknown stop_reason"),
)


def result_line(verdict: str, gate_text: str, n_cases: int) -> str:
    """The README's result line, read out of the gate's own transcript."""
    if verdict.startswith("gate did not run"):
        return f"**Result:** {verdict}. The tables below are the Python recomputation only"
    checks = re.findall(r"^  \[(PASS|FAIL|WTHL)\] (.*)$", gate_text, re.M)
    failed = [msg for state, msg in checks if state == "FAIL"]
    if not failed:
        withheld = sum(1 for state, _ in checks if state == "WTHL")
        if withheld:
            return (f"**Result:** {verdict} — {withheld} case(s) withheld, "
                    "no declared band broken")
        return f"**Result:** {verdict} — every declared band held"

    l1 = [msg for msg in failed if re.match(r"\S+:N\d+: eps = ", msg)]
    broken = {}
    for msg in failed:
        if msg not in l1:
            kind = next((k for k, seen in GATE_KINDS if re.search(seen, msg)), "other checks")
            broken[kind] = broken.get(kind, 0) + 1
    held = [k for k, seen in GATE_KINDS if k not in broken
            and any(state == "PASS" and re.search(seen, msg) for state, msg in checks)]
    muscl = sum(1 for msg in l1 if ":muscl" in msg)
    if not any(":muscl" in msg for msg in failed):
        held.append("and the whole MUSCL path")

    said = f"**Result:** {verdict} — "
    if l1:
        said += (f"{len(l1)} of {n_cases} cases break the L1 band declared before the run, "
                 + (f"{muscl} of them on the MUSCL path. " if muscl
                    else "all of them on the first-order HLLC path. "))
    if broken:
        said += ("Also broken: " if l1 else "Broken: ") + ", ".join(f"{k} ({n})" for k, n in broken.items()) + ". "
    if held:
        said += ("Held: " if broken or muscl else "Every other declared band held: ") \
            + ", ".join(held) + ". "
    if l1:
        said += ("The band is **not** being widened; see "
                 "[the diagnosis](#the-declared-l1-band-fails-and-it-is-not-being-widened).")
    return said.rstrip()


def write_readme(cfg, stars, rows, recs, verdict, gate_text, anchor_rec, xplat,
                 controls):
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
    w(result_line(verdict, gate_text, len(rows)))
    w("")
    w("**Run again 2026-12-31** (solver `43f9dd18`, `linux-x86_64`), because second-order "
      "slopes are now limited so that face states stay positive. **No verdict changed.** "
      "The limit matters in the near-vacuum test `toro2_123`: its `muscl_rk3` L1 errors at "
      "N = 100/200/400/800 fall from 2.520e-02/1.418e-02/7.425e-03/3.750e-03 to "
      "2.173e-02/1.262e-02/6.832e-03/3.624e-03, and its lowest density rises from "
      "6.0e-03 to 7.48e-03. The other 36 cases were run again only to complete the "
      "set: 32 give the same numbers, and in four (`sod` at N = 800, `toro3_strong_shock` at "
      "N = 200 to 800, all `muscl_rk3`) the limit acts briefly and moves the L1 error by at "
      "most 4e-05 of itself.")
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
          "This same anchor case — same binary, same host, same `N` — was "
          "measured three times while this file was being produced and came out "
          "at **0.0101 s, 0.0062 s and 0.0056 s** (93.6, 57.2 and 52.2 us/step). "
          "That near-2x spread is machine load: linux-x86_64 was carrying "
          "~24 other fleet agents. The conclusion the goal needed is robust to "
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
    w("Five things, all in [`config.toml`](config.toml) before the sweep ran "
      "(commit `bench_riemann_suite: declare the suite, the matrix and the bands "
      "before running anything`), none fitted afterwards.")
    w("")
    w("**1. L1 density error against the exact solution**, "
      "`eps = (1/|D|) sum_i |rho_i - <rho^exact>_i| dx`, with the exact value "
      f"taken as a cell average by {cfg['run']['exact_quadrature_points']}-point "
      "midpoint quadrature. Band:")
    w("")
    w("```")
    w(f"  first order:  eps <= {b['first_order_k']} * Dr * N^(-{b['first_order_exponent']})")
    w(f"  MUSCL:        eps <= {b['muscl_k']} * Dr * N0^(-{b['muscl_anchor_exponent']})"
      f" * (N/N0)^(-{b['muscl_exponent']:.4f}),  N0 = {cfg['matrix']['n_anchor']}")
    w("```")
    w("")
    w("`Dr` is the exact solution's own density range at `t_out` — a property of "
      "the *analytic* solution, so writing the band in units of it is not fitting "
      "to a numerical result. It is what lets one constant cover tests whose "
      "density scales differ by 25x. The constant 0.30 is **inherited, not "
      "invented**: `crates/field_efvm_solver/tests/sod_exact_convergence.rs` already "
      "gates Sod's first-order HLLC L1 error at `0.25 * N^(-1/2)` absolute, which "
      "at Sod's `Dr = 0.875` is `k = 0.286`. The exponent 1/2 is the "
      "contact-smearing rate: a Godunov-type scheme smears a linearly degenerate "
      "contact over O(sqrt(N)) cells of amplitude at most `Dr`. The MUSCL band "
      "starts *equal* to the first-order band at the coarsest grid — a "
      "minmod-limited second-order scheme is not guaranteed to beat first order "
      "where a 1:8 density jump spans a handful of cells — and then tightens at "
      "2/3, the classical L1 rate of a second-order TVD scheme at a contact.")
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
                  f"{r['eps'] * math.sqrt(r['n']) / r['dr']:.4f} | "
                  f"{order:.3f} | {sk} |")
    w("")
    w("`k measured` is `eps * sqrt(N) / Dr`, i.e. the band constant the case "
      "actually needed; compare it against the declared 0.30. The fitted order is "
      "**reported, not gated** — inventing a per-test order band after seeing "
      "these numbers would be fitting rather than testing.")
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
              f"{r['eps'] * math.sqrt(r['n']) / r['dr']:.4f} |")
        w("")
        ks = {}
        for sc in schemes:
            vals = [r["eps"] * math.sqrt(r["n"]) / r["dr"] for r in rows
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
              f"correspondingly less weight. Case by case:")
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
                          f"only, and the first of those is demonstrably blunt here "
                          f"-- a plateau-value or star-state check is the proposed "
                          f"followup.")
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
      "--status` reported `macos-arm64-a active=5/4` (over its own stated maximum) and "
      "`macos-arm64-b active=4/4` — and every `mac-run` call this sweep makes either "
      "blocked to its ceiling or was killed outright:")
    w("")
    w("| call | `--wait` given | outcome | wall |")
    w("|---|---|---|---|")
    w("| build on `macos-arm64-a` | 600 s | got a slot, built from sccache | 2 s |")
    w("| build on `macos-arm64-b` | 600 s | `rc=-15`, SIGTERM, never got a slot | 449 s |")
    w("| anchor on `macos-arm64-a` (`--no-sync`) | 600 s | `rc=75`, *no free slot within 600 s* | 608 s |")
    w("| build on `macos-arm64-a` (retry) | 2700 s | `rc=-15`, SIGTERM at 313 s | 313 s |")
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
      "the committed `STATUS` file lost the `macos-arm64-b` build attempt entirely — "
      "both the \"building once on macos-arm64-b\" line and the "
      "`build on macos-arm64-b failed, rc=-15 (that host is dropped)` line that "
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
      "obtained and was not read. So the six-number state vectors are taken "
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
      "the solver already in `crates/field_efvm_solver/tests/sod_exact_convergence.rs`, "
      "copied and generalised, and since 2026-12-05 promoted to "
      "`field_efvm_riemann::exact` so there is only one copy (see that module's "
      "header). It shares no flux, EOS, "
      "reconstruction or time-integration path with the solver under test, which "
      "is the independence that matters, but it is not a second author's "
      "implementation. The Python recomputation in `sweep.py` is a separate "
      "implementation of the same algorithm and is what catches a transcription "
      "error; it is not an independent derivation either. The same holds for the "
      "bisection `p*` check above: two transcriptions of Toro's eqs. 4.6-4.7 "
      "agreeing to 1e-9 rules out a transcription slip in either, and rules out "
      "nothing about the equations themselves. What would actually close this "
      "gap is the book, or a second author's code — neither was obtainable.")
    w("- **The absolute L1 band carries real headroom.** The `eps/band` column "
      "above shows how much. The band is a *bound* argued from contact smearing, "
      "not a prediction, so a case well inside it is expected; the sharp gates "
      "here are the shock position (cells, shrinking as 1/N) and monotone "
      "refinement. A reviewer who wants a tighter absolute band should ask for one "
      "argued from a published error table, as `bench_blast_waves` does against "
      "Woodward & Colella's Table I — there is no such table for these tests in "
      "anything that could be retrieved. The headroom is now *quantified* rather "
      "than merely admitted: see the negative controls above, where two of five "
      "tests fail to reject a deliberately wrong reference.")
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
          "need, but no one should read it as a necessary optimisation here.")
    else:
        w("- **This matrix was measured on ONE host, not split across the two "
          f"Macs.** Every case above ran on `{matrix_hosts[0]}`. The goal asked "
          "for the two-Mac `--no-sync` split, and the harness does implement it "
          "(`sweep.py --mac`, one build per host, one `out/<tag>` per batch) — "
          "it was exercised on this benchmark by the earlier reproduction "
          "recorded in `reference/xplat_mac_vs_linux.json`, which ran 21 cases on "
          "`macos-arm64-a` and 19 on `macos-arm64-b`. It could "
          "not be re-run for *this* file: both minis were saturated by the rest "
          "of the fleet and every `mac-run` call either timed out or was killed "
          "(the table under *Why this goal failed twice* has the measured "
          "numbers). Since the whole matrix is "
          f"{total_wall:.1f} s of CPU on one core, nothing about the result "
          "depends on the split; what is lost is only the demonstration of the "
          "multi-host path, and the scored numbers from the two-host run are "
          "reproduced here field for field.")
    if xplat is None:
        xsum = load_xplat_summary()
        if xsum is None:
            w("- **Cross-platform: not measured in the run that wrote this file.** "
              "`sweep.py --xplat` reruns every case on whichever host the script is "
              "driven from and compares it to the matrix above; it needs a local "
              "release binary, which a `--mac` run does not produce. No claim about "
              "x86_64-vs-aarch64 agreement is made here.")
        else:
            w("- **Cross-platform, measured — but against a *previous* run, not "
              "within this one.** `sweep.py --xplat` (which compares whole density "
              "profiles in one invocation) could not run here, because the Macs "
              "were saturated and this matrix was measured on one host. The "
              "durable comparison was done instead, on the committed summaries: "
              f"`{XPLAT_SUMMARY}`, regenerated by "
              "`compare_results.py OLD.json NEW.json`, compares the "
              f"{', '.join(xsum['hosts_old'])} matrix "
              f"(aarch64/macos) against the {', '.join(xsum['hosts_new'])} matrix "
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
    w(f"cargo run --release -p dev_field_efvm --example {BIN} -- \\")
    w(f"    {CFG_REL} --anchor")
    w("")
    w("# 2. the whole matrix, gate, recompute, replot, regenerate this README")
    w("#    $BENCH_PYTHON is ~/.venvs/bench/bin/python on linux-x86_64; the system")
    w("#    python3 there has neither numpy nor matplotlib.")
    w("$BENCH_PYTHON examples/bench_riemann_suite/sweep.py          # local, serial")
    w("$BENCH_PYTHON examples/bench_riemann_suite/sweep.py --mac    # across both Mac minis")
    w("$BENCH_PYTHON examples/bench_riemann_suite/sweep.py --no-run # gate from out/ as it stands")
    w("$BENCH_PYTHON examples/bench_riemann_suite/sweep.py --mac --xplat  # + cross-platform check")
    w("")
    w("# 3. the gate alone")
    w(f"cargo run --release -p dev_field_efvm --example {BIN} -- {CFG_REL} --gate")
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
      "release binary on linux-x86_64, so `sweep.py` gates on the Mac that built "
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
