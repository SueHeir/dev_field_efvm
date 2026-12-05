#!/usr/bin/env python3
"""`bench_viscous_analytic` sweep driver — steady planar Couette flow.

Four explicit stages, run in this order. Each is a separate invocation on
purpose: the previous attempt at this benchmark (goal
`cfd-efvm-stokes-couette-viscous-analytic`, 2026-12-05) declared a 17-case
two-problem matrix, never got a number out of the solver, and left the README's
RESULT block empty. Nothing here can lose a finished case.

    sweep.py --plan      # print the case matrix and the pass bands; no compute
    sweep.py --build     # cargo build --release, once per Mac host
    sweep.py --run       # launch every case concurrently, split across the Macs
    sweep.py --plot      # fit, gate, figures, tables; reads committed JSON only
    sweep.py --gate      # re-gate the committed JSON only: no plots, no README write

`--plot` touches no compute and no Mac: it reads `out/json/*.json` and nothing
else, so every number and figure in the README regenerates from a fresh clone.
It exits non-zero iff a **gated** check is not PASS.

The pass bands below were fixed before the solver was run; the README records
the model each one came from. Nothing in this file may be relaxed to make a run
pass — a wrong order or a wrong wall shear is a FAIL with the number.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
JSON_DIR = HERE / "out" / "json"
LOG_DIR = HERE / "out" / "log"
PLOT_DIR = HERE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
BIN = "bench_viscous_couette"

# ── the ladders ──────────────────────────────────────────────────────────────
# `relax`: cold start from rest, integrated to steady state. Cost per level is
# O(ny^2) because the viscous stability limit is dt ~ dy^2/nu while the physical
# relaxation time H^2/(pi^2 nu) is fixed, so the ladder tops out at 256.
RELAX_NY = [32, 64, 128, 256]
# `exact`: exact profile in, exactly one substep, nothing integrated. Free, so
# it reaches 512.
EXACT_NY = [64, 128, 256, 512]
TAU_MULT = 25.0  # t_final = TAU_MULT * H^2/(pi^2 nu); transient bound (2/pi)e^-25

# ── pass bands, declared ahead of the runs (README Sec. 3.3) ─────────────────
BAND_RELAX_VEL = 1.0e-9   # max_j |u_j - U y_j/H| / U, each relax level
BAND_RELAX_TAU = 1.0e-9   # |tau_wall/tau_exact - 1| at both walls, each level
BAND_EXACT_TAU = 1.0e-12  # same, exact-profile read, every y face
BAND_EXACT_ID = 1.0e-10   # |face-flux form - solver's own viscous RHS| / (muU/H^2)
BAND_EXACT_RHS = 1.0e-10  # |solver's viscous RHS| / (muU/H^2) on the exact profile
BAND_NOSLIP = 1.0e-13     # MovingNoSlipWall(0,0,0) vs shipped NoSlipWall
CONTROL_MARGIN = 100.0    # negative controls must exceed their band by >= this


def cap_for(mode: str, ny: int) -> int:
    """Per-case hard wall clock [s]. relax cost ~ ny^2; 256 measured first.

    Generous on purpose. These Macs are shared by the whole fleet, and the
    measured wall clock per case is dominated by how many other agents' jobs
    hold mac-run slots, not by the case: the same `relax` ny=256 took 1045 s on
    one pass and was still running at 1500 s on another. The cap exists to stop
    a *diverging* run, so it has to sit well above the contended time, or
    contention silently turns a converged run into a WITHHELD. This is a
    harness timeout, not a pass band; no gate reads it.
    """
    if mode == "exact":
        return 120
    return int(min(2700, 90 * (ny / 32.0) ** 2 + 120))


def cases() -> list[dict]:
    out: list[dict] = []
    for ny in EXACT_NY:
        out.append(dict(id=f"couette_exact_ny{ny}", mode="exact", ny=ny,
                        gated=True, cap=cap_for("exact", ny),
                        args=["--mode", "exact", "--ny", str(ny)]))
    for ny in RELAX_NY:
        out.append(dict(id=f"couette_relax_ny{ny}", mode="relax", ny=ny,
                        gated=True, cap=cap_for("relax", ny),
                        args=["--mode", "relax", "--ny", str(ny),
                              "--tau-mult", str(TAU_MULT)]))
    return out


# ───────────────────────────── stage: --plan ──────────────────────────────────

def stage_plan() -> int:
    cs = cases()
    print(f"{len(cs)} cases, all gated. bin = {BIN}")
    print(f"{'id':26} {'mode':6} {'ny':5} {'cap[s]':7} args")
    for c in cs:
        print(f"{c['id']:26} {c['mode']:6} {c['ny']:<5} {c['cap']:<7} {' '.join(c['args'])}")
    print()
    print("pass bands (fixed before any run; see README Sec. 3.3):")
    for k, v in [
        ("B1 relax max rel velocity error, each level", BAND_RELAX_VEL),
        ("B2 relax |tau_wall/tau_exact - 1|, both walls", BAND_RELAX_TAU),
        ("B4 exact |tau_face/tau_exact - 1|, every face", BAND_EXACT_TAU),
        ("B5 exact stencil-identity residual", BAND_EXACT_ID),
        ("B6 exact |viscous RHS| / (mu U / H^2)", BAND_EXACT_RHS),
        ("B7 MovingNoSlipWall vs shipped NoSlipWall", BAND_NOSLIP),
    ]:
        print(f"  {k:48} <= {v:.1e}")
    print(f"  {'B3 sign: tau > 0 at both walls':48}    must hold")
    print(f"  {'B8 negative controls over band by':48} >= {CONTROL_MARGIN:.0f}x")
    return 0


# ───────────────────────────── stage: --build ─────────────────────────────────

def stage_build(hosts: list[str]) -> int:
    """One release build per host, concurrently.

    This stage is also the single point at which the worktree is uploaded:
    `--run` uses `mac-run --no-sync`, because mac-run's upload is
    `rsync -a --delete` and a concurrent upload would delete another running
    case's JSON before it could be pulled. Re-run `--build` after any edit.
    """
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cmd = f"cargo build --release --example {BIN}"
    rcs: dict[str, int] = {}

    def one(host: str) -> None:
        argv = [str(MAC_RUN), "--host", host, "--", cmd]
        print(f"[build] {host}: {cmd}", flush=True)
        log = LOG_DIR / f"build_{host}.log"
        with log.open("w") as fh:
            rcs[host] = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
        print(f"[build] {host}: rc={rcs[host]}  (log: {log})", flush=True)
        if rcs[host] != 0:
            for line in log.read_text(errors="replace").splitlines()[-30:]:
                print(f"    {line}")

    ts = [threading.Thread(target=one, args=(h,)) for h in hosts]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    bad = [h for h, rc in rcs.items() if rc != 0]
    if bad:
        print(f"[build] FAILED on: {', '.join(bad)}")
        return 1
    print("[build] all hosts OK")
    return 0


# ────────────────────────────── stage: --run ──────────────────────────────────

def remote_command(c: dict) -> str:
    jrel = f"examples/bench_viscous_analytic/out/json/{c['id']}.json"
    lrel = f"examples/bench_viscous_analytic/out/log/{c['id']}.log"
    inner = " ".join(
        ["cargo", "run", "--release", "--example", BIN, "--"]
        + c["args"]
        + ["--out", jrel, "--max-seconds", str(c["cap"])]
    )
    return (
        "mkdir -p examples/bench_viscous_analytic/out/json "
        "examples/bench_viscous_analytic/out/log && "
        f"timeout -k 10 {c['cap'] + 180} {inner} > {lrel} 2>&1; "
        f'rc=$?; echo "[case {c["id"]}] rc=$rc host=$MAC_RUN_HOST arch=$(uname -m)"; '
        f"tail -30 {lrel}; exit $rc"
    )


def run_one(c: dict, host: str) -> dict:
    jrel = f"examples/bench_viscous_analytic/out/json/{c['id']}.json"
    lrel = f"examples/bench_viscous_analytic/out/log/{c['id']}.log"
    jpath = REPO / jrel
    if jpath.exists():
        jpath.unlink()  # a stale JSON must never be mistaken for this run
    argv = [
        str(MAC_RUN), "--host", host, "--no-sync",
        "--pull", jrel, "--pull", lrel,
        "--", remote_command(c),
    ]
    t0 = time.time()
    print(f"[run ] {c['id']:26} -> {host}", flush=True)
    drv = LOG_DIR / f"{c['id']}.macrun.log"
    with drv.open("w") as fh:
        rc = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
    dt = time.time() - t0
    have = jpath.exists()
    print(f"[run ] {c['id']:26} rc={rc} {dt:7.1f}s json={'yes' if have else 'NO'}",
          flush=True)
    if not have:
        JSON_DIR.mkdir(parents=True, exist_ok=True)
        jpath.parent.mkdir(parents=True, exist_ok=True)
        jpath.write_text(json.dumps({
            "case": "couette_planar", "mode": c["mode"], "ny": c["ny"],
            "stop_reason": "killed_by_harness_timeout" if rc != 0 else "no_json",
            "harness_rc": rc, "wall_seconds": dt,
        }, indent=2) + "\n")
    if rc != 0:
        for line in drv.read_text(errors="replace").splitlines()[-25:]:
            print(f"    {line}")
    return dict(id=c["id"], rc=rc, seconds=dt, host=host, json=have)


def stage_run(hosts: list[str], slots: int) -> int:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cs = cases()
    # Longest first, round-robin over hosts: both Macs stay busy and the long
    # relax cases start immediately rather than queueing behind the cheap ones.
    cs.sort(key=lambda c: -c["cap"])
    results: list[dict] = []
    lock = threading.Lock()
    sem = threading.Semaphore(slots * len(hosts))

    def one(c: dict, host: str) -> None:
        with sem:
            r = run_one(c, host)
        with lock:
            results.append(r)

    ts = [threading.Thread(target=one, args=(c, hosts[i % len(hosts)]))
          for i, c in enumerate(cs)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    bad = [r for r in results if r["rc"] != 0]
    print(f"[run ] {len(results) - len(bad)}/{len(results)} cases exited 0")
    for r in bad:
        print(f"[run ] nonzero: {r['id']} rc={r['rc']}")
    return 1 if bad else 0


# ────────────────────────────── stage: --plot ─────────────────────────────────

def load(mode: str, ny: int) -> dict | None:
    p = JSON_DIR / f"couette_{mode}_ny{ny}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text())
    except json.JSONDecodeError:
        return None


def fit_order(dy: list[float], err: list[float]) -> float | None:
    """Least-squares slope of log(err) against log(dy)."""
    pts = [(math.log(d), math.log(e)) for d, e in zip(dy, err) if e > 0.0]
    if len(pts) < 2:
        return None
    n = len(pts)
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    num = sum((p[0] - mx) * (p[1] - my) for p in pts)
    den = sum((p[0] - mx) ** 2 for p in pts)
    return num / den if den > 0 else None


class Gates:
    def __init__(self) -> None:
        self.rows: list[tuple[str, str, str, str, str]] = []
        self.fail = 0
        self.withheld = 0

    def add(self, gid: str, what: str, measured: str, band: str, ok: bool | None) -> None:
        if ok is None:
            verdict, self.withheld = "WITHHELD", self.withheld + 1
        elif ok:
            verdict = "PASS"
        else:
            verdict, self.fail = "FAIL", self.fail + 1
        self.rows.append((gid, what, measured, band, verdict))

    def table(self) -> str:
        out = ["| gate | what | measured | band | verdict |",
               "|---|---|---|---|---|"]
        for gid, what, measured, band, verdict in self.rows:
            out.append(f"| **{gid}** | {what} | `{measured}` | `{band}` | **{verdict}** |")
        return "\n".join(out)


def complete(d: dict | None) -> bool:
    return bool(d) and d.get("stop_reason") == "complete"


def stage_plot(write: bool = True) -> int:
    """Gate the committed JSON. `write=False` is the `--gate` stage: same
    verdicts, but it writes nothing, so it is safe inside `validation/run.sh`
    and in CI (no Macs, no matplotlib, no artefact churn)."""
    g = Gates()
    exact = {ny: load("exact", ny) for ny in EXACT_NY}
    relax = {ny: load("relax", ny) for ny in RELAX_NY}

    # ── B7: the moving wall is a strict generalisation of the shipped one ────
    deltas = [d["movingwall_vs_shipped_noslip_rel"]
              for d in list(exact.values()) + list(relax.values())
              if d and "movingwall_vs_shipped_noslip_rel" in d]
    g.add("B7", "MovingNoSlipWall(0,0,0) vs shipped NoSlipWall, worst component",
          f"{max(deltas):.3e}" if deltas else "n/a", f"<= {BAND_NOSLIP:.0e}",
          (max(deltas) <= BAND_NOSLIP) if deltas else None)

    # ── exact-profile ladder: B4, B5, B6 ────────────────────────────────────
    for ny in EXACT_NY:
        d = exact[ny]
        if not complete(d):
            for gid, what in [("B4", "all-face tau"), ("B5", "stencil identity"),
                              ("B6", "viscous RHS on the exact profile")]:
                g.add(gid, f"exact ny={ny}: {what}", "no run", "-", None)
            continue
        g.add("B4", f"exact ny={ny}: max |tau_face/tau_exact - 1| over all {ny + 1} y faces",
              f"{d['tau_max_rel_dev_all_faces']:.3e}", f"<= {BAND_EXACT_TAU:.0e}",
              d["tau_max_rel_dev_all_faces"] <= BAND_EXACT_TAU)
        g.add("B5", f"exact ny={ny}: probe's flux difference vs the solver's own viscous RHS",
              f"{d['stencil_identity_resid']:.3e}", f"<= {BAND_EXACT_ID:.0e}",
              d["stencil_identity_resid"] <= BAND_EXACT_ID)
        g.add("B6", f"exact ny={ny}: |viscous RHS| / (mu U / H^2) on u = U y/H",
              f"{d['max_abs_rhs_visc_over_scale']:.3e}", f"<= {BAND_EXACT_RHS:.0e}",
              d["max_abs_rhs_visc_over_scale"] <= BAND_EXACT_RHS)

    # ── relax ladder: B1, B2, B3 ────────────────────────────────────────────
    for ny in RELAX_NY:
        d = relax[ny]
        if not complete(d):
            for gid, what in [("B1", "max rel velocity error"),
                              ("B2", "wall tau"), ("B3", "wall tau sign")]:
                g.add(gid, f"relax ny={ny}: {what}", "no run", "-", None)
            continue
        g.add("B1", f"relax ny={ny}: max_j |u_j - U y_j/H| / U",
              f"{d['max_rel_vel_err']:.3e}", f"<= {BAND_RELAX_VEL:.0e}",
              d["max_rel_vel_err"] <= BAND_RELAX_VEL)
        worst = max(abs(d["tau_lo_rel_err"]), abs(d["tau_hi_rel_err"]))
        g.add("B2", f"relax ny={ny}: |tau_wall/tau_exact - 1|, worse of the two walls",
              f"{worst:.3e}", f"<= {BAND_RELAX_TAU:.0e}", worst <= BAND_RELAX_TAU)
        sign_ok = bool(d["tau_lo_sign_positive"]) and bool(d["tau_hi_sign_positive"])
        g.add("B3", f"relax ny={ny}: sign of tau at both walls (exact: +mu U/H)",
              f"lo={d['tau_wall_lo_Pa']:+.6e} hi={d['tau_wall_hi_Pa']:+.6e}",
              "both > 0", sign_ok)

    # ── B8: negative controls ───────────────────────────────────────────────
    ctl = [(ny, relax[ny]) for ny in RELAX_NY if complete(relax[ny])]
    if ctl:
        c1 = min(d["control_tau_vs_1p5mu_rel_err"] for _, d in ctl)
        c2 = min(d["control_tau_vs_sign_flipped_rel_err"] for _, d in ctl)
        need = CONTROL_MARGIN * BAND_RELAX_TAU
        g.add("B8a", "negative control: measured tau against a 1.5x-wrong mu",
              f"{c1:.3e}", f">= {need:.0e}", c1 >= need)
        g.add("B8b", "negative control: measured tau against a sign-flipped viscous flux",
              f"{c2:.3e}", f">= {need:.0e}", c2 >= need)
    else:
        g.add("B8a", "negative control: 1.5x-wrong mu", "no run", "-", None)
        g.add("B8b", "negative control: sign-flipped flux", "no run", "-", None)

    # ── reported, not gated: the fitted spatial order ───────────────────────
    rel_ok = [(ny, relax[ny]) for ny in RELAX_NY if complete(relax[ny])]
    order_vel = order_tau = None
    if len(rel_ok) >= 2:
        dy = [d["dy_m"] for _, d in rel_ok]
        order_vel = fit_order(dy, [d["max_rel_vel_err"] for _, d in rel_ok])
        order_tau = fit_order(dy, [max(abs(d["tau_lo_rel_err"]),
                                       abs(d["tau_hi_rel_err"])) or 1e-300
                                   for _, d in rel_ok])

    # ── figures ─────────────────────────────────────────────────────────────
    made = make_plots(exact, relax) if write else []

    # ── README result block ─────────────────────────────────────────────────
    verdict = "FAIL" if g.fail else ("WITHHELD" if g.withheld else "PASS")
    lines = [
        f"**Overall: {verdict}** — {len(g.rows) - g.fail - g.withheld} PASS, "
        f"{g.fail} FAIL, {g.withheld} WITHHELD, over "
        f"{len([x for x in exact.values() if complete(x)])}/{len(EXACT_NY)} exact and "
        f"{len([x for x in relax.values() if complete(x)])}/{len(RELAX_NY)} relax runs.",
        "",
        g.table(),
        "",
        "### Runs, as measured",
        "",
        "| mode | ny | dy [m] | dt [s] | steps | max rel vel err | tau_lo rel err | tau_hi rel err | max all-face tau dev | host | arch | wall [s] |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for mode, table, nys in (("exact", exact, EXACT_NY), ("relax", relax, RELAX_NY)):
        for ny in nys:
            d = table[ny]
            if not d:
                lines.append(f"| {mode} | {ny} | — | — | — | — | — | — | — | — | — | NO RUN |")
                continue
            if not complete(d):
                lines.append(f"| {mode} | {ny} | — | — | — | — | — | — | — | — | — | "
                             f"{d.get('stop_reason', '?')} |")
                continue
            lines.append(
                f"| {mode} | {ny} | {d['dy_m']:.6e} | {d['dt_s']:.4e} | "
                f"{d.get('steps', 1)} | {d['max_rel_vel_err']:.3e} | "
                f"{d['tau_lo_rel_err']:+.3e} | {d['tau_hi_rel_err']:+.3e} | "
                f"{d['tau_max_rel_dev_all_faces']:.3e} | {d['host']} | "
                f"{d['arch']}-{d['os']} | {d['wall_seconds']:.1f} |")
    lines += ["", "### Fitted spatial order over the relax ladder — reported, not gated", ""]
    lines.append(f"* max pointwise velocity error vs `dy`: "
                 f"**{order_vel:.3f}**" if order_vel is not None else
                 "* max pointwise velocity error vs `dy`: not fittable")
    lines.append(f"* worse-wall `tau` error vs `dy`: "
                 f"**{order_tau:.3f}**" if order_tau is not None else
                 "* worse-wall `tau` error vs `dy`: not fittable")
    lines += [
        "",
        "Neither number is an order of accuracy, and the benchmark does not gate",
        "either. `u = U y/H` is **in the discrete solution space** of this scheme:",
        "every y face of a linear profile carries the same viscous flux",
        "`mu dU/dy = mu U / H`, so the operator's flux difference vanishes",
        "identically, and the mirror ghost of a no-slip wall reproduces the same",
        "line through the ghost centroid exactly (gates B6 and B4 measure",
        "precisely those two facts). So the remaining error is iteration residual",
        "and round-off, and its slope against `dy` carries no information about",
        "the operator's truncation order. Measuring that order needs a reference",
        "with non-zero curvature: that is Stokes' first problem, the other half of",
        "the goal this one was split out of, which landed separately as",
        "`examples/bench_stokes_first/` and fits order 2.00 there. See Sec. 5,",
        "weakness (3).",
        "",
        (f"Figures: {', '.join(made)}" if made else
         "Figures: not regenerated in this stage (`--gate` writes nothing; "
         "use `--plot`)" if not write else
         "Figures: none — matplotlib unavailable"),
    ]
    block = "\n".join(lines)

    if not write:
        print(block)
        print(f"\n[gate] verdict: {verdict}  (fail={g.fail} withheld={g.withheld})")
        return 1 if (g.fail or g.withheld) else 0

    readme = HERE / "README.md"
    txt = readme.read_text()
    a, b = "<!-- RESULT:BEGIN -->", "<!-- RESULT:END -->"
    if a in txt and b in txt:
        pre, rest = txt.split(a, 1)
        _, post = rest.split(b, 1)
        readme.write_text(f"{pre}{a}\n{block}\n{b}{post}")
        print(f"[plot] README RESULT block updated ({len(block.splitlines())} lines)")
    else:
        print("[plot] WARNING: README has no RESULT markers; printing instead")
    print(block)
    print(f"\n[plot] verdict: {verdict}  (fail={g.fail} withheld={g.withheld})")
    return 1 if (g.fail or g.withheld) else 0


def make_plots(exact: dict, relax: dict) -> list[str]:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:  # pragma: no cover
        print(f"[plot] matplotlib unavailable ({e}); skipping figures")
        return []
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    made: list[str] = []

    fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.6))

    # (a) profile and pointwise error, relax ladder.
    fine = max((ny for ny in RELAX_NY if complete(relax[ny])), default=None)
    if fine is not None:
        d = relax[fine]
        ax[0].plot(d["u_exact"], d["y"], "k-", lw=2.4, label=r"exact  $u = U\,y/H$")
        ax[0].plot(d["u"], d["y"], "o", ms=3.5, mfc="none", color="tab:red",
                   label=f"solver, relax ny={fine}")
        ax[0].set_xlabel("$u$  [m/s]")
        ax[0].set_ylabel("$y$  [m]")
        ax[0].set_title("(a) steady Couette profile")
        ax[0].legend(fontsize=8)
        ax[0].grid(alpha=0.3)

    # (b) tau through the channel, exact-profile read, all levels.
    for ny in EXACT_NY:
        d = exact[ny]
        if not complete(d):
            continue
        te = d["tau_exact_Pa"]
        dev = [t / te - 1.0 for t in d["face_tau_Pa"]]
        ax[1].plot(dev, d["face_y"], ".-", ms=3, lw=0.8, label=f"ny={ny}")
    ax[1].axvline(0.0, color="k", lw=1.2)
    for s in (-BAND_EXACT_TAU, BAND_EXACT_TAU):
        ax[1].axvline(s, color="tab:green", ls="--", lw=1.0)
    ax[1].set_xlabel(r"$\sigma_{xy}^{\rm solver}/(\mu U/H) - 1$")
    ax[1].set_ylabel("face $y$  [m]")
    ax[1].set_title("(b) solver's own viscous flux at every y face\n"
                    "(exact-profile read; green = B4 band)")
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=0.3)

    # (c) the ladder.
    rel = [(ny, relax[ny]) for ny in RELAX_NY if complete(relax[ny])]
    if len(rel) >= 2:
        dy = [d["dy_m"] for _, d in rel]
        ve = [d["max_rel_vel_err"] for _, d in rel]
        te = [max(abs(d["tau_lo_rel_err"]), abs(d["tau_hi_rel_err"])) for _, d in rel]
        ax[2].loglog(dy, ve, "o-", label="max rel velocity error")
        ax[2].loglog(dy, [max(t, 1e-18) for t in te], "s-", label="worse-wall tau error")
        ax[2].axhline(BAND_RELAX_VEL, color="tab:green", ls="--", lw=1.2,
                      label=f"B1/B2 band {BAND_RELAX_VEL:.0e}")
        o = fit_order(dy, ve)
        ax[2].set_title("(c) relax ladder: error floor is the\n"
                        "start-up transient, not truncation\n"
                        f"(fitted slope {o:+.2f}; NOT an order)"
                        if o is not None else "(c) relax ladder")
    ax[2].set_xlabel(r"$\Delta y$  [m]")
    ax[2].set_ylabel("relative error")
    ax[2].legend(fontsize=8)
    ax[2].grid(alpha=0.3, which="both")

    fig.suptitle("bench_viscous_analytic — steady planar Couette, "
                 r"$u = U y/H$ and $\sigma_{xy} = \mu U/H$ "
                 "(Brennen, Internet Book on Fluid Dynamics, Eq. Bib7)",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    p = PLOT_DIR / "validation.png"
    fig.savefig(p, dpi=130)
    plt.close(fig)
    made.append(str(p.relative_to(REPO)))
    return made


# ────────────────────────────────── main ──────────────────────────────────────

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--gate", action="store_true",
                    help="re-gate the committed JSON; writes nothing")
    ap.add_argument("--hosts", default="mini-1,mini-2")
    ap.add_argument("--slots", type=int, default=2,
                    help="concurrent mac-run jobs per host")
    a = ap.parse_args()
    hosts = [h.strip() for h in a.hosts.split(",") if h.strip()]
    if a.plan:
        return stage_plan()
    if a.build:
        return stage_build(hosts)
    if a.run:
        return stage_run(hosts, a.slots)
    if a.plot:
        return stage_plot(write=True)
    if a.gate:
        return stage_plot(write=False)
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
