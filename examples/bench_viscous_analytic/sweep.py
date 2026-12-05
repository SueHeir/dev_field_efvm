#!/usr/bin/env python3
"""`bench_viscous_analytic` sweep driver — build once, fan the ladders across
both Mac minis, then gate and plot from committed JSON.

    sweep.py --plan     # print the case list and the pass bands; no compute
    sweep.py --build    # cargo build --release, once per Mac host
    sweep.py --run      # launch every case concurrently, split across the Macs
    sweep.py --plot     # fit the ladders, apply the bands, write out/json/verdict.json,
                        # regenerate plots/ and the README tables

Stage shape is copied from `bench_carbuncle/sweep.py`, for the same reasons:
one JSON per case pulled the moment that case finishes, a hard per-case wall
clock recorded as `stop_reason`, and plots as a separate stage over committed
JSON so the figures regenerate from a fresh clone with no Mac.

`--run` uses `mac-run --no-sync`: mac-run's upload is `rsync -a --delete`, so a
concurrent upload would delete another running case's JSON before it could be
pulled. `--build` is the single upload point, so it must be re-run after any
source edit even when nothing needs recompiling.

THE PASS BANDS BELOW WERE FIXED BEFORE THE SOLVER WAS EVER RUN, from a
standalone Python model of the same discretisation (central 2nd-order diffusion,
SSP-RK3, mirror ghosts). README Sec. 3 records that model's predictions. Do not
edit a band to make a case pass; record the FAIL.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
REL = "examples/bench_viscous_analytic"
JSON_DIR = HERE / "out" / "json"
LOG_DIR = HERE / "out" / "log"
PLOT_DIR = HERE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
HOSTS = ["mini-1", "mini-2"]

CAP = 900  # hard per-case wall clock [s]

# ── ladders ──────────────────────────────────────────────────────────────────
NY_SPACE = [64, 128, 256, 512]       # Case A spatial ladder
NY_THICK = 512                       # Case A momentum-thickness grid
NY_TIME = 32                         # Case A temporal ladder grid
DT_TIME = [4.0e-5, 2.0e-5, 1.0e-5, 5.0e-6]   # gated temporal ladder
DT_TIME_EXTRA = [8.0e-5]             # reported, NOT in the fit: stability probe
DT_TIME_REF = 1.25e-6                # self-convergence reference
NY_COUETTE = [32, 64, 128]           # Case B grids

# ── pass bands (fixed in advance; see module docstring) ──────────────────────
BANDS = {
    # Case A
    "A1_spatial_order_min": 1.8,          # 2nd-order operator; model gives 2.00
    "A1_finest_l2_max": 3.0e-5,           # model gives 7.4e-6 at ny=512, t=T1
    "A1_far_field_leak_max": 1.0e-5,      # u(y_top)/U; exact erfc there is 5.6e-7
    "A2_temporal_order_min": 2.5,         # SSP-RK3; model gives 2.99
    "A3_theta_exponent_lo": 0.48,         # exact 1/2
    "A3_theta_exponent_hi": 0.52,
    "A3_theta_ratio_tol": 0.01,           # |theta/theta_exact - 1|
    # Case B
    "B1_max_rel_vel_err": 1.0e-3,         # discrete solution is exact; transient only
    "B2_tau_wall_rel_err": 1.0e-3,        # relax run, full solver loop
    "B2_tau_all_faces_rel_dev": 5.0e-3,   # constant-stress check, relax run
    "B3_tau_exact_ic_rel_err": 1.0e-10,   # exact-profile IC: round-off only
    "B3_rhs_resid_over_scale": 1.0e-6,    # operator annihilates the exact profile
}


# ── case list ────────────────────────────────────────────────────────────────

def cases() -> list[dict]:
    out: list[dict] = []
    for ny in NY_SPACE:
        out.append(dict(id=f"stokes_space_ny{ny}", bin="bench_viscous_stokes", gated=True,
                        args=["--mode", "space", "--ny", str(ny)]))
    out.append(dict(id=f"stokes_thickness_ny{NY_THICK}", bin="bench_viscous_stokes", gated=True,
                    args=["--mode", "thickness", "--ny", str(NY_THICK), "--samples", "7"]))
    for dt in DT_TIME + DT_TIME_EXTRA + [DT_TIME_REF]:
        out.append(dict(id=f"stokes_time_dt{dt:.3e}", bin="bench_viscous_stokes",
                        gated=(dt in DT_TIME),
                        args=["--mode", "time", "--ny", str(NY_TIME), "--dt", repr(dt)]))
    for ny in NY_COUETTE:
        out.append(dict(id=f"couette_relax_ny{ny}", bin="bench_viscous_couette", gated=True,
                        args=["--mode", "relax", "--ny", str(ny), "--tau-mult", "16"]))
        out.append(dict(id=f"couette_exact_ny{ny}", bin="bench_viscous_couette", gated=True,
                        args=["--mode", "exact", "--ny", str(ny)]))
    return out


def plan() -> int:
    cs = cases()
    print(f"{len(cs)} cases ({sum(1 for c in cs if c['gated'])} gated), "
          f"hard per-case cap {CAP}s\n")
    for c in cs:
        print(f"  {'GATED' if c['gated'] else '     '}  {c['id']:34} "
              f"{c['bin']} {' '.join(c['args'])}")
    print("\npass bands (fixed before any solver run):")
    for k, v in BANDS.items():
        print(f"  {k:34} {v:g}")
    return 0


# ── stage: --build ───────────────────────────────────────────────────────────

def build(hosts: list[str]) -> int:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cmd = ("cargo build --release "
           "--bin bench_viscous_stokes --bin bench_viscous_couette")
    rcs: dict[str, int] = {}

    def one(host: str) -> None:
        log = LOG_DIR / f"build_{host}.log"
        print(f"[build] {host}: {cmd}", flush=True)
        with log.open("w") as fh:
            rcs[host] = subprocess.call([str(MAC_RUN), "--host", host, "--", cmd],
                                        stdout=fh, stderr=subprocess.STDOUT)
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


# ── stage: --run ─────────────────────────────────────────────────────────────

def remote_command(c: dict) -> str:
    jrel = f"{REL}/out/json/{c['id']}.json"
    lrel = f"{REL}/out/log/{c['id']}.log"
    inner = " ".join(["cargo", "run", "--release", "--bin", c["bin"], "--"]
                     + c["args"] + ["--out", jrel, "--max-seconds", str(CAP)])
    return (
        f"mkdir -p {REL}/out/json {REL}/out/log && "
        f'export BENCH_HOST="${{MAC_RUN_HOST:-$(hostname -s)}}" && '
        f"timeout -k 10 {CAP + 120} {inner} > {lrel} 2>&1; "
        f'rc=$?; echo "[case {c["id"]}] rc=$rc host=$BENCH_HOST"; '
        f"tail -25 {lrel}; exit $rc"
    )


def run_one(c: dict, host: str | None) -> dict:
    jrel = f"{REL}/out/json/{c['id']}.json"
    lrel = f"{REL}/out/log/{c['id']}.log"
    jpath = REPO / jrel
    if jpath.exists():
        jpath.unlink()
    t0 = time.time()
    if host is None:  # local fallback (mac-fleet skill: only when no Mac)
        print(f"[run ] {c['id']:34} -> local (elizabeth-hpc)", flush=True)
        inner = (["cargo", "run", "--release", "--bin", c["bin"], "--"]
                 + c["args"] + ["--out", jrel, "--max-seconds", str(CAP)])
        env = dict(os.environ)
        env["BENCH_HOST"] = "elizabeth-hpc"
        (REPO / lrel).parent.mkdir(parents=True, exist_ok=True)
        with (REPO / lrel).open("w") as fh:
            rc = subprocess.call(["timeout", "-k", "10", str(CAP + 120)] + inner,
                                 cwd=REPO, stdout=fh, stderr=subprocess.STDOUT, env=env)
    else:
        print(f"[run ] {c['id']:34} -> {host}", flush=True)
        argv = [str(MAC_RUN), "--host", host, "--no-sync",
                "--pull", jrel, "--pull", lrel, "--", remote_command(c)]
        with (LOG_DIR / f"{c['id']}.macrun.log").open("w") as fh:
            rc = subprocess.call(argv, stdout=fh, stderr=subprocess.STDOUT)
    wall = time.time() - t0

    if jpath.exists():
        try:
            rec = json.loads(jpath.read_text())
            print(f"[run ] {c['id']:34} ok  stop_reason={rec.get('stop_reason')}  "
                  f"wall={rec.get('wall_seconds')}s  host={rec.get('host')}  rc={rc}",
                  flush=True)
            return dict(id=c["id"], rc=rc, ok=True)
        except json.JSONDecodeError as e:
            print(f"[run ] {c['id']:34} JSON UNPARSEABLE: {e}", flush=True)
    reason = ("killed_by_harness_timeout" if rc in (124, 137)
              else "mac_unavailable" if rc == 75
              else "ssh_failed" if rc == 255
              else f"no_json_rc_{rc}")
    jpath.parent.mkdir(parents=True, exist_ok=True)
    jpath.write_text(json.dumps(dict(
        id=c["id"], stop_reason=reason, verdict="NO_RESULT", gated=c["gated"],
        wall_seconds=round(wall, 1), host=str(host),
        note=f"no JSON produced; rc={rc}; see out/log/{c['id']}.macrun.log"),
        indent=2) + "\n")
    print(f"[run ] {c['id']:34} NO_RESULT  stop_reason={reason}  rc={rc}", flush=True)
    return dict(id=c["id"], rc=rc, ok=False)


def run(hosts: list[str], jobs_per_host: int) -> int:
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    cs = cases()
    # Heaviest first, so the long tail starts early and both Macs stay busy.
    weight = {c["id"]: (int(c["id"].split("ny")[-1]) if "ny" in c["id"] else 1) for c in cs}
    cs.sort(key=lambda c: -weight[c["id"]])
    slots = [h for h in hosts for _ in range(jobs_per_host)] or [None]
    results: list[dict] = []
    lock = threading.Lock()
    queue = list(cs)

    def worker(host):
        while True:
            with lock:
                if not queue:
                    return
                c = queue.pop(0)
            r = run_one(c, host)
            with lock:
                results.append(r)

    ts = [threading.Thread(target=worker, args=(h,)) for h in slots]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    bad = [r["id"] for r in results if not r["ok"]]
    print(f"\n[run ] {len(results)} cases, {len(bad)} without usable JSON")
    if bad:
        print("[run ] no result: " + ", ".join(sorted(bad)))
    return 0  # a FAIL is evidence; --plot decides the verdicts


# ── stage: --plot (fit, gate, figures, README tables) ────────────────────────

def need_plot_libs() -> None:
    try:
        import matplotlib  # noqa: F401
        import numpy  # noqa: F401
        return
    except ImportError:
        pass
    if os.environ.get("_VA_UV"):
        sys.exit("matplotlib/numpy unavailable even under uv")
    os.environ["_VA_UV"] = "1"
    os.execvp("uv", ["uv", "run", "--quiet", "--with", "matplotlib", "--with", "numpy",
                     "python", str(Path(__file__).resolve()), *sys.argv[1:]])


def load(cid: str) -> dict | None:
    p = JSON_DIR / f"{cid}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text())
    except json.JSONDecodeError:
        return None


def fit_order(xs, ys):
    import numpy as np
    lx, ly = np.log(np.asarray(xs, float)), np.log(np.asarray(ys, float))
    return float(np.polyfit(lx, ly, 1)[0])


def verdict(ok: bool | None) -> str:
    return "PASS" if ok is True else ("FAIL" if ok is False else "INCOMPLETE")


def plot() -> int:
    need_plot_libs()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    gates: list[dict] = []
    agg: dict = {"bands": BANDS, "gates": gates}

    def gate(name, measured, band, ok, note=""):
        gates.append(dict(name=name, measured=measured, band=band,
                          result=verdict(ok), note=note))

    # ── A1: spatial ladder ──────────────────────────────────────────────────
    space = [(ny, load(f"stokes_space_ny{ny}")) for ny in NY_SPACE]
    have = [(ny, r) for ny, r in space if r and r.get("stop_reason") == "complete"]
    agg["A1_levels"] = [dict(ny=ny, dy=r["dy_m"], dt=r["dt_s"], re_cell=r["re_cell"],
                             wall_seconds=r.get("wall_seconds"), host=r.get("host"),
                             samples=r["samples"]) for ny, r in have]
    if len(have) == len(NY_SPACE):
        dys = [r["dy_m"] for _, r in have]
        for si in range(3):
            errs = [r["samples"][si]["l2_rel"] for _, r in have]
            t = have[0][1]["samples"][si]["t_target_s"]
            o = fit_order(dys, errs)
            gate(f"A1 spatial fitted order @ t={t:g} s", o,
                 f">= {BANDS['A1_spatial_order_min']}",
                 o >= BANDS["A1_spatial_order_min"])
            gate(f"A1 finest-grid L2 @ t={t:g} s", errs[-1],
                 f"<= {BANDS['A1_finest_l2_max']:g}",
                 errs[-1] <= BANDS["A1_finest_l2_max"])
            agg[f"A1_order_t{si}"] = o
            agg[f"A1_errs_t{si}"] = errs
        leak = max(abs(s["u_top_over_U"]) for _, r in have for s in r["samples"])
        gate("A1 far-field leak max |u(y_top)|/U", leak,
             f"<= {BANDS['A1_far_field_leak_max']:g}",
             leak <= BANDS["A1_far_field_leak_max"],
             "domain tall enough that the slip far-field BC is never reached")
        agg["A1_far_field_leak"] = leak
    else:
        missing = [ny for ny, r in space if (ny, r) not in have]
        gate("A1 spatial ladder", None, "4 complete levels", None,
             f"incomplete levels: {missing}")

    # ── A2: temporal ladder (self-convergence against the finest dt) ────────
    ref = load(f"stokes_time_dt{DT_TIME_REF:.3e}")
    lad = [(dt, load(f"stokes_time_dt{dt:.3e}")) for dt in DT_TIME]
    extra = [(dt, load(f"stokes_time_dt{dt:.3e}")) for dt in DT_TIME_EXTRA]
    def diff(r, rr):
        a, b = np.asarray(r["u"], float), np.asarray(rr["u"], float)
        return float(np.sqrt(np.mean((a - b) ** 2)) / r["constants"]["U_wall_m_s"])
    if ref and all(r and r.get("stop_reason") == "complete" for _, r in lad):
        es = [diff(r, ref) for _, r in lad]
        o = fit_order([dt for dt, _ in lad], es)
        gate("A2 temporal fitted self-convergence order", o,
             f">= {BANDS['A2_temporal_order_min']}",
             o >= BANDS["A2_temporal_order_min"],
             f"ny={NY_TIME} fixed, reference dt={DT_TIME_REF:g} s")
        agg["A2_order"] = o
        agg["A2_levels"] = [dict(dt=dt, cfl_effective=r["cfl_effective"],
                                 l2_vs_ref=e, l2_vs_exact=r["l2_rel_vs_exact"],
                                 nsteps=r["nsteps"], host=r.get("host"))
                            for (dt, r), e in zip(lad, es)]
        agg["A2_extra_non_gating"] = [
            dict(dt=dt, cfl_effective=(r or {}).get("cfl_effective"),
                 l2_vs_ref=(diff(r, ref) if r and r.get("stop_reason") == "complete" else None),
                 l2_vs_exact=(r or {}).get("l2_rel_vs_exact"),
                 stop_reason=(r or {}).get("stop_reason", "NO_RESULT"))
            for dt, r in extra]
    else:
        gate("A2 temporal ladder", None, "4 complete levels + reference", None,
             "missing or incomplete temporal runs")

    # ── A3: momentum-thickness growth ───────────────────────────────────────
    th = load(f"stokes_thickness_ny{NY_THICK}")
    if th and th.get("stop_reason") == "complete":
        e = th["theta_t_exponent"]
        gate("A3 theta(t) fitted exponent", e,
             f"[{BANDS['A3_theta_exponent_lo']}, {BANDS['A3_theta_exponent_hi']}]",
             BANDS["A3_theta_exponent_lo"] <= e <= BANDS["A3_theta_exponent_hi"],
             "exact 1/2 from theta = 2(sqrt2-1)/sqrt(pi) * sqrt(nu t)")
        worst = max(abs(s["theta_ratio"] - 1.0) for s in th["samples"])
        gate("A3 max |theta/theta_exact - 1|", worst,
             f"<= {BANDS['A3_theta_ratio_tol']:g}",
             worst <= BANDS["A3_theta_ratio_tol"])
        agg["A3"] = dict(exponent=e, worst_ratio_dev=worst, samples=th["samples"],
                         ny=th["ny"], host=th.get("host"),
                         wall_seconds=th.get("wall_seconds"))
    else:
        gate("A3 momentum thickness", None, "complete run", None, "missing or incomplete")

    # ── B1/B2: relax runs ───────────────────────────────────────────────────
    agg["B_relax"] = []
    for ny in NY_COUETTE:
        r = load(f"couette_relax_ny{ny}")
        if not r or r.get("stop_reason") != "complete":
            gate(f"B1/B2 couette relax ny={ny}", None, "complete run", None,
                 "missing or incomplete")
            continue
        agg["B_relax"].append(dict(
            ny=ny, max_rel_vel_err=r["max_rel_vel_err"], l2=r["l2_rel_vel_err"],
            tau_lo_rel=r["tau_lo_rel_err"], tau_hi_rel=r["tau_hi_rel_err"],
            tau_faces_dev=r["tau_max_rel_dev_all_faces"],
            transient=r["transient_residual_exp_minus_t_over_tau"],
            mach=r["mach_max"], host=r.get("host"), wall_seconds=r.get("wall_seconds"),
            control_1p5mu=r["control_tau_vs_1p5mu_rel_err"],
            control_signflip=r["control_tau_vs_sign_flipped_rel_err"]))
        gate(f"B1 max |u-u_exact|/U, ny={ny}", r["max_rel_vel_err"],
             f"<= {BANDS['B1_max_rel_vel_err']:g}",
             r["max_rel_vel_err"] <= BANDS["B1_max_rel_vel_err"])
        worst_tau = max(abs(r["tau_lo_rel_err"]), abs(r["tau_hi_rel_err"]))
        gate(f"B2 wall shear rel err (both walls), ny={ny}", worst_tau,
             f"<= {BANDS['B2_tau_wall_rel_err']:g}",
             worst_tau <= BANDS["B2_tau_wall_rel_err"],
             "from the solver's own viscous stencil + BC-filled ghost")
        gate(f"B2 wall shear sign, ny={ny}",
             f"lo={'+' if r['tau_lo_sign_positive'] else '-'} "
             f"hi={'+' if r['tau_hi_sign_positive'] else '-'}",
             "both +mu U/H",
             bool(r["tau_lo_sign_positive"] and r["tau_hi_sign_positive"]))
        gate(f"B2 constant-stress dev over all faces, ny={ny}",
             r["tau_max_rel_dev_all_faces"],
             f"<= {BANDS['B2_tau_all_faces_rel_dev']:g}",
             r["tau_max_rel_dev_all_faces"] <= BANDS["B2_tau_all_faces_rel_dev"])
        # Negative controls must be rejected by the same band.
        for key, label in (("control_tau_vs_1p5mu_rel_err", "1.5 mu"),
                           ("control_tau_vs_sign_flipped_rel_err", "sign-flipped")):
            gate(f"B2 negative control ({label}) rejected, ny={ny}", r[key],
                 f"> {BANDS['B2_tau_wall_rel_err']:g}",
                 r[key] > BANDS["B2_tau_wall_rel_err"])

    # ── B3: exact-profile IC, one substep ───────────────────────────────────
    agg["B_exact"] = []
    for ny in NY_COUETTE:
        r = load(f"couette_exact_ny{ny}")
        if not r or r.get("stop_reason") != "complete":
            gate(f"B3 couette exact-IC ny={ny}", None, "complete run", None,
                 "missing or incomplete")
            continue
        agg["B_exact"].append(dict(
            ny=ny, tau_lo_rel=r["tau_lo_rel_err"], tau_hi_rel=r["tau_hi_rel_err"],
            tau_faces_dev=r["tau_max_rel_dev_all_faces"],
            rhs_over_scale=r["max_abs_rhs_rho_u_over_scale"],
            rhs_abs=r["max_abs_rhs_rho_u"], host=r.get("host"),
            noslip_delta=r.get("movingwall_vs_shipped_noslip_rel")))
        worst = r["tau_max_rel_dev_all_faces"]
        gate(f"B3 exact-IC face shear rel dev (all faces incl. walls), ny={ny}", worst,
             f"<= {BANDS['B3_tau_exact_ic_rel_err']:g}",
             worst <= BANDS["B3_tau_exact_ic_rel_err"],
             "pure discretisation read of the viscous momentum flux")
        gate(f"B3 viscous operator annihilates the exact profile, ny={ny}",
             r["max_abs_rhs_rho_u_over_scale"],
             f"<= {BANDS['B3_rhs_resid_over_scale']:g}",
             r["max_abs_rhs_rho_u_over_scale"] <= BANDS["B3_rhs_resid_over_scale"],
             "max |rhs.rho_u| / (mu U / H^2) after Flux, one substep")

    n_gated = len(gates)
    n_pass = sum(1 for g in gates if g["result"] == "PASS")
    n_fail = sum(1 for g in gates if g["result"] == "FAIL")
    n_inc = sum(1 for g in gates if g["result"] == "INCOMPLETE")
    agg["summary"] = dict(gates=n_gated, passed=n_pass, failed=n_fail, incomplete=n_inc,
                          overall="PASS" if n_fail == 0 and n_inc == 0 else "FAIL")
    (JSON_DIR / "verdict.json").write_text(json.dumps(agg, indent=2) + "\n")

    # ── figures ─────────────────────────────────────────────────────────────
    if len(have) == len(NY_SPACE):
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for si, (ls, mk) in enumerate([("-", "o"), ("--", "s"), (":", "^")]):
            t = have[0][1]["samples"][si]["t_target_s"]
            dys = [r["dy_m"] for _, r in have]
            errs = [r["samples"][si]["l2_rel"] for _, r in have]
            ax[0].loglog(dys, errs, ls + mk, label=f"t = {t:g} s "
                                                   f"(order {agg[f'A1_order_t{si}']:.3f})")
        d0 = have[0][1]["dy_m"]
        e0 = have[0][1]["samples"][0]["l2_rel"]
        dd = np.array([r["dy_m"] for _, r in have])
        ax[0].loglog(dd, e0 * (dd / d0) ** 2, "k-", lw=0.8, alpha=0.5, label="slope 2")
        ax[0].set_xlabel(r"$\Delta y$ [m]")
        ax[0].set_ylabel(r"relative $L_2$ error of $u(y)$")
        ax[0].set_title("Case A: Stokes' first problem, spatial ladder")
        ax[0].legend(fontsize=8)
        ax[0].grid(alpha=0.3, which="both")
        pr = have[-1][1]["profiles"]
        for p, c in zip(pr, ["C0", "C1", "C2"]):
            ax[1].plot(np.asarray(p["u"]) / have[-1][1]["constants"]["U_wall_m_s"],
                       p["y"], "o", ms=3, color=c, label=f"solver, t={p['t_s']:.3g} s")
            ax[1].plot(np.asarray(p["u_exact"]) / have[-1][1]["constants"]["U_wall_m_s"],
                       p["y"], "-", lw=1, color=c, alpha=0.6)
        ax[1].set_xlabel(r"$u/U$")
        ax[1].set_ylabel(r"$y$ [m]")
        ax[1].set_ylim(0, 0.6)
        ax[1].set_title(r"$u/U = \mathrm{erfc}\,(y/2\sqrt{\nu t})$"
                        f"  (ny={have[-1][0]}); lines exact")
        ax[1].legend(fontsize=8)
        ax[1].grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(PLOT_DIR / "stokes_spatial_order.png", dpi=130)
        plt.close(fig)
        print("  plots/stokes_spatial_order.png")

    if "A2_order" in agg and "A3" in agg:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        dts = [l["dt"] for l in agg["A2_levels"]]
        es = [l["l2_vs_ref"] for l in agg["A2_levels"]]
        ax[0].loglog(dts, es, "o-", label=f"self-convergence (order {agg['A2_order']:.3f})")
        ax[0].loglog(dts, [l["l2_vs_exact"] for l in agg["A2_levels"]], "s--",
                     label="vs closed form (spatially floored)")
        dd = np.asarray(dts)
        ax[0].loglog(dd, es[0] * (dd / dts[0]) ** 3, "k-", lw=0.8, alpha=0.5,
                     label="slope 3")
        ax[0].set_xlabel(r"$\Delta t$ [s]")
        ax[0].set_ylabel(r"relative $L_2$")
        ax[0].set_title(f"Case A: temporal ladder, ny={NY_TIME}")
        ax[0].legend(fontsize=8)
        ax[0].grid(alpha=0.3, which="both")
        s = agg["A3"]["samples"]
        tt = np.asarray([x["t_s"] for x in s])
        ax[1].loglog(tt, [x["theta_m"] for x in s], "o",
                     label=f"solver (exponent {agg['A3']['exponent']:.4f})")
        ax[1].loglog(tt, [x["theta_exact_m"] for x in s], "-",
                     label=r"$\theta = 2(\sqrt2-1)/\sqrt\pi\;\sqrt{\nu t}$")
        ax[1].set_xlabel(r"$t$ [s]")
        ax[1].set_ylabel(r"$\theta$ [m]")
        ax[1].set_title(f"Case A: momentum-thickness growth (ny={agg['A3']['ny']})")
        ax[1].legend(fontsize=8)
        ax[1].grid(alpha=0.3, which="both")
        fig.tight_layout()
        fig.savefig(PLOT_DIR / "stokes_time_and_thickness.png", dpi=130)
        plt.close(fig)
        print("  plots/stokes_time_and_thickness.png")

    rl = [load(f"couette_relax_ny{ny}") for ny in NY_COUETTE]
    rl = [r for r in rl if r and r.get("stop_reason") == "complete"]
    if rl:
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for r in rl:
            U = r["constants"]["U_wall_m_s"]
            ax[0].plot(np.asarray(r["u"]) / U, r["y"], "o", ms=3,
                       label=f"solver ny={r['ny']}")
        ax[0].plot(np.asarray(rl[0]["u_exact"]) / rl[0]["constants"]["U_wall_m_s"],
                   rl[0]["y"], "k-", lw=1, label=r"exact $u = Uy/H$")
        ax[0].set_xlabel(r"$u/U$")
        ax[0].set_ylabel(r"$y$ [m]")
        ax[0].set_title("Case B: steady planar Couette profile")
        ax[0].legend(fontsize=8)
        ax[0].grid(alpha=0.3)
        for r in rl:
            te = r["constants"]["tau_exact_Pa"]
            ax[1].plot(np.asarray(r["face_tau_Pa"]) / te, r["face_y"], "o-", ms=3,
                       label=f"relax ny={r['ny']}")
        ax[1].axvline(1.0, color="k", lw=1, label=r"exact $\tau=\mu U/H$")
        ax[1].set_xlabel(r"$\tau_{\rm face}/(\mu U/H)$, from the solver's own stencil")
        ax[1].set_ylabel(r"$y$ [m]")
        ax[1].set_title("Case B: viscous momentum flux through every y face")
        ax[1].legend(fontsize=8)
        ax[1].grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(PLOT_DIR / "couette_profile_and_shear.png", dpi=130)
        plt.close(fig)
        print("  plots/couette_profile_and_shear.png")

    # ── tables ──────────────────────────────────────────────────────────────
    print()
    print(f"{'gate':62} {'measured':>15} {'band':>24}  result")
    print("-" * 112)
    for g in gates:
        m = g["measured"]
        ms = f"{m:.6e}" if isinstance(m, float) else str(m)
        print(f"{g['name']:62} {ms:>15} {g['band']:>24}  {g['result']}")
    s = agg["summary"]
    print("-" * 112)
    print(f"{s['gates']} gated checks: {s['passed']} PASS, {s['failed']} FAIL, "
          f"{s['incomplete']} INCOMPLETE  ->  OVERALL {s['overall']}")
    print(f"\nwrote {JSON_DIR / 'verdict.json'}")
    return 0 if s["overall"] == "PASS" else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--hosts", default=",".join(HOSTS))
    ap.add_argument("--jobs-per-host", type=int, default=3)
    ap.add_argument("--local", action="store_true",
                    help="run on elizabeth-hpc (only when mac-run reports no Mac)")
    a = ap.parse_args()
    if not (a.plan or a.build or a.run or a.plot):
        ap.print_help()
        return 2
    hosts = [] if a.local else [h for h in a.hosts.split(",") if h]
    rc = 0
    if a.plan:
        rc |= plan()
    if a.build:
        rc |= build(hosts) if hosts else 0
    if a.run:
        rc |= run(hosts, a.jobs_per_host)
    if a.plot:
        rc |= plot()
    return rc


if __name__ == "__main__":
    sys.exit(main())
