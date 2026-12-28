#!/usr/bin/env python3
"""Driver for `bench_shock_position` — Kitamura's two test families.

Three stages, the same split `bench_carbuncle/sweep.py` uses:

    python3 examples/bench_shock_position/sweep.py --build
    python3 examples/bench_shock_position/sweep.py --run
    python3 examples/bench_shock_position/sweep.py --plot

`--run` fans the matrix out as independent jobs, because every cell of it is a
separate short process and nothing in the matrix depends on anything else in
it. It prefers the Mac minis (`~/projects/fleet/bin/mac-run`) and falls back to
`qsub -q sim` on elizabeth-hpc; `--local` forces the fallback. Each job writes
one CSV under `out/csv/`, so a job that dies loses only its own column.

`--plot` reads **only** the committed CSVs and writes

  * `out/json/summary.json` — every number the README and
    `bench.toml` quote, so neither can drift from the run, and
  * `plots/*.png`.

It never runs a simulation, so it is safe to re-run on a checkout.

Part (c) of the parent goal (viscous stagnation heat flux vs Fay-Riddell as a
function of wall cell Reynolds number) is WITHHELD — see README §5. There is no
`--run-c`: the isothermal-wall heat-flux boundary condition it needs does not
exist in this tier yet.
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_sweeplib"))
from sweeplib import not_rewritten, record_stamps  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(HERE, "out")
CSV = os.path.join(OUT, "csv")
JSON = os.path.join(OUT, "json")
PROF = os.path.join(OUT, "profiles")
PLOTS = os.path.join(HERE, "plots")

BIN_1D = "bench_shock_position_1d"
BIN_ENTH = "bench_shock_position_enthalpy"

FLUXES = ["hllc", "rusanov"]
LIMITERS = ["none", "minmod", "mc"]
MACHS_A = [1.5, 3.0, 6.0, 10.0, 20.0]
EPSS = [round(0.1 * i, 1) for i in range(10)]
MACHS_B = [6, 10, 20]

# K-B1's band, fixed in enthalpy_cylinder.rs's module docs before the first run.
BAND_H1 = 0.05
# K-A1's residual criterion, Kitamura 2009 §III.A ("at least 3 orders").
RES_ORDERS_STABLE = 3.0


# ───────────────────────── stages ─────────────────────────


def stage_build() -> int:
    cmd = ["cargo", "build", "--release", "--example", BIN_1D, "--example", BIN_ENTH]
    print("+", " ".join(cmd))
    return subprocess.call(cmd, cwd=REPO)


def _jobs() -> list[tuple[str, list[str]]]:
    """(name, argv) for every independent job in the matrix."""
    jobs = []
    for fx in FLUXES:
        for lim in LIMITERS:
            jobs.append((
                f"sp1d_{fx}_{lim}",
                [f"./target/release/examples/{BIN_1D}", "--flux", fx, "--limiter", lim,
                 "--max-seconds", "600",
                 "--csv", f"examples/bench_shock_position/out/csv/sp1d_{fx}_{lim}.csv"],
            ))
    # The paper's own footnote says the alternative internal-state rule has
    # "minor effects on our conclusions". First order is where that is cleanest
    # to see, so the cross-check is run there and nowhere else.
    for fx in FLUXES:
        jobs.append((
            f"sp1d_{fx}_none_primitive",
            [f"./target/release/examples/{BIN_1D}", "--flux", fx, "--limiter", "none",
             "--internal", "primitive", "--max-seconds", "600",
             "--csv", f"examples/bench_shock_position/out/csv/sp1d_{fx}_none_primitive.csv"],
        ))
    # Is the M0 = 1.5 Rusanov K-A1 FAIL an instability or just slow
    # convergence? 6x the paper's run-length budget answers it. Diagnostic, not
    # gated: the gate is scored at the paper's own budget.
    jobs.append((
        "sp1d_rusanov_none_m15_long",
        [f"./target/release/examples/{BIN_1D}", "--flux", "rusanov", "--limiter", "none",
         "--mach", "1.5", "--cfl-time", "120000", "--max-seconds", "600",
         "--csv", "examples/bench_shock_position/out/csv/sp1d_rusanov_none_m15_long.csv"],
    ))
    for fx in FLUXES:
        for m in MACHS_B:
            jobs.append((
                f"enth_{fx}_m{m}",
                [f"./target/release/examples/{BIN_ENTH}", "--flux", fx, "--mach", str(m),
                 "--max-seconds", "900",
                 "--csv", f"examples/bench_shock_position/out/csv/enth_{fx}_m{m}.csv",
                 "--profile-prefix", "examples/bench_shock_position/out/profiles/"],
            ))
    return jobs


def stage_run(local: bool) -> int:
    os.makedirs(CSV, exist_ok=True)
    os.makedirs(PROF, exist_ok=True)
    mac = os.path.expanduser("~/projects/fleet/bin/mac-run")
    use_mac = (not local) and os.path.exists(mac)
    rc_all = 0
    procs = []
    for name, argv in _jobs():
        log = os.path.join(CSV, name + ".log")
        inner = " ".join(argv) + f" > examples/bench_shock_position/out/csv/{name}.log 2>&1"
        if use_mac:
            cmd = [mac, "--host", "auto", "--wait", "3600",
                   "--pull", "examples/bench_shock_position/out", "--", inner]
            print("+ mac-run", name)
            procs.append((name, subprocess.Popen(cmd, cwd=REPO,
                                                 stdout=subprocess.DEVNULL,
                                                 stderr=subprocess.DEVNULL)))
        else:
            qsub = shutil.which("qsub")
            if not qsub:
                print(f"+ (foreground) {name}", flush=True)
                rc_all |= subprocess.call(["bash", "-lc", inner], cwd=REPO)
                continue
            cmd = [qsub, "-N", name, "-q", "sim", "--", "bash", "-lc",
                   f"source ~/projects/.build-env && cd {REPO} && {inner}"]
            print("+ qsub", name)
            rc_all |= subprocess.call(cmd)
    for name, p in procs:
        rc = p.wait()
        print(f"  {name}: exit {rc}")
        rc_all |= rc
    if not use_mac and shutil.which("qsub"):
        print("\nJobs submitted to the `sim` queue. Watch them with `qstat`, then\n"
              "run `sweep.py --plot` once every CSV in out/csv/ is present.")
    return rc_all


# ───────────────────────── reduction ─────────────────────────


def _f(s: str) -> float:
    try:
        return float(s)
    except ValueError:
        return float("nan")


def read_1d() -> list[dict]:
    rows = []
    for path in sorted(glob.glob(os.path.join(CSV, "sp1d_*.csv"))):
        tag = os.path.basename(path)
        for r in csv.DictReader(open(path)):
            r["_file"] = tag
            r["_long"] = "m15_long" in tag
            rows.append(r)
    return rows


def read_enth() -> list[dict]:
    rows = []
    for path in sorted(glob.glob(os.path.join(CSV, "enth_*.csv"))):
        for r in csv.DictReader(open(path)):
            rows.append(r)
    return rows


def cell_state(r: dict) -> str:
    """The recorded outcome of one (eps, M0) cell, as the maps draw it."""
    if r["nonphysical"] == "true":
        return "NP"
    if r["stop_reason"] != "steps_complete":
        return "CUT"
    return "S" if r["stable"] == "true" else "U"


def summarise() -> dict:
    a = [r for r in read_1d() if not r["_long"]]
    a_main = [r for r in a if r["internal"] == "hugoniot"]
    a_prim = [r for r in a if r["internal"] == "primitive"]
    a_long = [r for r in read_1d() if r["_long"]]
    b = read_enth()

    s: dict = {
        "part_a": {},
        "part_a_primitive": {},
        "part_a_longrun": {},
        "part_b": {},
        "part_c": {
            "status": "WITHHELD",
            "reason": "needs an isothermal / fixed-heat-flux viscous wall BC, "
                      "which this tier does not have: field_efvm_boundary ships "
                      "NoSlipWall with no wall temperature, and the dependency "
                      "goal cfd-efvm-isothermal-wall-heatflux has not merged "
                      "(no origin/auto branch for it on 2026-12-05).",
        },
    }

    # ── part (a) ───────────────────────────────────────────────────────────
    pa = s["part_a"]
    pa["n_cells"] = len(a_main)
    pa["n_pass"] = sum(r["pass"] == "true" for r in a_main)
    pa["n_fail"] = sum(r["pass"] != "true" for r in a_main)
    pa["n_stable"] = sum(r["stable"] == "true" for r in a_main)
    pa["n_nonphysical"] = sum(r["nonphysical"] == "true" for r in a_main)
    pa["res_orders_stable_threshold"] = RES_ORDERS_STABLE
    pa["columns"] = {}
    for fx in FLUXES:
        for lim in LIMITERS:
            sub = [r for r in a_main if r["flux"] == fx and r["limiter"] == lim]
            if not sub:
                continue
            col = {
                "n_cells": len(sub),
                "n_pass": sum(r["pass"] == "true" for r in sub),
                "n_stable": sum(r["stable"] == "true" for r in sub),
                "n_nonphysical": sum(r["nonphysical"] == "true" for r in sub),
                "map": {},
                "unstable_eps_by_mach": {},
            }
            for m in MACHS_A:
                cells = [r for r in sub if _f(r["mach"]) == m]
                cells.sort(key=lambda r: _f(r["eps"]))
                col["map"][str(m)] = [cell_state(r) for r in cells]
                col["unstable_eps_by_mach"][str(m)] = [
                    _f(r["eps"]) for r in cells if cell_state(r) != "S"
                ]
            col["res_orders_min"] = min(
                (_f(r["res_orders"]) for r in sub
                 if math.isfinite(_f(r["res_orders"]))), default=float("nan"))
            col["pert_growth_max"] = max(
                (_f(r["pert_growth"]) for r in sub
                 if math.isfinite(_f(r["pert_growth"]))), default=float("nan"))
            col["drift_abs_max"] = max(
                (abs(_f(r["drift_cells"])) for r in sub
                 if math.isfinite(_f(r["drift_cells"]))), default=float("nan"))
            col["drift_abs_max_stable"] = max(
                (abs(_f(r["drift_cells"])) for r in sub
                 if r["stable"] == "true" and math.isfinite(_f(r["drift_cells"]))),
                default=float("nan"))
            col["secs_total"] = sum(_f(r["secs"]) for r in sub)
            pa["columns"][f"{fx}_{lim}"] = col

    # The headline positive finding: a flux+limiter whose stability depends on
    # eps at fixed M0 is Kitamura's one-dimensional mode, reproduced.
    eps_dependent = []
    for key, col in pa["columns"].items():
        for m, states in col["map"].items():
            if "S" in states and ("U" in states or "NP" in states):
                eps_dependent.append({"column": key, "mach": float(m),
                                      "states": states})
    pa["eps_dependent_rows"] = eps_dependent
    pa["n_eps_dependent_rows"] = len(eps_dependent)

    # ── part (a) footnote cross-check ─────────────────────────────────────
    pp = s["part_a_primitive"]
    pp["n_cells"] = len(a_prim)
    disagree = 0
    for r in a_prim:
        twin = [q for q in a_main
                if q["flux"] == r["flux"] and q["limiter"] == r["limiter"]
                and q["mach"] == r["mach"] and q["eps"] == r["eps"]]
        if twin and cell_state(twin[0]) != cell_state(r):
            disagree += 1
    pp["n_compared"] = len(a_prim)
    pp["n_state_disagreements"] = disagree
    pp["footnote_upheld"] = (disagree == 0)

    # ── part (a) run-length diagnostic ───────────────────────────────────
    pl = s["part_a_longrun"]
    if a_long:
        pl["n_cells"] = len(a_long)
        pl["cfl_time"] = _f(a_long[0]["steps"]) * _f(a_long[0]["cfl"])
        pl["res_orders_min"] = min(_f(r["res_orders"]) for r in a_long)
        pl["res_orders_max"] = max(_f(r["res_orders"]) for r in a_long)
        pl["n_stable"] = sum(r["stable"] == "true" for r in a_long)
        pl["drift_abs_max"] = max(abs(_f(r["drift_cells"])) for r in a_long)
        base = [r for r in a_main if r["flux"] == "rusanov"
                and r["limiter"] == "none" and _f(r["mach"]) == 1.5]
        pl["baseline_res_orders_max"] = max(_f(r["res_orders"]) for r in base)
        pl["verdict"] = ("slow convergence, not instability"
                         if pl["n_stable"] == pl["n_cells"]
                         else "still not converged at 6x the budget")
    else:
        pl["n_cells"] = 0

    # ── part (b) ──────────────────────────────────────────────────────────
    pb = s["part_b"]
    pb["band_h1"] = BAND_H1
    pb["n_runs"] = len(b)
    pb["columns"] = {}
    kb1_pass = kb1_total = kb2_pass = kb2_total = kb2_unevaluable = 0
    dev1_worst = 0.0
    dev_down_worst = 0.0
    for fx in FLUXES:
        for m in MACHS_B:
            sub = [r for r in b if r["flux"] == fx and _f(r["mach"]) == m]
            if not sub:
                continue
            by = {r["recon"]: r for r in sub}
            first = by.get("first_order")
            col: dict = {"mach": m, "flux": fx}
            if first is None:
                continue
            clean = (first["nonphysical"] == "false"
                     and first["stop_reason"] == "steps_complete"
                     and int(first["i_front"]) >= 0)
            col["first_order"] = {
                "dev_all": _f(first["dev_all"]),
                "dev_shock": _f(first["dev_shock"]),
                "dev_down": _f(first["dev_down"]),
                "res_orders": _f(first["res_orders"]),
                "i_front": int(first["i_front"]),
                "clean": clean,
                "secs": _f(first["secs"]),
            }
            kb1_total += 1
            kb1_ok = clean and _f(first["dev_all"]) <= BAND_H1
            kb1_pass += int(kb1_ok)
            col["K_B1_pass"] = kb1_ok
            if clean:
                dev1_worst = max(dev1_worst, _f(first["dev_all"]))
                dev_down_worst = max(dev_down_worst, _f(first["dev_down"]))
            col["second_order"] = {}
            for rec in ("muscl_minmod", "muscl_mc"):
                r = by.get(rec)
                if r is None:
                    continue
                ok_run = (r["nonphysical"] == "false"
                          and r["stop_reason"] == "steps_complete"
                          and int(r["i_front"]) >= 0)
                kb2_total += 1
                entry = {
                    "dev_all": _f(r["dev_all"]),
                    "dev_shock": _f(r["dev_shock"]),
                    "dev_down": _f(r["dev_down"]),
                    "clean": ok_run,
                    "secs": _f(r["secs"]),
                    "stop_reason": r["stop_reason"],
                }
                if not ok_run:
                    entry["K_B2_pass"] = False
                    entry["why"] = "run went non-physical; K-B2 not evaluable"
                    kb2_unevaluable += 1
                elif clean:
                    entry["ratio"] = _f(r["dev_all"]) / _f(first["dev_all"])
                    entry["K_B2_pass"] = _f(r["dev_all"]) < _f(first["dev_all"])
                    kb2_pass += int(entry["K_B2_pass"])
                else:
                    entry["K_B2_pass"] = False
                    entry["why"] = "no usable first-order reference"
                col["second_order"][rec] = entry
            pb["columns"][f"{fx}_m{m}"] = col
    pb["n_K_B1"] = kb1_total
    pb["n_K_B1_pass"] = kb1_pass
    pb["n_K_B2"] = kb2_total
    pb["n_K_B2_pass"] = kb2_pass
    pb["n_K_B2_unevaluable"] = kb2_unevaluable
    pb["dev_all_first_worst"] = dev1_worst
    pb["dev_down_first_worst"] = dev_down_worst
    # The paper's own figure for a non-H-preserving flux, for the comparison the
    # README draws. Kitamura et al. 2010 §III.B: "deviated at most 3%".
    pb["paper_deviation"] = 0.03
    pb["dev_all_over_paper"] = (dev1_worst / 0.03) if dev1_worst else float("nan")
    pb["dev_down_over_paper"] = (dev_down_worst / 0.03) if dev_down_worst else float("nan")

    s["totals"] = {
        "n_gated": pa["n_cells"] + pb["n_K_B1"] + pb["n_K_B2"],
        "n_pass": pa["n_pass"] + pb["n_K_B1_pass"] + pb["n_K_B2_pass"],
    }
    s["totals"]["n_not_pass"] = s["totals"]["n_gated"] - s["totals"]["n_pass"]
    return s


# ───────────────────────── plots ─────────────────────────


def stage_plot() -> int:
    s = summarise()
    os.makedirs(JSON, exist_ok=True)
    with open(os.path.join(JSON, "summary.json"), "w") as fh:
        json.dump(s, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(f"wrote {os.path.relpath(os.path.join(JSON, 'summary.json'), REPO)}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("matplotlib/numpy unavailable (set BENCH_PYTHON); summary.json written, "
              "plots skipped", file=sys.stderr)
        return 0

    os.makedirs(PLOTS, exist_ok=True)

    # ── (a) the eps-M0 stability maps ────────────────────────────────────
    cols = [k for k in (f"{fx}_{lim}" for fx in FLUXES for lim in LIMITERS)
            if k in s["part_a"]["columns"]]
    if cols:
        # S = stable, U = unstable (converged < 3 orders), NP = non-physical.
        code = {"S": 0, "U": 1, "NP": 2, "CUT": 3}
        cmap = matplotlib.colors.ListedColormap(
            ["#2e7d32", "#f9a825", "#c62828", "#6a1b9a"])
        fig, axes = plt.subplots(2, 3, figsize=(13.5, 6.4), sharex=True, sharey=True)
        for ax, key in zip(axes.ravel(), cols):
            col = s["part_a"]["columns"][key]
            grid = np.array([[code[c] for c in col["map"][str(m)]]
                             for m in MACHS_A])
            ax.imshow(grid, cmap=cmap, vmin=-0.5, vmax=3.5, aspect="auto")
            ax.set_title(f"{key.replace('_', ' + ')}\n"
                         f"{col['n_pass']}/{col['n_cells']} PASS, "
                         f"{col['n_stable']} stable", fontsize=9)
            ax.set_xticks(range(len(EPSS)))
            ax.set_xticklabels([f"{e:g}" for e in EPSS], fontsize=7)
            ax.set_yticks(range(len(MACHS_A)))
            ax.set_yticklabels([f"{m:g}" for m in MACHS_A], fontsize=8)
            for i in range(len(MACHS_A)):
                for j in range(len(EPSS)):
                    ax.text(j, i, col["map"][str(MACHS_A[i])][j],
                            ha="center", va="center", fontsize=6.5, color="white")
        for ax in axes[-1]:
            ax.set_xlabel(r"shock-position parameter $\varepsilon$")
        for ax in axes[:, 0]:
            ax.set_ylabel(r"$M_0$")
        handles = [matplotlib.patches.Patch(color=cmap(code[k] / 3.5 + 0.0),
                                            label=l)
                   for k, l in (("S", "stable (res >= 3 orders)"),
                                ("U", "unstable (< 3 orders)"),
                                ("NP", "non-physical"),
                                ("CUT", "wall-clock cut"))]
        handles = [matplotlib.patches.Patch(color=c, label=l) for c, l in zip(
            ["#2e7d32", "#f9a825", "#c62828", "#6a1b9a"],
            ["stable (res >= 3 orders)", "unstable (< 3 orders)",
             "non-physical", "wall-clock cut"])]
        fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=8,
                   frameon=False)
        fig.suptitle("Kitamura 2009 §III.A: 1-D steady-shock stability, "
                     r"$\varepsilon$ vs $M_0$ (50 cells, SSP-RK3)", fontsize=11)
        fig.tight_layout(rect=(0, 0.05, 1, 1))
        p = os.path.join(PLOTS, "shock_position_maps.png")
        fig.savefig(p, dpi=130)
        plt.close(fig)
        print("wrote", os.path.relpath(p, REPO))

    # ── (a) the post-shock perturbation growth ───────────────────────────
    rows = [r for r in read_1d() if not r["_long"] and r["internal"] == "hugoniot"]
    if rows:
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
        for ax, fx in zip(axes, FLUXES):
            for lim, mk in zip(LIMITERS, ("o", "s", "^")):
                sub = [r for r in rows if r["flux"] == fx and r["limiter"] == lim]
                xs, ys = [], []
                for m in MACHS_A:
                    cand = [_f(r["pert_final"]) for r in sub if _f(r["mach"]) == m
                            and math.isfinite(_f(r["pert_final"]))
                            and _f(r["pert_final"]) > 0]
                    if cand:
                        xs.append(m)
                        ys.append(max(cand))
                if xs:
                    ax.semilogy(xs, ys, marker=mk, label=lim)
            ax.set_title(f"{fx}: worst final post-shock perturbation")
            ax.set_xlabel(r"$M_0$")
            ax.set_ylabel(r"$\max_i |\rho_i - \rho_R| / \rho_R$")
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8, title="limiter")
        fig.tight_layout()
        p = os.path.join(PLOTS, "perturbation_growth.png")
        fig.savefig(p, dpi=130)
        plt.close(fig)
        print("wrote", os.path.relpath(p, REPO))

    # ── (b) H/H0 along the stagnation line ───────────────────────────────
    profs = sorted(glob.glob(os.path.join(PROF, "H_*.csv")))
    if profs:
        fig, axes = plt.subplots(2, 3, figsize=(13.5, 6.4), sharex=True)
        for ax, (fx, m) in zip(axes.ravel(),
                               [(f, mm) for f in FLUXES for mm in MACHS_B]):
            any_line = False
            for rec, style in (("first_order", "-"), ("muscl_minmod", "--"),
                               ("muscl_mc", ":")):
                path = os.path.join(PROF, f"H_{fx}_M{m}_{rec}.csv")
                if not os.path.exists(path):
                    continue
                xs, ys = [], []
                for r in csv.DictReader(open(path)):
                    xs.append(_f(r["x"]))
                    ys.append(_f(r["H_over_H0"]))
                if len(xs) < 2:
                    continue
                ax.plot(xs, ys, style, lw=1.3, label=rec)
                any_line = True
            ax.axhline(1.0, color="k", lw=0.6)
            ax.axhspan(1 - BAND_H1, 1 + BAND_H1, color="green", alpha=0.08)
            ax.set_title(f"{fx}, $M_\\infty$ = {m}", fontsize=9)
            ax.grid(alpha=0.3)
            if any_line:
                ax.legend(fontsize=7)
        for ax in axes[-1]:
            ax.set_xlabel("x (stagnation line, wall at x = -0.5)")
        for ax in axes[:, 0]:
            ax.set_ylabel(r"$H / H_0$")
        fig.suptitle("Kitamura et al. 2010 §III.B: total-enthalpy preservation "
                     r"along the stagnation line (band $\pm$5%)", fontsize=11)
        fig.tight_layout()
        p = os.path.join(PLOTS, "enthalpy_stagnation_line.png")
        fig.savefig(p, dpi=130)
        plt.close(fig)
        print("wrote", os.path.relpath(p, REPO))
    return 0


def stage_check() -> int:
    s = summarise()
    pa, pb = s["part_a"], s["part_b"]
    print(f"(a) 1-D steady shock: {pa['n_pass']}/{pa['n_cells']} cells PASS, "
          f"{pa['n_stable']} stable, {pa['n_nonphysical']} non-physical")
    print(f"    eps-dependent (flux, M0) rows — Kitamura's 1-D mode: "
          f"{pa['n_eps_dependent_rows']}")
    print(f"(b) total enthalpy: K-B1 {pb['n_K_B1_pass']}/{pb['n_K_B1']}, "
          f"K-B2 {pb['n_K_B2_pass']}/{pb['n_K_B2']} "
          f"({pb['n_K_B2_unevaluable']} not evaluable), "
          f"worst first-order dev {pb['dev_all_first_worst']:.4g} "
          f"vs band {pb['band_h1']}")
    print(f"(c) {s['part_c']['status']}: {s['part_c']['reason']}")
    print(f"TOTAL: {s['totals']['n_pass']}/{s['totals']['n_gated']} gated points PASS")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--local", action="store_true",
                    help="skip mac-run and use qsub -q sim (or the foreground)")
    a = ap.parse_args()
    if not (a.build or a.run or a.plot or a.check):
        ap.print_help()
        return 2
    rc = 0
    if a.build:
        rc |= stage_build()
    if a.run:
        argvs = [argv for _, argv in _jobs()]
        before = record_stamps(os.path.join(REPO, v[v.index("--csv") + 1]) for v in argvs)
        rc |= stage_run(a.local)
        if (a.plot or a.check) and not_rewritten(before):
            return rc or 1
    if a.plot:
        rc |= stage_plot()
    if a.check:
        rc |= stage_check()
    return rc


if __name__ == "__main__":
    sys.exit(main())
