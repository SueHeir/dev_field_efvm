#!/usr/bin/env python3
"""Drive the bench_mms_order ladders, recompute every order independently, and
regenerate the committed plots and the README verdict table.

The Rust drivers decide PASS/FAIL themselves; this script re-derives the observed
order of accuracy from the emitted CSVs and the *same* declared bands in
bands.toml, so a mistake in the Rust gate does not pass silently. When this
invocation actually ran the drivers, a disagreement between the driver exit
status and this script's verdict is itself reported as a failure; under
--no-run there is no driver verdict to compare against.

Usage
-----
    sweep.py                 # run every path locally (release binaries), then plot
    sweep.py --mac           # dispatch the four uniform paths to the Mac minis
                             # concurrently via ~/projects/fleet/bin/mac-run
    sweep.py --no-run        # replot + re-verdict from the committed CSVs
    sweep.py --levels 16,32  # shorter ladder (smoke)

The p4est/MPI paths are never sent to the Macs: there is no p4est build there.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

CASE = Path(__file__).resolve().parent
ROOT = CASE.parents[1]
RESULTS = CASE / "results"
PLOTS = CASE / "plots"
BANDS = CASE / "bands.toml"

UNIFORM_PATHS = ["euler-hllc1", "euler-muscl2", "ns-hllc1", "ns-muscl2"]
FOREST_PATH = "euler-muscl2-forest"
NORMS = ["l1", "l2", "linf"]
VARS = ["rho", "rho_u", "rho_v", "rho_e"]

# Paul Tol "bright" — colourblind-safe, prints legibly in greyscale order.
C = {
    "l1": "#4477AA",
    "l2": "#EE6677",
    "linf": "#228833",
    "band": "#BBBBBB",
    "ref": "#999999",
    "pass": "#228833",
    "fail": "#EE6677",
}


# ── data ─────────────────────────────────────────────────────────────────────
def load_bands() -> dict:
    with BANDS.open("rb") as f:
        return tomllib.load(f)


def band_for(bands: dict, path_id: str, region: str, norm: str):
    for p in bands["path"]:
        if p["id"] == path_id:
            return p.get(f"{region}_{norm}"), p
    raise SystemExit(f"no declared band for path {path_id}")


def read_csv(path: Path) -> dict:
    """-> {(ranks, region, var, norm): [(h, err, scale), ...] sorted coarse→fine}"""
    out = defaultdict(list)
    meta = {}
    with path.open() as f:
        for row in csv.DictReader(f):
            key = (int(row["ranks"]), row["region"], row["var"], row["norm"])
            out[key].append((float(row["h"]), float(row["err"]), float(row["scale"])))
            meta[(int(row["ranks"]), float(row["h"]))] = {
                "n": int(row["n"]),
                "n_cells": int(row["n_cells"]),
                "steps": int(row["steps"]),
                "t_final": float(row["t_final"]),
                "residual_ratio": float(row["residual_ratio"]),
            }
    for k in out:
        out[k] = sorted(set(out[k]), key=lambda t: -t[0])  # coarse (large h) first
    return {"series": dict(out), "meta": meta}


def orders(errs: list[float], r: float) -> list[float]:
    """Roy2004MMS Eq. (14): p_k = ln(L_{k+1}/L_k)/ln(r), coarse→fine pairs."""
    return [
        math.log(errs[i] / errs[i + 1]) / math.log(r) if errs[i] > 0 and errs[i + 1] > 0 else float("nan")
        for i in range(len(errs) - 1)
    ]


def fitted(hs: list[float], errs: list[float]) -> float:
    pts = [(math.log(h), math.log(e)) for h, e in zip(hs, errs) if e > 0]
    n = len(pts)
    if n < 2:
        return float("nan")
    sx = sum(p[0] for p in pts)
    sy = sum(p[1] for p in pts)
    sxx = sum(p[0] ** 2 for p in pts)
    sxy = sum(p[0] * p[1] for p in pts)
    return (n * sxy - sx * sy) / (n * sxx - sx * sx)


# ── running ──────────────────────────────────────────────────────────────────
def run_uniform_local(path_id: str, levels: str | None) -> int:
    cmd = [
        "cargo", "run", "--release", "-p", "dev_field_efvm", "--bin", "bench_mms_order",
        "--", "--path", path_id,
        "--bands", str(BANDS.relative_to(ROOT)),
        "--out-dir", str(RESULTS.relative_to(ROOT)),
    ]
    if levels:
        cmd += ["--levels", levels]
    print("+", " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=ROOT).returncode


def run_uniform_mac(path_ids: list[str], levels: str | None) -> int:
    """Launch one mac-run job per path so both Macs work at once (Liz's rule)."""
    mac = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
    procs = []
    for pid in path_ids:
        inner = (
            "cargo run --release -p dev_field_efvm --bin bench_mms_order -- "
            f"--path {pid} --bands examples/bench_mms_order/bands.toml "
            "--out-dir examples/bench_mms_order/results"
        )
        if levels:
            inner += f" --levels {levels}"
        cmd = [str(mac), "--host", "auto", "--pull", "examples/bench_mms_order/results", "--", inner]
        print("+", " ".join(cmd), flush=True)
        log = open(RESULTS / f"{pid}.maclog", "w")
        procs.append((pid, subprocess.Popen(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT), log))
    rc = 0
    for pid, p, log in procs:
        code = p.wait()
        log.close()
        print(f"[mac-run] {pid}: exit {code} (log: results/{pid}.maclog)")
        rc = rc or code
    return rc


def run_forest(ranks: list[int], levels: str | None) -> int:
    exe = ROOT / "target" / "release" / "bench_mms_order_forest"
    if not exe.exists():
        print(f"! {exe} not built (needs --features mpi_backend); skipping forest paths")
        return 0
    rc = 0
    for np_ in ranks:
        cmd = ["mpirun", "-np", str(np_), str(exe),
               "--bands", str(BANDS.relative_to(ROOT)),
               "--out-dir", str(RESULTS.relative_to(ROOT))]
        if levels:
            cmd += ["--levels", levels]
        print("+", " ".join(cmd), flush=True)
        rc = rc or subprocess.run(cmd, cwd=ROOT).returncode
    return rc


# ── verdict ──────────────────────────────────────────────────────────────────
def verdict(bands: dict) -> tuple[list[dict], dict]:
    r = float(bands["global"]["refinement_ratio"])
    floor = float(bands["global"]["error_floor_rel"])
    rows = []
    data = {}
    for pid in UNIFORM_PATHS:
        f = RESULTS / f"{pid}.csv"
        if not f.exists():
            print(f"! missing {f}; run the sweep first")
            continue
        data[(pid, 1)] = read_csv(f)
    for np_ in bands["rank_invariance"]["ranks"]:
        f = RESULTS / f"{FOREST_PATH}.np{np_}.csv"
        if f.exists():
            data[(FOREST_PATH, np_)] = read_csv(f)

    for (pid, np_), d in sorted(data.items()):
        for (ranks, region, var, norm), series in sorted(d["series"].items()):
            b, _spec = band_for(bands, pid, region, norm)
            if b is None:
                continue
            hs = [s[0] for s in series]
            errs = [s[1] for s in series]
            scale = series[-1][2]
            ps = orders(errs, r)
            finest = ps[-1] if ps else float("nan")
            prev = ps[-2] if len(ps) >= 2 else float("nan")
            spec = _spec
            asym = abs(finest - prev)
            mono = all(b2 < a2 for a2, b2 in zip(errs, errs[1:]))
            above = errs[-1] > floor * max(scale, 1.0)
            ok = (
                mono
                and b[0] <= finest <= b[1]
                and asym <= float(spec["asym_tol"])
                and above
            )
            rows.append(dict(
                path=pid, ranks=ranks, region=region, var=var, norm=norm,
                hs=hs, errs=errs, orders=ps, finest=finest, prev=prev,
                fit=fitted(hs, errs), band=b, asym=asym,
                asym_tol=float(spec["asym_tol"]), monotone=mono,
                above_floor=above, formal=float(spec["formal_order"]), ok=ok,
            ))
    return rows, data


def rank_invariance(rows: list[dict], bands: dict) -> list[dict]:
    tol = float(bands["rank_invariance"]["order_tol"])
    base = {
        (r["norm"], r["var"]): r["finest"]
        for r in rows if r["path"] == FOREST_PATH and r["ranks"] == 1
    }
    out = []
    for r in rows:
        if r["path"] != FOREST_PATH or r["ranks"] == 1:
            continue
        ref = base.get((r["norm"], r["var"]))
        if ref is None:
            continue
        d = abs(r["finest"] - ref)
        out.append(dict(ranks=r["ranks"], var=r["var"], norm=r["norm"],
                        p=r["finest"], p1=ref, delta=d, tol=tol, ok=d <= tol))
    return out


# ── plots ────────────────────────────────────────────────────────────────────
def _tidy_log_x(ax, hs):
    """Label the actual mesh rungs instead of matplotlib's decade minor ticks.

    Each ladder spans barely one decade (h goes 6.25e-2 -> 3.9e-3 over five
    levels), and in that regime the default LogFormatter labels minor ticks too:
    `4x10^-3`, `6x10^-3`, `10^-2`, `2x10^-2` ... all printed on top of one
    another, which is what the first committed version of these plots did. One
    tick per rung is both readable and more informative, since the rungs are the
    only x values that exist.
    """
    from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter

    hs = sorted({float(h) for h in hs})
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.xaxis.set_major_locator(FixedLocator(hs))
    ax.xaxis.set_major_formatter(FixedFormatter([f"{h:.3g}" for h in hs]))
    ax.tick_params(axis="x", labelsize=6.5, rotation=45)


def plot_all(rows: list[dict], data: dict, bands: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS.mkdir(exist_ok=True)
    by = {(r["path"], r["ranks"], r["region"], r["var"], r["norm"]): r for r in rows}

    # ---- Figure 1: error vs h, one panel per path ---------------------------
    panels = [(p, 1, "full") for p in UNIFORM_PATHS]
    forest_ranks = sorted({r["ranks"] for r in rows if r["path"] == FOREST_PATH})
    fig, axes = plt.subplots(2, 3, figsize=(14.0, 7.6), dpi=150)
    axes = axes.ravel()
    for ax, (pid, np_, region) in zip(axes, panels):
        formal = None
        for norm in NORMS:
            r = by.get((pid, np_, region, "rho", norm))
            if not r:
                continue
            formal = r["formal"]
            ax.loglog(r["hs"], r["errs"], "o-", color=C[norm], lw=1.6, ms=5,
                      label=f"{norm.upper()}  p={r['finest']:.2f}")
        if formal:
            h0, e0 = r["hs"][0], r["errs"][0]
            for p, ls in ((1.0, ":"), (2.0, "--")):
                ax.loglog(r["hs"], [e0 * (h / h0) ** p for h in r["hs"]], ls,
                          color=C["ref"], lw=1.0, label=f"slope {p:g}")
        if formal is None:
            # No CSV for this path (not run, or the run failed). Leave an
            # explicitly empty panel rather than crashing the whole replot, so a
            # partial sweep still produces usable figures.
            ax.set_title(f"{pid}\n(no data)", fontsize=9)
            ax.text(0.5, 0.5, "no data", ha="center", va="center",
                    transform=ax.transAxes, fontsize=9, color=C["ref"])
            ax.set_xticks([])
            ax.set_yticks([])
            continue
        ax.set_title(f"{pid}\nrho error, full domain (formal order {formal:g})", fontsize=9)
        _tidy_log_x(ax, r["hs"])
        ax.set_xlabel("cell size h [m]")
        ax.set_ylabel("discretization error in rho")
        ax.grid(True, which="both", alpha=0.22)
        ax.legend(fontsize=7, loc="lower right")

    # forest panel
    ax = axes[4]
    for i, np_ in enumerate(forest_ranks):
        r = by.get((FOREST_PATH, np_, "full", "rho", "l1"))
        if not r:
            continue
        ax.loglog(r["hs"], r["errs"], ["o-", "s--", "^:"][i % 3],
                  color=list(C.values())[i], lw=1.5, ms=5,
                  label=f"np={np_}  p(L1)={r['finest']:.2f}")
    if forest_ranks:
        rr = by.get((FOREST_PATH, forest_ranks[0], "full", "rho", "l1"))
        if rr:
            h0, e0 = rr["hs"][0], rr["errs"][0]
            ax.loglog(rr["hs"], [e0 * (h / h0) ** 2 for h in rr["hs"]], "--",
                      color=C["ref"], lw=1.0, label="slope 2")
    ax.set_title(f"{FOREST_PATH}\nrho L1, p4est 2:1 jump, 1/2/4 MPI ranks", fontsize=9)
    if forest_ranks and rr:
        _tidy_log_x(ax, rr["hs"])
    ax.set_xlabel("coarse-half cell size h [m]")
    ax.set_ylabel("L1 error in rho")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(fontsize=7, loc="lower right")

    # observed-order-vs-h panel (Roy Fig. 8 style)
    ax = axes[5]
    mid_ticks = []
    for pid, marker in zip(UNIFORM_PATHS, ["o", "s", "^", "v"]):
        r = by.get((pid, 1, "interior", "rho", "l1"))
        if not r:
            continue
        mids = [math.sqrt(a * b) for a, b in zip(r["hs"], r["hs"][1:])]
        mid_ticks = mids if len(mids) > len(mid_ticks) else mid_ticks
        ax.semilogx(mids, r["orders"], marker + "-", lw=1.4, ms=5, label=pid)
    for y in (1.0, 2.0):
        ax.axhline(y, color=C["ref"], lw=0.9, ls="--")
    ax.set_title("observed order vs mesh level (rho, L1, interior)\n"
                 "flat = asymptotic range reached", fontsize=9)
    if mid_ticks:
        _tidy_log_x(ax, mid_ticks)
    ax.set_xlabel("cell size h [m] (pair midpoint)")
    ax.set_ylabel("observed order p")
    ax.set_ylim(0, 3)
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(fontsize=7, loc="lower left")

    fig.suptitle("bench_mms_order — observed order of accuracy by the method of manufactured "
                 "solutions (Roy2004MMS)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(PLOTS / "validation.png")
    plt.close(fig)

    # ---- Figure 2: finest-pair order per check, against its declared band ---
    keys = [r for r in rows if r["var"] in VARS]
    keys.sort(key=lambda r: (r["path"], r["ranks"], r["region"], NORMS.index(r["norm"]), VARS.index(r["var"])))
    fig, ax = plt.subplots(figsize=(max(10.0, 0.22 * len(keys)), 5.4), dpi=150)
    xs = range(len(keys))
    for x, r in zip(xs, keys):
        lo, hi = r["band"]
        ax.add_patch(plt.Rectangle((x - 0.42, lo), 0.84, hi - lo,
                                   facecolor=C["band"], edgecolor="none", alpha=0.55,
                                   zorder=1))
        ax.plot([x], [r["finest"]], "o", ms=4.5, zorder=3,
                color=C["pass"] if r["ok"] else C["fail"])
    ax.set_xticks(list(xs))
    ax.set_xticklabels(
        [f"{r['path'].replace('euler-','E-').replace('ns-','N-')}"
         f"{'' if r['ranks'] == 1 else '/np' + str(r['ranks'])}"
         f"·{r['region'][:3]}·{r['var']}·{r['norm']}" for r in keys],
        rotation=90, fontsize=5.5,
    )
    for y in (1.0, 2.0):
        ax.axhline(y, color=C["ref"], lw=0.9, ls="--")
    ax.set_ylabel("observed order on the finest pair")
    ax.set_ylim(0, 3)
    n_fail = sum(1 for r in keys if not r["ok"])
    ax.set_title(f"every gated check against its band declared in bands.toml — "
                 f"{len(keys) - n_fail}/{len(keys)} inside band "
                 f"(green = PASS, red = FAIL, grey = declared band)", fontsize=9)
    ax.grid(True, axis="y", alpha=0.22)
    fig.tight_layout()
    fig.savefig(PLOTS / "order_by_check.png")
    plt.close(fig)
    _ = data


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-run", action="store_true")
    ap.add_argument("--mac", action="store_true")
    ap.add_argument("--levels", default=None)
    ap.add_argument("--ranks", default=None, help="comma list for the forest MPI repeat")
    args = ap.parse_args()

    RESULTS.mkdir(exist_ok=True)
    bands = load_bands()
    ranks = ([int(x) for x in args.ranks.split(",")] if args.ranks
             else list(bands["rank_invariance"]["ranks"]))

    run_rc = 0
    if not args.no_run:
        if args.mac:
            run_rc |= run_uniform_mac(UNIFORM_PATHS, args.levels)
        else:
            for pid in UNIFORM_PATHS:
                run_rc |= run_uniform_local(pid, args.levels)
        run_rc |= run_forest(ranks, args.levels)

    rows, data = verdict(bands)
    if not rows:
        raise SystemExit("no results to analyse")
    ri = rank_invariance(rows, bands)
    plot_all(rows, data, bands)

    # ---- console + README ---------------------------------------------------
    print("\n=== independent re-verdict (sweep.py, from the CSVs) ===")
    hdr = f"{'path':26} {'np':>3} {'region':>8} {'var':>6} {'norm':>5} {'p_fine':>7} {'p_prev':>7} {'fit':>6} {'band':>13} {'':>5}"
    print(hdr)
    for r in rows:
        print(f"{r['path']:26} {r['ranks']:>3} {r['region']:>8} {r['var']:>6} {r['norm']:>5} "
              f"{r['finest']:>7.3f} {r['prev']:>7.3f} {r['fit']:>6.3f} "
              f"[{r['band'][0]:.2f},{r['band'][1]:.2f}] {'PASS' if r['ok'] else 'FAIL':>5}")
    if ri:
        print("\nrank-invariance of the observed order (forest):")
        for q in ri:
            print(f"  np={q['ranks']} {q['var']:>6} {q['norm']:>5}: p={q['p']:.3f} vs "
                  f"p(np=1)={q['p1']:.3f}  |Δ|={q['delta']:.3f} <= {q['tol']:.2f}  "
                  f"{'PASS' if q['ok'] else 'FAIL'}")

    per_path: dict[tuple[str, int], bool] = {}
    for r in rows:
        k = (r["path"], r["ranks"])
        per_path[k] = per_path.get(k, True) and r["ok"]
    ri_ok = all(q["ok"] for q in ri) if ri else None

    print("\nPER-PATH VERDICT")
    for (pid, np_), ok in sorted(per_path.items()):
        label = pid if np_ == 1 and pid != FOREST_PATH else f"{pid} (np={np_})"
        print(f"  {label:44} {'PASS' if ok else 'FAIL'}")
    if ri_ok is not None:
        print(f"  {'rank-invariance of observed order':44} {'PASS' if ri_ok else 'FAIL'}")

    write_readme(rows, data, per_path, ri, bands)

    all_ok = all(per_path.values()) and (ri_ok is not False)
    write_gate_json(rows, per_path, ri, all_ok)
    print(f"\nOVERALL: {'PASS' if all_ok else 'FAIL'}  (rust driver exit {run_rc})")
    # The Rust drivers gate themselves; this script re-derives every order from
    # the CSVs and gates again. If a driver run happened in THIS invocation and
    # the two verdicts disagree, that is a bug in one of the two gates and is
    # reported as a failure regardless of which way it points. (Under --no-run no
    # driver ran, so run_rc carries no verdict and nothing is compared.)
    if not args.no_run and (run_rc == 0) != all_ok:
        print(f"! VERDICT DISAGREEMENT: Rust driver exit {run_rc} "
              f"({'PASS' if run_rc == 0 else 'FAIL'}) vs sweep.py "
              f"{'PASS' if all_ok else 'FAIL'} — one of the two gates is wrong. "
              f"(A non-zero run_rc can also mean the driver or mac-run failed to "
              f"run at all; check the logs before concluding it is a gate bug.)")
        return 1
    return 0 if all_ok else 1


def write_gate_json(rows, per_path, ri, all_ok) -> None:
    """Emit `results/gate.json`: every gated check, its band and its verdict.

    Why this file exists. `examples/VALIDATION.md` is generated by
    `tools/registry.py` from one `bench.toml` per benchmark, and the whole point
    of that generator is that a row's numbers are *read out of* a committed
    result file at generate time instead of typed into the fragment, so a gate
    that drifts turns the index red by itself. The ladder CSVs are the primary
    evidence, but they hold errors, not verdicts: the observed orders, the
    asymptotic-range checks and the PASS/FAIL words are computed here. So they
    are written here too, in the one machine-readable place, derived in the same
    pass that prints them and rewrites the README -- never retyped.

    It is therefore a *view* of the CSVs, not a second source of truth: delete
    it and `sweep.py --no-run` rebuilds it identically from the committed
    ladders.
    """
    doc = {
        "overall": "PASS" if all_ok else "FAIL",
        "n_paths": len(per_path) + (1 if ri else 0),
        "n_paths_pass": sum(1 for ok in per_path.values() if ok)
                        + (1 if ri and all(q["ok"] for q in ri) else 0),
        "n_checks": len(rows),
        "n_checks_in_band": sum(1 for r in rows if r["ok"]),
        "paths": [
            {
                "path": pid,
                "ranks": np_,
                "label": pid if np_ == 1 and pid != FOREST_PATH
                         else f"{pid} (np={np_})",
                "verdict": "PASS" if ok else "FAIL",
                "ok": ok,
            }
            for (pid, np_), ok in sorted(per_path.items())
        ],
        "checks": [
            {
                "path": r["path"], "ranks": r["ranks"], "region": r["region"],
                "var": r["var"], "norm": r["norm"],
                "p_finest": r["finest"], "p_prev": r["prev"],
                "asym": r["asym"], "asym_tol": r["asym_tol"],
                "fit": r["fit"],
                "band_lo": r["band"][0], "band_hi": r["band"][1],
                "formal_order": r["formal"],
                "monotone": r["monotone"], "above_floor": r["above_floor"],
                "ok": r["ok"], "verdict": "PASS" if r["ok"] else "FAIL",
            }
            for r in rows
        ],
        "rank_invariance": [
            {
                "ranks": q["ranks"], "var": q["var"], "norm": q["norm"],
                "p": q["p"], "p_np1": q["p1"], "delta": q["delta"],
                "tol": q["tol"], "ok": q["ok"],
                "verdict": "PASS" if q["ok"] else "FAIL",
            }
            for q in ri
        ],
        "rank_invariance_verdict": (
            None if not ri else
            ("PASS" if all(q["ok"] for q in ri) else "FAIL")
        ),
    }
    out = RESULTS / "gate.json"
    out.write_text(json.dumps(doc, indent=2, sort_keys=False) + "\n",
                   encoding="utf-8")
    print(f"wrote {out}")


def write_readme(rows, data, per_path, ri, bands) -> None:
    """Rewrite the measured-numbers section of README.md between the markers."""
    md = [
        "<!-- BEGIN GENERATED: regenerate with `python3 examples/bench_mms_order/sweep.py --no-run` -->",
        "",
        "![observed order of accuracy](plots/validation.png)",
        "",
        "![every gated check against its declared band](plots/order_by_check.png)",
        "",
        "### Measured result",
        "",
        "| path | ranks | region | variable | norm | observed order (finest pair) | previous pair | \\|Δp\\| | whole-ladder fit | declared band | verdict |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        md.append(
            f"| `{r['path']}` | {r['ranks']} | {r['region']} | `{r['var']}` | {r['norm'].upper()} | "
            f"{r['finest']:.3f} | {r['prev']:.3f} | {r['asym']:.3f} | {r['fit']:.3f} | "
            f"[{r['band'][0]:.2f}, {r['band'][1]:.2f}] | **{'PASS' if r['ok'] else 'FAIL'}** |"
        )
    md += ["", "### Ladder detail (cells, steps, end time, residual relaxation)", "",
           "| path | ranks | N | cells | steps | t_final [s] | final residual / initial |",
           "|---|---|---|---|---|---|---|"]
    for (pid, np_), d in sorted(data.items()):
        for (ranks, h), m in sorted(d["meta"].items(), key=lambda kv: kv[0][1], reverse=True):
            md.append(f"| `{pid}` | {ranks} | {m['n']} | {m['n_cells']} | {m['steps']} | "
                      f"{m['t_final']:.4e} | {m['residual_ratio']:.3e} |")
    if ri:
        md += ["", "### Rank invariance of the observed order (p4est forest)", "",
               "| ranks | variable | norm | p | p at np=1 | \\|Δ\\| | tolerance | verdict |",
               "|---|---|---|---|---|---|---|---|"]
        for q in ri:
            md.append(f"| {q['ranks']} | `{q['var']}` | {q['norm'].upper()} | {q['p']:.3f} | "
                      f"{q['p1']:.3f} | {q['delta']:.3f} | {q['tol']:.2f} | "
                      f"**{'PASS' if q['ok'] else 'FAIL'}** |")
    md += ["", "### Per-path PASS/FAIL", ""]
    for (pid, np_), ok in sorted(per_path.items()):
        label = pid if np_ == 1 and pid != FOREST_PATH else f"{pid} (np={np_})"
        md.append(f"- `{label}` — **{'PASS' if ok else 'FAIL'}**")
    if ri:
        md.append(f"- rank-invariance of the observed order — "
                  f"**{'PASS' if all(q['ok'] for q in ri) else 'FAIL'}**")
    md += ["", "<!-- END GENERATED -->"]

    readme = CASE / "README.md"
    text = readme.read_text(encoding="utf-8")
    begin = "<!-- BEGIN GENERATED"
    end = "<!-- END GENERATED -->"
    if begin in text and end in text:
        head = text[: text.index(begin)]
        tail = text[text.index(end) + len(end) :]
        readme.write_text(head + "\n".join(md) + tail, encoding="utf-8")
        print(f"\nupdated {readme}")
    else:
        print(f"\n! {readme} has no GENERATED markers; measured table not written")


if __name__ == "__main__":
    raise SystemExit(main())
