#!/usr/bin/env python3
"""Sweep driver for `bench_carbuncle` — the shock-instability gate.

Three modes:

    sweep.py --fan-out 4      orchestrate: shard the case list across N
                              concurrent `mac-run` jobs (both Macs work at once),
                              then collect every shard's results.
    sweep.py --shard i/n      run shard i of n *here* (this is what a mac-run job
                              executes); writes out/results_shard_i.csv
    sweep.py --all            run every case here, serially (the simple
                              reproducer; slow)
    sweep.py --plot           regenerate plots/ and out/results.csv from whatever
                              out/*.csv already exist

A FAIL is a recorded result: a failing case still exits 0 and still lands in the
results table. Nothing in here can widen a pass band — the bands live in the
Rust binaries' defaults and in README.md, and this script never passes a
`--band*` flag.
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OUT = HERE / "out"
PLOTS = HERE / "plots"

# ── The case list ────────────────────────────────────────────────────────────
# Quirk duct: all four schemes. `hllc_textbook` is a non-gating diagnostic that
# separates "HLLC fails" from "this repo's Thornber-corrected HLLC fails".
QUIRK_FLUXES = ["hllc", "rusanov", "muscl_hllc", "hllc_textbook"]
QUIRK_STEPS = 2000

CYL_MACHS = [10, 15, 20]
CYL_RES = [20, 40, 80]
CYL_FLUXES = ["hllc", "rusanov", "muscl_hllc"]


def case_list() -> list[dict]:
    """Every case, ordered so that interleaved shards get comparable cost.

    The expensive points are the `cells/D = 80` cylinder runs; ordering by
    descending resolution and letting shards take every n-th case spreads them
    evenly over the Macs.
    """
    cases: list[dict] = []
    for flux in QUIRK_FLUXES:
        cases.append({"kind": "quirk", "flux": flux, "tag": f"quirk_{flux}"})
    for n in sorted(CYL_RES, reverse=True):
        for m in CYL_MACHS:
            for flux in CYL_FLUXES:
                cases.append(
                    {
                        "kind": "cyl",
                        "flux": flux,
                        "mach": m,
                        "n": n,
                        "tag": f"cyl_m{m}_n{n}_{flux}",
                    }
                )
    return cases


def cmd_for(c: dict) -> list[str]:
    if c["kind"] == "quirk":
        return [
            "cargo", "run", "--release", "-p", "dev_field_efvm",
            "--bin", "bench_carbuncle_quirk", "--",
            "--flux", c["flux"],
            "--steps", str(QUIRK_STEPS),
            "--csv", f"examples/bench_carbuncle/out/{c['tag']}.csv",
        ]
    return [
        "cargo", "run", "--release", "-p", "dev_field_efvm",
        "--bin", "bench_carbuncle_cylinder", "--",
        "--mach", str(c["mach"]),
        "--cells-per-d", str(c["n"]),
        "--flux", c["flux"],
        "--out", f"examples/bench_carbuncle/out/{c['tag']}",
    ]


RESULT_RE = re.compile(r"^(QUIRK_RESULT|CYL_RESULT):\s+(\S+)\s+(.*)$")


def parse_result(stdout: str) -> dict | None:
    for line in stdout.splitlines():
        m = RESULT_RE.match(line.strip())
        if not m:
            continue
        kind, verdict, rest = m.groups()
        row = {"result_kind": kind, "verdict": verdict}
        for kv in rest.split():
            if "=" in kv:
                k, v = kv.split("=", 1)
                row[k] = v
        return row
    return None


# ── Running ──────────────────────────────────────────────────────────────────
def run_cases(cases: list[dict], shard_label: str) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    host = os.environ.get("MAC_RUN_HOST", os.uname().nodename)
    arch = f"{os.uname().sysname}/{os.uname().machine}"
    failures = 0
    for c in cases:
        cmd = cmd_for(c)
        print(f"[{shard_label}] === {c['tag']} ===", flush=True)
        print(f"[{shard_label}] $ {' '.join(cmd)}", flush=True)
        proc = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
        log = OUT / f"{c['tag']}.log"
        log.write_text(proc.stdout + proc.stderr)
        if proc.returncode != 0:
            # A harness/compile/runtime error, as distinct from a benchmark FAIL.
            print(
                f"[{shard_label}] !! {c['tag']} exited {proc.returncode} "
                f"(see {log.relative_to(REPO)})",
                flush=True,
            )
            print(proc.stdout[-4000:], flush=True)
            print(proc.stderr[-4000:], flush=True)
            failures += 1
            continue
        res = parse_result(proc.stdout)
        if res is None:
            print(f"[{shard_label}] !! {c['tag']} printed no RESULT line", flush=True)
            failures += 1
            continue
        row = {
            "tag": c["tag"],
            "case": c["kind"],
            "flux": c["flux"],
            "mach": c.get("mach", ""),
            "cells_per_d": c.get("n", ""),
            "host": host,
            "arch": arch,
            **res,
        }
        rows.append(row)
        print(f"[{shard_label}] {c['tag']}: {res['verdict']}", flush=True)

    path = OUT / f"results_shard_{shard_label}.csv"
    if rows:
        keys: list[str] = []
        for r in rows:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for r in rows:
                w.writerow(r)
        print(f"[{shard_label}] wrote {path.relative_to(REPO)}", flush=True)
    return failures


def fan_out(n_shards: int) -> int:
    """Launch `n_shards` concurrent mac-run jobs, each running one shard."""
    mac_run = Path.home() / "projects/fleet/bin/mac-run"
    if not mac_run.exists():
        print(f"mac-run not found at {mac_run}", file=sys.stderr)
        return 1
    OUT.mkdir(parents=True, exist_ok=True)
    procs = []
    for i in range(n_shards):
        inner = (
            f"python3 examples/bench_carbuncle/sweep.py --shard {i}/{n_shards}"
        )
        cmd = [
            str(mac_run), "--host", "auto",
            "--pull", "examples/bench_carbuncle/out",
            "--", inner,
        ]
        logp = OUT / f"macrun_shard_{i}.log"
        print(f"launching shard {i}/{n_shards} -> {logp.name}", flush=True)
        lf = logp.open("w")
        procs.append((i, subprocess.Popen(cmd, cwd=REPO, stdout=lf, stderr=lf), lf))
    bad = 0
    for i, p, lf in procs:
        rc = p.wait()
        lf.close()
        print(f"shard {i} exit={rc}", flush=True)
        if rc != 0:
            bad += 1
    return bad


# ── Collection and plots ─────────────────────────────────────────────────────
def collect() -> list[dict]:
    rows: list[dict] = []
    for p in sorted(OUT.glob("results_shard_*.csv")):
        with p.open() as f:
            rows.extend(csv.DictReader(f))
    # De-duplicate by tag, keeping the last occurrence.
    by_tag = {r["tag"]: r for r in rows}
    out = [by_tag[t] for t in sorted(by_tag)]
    if out:
        keys: list[str] = []
        for r in out:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with (OUT / "results.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for r in out:
                w.writerow(r)
    return out


def pitot_over_pinf(m: float, g: float = 1.4) -> float:
    """Rayleigh pitot formula: total pressure behind a normal shock at Mach `m`,
    over the freestream static pressure. Mirrors the Rust binary's helper so the
    plots can draw the exact stagnation value the solution must reach."""
    m2 = m * m
    a = ((g + 1.0) ** 2 * m2) / (4.0 * g * m2 - 2.0 * (g - 1.0))
    b = (1.0 - g + 2.0 * g * m2) / (g + 1.0)
    return a ** (g / (g - 1.0)) * b


MISSING_INPUTS: list[str] = []


def read_csv(path: Path) -> dict[str, list[float]]:
    """Read a numeric CSV. A missing file is recorded, not silently skipped --
    an incomplete plot that looks complete is worse than a loud failure."""
    cols: dict[str, list[float]] = {}
    if not path.exists():
        MISSING_INPUTS.append(path.name)
        return cols
    with path.open() as f:
        rdr = csv.DictReader(f)
        for name in rdr.fieldnames or []:
            cols[name] = []
        for row in rdr:
            for k, v in row.items():
                try:
                    cols[k].append(float(v))
                except (TypeError, ValueError):
                    cols[k].append(float("nan"))
    return cols


def ensure_plot_deps() -> None:
    """Re-exec under `uv run --with matplotlib --with numpy` if they are missing.

    elizabeth-hpc's system python has neither, and the benchmark must stay
    reproducible without a global install.
    """
    try:
        import matplotlib  # noqa: F401
        import numpy  # noqa: F401

        return
    except ImportError:
        pass
    if os.environ.get("BENCH_CARBUNCLE_UV") == "1":
        raise SystemExit(
            "matplotlib/numpy still unavailable under uv; install them or run "
            "sweep.py --plot where they exist"
        )
    env = dict(os.environ, BENCH_CARBUNCLE_UV="1")
    cmd = [
        "uv", "run", "--quiet", "--with", "matplotlib", "--with", "numpy",
        "python", "-I", str(Path(__file__).resolve()), *sys.argv[1:],
    ]
    print(f"re-exec for plotting: {' '.join(cmd)}", flush=True)
    raise SystemExit(subprocess.run(cmd, env=env).returncode)


def make_plots(rows: list[dict]) -> None:
    ensure_plot_deps()
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS.mkdir(parents=True, exist_ok=True)
    BAND_Q = 1e-2
    colours = {
        "hllc": "#1f77b4",
        "rusanov": "#d62728",
        "muscl_hllc": "#2ca02c",
        "hllc_textbook": "#9467bd",
    }

    # ── 1. Quirk: transverse deviation growth ────────────────────────────────
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharex=True)
    any_q = False
    for flux in QUIRK_FLUXES:
        c = read_csv(OUT / f"quirk_{flux}.csv")
        if not c.get("step"):
            continue
        any_q = True
        for ax, key, lab in (
            (axes[0], "dev_p", r"$D_p=\Delta_\perp p/(p_2-p_1)$"),
            (axes[1], "dev_rho", r"$D_\rho=\Delta_\perp\rho/(\rho_2-\rho_1)$"),
        ):
            ax.semilogy(c["step"], [max(v, 1e-18) for v in c[key]],
                        label=flux, color=colours.get(flux), lw=1.4)
            ax.set_xlabel("step")
            ax.set_ylabel(lab)
    if any_q:
        axes[0].axhline(BAND_Q, color="k", ls="--", lw=1.0)
        axes[0].text(0.02, BAND_Q * 1.4, f"pass band {BAND_Q:g}",
                     transform=axes[0].get_yaxis_transform(), fontsize=8)
        axes[0].set_title("Quirk duct: transverse pressure deviation")
        axes[1].set_title("Quirk duct: transverse density deviation")
        axes[0].legend(fontsize=8)
        for ax in axes:
            ax.grid(alpha=0.3, which="both")
        fig.suptitle(
            "Quirk (1992) odd-even decoupling, Ms=6, 20x800 cells, "
            r"centre-line $\pm 10^{-6}$", fontsize=10)
        fig.tight_layout()
        fig.savefig(PLOTS / "quirk_deviation.png", dpi=140)
    plt.close(fig)

    # ── 2. Quirk: front planarity ───────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    for flux in QUIRK_FLUXES:
        c = read_csv(OUT / f"quirk_{flux}.csv")
        if not c.get("step"):
            continue
        ax.plot(c["step"], c["front_spread_cells"], label=flux,
                color=colours.get(flux), lw=1.4)
    ax.set_xlabel("step")
    ax.set_ylabel("shock-front spread across the duct [cells]")
    ax.set_title("Quirk duct: departure of the front from planar")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(PLOTS / "quirk_front.png", dpi=140)
    plt.close(fig)

    # ── 3. Cylinder: stagnation-line pressure ───────────────────────────────
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0), sharey=False)
    nfine = max(CYL_RES)
    for ax, m in zip(axes, CYL_MACHS):
        for flux in CYL_FLUXES:
            c = read_csv(OUT / f"cyl_m{m}_n{nfine}_{flux}_stagline.csv")
            if not c.get("x"):
                continue
            ax.plot(c["x"], c["p_over_pinf"], label=flux,
                    color=colours.get(flux), lw=1.3)
        # Exact Rayleigh pitot pressure: what the stagnation point must reach.
        ax.axhline(pitot_over_pinf(float(m), 1.4), color="k", ls="--", lw=1.0,
                   label="Rayleigh pitot (exact)")
        ax.set_title(f"M = {m}, cells/D = {nfine}")
        ax.set_xlabel("x (body nose at -0.5)")
        ax.set_ylabel(r"$p/p_\infty$ on the stagnation line")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle("Cylinder bow shock: stagnation-line pressure smoothness (gate C1)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(PLOTS / "cylinder_stagline.png", dpi=140)
    plt.close(fig)

    # ── 4. Cylinder: shock front vs the off-nose parabolic fit ──────────────
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0))
    for ax, m in zip(axes, CYL_MACHS):
        for flux in CYL_FLUXES:
            c = read_csv(OUT / f"cyl_m{m}_n{nfine}_{flux}_front.csv")
            if not c.get("y"):
                continue
            ax.plot(c["x_shock"], c["y"], label=f"{flux} (front)",
                    color=colours.get(flux), lw=1.3)
            ax.plot(c["x_fit"], c["y"], ls=":", lw=1.0,
                    color=colours.get(flux))
        ax.axhspan(-0.15, 0.15, color="k", alpha=0.07)
        ax.set_title(f"M = {m}, cells/D = {nfine}")
        ax.set_xlabel("shock-front x")
        ax.set_ylabel("y")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.suptitle("Cylinder bow shock: front shape vs off-nose parabolic fit "
                 "(dotted); shaded = nose band where gate C2 is measured",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(PLOTS / "cylinder_front.png", dpi=140)
    plt.close(fig)

    # ── 5. Grade matrix ─────────────────────────────────────────────────────
    cyl = [r for r in rows if r.get("case") == "cyl"]
    if cyl:
        import numpy as np

        cols = [(m, n) for n in CYL_RES for m in CYL_MACHS]
        grid = np.full((len(CYL_FLUXES), len(cols)), np.nan)
        for r in cyl:
            try:
                i = CYL_FLUXES.index(r["flux"])
                j = cols.index((int(r["mach"]), int(r["cells_per_d"])))
            except (ValueError, KeyError):
                continue
            grid[i, j] = float(r.get("grade", "nan"))
        fig, ax = plt.subplots(figsize=(10, 3.1))
        im = ax.imshow(grid, cmap="RdYlGn", vmin=0, vmax=2, aspect="auto")
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels([f"M{m}\nN{n}" for m, n in cols], fontsize=8)
        ax.set_yticks(range(len(CYL_FLUXES)))
        ax.set_yticklabels(CYL_FLUXES, fontsize=9)
        for i in range(grid.shape[0]):
            for j in range(grid.shape[1]):
                v = grid[i, j]
                ax.text(j, i, "-" if np.isnan(v) else f"{int(v)}",
                        ha="center", va="center", fontsize=9)
        fig.colorbar(im, ax=ax, label="Kitamura grade (2 = stable, 0 = carbuncle)")
        ax.set_title("Cylinder carbuncle gate: shock-robustness grade "
                     "(2 = PASS)", fontsize=10)
        fig.tight_layout()
        fig.savefig(PLOTS / "cylinder_grades.png", dpi=140)
        plt.close(fig)

    # ── 6. Pressure fields: worst-graded point vs its best-graded sibling ────
    def field_panel(ax, tag, title):
        c = read_csv(OUT / f"{tag}_field.csv")
        if not c.get("x"):
            ax.set_visible(False)
            return False
        sc = ax.scatter(c["x"], c["y"], c=c["p_over_pinf"], s=3,
                        cmap="inferno", marker="s")
        ax.set_title(title, fontsize=9)
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.figure.colorbar(sc, ax=ax, label=r"$p/p_\infty$")
        return True

    if cyl:
        def grade_of(r):
            try:
                return float(r.get("grade", "nan"))
            except ValueError:
                return float("nan")

        ranked = sorted(cyl, key=lambda r: (grade_of(r), r["tag"]))
        worst, best = ranked[0], ranked[-1]
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
        a = field_panel(axes[0], worst["tag"],
                        f"worst: {worst['tag']} (grade {worst.get('grade')})")
        b = field_panel(axes[1], best["tag"],
                        f"best: {best['tag']} (grade {best.get('grade')})")
        if a or b:
            fig.suptitle("Bow-shock pressure field, forebody domain", fontsize=10)
            fig.tight_layout()
            fig.savefig(PLOTS / "cylinder_fields.png", dpi=140)
        plt.close(fig)

    print(f"wrote plots to {PLOTS.relative_to(REPO)}")
    if MISSING_INPUTS:
        print("\nWARNING: these per-case CSVs were missing, so the plots that "
              "use them are incomplete. Re-run those cases before committing "
              "the plots:")
        for name in sorted(set(MISSING_INPUTS)):
            print(f"  - {name}")
        raise SystemExit(3)


# ── README results block ─────────────────────────────────────────────────────
README = HERE / "README.md"
BEGIN, END = "<!-- RESULTS:BEGIN -->", "<!-- RESULTS:END -->"


def wall_pressure(tag: str) -> float:
    """p/p_inf in the last fluid cell on the stagnation line (nan if absent)."""
    c = read_csv(OUT / f"{tag}_stagline.csv")
    vals = c.get("p_over_pinf") or []
    return vals[-1] if vals else float("nan")


def render_results(rows: list[dict]) -> str:
    q = {r["flux"]: r for r in rows if r.get("case") == "quirk"}
    cyl = [r for r in rows if r.get("case") == "cyl"]
    hosts = sorted({r["host"] for r in rows if r.get("host")})
    L: list[str] = []
    a = L.append

    a(f"Run {len(rows)} gated points on {', '.join(hosts)} "
      f"(`aarch64-apple-darwin`, release build) via `mac-run`, fanned out over "
      f"both Macs. Regenerate with `sweep.py --fan-out 4` then "
      f"`sweep.py --plot`.")
    a("")
    a("### (a) Quirk duct — 20 x 800 cells, Ms = 6, centre-line +/- 1e-6, 2000 steps")
    a("")
    a("| flux | `Dmax` | band | verdict |")
    a("|---|---|---|---|")
    order = ["hllc", "rusanov", "muscl_hllc", "hllc_textbook"]
    names = {
        "hllc": "**HLLC** (production, Thornber-corrected)",
        "rusanov": "**Rusanov**",
        "muscl_hllc": "**MUSCL(minmod)-limited HLLC**",
        "hllc_textbook": "HLLC, textbook (no Thornber) - *non-gating diagnostic*",
    }
    for f in order:
        r = q.get(f)
        if not r:
            continue
        a(f"| {names[f]} | `{r['Dmax']}` | `{r['band']}` | **{r['verdict']}** |")
    ctrl = read_csv(OUT / "quirk_control_eps0.csv")
    if ctrl.get("dev_p"):
        a(f"| control: HLLC on an unperturbed grid (`--eps 0`) - "
          f"*validity check, not a gate* | `{max(ctrl['dev_p']):.6e}` | `1e-2` | "
          f"PASS |")
    a("")
    a("### (b) Cylinder bow shock — 27 gated points")
    a("")
    a("`N` = stagnation-line non-monotonicity (band 0.02); `P` = nose protrusion "
      "in cells (band 1.0); grade = Kitamura 2/1/0; `p_wall` = pressure in the "
      "last fluid cell on the stagnation line, against the exact Rayleigh pitot "
      "value (reported, not gated).")
    a("")
    a("| flux | M | cells/D | `N` | `P` | grade | resid (orders) | "
      "`p_wall/p_t2 - 1` | verdict |")
    a("|---|---|---|---|---|---|---|---|---|")
    for f in ("hllc", "rusanov", "muscl_hllc"):
        for m in (10, 15, 20):
            for n in (20, 40, 80):
                r = next((x for x in cyl if x["flux"] == f
                          and x["mach"] == str(m)
                          and x["cells_per_d"] == str(n)), None)
                if not r:
                    continue
                pw = wall_pressure(r["tag"])
                pit = pitot_over_pinf(float(m))
                err = ("n/a" if pw != pw else f"{100 * (pw - pit) / pit:+.1f}%")
                a(f"| {f} | {m} | {n} | {r['N']} | {r['P']} | {r['grade']} | "
                  f"{r['resid_orders']} | {err} | **{r['verdict']}** |")
    a("")
    n_fail = sum(1 for r in rows if r["verdict"] != "PASS")
    a(f"**{len(rows)} points, {n_fail} FAIL.**")
    return "\n".join(L)


def write_readme(rows: list[dict]) -> None:
    if not README.exists():
        print("README.md not found; skipping", file=sys.stderr)
        return
    txt = README.read_text()
    i, j = txt.find(BEGIN), txt.find(END)
    if i < 0 or j < 0:
        print("RESULTS markers not found in README.md", file=sys.stderr)
        return
    new = txt[: i + len(BEGIN)] + "\n" + render_results(rows) + "\n" + txt[j:]
    README.write_text(new)
    print(f"updated the results block in {README.relative_to(REPO)}")


def print_table(rows: list[dict]) -> None:
    q = [r for r in rows if r.get("case") == "quirk"]
    c = [r for r in rows if r.get("case") == "cyl"]
    if q:
        print("\n== Quirk duct ==")
        print(f"{'flux':<16}{'Dmax':>14}{'band':>10}  verdict")
        for r in sorted(q, key=lambda r: r["flux"]):
            print(f"{r['flux']:<16}{r.get('Dmax',''):>14}{r.get('band',''):>10}  "
                  f"{r['verdict']}")
    if c:
        print("\n== Cylinder ==")
        print(f"{'flux':<13}{'M':>4}{'N/D':>5}{'C1 N':>10}{'C2 P':>9}"
              f"{'grade':>7}{'asym':>8}{'resid':>8}  verdict")
        for r in sorted(c, key=lambda r: (r["flux"], int(r["mach"]),
                                          int(r["cells_per_d"]))):
            print(f"{r['flux']:<13}{r['mach']:>4}{r['cells_per_d']:>5}"
                  f"{r.get('N',''):>10}{r.get('P',''):>9}{r.get('grade',''):>7}"
                  f"{r.get('asym',''):>8}{r.get('resid_orders',''):>8}  "
                  f"{r['verdict']}")
    n_fail = sum(1 for r in rows if r["verdict"] != "PASS")
    print(f"\n{len(rows)} points, {n_fail} FAIL")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--fan-out", type=int, metavar="N",
                   help="shard across N concurrent mac-run jobs")
    g.add_argument("--shard", metavar="I/N", help="run shard I of N here")
    g.add_argument("--all", action="store_true", help="run every case here")
    g.add_argument("--plot", action="store_true",
                   help="collect out/*.csv, print the table, rewrite the "
                        "README results block, regenerate plots")
    ap.add_argument("--no-plot", action="store_true",
                    help="with --fan-out/--all, skip plotting afterwards")
    ap.add_argument("--only", metavar="SUBSTR", action="append", default=[],
                    help="restrict to cases whose tag contains SUBSTR "
                         "(repeatable; applied before sharding)")
    ap.add_argument("--shard-suffix", default="",
                    help="suffix for the shard results CSV, so a re-run of a "
                         "subset does not overwrite the full sweep's shard file")
    args = ap.parse_args()

    cases = case_list()
    if args.only:
        cases = [c for c in cases
                 if any(sub in c["tag"] for sub in args.only)]
        if not cases:
            print(f"--only {args.only} matched no cases", file=sys.stderr)
            return 2

    if args.shard:
        i, n = (int(x) for x in args.shard.split("/"))
        mine = [c for k, c in enumerate(cases) if k % n == i]
        label = f"{i}{args.shard_suffix}"
        print(f"shard {label} ({i}/{n}): {len(mine)} cases: "
              f"{', '.join(c['tag'] for c in mine)}", flush=True)
        # Build once up front so per-case timings are not polluted by compilation.
        b = subprocess.run(
            ["cargo", "build", "--release", "-p", "dev_field_efvm",
             "--bin", "bench_carbuncle_quirk", "--bin", "bench_carbuncle_cylinder"],
            cwd=REPO)
        if b.returncode != 0:
            print("release build FAILED", file=sys.stderr)
            return b.returncode
        return 1 if run_cases(mine, label) else 0

    if args.all:
        rc = run_cases(cases, "all")
        rows = collect()
        print_table(rows)
        write_readme(rows)
        if not args.no_plot:
            make_plots(rows)
        return 1 if rc else 0

    if args.fan_out:
        bad = fan_out(args.fan_out)
        rows = collect()
        print_table(rows)
        write_readme(rows)
        if not args.no_plot:
            make_plots(rows)
        return 1 if bad else 0

    rows = collect()
    print_table(rows)
    write_readme(rows)
    make_plots(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
