#!/usr/bin/env python3
"""`bench_local_time_stepping` driver: run the gate, then plot from committed CSV.

Two stages, deliberately separate so that plotting a fresh clone needs no
compute and no Mac:

    sweep.py --run     # build + run the gate on a Mac (falls back to local cargo)
    sweep.py --plot    # regenerate plots/ and data/summary.md from data/*.csv
    sweep.py           # --plot (the default: no compute)

Why the whole gate is one process
---------------------------------
The headline numbers are a *comparison* — global-dt against local-dt — and the
only comparison worth printing is one made on the same host, in the same binary,
back to back, with both marches stopped by the same criterion. Splitting the two
modes into two `mac-run` invocations would put them on different hosts under
different load. So this driver launches one run per case; the case itself runs
both modes internally. `--max-secs` caps each march, and a march that hits the
cap is reported with `stop_reason = wall_clock` and is never a PASS.
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
DATA = HERE / "data"
PLOTS = HERE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"

CASES = ["wedge", "billig", "stiff", "timeaccurate"]


# ───────────────────────────── stage: --run ───────────────────────────────────

def run_gate(args: argparse.Namespace) -> int:
    DATA.mkdir(parents=True, exist_ok=True)
    cmd = (
        "cargo build --release --example bench_local_time_stepping && "
        "cargo run --release --example bench_local_time_stepping -- "
        f"--case {args.case} --out examples/bench_local_time_stepping/data "
        f"--max-secs {args.max_secs} --rel-tol {args.rel_tol} "
        f"--n-wedge {args.n_wedge} --n-billig {args.n_billig} "
        "| tee examples/bench_local_time_stepping/data/gate.log"
    )
    if MAC_RUN.exists() and not args.local:
        argv = [
            str(MAC_RUN),
            "--pull", "examples/bench_local_time_stepping/data",
            "--", cmd,
        ]
    else:
        argv = ["bash", "-lc", cmd]
    print("+ " + " ".join(argv), flush=True)
    rc = subprocess.call(argv, cwd=REPO)
    if rc == 75:
        print("no usable Mac (exit 75): rerun with --local, or via qsub", file=sys.stderr)
    return rc


# ───────────────────────────── stage: --plot ──────────────────────────────────

def ensure_plot_deps() -> None:
    try:
        import matplotlib  # noqa: F401
        import numpy  # noqa: F401
        return
    except ImportError:
        pass
    if os.environ.get("BENCH_LTS_UV"):
        sys.exit("matplotlib/numpy unavailable even under uv; install them and rerun --plot")
    os.environ["BENCH_LTS_UV"] = "1"
    os.execvp("uv", ["uv", "run", "--quiet", "--with", "matplotlib", "--with", "numpy",
                     "python3", str(Path(__file__).resolve()), *sys.argv[1:]])


def read_residual(path: Path):
    steps, rel, rel_peak = [], [], []
    with path.open() as fh:
        for row in csv.DictReader(fh):
            steps.append(int(row["step"]))
            rel.append(float(row["rel"]))
            rel_peak.append(float(row["rel_peak"]))
    return steps, rel, rel_peak


def read_summary():
    p = DATA / "summary.csv"
    if not p.exists():
        return []
    with p.open() as fh:
        return list(csv.DictReader(fh))


def plot() -> int:
    ensure_plot_deps()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS.mkdir(parents=True, exist_ok=True)
    rows = read_summary()
    if not rows:
        print(f"no {DATA/'summary.csv'} — run `sweep.py --run` first", file=sys.stderr)
        return 1

    # ── 1. residual histories, one panel per steady case ──────────────────────
    hist = sorted(DATA.glob("*_residual.csv"))
    cases = sorted({p.name.split("_")[0] for p in hist} & {"wedge", "billig", "stiff"})
    if cases:
        fig, axes = plt.subplots(1, len(cases), figsize=(6.2 * len(cases), 4.4), squeeze=False)
        for ax, case in zip(axes[0], cases):
            for p in hist:
                if not p.name.startswith(case + "_"):
                    continue
                mode = p.stem.split("_")[-2]
                steps, _rel, rel_peak = read_residual(p)
                if not steps:
                    continue
                ax.semilogy(steps, rel_peak, lw=1.4,
                            label=f"{mode} dt ({steps[-1]} steps)")
            ax.set_xlabel("step")
            ax.set_ylabel(r"$\max_m \|R_m\|_2 / \mathrm{peak}_m$")
            ax.set_title(f"{case}: residual history")
            ax.grid(alpha=0.3, which="both")
            ax.legend()
        fig.tight_layout()
        fig.savefig(PLOTS / "residual_history.png", dpi=130)
        plt.close(fig)

    # ── 2. cost to steadiness: steps and wall clock ───────────────────────────
    steady = [r for r in rows if r["case"] in ("wedge", "billig", "stiff")]
    if steady:
        pairs = {}
        for r in steady:
            pairs.setdefault(r["case"], {})[r["mode"]] = r
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
        names = [c for c in ("wedge", "billig", "stiff") if c in pairs]
        width = 0.35
        for ax, key, label in (
            (axes[0], "steps", "steps to steadiness"),
            (axes[1], "secs", "wall clock to steadiness [s]"),
        ):
            for off, mode, colour in ((-width / 2, "global", "#4C78A8"),
                                      (+width / 2, "local", "#F58518")):
                vals = [float(pairs[c][mode][key]) if mode in pairs[c] else float("nan")
                        for c in names]
                ax.bar([i + off for i in range(len(names))], vals, width,
                       label=f"{mode} dt", color=colour)
                for i, v in enumerate(vals):
                    if v == v:
                        ax.text(i + off, v, f"{v:,.0f}" if key == "steps" else f"{v:.1f}",
                                ha="center", va="bottom", fontsize=8)
            ax.set_xticks(range(len(names)))
            ax.set_xticklabels(names)
            ax.set_ylabel(label)
            ax.grid(alpha=0.3, axis="y")
            ax.legend()
        axes[0].set_title("cost to the same steadiness criterion")
        axes[1].set_title("same host, same process, back to back")
        fig.tight_layout()
        fig.savefig(PLOTS / "cost_to_steadiness.png", dpi=130)
        plt.close(fig)

    # ── 3. agreement of the converged observable ──────────────────────────────
    if steady:
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        labels, diffs = [], []
        pairs = {}
        for r in steady:
            pairs.setdefault(r["case"], {})[r["mode"]] = r
        for c, modes in pairs.items():
            if "global" in modes and "local" in modes:
                a = float(modes["global"]["observable"])
                b = float(modes["local"]["observable"])
                labels.append(f"{c}\nobservable")
                diffs.append(abs(a - b) / max(abs(a), 1e-300))
                labels.append(f"{c}\nfield $L_\\infty$")
                diffs.append(float(modes["local"]["d_all"]))
        ax.bar(range(len(labels)), [max(d, 1e-17) for d in diffs], color="#54A24B")
        ax.set_yscale("log")
        ax.axhline(1e-3, color="crimson", ls="--", lw=1.2, label="G1 band 1e-3")
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel("relative |global - local|")
        ax.set_title("global dt vs local dt: converged answer")
        ax.grid(alpha=0.3, axis="y", which="both")
        ax.legend()
        fig.tight_layout()
        fig.savefig(PLOTS / "agreement.png", dpi=130)
        plt.close(fig)

    write_summary_md(rows)
    print(f"wrote {PLOTS}/*.png and {DATA}/summary.md")
    return 0


def write_summary_md(rows) -> None:
    pairs = {}
    for r in rows:
        pairs.setdefault(r["case"], {})[r["mode"]] = r
    out = ["# `bench_local_time_stepping` — measured results", "",
           "Regenerated by `sweep.py --plot` from `data/summary.csv`; the gate verdicts",
           "and the host are in `data/gate.log`.", "",
           "| case | mode | steps | wall [s] | reached | observable | rel field diff | r_mean | r_max |",
           "|---|---|---|---|---|---|---|---|---|"]
    for case in ("wedge", "billig", "stiff", "sod"):
        for mode, r in pairs.get(case, {}).items():
            out.append(
                f"| {case} | {mode} | {int(r['steps']):,} | {float(r['secs']):.2f} | "
                f"{r['reached']} | {float(r['observable']):.6f} | {float(r['d_all']):.3e} | "
                f"{float(r['ratio_mean']):.2f} | {float(r['ratio_max']):.2f} |"
            )
    out.append("")
    for case in ("wedge", "billig", "stiff"):
        m = pairs.get(case, {})
        if "global" in m and "local" in m:
            sg, sl = float(m["global"]["steps"]), float(m["local"]["steps"])
            tg, tl = float(m["global"]["secs"]), float(m["local"]["secs"])
            wall = f"x{tg/max(tl,1e-9):.2f}" if tg == tg else "not measured"
            out.append(f"* **{case}**: speedup {wall} in wall clock, "
                       f"x{sg/max(sl,1.0):.2f} in steps to steadiness.")
    out.append("")
    (DATA / "summary.md").write_text("\n".join(out) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", action="store_true", help="build and run the gate")
    ap.add_argument("--plot", action="store_true", help="regenerate plots (default)")
    ap.add_argument("--local", action="store_true", help="run locally instead of on a Mac")
    ap.add_argument("--case", default="all", choices=CASES + ["all"])
    ap.add_argument("--max-secs", type=float, default=600.0)
    ap.add_argument("--rel-tol", type=float, default=1e-8)
    ap.add_argument("--n-wedge", type=int, default=60)
    ap.add_argument("--n-billig", type=int, default=20)
    args = ap.parse_args()

    rc = 0
    if args.run:
        rc = run_gate(args)
        if rc != 0:
            return rc
    if args.plot or not args.run:
        rc = plot()
    return rc


if __name__ == "__main__":
    sys.exit(main())
