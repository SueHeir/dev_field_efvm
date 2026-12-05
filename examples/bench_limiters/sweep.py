#!/usr/bin/env python3
"""`bench_limiters` sweep driver — build once per Mac, run the eight problems in
parallel, gate, then regenerate the committed plots.

Six explicit stages. Each is a separate invocation on purpose: a finished
problem is a file on disk, so nothing here can lose work to a wall-clock kill.

    sweep.py --plan     # print the matrix and exit; no compute
    sweep.py --build    # cargo build --release --bin bench_limiters, once per Mac
    sweep.py --run      # launch all eight problems concurrently across both Macs
    sweep.py --gate     # apply every band in config.toml; exit non-zero on a FAIL
    sweep.py --plot     # regenerate plots/ from out/
    sweep.py --ratios   # reprint README section 6's ranking table from out/

Why it is shaped this way
-------------------------
The 320-case matrix (5 limiters x 2 fluxes x 8 problems x 4 resolutions) is
*embarrassingly parallel at the problem level* and strictly serial inside a
problem (the converged reference has to exist before the ladder can be scored).
So the unit of parallelism is one problem, and each problem writes exactly one
`out/<key>.toml`. `--run` launches eight `mac-run --host auto` jobs at once;
mac-run's own slot accounting (2 per Mac) queues them two-per-host, and both
Macs stay busy for the whole sweep.

Each job gets its own `--out-dir out/job_<key>` on the remote and pulls only
that directory, so eight concurrent rsync pulls never write the same path. The
merge into `out/` happens locally in `--run` after every job has exited.

Host provenance: every problem file records `host` (from MAC_RUN_HOST) and
`arch`, because wall-clock numbers from an M6 Mac mini are not comparable with
elizabeth-hpc timings.
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
CONFIG = HERE / "config.toml"
OUT = HERE / "out"
PLOTS = HERE / "plots"
BIN = "./target/release/bench_limiters"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
HOSTS = ["mini-1", "mini-2"]

PROBLEMS = [
    "sod_air",
    "toro1",
    "toro2",
    "toro3",
    "toro4",
    "toro5",
    "shu_osher",
    "woodward_colella",
]

# Presentation order: most to least dissipative (proved pointwise in
# crates/cfd_solver/tests/slope_limiters.rs).
LIMITERS = ["minmod", "van_albada", "van_leer", "mc", "superbee"]
FLUXES = ["hllc", "rusanov"]


def tomllib_load(path: Path):
    try:
        import tomllib
    except ModuleNotFoundError:  # pragma: no cover
        import tomli as tomllib  # type: ignore
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def plan() -> None:
    cfg = tomllib_load(CONFIG)
    ns = cfg["run"]["resolutions"]
    print(f"problems            : {len(PROBLEMS)}  {PROBLEMS}")
    print(f"limiters            : {len(LIMITERS)}  {LIMITERS}")
    print(f"fluxes              : {len(FLUXES)}  {FLUXES}")
    print(f"resolutions         : {ns}")
    print(f"ladder cases        : {len(PROBLEMS) * len(LIMITERS) * len(FLUXES) * len(ns)}")
    print(f"reference N         : {cfg['run']['reference_n']} "
          f"(+ {cfg['run']['reference_n_coarse']} for the self-error band)")
    print(f"reference preference: {cfg['run']['reference_limiter_preference']}")
    print(f"cfl                 : {cfg['run']['cfl']}")
    print(f"cap per case        : {cfg['run']['max_secs_per_case']} s")
    print(f"parallel jobs       : {len(PROBLEMS)} (mac-run --host auto, 2 slots per Mac)")


def build() -> int:
    rc = 0
    procs = []
    for host in HOSTS:
        log = OUT / f"build_{host}.log"
        OUT.mkdir(parents=True, exist_ok=True)
        fh = open(log, "wb")
        print(f"[build] {host} -> {log}")
        procs.append((host, subprocess.Popen(
            [str(MAC_RUN), "--host", host, "--", "cargo", "build", "--release",
             "--bin", "bench_limiters"],
            cwd=REPO, stdout=fh, stderr=subprocess.STDOUT), fh))
    for host, p, fh in procs:
        code = p.wait()
        fh.close()
        print(f"[build] {host} exit {code}")
        if code != 0:
            rc = code
    return rc


def run(max_secs: float | None) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    procs = []
    for key in PROBLEMS:
        rel_out = f"examples/bench_limiters/out/job_{key}"
        cmd = [BIN, "examples/bench_limiters/config.toml", "--problem", key,
               "--out-dir", rel_out]
        if max_secs is not None:
            cmd += ["--max-secs", str(max_secs)]
        log = OUT / f"run_{key}.log"
        fh = open(log, "wb")
        print(f"[run] launching {key} -> {log}")
        # Self-building: each job builds before it runs. `cargo` takes a lock on
        # the shared remote target/, so concurrent jobs on one Mac serialise on
        # the first build and then all run against it. This makes a job
        # independent of a separate --build stage, which matters because the
        # Macs are shared with ~20 other fleet agents and a two-stage sweep can
        # sit for half an hour between stages waiting for a slot twice.
        procs.append((key, subprocess.Popen(
            [str(MAC_RUN), "--host", "auto", "--pull", rel_out, "--",
             "cargo build --release --bin bench_limiters && " + " ".join(cmd)],
            cwd=REPO, stdout=fh, stderr=subprocess.STDOUT), fh))
    rc = 0
    for key, p, fh in procs:
        code = p.wait()
        fh.close()
        print(f"[run] {key} exit {code}")
        if code != 0:
            rc = code
    # Merge the per-job directories into out/.
    for key in PROBLEMS:
        d = OUT / f"job_{key}"
        if not d.is_dir():
            print(f"[run] WARNING no output directory for {key}")
            continue
        for f in sorted(d.iterdir()):
            shutil.copy2(f, OUT / f.name)
    return rc


def gate() -> int:
    """Apply every band in config.toml.

    Prefers a local binary. If there is none -- the normal case on
    elizabeth-hpc, where the Macs do the building -- run the gate on a Mac
    instead of failing, since `out/` is committed and the gate is pure
    file-reading. The remote sees the same committed `out/`, because mac-run
    ships the worktree.
    """
    for sub in ("release", "debug"):
        exe = REPO / "target" / sub / "bench_limiters"
        if exe.exists():
            return subprocess.run(
                [str(exe), str(CONFIG), "--gate", "--out-dir", str(OUT)]).returncode
    print("[gate] no local binary; running the gate on a Mac via mac-run")
    rel_cfg = CONFIG.relative_to(REPO)
    rel_out = OUT.relative_to(REPO)
    return subprocess.run(
        [str(MAC_RUN), "--host", "auto", "--",
         f"cargo build --release --bin bench_limiters && {BIN} {rel_cfg} "
         f"--gate --out-dir {rel_out}"],
        cwd=REPO).returncode



# Problems whose accuracy numbers the gate WITHHELD, and which therefore cannot
# appear in an accuracy ranking. `shu_osher` failed band B5: its N = 12800
# reference's own self-error (1.2706e-1) is the same size as the error being
# measured (1.2903e-1), so a pointwise L1 against it is not a convergence metric
# at these resolutions. `woodward_colella` PASSED B5 (ratio 0.199) and is scored.
WITHHELD_FOR_ACCURACY = {"shu_osher"}


def _case_ok(c) -> bool:
    """Band B1, per case: finite, strictly positive, and actually finished."""
    return (bool(c["reached_t_final"]) and not bool(c["nonfinite"])
            and float(c["min_rho"]) > 0.0 and float(c["min_p"]) > 0.0)


def ratios() -> int:
    """Regenerate the accuracy-ranking table in README.md section 6 from out/.

    The ranking in the write-up was originally computed by hand, which left its
    convention implicit and cost a later reader an afternoon re-deriving a
    different number. The convention is now CODE:

      * The baseline is **HLLC + minmod**, the repo default, for every row --
        not the same-flux minmod. That is what makes the Rusanov rows comparable
        with the HLLC rows, and it is why `rusanov+superbee` on `toro4` reads
        5.020 (against `hllc+minmod`) and not 3.919 (against `rusanov+minmod`).
      * The ratio for a problem is taken at that problem's **FINEST** resolution
        only, because the question is asymptotic: which limiter is better as the
        mesh is refined. Averaging over the ladder instead gives 0.702 rather
        than 0.653 for `hllc+van_leer` -- a different, also-defensible number,
        which is exactly why the choice has to be written down.
      * A (flux, limiter) pair is scored on a problem only if ALL of its cases
        on that problem pass band B1, and only if the problem is not withheld.
      * `geomean` is the geometric mean over the problems scored; `worst` is the
        LARGEST single ratio, i.e. the problem where the limiter does worst
        relative to the default.

    Prints the table and exits 0. Pure file-reading: no compute, no binary.
    """
    import math

    files = sorted(OUT.glob("*.toml"))
    if not files:
        print("[ratios] out/ holds no problem files; run --run first", file=sys.stderr)
        return 1
    probs = {f.stem: tomllib_load(f) for f in files}

    def geo(v):
        return math.exp(sum(math.log(x) for x in v) / len(v))

    print("Accuracy ranking, L1 density error relative to HLLC + minmod.")
    print("Ratio at each problem's finest resolution; geomean over problems scored.")
    print(f"Withheld from the ranking: {', '.join(sorted(WITHHELD_FOR_ACCURACY))}\n")
    print(f"| {'scheme':22s} | problems scored | geomean L1 vs HLLC+minmod | worst single problem |")
    print(f"|{'-'*24}|---|---|---|")
    rc = 0
    for flux in FLUXES:
        for lim in LIMITERS:
            vals = {}
            for pk, d in probs.items():
                if pk in WITHHELD_FOR_ACCURACY:
                    continue
                cases = d["case"]
                mine = [k for k, c in cases.items()
                        if c["limiter"] == lim and c["flux"] == flux]
                if not mine or not all(_case_ok(cases[k]) for k in mine):
                    continue
                n = max(d["resolutions"])
                base = cases.get(f"hllc_minmod_N{n}")
                this = cases.get(f"{flux}_{lim}_N{n}")
                if base is None or this is None or not _case_ok(base):
                    continue
                if float(base["l1_rho"]) <= 0.0:
                    continue
                vals[pk] = float(this["l1_rho"]) / float(base["l1_rho"])
            if not vals:
                print(f"| {flux + ' + ' + lim:22s} | 0 | — (completes nothing scorable) | — |")
                continue
            wp, wv = max(vals.items(), key=lambda kv: kv[1])
            worst = "—" if (flux, lim) == ("hllc", "minmod") else f"`{wp}` {wv:.3f}"
            print(f"| {flux + ' + ' + lim:22s} | {len(vals)} | "
                  f"{geo(list(vals.values())):.3f} | {worst} |")
    print("\nCompletion, per limiter at its BEST flux (band B1 over all four rungs):")
    for lim in LIMITERS:
        best, bestflux = -1, None
        for flux in FLUXES:
            n = sum(1 for pk, d in probs.items()
                    if all(_case_ok(c) for c in d["case"].values()
                           if c["limiter"] == lim and c["flux"] == flux))
            if n > best:
                best, bestflux = n, flux
        missing = sorted(pk for pk, d in probs.items()
                         if not all(_case_ok(c) for c in d["case"].values()
                                    if c["limiter"] == lim and c["flux"] == bestflux))
        print(f"  {lim:11s} {best}/{len(probs)} with {bestflux}"
              + (f"; fails {', '.join(missing)}" if missing else ""))
    return rc


def ensure_mpl() -> None:
    try:
        import matplotlib  # noqa: F401
        import numpy  # noqa: F401
        return
    except ModuleNotFoundError:
        pass
    if os.environ.get("BENCH_LIMITERS_UV"):
        sys.exit("matplotlib/numpy unavailable even under uv")
    os.environ["BENCH_LIMITERS_UV"] = "1"
    os.execvp("uv", ["uv", "run", "--quiet", "--with", "matplotlib", "--with", "numpy",
                     "python3", str(Path(__file__).resolve()), *sys.argv[1:]])


def plot() -> int:
    ensure_mpl()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    PLOTS.mkdir(parents=True, exist_ok=True)
    data = {}
    for key in PROBLEMS:
        f = OUT / f"{key}.toml"
        if f.exists():
            data[key] = tomllib_load(f)
    if not data:
        sys.exit("no problem files in out/; run --run first")
    cfg = tomllib_load(CONFIG)
    ns = cfg["run"]["resolutions"]

    # Colour by limiter, line style by flux. One consistent mapping everywhere.
    colour = dict(zip(LIMITERS, ["#4C4C4C", "#2E6FAF", "#188E5E", "#B8860B", "#B4421F"]))
    style = {"hllc": "-", "rusanov": "--"}

    # ── 1. Convergence ladders, one panel per problem ───────────────────────
    nkeys = [k for k in PROBLEMS if k in data]
    ncol = 4
    nrow = (len(nkeys) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.6 * nrow), squeeze=False)
    for ax, key in zip(axes.flat, nkeys):
        d = data[key]
        for fl in FLUXES:
            for lim in LIMITERS:
                row = d.get("order", {}).get(f"{fl}_{lim}")
                if row is None:
                    continue
                l1 = [v if isinstance(v, float) else float("nan") for v in row["l1"]]
                ax.plot(ns, l1, style[fl], color=colour[lim], marker="o" if fl == "hllc" else "s",
                        ms=3.5, lw=1.3, label=f"{fl}+{lim}")
        # First-order slope guide, anchored at the coarsest finite point.
        finite = [(n, v) for n, v in zip(ns, [
            next((x for x in (d.get("order", {}).get("hllc_minmod", {}).get("l1", [])) if isinstance(x, float)), float("nan"))
        ] * len(ns)) if v == v]
        if finite:
            n0, v0 = finite[0]
            ax.plot(ns, [v0 * (n0 / n) for n in ns], ":", color="k", lw=1.0, label="O(dx)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(key, fontsize=10)
        ax.set_xlabel("N")
        ax.set_ylabel("L1 density error")
        ax.grid(alpha=0.25, which="both")
    for ax in axes.flat[len(nkeys):]:
        ax.axis("off")
    h, lab = axes.flat[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=6, fontsize=7, frameon=False)
    fig.suptitle("bench_limiters: L1 density error vs resolution, all 8 problems", fontsize=12)
    fig.tight_layout(rect=(0, 0.07, 1, 0.97))
    fig.savefig(PLOTS / "ladders.png", dpi=130)
    plt.close(fig)

    # ── 2. The headline bar chart: error relative to minmod at the finest N ──
    fig, ax = plt.subplots(figsize=(10, 4.4))
    width = 0.09
    xs = np.arange(len(nkeys))
    for i, (fl, lim) in enumerate([(f, l) for f in FLUXES for l in LIMITERS]):
        vals = []
        for key in nkeys:
            row = data[key].get("order", {}).get(f"{fl}_{lim}")
            base = data[key].get("order", {}).get(f"{fl}_minmod")
            v = float("nan")
            if row and base:
                a, b = row["l1"][-1], base["l1"][-1]
                if isinstance(a, float) and isinstance(b, float) and b == b and a == a:
                    v = a / b
            vals.append(v)
        ax.bar(xs + (i - 4.5) * width, vals, width, color=colour[lim],
               alpha=1.0 if fl == "hllc" else 0.55,
               edgecolor="k", linewidth=0.3, label=f"{fl}+{lim}")
    ax.axhline(1.0, color="k", lw=1.0)
    ax.set_xticks(xs)
    ax.set_xticklabels(nkeys, rotation=20, ha="right", fontsize=9)
    ax.set_ylabel(f"L1 / L1(hllc+minmod-equivalent)\nat N = {ns[-1]}")
    ax.set_title("Error relative to the same flux with minmod (lower is better; "
                 "a missing bar lost positivity)")
    ax.legend(ncol=5, fontsize=7, frameon=False)
    ax.grid(alpha=0.25, axis="y")
    fig.tight_layout()
    fig.savefig(PLOTS / "relative_error.png", dpi=130)
    plt.close(fig)

    # ── 3. Density profiles at the finest grid, two problems with structure ──
    # These two figures are the only part of plots/ that does NOT regenerate
    # from the committed tree: they need out/<key>_profiles.csv, which is ~780
    # kB per problem and is deliberately not committed (out/.gitignore
    # re-includes only *.toml). Run `sweep.py --run` first to produce them. The
    # skip is loud rather than silent, so a `--plot` that quietly emitted three
    # figures instead of five cannot be mistaken for a full regeneration.
    for key in ("shu_osher", "woodward_colella"):
        f = OUT / f"{key}_profiles.csv"
        if not f.exists():
            print(f"[plot] SKIPPING profile_{key}.png: {f.relative_to(REPO)} is "
                  f"not in the tree (not committed -- see README section 9). "
                  f"Run `sweep.py --run` to regenerate it.", file=sys.stderr)
            continue
        rows = [ln.split(",") for ln in f.read_text().splitlines()[1:] if ln]
        series: dict[str, tuple[list[float], list[float]]] = {}
        for x, name, rho in rows:
            series.setdefault(name, ([], []))
            series[name][0].append(float(x))
            series[name][1].append(float(rho))
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
        for ax, fl in zip(axes, FLUXES):
            if "reference" in series:
                ax.plot(*series["reference"], color="k", lw=1.6, label="reference")
            for lim in LIMITERS:
                s = series.get(f"{fl}_{lim}")
                if s:
                    ax.plot(*s, style[fl], color=colour[lim], lw=1.1, label=f"{lim}")
            ax.set_title(f"{key} — {fl}, N = {ns[-1]}")
            ax.set_xlabel("x")
            ax.set_ylabel("density")
            ax.legend(fontsize=7, frameon=False)
            ax.grid(alpha=0.25)
        fig.tight_layout()
        fig.savefig(PLOTS / f"profile_{key}.png", dpi=130)
        plt.close(fig)

    # ── 4. Sweby diagram of the five limiter functions ──────────────────────
    r = np.linspace(-0.5, 4.0, 2000)

    def phi(name, r):
        out = np.zeros_like(r)
        pos = r > 0
        rp = r[pos]
        if name == "minmod":
            out[pos] = np.minimum(1.0, rp)
        elif name == "van_albada":
            out[pos] = (rp ** 2 + rp) / (rp ** 2 + 1.0)
        elif name == "van_leer":
            out[pos] = 2.0 * rp / (1.0 + rp)
        elif name == "mc":
            out[pos] = np.minimum(np.minimum(2.0 * rp, 0.5 * (1.0 + rp)), 2.0)
        elif name == "superbee":
            out[pos] = np.maximum(np.minimum(2.0 * rp, 1.0), np.minimum(rp, 2.0))
        return out

    fig, ax = plt.subplots(figsize=(6.2, 4.6))
    ax.fill_between(r, 0, np.minimum(2.0 * np.maximum(r, 0), 2.0), color="0.88",
                    label="Sweby TVD region")
    for lim in LIMITERS:
        ax.plot(r, phi(lim, r), color=colour[lim], lw=1.8, label=lim)
    ax.plot([1], [1], "ko", ms=4)
    ax.annotate("second-order point\n$\\varphi(1)=1$", (1, 1), textcoords="offset points",
                xytext=(10, -28), fontsize=8)
    ax.set_xlabel("$r$ = ratio of one-sided differences")
    ax.set_ylabel("$\\varphi(r)$")
    ax.set_title("The five selectable limiters inside Sweby's TVD region")
    ax.set_xlim(-0.5, 4)
    ax.set_ylim(-0.05, 2.3)
    ax.legend(fontsize=8, frameon=False)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(PLOTS / "sweby.png", dpi=130)
    plt.close(fig)

    print(f"wrote {PLOTS}/ladders.png, relative_error.png, sweby.png, profile_*.png")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--gate", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--ratios", action="store_true",
                    help="reprint README section 6's accuracy ranking from out/")
    ap.add_argument("--max-secs", type=float, default=None,
                    help="override run.max_secs_per_case for this launch")
    a = ap.parse_args()
    if a.plan:
        plan()
        return 0
    if a.build:
        return build()
    if a.run:
        return run(a.max_secs)
    if a.gate:
        return gate()
    if a.plot:
        return plot()
    if a.ratios:
        return ratios()
    ap.print_help()
    return 64


if __name__ == "__main__":
    sys.exit(main())
