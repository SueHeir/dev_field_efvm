#!/usr/bin/env python3
"""Regenerate every number and plot in `examples/bench_surface_loads/`.

    python3 examples/bench_surface_loads/sweep.py --build
    python3 examples/bench_surface_loads/sweep.py --run          # cheap cases
    python3 examples/bench_surface_loads/sweep.py --run-cfd      # the CFD ladder
    python3 examples/bench_surface_loads/sweep.py --plot

`--run-cfd` launches one process per resolution, in parallel, each with its own
wall-clock cap, and writes `out/cfd_ny<N>.csv` the moment that case finishes —
so a cap or a kill cannot destroy the cases that already completed. Use
`--mac-run` to push each case onto a Mac mini instead of running it locally.

Plots are written to `plots/` and read ONLY the committed CSVs in `out/`, so
`--plot` reproduces the committed figures without re-running anything.
"""
import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
OUT = HERE / "out"
PLOTS = HERE / "plots"
BIN = "bench_surface_loads"
# Resolutions of the CFD ladder. 32/64/128 fit comfortably; 256 is the one that
# may hit its cap, and is recorded as WITHHELD rather than trimmed silently.
CFD_NYS = [32, 64, 128, 256]
CFD_MAX_SECS = 1500


def sh(cmd, **kw):
    print("+", " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=ROOT, **kw)


def build():
    r = sh(["cargo", "build", "--release", "--bin", BIN])
    if r.returncode:
        sys.exit(r.returncode)


def run_cheap():
    OUT.mkdir(exist_ok=True)
    r = sh(["cargo", "run", "--release", "--bin", BIN, "--", "all", "--out", str(OUT)])
    # Exit code is the PASS/FAIL verdict; propagate it.
    return r.returncode


def run_cfd(use_mac):
    OUT.mkdir(exist_ok=True)
    procs = []
    for ny in CFD_NYS:
        inner = [
            "cargo", "run", "--release", "--bin", BIN, "--",
            "cfd", "--ny", str(ny), "--taus", "8",
            "--max-secs", str(CFD_MAX_SECS), "--out", str(OUT),
        ]
        if use_mac:
            mac = str(Path.home() / "projects/fleet/bin/mac-run")
            cmd = [mac, "--host", "auto", "--pull",
                   "examples/bench_surface_loads/out", "--", " ".join(inner)]
        else:
            cmd = inner
        log = OUT / f"cfd_ny{ny}.log"
        print("+", " ".join(cmd), ">", log, flush=True)
        procs.append((ny, subprocess.Popen(cmd, cwd=ROOT,
                                           stdout=open(log, "w"), stderr=subprocess.STDOUT)))
    rc = 0
    for ny, p in procs:
        c = p.wait()
        print(f"  ny={ny}: exit {c}", flush=True)
        if c:
            rc = c
    return rc


def read_csv(path):
    with open(path) as f:
        return list(csv.DictReader(r for r in f if not r.startswith("#")))


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS.mkdir(exist_ok=True)

    # ── 1. probe ladder ──────────────────────────────────────────────────────
    rows = read_csv(OUT / "probe_ladder.csv")
    ny = [int(r["ny"]) for r in rows]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for key, lab, mk in [("tau_err_1pt", r"$\tau_w$, 1 sample", "o"),
                         ("tau_err_2pt", r"$\tau_w$, 2 samples", "s"),
                         ("tau_err_3pt", r"$\tau_w$, 3 samples", "^")]:
        ax[0].loglog(ny, [float(r[key]) for r in rows], mk + "-", label=lab)
    for p, style in [(1, ":"), (2, "--"), (3, "-.")]:
        e0 = float(rows[0]["tau_err_1pt"])
        ax[0].loglog(ny, [e0 * (ny[0] / n) ** p for n in ny], style,
                     color="0.6", lw=1, label=f"slope {p}")
    ax[0].set_xlabel("wall-normal cells $n_y$ over $6\\delta$")
    ax[0].set_ylabel(r"relative $L_2$ error in $\tau_w$")
    ax[0].set_title("wall-gradient fit on the exact Hiemenz field")
    ax[0].legend(fontsize=7, ncol=2)
    ax[0].grid(True, which="both", alpha=0.3)

    for key, lab, mk in [("p_err_nearest", "nearest sample", "o"),
                         ("p_err_extrap", "extrapolated to the wall", "s")]:
        ax[1].loglog(ny, [float(r[key]) for r in rows], mk + "-", label=lab)
    e0 = float(rows[0]["p_err_nearest"])
    for p, style in [(1, ":"), (2, "--")]:
        ax[1].loglog(ny, [e0 * (ny[0] / n) ** p for n in ny], style,
                     color="0.6", lw=1, label=f"slope {p}")
    ax[1].set_xlabel("wall-normal cells $n_y$ over $6\\delta$")
    ax[1].set_ylabel(r"relative $L_2$ error in $p_w$")
    ax[1].set_title("wall-pressure rule")
    ax[1].legend(fontsize=7)
    ax[1].grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(PLOTS / "probe_ladder.png", dpi=130)
    plt.close(fig)

    # ── 2. the measured wall profile ─────────────────────────────────────────
    prof = sorted(OUT.glob("probe_profile_ny*.csv"))
    if prof:
        rows = read_csv(prof[-1])
        x = [float(r["x"]) * 1e3 for r in rows]
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        ax[0].plot(x, [float(r["tau_exact"]) for r in rows], "k-", lw=2, label="exact (Hiemenz)")
        ax[0].plot(x, [float(r["tau_2pt"]) for r in rows], "s", ms=4, label="probe, 2 samples")
        ax[0].plot(x, [float(r["tau_1pt"]) for r in rows], "o", ms=4, mfc="none",
                   label="probe, 1 sample")
        ax[0].set_xlabel("x [mm]")
        ax[0].set_ylabel(r"$\tau_w$ [Pa]")
        ax[0].set_title(f"wall shear, {prof[-1].stem.split('ny')[-1]} wall-normal cells")
        ax[0].legend(fontsize=8)
        ax[0].grid(alpha=0.3)
        ax[1].plot(x, [float(r["p_exact"]) for r in rows], "k-", lw=2, label="exact")
        ax[1].plot(x, [float(r["p_2pt"]) for r in rows], "s", ms=4, label="probe")
        ax[1].set_xlabel("x [mm]")
        ax[1].set_ylabel(r"$p_w$ [Pa]")
        ax[1].set_title("wall pressure")
        ax[1].legend(fontsize=8)
        ax[1].grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(PLOTS / "wall_profile.png", dpi=130)
        plt.close(fig)

    # ── 3. erosion ladder ────────────────────────────────────────────────────
    rows = read_csv(OUT / "erosion_ladder.csv")
    n = [int(r["n_rings"]) for r in rows]
    fig, ax = plt.subplots(figsize=(6, 4.2))
    for key, lab, mk in [("err_n1", "$n=1$, threshold on the edge", "o"),
                         ("err_n2", "$n=2$, threshold on the edge", "s"),
                         ("err_n1_kink", "$n=1$, threshold inside the domain", "^")]:
        ax.loglog(n, [float(r[key]) for r in rows], mk + "-", label=lab)
    e0 = float(rows[0]["err_n1"])
    ax.loglog(n, [e0 * (n[0] / m) ** 2 for m in n], "--", color="0.6", lw=1, label="slope 2")
    ax.set_xlabel("radial stations")
    ax.set_ylabel(r"relative error in $\dot M$")
    ax.set_title("excess-shear surface integral vs the closed form")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(PLOTS / "erosion_ladder.png", dpi=130)
    plt.close(fig)

    # ── 4. CFD ladder (whatever completed) ───────────────────────────────────
    cfd = []
    for f in sorted(OUT.glob("cfd_ny*.csv")):
        cfd += read_csv(f)
    if cfd:
        cfd.sort(key=lambda r: int(r["ny"]))
        ny = [int(r["ny"]) for r in cfd]
        fig, ax = plt.subplots(figsize=(6, 4.2))
        for key, lab, mk in [("tau_err_1pt", "1 sample", "o"),
                             ("tau_err_2pt", "2 samples", "s"),
                             ("p_err", "$p_w$", "^")]:
            ax.loglog(ny, [float(r[key]) for r in cfd], mk + "-", label=lab)
        e0 = float(cfd[0]["tau_err_1pt"])
        for p, style in [(1, ":"), (2, "--")]:
            ax.loglog(ny, [e0 * (ny[0] / m) ** p for m in ny], style,
                      color="0.6", lw=1, label=f"slope {p}")
        ax.set_xlabel("cells per side ($6\\delta$ square domain)")
        ax.set_ylabel(r"relative $L_2$ error")
        ax.set_title("viscous solver + probe, steady Hiemenz")
        ax.legend(fontsize=8)
        ax.grid(True, which="both", alpha=0.3)
        fig.tight_layout()
        fig.savefig(PLOTS / "cfd_ladder.png", dpi=130)
        plt.close(fig)
    else:
        print("no out/cfd_ny*.csv — skipping the CFD ladder plot", file=sys.stderr)
    print("wrote plots to", PLOTS)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true", help="ode + probe + erosion + handoff")
    ap.add_argument("--run-cfd", action="store_true", help="the CFD grid ladder")
    ap.add_argument("--mac-run", action="store_true", help="push CFD cases to a Mac mini")
    ap.add_argument("--plot", action="store_true")
    a = ap.parse_args()
    if not any([a.build, a.run, a.run_cfd, a.plot]):
        ap.error("pick at least one of --build / --run / --run-cfd / --plot")
    rc = 0
    if a.build:
        build()
    if a.run:
        rc |= run_cheap()
    if a.run_cfd:
        rc |= run_cfd(a.mac_run)
    if a.plot:
        plot()
    sys.exit(rc)


if __name__ == "__main__":
    main()
