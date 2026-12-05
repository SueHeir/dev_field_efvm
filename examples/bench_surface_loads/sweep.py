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

`--plot` needs matplotlib, which the system python3 on elizabeth-hpc does not
have. Use the fleet's benchmark interpreter:

    source ~/projects/.build-env && "$BENCH_PYTHON" .../sweep.py --plot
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
# Resolutions of the CFD ladder, and the per-case wall-clock cap in seconds.
#
# The caps come from MEASURED cost, not from a guess: on an M6 Mac mini
# (aarch64-apple-darwin, release) this case takes 57.5 s at ny = 32, 193 s at
# ny = 48 and 477 s at ny = 64, which is clean ny^3 scaling (cells x acoustic
# step count). Extrapolating, ny = 128 is about 64 min and ny = 256 about 8.5 h,
# so 128 is the last rung that fits a single goal's budget and 256 is out of
# reach here. Each case writes its CSV the moment it finishes, so a cap can only
# cost the case that hit it.
CFD_NYS = [32, 48, 64, 96, 128]
CFD_CAPS = {32: 900, 48: 900, 64: 1500, 96: 2100, 128: 2700}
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
            "--max-secs", str(CFD_CAPS.get(ny, CFD_MAX_SECS)), "--out", str(OUT),
        ]
        if use_mac:
            # One mac-run job per case, each pulling out/ when it finishes.
            #
            # CAUTION, learned the hard way on 2026-12-05: mac-run's UPLOAD is
            # `rsync -a --delete`, so starting a second job on the SAME Mac
            # deletes any remote result that has not been pulled back yet. That
            # is what destroyed this ladder's first ny = 32 CSV (the run had
            # finished; only its stdout log survived, and the rung had to be
            # re-run). Launching all the cases together as below is safe,
            # because every upload happens before any case has produced output.
            # Adding a case to a ladder that is already running is NOT safe —
            # wait for the in-flight jobs to pull first.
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
        # A rung that hit its wall-clock cap did NOT reach the common end time
        # t = 8/a, so its error is not comparable to the others and must not be
        # drawn as if it were, nor fitted. Split on what the CSV records rather
        # than on a hard-coded resolution: the data say which rungs completed.
        done = [r for r in cfd if float(r["t_final_over_tau"]) >= 7.9]
        part = [r for r in cfd if float(r["t_final_over_tau"]) < 7.9]
        ny = [int(r["ny"]) for r in done]
        fig, ax = plt.subplots(figsize=(6.6, 4.4))
        for key, lab, mk, col in [("tau_err_1pt", "1 sample", "o", "C0"),
                                  ("tau_err_2pt", "2 samples", "s", "C1"),
                                  ("p_err", "$p_w$ (extrapolated)", "^", "C2")]:
            ax.loglog(ny, [float(r[key]) for r in done], mk + "-", color=col, label=lab)
            if part:
                ax.loglog([int(r["ny"]) for r in part],
                          [float(r[key]) for r in part],
                          mk, mfc="none", color=col, alpha=0.55)
        if part:
            capped = ", ".join(f'$n_y$={r["ny"]} at $t$={float(r["t_final_over_tau"]):.2f}/a'
                               for r in part)
            ax.text(0.015, 0.03,
                    f"hollow = capped before $t=8/a$ ({capped}); WITHHELD from the fits",
                    transform=ax.transAxes, fontsize=7, color="0.35")
        e0 = float(done[0]["tau_err_1pt"])
        for q, style in [(1, ":"), (2, "--")]:
            ax.loglog(ny, [e0 * (ny[0] / m) ** q for m in ny], style,
                      color="0.6", lw=1, label=f"slope {q}")
        ax.set_xlabel("cells per side ($6\\delta$ square domain)")
        ax.set_ylabel(r"relative $L_2$ error")
        ax.set_title("viscous solver + probe, steady Hiemenz")
        ax.legend(fontsize=7, ncol=2)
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
