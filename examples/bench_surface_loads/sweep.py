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

`--plot` needs matplotlib, which the system python3 on linux-x86_64 does not
have. Use the fleet's benchmark interpreter:

    source ~/projects/.build-env && "$BENCH_PYTHON" .../sweep.py --plot
"""
import argparse
import csv
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
import sweeplib  # noqa: E402
from sweeplib import not_rewritten, record_stamps  # noqa: E402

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
CFD_NYS = [32, 48, 64, 96]
# 2026-12-05, second pass: the ny = 128 cap was raised from 2700 s to 5400 s
# because 2700 s cut that rung off at t = 3.82/a of its 8/a target, which made
# its errors incomparable to the other four and WITHHELD it from every fit. The
# measured ladder (57.5 / 193 / 477 / 1717 s at 32 / 48 / 64 / 96 on an M6 Mac
# mini) extrapolates ny = 128 to about 64 min, so 5400 s is that with margin,
# and ny = 96 was given 2500 s for the same reason. Each case still writes its
# CSV the moment it finishes, so a cap can only cost the case that hit it.
CFD_CAPS = {32: 900, 48: 900, 64: 1500, 96: 2500, 128: 5400}
CFD_MAX_SECS = 1500


def sh(cmd, **kw):
    print("+", " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=ROOT, **kw)


def build():
    r = sh(["cargo", "build", "--release", "--example", BIN])
    if r.returncode:
        sys.exit(r.returncode)


def run_cheap():
    OUT.mkdir(exist_ok=True)
    r = sh(["cargo", "run", "--release", "--example", BIN, "--", "all", "--out", str(OUT)])
    # Exit code is the PASS/FAIL verdict; propagate it.
    return r.returncode


def run_cfd(use_mac, mac_host="auto"):
    OUT.mkdir(exist_ok=True)
    mac = str(Path.home() / "projects/fleet/bin/mac-run")
    if use_mac:
        # Sync and build ONCE, as its own job, then launch every case with
        # `--no-sync`.
        #
        # CAUTION, learned the hard way on 2026-12-05: mac-run's UPLOAD is
        # `rsync -a --delete`, so a job that uploads while an earlier job's
        # result is still sitting unpulled on that Mac deletes it. That is what
        # destroyed this ladder's first ny = 32 CSV (the run had finished; only
        # its stdout log survived, and the rung had to be re-run). With one
        # sync up front and `--no-sync` on the cases, no upload ever happens
        # after a case has produced output -- which also makes it safe to add a
        # rung to a ladder that is already running, and to pin all the cases to
        # one host so their wall times are comparable.
        r = sh([mac, "--host", sweeplib.mac_host(mac_host), "--", "cargo", "build", "--release",
                "--example", BIN])
        if r.returncode:
            print(f"mac-run build failed with {r.returncode}; not launching the ladder",
                  flush=True)
            return r.returncode
    procs = []
    for ny in CFD_NYS:
        inner = [
            "cargo", "run", "--release", "--example", BIN, "--",
            "cfd", "--ny", str(ny), "--taus", "8",
            "--max-secs", str(CFD_CAPS.get(ny, CFD_MAX_SECS)),
            # Worktree-RELATIVE, deliberately: with `--mac-run` this same argv
            # is executed in the remote worktree root on a Mac, where the local
            # absolute path does not exist. Passing `str(OUT)` here failed every
            # rung instantly on 2026-12-05 with
            # `create output dir: Os { code: 45, kind: Unsupported }` --
            # macOS refusing to mkdir `~/...`. Local runs use the same
            # relative path because `sh()`/`Popen` both run with `cwd=ROOT`.
            "--out", str(OUT.relative_to(ROOT)),
        ]
        if use_mac:
            # One mac-run job per case, each pulling out/ when it finishes.
            # `--slots` is the number of cases so they all start together
            # rather than queueing behind one another.
            cmd = [mac, "--host", sweeplib.mac_host(mac_host), "--no-sync",
                   "--slots", str(len(CFD_NYS)), "--pull",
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


def fit_order(ns, errs):
    """Least squares of `log e` vs `log n`, sign-flipped: the observed order.

    Deliberately the same formula as `observed_order()` in main.rs, so the CFD
    ladder's orders in the README (Sec. 4.3) are reproducible with
    `sweep.py --plot` instead of being computed by hand somewhere unrecorded.
    Only finite positive errors are fitted, which is what drops a capped rung
    whose drift came back NaN.
    """
    import math
    pts = [(math.log(n), math.log(e)) for n, e in zip(ns, errs)
           if e == e and e > 0.0]
    if len(pts) < 2:
        return float("nan")
    n = float(len(pts))
    sx = sum(p[0] for p in pts)
    sy = sum(p[1] for p in pts)
    sxx = sum(p[0] * p[0] for p in pts)
    sxy = sum(p[0] * p[1] for p in pts)
    return -(n * sxy - sx * sy) / (n * sxx - sx * sx)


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

    # ── 3b. sphere: the curved immersed wall ─────────────────────────────────
    #
    # Two panels, because the whole point of the case is the gap between them:
    # the left is arm A (analytic sampler, no interpolation, no mask) where the
    # fit's declared orders hold, the right is arm B (MeshSampler behind a
    # staircase SolidMask) where the 2-sample fit's second order does not
    # survive. The dashed guide slopes are the formal orders, not fits.
    pa = OUT / "sphere_arm_a.csv"
    pb = OUT / "sphere_arm_b.csv"
    if pa.exists() and pb.exists():
        a = read_csv(pa)
        b = read_csv(pb)
        ms = [int(r["m"]) for r in a]
        nb = [int(r["n_cells"]) for r in b]
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
        for key, lab, mk in [("tau_err_1pt", r"$\tau_w$, 1 sample", "o"),
                             ("tau_err_2pt", r"$\tau_w$, 2 samples", "s"),
                             ("q_err_1pt", r"$q_w$, 1 sample", "^"),
                             ("q_err_2pt", r"$q_w$, 2 samples", "v")]:
            ax[0].loglog(ms, [float(r[key]) for r in a], mk + "-", label=lab)
            ax[1].loglog(nb, [float(r[key]) for r in b], mk + "-", label=lab)
        # The derived truncation prediction 4.33 (h/R)^2 * 0.7, which arm A's
        # 2-sample column is supposed to track and does.
        ax[0].loglog(ms, [float(r["tau_err_2pt_predicted"]) for r in a], "k:",
                     lw=1.2, label=r"derived $4.33\,(h/R)^2$")
        for axis, xs, title in [(ax[0], ms, "arm A: analytic sampler (GATED)"),
                                (ax[1], nb, "arm B: mesh + SolidMask (REPORTED)")]:
            e0 = float(a[0]["tau_err_1pt"]) if axis is ax[0] else float(b[0]["tau_err_1pt"])
            for q, style in [(1, ":"), (2, "--")]:
                axis.loglog(xs, [e0 * (xs[0] / m) ** q for m in xs], style,
                            color="0.6", lw=1, label=f"slope {q}")
            axis.set_title(title, fontsize=10)
            axis.grid(True, which="both", alpha=0.3)
            axis.legend(fontsize=7, ncol=2)
        ax[0].set_xlabel(r"$m = R/h_1$ (offset refinement)")
        ax[1].set_xlabel("cells per side ($4R$ cube)")
        ax[0].set_ylabel(r"relative $L_2$ error")
        fig.suptitle("probe on a curved immersed wall, vs exact Stokes flow past a sphere",
                     fontsize=11)
        fig.tight_layout()
        fig.savefig(PLOTS / "sphere_ladder.png", dpi=130)
        plt.close(fig)

        # The drag ladder: the independent integral check, and the one result
        # that is about the pressure RULE rather than about the quadrature.
        pd = OUT / "sphere_drag.csv"
        if pd.exists():
            d = read_csv(pd)
            ns = [int(r["n_markers"]) for r in d]
            fig, ax = plt.subplots(figsize=(6.6, 4.3))
            for key, lab, mk in [("total_rel", "total, NearestSample", "o"),
                                 ("form_rel", "form, NearestSample", "s"),
                                 ("viscous_rel", "viscous", "^"),
                                 ("total_rel_extrap", "total, LinearExtrapolate", "D"),
                                 ("form_rel_extrap", "form, LinearExtrapolate", "v"),
                                 ("closure", r"lattice closure $|\Sigma \hat n A|/4\pi R^2$", "x")]:
                ax.loglog(ns, [float(r[key]) for r in d], mk + "-", label=lab)
            ax.axhline(1e-2, color="C3", ls="--", lw=1, label="declared band, 1e-2")
            ax.set_xlabel("Fibonacci markers $N$")
            ax.set_ylabel("relative error vs Stokes' law")
            ax.set_title(r"drag from the hand-off records vs $6\pi\mu R U$")
            ax.legend(fontsize=7)
            ax.grid(True, which="both", alpha=0.3)
            fig.tight_layout()
            fig.savefig(PLOTS / "sphere_drag.png", dpi=130)
            plt.close(fig)

        print("sphere, observed orders from the committed CSVs:")
        for key, lab in [("tau_err_1pt", "tau_w, 1 sample"),
                         ("tau_err_2pt", "tau_w, 2 samples"),
                         ("q_err_1pt", "q_w, 1 sample"),
                         ("q_err_2pt", "q_w, 2 samples")]:
            qa = fit_order(ms, [float(r[key]) for r in a])
            qb = fit_order(nb, [float(r[key]) for r in b])
            print(f"  {lab:<18} arm A (gated) = {qa:.3f}   arm B (reported) = {qb:.3f}")
    else:
        print("no out/sphere_arm_*.csv — skipping the sphere plots", file=sys.stderr)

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
        for key, lab, mk, col in [("tau_err_1pt", "1 sample (solver-consistent)", "o", "C0"),
                                  ("tau_err_2pt", "2 samples (linear-reflection shift)", "s", "C1"),
                                  ("p_err", "$p_w$ (nearest)", "^", "C2")]:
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
        # The observed orders the README quotes, printed from the same CSVs the
        # figure is drawn from, over the rungs that reached the common end time.
        print(f"cfd ladder, fitted over ny = {ny} (t >= 7.9/a):")
        for key, lab in [("tau_err_1pt", "tau_w, 1 sample"),
                         ("tau_err_2pt", "tau_w, 2 samples"),
                         ("p_err", "p_w (nearest)")]:
            q = fit_order(ny, [float(r[key]) for r in done])
            print(f"  observed order, {lab:<22} = {q:.3f}")
        if part:
            print("  WITHHELD (capped before t = 8/a): "
                  + ", ".join(f'ny={r["ny"]} at t={float(r["t_final_over_tau"]):.2f}/a'
                              for r in part))
    else:
        print("no out/cfd_ny*.csv — skipping the CFD ladder plot", file=sys.stderr)
    print("wrote plots to", PLOTS)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--run", action="store_true", help="ode + probe + erosion + handoff")
    ap.add_argument("--run-cfd", action="store_true", help="the CFD grid ladder")
    ap.add_argument("--mac-run", action="store_true", help="push CFD cases to a Mac mini")
    ap.add_argument("--mac-host", default="auto",
                    help="which Mac the CFD ladder runs on (macos-arm64-a | macos-arm64-b | auto). "
                         "Pin it to one host so the wall times in the README are "
                         "comparable to each other.")
    ap.add_argument("--plot", action="store_true")
    a = ap.parse_args()
    if not any([a.build, a.run, a.run_cfd, a.plot]):
        ap.error("pick at least one of --build / --run / --run-cfd / --plot")
    rc = 0
    if a.build:
        build()
    ran = [Path(__file__).with_name("results.json")] if a.run else []
    ran += [OUT / f"cfd_ny{ny}.csv" for ny in CFD_NYS] if a.run_cfd else []
    before = record_stamps(ran)
    if a.run:
        rc |= run_cheap()
    if a.run_cfd:
        rc |= run_cfd(a.mac_run, a.mac_host)
    if not_rewritten(before):
        sys.exit(rc or 1)
    if a.plot:
        plot()
    sys.exit(rc)


if __name__ == "__main__":
    main()
