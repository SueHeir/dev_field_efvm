#!/usr/bin/env python3
"""Regenerate every result and plot in `bench_axisymmetric`, and print the
PASS/FAIL table.

Nothing here computes physics: the two Rust binaries own the gates and their own
verdicts, and this script only drives them, collects their JSON, and draws. A
plot that disagreed with a binary's verdict would be a bug in this script.

    python3 examples/bench_axisymmetric/sweep.py              # full ladder
    python3 examples/bench_axisymmetric/sweep.py --nr 40 80   # choose the ladder
    python3 examples/bench_axisymmetric/sweep.py --no-run     # re-plot only
"""
import argparse
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(HERE, "out")
PLOTS = os.path.join(HERE, "plots")
CONE = os.path.join(ROOT, "target", "release", "bench_axisym_cone")
FREE = os.path.join(ROOT, "target", "release", "bench_axisym_freestream")

MACHS = [2, 4, 8]
THETAS = [10, 20, 30]


def sh(cmd, log):
    with open(log, "w") as f:
        rc = subprocess.call(cmd, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
    return rc


def run_cone(m, t, nr, jobs_cap):
    tag = f"cone_m{m}_t{t}_n{nr}"
    rc = sh(
        [CONE, "--mach", str(m), "--theta-deg", str(t), "--nr", str(nr),
         "--flux", "muscl_hllc", "--max-seconds", str(jobs_cap),
         "--json", os.path.join(OUT, tag + ".json")],
        os.path.join(OUT, tag + ".log"),
    )
    return tag, rc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nr", nargs="+", type=int, default=[40, 80, 160])
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--max-seconds", type=int, default=900)
    ap.add_argument("--no-run", action="store_true")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(PLOTS, exist_ok=True)

    if not a.no_run:
        for b in (CONE, FREE):
            if not os.path.exists(b):
                sys.exit(f"missing {b}; cargo build --release --bin "
                         f"bench_axisym_freestream --bin bench_axisym_cone")
        print("# gate 1: free-stream / quiescent preservation")
        sh([FREE, "--json", os.path.join(OUT, "freestream.json")],
           os.path.join(OUT, "freestream.log"))
        print("# Taylor-Maccoll reference self-check")
        sh([CONE, "--self-check"], os.path.join(OUT, "tm_self_check.log"))
        print(f"# gate 2 ladder: nr = {a.nr}, {a.jobs} concurrent cases")
        work = [(m, t, nr) for nr in a.nr for m in MACHS for t in THETAS]
        with ThreadPoolExecutor(max_workers=a.jobs) as ex:
            for tag, rc in ex.map(lambda w: run_cone(*w, a.max_seconds), work):
                print(f"  {tag}: rc={rc}")

    # ── collect ─────────────────────────────────────────────────────────────
    with open(os.path.join(OUT, "freestream.json")) as f:
        fsj = json.load(f)
    print()
    print(f"GATE 1 free-stream/quiescent preservation: "
          f"{'PASS' if fsj['pass'] else 'FAIL'}  "
          f"(band {fsj['band']:.1e}, {len(fsj['cases'])} cases, "
          f"worst E = {max(c['e_all'] for c in fsj['cases']):.2e})")

    cases = {}
    for nr in a.nr:
        for m in MACHS:
            for t in THETAS:
                p = os.path.join(OUT, f"cone_m{m}_t{t}_n{nr}.json")
                if os.path.exists(p):
                    with open(p) as f:
                        cases[(m, t, nr)] = json.load(f)

    print()
    print("GATE 2 Taylor-Maccoll cone")
    hdr = (f"{'M':>3} {'th_c':>5} {'nr':>4} {'cells':>8} {'E_p':>9} "
           f"{'beta_num':>9} {'beta_ref':>9} {'d_beta':>8} {'L1_sm':>10} "
           f"{'order':>6}  verdict")
    print(hdr)
    n_pass = n_fail = n_held = 0
    for m in MACHS:
        for t in THETAS:
            prev = None
            for nr in sorted(a.nr):
                c = cases.get((m, t, nr))
                if c is None:
                    continue
                order = ""
                if prev is not None and prev > 0 and c["l1_smooth"] > 0:
                    order = f"{math.log2(prev / c['l1_smooth']):6.2f}"
                prev = c["l1_smooth"]
                v = c["verdict"]
                n_pass += v == "PASS"
                n_fail += v.startswith("FAIL")
                n_held += v.startswith("WITHHELD")
                print(f"{m:>3} {t:>5} {nr:>4} {c['n_cells']:>8} "
                      f"{c['e_p']:>+9.4f} {c['beta_num_deg']:>9.4f} "
                      f"{c['beta_ref_deg']:>9.4f} "
                      f"{c['beta_num_deg'] - c['beta_ref_deg']:>+8.4f} "
                      f"{c['l1_smooth']:>10.3e} {order:>6}  {v}")
    print(f"# gate 2: {n_pass} PASS, {n_fail} FAIL, {n_held} WITHHELD")
    print("# gate 3 (r-z vs 3-D jet Mach-disk cross-check): WITHHELD - not run, "
          "see README")

    # ── plot ────────────────────────────────────────────────────────────────
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("# matplotlib unavailable; plots skipped")
        return

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for m, mk in zip(MACHS, "os^"):
        xs = [t for t in THETAS if (m, t, max(a.nr)) in cases]
        if not xs:
            continue
        nrf = max(a.nr)
        ax[0].plot(xs, [cases[(m, t, nrf)]["beta_ref_deg"] for t in xs],
                   "k-", lw=1, alpha=.4)
        ax[0].plot(xs, [cases[(m, t, nrf)]["beta_num_deg"] for t in xs],
                   mk, label=f"M={m}")
        ax[1].plot(xs, [100 * cases[(m, t, nrf)]["e_p"] for t in xs], mk + "-",
                   label=f"M={m}")
    ax[0].set(xlabel=r"cone half-angle $\theta_c$ [deg]",
              ylabel=r"shock angle $\beta$ [deg]",
              title="shock angle vs Taylor-Maccoll\n(lines = reference)")
    ax[0].legend()
    ax[1].axhspan(-2, 2, color="g", alpha=.12)
    ax[1].set(xlabel=r"cone half-angle $\theta_c$ [deg]",
              ylabel=r"$E_p$ [%]",
              title="surface pressure error at matched $\\theta$\n(band $\\pm$2 %)")
    ax[1].legend()
    for m, mk in zip(MACHS, "os^"):
        for t in THETAS:
            pts = [(cases[(m, t, nr)]["d"], cases[(m, t, nr)]["l1_smooth"])
                   for nr in sorted(a.nr) if (m, t, nr) in cases]
            if len(pts) > 1:
                ax[2].loglog([p[0] for p in pts], [p[1] for p in pts],
                             mk + "-", alpha=.7, label=f"M={m}, {t}deg")
    hs = [p[0] for p in pts] if "pts" in dir() and pts else []
    if hs:
        ax[2].loglog(hs, [hs[0] and (y / hs[0]) * pts[0][1] for y in hs],
                     "k--", lw=1, label="1st order")
    ax[2].set(xlabel="logical cell size", ylabel=r"$L_1(p)/p_\infty$, smooth",
              title="grid ladder")
    ax[2].legend(fontsize=6, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOTS, "cone_taylor_maccoll.png"), dpi=130)
    print(f"# wrote {os.path.join(PLOTS, 'cone_taylor_maccoll.png')}")


if __name__ == "__main__":
    main()
