#!/usr/bin/env python3
"""
bench_verification — the three numerical-verification gates of the dev_field_efvm
finite-volume core, end to end: build, run, gate, plot.

  1. Free-stream preservation. A uniform flow oblique to the grid must stay
     uniform to round-off for 1000 SSP-RK3 steps, on the uniform FIELD mesh
     (HLLC, Rusanov, MUSCL/minmod, MUSCL/MC; periodic and transmissive) and on a
     p4est forest carrying two 2:1 refinement jumps (HLLC, Rusanov).
  2. Discrete conservation. Total mass and energy in a closed slip-wall box must
     drift at round-off for 1000 steps (HLLC, Rusanov, MUSCL); the same box made
     triply periodic adds the three momentum components, which a slip-wall box
     cannot gate because its walls exert a real pressure impulse. A negative
     control injects a 1e-13/step mass leak and must FAIL the band.
  3. MPI rank-count invariance. The isentropic-vortex L1 density error, and the
     whole final field cell by cell, must agree to round-off at 1, 2 and 4 ranks.

    python3 examples/bench_verification/sweep.py          # everything available
    python3 examples/bench_verification/sweep.py --serial-only
    python3 examples/bench_verification/sweep.py --no-plots

Gates 1b and 3 need `--features mpi_backend`, which needs a p4est install
(`P4EST_PREFIX`) and `mpirun`. If either is missing the sweep reports those two
gates as SKIPPED and still gates the serial ones; a SKIP is never counted as a
pass.

Exit 0 and "ALL CHECKS PASSED" on success, non-zero and "CHECKS FAILED"
otherwise. Pass bands are declared in `main.rs` and read back out of the result
CSVs here — this script never relaxes one.
"""

import argparse
import csv
import glob
import os
import shutil
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
RESULTS = os.path.join(SCRIPT_DIR, "results")
PLOTS = os.path.join(SCRIPT_DIR, "plots")
BIN = os.path.join(REPO_ROOT, "target", "release", "examples", "bench_verification")

RANK_COUNTS = [1, 2, 4]

# OpenMPI on a single box: drop the TCP BTL so the run does not emit pages of
# "Unable to find reachable pairing between local and remote interfaces" from
# this machine's unroutable interfaces. Shared memory + self is all that a
# same-node run needs.
# `--oversubscribe` is passed on the argv below rather than here so it is visible
# in the echoed command. Nothing is forced about running as root: a container
# that needs OMPI_ALLOW_RUN_AS_ROOT should set it in the environment.
MPI_ENV = {"OMPI_MCA_btl": "^tcp"}


def sh(cmd, env=None, check=True):
    print("+", " ".join(cmd), flush=True)
    e = dict(os.environ)
    if env:
        e.update(env)
    proc = subprocess.run(cmd, cwd=REPO_ROOT, env=e)
    if check and proc.returncode != 0:
        print(f"command failed (exit {proc.returncode})", file=sys.stderr)
    return proc.returncode


def p4est_prefix():
    """An explicit P4EST_PREFIX, or a standard prefix that actually has the
    header + library field_p4est links. Mirrors field_p4est's own probe order
    closely enough to decide whether the mpi_backend build can be attempted."""
    explicit = os.environ.get("P4EST_PREFIX")
    cands = [explicit] if explicit else []
    cands += [
        os.path.join(os.path.expanduser("~"), ".local", "p4est-validation"),
        "/usr/local",
        "/usr",
        os.path.join(os.path.expanduser("~"), ".local"),
        "/opt/homebrew",
    ]
    for c in cands:
        if c and os.path.exists(os.path.join(c, "include", "p4est.h")):
            return c
    return None


def read_rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


# ── Gate runners ─────────────────────────────────────────────────────────────


def run_serial_gates():
    """Build on the default feature set and run the three serial subcommands.

    Returns `(results, failures)` where `results` maps gate name -> rows.
    """
    rc = sh(["cargo", "build", "--release", "--example", "bench_verification"])
    if rc != 0:
        return {}, ["serial build failed"]

    out, failures = {}, []
    # freestream-uniform and conservation exit non-zero iff a band is missed.
    for gate, sub in (
        ("freestream_uniform", "freestream-uniform"),
        ("conservation", "conservation"),
    ):
        rc = sh([BIN, sub, "--out", RESULTS], check=False)
        if rc != 0:
            failures.append(f"{sub} exited {rc}")
        path = os.path.join(RESULTS, f"{gate}.csv")
        out[gate] = read_rows(path) if os.path.exists(path) else []
        if not out[gate]:
            failures.append(f"{sub} produced no rows")

    # The negative control inverts the verdict: it exits 0 when the band was
    # correctly tripped, so a 0 here means the gate has teeth.
    rc = sh([BIN, "conservation-control", "--out", RESULTS], check=False)
    if rc != 0:
        failures.append(
            "conservation negative control did NOT trip the band — "
            "the conservation gate cannot detect a 1e-13/step mass leak"
        )
    path = os.path.join(RESULTS, "conservation_negative_control.csv")
    out["conservation_negative_control"] = (
        read_rows(path) if os.path.exists(path) else []
    )
    return out, failures


def run_mpi_gates(prefix):
    """Build with mpi_backend and run the AMR + rank-invariance gates."""
    env = {"P4EST_PREFIX": prefix}
    rc = sh(
        [
            "cargo",
            "build",
            "--release",
            "--features",
            "mpi_backend",
            "--example",
            "bench_verification",
        ],
        env=env,
    )
    if rc != 0:
        return {}, ["mpi_backend build failed"]

    out, failures = {}, []
    menv = dict(env)
    menv.update(MPI_ENV)

    # Gate 1b: AMR free-stream, serial and 2-rank (the 2-rank run additionally
    # proves the refinement jump survives a partition cut through it).
    for np_ in (1, 2):
        rc = sh(
            ["mpirun", "--oversubscribe", "-np", str(np_), BIN, "freestream-amr",
             "--out", RESULTS],
            env=menv,
            check=False,
        )
        if rc != 0:
            failures.append(f"freestream-amr at np={np_} exited {rc}")
        path = os.path.join(RESULTS, f"freestream_amr_np{np_}.csv")
        out[f"freestream_amr_np{np_}"] = read_rows(path) if os.path.exists(path) else []
        if not out[f"freestream_amr_np{np_}"]:
            failures.append(f"freestream-amr at np={np_} produced no rows")

    # Gate 3: one run per rank count, each dumping its final field.
    for f in glob.glob(os.path.join(RESULTS, "vortex_np*_rank*.csv")):
        os.remove(f)
    for np_ in RANK_COUNTS:
        rc = sh(
            ["mpirun", "--oversubscribe", "-np", str(np_), BIN, "vortex-ranks",
             "--out", RESULTS],
            env=menv,
            check=False,
        )
        if rc != 0:
            failures.append(f"vortex-ranks at np={np_} exited {rc}")
        path = os.path.join(RESULTS, f"vortex_ranks_np{np_}.csv")
        out[f"vortex_ranks_np{np_}"] = read_rows(path) if os.path.exists(path) else []
    return out, failures


def compare_rank_counts():
    """The cross-rank-count comparison: only this script sees all three runs.

    Merges each run's per-rank field dumps on the global `(gi, gj)` cell label,
    checks the label sets are identical, and reports the worst relative
    per-component deviation from the 1-rank trajectory plus the relative
    disagreement of the reduced L1 density error. Writes `rank_invariance.csv`.
    """
    summaries = {}
    for np_ in RANK_COUNTS:
        p = os.path.join(RESULTS, f"vortex_summary_np{np_}.csv")
        if not os.path.exists(p):
            return None, [f"missing {os.path.basename(p)}"]
        summaries[np_] = read_rows(p)[0]
    band = float(summaries[1]["band_rank_invariance"])

    def load(np_):
        field = {}
        files = sorted(glob.glob(os.path.join(RESULTS, f"vortex_np{np_}_rank*.csv")))
        if len(files) != np_:
            raise RuntimeError(f"np={np_}: expected {np_} dumps, found {len(files)}")
        for f in files:
            for row in read_rows(f):
                key = (int(row["gi"]), int(row["gj"]))
                if key in field:
                    raise RuntimeError(f"np={np_}: cell {key} owned twice")
                field[key] = [
                    float(row[c]) for c in ("rho", "rho_u", "rho_v", "rho_w", "rho_e")
                ]
        return field

    comps = ("rho", "rho_u", "rho_v", "rho_w", "rho_e")
    base = load(1)
    rows, failures = [], []

    def record(case, metric, value, band_or_none, ok):
        rows.append(
            {
                "gate": "rank_invariance",
                "case": case,
                "metric": metric,
                "value": repr(value),
                "band": repr(band_or_none) if band_or_none is not None else "",
                "status": "PASS" if ok else "FAIL",
            }
        )
        label = f"{case:<10} {metric:<26} {value:>12.4e}"
        if band_or_none is not None:
            label += f"  <= {band_or_none:>8.1e}"
        print(f"  {label}   {'PASS' if ok else 'FAIL'}")
        if not ok:
            failures.append(f"rank_invariance {case}/{metric} = {value:.6e}")

    print("── Gate 3 cross-rank comparison (serial trajectory as reference) ──")
    record("np1", "cells_owned", float(len(base)), None, len(base) == 64 * 64)
    for np_ in RANK_COUNTS[1:]:
        field = load(np_)
        same_labels = set(field) == set(base)
        record("np%d" % np_, "cell_labels_identical", float(len(field)), None, same_labels)
        if not same_labels:
            continue
        worst, worst_where = 0.0, ""
        bitexact = 0
        for key, ref in base.items():
            got = field[key]
            for name, a, b in zip(comps, ref, got):
                if a == b:
                    bitexact += 1
                scale = max(abs(a), 1e-300)
                rel = abs(a - b) / scale
                if rel > worst:
                    worst, worst_where = rel, f"{name} at {key}"
        record("np%d" % np_, "max_rel_field_deviation", worst, band, worst <= band)
        record(
            "np%d" % np_,
            "bitexact_component_frac",
            bitexact / (5.0 * len(base)),
            None,
            True,
        )
        if worst_where:
            print(f"             worst at {worst_where}")

        l1_ref = float(summaries[1]["l1_density_error"])
        l1 = float(summaries[np_]["l1_density_error"])
        rel_l1 = abs(l1 - l1_ref) / abs(l1_ref)
        record("np%d" % np_, "rel_l1_error_disagreement", rel_l1, band, rel_l1 <= band)

        t_ref = float(summaries[1]["final_time"])
        t = float(summaries[np_]["final_time"])
        rel_t = abs(t - t_ref) / abs(t_ref)
        record("np%d" % np_, "rel_final_time_disagreement", rel_t, band, rel_t <= band)

        halo = float(summaries[np_]["halo_recv"])
        record("np%d" % np_, "halo_recv_cells", halo, None, halo > 0.0)

    with open(os.path.join(RESULTS, "rank_invariance.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gate", "case", "metric", "value", "band", "status"])
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {os.path.join(RESULTS, 'rank_invariance.csv')}")
    return summaries, failures


# ── Plots ────────────────────────────────────────────────────────────────────

# Floor for the log axes: a drift of exactly 0.0 is a real and good outcome, but
# it cannot be drawn on a log scale. Plotted at this value with an open marker
# and called out in the legend.
ZERO_FLOOR = 1e-20


def gated(rows, metric_filter=None):
    out = []
    for r in rows:
        if r["status"] not in ("PASS", "FAIL"):
            continue
        if not r["band"]:
            continue
        if metric_filter and not metric_filter(r["metric"]):
            continue
        out.append(r)
    return out


def make_plots(serial, mpi, summaries):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(PLOTS, exist_ok=True)
    # The free-stream reference quantity whose last place the whole 1000-step
    # drift turns out to occupy: rho*v = 1.225 * 71.
    ulp_rho_v = 1.4210854715202004e-14 / (1.225 * 71.0)

    # ── Figure 1: free-stream preservation ───────────────────────────────────
    fig, ax = plt.subplots(figsize=(9.0, 4.4))
    labels, vals, colors = [], [], []
    for r in gated(serial.get("freestream_uniform", []), lambda m: m == "max_rel_drift"):
        labels.append(r["case"])
        vals.append(float(r["value"]))
        colors.append("#2f6f9f")
    for np_ in (1, 2):
        for r in gated(
            mpi.get(f"freestream_amr_np{np_}", []), lambda m: m == "max_rel_drift"
        ):
            labels.append(f"{r['case']} np{np_}")
            vals.append(float(r["value"]))
            colors.append("#b5651d")
    if labels:
        band = float(
            gated(serial["freestream_uniform"], lambda m: m == "max_rel_drift")[0]["band"]
        )
        plotted = [v if v > 0 else ZERO_FLOOR for v in vals]
        xs = range(len(labels))
        ax.bar(xs, plotted, color=colors)
        ax.axhline(band, color="#b02020", ls="--", lw=1.4, label=f"pass band {band:.0e}")
        ax.axhline(
            ulp_rho_v,
            color="#555555",
            ls=":",
            lw=1.2,
            label=f"1 ulp of rho*v ({ulp_rho_v:.2e})",
        )
        ax.set_yscale("log")
        ax.set_ylim(1e-18, max(band * 30, max(plotted) * 30))
        ax.set_xticks(list(xs))
        ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=8)
        ax.set_ylabel("max relative per-component drift")
        ax.set_title(
            "Gate 1 — free-stream preservation, 1000 SSP-RK3 steps\n"
            "blue: uniform FIELD mesh   orange: p4est forest "
            "(slab = two 2:1 jump planes, checkerboard = C/F everywhere)"
        )
        ax.legend(fontsize=8, loc="upper left")
        ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    f1 = os.path.join(PLOTS, "freestream_preservation.png")
    fig.savefig(f1, dpi=140)
    plt.close(fig)
    print("wrote", f1)

    # ── Figure 2: conservation ──────────────────────────────────────────────
    rows = serial.get("conservation", [])
    quantities = ["mass", "momentum_x", "momentum_y", "momentum_z", "energy"]
    cases = []
    for r in rows:
        if r["metric"] in quantities and r["case"] not in cases:
            cases.append(r["case"])
    vals = {(r["case"], r["metric"]): r for r in rows if r["metric"] in quantities}

    fig, ax = plt.subplots(figsize=(11.4, 4.6))
    width = 0.16
    palette = ["#2f6f9f", "#7a9e3f", "#c9a227", "#9f6f2f", "#8f4f8f"]
    band = None
    for qi, q in enumerate(quantities):
        xs, ys, diag_xs, diag_ys = [], [], [], []
        for ci, c in enumerate(cases):
            r = vals.get((c, q))
            if r is None:
                continue
            v = float(r["value"])
            x = ci + (qi - 2) * width
            if r["status"] == "DIAGNOSTIC":
                diag_xs.append(x)
                diag_ys.append(v if v > 0 else ZERO_FLOOR)
            else:
                band = band or float(r["band"])
                xs.append(x)
                ys.append(v if v > 0 else ZERO_FLOOR)
        if xs:
            ax.bar(xs, ys, width=width, color=palette[qi], label=q)
        if diag_xs:
            ax.bar(
                diag_xs,
                diag_ys,
                width=width,
                color=palette[qi],
                hatch="///",
                edgecolor="#333333",
                linewidth=0.5,
                label=f"{q} (wall impulse, not gated)",
            )
    if band:
        ax.axhline(band, color="#b02020", ls="--", lw=1.4, label=f"pass band {band:.0e}")
    ax.axhline(ulp_rho_v, color="#555555", ls=":", lw=1.2, label="1 ulp of rho*v")
    ax.set_yscale("log")
    ax.set_ylim(1e-20, 1e-1)
    ax.set_xticks(range(len(cases)))
    ax.set_xticklabels(cases, rotation=25, ha="right", fontsize=8)
    ax.set_ylabel("relative drift over 1000 steps")
    ax.set_title(
        "Gate 2 — discrete conservation, 1000 SSP-RK3 steps\n"
        "hatched: slip-wall momentum, a real wall pressure impulse — a diagnostic, not a gate"
    )
    ax.legend(fontsize=7, ncol=1, loc="center left", bbox_to_anchor=(1.01, 0.5))
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    f2 = os.path.join(PLOTS, "conservation_drift.png")
    fig.savefig(f2, dpi=140)
    plt.close(fig)
    print("wrote", f2)

    # ── Figure 3: rank-count invariance ─────────────────────────────────────
    if summaries:
        inv = os.path.join(RESULTS, "rank_invariance.csv")
        rows = read_rows(inv) if os.path.exists(inv) else []
        fig, (axa, axb) = plt.subplots(1, 2, figsize=(9.6, 4.0))
        ranks = RANK_COUNTS
        l1 = [float(summaries[r]["l1_density_error"]) for r in ranks]
        axa.plot(ranks, l1, "o-", color="#2f6f9f")
        axa.set_xscale("log", base=2)
        axa.set_xticks(ranks)
        axa.set_xticklabels([str(r) for r in ranks])
        axa.set_xlabel("MPI ranks")
        axa.set_ylabel("L1 density error vs exact vortex")
        lo, hi = min(l1), max(l1)
        mid = 0.5 * (lo + hi)
        axa.set_ylim(mid * (1 - 5e-13), mid * (1 + 5e-13))
        axa.set_title("L1 error vs rank count\n(y-axis spans 1e-12 relative)", fontsize=10, pad=18)
        axa.grid(alpha=0.3)

        def pick(metric):
            return {
                int(r["case"][2:]): float(r["value"])
                for r in rows
                if r["metric"] == metric
            }

        dev = pick("max_rel_field_deviation")
        l1d = pick("rel_l1_error_disagreement")
        td = pick("rel_final_time_disagreement")
        band = None
        for r in rows:
            if r["metric"] == "max_rel_field_deviation" and r["band"]:
                band = float(r["band"])
                break
        xs = sorted(dev)
        if xs:
            axb.plot(xs, [dev[x] for x in xs], "s-", color="#2f6f9f",
                     label="max per-cell field deviation")
            axb.plot(xs, [max(l1d[x], ZERO_FLOOR) for x in xs], "o--", color="#7a9e3f",
                     label="L1 error disagreement")
            axb.plot(xs, [max(td[x], ZERO_FLOOR) for x in xs], "^:", color="#9f6f2f",
                     label="final-time disagreement")
        if band:
            axb.axhline(band, color="#b02020", ls="--", lw=1.4, label=f"pass band {band:.0e}")
        axb.axhline(2.220446049250313e-16, color="#555555", ls=":", lw=1.2, label="1 ulp of 1.0")
        axb.plot([], [], " ", label="(an exact 0 is drawn on the 1e-20 floor)")
        axb.set_xscale("log", base=2)
        axb.set_xticks(xs or [2, 4])
        axb.set_xticklabels([str(x) for x in (xs or [2, 4])])
        axb.set_yscale("log")
        axb.set_ylim(1e-21, 1e-11)
        axb.set_xlabel("MPI ranks (vs the 1-rank trajectory)")
        axb.set_ylabel("relative disagreement")
        axb.set_title("Gate 3 — disagreement with the 1-rank run", fontsize=10, pad=18)
        axb.legend(fontsize=7, loc="upper left")
        axb.grid(alpha=0.3)
        fig.tight_layout()
        f3 = os.path.join(PLOTS, "rank_invariance.png")
        fig.savefig(f3, dpi=140)
        plt.close(fig)
        print("wrote", f3)


# ── Main ─────────────────────────────────────────────────────────────────────


def count_rows(results):
    npass = nfail = 0
    for rows in results.values():
        for r in rows:
            if r["status"] == "PASS":
                npass += 1
            elif r["status"] == "FAIL":
                nfail += 1
    return npass, nfail


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--serial-only", action="store_true",
                    help="skip the p4est/MPI gates even if they are available")
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()

    os.makedirs(RESULTS, exist_ok=True)
    failures, skipped = [], []

    serial, f = run_serial_gates()
    failures += f

    mpi, summaries = {}, None
    prefix = p4est_prefix()
    have_mpirun = shutil.which("mpirun") is not None
    if args.serial_only:
        skipped.append("gates 1b + 3 skipped by --serial-only")
    elif prefix is None:
        skipped.append("gates 1b + 3 SKIPPED: no p4est install found (set P4EST_PREFIX)")
    elif not have_mpirun:
        skipped.append("gates 1b + 3 SKIPPED: no mpirun on PATH")
    else:
        print(f"p4est prefix: {prefix}")
        mpi, f = run_mpi_gates(prefix)
        failures += f
        # Gate 3's cross-rank comparison runs even if gate 1b failed: they are
        # independent properties and swallowing one behind the other would hide
        # a result.
        if all(os.path.exists(os.path.join(RESULTS, f"vortex_summary_np{n}.csv"))
               for n in RANK_COUNTS):
            summaries, f2 = compare_rank_counts()
            failures += f2
        else:
            failures.append("gate 3 produced no vortex summaries to compare")

    if not args.no_plots:
        try:
            make_plots(serial, mpi, summaries)
        except ImportError as e:
            skipped.append(f"plots SKIPPED: {e} (set BENCH_PYTHON to a venv with matplotlib)")

    # The negative control's own CSV row is a deliberate FAIL (the band *must*
    # be tripped), so it is excluded from the pass tally and reported separately.
    tallied = {k: v for k, v in list(serial.items()) + list(mpi.items())
               if k != "conservation_negative_control"}
    npass, nfail = count_rows(tallied)
    ri = os.path.join(RESULTS, "rank_invariance.csv")
    if os.path.exists(ri):
        p2, f2 = count_rows({"ri": read_rows(ri)})
        npass += p2
        nfail += f2

    print()
    for s in skipped:
        print("SKIP:", s)
    ctrl = serial.get("conservation_negative_control", [])
    if ctrl:
        tripped = any(r["status"] == "FAIL" for r in ctrl)
        print(
            "negative control:",
            "band tripped by the injected 1e-13/step mass leak (gate has teeth)"
            if tripped
            else "band NOT tripped — the conservation gate is blind",
        )
    print(f"gated checks: {npass} passed, {nfail} failed")

    if failures or nfail:
        print("CHECKS FAILED")
        for x in failures:
            print("  -", x)
        return 1
    if skipped:
        print("ALL CHECKS PASSED (with skips listed above)")
    else:
        print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
