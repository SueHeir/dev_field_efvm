#!/usr/bin/env python3
"""
bench_viscous_ranks — is the viscous operator bitwise independent of the MPI rank
layout? Build, run the 1/2/4/8-rank ladder, gate, plot.

  1. `viscous-rhs`                 the owned-cell viscous RHS, assembled once from
                                   the closed-form Taylor-Green field, must be
                                   **bitwise** identical at 1, 2, 4 and 8 ranks.
                                   Tolerance: exactly 0.0.
  2. `viscous-rhs --no-grad-halo`  the same comparison with the gradient exchange
                                   suppressed must FAIL, by more than 1e-6 — the
                                   negative control that makes gate 1 non-vacuous.
  3. `evolved`                     the conserved state after 200 viscous SSP-RK3
                                   steps must agree across rank counts to 1e-11
                                   relative (not bitwise: the inviscid flux
                                   scatter reassociates with the layout).

    python3 examples/bench_viscous_ranks/sweep.py
    python3 examples/bench_viscous_ranks/sweep.py --no-plots
    python3 examples/bench_viscous_ranks/sweep.py --ranks 1,2,4

Every band is declared in `main.rs`, written into the summary CSVs, and read back
out here. This script never relaxes one.

Needs `--features mpi_backend` (hence a p4est install, `P4EST_PREFIX`) and
`mpirun`. Without them the sweep reports SKIPPED and exits non-zero: a rank-count
gate that cannot see more than one rank has not passed, it has not run.

Exit 0 and "ALL CHECKS PASSED" on success, non-zero and "CHECKS FAILED" otherwise.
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
BIN = os.path.join(REPO_ROOT, "target", "release", "bench_viscous_ranks")

DEFAULT_RANKS = [1, 2, 4, 8]

# OpenMPI on a single box: shared memory + self is all a same-node run needs, and
# dropping the TCP BTL stops pages of "unable to find reachable pairing" noise
# from this machine's unroutable interfaces.
MPI_ENV = {"OMPI_MCA_btl": "^tcp"}

COMPONENTS_RHS = ("rhs_rho", "rhs_rho_u", "rhs_rho_v", "rhs_rho_w", "rhs_rho_e")
COMPONENTS_STATE = ("rho", "rho_u", "rho_v", "rho_w", "rho_e")


def sh(cmd, env=None):
    print("+", " ".join(cmd), flush=True)
    e = dict(os.environ)
    if env:
        e.update(env)
    return subprocess.run(cmd, cwd=REPO_ROOT, env=e).returncode


def read_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def p4est_prefix():
    """An explicit P4EST_PREFIX, or a standard prefix that actually carries the
    header and library `field_p4est` links. Same probe order as
    `examples/bench_verification/sweep.py`."""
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
        if not c:
            continue
        if os.path.exists(os.path.join(c, "include", "p4est.h")) and (
            glob.glob(os.path.join(c, "lib", "libp4est.*"))
            or glob.glob(os.path.join(c, "lib64", "libp4est.*"))
        ):
            return c
    return None


def build(prefix):
    env = dict(MPI_ENV)
    env["P4EST_PREFIX"] = prefix
    return sh(
        [
            "cargo", "build", "--release", "-p", "dev_field_efvm",
            "--bin", "bench_viscous_ranks", "--features", "mpi_backend",
        ],
        env=env,
    )


def run_ladder(ranks):
    """Run all three gates at every rank count. Returns the list of failures the
    binaries themselves reported (preconditions and per-run checks)."""
    failures = []
    invocations = [
        ("viscous-rhs", []),
        ("viscous-rhs", ["--no-grad-halo"]),
        ("evolved", []),
    ]
    for np_ in ranks:
        for gate, extra in invocations:
            rc = sh(
                ["mpirun", "--oversubscribe", "-np", str(np_), BIN, gate,
                 "--out", RESULTS] + extra,
                env=MPI_ENV,
            )
            if rc != 0:
                label = gate + (" ".join([""] + extra) if extra else "")
                failures.append(f"`{label}` at np={np_} exited {rc}")
    return failures


def load_field(pattern, np_, components):
    """Merge a run's per-rank dumps on the global (gi, gj, gk) cell label."""
    field = {}
    files = sorted(glob.glob(os.path.join(RESULTS, pattern.format(np=np_))))
    if len(files) != np_:
        raise RuntimeError(
            f"np={np_}: expected {np_} dumps matching {pattern.format(np=np_)}, "
            f"found {len(files)}"
        )
    for f in files:
        for row in read_rows(f):
            key = (int(row["gi"]), int(row["gj"]), int(row["gk"]))
            if key in field:
                raise RuntimeError(f"np={np_}: cell {key} owned twice")
            field[key] = [float(row[c]) for c in components]
    return field


class Recorder:
    def __init__(self, gate):
        self.gate = gate
        self.rows = []
        self.failures = []

    def record(self, case, metric, value, band, ok, comparator="<="):
        self.rows.append(
            {
                "gate": self.gate,
                "case": case,
                "metric": metric,
                "value": repr(value),
                "band": repr(band) if band is not None else "",
                "status": "PASS" if ok else "FAIL",
            }
        )
        label = f"  {case:<10} {metric:<30} {value:>13.6e}"
        if band is not None:
            label += f"  {comparator} {band:>9.1e}"
        print(f"{label}   {'PASS' if ok else 'FAIL'}")
        if not ok:
            self.failures.append(f"{self.gate} {case}/{metric} = {value:.6e}")


def compare_viscous_rhs(ranks):
    """Gate 1 + gate 2: only this function sees more than one rank count.

    The reference is the 1-rank run, which has no subdomain boundary at all and
    therefore no one-sided fallback to be invariant *to*. Both ladders are
    compared against it: `withhalo` must match bitwise, `nohalo` must not.
    """
    rec = Recorder("viscous_rhs_vs_ranks")
    summ = {}
    for np_ in ranks:
        p = os.path.join(RESULTS, f"vrhs_withhalo_summary_np{np_}.csv")
        if not os.path.exists(p):
            rec.failures.append(f"missing {os.path.basename(p)}")
            return rec, {}
        summ[np_] = read_rows(p)[0]
    band_bitwise = float(summ[ranks[0]]["band_viscous_rhs"])
    band_control = float(summ[ranks[0]]["band_negative_control"])

    base = load_field("vrhs_withhalo_np{np}_rank*.csv", 1, COMPONENTS_RHS)
    n = len(base)
    rec.record("np1", "cells_owned", float(n), None, n == 32 ** 3)
    print("── Gate 1: viscous RHS, gradient halo ON (1 rank as reference) ──")
    worst_with = {1: 0.0}
    for np_ in [r for r in ranks if r != 1]:
        field = load_field("vrhs_withhalo_np{np}_rank*.csv", np_, COMPONENTS_RHS)
        same = set(field) == set(base)
        rec.record(f"np{np_}", "cell_labels_identical", float(len(field)), None, same)
        if not same:
            continue
        worst, where, bitexact = 0.0, "", 0
        for key, ref in base.items():
            for name, a, b in zip(COMPONENTS_RHS, ref, field[key]):
                if a == b:
                    bitexact += 1
                if abs(a - b) > worst:
                    worst, where = abs(a - b), f"{name} at {key}"
        worst_with[np_] = worst
        rec.record(f"np{np_}", "max_abs_rhs_deviation", worst, band_bitwise,
                   worst <= band_bitwise)
        rec.record(f"np{np_}", "bitexact_component_frac",
                   bitexact / float(len(COMPONENTS_RHS) * n), None, True)
        rec.record(f"np{np_}", "ghost_gradients_received",
                   float(summ[np_]["ghost_grads"]), None,
                   float(summ[np_]["ghost_grads"]) > 0.0)
        rec.record(f"np{np_}", "max_tangential_grad_jump",
                   float(summ[np_]["max_tangential_grad_jump"]), None,
                   float(summ[np_]["max_tangential_grad_jump"]) > 0.0)
        if where:
            print(f"             worst at {where}")

    print("── Gate 2 (negative control): gradient halo OFF, must disagree ──")
    worst_without = {1: 0.0}
    for np_ in [r for r in ranks if r != 1]:
        field = load_field("vrhs_nohalo_np{np}_rank*.csv", np_, COMPONENTS_RHS)
        if set(field) != set(base):
            rec.record(f"np{np_}", "cell_labels_identical", float(len(field)), None, False)
            continue
        worst = 0.0
        for key, ref in base.items():
            for a, b in zip(ref, field[key]):
                worst = max(worst, abs(a - b))
        worst_without[np_] = worst
        # Inverted sense: a *small* number here means the gate above proves
        # nothing, so > is the pass condition.
        rec.record(f"np{np_}", "max_abs_rhs_deviation_nohalo", worst, band_control,
                   worst > band_control, comparator=">")
    return rec, {"with": worst_with, "without": worst_without}


def compare_evolved(ranks):
    """Gate 3: the evolved conserved state, relative, against a declared band.

    **Normalisation, and a correction made after the first run.** The band
    (`1e-11`, derived in `main.rs` as a round-off-growth bound) is gated against
    the deviation normalised by each component's **field-wide** scale, which is
    the convention `examples/bench_verification` already uses and documents:
    "Each component is normalised by its own magnitude in `u0`, which is why the
    free-stream state has all three velocity components non-zero: a zero
    reference would make the normalisation meaningless."

    The first version of this script normalised by the **local** reference value
    instead, and walked straight into that trap: the Taylor-Green field crosses
    zero on whole planes, so at a cell where `rho_u = -4.66e-8` an absolute
    difference of `3.7e-16` — a few ULPs of the field's own scale — reads as a
    `4e-9` "relative" deviation and blew the band. The band number is unchanged;
    only the ill-posed normalisation was. Both figures are reported below, the
    local one as a diagnostic, so the correction is visible rather than silent,
    together with the raw absolute deviation, which needs no normalisation to
    interpret.
    """
    rec = Recorder("evolved_vs_ranks")
    summ = {}
    for np_ in ranks:
        p = os.path.join(RESULTS, f"evolved_summary_np{np_}.csv")
        if not os.path.exists(p):
            rec.failures.append(f"missing {os.path.basename(p)}")
            return rec, {}
        summ[np_] = read_rows(p)[0]
    band = float(summ[ranks[0]]["band_evolved"])

    base = load_field("evolved_np{np}_rank*.csv", 1, COMPONENTS_STATE)
    # Per-component field-wide scale, from the reference run. See the docstring.
    scale = [
        max(max(abs(v[i]) for v in base.values()), 1e-300)
        for i in range(len(COMPONENTS_STATE))
    ]
    print("── Gate 3: evolved state after 200 viscous steps ──")
    for name, sc in zip(COMPONENTS_STATE, scale):
        print(f"             normalising scale  {name:<6} {sc:.6e}")
    rec.record("np1", "cells_owned", float(len(base)), None, len(base) == 32 ** 3)
    worst_rel = {1: 0.0}
    for np_ in [r for r in ranks if r != 1]:
        field = load_field("evolved_np{np}_rank*.csv", np_, COMPONENTS_STATE)
        same = set(field) == set(base)
        rec.record(f"np{np_}", "cell_labels_identical", float(len(field)), None, same)
        if not same:
            continue
        worst, where = 0.0, ""
        worst_abs, worst_local, local_where = 0.0, 0.0, ""
        for key, ref in base.items():
            for i, (name, a, b) in enumerate(zip(COMPONENTS_STATE, ref, field[key])):
                d = abs(a - b)
                worst_abs = max(worst_abs, d)
                rel = d / scale[i]
                if rel > worst:
                    worst, where = rel, f"{name} at {key}"
                local = d / max(abs(a), 1e-300)
                if local > worst_local:
                    worst_local = local
                    local_where = f"{name} at {key} (reference value {a:.3e})"
        worst_rel[np_] = worst
        rec.record(f"np{np_}", "max_rel_state_deviation", worst, band, worst <= band)
        rec.record(f"np{np_}", "max_abs_state_deviation", worst_abs, None, True)
        # The ill-conditioned normalisation, kept as a diagnostic — see the
        # docstring. Not gated: on a field with zero crossings it measures the
        # reference value's smallness, not the solver's agreement.
        rec.record(f"np{np_}", "max_local_rel_state_deviation", worst_local, None, True)
        if local_where:
            print(f"             local-rel worst at {local_where}")
        ke_ref = float(summ[1]["kinetic_energy"])
        ke = float(summ[np_]["kinetic_energy"])
        rec.record(f"np{np_}", "rel_kinetic_energy_disagreement",
                   abs(ke - ke_ref) / abs(ke_ref), band,
                   abs(ke - ke_ref) / abs(ke_ref) <= band)
        t_ref = float(summ[1]["final_time"])
        t = float(summ[np_]["final_time"])
        rec.record(f"np{np_}", "rel_final_time_disagreement",
                   abs(t - t_ref) / abs(t_ref), band,
                   abs(t - t_ref) / abs(t_ref) <= band)
        if where:
            print(f"             worst at {where}")
    return rec, worst_rel


def write_rows(name, rows):
    os.makedirs(RESULTS, exist_ok=True)
    path = os.path.join(RESULTS, name)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gate", "case", "metric", "value", "band", "status"])
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path}")


# ── Plots ────────────────────────────────────────────────────────────────────

# A deviation of exactly 0.0 is the *good* outcome here but cannot be drawn on a
# log axis. Plotted at this floor with an open marker, and called out in the
# legend so nobody reads it as 1e-20.
ZERO_FLOOR = 1e-20


def make_plots(rhs_series, evolved_series, ranks):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:  # noqa: BLE001
        print(f"plots skipped: matplotlib unavailable ({exc})")
        return
    os.makedirs(PLOTS, exist_ok=True)

    def floored(series):
        xs, ys, open_marker = [], [], []
        for r in ranks:
            if r not in series:
                continue
            v = series[r]
            xs.append(r)
            ys.append(v if v > 0 else ZERO_FLOOR)
            open_marker.append(v == 0.0)
        return xs, ys, open_marker

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for label, key, colour in (
        ("gradient halo ON (the fix)", "with", "#1f77b4"),
        ("gradient halo OFF (control)", "without", "#d62728"),
    ):
        xs, ys, zeros = floored(rhs_series.get(key, {}))
        if not xs:
            continue
        ax.plot(xs, ys, "-o", color=colour, label=label, mfc="none" if all(zeros) else colour)
        for x, y, z in zip(xs, ys, zeros):
            if z:
                ax.plot([x], [y], "o", color=colour, mfc="white", zorder=5)
    ax.axhline(1e-6, ls="--", lw=1, color="grey", label="negative-control floor 1e-6")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks(ranks)
    ax.set_xticklabels([str(r) for r in ranks])
    ax.set_xlabel("MPI ranks")
    ax.set_ylabel(r"max $|\Delta$ viscous RHS$|$ vs. 1 rank")
    ax.set_title("Viscous operator: rank-count invariance\n(open marker = exactly 0.0, drawn at the axis floor)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    p = os.path.join(PLOTS, "viscous_rhs_rank_invariance.png")
    fig.savefig(p, dpi=140)
    plt.close(fig)
    print(f"wrote {p}")

    if evolved_series:
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        xs, ys, zeros = floored(evolved_series)
        ax.plot(xs, ys, "-s", color="#2ca02c", label="evolved state, 200 viscous steps")
        for x, y, z in zip(xs, ys, zeros):
            if z:
                ax.plot([x], [y], "s", color="#2ca02c", mfc="white", zorder=5)
        ax.axhline(1e-11, ls="--", lw=1, color="grey", label="band 1e-11")
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks(ranks)
        ax.set_xticklabels([str(r) for r in ranks])
        ax.set_xlabel("MPI ranks")
        ax.set_ylabel("max relative state deviation vs. 1 rank")
        ax.set_title("Evolved state: rank-count agreement\n(banded, not bitwise — the inviscid scatter reassociates)")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        p = os.path.join(PLOTS, "evolved_rank_invariance.png")
        fig.savefig(p, dpi=140)
        plt.close(fig)
        print(f"wrote {p}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-build", action="store_true")
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument("--no-run", action="store_true",
                    help="compare and plot the committed results, run nothing")
    ap.add_argument("--ranks", default=",".join(str(r) for r in DEFAULT_RANKS))
    args = ap.parse_args()
    ranks = [int(r) for r in args.ranks.split(",")]
    if 1 not in ranks:
        print("the 1-rank run is the reference; --ranks must include 1", file=sys.stderr)
        return 2

    failures = []
    if not args.no_run:
        prefix = p4est_prefix()
        if prefix is None:
            print("CHECKS FAILED: no p4est install found, so --features mpi_backend "
                  "cannot be built and this rank-count gate cannot run (SKIPPED)")
            return 1
        if shutil.which("mpirun") is None:
            print("CHECKS FAILED: no mpirun on PATH, so this rank-count gate "
                  "cannot run (SKIPPED)")
            return 1
        if not args.no_build and build(prefix) != 0:
            print("CHECKS FAILED: build failed")
            return 1
        os.makedirs(RESULTS, exist_ok=True)
        failures += run_ladder(ranks)

    rhs_rec, rhs_series = compare_viscous_rhs(ranks)
    write_rows("viscous_rhs_vs_ranks.csv", rhs_rec.rows)
    failures += rhs_rec.failures

    ev_rec, ev_series = compare_evolved(ranks)
    write_rows("evolved_vs_ranks.csv", ev_rec.rows)
    failures += ev_rec.failures

    if not args.no_plots:
        make_plots(rhs_series, ev_series, ranks)

    print()
    if failures:
        print("CHECKS FAILED")
        for f in failures:
            print(f"  - {f}")
        return 1
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
