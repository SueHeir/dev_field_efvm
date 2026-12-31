#!/usr/bin/env python3
"""Run, re-check and plot the `bench_viscous_periodic_shear` rank ladder.

Two uses:

* ``--run`` dispatches the case set to the Mac minis through
  ``~/projects/fleet/bin/mac-run`` (two concurrent jobs per Mac, so both Macs
  work at once), then pulls the JSON records back into ``out/json/``. Every
  number in this benchmark comes from a Mac; the host is recorded inside each
  JSON.
* with no flags it reads the committed ``out/json/*.json``, re-derives every
  gate verdict from the raw numbers, and regenerates the committed plots. So the
  figures and the verdict rebuild on any box with no Mac and no MPI.

The Rust binary writes **raw numbers and the declared bands, and no verdict**.
Every PASS/FAIL below is computed here, from those raw numbers, by arithmetic
written independently of the Rust reduction — including an independent numpy
recomputation of the initial conserved totals straight from the analytic initial
condition (gate G6). A bug in the Rust reduction therefore cannot pass a gate by
also writing its own pass.

Usage:
    $BENCH_PYTHON examples/bench_viscous_periodic_shear/sweep.py --run
    $BENCH_PYTHON examples/bench_viscous_periodic_shear/sweep.py
"""

from __future__ import annotations

import argparse
import json
import math
import shlex
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_sweeplib"))
from sweeplib import mac_host, not_rewritten, record_stamps  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "examples" / "bench_viscous_periodic_shear"
JSON_DIR = CASE / "out" / "json"
PLOTS = CASE / "plots"
MAC_RUN = Path.home() / "projects" / "fleet" / "bin" / "mac-run"
BIN = "bench_viscous_periodic_shear"
FEATURES = ["--features", "mpi_uniform"]

ROWS = ["mass", "p_x", "p_y", "p_z", "energy"]
RANKS = [1, 2, 4, 8]

# ── the case set ────────────────────────────────────────────────────────────
# Two mesh levels, each at all four rank counts. The step counts are chosen so
# the two levels cost about the same and both are long enough that a *linear*
# round-off leak would be visible: at n = 32, 1000 steps x 3 substages is the
# same budget `bench_verification`'s conservation gate uses.
LEVELS = [(32, 400), (64, 800)]
# The two levels are run to the **same physical time**: dt is acoustic-limited so
# dt ~ h, and 800 steps at n = 64 is the same elapsed time as 400 at n = 32. The
# band changes with both n and steps, which is what makes two levels a test of
# the band model and not just of the solver.
#
# Negative control and predicate table: serial, cheap.
LEAKY = (32, 400)
# Diagnostic step scan on a small grid, viscous and inviscid, to record how the
# energy drift grows with integration time. Not gated except for the inviscid
# arm (G7), which IS gated: it is what localises the energy FAIL to the viscous
# flux rather than to the box, the halo or the reduction.
SCAN_N = 16
SCAN_STEPS = [10, 40, 160, 640]
# `--mode seam` takes this many steps first, to get the field off the special
# separable structure of the analytic IC (see the rustdoc on `mode_seam`).
SEAM_STEPS = 160
# Per-case wall-clock cap [s]. A run that hits its cap records
# stop_reason="timeout" and is WITHHELD, never a PASS.
CAP = 900.0

# ── bands ───────────────────────────────────────────────────────────────────
# Reproduced here from the same closed form the Rust binary uses, so the two are
# an independent pair rather than one number read twice; `check_bands_agree`
# asserts they match what each JSON carries, to 1e-15 relative.
EPS = 2.220446049250313e-16
HEADROOM = 10.0
RK3_SUBSTEPS = 3


def band_drift(n: int, steps: int) -> float:
    n_cells = float(n) ** 3
    n_faces = 3.0 * n_cells
    n_sub = float(steps * RK3_SUBSTEPS)
    return HEADROOM * EPS * (math.sqrt(n_sub * n_faces) + math.sqrt(n_cells))


def band_rank_initial(n: int) -> float:
    return HEADROOM * EPS * 2.0 * math.sqrt(float(n) ** 3)


def band_rank_final(n: int, steps: int) -> float:
    return 2.0 * band_drift(n, steps) + band_rank_initial(n)


def deterministic_sum_bound(n: int) -> float:
    """Worst-case forward error of *naive* summation of `N` same-sign terms,
    `2 (N-1) eps` for the difference of two orderings (Higham, *Accuracy and
    Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, Thm 4.1).

    Reported as a **diagnostic beside** `band_rank_initial`, never as the gate.
    `band_rank_initial`'s `sqrt(N)` is a random-walk model, which is right for a
    sum with mixed signs (the momentum and energy rows) and *wrong* for a sum of
    strictly positive terms (the mass row: `N` copies of `rho0 h^3`, where every
    rounding biases the same way). The band was declared before the first run and
    is not moved; see README 7.2 for the consequence, which is a recorded FAIL on
    one row.
    """
    return 2.0 * (float(n) ** 3 - 1.0) * EPS


# Non-vacuity floors, mirrored from the Rust constants.
BAND_KE_DROP_MIN = 0.01
BAND_TANGENTIAL_MIN_FRAC = 0.25
# The negative control must miss the band by at least this factor, or the gate
# has no power.
BAND_CONTROL_MARGIN = 1.0e3

# ── problem constants, mirrored from main.rs for the independent IC check ───
L = 1.0
A_SHEAR = 34.0
ALPHA = 0.4
DRIFT = [17.0, 11.0, 7.0]
RHO0 = 1.225
P0 = 101325.0
GAMMA = 1.4
R_GAS = 287.058


# ── dispatch ────────────────────────────────────────────────────────────────

def shear_case(n: int, steps: int, ranks: int, inviscid: bool = False) -> dict:
    suffix = "_inviscid" if inviscid else ""
    return dict(
        name=f"shear_n{n}_s{steps}_r{ranks}{suffix}",
        ranks=ranks,
        argv=["--mode", "shear", "--n", str(n), "--steps", str(steps),
              "--probe-every", str(max(1, steps // 50)),
              "--max-secs", str(CAP)] + (["--inviscid"] if inviscid else []),
        # Serial-equivalent work, divided by the ranks that share it.
        weight=(n ** 3) * steps / ranks,
    )


def all_cases() -> list[dict]:
    cases = []
    for n, steps in LEVELS:
        for r in RANKS:
            cases.append(shear_case(n, steps, r))
        # Inviscid control at one rank: same box, same IC, same steps, viscous
        # term switched off.
        cases.append(shear_case(n, steps, 1, inviscid=True))
    for steps in SCAN_STEPS:
        cases.append(shear_case(SCAN_N, steps, 1))
        cases.append(shear_case(SCAN_N, steps, 1, inviscid=True))
    n, steps = LEAKY
    cases.append(
        dict(name=f"leaky_n{n}_s{steps}", ranks=1,
             argv=["--mode", "leaky", "--n", str(n), "--steps", str(steps),
                   "--max-secs", str(CAP)],
             weight=(n ** 3) * steps)
    )
    cases.append(dict(name="predicate", ranks=1,
                      argv=["--mode", "predicate"], weight=1))
    # The minimal reproducer for the energy FAIL (README 7.1).
    cases.append(dict(name=f"seam_n{SCAN_N}_s{SEAM_STEPS}", ranks=1,
                      argv=["--mode", "seam", "--n", str(SCAN_N),
                            "--steps", str(SEAM_STEPS)],
                      weight=(SCAN_N ** 3) * SEAM_STEPS))
    return cases


def split_cases(cases: list[dict], n: int) -> list[list[dict]]:
    """Greedy longest-processing-time split, heaviest case first."""
    buckets: list[list[dict]] = [[] for _ in range(n)]
    loads = [0.0] * n
    for c in sorted(cases, key=lambda c: -c["weight"]):
        i = loads.index(min(loads))
        buckets[i].append(c)
        loads[i] += c["weight"]
    return buckets


def remote_script(cases: list[dict]) -> str:
    """One shell command that builds and runs this bucket's cases **in
    sequence** on a Mac. Sequential on purpose: an `mpirun -np 8` case already
    wants eight cores, so overlapping two of them would make every wall time in
    the record a contention measurement."""
    rel_json = shlex.quote(str(JSON_DIR.relative_to(ROOT)))
    lines = [
        "set -u",
        f"mkdir -p {rel_json}",
        f"cargo build --release --example {BIN} {' '.join(FEATURES)} || exit 1",
        "rc=0",
    ]
    for c in cases:
        argv = " ".join(shlex.quote(a) for a in c["argv"])
        launcher = "" if c["ranks"] == 1 and c["name"] == "predicate" else f"mpirun -np {c['ranks']} "
        lines.append(f"echo '=== {c['name']} ==='")
        lines.append(
            f"{launcher}./target/release/examples/{BIN} {argv} --out {rel_json} "
            f"> out_{c['name']}.log 2>&1 || {{ echo FAILED {c['name']}; rc=1; }}"
        )
        lines.append(f"tail -14 out_{c['name']}.log")
    lines.append("exit $rc")
    return "\n".join(lines)


def dispatch(jobs_per_host: int) -> int:
    hosts = ["macos-arm64-a", "macos-arm64-b"]
    slots = [(h, s) for h in hosts for s in range(jobs_per_host)]
    buckets = split_cases(all_cases(), len(slots))
    procs = []
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    for (host, slot), bucket in zip(slots, buckets):
        if not bucket:
            continue
        cmd = [str(MAC_RUN), "--host", mac_host(host),
               "--pull", str(JSON_DIR.relative_to(ROOT)),
               "--", remote_script(bucket)]
        log = CASE / f"out/mac_{host}_{slot}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        print(f"[dispatch] {host}#{slot}: {', '.join(c['name'] for c in bucket)}", flush=True)
        procs.append((f"{host}#{slot}", log,
                      subprocess.Popen(cmd, cwd=ROOT, stdout=log.open("w"),
                                       stderr=subprocess.STDOUT)))
    bad = 0
    for tag, log, p in procs:
        rc = p.wait()
        print(f"[dispatch] {tag} exit={rc} (log {log})", flush=True)
        if rc != 0:
            bad += 1
    return bad


# ── independent recomputation of the initial totals ─────────────────────────

def analytic_initial_totals(n: int) -> list[float]:
    """`(mass, p_x, p_y, p_z, energy)` of the analytic initial condition, sampled
    at cell centres on the same `n**3` grid and multiplied by the cell volume.

    Written from README §2's formulas, not from the Rust source, and summed by
    numpy's pairwise reduction rather than the solver's naive loop — so it is an
    independent check of both the initial condition and the whole-domain
    reduction, not a re-run of them.
    """
    import numpy as np

    h = L / n
    c = (np.arange(n) + 0.5) * h
    k = 2.0 * math.pi / L
    x = c[:, None, None]
    y = c[None, :, None]
    z = c[None, None, :]
    sx, sy, sz, cz = np.sin(k * x), np.sin(k * y), np.sin(k * z), np.cos(k * z)
    ux = DRIFT[0] + A_SHEAR * sy * (1.0 + ALPHA * cz) + 0.0 * sx
    uy = DRIFT[1] + A_SHEAR * ALPHA * sx * cz + 0.0 * sy
    uz = DRIFT[2] + A_SHEAR * ALPHA * sx * sy + 0.0 * sz
    ux, uy, uz = np.broadcast_arrays(ux, uy, uz)
    vol = h ** 3
    ke = 0.5 * RHO0 * (ux ** 2 + uy ** 2 + uz ** 2)
    rho_e = P0 / (GAMMA - 1.0) + ke
    return [
        float(RHO0 * vol * n ** 3),
        float(np.sum(RHO0 * ux) * vol),
        float(np.sum(RHO0 * uy) * vol),
        float(np.sum(RHO0 * uz) * vol),
        float(np.sum(rho_e) * vol),
    ]


def analytic_ke(n: int) -> float:
    import numpy as np

    h = L / n
    c = (np.arange(n) + 0.5) * h
    k = 2.0 * math.pi / L
    x, y, z = c[:, None, None], c[None, :, None], c[None, None, :]
    sx, sy, sz, cz = np.sin(k * x), np.sin(k * y), np.sin(k * z), np.cos(k * z)
    ux = DRIFT[0] + A_SHEAR * sy * (1.0 + ALPHA * cz) + 0.0 * sx
    uy = DRIFT[1] + A_SHEAR * ALPHA * sx * cz + 0.0 * sy
    uz = DRIFT[2] + A_SHEAR * ALPHA * sx * sy + 0.0 * sz
    ux, uy, uz = np.broadcast_arrays(ux, uy, uz)
    return float(np.sum(0.5 * RHO0 * (ux ** 2 + uy ** 2 + uz ** 2)) * h ** 3)


# ── gating ──────────────────────────────────────────────────────────────────

class Report:
    def __init__(self) -> None:
        self.rows: list[tuple[str, str, str, float, float, str]] = []
        self.failed = 0
        self.withheld = 0

    def check(self, gate: str, case: str, metric: str, value: float, band: float,
              lower_is_pass: bool = True) -> bool:
        ok = (value <= band) if lower_is_pass else (value >= band)
        ok = ok and math.isfinite(value)
        if not ok:
            self.failed += 1
        status = "PASS" if ok else "FAIL"
        cmp_s = "<=" if lower_is_pass else ">="
        print(f"  {gate:<4} {case:<18} {metric:<26} {value:>12.4e} {cmp_s} {band:>10.3e}  {status}")
        self.rows.append((gate, case, metric, value, band, status))
        return ok

    def note(self, gate: str, case: str, metric: str, value: float) -> None:
        print(f"  {gate:<4} {case:<18} {metric:<26} {value:>12.4e}    (diagnostic)")
        self.rows.append((gate, case, metric, value, float("nan"), "DIAGNOSTIC"))

    def withhold(self, gate: str, case: str, why: str) -> None:
        self.withheld += 1
        print(f"  {gate:<4} {case:<18} {'--':<26} {'':>12} {'':>13}  WITHHELD ({why})")
        self.rows.append((gate, case, why, float("nan"), float("nan"), "WITHHELD"))

    def write_csv(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w") as f:
            f.write("gate,case,metric,value,band,status\n")
            for g, c, m, v, b, s in self.rows:
                vs = "" if not math.isfinite(v) else f"{v:.17e}"
                bs = "" if not math.isfinite(b) else f"{b:.17e}"
                f.write(f"{g},{c},{m},{vs},{bs},{s}\n")


def load() -> dict[str, dict]:
    out = {}
    for p in sorted(JSON_DIR.glob("*.json")):
        out[p.stem] = json.loads(p.read_text())
    return out


def check_bands_agree(rep: Report, rec: dict, n: int, steps: int) -> None:
    """The Rust binary and this script derive the bands from the same closed
    form in two languages. If they ever disagree, every verdict below is
    meaningless, so this is a hard precondition rather than a measured row."""
    for key, mine in (
        ("band_drift", band_drift(n, steps)),
        ("band_rank_initial", band_rank_initial(n)),
        ("band_rank_final", band_rank_final(n, steps)),
        ("band_ke_drop_min", BAND_KE_DROP_MIN),
        ("band_tangential_min_frac", BAND_TANGENTIAL_MIN_FRAC),
    ):
        theirs = rec[key]
        assert abs(theirs - mine) <= 1e-15 * max(abs(mine), 1e-300), (
            f"{key}: Rust says {theirs!r}, sweep.py says {mine!r}"
        )


def gate(records: dict[str, dict]) -> Report:
    rep = Report()
    print("\n── G0: the fixed predicate's truth table ───────────────────────────")
    pred = records.get("predicate")
    if pred is None:
        rep.withhold("G0", "predicate", "no predicate.json")
    else:
        bad = [r["case"] for r in pred["rows"] if r["status"] != "PASS"]
        rep.check("G0", "predicate", "rows_failing", float(len(bad)), 0.0)
        for r in pred["rows"]:
            print(f"       {r['case']:<40} accepted={r['accepted']!s:<6} "
                  f"expected={r['expected']!s:<6} {r['status']}")

    for n, steps in LEVELS:
        print(f"\n── n = {n}^3, {steps} steps ────────────────────────────────────────")
        present = {}
        for r in RANKS:
            rec = records.get(f"shear_n{n}_s{steps}_r{r}")
            if rec is None:
                rep.withhold("G1", f"n{n}/r{r}", "no json")
                continue
            check_bands_agree(rep, rec, n, steps)
            if rec["stop_reason"] != "completed" or rec["steps_completed"] != rec["steps_requested"]:
                rep.withhold("G1", f"n{n}/r{r}",
                             f"{rec['stop_reason']} at {rec['steps_completed']}/"
                             f"{rec['steps_requested']} steps")
                continue
            present[r] = rec

        # G1: per-rank-count drift of each conserved row.
        for r, rec in present.items():
            band = rec["band_drift"]
            for i, row in enumerate(ROWS):
                rep.check("G1", f"n{n}/r{r}", f"drift_{row}", rec["max_rel_drift"][i], band)

        # G2: the run was not vacuous.
        for r, rec in present.items():
            rep.check("G2", f"n{n}/r{r}", "ke_drop_rel", rec["ke_drop_rel"],
                      rec["band_ke_drop_min"], lower_is_pass=False)
            rep.check("G2", f"n{n}/r{r}", "tangential_grad_frac",
                      rec["tangential_grad_frac_of_analytic"],
                      rec["band_tangential_min_frac"], lower_is_pass=False)
            rep.check("G2", f"n{n}/r{r}", "neg_min_rho", -rec["min_rho_final"], 0.0)
            # The viscous work must dwarf the round-off floor, or "conservation
            # at round-off" would be a statement about a stationary field.
            rep.check("G2", f"n{n}/r{r}", "roundoff_over_ke_drop",
                      rec["band_drift"] / rec["ke_drop_rel"], 1.0e-3)

        # G3 / G4: rank-count invariance of the totals, against the 1-rank run.
        if 1 in present and len(present) > 1:
            base = present[1]
            for r, rec in present.items():
                if r == 1:
                    continue
                for i, row in enumerate(ROWS):
                    d0 = abs((rec["totals_initial"][i] - base["totals_initial"][i])
                             / base["totals_initial"][i])
                    df = abs((rec["totals_final"][i] - base["totals_final"][i])
                             / base["totals_final"][i])
                    rep.check("G3", f"n{n}/r1-r{r}", f"initial_{row}", d0,
                              rec["band_rank_initial"])
                    rep.check("G4", f"n{n}/r1-r{r}", f"final_{row}", df,
                              rec["band_rank_final"])
                rep.note("G4", f"n{n}/r{r}", "wall_secs", rec["wall_secs"])
        elif present:
            rep.withhold("G3", f"n{n}", "no 1-rank reference run to compare against")

        # G5: the 1-rank record against an independent numpy recomputation of
        # the initial totals from the analytic IC.
        if 1 in present:
            try:
                ref = analytic_initial_totals(n)
            except ImportError:
                rep.withhold("G5", f"n{n}", "numpy unavailable")
            else:
                base = present[1]
                for i, row in enumerate(ROWS):
                    d = abs((base["totals_initial"][i] - ref[i]) / ref[i])
                    rep.check("G5", f"n{n}/r1", f"ic_vs_numpy_{row}", d,
                              base["band_rank_initial"])

        # G7: the inviscid control. Same box, same IC, same steps, viscous term
        # switched off. If the energy row fails with the viscous term on and
        # passes with it off, the fault is in the viscous flux and not in the
        # box, the periodic halo, the reduction or the integrator.
        inv = records.get(f"shear_n{n}_s{steps}_r1_inviscid")
        if inv is None:
            rep.withhold("G7", f"n{n}/inviscid", "no json")
        elif inv["stop_reason"] != "completed":
            rep.withhold("G7", f"n{n}/inviscid", inv["stop_reason"])
        else:
            for i, row in enumerate(ROWS):
                rep.check("G7", f"n{n}/inviscid", f"drift_{row}",
                          inv["max_rel_drift"][i], inv["band_drift"])

        # Diagnostic: the deterministic naive-summation bound beside the band
        # that G3 actually gates on.
        rep.note("G3", f"n{n}", "deterministic_sum_bound", deterministic_sum_bound(n))

    print("\n── G8: energy drift against integration time (diagnostic + inviscid gate) ──")
    for steps in SCAN_STEPS:
        v = records.get(f"shear_n{SCAN_N}_s{steps}_r1")
        iv = records.get(f"shear_n{SCAN_N}_s{steps}_r1_inviscid")
        if v:
            rep.note("G8", f"n{SCAN_N}/s{steps}/visc", "drift_energy",
                     v["max_rel_drift"][4])
            rep.note("G8", f"n{SCAN_N}/s{steps}/visc", "ke_drop_rel", v["ke_drop_rel"])
        if iv:
            rep.check("G8", f"n{SCAN_N}/s{steps}/inv", "drift_energy",
                      iv["max_rel_drift"][4], iv["band_drift"])

    print("\n── G9: the seam-face reproducer (diagnostic) ──────────────────────")
    seam = records.get(f"seam_n{SCAN_N}_s{SEAM_STEPS}")
    if seam is None:
        rep.withhold("G9", "seam", "no json")
    else:
        for a in seam["axes"]:
            rep.note("G9", f"seam/axis{a['axis']}", "rel_d_energy_flux",
                     a["max_rel_d_energy_flux"])
            rep.note("G9", f"seam/axis{a['axis']}", "abs_d_stress_Pa",
                     a["max_abs_d_stress"])

    print("\n── G6: negative control (axis z zero-gradient, not periodic) ───────")
    n, steps = LEAKY
    leaky = records.get(f"leaky_n{n}_s{steps}")
    if leaky is None:
        rep.withhold("G6", f"leaky_n{n}", "no json")
    elif leaky["stop_reason"] != "completed":
        rep.withhold("G6", f"leaky_n{n}", leaky["stop_reason"])
    else:
        margin = max(leaky["rel_drift"]) / leaky["band_drift"]
        for i, row in enumerate(ROWS):
            rep.note("G6", f"leaky_n{n}", f"drift_{row}", leaky["rel_drift"][i])
        rep.check("G6", f"leaky_n{n}", "worst_row_over_band", margin,
                  BAND_CONTROL_MARGIN, lower_is_pass=False)
    return rep


# ── plots ───────────────────────────────────────────────────────────────────

def plots(records: dict[str, dict]) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("[plots] matplotlib/numpy unavailable; skipping")
        return
    PLOTS.mkdir(parents=True, exist_ok=True)

    # Figure 1: drift of each conserved row against step, one panel per rank
    # count, for the finest level that has a full ladder.
    for n, steps in LEVELS:
        recs = {r: records.get(f"shear_n{n}_s{steps}_r{r}") for r in RANKS}
        recs = {r: v for r, v in recs.items() if v}
        if not recs:
            continue
        fig, axes = plt.subplots(1, len(recs), figsize=(4.0 * len(recs), 3.6),
                                 sharey=True, squeeze=False)
        for ax, (r, rec) in zip(axes[0], sorted(recs.items())):
            t0 = rec["totals_initial"]
            series = rec["series"]
            step = [s["step"] for s in series]
            for i, row in enumerate(ROWS):
                d = [abs((s["totals"][i] - t0[i]) / t0[i]) for s in series]
                ax.semilogy(step, [max(x, 1e-20) for x in d], label=row, lw=1.2)
            ax.axhline(rec["band_drift"], color="k", ls="--", lw=1.0,
                       label="declared band")
            ax.set_title(f"{r} rank(s), grid {rec['proc_grid']}")
            ax.set_xlabel("step")
            ax.grid(alpha=0.3, which="both")
        axes[0][0].set_ylabel("|ΔT| / T(0)")
        axes[0][-1].legend(fontsize=7, loc="lower right")
        fig.suptitle(f"Conserved-total drift, triply periodic viscous shear layer, "
                     f"n = {n}³, {steps} steps")
        fig.tight_layout()
        p = PLOTS / f"drift_vs_step_n{n}.png"
        fig.savefig(p, dpi=130)
        plt.close(fig)
        print(f"[plots] wrote {p}")

    # Figure 2: worst drift per row against rank count, with the band.
    fig, axes = plt.subplots(1, len(LEVELS), figsize=(5.2 * len(LEVELS), 3.8),
                             squeeze=False)
    for ax, (n, steps) in zip(axes[0], LEVELS):
        for i, row in enumerate(ROWS):
            xs, ys = [], []
            for r in RANKS:
                rec = records.get(f"shear_n{n}_s{steps}_r{r}")
                if rec:
                    xs.append(r)
                    ys.append(max(rec["max_rel_drift"][i], 1e-20))
            if xs:
                ax.loglog(xs, ys, "o-", label=row, lw=1.2, ms=4)
        ax.axhline(band_drift(n, steps), color="k", ls="--", lw=1.0,
                   label="declared band")
        ax.set_xscale("log", base=2)
        ax.set_xticks(RANKS)
        ax.set_xticklabels([str(r) for r in RANKS])
        ax.set_xlabel("MPI ranks")
        ax.set_title(f"n = {n}³, {steps} steps")
        ax.grid(alpha=0.3, which="both")
    axes[0][0].set_ylabel("max |ΔT| / T(0)")
    axes[0][-1].legend(fontsize=7)
    fig.suptitle("Conservation is independent of the rank count")
    fig.tight_layout()
    p = PLOTS / "drift_vs_ranks.png"
    fig.savefig(p, dpi=130)
    plt.close(fig)
    print(f"[plots] wrote {p}")

    # Figure 3: the physics is live — kinetic energy decays while the five
    # conserved totals do not. Diagnostic only.
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    for n, steps in LEVELS:
        rec = records.get(f"shear_n{n}_s{steps}_r1") or records.get(f"shear_n{n}_s{steps}_r2")
        if not rec:
            continue
        s = rec["series"]
        t = np.array([x["time"] for x in s])
        ke = np.array([x["ke"] for x in s])
        ax.plot(t * 1e3, ke / ke[0], "-", lw=1.4, label=f"measured, n = {n}³")
    # Linear-theory reference: the shear part of the kinetic energy decays as
    # exp(-2 ν k² t) while the uniform-drift part does not.
    nrec = records.get(f"shear_n{LEVELS[0][0]}_s{LEVELS[0][1]}_r1")
    if nrec:
        import numpy as _np
        nu = nrec["mu"] / RHO0
        k = 2.0 * math.pi / L
        ke_tot = analytic_ke(LEVELS[0][0])
        ke_drift = 0.5 * RHO0 * sum(d * d for d in DRIFT) * L ** 3
        ke_shear = ke_tot - ke_drift
        t = _np.array([x["time"] for x in nrec["series"]])
        ref = (ke_drift + ke_shear * _np.exp(-2.0 * nu * k * k * t)) / ke_tot
        ax.plot(t * 1e3, ref, "k--", lw=1.0,
                label=r"linear theory $e^{-2\nu k^2 t}$ on the shear part")
    ax.set_xlabel("t [ms]")
    ax.set_ylabel("KE(t) / KE(0)")
    ax.set_title("The shear layer really decays (diagnostic, not a gate)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    p = PLOTS / "ke_decay.png"
    fig.savefig(p, dpi=130)
    plt.close(fig)
    print(f"[plots] wrote {p}")

    # Figure 4: the energy drift against integration time, viscous vs inviscid.
    # This is the figure that localises the FAIL.
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    for tag, suffix, style in (("viscous", "", "o-"), ("inviscid", "_inviscid", "s--")):
        xs, ys = [], []
        for steps in SCAN_STEPS:
            rec = records.get(f"shear_n{SCAN_N}_s{steps}_r1{suffix}")
            if rec:
                xs.append(steps)
                ys.append(max(rec["max_rel_drift"][4], 1e-20))
        if xs:
            ax.loglog(xs, ys, style, label=f"{tag}: |ΔE| / E(0)", lw=1.3, ms=4)
    bx = [s_ for s_ in SCAN_STEPS]
    ax.loglog(bx, [band_drift(SCAN_N, s_) for s_ in bx], "k--", lw=1.0,
              label="declared band")
    ax.set_xlabel("SSP-RK3 steps")
    ax.set_ylabel("max |ΔE| / E(0)")
    ax.set_title(f"Energy drift vs integration time, n = {SCAN_N}³, 1 rank")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    fig.tight_layout()
    p = PLOTS / "energy_drift_vs_steps.png"
    fig.savefig(p, dpi=130)
    plt.close(fig)
    print(f"[plots] wrote {p}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true",
                    help="dispatch the case set to the Mac minis first")
    # One job per host, not two. `mac-run` ships this worktree to a single
    # remote path per (repo, worktree), and rsyncs with --delete: two concurrent
    # jobs from the same worktree clobber each other's output files, and the
    # last --pull wins. Measured 2026-12-05: a two-per-host dispatch landed 5 of
    # 9 records. Raise it only if mac-run grows per-job remote paths.
    ap.add_argument("--jobs-per-host", type=int, default=1)
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()

    if args.run:
        before = record_stamps(JSON_DIR / f"{c['name']}.json" for c in all_cases())
        bad = dispatch(args.jobs_per_host)
        if bad:
            print(f"[run] {bad} dispatch job(s) reported failure; gating what landed anyway")
        if not_rewritten(before):
            return 1

    records = load()
    if not records:
        print(f"no records in {JSON_DIR}; run with --run first")
        return 2
    rep = gate(records)
    rep.write_csv(CASE / "out" / "gates.csv")
    if not args.no_plots:
        plots(records)

    print()
    verdict = "PASS" if rep.failed == 0 else "FAIL"
    print(f"bench_viscous_periodic_shear: {verdict}  "
          f"({rep.failed} failing check(s), {rep.withheld} withheld)")
    print(f"wrote {CASE / 'out' / 'gates.csv'}")
    return 0 if rep.failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
