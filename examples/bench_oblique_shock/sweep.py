#!/usr/bin/env python3
"""bench_oblique_shock — judge the one case against the exact relations, and draw it.

The Rust binary does all the measuring. This script only *judges* and *draws*:
it reads the single JSON out of ``results/``, applies the pass bands below,
writes ``RESULTS.md`` and ``plots/validation.png``, and exits non-zero if any
band fails.

    examples/bench_oblique_shock/sweep.py            # judge + plot
    examples/bench_oblique_shock/sweep.py --run      # run the case first

The bands are stated in README.md §5 and were fixed BEFORE the case ran. Do not
edit them to make the point pass; a FAIL recorded truthfully is the correct
outcome of a gate. This script computes no physics of its own beyond re-deriving
theta from Anderson2006 Eq. (2.16) for band B5, which is a deliberate
independent restatement of B1 -- see README §5.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RESULTS = os.path.join(HERE, "results")
PLOTS = os.path.join(HERE, "plots")

LABEL = "onepoint_m3_t20_n64"
GAMMA = 1.4

# ── pass bands, fixed before the run (README.md §5) ──────────────────────────
BAND_BETA_DEG = 0.25     # B1  |beta_meas - beta_exact|
BAND_P_REL = 0.02        # B2  |p2/p1 error|
BAND_RHO_REL = 0.02      # B3  |rho2/rho1 error|
BAND_M2_REL = 0.02       # B4  |M2 error|
BAND_THETA_DEG = 0.25    # B5  |theta(beta_meas) - theta| , search-free
BAND_FIT_R2 = 0.999      # B6  shock-line fit quality
BAND_P_SPREAD = 0.05     # B7  post-shock p relative spread
BAND_STOP_REASON = "fixed_step_budget"   # B8


def theta_of_beta_deg(mach: float, beta_deg: float, gamma: float = GAMMA) -> float:
    """Anderson2006 2nd ed. Eq. (2.16), evaluated forwards.

    Explicit in theta(beta), so band B5 needs no root find of any kind. That is
    the point of having it: it restates B1 without the bisection that beta_exact
    requires, so the two cannot share a root-finding bug.
    """
    b = math.radians(beta_deg)
    m2 = mach * mach
    num = 2.0 / math.tan(b) * (m2 * math.sin(b) ** 2 - 1.0)
    den = m2 * (gamma + math.cos(2.0 * b)) + 2.0
    return math.degrees(math.atan(num / den))


def run_case() -> int:
    script = os.path.join(HERE, "run_case.sh")
    print(f"running {script}", flush=True)
    return subprocess.call([script], cwd=ROOT)


def load() -> dict:
    path = os.path.join(RESULTS, f"{LABEL}.json")
    if not os.path.exists(path):
        sys.exit(f"missing {path} — run examples/bench_oblique_shock/run_case.sh first")
    with open(path) as fh:
        return json.load(fh)


def judge(d: dict) -> tuple[list[dict], bool]:
    ex, me, er, run = d["exact"], d["measured"], d["error"], d["run"]
    theta_from_meas = theta_of_beta_deg(d["mach"], me["beta_deg"])
    checks = [
        dict(id="B1", what="|Δβ| (deg)", value=abs(er["beta_deg"]),
             band=f"≤ {BAND_BETA_DEG}", ok=abs(er["beta_deg"]) <= BAND_BETA_DEG,
             fmt="{:.4f}"),
        dict(id="B2", what="|p₂/p₁ error|", value=abs(er["p2_over_p1_rel"]),
             band=f"≤ {BAND_P_REL:.0%}", ok=abs(er["p2_over_p1_rel"]) <= BAND_P_REL,
             fmt="{:.4%}"),
        dict(id="B3", what="|ρ₂/ρ₁ error|", value=abs(er["rho2_over_rho1_rel"]),
             band=f"≤ {BAND_RHO_REL:.0%}", ok=abs(er["rho2_over_rho1_rel"]) <= BAND_RHO_REL,
             fmt="{:.4%}"),
        dict(id="B4", what="|M₂ error|", value=abs(er["m2_rel"]),
             band=f"≤ {BAND_M2_REL:.0%}", ok=abs(er["m2_rel"]) <= BAND_M2_REL,
             fmt="{:.4%}"),
        dict(id="B5", what="|θ(β_meas) − θ| (deg), search-free",
             value=abs(theta_from_meas - d["theta_deg"]),
             band=f"≤ {BAND_THETA_DEG}",
             ok=abs(theta_from_meas - d["theta_deg"]) <= BAND_THETA_DEG, fmt="{:.4f}"),
        dict(id="B6", what="shock-line fit R²", value=me["shock_fit_r2"],
             band=f"≥ {BAND_FIT_R2}", ok=me["shock_fit_r2"] >= BAND_FIT_R2, fmt="{:.6f}"),
        dict(id="B7", what="post-shock p rel. spread", value=me["post_shock_p_rel_spread"],
             band=f"≤ {BAND_P_SPREAD:.0%}",
             ok=me["post_shock_p_rel_spread"] <= BAND_P_SPREAD, fmt="{:.4%}"),
        dict(id="B8", what="stop reason", value=run["stop_reason"],
             band=f"= {BAND_STOP_REASON}", ok=run["stop_reason"] == BAND_STOP_REASON,
             fmt="{}"),
    ]
    return checks, all(c["ok"] for c in checks)


def steadiness(d: dict) -> tuple[bool, str]:
    """Did the FIXED budget steady the shock?

    Deliberately not a pass band -- see README §5. It is a reported finding,
    computed here from the JSON rather than asserted, because the honest answer
    depends on what the run did and the previous attempt's README had to be
    corrected once for guessing it in advance.
    """
    run = d["run"]
    drift = run.get("beta_drift_deg_last_quarter")
    spread = d["measured"]["beta_deg_extraction_spread"]
    resid_min = run["resid_min_over_resid0"]
    n = run["steps"]
    if drift is None or drift != drift:  # NaN
        return False, (f"β drift could not be measured ({run.get('beta_samples', 0)} "
                       f"samples in the last quarter of the run) — steadiness is UNKNOWN.")
    steady = drift <= spread
    if steady:
        return True, (
            f"**Yes.** Over the last quarter of the {n}-step budget the measured β moved by "
            f"{drift:.2e}°, which is below the {spread:.3f}° spread of the extraction itself: "
            f"β has settled to within the resolution of the instrument measuring it. The "
            f"density residual floored at {resid_min:.3e} of its first-step value at step "
            f"{run['resid_min_step']} and does not reach a 1e-4 drop — but the run never asked "
            f"it to, and the quantity being gated had stopped moving regardless.")
    return False, (
        f"**No — this is the finding, and it is the deliverable.** Over the last quarter of "
        f"the {n}-step budget the measured β was still moving by {drift:.2e}°, which exceeds "
        f"the {spread:.3f}° spread of the extraction, so the drift is real and not detector "
        f"noise. **Not converged in {n} steps.** The density residual floored at "
        f"{resid_min:.3e} of its first-step value at step {run['resid_min_step']}. The "
        f"residual history and the β history are published in the JSON and drawn in "
        f"`plots/validation.png`; any β error quoted below is therefore an error on an "
        f"unsettled wave and must not be cited as a converged result.")


def write_results(d: dict, checks: list[dict], ok: bool, steady_ok: bool, steady_msg: str) -> None:
    ex, me, er, run = d["exact"], d["measured"], d["error"], d["run"]
    L = []
    L.append("# bench_oblique_shock — results\n")
    L.append(f"**STATUS: {'PASS' if ok else 'FAIL'}** — "
             f"{sum(c['ok'] for c in checks)}/{len(checks)} bands met, one gated case.\n")
    L.append("Generated by `sweep.py` from `results/*.json`. Bands are in "
             "[README.md](README.md) §5 and were fixed before the run.\n")
    L.append(f"Host: {run_host(d)}. Scheme: {d['scheme']}.\n")
    L.append("## The one case\n")
    L.append("| | |\n|---|---|")
    L.append(f"| label | `{d['label']}` |")
    L.append(f"| M₁ | {d['mach']:g} |")
    L.append(f"| θ | {d['theta_deg']:g}° (θ_max = {d['theta_max_deg']:.3f}°, "
             f"θ/θ_max = {d['theta_over_theta_max']:.3f}) |")
    L.append(f"| grid | n_x = {d['nx']} × n_y = {d['ny']} = {d['n_cells']} cells, "
             f"one resolution, unrefined |")
    L.append(f"| stopping rule | fixed {d['steps_budget']} RK3 steps, nothing else |")
    L.append(f"| steps run | {run['steps']} ({run['flow_throughs']:.2f} domain flow-throughs) |")
    L.append(f"| wall clock | {run['wall_secs']:.1f} s |")
    L.append("")
    L.append("## Did the fixed budget steady the shock?\n")
    L.append(steady_msg + "\n")
    L.append("## Measured against exact\n")
    L.append("| quantity | measured | exact (Anderson2006) | error |\n|---|---|---|---|")
    L.append(f"| β (deg) | {me['beta_deg']:.4f} | {ex['beta_deg']:.4f} "
             f"(Eq. 2.16) | {er['beta_deg']:+.4f}° |")
    L.append(f"| p₂/p₁ | {me['p2_over_p1']:.5f} | {ex['p2_over_p1']:.5f} "
             f"(Eq. 2.1) | {er['p2_over_p1_rel']:+.3%} |")
    L.append(f"| ρ₂/ρ₁ | {me['rho2_over_rho1']:.5f} | {ex['rho2_over_rho1']:.5f} "
             f"(Eq. 2.3) | {er['rho2_over_rho1_rel']:+.3%} |")
    L.append(f"| M₂ | {me['m2']:.5f} | {ex['m2']:.5f} "
             f"(Eqs. 2.6/2.8) | {er['m2_rel']:+.3%} |")
    L.append("")
    dm2 = abs(ex["m2"] - ex["m2_rotation_route"])
    if dm2 == 0.0:
        L.append(f"The gated exact M₂ = {ex['m2']:.12f} comes from Eqs. (2.6)/(2.8); the "
                 f"independent normal-shock-plus-rotation route gives the same value to every "
                 f"digit the JSON records. The real bound on their agreement is the unit test "
                 f"`oblique::tests::the_two_m2_routes_agree`, which requires < 1e-12 over "
                 f"M ∈ {{1.8, 2, 3, 5, 8}} × θ ∈ {{1, 5, 10, 15, 20}}° — this line cannot "
                 f"resolve better than the JSON's own precision.\n")
    else:
        L.append(f"The exact M₂ by the independent normal-shock-plus-rotation route is "
                 f"{ex['m2_rotation_route']:.12f}, against {ex['m2']:.12f} from "
                 f"Eqs. (2.6)/(2.8) — a difference of {dm2:.2e}.\n")
    L.append("## Bands\n")
    L.append("| # | check | value | band | verdict |\n|---|---|---|---|---|")
    for c in checks:
        val = c["fmt"].format(c["value"])
        # `what` contains |...| absolute-value bars, which would split the
        # markdown table cell; escape them.
        what = c["what"].replace("|", "\\|")
        L.append(f"| {c['id']} | {what} | {val} | {c['band']} | "
                 f"{'**PASS**' if c['ok'] else '**FAIL**'} |")
    L.append("")
    L.append(f"**{'PASS' if ok else 'FAIL'}: {sum(c['ok'] for c in checks)}/{len(checks)} "
             f"bands met.**\n")
    L.append("## The honest error bar on β\n")
    L.append(f"β re-extracted over every detector setting that yielded a fit (centroid "
             f"half-window 1–5 cells, gradient threshold 2–16× the column mean, ρ and p as the "
             f"detected field) spans **{me['beta_deg_extraction_spread']:.3f}°** "
             f"({me['beta_deg_extraction_lo']:.3f}° to {me['beta_deg_extraction_hi']:.3f}°).")
    if me["beta_deg_extraction_spread"] > abs(er["beta_deg"]):
        L.append(f"\nThat spread is **larger** than the |Δβ| = {abs(er['beta_deg']):.4f}° "
                 f"reported above. So {me['beta_deg_extraction_spread']:.3f}°, not "
                 f"{abs(er['beta_deg']):.4f}°, is the honest bar on β at this resolution: the "
                 f"agreement is as good as the detector can resolve, and no better claim than "
                 f"that is supported. Band B1 is sized to this spread for exactly that reason.")
    else:
        L.append(f"\nThat spread is smaller than the |Δβ| = {abs(er['beta_deg']):.4f}° reported "
                 f"above, so the quoted error is dominated by the solver rather than the "
                 f"detector, and |Δβ| is the meaningful bar.")
    L.append("\n## What this does NOT show\n")
    L.append("One resolution, unrefined. **No grid-convergence claim is made or supported** — "
             "a single grid cannot distinguish a consistent scheme from cancelling errors. "
             "The full list of weaknesses, including the leading-edge corner singularity and "
             "the fact that the mesh-aligned frame means this says nothing about a staircased "
             "wedge, is in [README.md](README.md) §6. Read it before citing this result.\n")
    with open(os.path.join(HERE, "RESULTS.md"), "w") as fh:
        fh.write("\n".join(L))
    print(f"wrote {os.path.join(HERE, 'RESULTS.md')}")


def run_host(d: dict) -> str:
    host = d.get("host", "unknown")
    return f"{host} ({d.get('arch', '?')})"


def plot(d: dict) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except Exception as exc:  # pragma: no cover
        print(f"plot skipped ({exc}); set BENCH_PYTHON to an env with matplotlib",
              file=sys.stderr)
        return

    os.makedirs(PLOTS, exist_ok=True)
    ex, me, run = d["exact"], d["measured"], d["run"]
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5))
    fig.suptitle(
        f"bench_oblique_shock — one point: M₁ = {d['mach']:g}, θ = {d['theta_deg']:g}°, "
        f"n_x = {d['nx']} ({d['n_cells']} cells), fixed {d['steps_budget']}-step budget",
        fontsize=13, y=0.98)

    # ── (a) density field with the fitted shock and the exact angle ──────────
    ax = axes[0][0]
    csv = os.path.join(RESULTS, f"field_{d['label']}.csv")
    if os.path.exists(csv):
        with open(csv) as fh:
            lines = [l for l in fh if not l.startswith("#")]
        rho = np.array([[float(v) for v in l.split(",")] for l in lines if l.strip()])
        ny_p, nx_p = rho.shape
        extent = [0.0, d["lx"], 0.0, d["ly"]]
        ax.imshow(rho, origin="lower", extent=extent, aspect="auto", cmap="magma")
        xs = np.linspace(0.0, d["lx"], 50)
        th = math.radians(d["theta_deg"])
        # measured fit, in the wall frame
        ax.plot(xs, me["shock_fit_intercept"] + me["shock_fit_slope"] * xs, "w--", lw=1.8,
                label=f"fitted shock, β = {me['beta_deg']:.3f}°")
        # exact wave, springing from the leading edge at the exact (β − θ)
        slope_exact = math.tan(math.radians(ex["beta_deg"]) - th)
        ax.plot(xs, slope_exact * xs, "c:", lw=1.8,
                label=f"exact, β = {ex['beta_deg']:.3f}° (Eq. 2.16)")
        ax.set_ylim(0.0, d["ly"])
        ax.legend(loc="upper left", fontsize=8)
    else:
        ax.text(0.5, 0.5, "no field dump\n(run with --dump-field)",
                ha="center", va="center", transform=ax.transAxes)
    ax.set_title("(a) density, with the fitted and exact wave", fontsize=10)
    ax.set_xlabel("x (m), wall frame")
    ax.set_ylabel("y (m)")

    # ── (b) residual history — published, never a stopping criterion ─────────
    ax = axes[0][1]
    hist = np.array(run_hist(d))
    if len(hist):
        ax.semilogy(hist[:, 0], hist[:, 2], "-", lw=1.0, color="#1f77b4")
        ax.axhline(run["resid_min_over_resid0"], color="crimson", ls="--", lw=1.0,
                   label=f"floor {run['resid_min_over_resid0']:.2e} "
                         f"@ step {run['resid_min_step']}")
        ax.axvline(d["steps_budget"], color="k", ls=":", lw=1.2,
                   label=f"fixed budget = {d['steps_budget']} steps")
        ax.legend(fontsize=8)
    ax.set_title("(b) density residual ‖Δρ/Δt‖₂ / first step\n"
                 "REPORTED ONLY — it does not stop the run", fontsize=10)
    ax.set_xlabel("RK3 step")
    ax.set_ylabel("resid / resid₀")
    ax.grid(alpha=0.3, which="both")

    # ── (c) beta history — the measured drift ────────────────────────────────
    ax = axes[1][0]
    bh = np.array(d.get("beta_history") or [])
    if len(bh):
        ax.plot(bh[:, 0], bh[:, 2], "o-", ms=2.5, lw=1.0, color="#2ca02c",
                label="β re-measured from the live field")
        ax.axhline(ex["beta_deg"], color="k", ls="--", lw=1.2,
                   label=f"exact β = {ex['beta_deg']:.4f}°")
        ax.axhspan(ex["beta_deg"] - BAND_BETA_DEG, ex["beta_deg"] + BAND_BETA_DEG,
                   color="k", alpha=0.08, label=f"band B1 ±{BAND_BETA_DEG}°")
        cut = 0.75 * run["steps"]
        ax.axvspan(cut, run["steps"], color="orange", alpha=0.15,
                   label=f"last quarter: drift {run['beta_drift_deg_last_quarter']:.2e}°")
        # Zoom on the band. The first sample or two are far off-scale while the
        # wave is still forming; showing them compresses the settled region to a
        # flat line and hides the thing this panel exists to show.
        lo = min(ex["beta_deg"] - 1.5 * BAND_BETA_DEG, float(bh[:, 2].min()))
        hi = max(ex["beta_deg"] + 1.5 * BAND_BETA_DEG, 0.0)
        ax.set_ylim(max(lo, ex["beta_deg"] - 1.5 * BAND_BETA_DEG),
                    ex["beta_deg"] + 1.5 * BAND_BETA_DEG)
        n_off = int((bh[:, 2] < ex["beta_deg"] - 1.5 * BAND_BETA_DEG).sum()
                    + (bh[:, 2] > ex["beta_deg"] + 1.5 * BAND_BETA_DEG).sum())
        if n_off:
            ax.text(0.98, 0.04, f"{n_off} early sample(s) off-scale below\n"
                                f"(wave still forming)",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5,
                    color="dimgray")
        ax.legend(fontsize=8, loc="lower left")
    ax.set_title("(c) measured β during the march — did it settle?", fontsize=10)
    ax.set_xlabel("RK3 step")
    ax.set_ylabel("β (deg)")
    ax.grid(alpha=0.3)

    # ── (d) extraction sensitivity: the honest error bar ────────────────────
    ax = axes[1][1]
    sens = d.get("extraction_sensitivity") or []
    if sens:
        for var, colour, marker in (("rho", "#d62728", "o"), ("p", "#9467bd", "s")):
            sub = [s for s in sens if s["var"] == var]
            if sub:
                ax.plot([s["half_win"] for s in sub], [s["beta_deg"] for s in sub],
                        marker, ms=5, alpha=0.75, color=colour, ls="none",
                        label=f"detected on {var}")
        ax.axhline(ex["beta_deg"], color="k", ls="--", lw=1.2,
                   label=f"exact β = {ex['beta_deg']:.4f}°")
        ax.axhline(me["beta_deg"], color="#2ca02c", ls="-", lw=1.2,
                   label=f"gated β = {me['beta_deg']:.4f}°")
        ax.legend(fontsize=8)
    ax.set_title(f"(d) β over every detector setting — spread "
                 f"{me['beta_deg_extraction_spread']:.3f}°\n"
                 f"(x = centroid half-window; thresholds 2–16× overlaid)", fontsize=10)
    ax.set_xlabel("centroid half-window (cells)")
    ax.set_ylabel("β (deg)")
    ax.grid(alpha=0.3)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out = os.path.join(PLOTS, "validation.png")
    fig.savefig(out, dpi=130)
    print(f"wrote {out}")


def run_hist(d: dict):
    return d.get("residual_history") or []


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", action="store_true", help="run the case before judging")
    args = ap.parse_args()
    if args.run:
        rc = run_case()
        if rc != 0:
            print(f"run_case.sh exited {rc}", file=sys.stderr)
            return rc
    d = load()
    checks, ok = judge(d)
    steady_ok, steady_msg = steadiness(d)
    write_results(d, checks, ok, steady_ok, steady_msg)
    plot(d)
    for c in checks:
        print(f"  {c['id']:3s} {c['what']:38s} {c['fmt'].format(c['value']):>14s} "
              f"{c['band']:>22s}  {'PASS' if c['ok'] else 'FAIL'}")
    print(f"\nbench_oblique_shock: {'PASS' if ok else 'FAIL'} "
          f"({sum(c['ok'] for c in checks)}/{len(checks)} bands)")
    print(f"shock steadied within the fixed budget: {'yes' if steady_ok else 'NO'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
