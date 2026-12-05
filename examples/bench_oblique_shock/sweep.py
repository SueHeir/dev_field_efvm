#!/usr/bin/env python3
"""bench_oblique_shock — judge every case against the exact relations, and draw them.

The Rust binary does all the measuring. This script only *judges* and *draws*:
it reads one JSON per case out of ``results/``, applies the pass bands below,
writes ``RESULTS.md`` and ``plots/*.png``, and exits non-zero if any band fails
on any matrix or ladder case.

    examples/bench_oblique_shock/sweep.py            # judge + plot
    examples/bench_oblique_shock/sweep.py --run      # run every case first

The bands are stated in README.md §5 and are **byte-for-byte the bands the
landed one-point gate (PR #31) fixed before its run**. They are applied
unchanged to every case here. Do not edit them to make a case pass; a FAIL
recorded truthfully is the correct outcome of a gate. This script computes no
physics of its own beyond re-deriving theta from Anderson2006 Eq. (2.16) for
band B5, which is a deliberate independent restatement of B1 -- see README §5 --
and a least-squares slope through the grid ladder, which is reported and
explicitly NOT gated (README §5, "deliberately NOT gated").

The near-detachment case is a declared probe, not a gate: its bands are
evaluated and published exactly like every other case's, but it does not enter
this script's exit code. That decision, and the reason for it, is README §5.1,
written before it ran.

**The `aspect` group is a declared diagnostic arm, not a gate** (README §5.3,
written before it was judged). It re-runs ONE cell -- M₁ = 5, θ = 20°,
n_x = 64 -- with the wall-normal cell count forced across six values, so that
dx/dy spans 0.97 to 10.0 at a fixed domain, a fixed wave and a fixed settling
time. Its coarsest rungs are *deliberately* below the β detector's resolving
power, because the question the arm asks is about the density residual and not
about β; gating a case whose mesh was chosen to starve the instrument would be
gating the knob rather than the solver. Every band is still evaluated and
published per case, B1/B5 are withheld by the §5.2 rule wherever the spread
exceeds them, and the arm is excluded only from the exit code.

**Withholding B1/B5 when the instrument cannot resolve them** (README §5.2,
declared before the M₁ = 5 re-run): B1 and B5 are both statements about β to
0.25°, read off the same gradient detector. If that detector's own spread over
its declared settings exceeds 0.25°, neither a PASS nor a FAIL on them carries
information, so this script records them as **WITHHELD** -- publishing the
measured spread and the wall-normal row count the mesh reached in place of a β
verdict -- and reports the case as WITHHELD rather than counting it as a pass.
The band is NOT widened: 0.25° stays 0.25°, and the other six bands are scored
exactly as before. A WITHHELD case is not a FAIL and does not set the exit
code; it is an explicit refusal to claim a number the instrument cannot see.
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
TABLE = os.path.join(HERE, "cases.tsv")

LANDED_LABEL = "onepoint_m3_t20_n64"
GAMMA = 1.4

# ── pass bands, unchanged from the landed gate (README.md §5) ────────────────
BAND_BETA_DEG = 0.25     # B1  |beta_meas - beta_exact|
BAND_P_REL = 0.02        # B2  |p2/p1 error|
BAND_RHO_REL = 0.02      # B3  |rho2/rho1 error|
BAND_M2_REL = 0.02       # B4  |M2 error|
BAND_THETA_DEG = 0.25    # B5  |theta(beta_meas) - theta| , search-free
BAND_FIT_R2 = 0.999      # B6  shock-line fit quality
BAND_P_SPREAD = 0.05     # B7  post-shock p relative spread
BAND_STOP_REASON = "fixed_step_budget"   # B8

# main.rs's beta fit window, mirrored so that `rows_crossed` can be derived for
# the schema/2 JSONs that predate main.rs publishing it. Must match main.rs.
FIT_LO, FIT_HI = 0.25, 0.85


def rows_crossed(d: dict) -> float:
    """Wall-normal cell rows the EXACT wave climbs across the beta fit window.

    The quantity that sets the column detector's resolution (README §6
    weakness 4). Published directly by main.rs since schema `/3`; for the one
    schema `/2` JSON still on disk (`onepoint_m3_t20_n64`, the landed PR #31
    record) it is derived here from fields that JSON already carries -- the
    exact beta, theta, Lx and dx -- and nothing else. That run had square cells,
    which is why dx suffices as dy there.
    """
    if d.get("shock_rows_crossed") is not None:
        return d["shock_rows_crossed"]
    slope = math.tan(math.radians(d["exact"]["beta_deg"] - d["theta_deg"]))
    dy = d.get("dy") or d["dx"]
    return slope * (FIT_HI - FIT_LO) * d["lx"] / dy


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


# ── the declared case table ──────────────────────────────────────────────────
def load_table() -> list[dict]:
    if not os.path.exists(TABLE):
        sys.exit(f"missing {TABLE} — run size_cases.py first")
    rows = []
    with open(TABLE) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 8 or f[0] == "group":
                continue
            rows.append(dict(group=f[0], label=f[1], mach=float(f[2]),
                             theta_deg=float(f[3]), nx=int(f[4]), steps=int(f[5]),
                             cap_secs=int(f[6]),
                             ny_override=(None if f[7] == "-" else int(f[7]))))
    return rows


def load_json(label: str) -> dict | None:
    path = os.path.join(RESULTS, f"{label}.json")
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)


PASS, FAIL, WITHHELD = "PASS", "FAIL", "WITHHELD"


def n_pass(checks: list[dict]) -> int:
    """How many bands actually passed. A withheld band is not a pass."""
    return sum(1 for c in checks if c["ok"] is True)


def n_scored(checks: list[dict]) -> int:
    return sum(1 for c in checks if c["ok"] is not None)


def beta_resolvable(d: dict) -> bool:
    """Can the β detector resolve band B1 at all on this case?

    README §5.2. The detector's spread over its own declared settings is the
    instrument's resolution; a band narrower than that cannot be tested with it.
    """
    return d["measured"]["beta_deg_extraction_spread"] <= BAND_BETA_DEG


def judge(d: dict) -> tuple[list[dict], str]:
    """The eight bands of README §5, unchanged, applied to one case.

    Returns `(checks, verdict)` with verdict in {PASS, FAIL, WITHHELD}.
    A check's `ok` is `True`, `False`, or `None` for WITHHELD (README §5.2).
    """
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
    # README §5.2: B1 and B5 are the same claim about β read off the same
    # detector, so they stand or fall together on whether that detector can
    # resolve the band. Withhold both, or neither.
    if not beta_resolvable(d):
        for c in checks:
            if c["id"] in ("B1", "B5"):
                c["ok"] = None
                c["withheld"] = True
    if any(c["ok"] is False for c in checks):
        return checks, FAIL
    if any(c["ok"] is None for c in checks):
        return checks, WITHHELD
    return checks, PASS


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
            f"{run['resid_min_step']}.")
    return False, (
        f"**No — this is the finding, and it is the deliverable.** Over the last quarter of "
        f"the {n}-step budget the measured β was still moving by {drift:.2e}°, which exceeds "
        f"the {spread:.3f}° spread of the extraction, so the drift is real and not detector "
        f"noise. **Not converged in {n} steps.** The density residual floored at "
        f"{resid_min:.3e} of its first-step value at step {run['resid_min_step']}. The "
        f"residual history and the β history are published in the JSON and drawn in the "
        f"plots; any β error quoted for this case is therefore an error on an unsettled wave "
        f"and must not be cited as a converged result.")


def observed_order(nxs: list[int], errs: list[float]) -> float | None:
    """Least-squares slope of log|err| vs log(n_x): err ~ n_x^(-p), return p.

    Reported, never gated (README §5). Returns None if any error is zero or
    non-finite, because log of that is not a number and a fabricated one here
    would be worse than an absent one.
    """
    pts = [(math.log(n), math.log(e)) for n, e in zip(nxs, errs)
           if e > 0.0 and math.isfinite(e)]
    if len(pts) < 2:
        return None
    n = len(pts)
    sx = sum(x for x, _ in pts)
    sy = sum(y for _, y in pts)
    sxx = sum(x * x for x, _ in pts)
    sxy = sum(x * y for x, y in pts)
    den = n * sxx - sx * sx
    if den == 0.0:
        return None
    return -(n * sxy - sx * sy) / den


def resid_tail_fit(d: dict) -> dict:
    """Split the last quarter of the residual history into a TREND and a SCATTER.

    main.rs publishes the tail's min, max and geometric mean, which says how
    *wide* the tail is but not *why*: a run still falling by three decades and a
    run sitting on a wide limit cycle both have a large peak-to-peak. They are
    different claims, and README 6 weakness 3's claim is specifically the second
    one, so the two are separated here by a least-squares fit of log10(resid)
    against step over the last quarter of the realised budget:

      * `trend_dex_per_kstep` -- the fitted slope, in decades per 1000 RK3
        steps. Strongly negative = still converging. ~0 = parked.
      * `scatter_dex` -- the RMS deviation from that fit, in decades. ~0 = a
        smooth curve. O(0.1) or more with a flat trend = an oscillation, which
        is what "limit cycle" means operationally.

    Computed from `residual_history` (sampled every 25 steps by main.rs), so it
    needs no re-run and applies to every JSON on disk, including schema /2.
    """
    h = d.get("residual_history") or []
    n_tot = d["run"]["steps"]
    pts = [(st, math.log10(r)) for (st, _t, r) in h
           if st >= 0.75 * n_tot and r > 0.0 and math.isfinite(r)]
    out = dict(trend_dex_per_kstep=None, scatter_dex=None, samples=len(pts))
    if len(pts) < 4:
        return out
    n = len(pts)
    sx = sum(x for x, _ in pts)
    sy = sum(y for _, y in pts)
    sxx = sum(x * x for x, _ in pts)
    sxy = sum(x * y for x, y in pts)
    den = n * sxx - sx * sx
    if den == 0.0:
        return out
    b = (n * sxy - sx * sy) / den
    a = (sy - b * sx) / n
    resid = [y - (a + b * x) for x, y in pts]
    out["trend_dex_per_kstep"] = b * 1000.0
    out["scatter_dex"] = math.sqrt(sum(e * e for e in resid) / n)
    return out


def limit_cycle_verdict(d: dict) -> tuple[str, dict]:
    """One word for the residual tail, from `resid_tail_fit`.

    The two cuts (0.05 decades of scatter, -0.05 decades per 1000 steps of
    trend) are DECLARED REPORTING THRESHOLDS, not bands: nothing passes or fails
    on them and they set no exit code. They exist so the table says the same
    thing twice in a row rather than leaving a reader to eyeball the numbers.
    """
    f = resid_tail_fit(d)
    t, sc = f["trend_dex_per_kstep"], f["scatter_dex"]
    if t is None:
        return "unknown", f
    if t <= -0.05:
        return "still falling", f
    if sc is not None and sc >= 0.05:
        return "**limit cycle**", f
    return "flat floor", f


def credibility(d: dict) -> list[str]:
    """Reasons a PASS on this case is weaker than it looks.

    Not a band and not a verdict -- a band already said PASS or FAIL. This is
    the thing a reader has to know *in addition* to the verdict, computed from
    the JSON rather than asserted, so that a 10/10 table cannot be read as ten
    equally strong results.
    """
    notes = []
    me, er, run = d["measured"], d["error"], d["run"]
    spread = me["beta_deg_extraction_spread"]
    dbeta = abs(er["beta_deg"])
    rows = rows_crossed(d)
    over = d.get("ny_override") or None
    if spread > BAND_BETA_DEG:
        notes.append(
            f"**B1 and B5 are WITHHELD here, not scored** (README §5.2): the β "
            f"extraction spans {spread:.3f}° over its own settings, which is "
            f"{spread / BAND_BETA_DEG:.1f}× the {BAND_BETA_DEG}° band, so the detector "
            f"cannot resolve the band and neither a PASS nor a FAIL on it would carry "
            f"information. What is recorded instead of a β verdict is the spread and the "
            f"mesh: {rows:.1f} wall-normal rows crossed, "
            f"ny = {d['ny']}, dx/dy = {d.get('cell_aspect_dx_over_dy', float('nan')):.3f}. "
            f"**No β is quoted for this case.**")
    elif dbeta < spread:
        notes.append(
            f"|Δβ| = {dbeta:.4f}° is below this case's own detector spread "
            f"{spread:.3f}°, so the β agreement is unresolved: it is as good as the "
            f"instrument can see, and no better claim is supported.")
    head = dbeta / BAND_BETA_DEG
    if head > 0.8 and spread <= BAND_BETA_DEG:
        notes.append(
            f"**B1 passed with only {(1 - head):.0%} margin** "
            f"(|Δβ| = {dbeta:.4f}° against a {BAND_BETA_DEG}° band). A near-miss is "
            f"reported as a near-miss; the band is not moving either way.")
    for key, name, band in (("p2_over_p1_rel", "B2 (p₂/p₁)", BAND_P_REL),
                            ("rho2_over_rho1_rel", "B3 (ρ₂/ρ₁)", BAND_RHO_REL),
                            ("m2_rel", "B4 (M₂)", BAND_M2_REL)):
        h = abs(er[key]) / band
        if h > 0.8:
            notes.append(f"**{name} passed with only {(1 - h):.0%} margin.**")
    if run["resid_min_step"] >= run["steps"]:
        floor = run["resid_min_over_resid0"]
        if floor < 1e-8:
            notes.append(
                f"the density residual reached its **minimum on the very last step** "
                f"({run['resid_min_step']} of {run['steps']}) — but at "
                f"{floor:.2e} of its first-step value, i.e. it was still falling because "
                f"it had driven the field to machine level rather than onto the limit "
                f"cycle the other cases sit on. This is the *strongest*-converged case in "
                f"the table, not a truncated one; it is flagged only because the same "
                f"test flags a truncated run.")
        else:
            notes.append(
                f"the density residual reached its **minimum on the very last step** "
                f"({run['resid_min_step']} of {run['steps']}) at {floor:.2e} of its "
                f"first-step value, i.e. it was still falling when the fixed budget ran "
                f"out. This case was not on the limit cycle the other cases settle onto — "
                f"it had not finished, and a longer budget would have moved it. The budget "
                f"was **not** extended: every case gets the same settling time by "
                f"construction (README §1.1), and lengthening one case because its "
                f"residual was still moving would make the table's budget a per-case "
                f"choice. The reported state is the state at the declared budget.")
    bh = d.get("beta_history") or []
    if len(bh) >= 8:
        cut = 0.75 * run["steps"]
        tail = [b for (st, _t, b) in bh if st >= cut]
        if len(tail) >= 3:
            dif = [b - a for a, b in zip(tail, tail[1:])]
            mono = all(x > 0 for x in dif) or all(x < 0 for x in dif)
            frac = (dbeta and spread) and (max(tail) - min(tail)) / spread
            if mono and frac > 0.1:
                direction = "rising" if dif[0] > 0 else "falling"
                gap = d["exact"]["beta_deg"] - tail[-1]
                notes.append(
                    f"**β was still {direction} monotonically when the budget ran out** — "
                    f"every one of the {len(tail)} samples in the last quarter moved the "
                    f"same way, closing to within {abs(gap):.4f}° of exact at the final "
                    f"sample. The steadiness test in §4 calls this settled only because "
                    f"the drift ({max(tail) - min(tail):.2e}°) is {1/frac:.1f}× smaller "
                    f"than this case's detector spread ({spread:.3f}°) — it is *not* "
                    f"settled in the sense the other cases are, where the drift is "
                    f"several orders below the spread and not monotone. A longer budget "
                    f"would move β further; it was not given one.")
        first = bh[0][0] if bh else 0
        inband = [st for (st, _t, b) in bh
                  if abs(b - d["exact"]["beta_deg"]) <= BAND_BETA_DEG]
        if inband and inband[0] > 0.3 * run["steps"]:
            notes.append(
                f"the wave took **{inband[0]} of {run['steps']} steps "
                f"({inband[0] / run['steps']:.0%} of the budget)** before the measured β "
                f"first came inside band B1 at all. The same 20.5918 flow-throughs that "
                f"leave the gated point settled four orders below its detector spread buy "
                f"much less margin here.")
    if over is not None:
        notes.append(
            f"`n_y` was **forced to {over} by `--ny`**, not chosen by the mesh rule: this "
            f"case is a rung of the declared cell-aspect-ratio arm (README §5.3), run at "
            f"dx/dy = {d.get('cell_aspect_dx_over_dy', float('nan')):.3f} and "
            f"{rows:.1f} rows crossed to measure the **residual**, not β. It is reported "
            f"and not gated, and at the coarse end the mesh is deliberately below what the "
            f"β detector can resolve.")
    elif rows < 12.5:
        notes.append(
            f"the exact wave climbs only **{rows:.1f} wall-normal cell rows** across the β "
            f"fit window, which is the starved-detector condition of README §6 weakness 4. "
            f"The mesh rule declares ≥ 32 rows, so a case here means the rule was not "
            f"applied — check `ny_override` in the JSON.")
    return notes


def run_host(d: dict) -> str:
    return f"{d.get('host', 'unknown')} ({d.get('arch', '?')})"


# ── RESULTS.md ───────────────────────────────────────────────────────────────
def esc(t: str) -> str:
    """|...| absolute-value bars would split a markdown table cell."""
    return t.replace("|", "\\|")


def band_cell(c: dict) -> str:
    return "✅" if c["ok"] is True else ("❌" if c["ok"] is False else "⊘")


def verdict_cell(checks: list[dict], verdict: str) -> str:
    """`PASS 8/8`, `FAIL 7/8`, or `WITHHELD 6/6 scored, 2 withheld`."""
    if verdict == WITHHELD:
        return (f"**WITHHELD** {n_pass(checks)}/{n_scored(checks)} scored, "
                f"{len(checks) - n_scored(checks)} withheld")
    return f"**{verdict}** {n_pass(checks)}/{len(checks)}"


def band_grid(L: list[str], entries: list[tuple[str, list[dict], str]]) -> None:
    ids = [c["id"] for c in entries[0][1]]
    L.append("| case | " + " | ".join(ids) + " | verdict |")
    L.append("|---" * (len(ids) + 2) + "|")
    for label, checks, verdict in entries:
        L.append(f"| `{label}` | " + " | ".join(band_cell(c) for c in checks) +
                 f" | {verdict_cell(checks, verdict)} |")
    L.append("")
    L.append("`✅` passed · `❌` failed · `⊘` **WITHHELD** — the band was evaluated but the "
             "instrument cannot resolve it, so no verdict is claimed (README §5.2).\n")


def case_row(d: dict, checks: list[dict], verdict: str) -> str:
    """One matrix row. A case whose β verdict is withheld does not quote a β."""
    me, ex, er, run = d["measured"], d["exact"], d["error"], d["run"]
    withheld_beta = any(c["id"] == "B1" and c["ok"] is None for c in checks)
    if withheld_beta:
        bmeas, berr = "⊘ withheld", "⊘ withheld"
    else:
        bmeas, berr = f"{me['beta_deg']:.4f}", f"{er['beta_deg']:+.4f}"
    return (f"| {d['mach']:g} | {d['theta_deg']:g}° | {d['theta_over_theta_max']:.3f} "
            f"| {d['ny']} | {rows_crossed(d):.1f} "
            f"| {ex['beta_deg']:.4f} | {bmeas} | {berr} "
            f"| {me['beta_deg_extraction_spread']:.3f} "
            f"| {er['p2_over_p1_rel']:+.3%} | {er['rho2_over_rho1_rel']:+.3%} "
            f"| {er['m2_rel']:+.3%} | {me['shock_fit_r2']:.6f} "
            f"| {run['stop_reason']} | {verdict_cell(checks, verdict)} |")


def write_results(found: dict, table: list[dict], landed: dict | None) -> tuple[bool, list[str]]:
    """Returns (gate_ok, lines). gate_ok covers matrix + ladder only (README §5.1)."""
    judged = {lab: judge(d) for lab, d in found.items()}
    groups = {g: [r for r in table if r["group"] == g]
              for g in ("matrix", "ladder", "detach", "aspect")}
    missing = [r["label"] for r in table if r["label"] not in found]
    gated = [r["label"] for r in table
             if r["group"] in ("matrix", "ladder") and r["label"] in found]
    gate_missing = [r["label"] for r in table
                    if r["group"] in ("matrix", "ladder") and r["label"] not in found]
    # The exit code stays a FAIL detector: a WITHHELD case is not a failure, it is
    # a refusal to claim. It is counted and named separately, immediately below.
    gate_ok = all(judged[lab][1] != FAIL for lab in gated) and not gate_missing
    withheld = [lab for lab in gated if judged[lab][1] == WITHHELD]

    hosts = sorted({run_host(d) for d in found.values()})
    L = []
    L.append("# bench_oblique_shock — results\n")
    npass_gate = sum(1 for lab in gated if judged[lab][1] == PASS)
    L.append(f"**GATE: {'PASS' if gate_ok else 'FAIL'}** — {npass_gate}/{len(gated)} gated "
             f"cases met all 8 bands ({len(groups['matrix'])}-case Mach–θ matrix + "
             f"{len(groups['ladder'])}-level grid ladder).")
    if withheld:
        L.append(f"\n**{len(withheld)} of those {len(gated)} gated cases are WITHHELD, not "
                 f"passed**: {', '.join('`' + w + '`' for w in withheld)}. On each of them "
                 f"the β detector's own spread exceeds band B1, so B1 and B5 are recorded as "
                 f"WITHHELD and **no β is quoted** — see [README §5.2](README.md), declared "
                 f"before these cases ran. The gate's claim is therefore about "
                 f"{len(gated) - len(withheld)} cases, not {len(gated)}. A WITHHELD case is "
                 f"not a FAIL and does not set the exit code; it is also not a pass.")
    det = [r["label"] for r in groups["detach"] if r["label"] in found]
    if det:
        dchecks, dver = judged[det[0]]
        L.append(f"**NEAR-DETACHMENT PROBE: {dver}** "
                 f"({n_pass(dchecks)}/{n_scored(dchecks)} scored bands) — reported as its "
                 f"own entry below, and by the declaration "
                 f"in [README §5.1](README.md) made before it ran, **not part of the gate**. "
                 f"It is not excluded from this report, only from the exit code.")
    else:
        L.append("**NEAR-DETACHMENT PROBE: NOT RUN** — WITHHELD, see below.")
    tight = [r["label"] for r in table if r["label"] in found
             and r["group"] in ("matrix", "ladder")
             and judged[r["label"]][1] != WITHHELD
             and abs(found[r["label"]]["error"]["beta_deg"]) > 0.8 * BAND_BETA_DEG]
    if tight:
        L.append(f"\n**But read §1.1 before citing that PASS:** {len(tight)} gated case(s) "
                 f"({', '.join('`' + n + '`' for n in tight)}) cleared B1 by less "
                 f"than 20 % of the band"
                 ". No band was changed in response; the caveats are published instead.")
    if gate_missing:
        L.append(f"\n**WITHHELD: {len(gate_missing)} gated case(s) have no JSON** — "
                 f"{', '.join('`' + m + '`' for m in gate_missing)}. The gate FAILS on an "
                 f"absence, not on a result; a missing case is never a pass.")
    L.append("")
    L.append("Generated by `sweep.py` from `results/*.json`, one JSON per case. Bands are in "
             "[README.md](README.md) §5 and are **unchanged** from the landed one-point gate "
             "(PR #31) — not one of them was re-sized for this attempt.\n")
    L.append(f"Host(s): {', '.join(hosts)}. Scheme: "
             f"{next(iter(found.values()))['scheme']}.\n")
    L.append("Every case was given the same **20.5918 streamwise flow-throughs** of settling "
             "time that the landed run recorded, converted to its own step count by the "
             "solver's own CFL rule in `size_cases.py` — see README §1.1. Nothing in the "
             "table below chose its own budget.\n")

    # ── the matrix ───────────────────────────────────────────────────────────
    hdr = ("| M₁ | θ | θ/θ_max | n_y | rows crossed | β exact | β meas | Δβ | "
           "detector spread | Δp₂/p₁ | Δρ₂/ρ₁ | ΔM₂ | fit R² | stop | verdict |")
    rule = "|---" * 15 + "|"
    L.append(f"## 1. The Mach–θ matrix — {len(groups['matrix'])} cases at n_x = 64\n")
    L.append("M₁ ∈ {2, 3, 5} × θ ∈ {10, 20}°, one resolution, all eight bands.\n")
    L.append(hdr)
    L.append(rule)
    for r in groups["matrix"]:
        d = found.get(r["label"])
        if d is None:
            L.append(f"| {r['mach']:g} | {r['theta_deg']:g}° | — | — | — | — | — | — | — "
                     f"| — | — | — | — | NOT RUN | **WITHHELD** |")
            continue
        L.append(case_row(d, *judged[r["label"]]))
    L.append("")
    L.append("`rows crossed` is how many wall-normal cell rows the **exact** wave climbs "
             "across the β fit window — the quantity that decides whether the column "
             "detector has anything to fit. It is the instrument's resolution, written down "
             "beside the number it limits (README §5.2, §6 weakness 4).\n")
    L.append("Every case in this table is sized by the **one** mesh rule main.rs has: "
             "`ly = 1.30·Lx·tan(β−θ)`, `n_y` from the declared ≥ 32 rows crossed, "
             "`dy = ly/n_y ≤ dx`. There is no second rule to pin, no `--mesh-sizing` flag and "
             "no per-case sizing column — the clamped `dy = dx` rule that produced the "
             "pre-2026-12-05 records is gone from the tree (README §6 weakness 4). Because "
             "`ly` tracks the wave, the resulting cell aspect ratio does not: "
             + ", ".join(
                 f"`{r['label']}` dx/dy = "
                 f"{found[r['label']].get('cell_aspect_dx_over_dy', float('nan')):.3f}"
                 for r in groups["matrix"] if r["label"] in found)
             + ".\n")
    L.append("Band-by-band, same eight bands, same numbers:\n")
    band_grid(L, [(r["label"], *judged[r["label"]]) for r in groups["matrix"]
                  if r["label"] in found])

    # ── what the PASSes are and are not worth ───────────────────────────────
    audit = [(r["label"], credibility(found[r["label"]]))
             for r in table
             if r["label"] in found and r["group"] in ("matrix", "ladder")]
    audit = [(lab, ns) for lab, ns in audit if ns]
    L.append("### 1.1 What each PASS is worth — read this with the table above\n")
    if not audit:
        L.append("Nothing to flag: every case cleared every band with margin, with |Δβ| "
                 "above its own detector spread and the residual off its last step.\n")
    else:
        L.append("A row of ✅ is not a claim of equal strength across cases. These are the "
                 "caveats that survive a PASS, computed from the JSONs by "
                 "`sweep.py:credibility()` rather than chosen by hand. **No band was "
                 "changed in response to any of them.**\n")
        for lab, ns in audit:
            L.append(f"* **`{lab}`** —")
            for n in ns:
                L.append(f"  * {n}")
        L.append("")

    # ── the ladder ───────────────────────────────────────────────────────────
    lad = [r for r in groups["ladder"] if r["label"] in found]
    L.append(f"## 2. The grid ladder — {len(lad)} levels at M₁ = 3, θ = 20° only\n")
    L.append("The already-gated point, refined. No other cell of the matrix is refined, so "
             "see README §6 weakness 1 for exactly what this does and does not support.\n")
    L.append("| n_x | cells | steps | wall (s) | Δβ (deg) | detector spread (deg) | "
             "Δβ above floor? | Δp₂/p₁ | Δρ₂/ρ₁ | ΔM₂ | resid floor | β drift (last ¼) | stop |")
    L.append("|---" * 13 + "|")
    nxs, e_beta, e_p, e_rho, e_m2 = [], [], [], [], []
    above, sp_list = [], []
    for r in lad:
        d = found[r["label"]]
        me, er, run = d["measured"], d["error"], d["run"]
        spread = me["beta_deg_extraction_spread"]
        ab = abs(er["beta_deg"]) > spread
        above.append(ab)
        sp_list.append(spread)
        nxs.append(d["nx"])
        e_beta.append(abs(er["beta_deg"]))
        e_p.append(abs(er["p2_over_p1_rel"]))
        e_rho.append(abs(er["rho2_over_rho1_rel"]))
        e_m2.append(abs(er["m2_rel"]))
        L.append(f"| {d['nx']} | {d['n_cells']} | {run['steps']} | {run['wall_secs']:.1f} "
                 f"| {er['beta_deg']:+.4f} | {spread:.3f} | {'yes' if ab else '**no — on the floor**'} "
                 f"| {er['p2_over_p1_rel']:+.3%} | {er['rho2_over_rho1_rel']:+.3%} "
                 f"| {er['m2_rel']:+.3%} | {run['resid_min_over_resid0']:.2e} "
                 f"| {run['beta_drift_deg_last_quarter']:.2e} | {run['stop_reason']} |")
    L.append("")
    if len(lad) >= 2:
        # The shape of this sequence is READ OFF the levels, never assumed. An
        # earlier revision printed "gets worse with refinement ... a factor of
        # N" from the two end levels alone, which reads as a monotone trend; on
        # the one mesh rule the sequence is not monotone and that reading is
        # withdrawn (README §6 weakness 3). The text below therefore states the
        # whole sequence and says which shape it actually has.
        floors = [found[r["label"]]["run"]["resid_min_over_resid0"] for r in lad]
        f0, f1 = floors[0], floors[-1]
        lo, hi = min(floors), max(floors)
        up = all(b > a for a, b in zip(floors, floors[1:]))
        down = all(b < a for a, b in zip(floors, floors[1:]))
        seq = ", ".join(f"{f:.2e}" for f in floors)
        lvls = ", ".join(f"n_x = {n}" for n in nxs)
        if down:
            L.append(f"The residual floor **falls monotonically with refinement**: "
                     f"{seq} over {lvls}, a factor of {f0 / f1:.1f} end to end.\n")
        else:
            if up:
                shape = (f"**rises monotonically with refinement**: {seq} over {lvls}, "
                         f"a factor of {f1 / f0:.1f} end to end")
            else:
                worst = nxs[floors.index(hi)]
                shape = (f"**is not monotone in n_x**: {seq} over {lvls} — a "
                         f"{hi / lo:.1f}× span whose worst level is n_x = {worst}, "
                         f"not the finest")
            L.append(
                f"**The residual floor does not improve with refinement.** Measured, it "
                f"{shape}. The leading-edge corner singularity is the measured reason "
                f"(README §6 weakness 3): the corner carries no length scale, so "
                f"refining puts the same unresolved feature into smaller cells and what "
                f"it drives does not shrink with dx the way a discretisation error would. "
                f"What these levels do **not** support is a rate — the clean "
                f"\"monotonically worse by 13.5×\" of the superseded square-cell mesh "
                f"is withdrawn, and only the span is quoted. The stopping-rule "
                f"consequence survives either shape: a residual target one level reaches "
                f"another does not, which is why this gate stops on a fixed step "
                f"budget.\n")
    L.append("Band-by-band:\n")
    band_grid(L, [(r["label"], *judged[r["label"]]) for r in lad])

    if len(lad) >= 2:
        L.append("### 2.1 Observed order of accuracy — reported, NOT gated\n")
        L.append("Least-squares slope of log|error| against log n_x over the "
                 f"{len(lad)} levels, i.e. error ∝ n_x^(−p):\n")
        L.append("| quantity | observed p | over levels |\n|---|---|---|")
        for name, errs in (("|Δβ|", e_beta), ("|Δp₂/p₁|", e_p),
                           ("|Δρ₂/ρ₁|", e_rho), ("|ΔM₂|", e_m2)):
            pp = observed_order(nxs, errs)
            L.append(f"| {esc(name)} | {'—' if pp is None else f'{pp:.2f}'} | "
                     f"{', '.join(str(n) for n in nxs)} |")
        n_above = sum(above)
        p_beta = observed_order(nxs, e_beta)
        p_spread = observed_order(nxs, sp_list)
        L.append(f"| the detector spread itself (not an error) | "
                 f"{'—' if p_spread is None else f'{p_spread:.2f}'} | "
                 f"{', '.join(str(n) for n in nxs)} |")
        L.append("")
        L.append(f"**Read this before quoting any of those numbers.** {n_above} of "
                 f"{len(lad)} levels have |Δβ| above that level's own detector spread.\n")
        if n_above == len(lad):
            L.append(
                f"**Plainly: the ladder measures a real order of accuracy in β, and it is "
                f"p = {'—' if p_beta is None else f'{p_beta:.2f}'}.** Every level's |Δβ| "
                f"stands above the detector spread measured at that same level, which is the "
                f"condition README §6 weakness 2 names, so the slope is a slope of the "
                f"solver's error and not of the instrument's floor.\n")
        else:
            L.append(
                f"**Plainly: the ladder still cannot measure an order of accuracy in β.** "
                f"{len(lad) - n_above} of {len(lad)} levels have |Δβ| *below* the detector "
                f"spread at that level, so at those levels the quantity being fitted is the "
                f"instrument's floor rather than the solver's error. That is the condition "
                f"README §6 weakness 2 says disqualifies the slope, and it is recorded here "
                f"as a negative result rather than quoted as a convergence rate. The mesh fix "
                f"raised the rows crossed to ≥ 32 at every level and cut the spread, but it "
                f"cut |Δβ| by at least as much, so the ratio did not cross.\n")
        if n_above < len(lad):
            below = [f"n_x = {n} ({e:.4f}° against {sp:.4f}°)"
                     for n, e, sp, ab in zip(nxs, e_beta, sp_list, above) if not ab]
            L.append(
                f"So the β row is **not a measurement of the scheme's order**. The levels "
                f"where |Δβ| sits at or below the β extraction's own spread are "
                f"{', '.join(below)}, so the apparent p = "
                f"{'—' if p_beta is None else f'{p_beta:.2f}'} is a slope fitted through "
                f"numbers at least some of which are smaller than the instrument's own "
                f"resolution. The detector spread is itself falling at p = "
                f"{'—' if p_spread is None else f'{p_spread:.2f}'} over the same levels, "
                f"which is the direct evidence for that reading: Δβ is tracking the "
                f"shrinking noise floor, not a converging discretisation error.\n")
            ps = {"p₂/p₁": observed_order(nxs, e_p),
                  "ρ₂/ρ₁": observed_order(nxs, e_rho),
                  "M₂": observed_order(nxs, e_m2)}
            good = {k: v for k, v in ps.items() if v is not None and 0.8 <= v <= 2.4}
            bad = {k: v for k, v in ps.items() if k not in good}
            L.append(
                f"**The post-shock jump rows are the only ones that could be a convergence "
                f"result at all.** p₂/p₁, ρ₂/ρ₁ and M₂ are area averages over a box, not "
                f"gradient detections, so they carry no detector-window sensitivity. "
                + (f"{len(good)} of 3 land where a captured-shock-dominated error on a "
                   f"formally 2nd-order scheme (MUSCL + TVD-RK3, 1st order at the "
                   f"discontinuity) should: "
                   + ", ".join(f"{k} at p = {v:.2f}" for k, v in good.items()) + ". "
                   if good else "None of the three lands where a captured-shock-dominated "
                   "error on a formally 2nd-order scheme should. ")
                + (f"**{', '.join(f'{k} does not: p = ' + (chr(8212) if v is None else f'{v:.2f}') for k, v in bad.items())}** "
                   f"— a non-positive or implausibly large exponent means that quantity's "
                   f"error is not converging monotonically over these four levels, and the "
                   f"per-level values in the table above are the thing to read rather than "
                   f"the slope. It is published as measured; no level was dropped to "
                   f"straighten the fit. " if bad else "")
                + f"All of it is **reported, not gated**, for the reason in README §5.\n")
        else:
            L.append("All levels are solver-dominated on that test, which is the condition "
                     "an order-of-accuracy statement needs — but it is still reported and "
                     "not gated, for the reason in README §5. The scheme is formally "
                     "2nd-order in smooth regions and 1st-order at a captured "
                     "discontinuity, so an observed p between those is what a "
                     "shock-dominated error should give.\n")

    # ── the probe ────────────────────────────────────────────────────────────
    L.append("## 3. The near-detachment probe — its own entry\n")
    if not det:
        L.append("**WITHHELD — not run.** No JSON on disk, so there is nothing to report. "
                 "This is an absence, not a result.\n")
    else:
        d = found[det[0]]
        dchecks, dver = judged[det[0]]
        me, ex, er, run = d["measured"], d["exact"], d["error"], d["run"]
        sok, smsg = steadiness(d)
        L.append(f"One point, declared in advance: M₁ = {d['mach']:g}, "
                 f"θ = {d['theta_deg']:g}°, **θ/θ_max = {d['theta_over_theta_max']:.3f}** "
                 f"(θ_max = {d['theta_max_deg']:.3f}°), n_x = {d['nx']} "
                 f"({d['n_cells']} cells), fixed {d['steps_budget']} RK3 steps, "
                 f"cap {d.get('max_secs', 0):.0f} s.\n")
        L.append(f"**Verdict: {dver}, "
                 f"{n_pass(dchecks)}/{n_scored(dchecks)} scored bands.** Published here with the same "
                 f"bands and the same arithmetic as every gated case; excluded only from the "
                 f"exit code, by README §5.1.\n")
        L.append("| quantity | measured | exact (Anderson2006) | error |\n|---|---|---|---|")
        L.append(f"| β (deg) | {me['beta_deg']:.4f} | {ex['beta_deg']:.4f} (Eq. 2.16) "
                 f"| {er['beta_deg']:+.4f}° |")
        L.append(f"| p₂/p₁ | {me['p2_over_p1']:.5f} | {ex['p2_over_p1']:.5f} (Eq. 2.1) "
                 f"| {er['p2_over_p1_rel']:+.3%} |")
        L.append(f"| ρ₂/ρ₁ | {me['rho2_over_rho1']:.5f} | {ex['rho2_over_rho1']:.5f} "
                 f"(Eq. 2.3) | {er['rho2_over_rho1_rel']:+.3%} |")
        L.append(f"| M₂ | {me['m2']:.5f} | {ex['m2']:.5f} (Eqs. 2.6/2.8) "
                 f"| {er['m2_rel']:+.3%} |")
        L.append("")
        L.append("| # | check | value | band | verdict |\n|---|---|---|---|---|")
        for c in dchecks:
            v = ("**PASS**" if c["ok"] is True
                 else "**FAIL**" if c["ok"] is False else "**WITHHELD**")
            L.append(f"| {c['id']} | {esc(c['what'])} | {c['fmt'].format(c['value'])} "
                     f"| {c['band']} | {v} |")
        L.append("")
        L.append("**Did the fixed budget steady the shock here?** " + smsg + "\n")
        L.append(f"The residual history ({len(d.get('residual_history') or [])} samples) and "
                 f"the β history ({run.get('beta_samples', 0)} samples) are published in "
                 f"`results/{d['label']}.json` and drawn in "
                 f"[`plots/detachment.png`](plots/detachment.png). The β extraction spread "
                 f"here is {me['beta_deg_extraction_spread']:.3f}°, against "
                 f"{abs(er['beta_deg']):.4f}° of |Δβ|.\n")
        pnotes = credibility(d)
        if pnotes:
            L.append("**What this probe's verdict is worth** (same audit as §1.1):\n")
            for n in pnotes:
                L.append(f"* {n}")
            L.append("")
        L.append("No band was widened, and none will be. If this entry says FAIL, the honest "
                 "reading is that the gate's instrument — bands sized at θ/θ_max = 0.587 on "
                 "1728 cells — does not transfer to θ/θ_max = "
                 f"{d['theta_over_theta_max']:.2f}, and what to do about it is a follow-up "
                 "goal, not an edit to this file. It says PASS here; §5.1 of the README "
                 "declared it a probe before it ran, and a probe that passes stays a probe "
                 "— promoting it to a gate after seeing the result would be choosing the "
                 "scope from the answer.\n")

    # ── steadiness across the whole table ────────────────────────────────────
    L.append("## 4. Did the fixed budget steady the shock, case by case?\n")
    L.append("Reported, never gated (README §5). `drift` is the full range of β over the "
             "last quarter of the run; `spread` is that case's own detector spread.\n")
    L.append("| case | dx/dy | n_y | rows crossed | β drift last ¼ (deg) "
             "| detector spread (deg) | resid floor | at step | tail p-p / geomean "
             "| steadied? |")
    L.append("|---" * 10 + "|")
    for r in table:
        d = found.get(r["label"])
        if d is None:
            L.append(f"| `{r['label']}` | — | — | — | — | — | — | — | — "
                     f"| NOT RUN |")
            continue
        run = d["run"]
        sok, _ = steadiness(d)
        amp = run.get("resid_tail_peak_to_peak_over_geomean")
        amp_s = "—" if amp is None else f"{amp:.3f}"
        L.append(f"| `{r['label']}` | {d.get('cell_aspect_dx_over_dy', float('nan')):.3f} "
                 f"| {d['ny']} | {rows_crossed(d):.1f} "
                 f"| {run['beta_drift_deg_last_quarter']:.2e} "
                 f"| {d['measured']['beta_deg_extraction_spread']:.3f} "
                 f"| {run['resid_min_over_resid0']:.2e} | {run['resid_min_step']} "
                 f"| {amp_s} "
                 f"| {'yes' if sok else '**NO**'} |")
    L.append("")
    L.append("The `detector spread` column is monotone in `rows crossed`, which is the whole "
             "content of README §6 weakness 4: the β instrument's resolution is set by how "
             "many wall-normal cell rows the wave climbs across the fit window, and nothing "
             "else in this table correlates with it as cleanly.\n")

    # ── the landed point, for continuity ────────────────────────────────────
    if landed is not None:
        lchecks, lver = judge(landed)
        same = found.get("ladder_m3_t20_n064") or found.get("matrix_m3_t20_n64")
        L.append("## 5. Continuity with the landed one-point gate (PR #31)\n")
        L.append(f"`{LANDED_LABEL}` is still on disk and still judged, unchanged: "
                 f"**{lver}, {n_pass(lchecks)}/{n_scored(lchecks)} bands**, "
                 f"Δβ = {landed['error']['beta_deg']:+.4f}° on "
                 f"{landed['ny']} square cells ({rows_crossed(landed):.1f} rows crossed, "
                 f"detector spread "
                 f"{landed['measured']['beta_deg_extraction_spread']:.3f}°).\n")
        L.append("**It is a pre-fix record and nothing in this tree reproduces it.** It was "
                 "produced by the clamped `dy = dx` mesh rule, which this attempt retired; "
                 "`size_cases.py` still reads two rule-independent numbers out of it (the "
                 "20.5918 flow-throughs of settling time and the s/cell-step cost model) and "
                 "skips it by label in its mesh self-check, saying so. It is kept because "
                 "deleting the gate's own history to make a self-check pass would be the "
                 "wrong trade.\n")
        if same is not None:
            db = same["measured"]["beta_deg"] - landed["measured"]["beta_deg"]
            L.append(f"The same physical point (M₁ = 3, θ = 20°, n_x = 64) is now "
                     f"`{same['label']}`, on {same['ny']} rows at dx/dy = "
                     f"{same.get('cell_aspect_dx_over_dy', float('nan')):.3f} and "
                     f"{rows_crossed(same):.1f} rows crossed. Measured β differs from the "
                     f"landed value by **{db:+.4f}°**. That difference is no longer a "
                     f"determinism check — it cannot be, because the mesh changed — it is "
                     f"the **measured effect of the mesh fix at this cell**: the detector "
                     f"spread went "
                     f"{landed['measured']['beta_deg_extraction_spread']:.3f}° → "
                     f"{same['measured']['beta_deg_extraction_spread']:.3f}° and |Δβ| "
                     f"{abs(landed['error']['beta_deg']):.4f}° → "
                     f"{abs(same['error']['beta_deg']):.4f}° over the same "
                     f"20.5918 flow-throughs.\n")

    # ── the cell-aspect-ratio arm ───────────────────────────────────────────
    asp = sorted((found[r["label"]] for r in groups["aspect"] if r["label"] in found),
                 key=lambda d: d["cell_aspect_dx_over_dy"])
    L.append("## 6. The cell-aspect-ratio arm — reported, NOT gated\n")
    if not asp:
        L.append("**WITHHELD — not run.** No JSON on disk. This is an absence, not a "
                 "result.\n")
    else:
        d0 = asp[0]
        L.append(f"One flow condition — M₁ = {d0['mach']:g}, θ = {d0['theta_deg']:g}°, "
                 f"n_x = {d0['nx']} — with `n_y` forced across {len(asp)} values by `--ny`, "
                 f"so **dx/dy is the only thing that changes**: `ly` is fixed by the exact "
                 f"wave, the exact solution is identical at every rung, and every rung gets "
                 f"the same 20.5918 flow-throughs of settling time (its own step count "
                 f"follows from the solver's CFL rule). Declared as a diagnostic arm and "
                 f"excluded from the exit code by README §5.3, because its coarse rungs are "
                 f"deliberately below what the β detector can resolve.\n")
        L.append("The question, from README §6 weakness 3: **does wall-normal stretching "
                 "suppress the ~1e-4 residual limit cycle attributed to the leading-edge "
                 "corner singularity, or did something else change?**\n")
        L.append("| dx/dy | n_y | rows crossed | steps | resid final | resid floor | at step "
                 "| tail trend (dex/kstep) | tail scatter (dex) | tail "
                 "| Δβ (deg) | spread (deg) | verdict |")
        L.append("|---" * 13 + "|")
        for d in asp:
            run = d["run"]
            ch, ver = judge(d)
            wb = any(c["id"] == "B1" and c["ok"] is None for c in ch)
            tag, tf = limit_cycle_verdict(d)
            tr = ("—" if tf["trend_dex_per_kstep"] is None
                  else f"{tf['trend_dex_per_kstep']:+.3f}")
            scv = "—" if tf["scatter_dex"] is None else f"{tf['scatter_dex']:.3f}"
            bstr = "⊘ withheld" if wb else f"{d['error']['beta_deg']:+.4f}"
            L.append(f"| {d['cell_aspect_dx_over_dy']:.3f} | {d['ny']} "
                     f"| {rows_crossed(d):.1f} | {run['steps']} "
                     f"| {run['resid_over_resid0']:.3e} "
                     f"| {run['resid_min_over_resid0']:.3e} | {run['resid_min_step']} "
                     f"| {tr} | {scv} | {tag} "
                     f"| {bstr} "
                     f"| {d['measured']['beta_deg_extraction_spread']:.3f} "
                     f"| {verdict_cell(ch, ver)} |")
        L.append("")
        floors = [d["run"]["resid_min_over_resid0"] for d in asp]
        aspects = [d["cell_aspect_dx_over_dy"] for d in asp]
        tags = [limit_cycle_verdict(d) for d in asp]
        mach_level = [a for a, f in zip(aspects, floors) if f < 1e-10]
        not_mach = [a for a, f in zip(aspects, floors) if f >= 1e-10]
        mono = all(b <= a for a, b in zip(floors, floors[1:]))
        # observed_order returns p in err ~ n^(-p); negate it to read as a slope
        # of log(floor) against log(dx/dy), which is the sign a reader expects.
        _p = observed_order([int(round(a * 1000)) for a in aspects], floors)
        slope = None if _p is None else -_p
        # The slope is worthless if one rung carries it, which is exactly the
        # case here, so say so with the number: refit without the deepest rung.
        _deep = min(range(len(floors)), key=lambda i: floors[i])
        _a2 = [a for i, a in enumerate(aspects) if i != _deep]
        _f2 = [f for i, f in enumerate(floors) if i != _deep]
        _p2 = observed_order([int(round(a * 1000)) for a in _a2], _f2)
        slope_wo = None if _p2 is None else -_p2
        L.append(f"`resid floor` is min |dρ/dt|₂ over the run, relative to its first-step "
                 f"value; `tail trend`, `tail scatter` and `tail` are defined in §4 and are "
                 f"what distinguishes a run still converging from one parked on a cycle. "
                 f"Least-squares slope of "
                 f"log(floor) against log(dx/dy): "
                 f"**{'—' if slope is None else f'{slope:.2f}'}** "
                 f"(reported, not gated; with {len(asp)} points and a floor spanning "
                 f"{max(floors) / min(floors):.1e}, read it as a sign and an order of "
                 f"magnitude, not as an exponent). **Drop the single deepest rung "
                 f"(dx/dy = {aspects[_deep]:.2f}, floor {floors[_deep]:.2e}) and the slope "
                 f"over the remaining {len(_f2)} becomes "
                 f"{'—' if slope_wo is None else f'{slope_wo:+.2f}'}** — i.e. most of "
                 f"the apparent trend is that one point, which is the first thing this arm "
                 f"measured and the reason the verdict below reads as it does.\n")
        if mach_level and not_mach and min(mach_level) > max(not_mach):
            L.append(
                f"**Measured answer: yes — wall-normal stretching is what suppresses it, and "
                f"the transition is sharp.** Every rung at dx/dy ≥ {min(mach_level):.2f} "
                f"drove the density residual below 1e-10 of its first-step value "
                f"({len(mach_level)} of {len(asp)} rungs); every rung at dx/dy ≤ "
                f"{max(not_mach):.2f} floored at {min(f for f in floors if f >= 1e-10):.2e} "
                f"or above ({len(not_mach)} of {len(asp)}). Nothing else differs between "
                f"those rungs: same M₁, same θ, same n_x, same `ly`, same exact solution, "
                f"same settling time, same scheme. So the 1.9e-14 observed at "
                f"`matrix_m5_t20_n64` was **not** incidental to that case — it is a property "
                f"of the mesh's aspect ratio, and the ~1e-4 limit cycle every pre-fix record "
                f"shows is a property of the square-cell mesh those records used.\n")
            L.append(
                "**What it does not say.** It does not say the corner singularity went away. "
                "The corner is still there and still has no length scale; what the stretched "
                "mesh changes is the cell the corner sits in — a cell whose wall-normal "
                "extent is several times smaller than its streamwise one, which changes both "
                "the limiter's view of the discontinuity there and, through the summed "
                "acoustic CFL, the timestep. This arm separates aspect ratio from everything "
                "else at one flow condition; it does not isolate which of those two "
                "mechanisms does the work, and it does not establish that the same threshold "
                "holds at another (M₁, θ) or another n_x. Both are follow-ups.\n")
        elif mono:
            L.append(
                f"**Measured answer: yes, but as a trend rather than a threshold.** The "
                f"residual floor falls monotonically with dx/dy across all {len(asp)} rungs, "
                f"from {floors[0]:.2e} at dx/dy = {aspects[0]:.2f} to {floors[-1]:.2e} at "
                f"dx/dy = {aspects[-1]:.2f}, with nothing else changed. There is no sharp "
                f"transition to machine level in this range, so the honest statement is that "
                f"stretching helps continuously rather than switching the limit cycle off.\n")
        else:
            L.append(
                f"**Measured answer: no — aspect ratio alone does not explain it.** The "
                f"residual floor is not monotone in dx/dy over these {len(asp)} rungs "
                f"({', '.join(f'{a:.2f}→{f:.1e}' for a, f in zip(aspects, floors))}), so "
                f"the 1.9e-14 at `matrix_m5_t20_n64` is not attributable to wall-normal "
                f"stretching by this measurement. README §6 weakness 3's attribution of the "
                f"~1e-4 floor to the leading-edge corner stands unexplained and is now "
                f"explicitly recorded as unexplained rather than as suppressed. What this arm "
                f"rules out is the simplest candidate explanation, which is a real result.\n")
        cyc = [a for a, (tg, _) in zip(aspects, tags) if "limit cycle" in tg]
        fall = [a for a, (tg, _) in zip(aspects, tags) if tg == "still falling"]
        flat = [a for a, (tg, _) in zip(aspects, tags) if tg == "flat floor"]
        L.append(
            f"On the limit-cycle question specifically — which is the one §6 weakness 3 "
            f"actually makes — the last-quarter trend/scatter decomposition puts "
            f"{len(cyc)} of {len(asp)} rungs on a cycle (dx/dy = "
            f"{', '.join(f'{a:.2f}' for a in cyc) or 'none'}), {len(fall)} still falling "
            f"(dx/dy = {', '.join(f'{a:.2f}' for a in fall) or 'none'}) and {len(flat)} on a "
            f"flat floor (dx/dy = {', '.join(f'{a:.2f}' for a in flat) or 'none'}). A rung "
            f"that is still falling has not reached whatever floor it has, so its floor "
            f"value is a lower bound on how far it would go, not a measurement of a "
            f"cycle.\n")
        L.append("Band-by-band, same eight bands, same arithmetic, published but not gated:\n")
        band_grid(L, [(d["label"], *judge(d)) for d in asp])
        anotes = [(d["label"], credibility(d)) for d in asp]
        anotes = [(lab, ns) for lab, ns in anotes if ns]
        if anotes:
            L.append("What each rung's verdict is worth (same audit as §1.1):\n")
            for lab, ns in anotes:
                L.append(f"* **`{lab}`** —")
                for n in ns:
                    L.append(f"  * {n}")
            L.append("")

    # ── what this does not show ─────────────────────────────────────────────
    L.append("## 7. What this does NOT show\n")
    L.append("* The ladder refines **one** cell of the matrix. The other five are single "
             "unrefined grids and support no convergence claim.\n"
             "* The observed order of accuracy in §2.1 is reported and **not gated**, and may "
             "be a slope of the detector floor rather than of the scheme.\n"
             "* The wedge surface is a **mesh-aligned slip wall** at every one of these "
             "cases, so **nothing here tests staircased or cut-cell geometry** — refining the "
             "grid refines a problem with no wall-geometry error in it.\n"
             "* The **leading-edge corner is a genuine singularity** and the ladder cannot "
             "refine it away; each finer level puts the same unresolved feature in smaller "
             "cells. The per-level residual floors above are the measurement of that.\n"
             "* **Gradient-threshold and centroid-window sensitivity** sets the real error "
             "bar on β; the `detector spread` column is that bar, per case, and where it "
             "exceeds |Δβ| the agreement is only as good as the instrument.\n"
             "* Inviscid, calorically perfect, 2-D, sharp leading edge. No real-gas effects, "
             "no viscous interaction, no boundary layer.\n"
             "* **The whole table is now sized by one rule, which means every cell of the "
             "matrix sits on an anisotropic mesh** — dx/dy from 1.0 to 5.1 — and none of "
             "them is the square-cell mesh the pre-2026-12-05 records used. That is the point "
             "(the detector needs the rows), but it does mean the matrix no longer contains a "
             "square-cell case to compare against; the `aspect` arm in §7 is where "
             "square cells are measured.\n"
             "* **The `aspect` arm varies one knob at one flow condition.** It says what cell "
             "aspect ratio does to the residual at M₁ = 5, θ = 20°, n_x = 64 and nowhere "
             "else, and it is reported, not gated (README §5.3).\n")
    L.append("The full list, with the reasoning, is [README.md](README.md) §6. Read it "
             "before citing any number above.\n")

    with open(os.path.join(HERE, "RESULTS.md"), "w") as fh:
        fh.write("\n".join(L))
    print(f"wrote {os.path.join(HERE, 'RESULTS.md')}")
    return gate_ok, missing


def _aspect_summary(arm: list[dict]) -> dict | None:
    """Roll up the cell-aspect-ratio arm. Copies, counts and one slope; no physics.

    `machine_level_threshold_dx_over_dy` is the SMALLEST dx/dy whose residual
    floor fell below 1e-10 of its first-step value, and it is reported as a
    threshold only when every rung above it did too and every rung below it did
    not -- otherwise it is None and the arm did not find a clean threshold.
    """
    if not arm:
        return None
    a = [r["cell_aspect_dx_over_dy"] for r in arm]
    f = [r["resid_floor"] for r in arm]
    mach = [x for x, y in zip(a, f) if y < 1e-10]
    not_mach = [x for x, y in zip(a, f) if y >= 1e-10]
    clean = bool(mach) and bool(not_mach) and min(mach) > max(not_mach)
    p = observed_order([int(round(x * 1000)) for x in a], f)
    return dict(
        note=("One flow condition (M1, theta, nx fixed), ny forced by --ny, so dx/dy is "
              "the only variable. Reported, never gated (README 5.3). The 1e-10 cut that "
              "defines `machine_level` is a declared reporting threshold, not a band."),
        mach=arm[0]["mach"], theta_deg=arm[0]["theta_deg"], nx=arm[0]["nx"],
        rungs=len(arm),
        cell_aspect_dx_over_dy=a,
        ny=[r["ny"] for r in arm],
        shock_rows_crossed=[r["shock_rows_crossed"] for r in arm],
        steps=[r["steps"] for r in arm],
        resid_floor=f,
        resid_floor_step=[r["resid_floor_step"] for r in arm],
        resid_tail_geomean=[r["resid_tail_geomean"] for r in arm],
        resid_tail_peak_to_peak_over_geomean=[
            r["resid_tail_peak_to_peak_over_geomean"] for r in arm],
        resid_tail_trend_dex_per_kstep=[r["resid_tail_trend_dex_per_kstep"] for r in arm],
        resid_tail_scatter_dex=[r["resid_tail_scatter_dex"] for r in arm],
        resid_tail=[r["resid_tail"] for r in arm],
        beta_spread_deg=[r["beta_spread_deg"] for r in arm],
        abs_beta_err_deg=[r["abs_beta_err_deg"] for r in arm],
        verdicts=[r["verdict"] for r in arm],
        resid_floor_monotone_in_aspect=all(y <= x for x, y in zip(f, f[1:])),
        resid_floor_span=max(f) / min(f),
        slope_log_floor_vs_log_aspect=(None if p is None else -p),
        n_machine_level=len(mach),
        machine_level_threshold_dx_over_dy=(min(mach) if clean else None),
        highest_non_machine_level_dx_over_dy=(max(not_mach) if not_mach else None),
    )


def write_summary(found: dict, table: list[dict], gate_ok: bool) -> None:
    """One machine-readable roll-up of every case, for the registry fragment.

    `examples/VALIDATION.md` is generated by `tools/registry.py` from
    `bench.toml`, and that generator's rule is that a row may only quote numbers
    it can READ out of a committed result file -- retyping a tally into a row is
    exactly the drift it exists to stop. The per-case JSONs are one file each,
    so a row cannot say "the worst Δβ over ten cases" from them. This file is
    that aggregate, written by the same pass that writes RESULTS.md, so the two
    cannot disagree. It derives nothing new: every field is a copy, a max, a
    min or a count over the per-case JSONs.
    """
    rows = []
    for r in table:
        d = found.get(r["label"])
        if d is None:
            continue
        checks, verdict = judge(d)
        ok = verdict == PASS
        me, er, run = d["measured"], d["error"], d["run"]
        rows.append(dict(
            label=r["label"], group=r["group"], gated=r["group"] in ("matrix", "ladder"),
            mach=d["mach"], theta_deg=d["theta_deg"],
            theta_over_theta_max=d["theta_over_theta_max"],
            mesh_sizing=d.get("mesh_sizing", "unrecorded"),
            ny_override=d.get("ny_override") or None,
            resid_tail_geomean=run.get("resid_tail_geomean_over_resid0"),
            resid_tail_peak_to_peak_over_geomean=run.get(
                "resid_tail_peak_to_peak_over_geomean"),
            resid_tail_trend_dex_per_kstep=resid_tail_fit(d)["trend_dex_per_kstep"],
            resid_tail_scatter_dex=resid_tail_fit(d)["scatter_dex"],
            resid_tail=limit_cycle_verdict(d)[0].replace("*", ""),
            shock_rows_crossed=rows_crossed(d),
            cell_aspect_dx_over_dy=d.get("cell_aspect_dx_over_dy"),
            nx=d["nx"], ny=d["ny"], n_cells=d["n_cells"], steps=run["steps"],
            wall_secs=run["wall_secs"], stop_reason=run["stop_reason"],
            beta_err_deg=er["beta_deg"], abs_beta_err_deg=abs(er["beta_deg"]),
            p_err_rel=er["p2_over_p1_rel"], abs_p_err_rel=abs(er["p2_over_p1_rel"]),
            rho_err_rel=er["rho2_over_rho1_rel"],
            abs_rho_err_rel=abs(er["rho2_over_rho1_rel"]),
            m2_err_rel=er["m2_rel"], abs_m2_err_rel=abs(er["m2_rel"]),
            beta_spread_deg=me["beta_deg_extraction_spread"],
            fit_r2=me["shock_fit_r2"], p_spread=me["post_shock_p_rel_spread"],
            resid_floor=run["resid_min_over_resid0"],
            resid_floor_step=run["resid_min_step"],
            beta_drift_deg=run["beta_drift_deg_last_quarter"],
            bands_passed=n_pass(checks), bands_total=len(checks),
            bands_scored=n_scored(checks),
            verdict=verdict,
            beta_withheld=verdict == WITHHELD,
            all_bands_pass=ok,
            beta_err_above_detector=abs(er["beta_deg"]) > me["beta_deg_extraction_spread"],
            n_credibility_notes=len(credibility(d)),
        ))
    g = [r for r in rows if r["gated"]]
    # β figures are quoted only over gated cases whose β verdict was SCORED.
    # Quoting a "worst Δβ" that includes a case whose detector cannot resolve the
    # band would smuggle the withheld number back into the headline.
    gb = [r for r in g if not r["beta_withheld"]]
    lad = sorted((r for r in rows if r["group"] == "ladder"), key=lambda r: r["nx"])
    probe = next((r for r in rows if r["group"] == "detach"), None)
    out = dict(
        schema="bench_oblique_shock/summary/1",
        note=("Aggregate of the per-case JSONs in this directory, written by sweep.py "
              "in the same pass as RESULTS.md. Nothing here is computed from anything "
              "but those JSONs. `gate` covers the matrix and the ladder only; the "
              "near-detachment case is a declared probe (README 5.1) and is in `probe`, "
              "excluded from `gate` and from every `worst_gated` figure."),
        host=sorted({run_host(d) for d in found.values()}),
        gate=dict(
            verdict="PASS" if gate_ok else "FAIL",
            cases=len(g),
            cases_all_bands_pass=sum(r["all_bands_pass"] for r in g),
            cases_withheld=sum(1 for r in g if r["verdict"] == WITHHELD),
            cases_withheld_labels=[r["label"] for r in g if r["verdict"] == WITHHELD],
            cases_beta_scored=len(gb),
            bands_per_case=8,
            matrix_cases=sum(1 for r in g if r["group"] == "matrix"),
            ladder_levels=sum(1 for r in g if r["group"] == "ladder"),
            beta_scope_note=("Every β figure under `worst_gated` is a max over the "
                             f"{len(gb)} of {len(g)} gated cases whose B1/B5 were SCORED. "
                             "Cases whose detector spread exceeds the band are WITHHELD "
                             "(README 5.2) and contribute no β to any headline."),
        ),
        worst_gated=dict(
            abs_beta_err_deg=max((r["abs_beta_err_deg"] for r in gb), default=None),
            abs_p_err_rel=max(r["abs_p_err_rel"] for r in g),
            abs_rho_err_rel=max(r["abs_rho_err_rel"] for r in g),
            abs_m2_err_rel=max(r["abs_m2_err_rel"] for r in g),
            beta_spread_deg=max(r["beta_spread_deg"] for r in g),
            min_fit_r2=min(r["fit_r2"] for r in g),
            max_p_spread=max(r["p_spread"] for r in g),
            min_shock_rows_crossed=min(r["shock_rows_crossed"] for r in g),
            label_worst_beta=(max(gb, key=lambda r: r["abs_beta_err_deg"])["label"]
                              if gb else None),
            mach_worst_beta=(max(gb, key=lambda r: r["abs_beta_err_deg"])["mach"]
                             if gb else None),
            theta_worst_beta=(max(gb, key=lambda r: r["abs_beta_err_deg"])["theta_deg"]
                              if gb else None),
            beta_spread_at_worst_beta=(max(
                gb, key=lambda r: r["abs_beta_err_deg"])["beta_spread_deg"] if gb else None),
            n_cases_spread_exceeds_b1_band=sum(
                1 for r in g if r["beta_spread_deg"] > BAND_BETA_DEG),
            n_cases_beta_err_above_detector=sum(
                1 for r in gb if r["beta_err_above_detector"]),
        ),
        ladder=dict(
            levels=[r["nx"] for r in lad],
            coarsest_nx=lad[0]["nx"] if lad else None,
            finest_nx=lad[-1]["nx"] if lad else None,
            coarsest_resid_floor=lad[0]["resid_floor"] if lad else None,
            finest_resid_floor=lad[-1]["resid_floor"] if lad else None,
            resid_floor_ratio_fine_over_coarse=(
                lad[-1]["resid_floor"] / lad[0]["resid_floor"] if lad else None),
            finest_abs_beta_err_deg=lad[-1]["abs_beta_err_deg"] if lad else None,
            finest_beta_spread_deg=lad[-1]["beta_spread_deg"] if lad else None,
            observed_order_beta=observed_order(
                [r["nx"] for r in lad], [r["abs_beta_err_deg"] for r in lad]),
            observed_order_p=observed_order(
                [r["nx"] for r in lad], [r["abs_p_err_rel"] for r in lad]),
            observed_order_rho=observed_order(
                [r["nx"] for r in lad], [r["abs_rho_err_rel"] for r in lad]),
            observed_order_m2=observed_order(
                [r["nx"] for r in lad], [r["abs_m2_err_rel"] for r in lad]),
            observed_order_detector_spread=observed_order(
                [r["nx"] for r in lad], [r["beta_spread_deg"] for r in lad]),
            levels_with_beta_err_above_detector=sum(
                1 for r in lad if r["beta_err_above_detector"]),
            levels_beta_withheld=sum(1 for r in lad if r["beta_withheld"]),
            cell_aspect_dx_over_dy=[r["cell_aspect_dx_over_dy"] for r in lad],
        ),
        probe=probe,
        aspect_arm=_aspect_summary(sorted(
            (r for r in rows if r["group"] == "aspect"),
            key=lambda r: r["cell_aspect_dx_over_dy"] or 0.0)),
        cases=rows,
    )
    path = os.path.join(RESULTS, "summary.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=False)
        fh.write("\n")
    print(f"wrote {path}")


# ── plots ────────────────────────────────────────────────────────────────────
def _mpl():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
        return plt, np
    except Exception as exc:  # pragma: no cover
        print(f"plot skipped ({exc}); set BENCH_PYTHON to an env with matplotlib",
              file=sys.stderr)
        return None, None


def load_field(d: dict):
    _, np = _mpl()
    csv = os.path.join(RESULTS, f"field_{d['label']}.csv")
    if np is None or not os.path.exists(csv):
        return None
    with open(csv) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    return np.array([[float(v) for v in l.split(",")] for l in lines if l.strip()])


def density_panel(ax, d: dict, np, fontsize=9):
    rho = load_field(d)
    ex, me = d["exact"], d["measured"]
    if rho is None:
        ax.text(0.5, 0.5, "no field dump", ha="center", va="center",
                transform=ax.transAxes)
    else:
        ax.imshow(rho, origin="lower", extent=[0.0, d["lx"], 0.0, d["ly"]],
                  aspect="auto", cmap="magma")
        xs = np.linspace(0.0, d["lx"], 50)
        th = math.radians(d["theta_deg"])
        ax.plot(xs, me["shock_fit_intercept"] + me["shock_fit_slope"] * xs, "w--", lw=1.6,
                label=f"fit β = {me['beta_deg']:.3f}°")
        ax.plot(xs, math.tan(math.radians(ex["beta_deg"]) - th) * xs, "c:", lw=1.6,
                label=f"exact β = {ex['beta_deg']:.3f}°")
        ax.set_ylim(0.0, d["ly"])
        ax.legend(loc="upper left", fontsize=fontsize - 2)
    ax.set_xlabel("x (m), wall frame", fontsize=fontsize - 1)
    ax.set_ylabel("y (m)", fontsize=fontsize - 1)
    ax.tick_params(labelsize=fontsize - 2)


def plot_case_detail(d: dict, out_name: str, title: str) -> None:
    """The 4-panel detail figure: field, residual, β history, detector spread."""
    plt, np = _mpl()
    if plt is None:
        return
    os.makedirs(PLOTS, exist_ok=True)
    ex, me, run = d["exact"], d["measured"], d["run"]
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5))
    fig.suptitle(title, fontsize=13, y=0.98)

    ax = axes[0][0]
    density_panel(ax, d, np, fontsize=10)
    ax.set_title("(a) density, with the fitted and exact wave", fontsize=10)

    ax = axes[0][1]
    hist = np.array(d.get("residual_history") or [])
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
        ax.set_ylim(ex["beta_deg"] - 1.5 * BAND_BETA_DEG,
                    ex["beta_deg"] + 1.5 * BAND_BETA_DEG)
        n_off = int((bh[:, 2] < ex["beta_deg"] - 1.5 * BAND_BETA_DEG).sum()
                    + (bh[:, 2] > ex["beta_deg"] + 1.5 * BAND_BETA_DEG).sum())
        if n_off:
            ax.text(0.98, 0.04, f"{n_off} sample(s) off-scale (wave still forming)",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5,
                    color="dimgray")
        ax.legend(fontsize=8, loc="lower left")
    ax.set_title("(c) measured β during the march — did it settle?", fontsize=10)
    ax.set_xlabel("RK3 step")
    ax.set_ylabel("β (deg)")
    ax.grid(alpha=0.3)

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
    out = os.path.join(PLOTS, out_name)
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print(f"wrote {out}")


def plot_aspect(found: dict, table: list[dict]) -> None:
    """The cell-aspect-ratio arm: residual floor vs dx/dy, and the histories.

    Two panels, because the claim has two halves: *how far down* the residual
    goes (left) and *whether it is a cycle or a floor* (right).
    """
    plt, np = _mpl()
    if plt is None:
        return
    arm = sorted((found[r["label"]] for r in table
                  if r["group"] == "aspect" and r["label"] in found),
                 key=lambda d: d["cell_aspect_dx_over_dy"])
    if not arm:
        return
    os.makedirs(PLOTS, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.8))
    d0 = arm[0]
    fig.suptitle(
        f"bench_oblique_shock — cell-aspect-ratio arm at M₁ = {d0['mach']:g}, "
        f"θ = {d0['theta_deg']:g}°, n_x = {d0['nx']}: only dx/dy changes "
        f"(REPORTED, NOT GATED — README §5.3)", fontsize=12.5, y=0.99)

    ax = axes[0]
    a = [d["cell_aspect_dx_over_dy"] for d in arm]
    f = [d["run"]["resid_min_over_resid0"] for d in arm]
    fin = [d["run"]["resid_over_resid0"] for d in arm]
    ax.plot(a, f, "o-", ms=7, lw=1.6, color="#1f77b4", label="min resid/resid₀ over the run")
    ax.plot(a, fin, "s--", ms=5, lw=1.1, color="#ff7f0e", alpha=0.8,
            label="resid/resid₀ at the final step")
    ax.axhline(1e-10, color="crimson", ls=":", lw=1.3,
               label="1e-10 reporting cut (declared, not a band)")
    for x, y, d in zip(a, f, arm):
        ax.annotate(f"n_y={d['ny']}", (x, y), textcoords="offset points",
                    xytext=(0, -14), ha="center", fontsize=7.5, color="dimgray")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("cell aspect ratio dx/dy")
    ax.set_ylabel("density residual, relative to first step")
    ax.set_title("(a) how far down the residual goes", fontsize=10.5)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)

    ax = axes[1]
    cmap = plt.get_cmap("viridis")
    for k, d in enumerate(arm):
        h = np.array(d.get("residual_history") or [])
        if not len(h):
            continue
        ax.semilogy(h[:, 0] / d["run"]["steps"], h[:, 2], lw=1.2,
                    color=cmap(k / max(1, len(arm) - 1)),
                    label=f"dx/dy = {d['cell_aspect_dx_over_dy']:.2f} (n_y = {d['ny']})")
    ax.axvspan(0.75, 1.0, color="orange", alpha=0.12,
               label="last quarter (where the tail metrics are taken)")
    ax.set_xlabel("fraction of the fixed step budget")
    ax.set_ylabel("resid / resid₀")
    ax.set_title("(b) a floor, or a limit cycle?\nevery rung gets the same settling time",
                 fontsize=10.5)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7.5, loc="lower left")

    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out = os.path.join(PLOTS, "aspect.png")
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print(f"wrote {out}")


def plot_matrix(found: dict, table: list[dict]) -> None:
    plt, np = _mpl()
    if plt is None:
        return
    rows = [r for r in table if r["group"] == "matrix" and r["label"] in found]
    if not rows:
        return
    os.makedirs(PLOTS, exist_ok=True)
    fig = plt.figure(figsize=(16.5, 12.5))
    gs = fig.add_gridspec(3, 3, hspace=0.42, wspace=0.28)
    fig.suptitle("bench_oblique_shock — Mach–θ matrix at n_x = 64, bands unchanged from "
                 "the landed one-point gate", fontsize=14, y=0.985)

    machs = sorted({r["mach"] for r in rows})
    thetas = sorted({r["theta_deg"] for r in rows})
    for k, r in enumerate(rows):
        d = found[r["label"]]
        ax = fig.add_subplot(gs[thetas.index(r["theta_deg"]), machs.index(r["mach"])])
        density_panel(ax, d, np, fontsize=9)
        verdict = judge(d)[1]
        rows_c = rows_crossed(d)
        dbeta = ("Δβ withheld" if verdict == WITHHELD
                 else f"Δβ = {d['error']['beta_deg']:+.4f}°")
        ax.set_title(f"M₁ = {d['mach']:g}, θ = {d['theta_deg']:g}°  "
                     f"(θ/θ_max = {d['theta_over_theta_max']:.2f})  "
                     f"{verdict}\n"
                     f"{dbeta}, detector spread "
                     f"{d['measured']['beta_deg_extraction_spread']:.3f}°"
                     + f", {rows_c:.1f} rows",
                     fontsize=9.5)

    # (g) Δβ vs θ/θ_max, with the band and each case's own detector spread
    ax = fig.add_subplot(gs[2, 0])
    for m, c in zip(machs, ("#1f77b4", "#2ca02c", "#d62728")):
        sub = [found[r["label"]] for r in rows if r["mach"] == m]
        sub.sort(key=lambda d: d["theta_over_theta_max"])
        ax.errorbar([d["theta_over_theta_max"] for d in sub],
                    [d["error"]["beta_deg"] for d in sub],
                    yerr=[d["measured"]["beta_deg_extraction_spread"] for d in sub],
                    marker="o", ms=5, capsize=3, lw=1.2, color=c, label=f"M₁ = {m:g}")
    ax.axhspan(-BAND_BETA_DEG, BAND_BETA_DEG, color="k", alpha=0.08,
               label=f"band B1 ±{BAND_BETA_DEG}°")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xlabel("θ / θ_max")
    ax.set_ylabel("Δβ (deg)")
    ax.set_title("(g) β error vs proximity to detachment\nerror bars = that case's own "
                 "detector spread", fontsize=9.5)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # (h) post-shock jump errors
    ax = fig.add_subplot(gs[2, 1])
    labels = [f"M{found[r['label']]['mach']:g}\nθ{found[r['label']]['theta_deg']:g}"
              for r in rows]
    x = np.arange(len(rows))
    for off, key, name, c in ((-0.25, "p2_over_p1_rel", "p₂/p₁", "#1f77b4"),
                              (0.0, "rho2_over_rho1_rel", "ρ₂/ρ₁", "#ff7f0e"),
                              (0.25, "m2_rel", "M₂", "#2ca02c")):
        ax.bar(x + off, [abs(found[r["label"]]["error"][key]) for r in rows],
               width=0.24, color=c, label=name)
    ax.axhline(BAND_P_REL, color="crimson", ls="--", lw=1.2,
               label=f"bands B2–B4 = {BAND_P_REL:.0%}")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("|relative error|")
    ax.set_title("(h) post-shock jump errors, log scale", fontsize=9.5)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y", which="both")

    # (i) the theta-beta-M map the matrix samples
    ax = fig.add_subplot(gs[2, 2])
    for m, c in zip(machs, ("#1f77b4", "#2ca02c", "#d62728")):
        bl = math.degrees(math.asin(1.0 / m))
        betas = np.linspace(bl + 1e-4, 89.99, 600)
        ths = [theta_of_beta_deg(m, b) for b in betas]
        ax.plot(ths, betas, "-", lw=1.2, color=c, label=f"Eq. (2.16), M₁ = {m:g}")
    for r in rows:
        d = found[r["label"]]
        ax.plot(d["theta_deg"], d["measured"]["beta_deg"], "k*", ms=9,
                zorder=5)
        ax.plot(d["theta_deg"], d["exact"]["beta_deg"], "wo", ms=4,
                markeredgecolor="k", zorder=6)
    det = [r for r in table if r["group"] == "detach" and r["label"] in found]
    if det:
        d = found[det[0]["label"]]
        ax.plot(d["theta_deg"], d["measured"]["beta_deg"], "mD", ms=7, zorder=7,
                label="near-detachment probe")
    ax.plot([], [], "k*", ms=9, label="measured")
    ax.plot([], [], "wo", ms=5, markeredgecolor="k", label="exact")
    ax.set_xlim(0, 45)
    ax.set_ylim(0, 90)
    ax.set_xlabel("θ (deg)")
    ax.set_ylabel("β (deg)")
    ax.set_title("(i) where the matrix sits on the θ–β–M map\n"
                 "Anderson2006 Eq. (2.16), weak and strong branches", fontsize=9.5)
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(alpha=0.3)

    out = os.path.join(PLOTS, "matrix.png")
    fig.savefig(out, dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")


def plot_ladder(found: dict, table: list[dict]) -> None:
    plt, np = _mpl()
    if plt is None:
        return
    rows = [r for r in table if r["group"] == "ladder" and r["label"] in found]
    if len(rows) < 2:
        return
    os.makedirs(PLOTS, exist_ok=True)
    ds = sorted((found[r["label"]] for r in rows), key=lambda d: d["nx"])
    nxs = [d["nx"] for d in ds]
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(f"bench_oblique_shock — {len(ds)}-level grid ladder at M₁ = 3, θ = 20° "
                 f"(the already-gated point only)", fontsize=13, y=0.98)

    # (a) |dbeta| with the per-level detector floor
    ax = axes[0][0]
    eb = [abs(d["error"]["beta_deg"]) for d in ds]
    sp = [d["measured"]["beta_deg_extraction_spread"] for d in ds]
    ax.loglog(nxs, eb, "o-", lw=1.4, ms=6, color="#1f77b4", label="|Δβ| measured")
    ax.loglog(nxs, sp, "s--", lw=1.2, ms=5, color="dimgray",
              label="detector spread at that level")
    ax.axhline(BAND_BETA_DEG, color="crimson", ls=":", lw=1.4,
               label=f"band B1 = {BAND_BETA_DEG}°")
    p = observed_order(nxs, eb)
    if p is not None:
        ref = eb[0] * (np.array(nxs, dtype=float) / nxs[0]) ** (-p)
        ax.loglog(nxs, ref, "-", lw=0.9, color="#1f77b4", alpha=0.45,
                  label=f"fit: ∝ n_x^(−{p:.2f}) — REPORTED, NOT GATED")
    ax.set_xlabel("n_x")
    ax.set_ylabel("|Δβ| (deg)")
    ax.set_title("(a) β error vs resolution, against the detector floor\n"
                 "a point below the grey line is measuring the detector", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")

    # (b) jump errors
    ax = axes[0][1]
    for key, name, c in (("p2_over_p1_rel", "|Δp₂/p₁|", "#1f77b4"),
                         ("rho2_over_rho1_rel", "|Δρ₂/ρ₁|", "#ff7f0e"),
                         ("m2_rel", "|ΔM₂|", "#2ca02c")):
        errs = [abs(d["error"][key]) for d in ds]
        pp = observed_order(nxs, errs)
        ax.loglog(nxs, errs, "o-", lw=1.3, ms=5, color=c,
                  label=f"{name}" + (f"  (p = {pp:.2f})" if pp is not None else ""))
    ax.axhline(BAND_P_REL, color="crimson", ls=":", lw=1.4, label=f"bands B2–B4 = {BAND_P_REL:.0%}")
    ax.set_xlabel("n_x")
    ax.set_ylabel("|relative error|")
    ax.set_title("(b) post-shock jump errors vs resolution\nslopes reported, not gated",
                 fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")

    # (c) residual floor and beta drift
    ax = axes[1][0]
    ax.loglog(nxs, [d["run"]["resid_min_over_resid0"] for d in ds], "o-", lw=1.3, ms=6,
              color="crimson", label="residual floor (min resid/resid₀)")
    ax.loglog(nxs, [max(d["run"]["beta_drift_deg_last_quarter"], 1e-16) for d in ds],
              "s-", lw=1.3, ms=5, color="#2ca02c", label="β drift over the last quarter (deg)")
    ax.set_xlabel("n_x")
    ax.set_ylabel("value (mixed units — see legend)")
    ax.set_title("(c) the leading-edge corner does not refine away\n"
                 "residual floor per level, with the β drift beside it", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")

    # (d) finest level density
    ax = axes[1][1]
    density_panel(ax, ds[-1], np, fontsize=10)
    ax.set_title(f"(d) finest level, n_x = {ds[-1]['nx']} ({ds[-1]['n_cells']} cells)",
                 fontsize=10)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out = os.path.join(PLOTS, "ladder.png")
    fig.savefig(out, dpi=125)
    plt.close(fig)
    print(f"wrote {out}")


def run_all() -> int:
    script = os.path.join(HERE, "run_matrix.sh")
    print(f"running {script}", flush=True)
    return subprocess.call([script], cwd=ROOT)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", action="store_true", help="run every case before judging")
    args = ap.parse_args()
    if args.run:
        rc = run_all()
        if rc != 0:
            print(f"run_matrix.sh exited {rc}", file=sys.stderr)
    table = load_table()
    found = {}
    for r in table:
        d = load_json(r["label"])
        if d is not None:
            found[r["label"]] = d
    if not found:
        sys.exit("no results on disk — run examples/bench_oblique_shock/run_matrix.sh first")
    landed = load_json(LANDED_LABEL)

    gate_ok, missing = write_results(found, table, landed)
    write_summary(found, table, gate_ok)

    # plots
    if landed is not None:
        plot_case_detail(
            landed, "validation.png",
            f"bench_oblique_shock — the landed gated point: M₁ = {landed['mach']:g}, "
            f"θ = {landed['theta_deg']:g}°, n_x = {landed['nx']} "
            f"({landed['n_cells']} cells), fixed {landed['steps_budget']}-step budget")
    plot_matrix(found, table)
    plot_ladder(found, table)
    plot_aspect(found, table)
    det = [r for r in table if r["group"] == "detach" and r["label"] in found]
    if det:
        d = found[det[0]["label"]]
        plot_case_detail(
            d, "detachment.png",
            f"bench_oblique_shock — NEAR-DETACHMENT PROBE (not part of the gate): "
            f"M₁ = {d['mach']:g}, θ = {d['theta_deg']:g}° = "
            f"{d['theta_over_theta_max']:.3f} θ_max, n_x = {d['nx']}")

    # console summary
    print()
    for r in table:
        d = found.get(r["label"])
        if d is None:
            print(f"  {r['label']:26s}  NOT RUN")
            continue
        checks, verdict = judge(d)
        bad = ",".join(c["id"] for c in checks if c["ok"] is False) or "-"
        wh = ",".join(c["id"] for c in checks if c["ok"] is None)
        tag = {"detach": "PROBE", "aspect": "ARM"}.get(r["group"], "gated")
        beta = ("withheld" if verdict == WITHHELD
                else f"{d['error']['beta_deg']:+.4f}°")
        rows_c = rows_crossed(d)
        print(f"  {r['label']:26s} {tag:6s} {verdict:8s} "
              f"{n_pass(checks)}/{n_scored(checks)}  Δβ={beta:>9s}  "
              f"spread={d['measured']['beta_deg_extraction_spread']:.3f}°  "
              f"rows={rows_c:.1f}  "
              f"dx/dy={d.get('cell_aspect_dx_over_dy', float('nan')):.2f}  "
              f"failed={bad}" + (f"  withheld={wh}" if wh else ""))
    n_wh = sum(1 for r in table
               if r["label"] in found and r["group"] in ("matrix", "ladder")
               and judge(found[r["label"]])[1] == WITHHELD)
    print(f"\nbench_oblique_shock GATE: {'PASS' if gate_ok else 'FAIL'} "
          f"(matrix + ladder; the near-detachment probe is reported but not gated, "
          f"README §5.1)")
    if n_wh:
        print(f"  {n_wh} gated case(s) WITHHELD on B1/B5 — the β detector cannot resolve "
              f"the band there (README §5.2). Not a FAIL, and not a pass.")
    if missing:
        print(f"missing JSON for: {', '.join(missing)}", file=sys.stderr)
    return 0 if gate_ok else 1


if __name__ == "__main__":
    sys.exit(main())
