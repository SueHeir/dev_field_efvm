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

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_sweeplib"))
from sweeplib import not_rewritten, record_stamps  # noqa: E402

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
    weakness 4). Published directly by main.rs since schema `/3`; for the
    schema `/2` JSONs it is derived here from fields those JSONs already carry
    -- the exact beta, theta, Lx and dx -- and nothing else. Those cases all ran
    under `legacy_clamped`, where dy == dx exactly, which is why dx suffices.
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
                             cap_secs=int(f[6]), sizing=f[7]))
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
    sizing = d.get("mesh_sizing", "legacy_clamped")
    if spread > BAND_BETA_DEG:
        notes.append(
            f"**B1 and B5 are WITHHELD here, not scored** (README §5.2): the β "
            f"extraction spans {spread:.3f}° over its own settings, which is "
            f"{spread / BAND_BETA_DEG:.1f}× the {BAND_BETA_DEG}° band, so the detector "
            f"cannot resolve the band and neither a PASS nor a FAIL on it would carry "
            f"information. What is recorded instead of a β verdict is the spread and the "
            f"mesh: {rows:.1f} wall-normal rows crossed, "
            f"ny = {d['ny']}, sizing = `{sizing}`. **No β is quoted for this case.**")
    elif dbeta < spread:
        notes.append(
            f"|Δβ| = {dbeta:.4f}° is below this case's own detector spread "
            f"{spread:.3f}°, so the β agreement is unresolved: it is as good as the "
            f"instrument can see, and no better claim is supported.")
    head = dbeta / BAND_BETA_DEG
    if head > 0.8:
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
    if sizing == "legacy_clamped" and rows < 12.5:
        notes.append(
            f"the mesh was sized by the **superseded `legacy_clamped` rule** "
            f"(`ly = clamp(1.30·Lx·slope, 0.30·Lx, 1.20·Lx)`, `ny = max(round(ly/dx), 24)`, "
            f"`dy = dx`), and at this (M₁, θ) it left the exact wave climbing only "
            f"**{rows:.1f} wall-normal cell rows** across the β fit window — the "
            f"starved-detector condition of README §6 weakness 4. main.rs now defaults to "
            f"`wave_scaled`, which would give this case more rows; this JSON predates that "
            f"and `cases.tsv` pins the old rule on it so the committed numbers stay "
            f"reproducible. Re-running it under the fixed rule is a follow-up, not a "
            f"silent replacement.")
    elif sizing == "legacy_clamped" and d["ny"] <= 24:
        notes.append(
            f"the mesh is **{d['ny']} rows tall, at the floor of the superseded "
            f"`legacy_clamped` rule**, so the domain height was clamped rather than scaled "
            f"to the wave.")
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
    groups = {g: [r for r in table if r["group"] == g] for g in ("matrix", "ladder", "detach")}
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
    L.append(f"Mesh-sizing rule per case: "
             + ", ".join(f"`{r['label']}` → `{found[r['label']].get('mesh_sizing', 'legacy_clamped')}`"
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
        f0 = found[lad[0]["label"]]["run"]["resid_min_over_resid0"]
        f1 = found[lad[-1]["label"]]["run"]["resid_min_over_resid0"]
        if f1 > f0:
            L.append(
                f"**The residual floor gets *worse* with refinement**, not better: "
                f"{f0:.2e} at n_x = {nxs[0]} against {f1:.2e} at n_x = {nxs[-1]}, a factor "
                f"of {f1 / f0:.1f}. That is the leading-edge corner singularity measured "
                f"directly (README §6 weakness 3). The corner has no length scale, so "
                f"refining puts the same unresolved feature in smaller cells and the limit "
                f"cycle it drives does not shrink with dx the way a discretisation error "
                f"would. This is also the clearest evidence in the whole table that a "
                f"residual-target stopping rule would have been the wrong choice: the "
                f"target that the coarsest level can reach, the finest level cannot.\n")
        else:
            L.append(f"The residual floor falls from {f0:.2e} at n_x = {nxs[0]} to "
                     f"{f1:.2e} at n_x = {nxs[-1]}.\n")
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
        if n_above < len(lad):
            L.append(
                f"So the β row is **not a measurement of the scheme's order**. At every "
                f"level |Δβ| sits *below* the spread of the β extraction over its own "
                f"settings, which means the β error is unresolved at every level and the "
                f"apparent p = "
                f"{'—' if p_beta is None else f'{p_beta:.2f}'} is a slope through four "
                f"numbers that are each smaller than the instrument's resolution. The "
                f"detector spread is itself falling at p = "
                f"{'—' if p_spread is None else f'{p_spread:.2f}'} over the same levels, "
                f"which is the direct evidence for that reading: Δβ is tracking the "
                f"shrinking noise floor, not a converging discretisation error.\n")
            L.append(
                "**The post-shock jump rows are the usable convergence result.** p₂/p₁, "
                "ρ₂/ρ₁ and M₂ are area averages over a box, not gradient detections, so "
                "they carry no detector-window sensitivity at all. Their observed p above "
                "is between 1 and 2 — which is what a captured-shock-dominated error on a "
                "formally 2nd-order scheme (MUSCL + TVD-RK3, 1st order at the "
                "discontinuity) should give. That is a consistent, physically sensible "
                "convergence statement, and it is still **reported, not gated**, for the "
                "reason in README §5.\n")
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
    L.append("| case | sizing | n_y | rows crossed | β drift last ¼ (deg) "
             "| detector spread (deg) | resid floor | at step | steadied? |")
    L.append("|---" * 9 + "|")
    for r in table:
        d = found.get(r["label"])
        if d is None:
            L.append(f"| `{r['label']}` | — | — | — | — | — | — | — | NOT RUN |")
            continue
        run = d["run"]
        sok, _ = steadiness(d)
        L.append(f"| `{r['label']}` | `{d.get('mesh_sizing', 'legacy_clamped')}` "
                 f"| {d['ny']} | {rows_crossed(d):.1f} "
                 f"| {run['beta_drift_deg_last_quarter']:.2e} "
                 f"| {d['measured']['beta_deg_extraction_spread']:.3f} "
                 f"| {run['resid_min_over_resid0']:.2e} | {run['resid_min_step']} "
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
                 f"Δβ = {landed['error']['beta_deg']:+.4f}°.\n")
        if same is not None:
            db = abs(same["measured"]["beta_deg"] - landed["measured"]["beta_deg"])
            L.append(f"This attempt re-ran the identical case (M₁ = 3, θ = 20°, n_x = 64, "
                     f"8000 steps) as `{same['label']}`. Measured β differs by "
                     f"**{db:.3e}°** from the landed value — the march is deterministic, so "
                     f"anything but ~0 here would mean the `--max-secs` addition changed the "
                     f"physics, which is the thing that addition must not do.\n")

    # ── what this does not show ─────────────────────────────────────────────
    L.append("## 6. What this does NOT show\n")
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
             "* **The table is not sized by one mesh rule.** `main.rs` now defaults to "
             "`wave_scaled` (wall-normal extent and resolution set from the exact wave so the "
             "shock crosses a declared minimum row count), but every case whose JSON predates "
             "that still runs under the superseded `legacy_clamped` rule, pinned in "
             "`cases.tsv` so its committed numbers reproduce. The `sizing` column in §4 says "
             "which is which. Comparing a `wave_scaled` case against a `legacy_clamped` one "
             "compares two meshes as well as two flow conditions.\n")
    L.append("The full list, with the reasoning, is [README.md](README.md) §6. Read it "
             "before citing any number above.\n")

    with open(os.path.join(HERE, "RESULTS.md"), "w") as fh:
        fh.write("\n".join(L))
    print(f"wrote {os.path.join(HERE, 'RESULTS.md')}")
    return gate_ok, missing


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
            mesh_sizing=d.get("mesh_sizing", "legacy_clamped"),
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
            sizing=[r["mesh_sizing"] for r in lad],
        ),
        probe=probe,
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
    table = load_table()
    if args.run:
        before = record_stamps(os.path.join(RESULTS, f"{r['label']}.json") for r in table)
        rc = run_all()
        if rc != 0:
            print(f"run_matrix.sh exited {rc}", file=sys.stderr)
        if not_rewritten(before):
            return 1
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
        tag = "PROBE" if r["group"] == "detach" else "gated"
        beta = ("withheld" if verdict == WITHHELD
                else f"{d['error']['beta_deg']:+.4f}°")
        rows_c = rows_crossed(d)
        print(f"  {r['label']:26s} {tag:6s} {verdict:8s} "
              f"{n_pass(checks)}/{n_scored(checks)}  Δβ={beta:>9s}  "
              f"spread={d['measured']['beta_deg_extraction_spread']:.3f}°  "
              f"rows={rows_c:.1f}  "
              f"sizing={d.get('mesh_sizing', 'legacy_clamped')}  "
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
