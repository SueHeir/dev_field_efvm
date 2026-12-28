#!/usr/bin/env python3
"""Judge the bench_expansion_positivity matrix against bands fixed before it ran.

    python3 examples/bench_expansion_positivity/sweep.py --judge-only   # stdlib only
    python3 examples/bench_expansion_positivity/sweep.py               # + plots (matplotlib)

Exit code is the verdict: 0 iff every GATED check is in band. Checks that are
recorded-but-not-gated are printed and counted separately, and never affect the
exit code -- which is what keeps "we recorded it" from quietly becoming "it
passed".
"""
import argparse
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")

# ─────────────────────────────────────────────────────────────────────────────
# BANDS AND EXPECTATIONS, FIXED BEFORE THE MATRIX RAN
#
# Committed in the same commit as the harness and before any result file
# existed except the single baseline run that recorded the failing stencil
# (f_m5_t20 / conserved, which G1 below *requires* to fail -- so knowing its
# outcome in advance cannot have loosened anything).
# ─────────────────────────────────────────────────────────────────────────────

#: The points, weakest first, with the exact expansion strength p1/p2 that
#: `exact.rs` computes for each. The matrix sweeps THROUGH the strength of the
#: withheld bench_prandtl_meyer point, which is `f_m5_t20`.
POINTS = [
    ("w1_m3_t20", 6.264),
    ("w2_m5_t10", 4.024),
    ("w3_m5_t15", 9.236),
    ("f_m5_t20", 23.939),
    ("p1_m5_t25", 72.829),
    ("p2_m5_t30", 276.406),
    ("p3_m8_t20", 372.598),
]
OPTIONS = [
    "conserved",
    "primitive",
    "characteristic",
    "conserved_clip",
    "primitive_clip",
    "characteristic_clip",
]
BASELINE = "conserved"

#: G1. The reproduction gate. The baseline scheme MUST go non-physical at the
#: recorded failure point; if it does not, this benchmark is not measuring the
#: defect bench_prandtl_meyer withheld and nothing else here means anything.
EXPECT_BASELINE_NONPHYSICAL_AT = "f_m5_t20"

#: G2. The clip's guarantee, gated at the recorded failure strength and below.
#:
#: Deliberately NOT gated at the three stronger points. The clip bounds the
#: *reconstruction*; it does not make the scheme positivity-preserving in the
#: Zhang-Shu sense, which additionally requires a limiter on the updated cell
#: average and a CFL restriction tied to the quadrature. Claiming the stronger
#: points in advance would be claiming a theorem this code does not have. They
#: are run and recorded.
GATED_POINTS_FOR_CLIP = ["w1_m3_t20", "w2_m5_t10", "w3_m5_t15", "f_m5_t20"]

#: G3. The points the sibling benchmark already PASSES, where every option --
#: including the baseline -- must complete. A "fix" that breaks a case which
#: already worked is a regression, not a fix.
GATED_POINTS_FOR_ALL = ["w1_m3_t20", "w2_m5_t10"]

#: G3b. ... and must not cost more than this factor of the baseline's own L1(p)
#: at the same point. The cure must not be worse than the disease.
BAND_L1_COST_FACTOR = 1.5

#: G4. An absolute anchor under G3b, so "1.5x of garbage" cannot pass: the
#: baseline's own normalised L1 pressure error at the weakest point.
#: Normalisation is sum|p_meas - p_exact| / sum|p_exact| over the measurement
#: annulus, so this is 5 % of the exact field's own L1 norm at n_x = 96 on a
#: case the sibling benchmark lands inside 0.3 % per ray at n_x = 192.
BAND_L1_P_WEAK = 5.0e-2

#: G5. Spurious entropy at the gated-for-all points. The exact centred fan is
#: isentropic, so the exact value of max|ds/cv| is zero and this is pure
#: numerical entropy. Loose, because n_x = 96 with a singular corner inside the
#: domain is a coarse mesh and this is a robustness gate, not an accuracy one.
BAND_DS_CV_MAX = 0.25

#: G6. Allowed stop reasons. `wall_clock_cap` is NOT a positivity pass: it means
#: the run neither failed nor finished, and it is judged INCOMPLETE.
STOP_COMPLETED = {"max_flow_through"}
STOP_FAILED = {"nonphysical"}
STOP_INCOMPLETE = {"wall_clock_cap"}

SCHEMA = "bench_expansion_positivity/1"


class Check:
    def __init__(self, gid, what, ok, detail, gated=True):
        self.gid, self.what, self.ok, self.detail, self.gated = gid, what, ok, detail, gated

    def __str__(self):
        mark = "PASS" if self.ok else "FAIL"
        if not self.gated:
            mark = "ok  " if self.ok else "out "
        tag = "" if self.gated else "  (recorded, not gated)"
        return f"  [{self.gid}] {mark}  {self.what}: {self.detail}{tag}"


def load():
    recs = {}
    for path in sorted(glob.glob(os.path.join(RESULTS, "*.json"))):
        with open(path) as f:
            d = json.load(f)
        if d.get("schema") != SCHEMA:
            raise SystemExit(f"{path}: schema {d.get('schema')!r}, expected {SCHEMA!r}")
        recs[(d["label"], d["option"])] = d
    return recs


def status(d):
    sr = d["run"]["stop_reason"]
    if sr in STOP_FAILED:
        return "nonphysical"
    if sr in STOP_COMPLETED:
        return "completed"
    if sr in STOP_INCOMPLETE:
        return "incomplete"
    raise SystemExit(f"{d['label']}/{d['option']}: unknown stop_reason {sr!r}")


def judge(recs):
    checks = []
    labels = [p for p, _ in POINTS]

    # G0 -- completeness of the matrix itself.
    missing = [(l, o) for l in labels for o in OPTIONS if (l, o) not in recs]
    checks.append(
        Check(
            "G0",
            "every (point, option) ran",
            not missing,
            f"{len(labels) * len(OPTIONS) - len(missing)}/{len(labels) * len(OPTIONS)} present"
            + (f", missing {missing}" if missing else ""),
        )
    )
    if missing:
        return checks

    # G1 -- the reproduction gate.
    d = recs[(EXPECT_BASELINE_NONPHYSICAL_AT, BASELINE)]
    st = status(d)
    fv = d.get("face_violation")
    cv = d.get("cell_violation")
    checks.append(
        Check(
            "G1",
            f"baseline reproduces the withheld defect at {EXPECT_BASELINE_NONPHYSICAL_AT}",
            st == "nonphysical",
            f"stop_reason={d['run']['stop_reason']}, first bad CELL at step "
            f"{cv['step'] if cv else None}, first bad FACE at step "
            f"{fv['step'] if fv else None} (p_face={fv['p_face']:.4g} at rho_face="
            f"{fv['rho_face']:.4g})"
            if fv
            else f"stop_reason={d['run']['stop_reason']}",
        )
    )
    # G1b -- and it is a PRESSURE failure at positive density, which is the
    # specific mechanism the fix addresses. A density failure would be a
    # different defect and a different fix.
    if fv:
        checks.append(
            Check(
                "G1b",
                "the failure mechanism is negative pressure at positive density",
                fv["rho_face"] > 0.0 and fv["p_face"] <= 0.0,
                f"rho_face={fv['rho_face']:.6g}, p_face={fv['p_face']:.6g}",
            )
        )

    # G2 -- the clip's guarantee, at the gated strengths.
    for label in GATED_POINTS_FOR_CLIP:
        for opt in OPTIONS:
            if not recs[(label, opt)]["clip_enabled"]:
                continue
            d = recs[(label, opt)]
            st = status(d)
            checks.append(
                Check(
                    "G2",
                    f"{label} / {opt} completes with no positivity violation",
                    st == "completed" and d["cell_violation"] is None
                    and d["face_violation"] is None,
                    f"{d['run']['stop_reason']}, {d['run']['steps']} steps, "
                    f"{d['run']['flow_throughs']:.3f} ft, min rho {d['run']['min_rho']:.4g}, "
                    f"min p {d['run']['min_p']:.4g}",
                )
            )

    # G3 / G3b / G4 / G5 -- the non-regression and accuracy gates at the points
    # the sibling benchmark already passes.
    for label in GATED_POINTS_FOR_ALL:
        base = recs[(label, BASELINE)]
        base_l1 = (base.get("l1") or {}).get("p")
        checks.append(
            Check(
                "G4",
                f"{label} / {BASELINE} L1(p) anchors the cost band",
                base_l1 is not None and base_l1 <= BAND_L1_P_WEAK,
                f"L1(p)/|exact| = {base_l1:.4e} (band <= {BAND_L1_P_WEAK:.1e})"
                if base_l1 is not None
                else "no L1 (run went non-physical)",
            )
        )
        for opt in OPTIONS:
            d = recs[(label, opt)]
            st = status(d)
            checks.append(
                Check(
                    "G3",
                    f"{label} / {opt} completes (a point that already worked)",
                    st == "completed",
                    f"{d['run']['stop_reason']}, {d['run']['steps']} steps",
                )
            )
            l1 = d.get("l1")
            if l1 is None or base_l1 is None:
                continue
            checks.append(
                Check(
                    "G3b",
                    f"{label} / {opt} L1(p) within {BAND_L1_COST_FACTOR}x the baseline",
                    l1["p"] <= BAND_L1_COST_FACTOR * base_l1,
                    f"{l1['p']:.4e} vs {BAND_L1_COST_FACTOR}x{base_l1:.4e} = "
                    f"{BAND_L1_COST_FACTOR * base_l1:.4e}",
                )
            )
            checks.append(
                Check(
                    "G5",
                    f"{label} / {opt} spurious entropy",
                    l1["ds_cv_max"] <= BAND_DS_CV_MAX,
                    f"max|ds/cv| = {l1['ds_cv_max']:.4e} (band <= {BAND_DS_CV_MAX})",
                )
            )

    # G6 -- recorded, not gated: everything else in the matrix.
    for label, pr in POINTS:
        for opt in OPTIONS:
            d = recs[(label, opt)]
            already = (label in GATED_POINTS_FOR_ALL) or (
                label in GATED_POINTS_FOR_CLIP and d["clip_enabled"]
            )
            if already:
                continue
            st = status(d)
            l1 = d.get("l1")
            detail = f"p1/p2 = {pr:7.2f}  {st:11s}  {d['run']['steps']:6d} steps"
            if l1:
                detail += f"  L1(p) = {l1['p']:.3e}"
            if d.get("face_violation"):
                fv = d["face_violation"]
                detail += (
                    f"  first bad face: step {fv['step']} cell {fv['cell']} axis {fv['axis']}"
                    f" side {fv['side']} rho {fv['rho_face']:.3e} p {fv['p_face']:.3e}"
                )
            checks.append(Check("G6", f"{label} / {opt}", st == "completed", detail, gated=False))

    return checks


def matrix_table(recs):
    """A markdown survival matrix: the one table a reviewer actually reads."""
    lines = []
    head = "| point | p1/p2 | " + " | ".join(OPTIONS) + " |"
    lines.append(head)
    lines.append("|---" * (len(OPTIONS) + 2) + "|")
    for label, pr in POINTS:
        row = [f"`{label}`", f"{pr:.1f}"]
        for opt in OPTIONS:
            d = recs.get((label, opt))
            if d is None:
                row.append("—")
                continue
            st = status(d)
            if st == "completed":
                l1 = d.get("l1")
                row.append(f"PASS ({l1['p']:.2e})" if l1 else "PASS")
            elif st == "nonphysical":
                fv = d.get("face_violation") or {}
                row.append(f"**NON-PHYSICAL** (face step {fv.get('step', '?')})")
            else:
                row.append(f"INCOMPLETE ({d['run']['stop_reason']})")
        lines.append("| " + " | ".join(row) + " |")
    return "\n".join(lines)


def plots(recs):
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:  # pragma: no cover
        print(f"  (plots skipped: {e})")
        return
    os.makedirs(os.path.join(HERE, "plots"), exist_ok=True)

    # 1. survival vs expansion strength
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    order = sorted(POINTS, key=lambda t: t[1])
    xs = [pr for _, pr in order]
    for i, opt in enumerate(OPTIONS):
        ys, cs = [], []
        for label, _ in order:
            d = recs.get((label, opt))
            st = status(d) if d else "missing"
            ys.append(len(OPTIONS) - i)
            cs.append({"completed": "tab:green", "nonphysical": "tab:red"}.get(st, "tab:orange"))
        ax.scatter(xs, ys, c=cs, s=130, marker="s", edgecolors="k", linewidths=0.5)
    ax.axvline(23.939, color="k", ls="--", lw=1)
    ax.annotate(
        "bench_prandtl_meyer\nWITHHELD point",
        xy=(23.939, 0.45),
        xytext=(30, 0.45),
        fontsize=8,
        va="center",
    )
    ax.set_xscale("log")
    ax.set_xlabel(r"expansion strength $p_1/p_2$ (exact)")
    ax.set_yticks([len(OPTIONS) - i for i in range(len(OPTIONS))])
    ax.set_yticklabels(OPTIONS, fontsize=8)
    ax.set_ylim(0.2, len(OPTIONS) + 0.8)
    ax.set_title("green = completed 3 flow-throughs, red = non-physical, orange = capped")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "plots", "survival.png"), dpi=140)
    plt.close(fig)

    # 2. L1(p) vs strength, for the options that completed
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    for opt in OPTIONS:
        xs2, ys2 = [], []
        for label, pr in order:
            d = recs.get((label, opt))
            if d and d.get("l1"):
                xs2.append(pr)
                ys2.append(d["l1"]["p"])
        if xs2:
            ax.plot(xs2, ys2, "o-", label=opt, ms=4)
    ax.axvline(23.939, color="k", ls="--", lw=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"expansion strength $p_1/p_2$ (exact)")
    ax.set_ylabel(r"$L_1(p)\,/\,\|p_{\rm exact}\|_1$ in the annulus")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "plots", "l1_error.png"), dpi=140)
    plt.close(fig)
    print("  wrote plots/survival.png, plots/l1_error.png")


def write_results_md(recs, checks):
    """The committed ledger the README links to.

    Generated, never hand-written, for the reason every other bench in this
    repo generates its own: a result table a human retypes is a result table
    that goes stale silently. Every number below is read out of
    `results/*.json`; nothing is computed here that `judge()` did not already
    compute above.
    """
    gated = [c for c in checks if c.gated]
    bad = [c for c in gated if not c.ok]
    hosts = sorted({d.get("host", "?") for d in recs.values()})
    archs = sorted({d.get("arch", "?") for d in recs.values()})
    # The runs do not stamp a commit (no bench in this repo's expansion family
    # does), so this is the commit the LEDGER was generated at, which is a
    # weaker claim and is labelled as one. `host` comes from MAC_RUN_HOST, the
    # repo's convention, and reads `unknown` for a run launched directly on
    # elizabeth-hpc rather than through mac-run.
    try:
        import subprocess
        judged_at = subprocess.run(
            ["git", "-C", HERE, "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, timeout=10).stdout.strip() or "unknown"
    except Exception:
        judged_at = "unknown"
    L = []
    L.append("# bench_expansion_positivity — results")
    L.append("")
    L.append("Generated by `sweep.py`; do not edit by hand.")
    L.append("")
    L.append(f"**Verdict: {'PASS' if not bad else 'FAIL'}** — "
             f"{len(checks)} checks, {len(gated)} gated, {len(bad)} gated failures.")
    L.append("")
    L.append(f"* host(s): {', '.join(hosts)}")
    L.append(f"* target(s): {', '.join(archs)}")
    L.append(f"* ledger generated at commit: `{judged_at}`")
    L.append("")
    L.append("## The survival matrix")
    L.append("")
    L.append("`PASS (x)` = completed its flow-through budget, with `x` the normalised")
    L.append("`L1(p)` in the measurement annulus. The `conserved` column with the clip")
    L.append("off **was the default scheme when this record was made**.")
    L.append("")
    L.append(matrix_table(recs))
    L.append("")
    L.append("## Every gated check")
    L.append("")
    L.append("| gate | check | verdict | measured |")
    L.append("|---|---|---|---|")
    for c in checks:
        if not c.gated:
            continue
        L.append(f"| {c.gid} | {c.what} | {'PASS' if c.ok else '**FAIL**'} "
                 f"| {c.detail} |")
    L.append("")
    L.append("## Recorded, not gated")
    L.append("")
    L.append("The three points stronger than the recorded failure, and every")
    L.append("(point, option) cell not covered by a gate above. See the README's G2")
    L.append("note for why these are recorded rather than gated: the clip bounds the")
    L.append("reconstruction, not the update, so gating them would claim a theorem")
    L.append("this code does not have.")
    L.append("")
    L.append("| gate | cell | completed | measured |")
    L.append("|---|---|---|---|")
    for c in checks:
        if c.gated:
            continue
        L.append(f"| {c.gid} | {c.what} | {'yes' if c.ok else '**no**'} | {c.detail} |")
    L.append("")
    L.append("## Per-run record")
    L.append("")
    L.append("| point | option | stop_reason | steps | flow-throughs | min rho | min p "
             "| L1(p) | L1(rho) | L1(M) | max abs ds/cv | wall (s) |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for label, _pr in POINTS:
        for opt in OPTIONS:
            d = recs.get((label, opt))
            if d is None:
                continue
            r = d["run"]
            l1 = d.get("l1") or {}

            def f(x, fmt="{:.4e}"):
                return fmt.format(x) if isinstance(x, (int, float)) else "null"

            L.append(
                f"| `{label}` | `{opt}` | {r['stop_reason']} | {r['steps']} "
                f"| {f(r['flow_throughs'], '{:.3f}')} | {f(r['min_rho'], '{:.4g}')} "
                f"| {f(r['min_p'], '{:.4g}')} | {f(l1.get('p'))} | {f(l1.get('rho'))} "
                f"| {f(l1.get('mach'))} | {f(l1.get('ds_cv_max'))} "
                f"| {f(r.get('wall_secs'), '{:.1f}')} |"
            )
    L.append("")
    L.append("## The first offending state, where there is one")
    L.append("")
    L.append("`face` is the reconstructed face state, caught by")
    L.append("`field_efvm_solver::reconstruct::scan_face_positivity`; `cell` is the cell average")
    L.append("after a completed step, caught by `field_efvm_solver::positivity::PositivityScan` —")
    L.append("the same predicate `bench_prandtl_meyer` used. A row with a face violation")
    L.append("but no cell violation is a run the limiter drove out of range and the")
    L.append("update pulled back; it is reported, and it is why the face scan exists.")
    L.append("")
    L.append("| point | option | scan | step | cell | axis | side | rho | p |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for label, _pr in POINTS:
        for opt in OPTIONS:
            d = recs.get((label, opt))
            if d is None:
                continue
            fv = d.get("face_violation")
            if fv:
                L.append(f"| `{label}` | `{opt}` | face | {fv['step']} | {fv['cell']} "
                         f"| {fv['axis']} | {fv['side']} | {fv['rho_face']:.6g} "
                         f"| {fv['p_face']:.6g} |")
            cv = d.get("cell_violation")
            if cv:
                # `rho`/`p` come back as JSON null when the cell state is NaN --
                # which is the usual way a non-physical cell presents, and is why
                # positivity.rs spells its predicate `!(x > 0.0)`. Printed as
                # `NaN`, not as a zero and not as a crash.
                def g(key):
                    x = cv.get(key)
                    return f"{x:.6g}" if isinstance(x, (int, float)) else "NaN"

                L.append(f"| `{label}` | `{opt}` | cell | {cv.get('step')} "
                         f"| {cv.get('cell')} | — | — | {g('rho')} | {g('p')} |")
    L.append("")
    with open(os.path.join(HERE, "RESULTS.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("  wrote RESULTS.md")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--judge-only", action="store_true", help="no plots; standard library only")
    ap.add_argument("--table", action="store_true", help="print the markdown matrix and exit")
    args = ap.parse_args()

    recs = load()
    if not recs:
        raise SystemExit(f"no result files in {RESULTS} -- run run_cases.sh first")
    if args.table:
        print(matrix_table(recs))
        return 0

    checks = judge(recs)
    gated = [c for c in checks if c.gated]
    bad = [c for c in gated if not c.ok]
    print("bench_expansion_positivity -- judged against bands fixed before the matrix ran\n")
    for c in checks:
        print(c)
    print()
    print(matrix_table(recs))
    print()
    print(
        f"{len(checks)} checks, {len(gated)} gated, {len(bad)} gated failures, "
        f"{sum(1 for c in checks if not c.gated and not c.ok)} recorded-not-gated runs that did "
        f"not complete"
    )
    write_results_md(recs, checks)
    if not args.judge_only:
        plots(recs)
    if bad:
        print("\nGATED FAILURES:")
        for c in bad:
            print(c)
        return 1
    print("\nVERDICT: PASS (every gated check in band)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
