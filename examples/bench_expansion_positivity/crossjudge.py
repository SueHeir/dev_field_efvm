#!/usr/bin/env python3
"""Judge the READ-ONLY cross-runs of the three sibling benchmarks.

    python3 examples/bench_expansion_positivity/crossjudge.py            # all three
    python3 examples/bench_expansion_positivity/crossjudge.py --group pm

`crossrun.sh` re-runs bench_prandtl_meyer, bench_riemann_suite and
bench_carbuncle under each reconstruction option through the
CFD_RECONSTRUCTION / CFD_POSITIVITY_CLIP escape hatch, writing everything under
`crossruns/`. This script answers the one question this PR owes those three
benchmarks, WITHOUT editing them:

  * would bench_prandtl_meyer's withheld `m5_t20` point move from WITHHELD to
    PASS -- judged against THAT benchmark's own pre-stated STRONG band, by
    importing its `sweep.py` and calling its own `judge_case`, not by
    re-deriving a band here; and
  * do the other five matrix points keep their verdicts, and
  * do bench_riemann_suite's and bench_carbuncle's verdicts stay put.

Nothing here writes into those three directories, and nothing here is a gate of
this benchmark: `sweep.py` is the gate. This is the evidence for a claim in the
PR body, printed so a reviewer can re-derive it.
"""
import argparse
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLES = os.path.dirname(HERE)
CROSS = os.path.join(HERE, "crossruns")
OPTIONS = ["conserved", "primitive", "characteristic",
           "conserved_clip", "primitive_clip", "characteristic_clip"]
BASELINE = "conserved"
PM_MATRIX = ["m2_t10", "m2_t20", "m3_t10", "m3_t20", "m5_t10"]
PM_WITHHELD = "m5_t20"


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ── bench_prandtl_meyer ──────────────────────────────────────────────────────

def pm_verdicts(pm, results_dir):
    """Run the SIBLING's own judge over one option's results directory.

    Returns {label: (passed, [(check, value, band, ok), ...])}. `passed` is
    "every check that benchmark applies to this label held", which for
    `m5_t20` is exactly the condition for the row to stop being WITHHELD.
    """
    pm.RESULTS = results_dir
    cases = pm.load()
    out = {}
    for label in PM_MATRIX + [PM_WITHHELD]:
        d = cases.get(label)
        if d is None:
            out[label] = (None, [])
            continue
        v = pm.Verdict()
        pm.judge_case(v, label, d, pm.BANDS[pm.EXPECTED[label]])
        rows = [(n, val, band, ok) for (case, n, val, band, ok, _f, _g) in v.rows
                if ok is not None]
        out[label] = (all(ok for _n, _v, _b, ok in rows), rows)
    return out, cases


def pm_report(pm):
    print("=" * 78)
    print("bench_prandtl_meyer, re-run READ-ONLY under each reconstruction option")
    print("judged by examples/bench_prandtl_meyer/sweep.py's OWN judge_case and bands")
    print("=" * 78)
    committed, _ = pm_verdicts(pm, os.path.join(EXAMPLES, "bench_prandtl_meyer", "results"))
    per_opt = {}
    for opt in OPTIONS:
        d = os.path.join(CROSS, "prandtl_meyer", opt)
        if not os.path.isdir(d):
            print(f"  {opt:22s} MISSING ({d})")
            continue
        per_opt[opt] = pm_verdicts(pm, d)

    print("\ncommitted results/ (today's default scheme, as the repo ships it):")
    for label in PM_MATRIX + [PM_WITHHELD]:
        ok, rows = committed[label]
        n_bad = sum(1 for *_x, o in rows if not o)
        tag = "WITHHELD" if label == PM_WITHHELD else ("PASS" if ok else "FAIL")
        print(f"  {label:10s} {tag:9s} {len(rows):3d} checks, {n_bad} out of band")

    print("\nthe re-runs:")
    hdr = f"  {'option':22s} " + " ".join(f"{l:>9s}" for l in PM_MATRIX + [PM_WITHHELD])
    print(hdr)
    for opt in OPTIONS:
        if opt not in per_opt:
            continue
        res, _ = per_opt[opt]
        cells = []
        for label in PM_MATRIX + [PM_WITHHELD]:
            ok, rows = res[label]
            cells.append("  MISSING" if ok is None else ("     PASS" if ok else "     FAIL"))
        print(f"  {opt:22s} " + " ".join(cells))

    print("\nthe question this PR owes bench_prandtl_meyer:")
    for opt in OPTIONS:
        if opt not in per_opt:
            continue
        res, cases = per_opt[opt]
        ok, rows = res[PM_WITHHELD]
        if ok is None:
            print(f"  {opt:22s} m5_t20: MISSING")
            continue
        stop = cases[PM_WITHHELD]["run"]["stop_reason"]
        bad = [(n, v, b) for n, v, b, o in rows if not o]
        others = [l for l in PM_MATRIX if res[l][0] is not True]
        verdict = "WITHHELD -> PASS" if ok and not others else (
            "would still be WITHHELD" if not ok else "m5_t20 passes BUT another point regressed")
        print(f"  {opt:22s} m5_t20: {verdict}   (stop_reason = {stop}, "
              f"{len(bad)} of {len(rows)} checks out of band)")
        for n, v, b in bad[:6]:
            try:
                print(f"      out of band: {n:34s} {v:+.4g}  (band {abs(b):.4g})")
            except (TypeError, ValueError):
                print(f"      out of band: {n:34s} {v}  (band {b})")
        if others:
            print(f"      and these other matrix points are NOT PASS: {', '.join(others)}")

    # How far the five already-passing points MOVED, which "unchanged" has to mean
    # numerically rather than bitwise: a different reconstruction is a different
    # discretisation, so the question is whether the verdicts and the magnitudes hold.
    print("\nhow far the five already-passing points moved (max |value| over the")
    print("sibling's own checks, committed vs re-run; a verdict change would show above):")
    for opt in OPTIONS:
        if opt not in per_opt:
            continue
        res, _ = per_opt[opt]
        worst = []
        for label in PM_MATRIX:
            ok, rows = res[label]
            if ok is None:
                continue
            cok, crows = committed[label]
            cmap = {n: v for n, v, _b, _o in crows}
            for n, v, b, _o in rows:
                try:
                    if b and abs(b) > 0 and n in cmap and cmap[n] is not None:
                        worst.append((abs(v) / abs(b), label, n, cmap[n], v, b))
                except TypeError:
                    continue
        worst.sort(reverse=True)
        if worst:
            frac, label, n, cv, v, b = worst[0]
            print(f"  {opt:22s} tightest check: {label}/{n} = {v:+.4g} "
                  f"(committed {cv:+.4g}, band {abs(b):.4g}, {frac:.0%} of band)")


# ── bench_riemann_suite ─────────────────────────────────────────────────────

def rs_report():
    print("\n" + "=" * 78)
    print("bench_riemann_suite --gate, re-run READ-ONLY under each option")
    print("=" * 78)
    comm = os.path.join(EXAMPLES, "bench_riemann_suite", "results.json")
    if os.path.exists(comm):
        d = json.load(open(comm))
        print(f"  committed results.json: verdict = {d.get('verdict')}, "
              f"{len(d.get('cases', []))} cases")
    for opt in OPTIONS:
        p = os.path.join(CROSS, "riemann_suite", opt, "results.json")
        if not os.path.exists(p):
            # the binary may name it differently; show what landed
            d = os.path.join(CROSS, "riemann_suite", opt)
            got = sorted(os.listdir(d)) if os.path.isdir(d) else []
            print(f"  {opt:22s} no results.json; files: {got}")
            continue
        d = json.load(open(p))
        cases = d.get("cases", [])
        muscl = [c for c in cases if "muscl" in str(c.get("scheme", ""))]
        bad = [c for c in cases if c.get("verdict") not in (None, "PASS")]
        badm = [c for c in muscl if c.get("verdict") not in (None, "PASS")]
        print(f"  {opt:22s} verdict = {str(d.get('verdict')):6s}  "
              f"{len(cases)} cases, {len(bad)} not PASS "
              f"({len(badm)} of {len(muscl)} on the MUSCL path)")


# ── bench_carbuncle ─────────────────────────────────────────────────────────

CB_CASES = ["m10_n20", "m10_n40", "m20_n20", "m20_n40"]


def cb_report():
    print("\n" + "=" * 78)
    print("bench_carbuncle, the four MUSCL cylinder cases, READ-ONLY under each option")
    print("=" * 78)
    commdir = os.path.join(EXAMPLES, "bench_carbuncle", "out", "json")

    def row(d):
        if d is None:
            return "       MISSING"
        np_at = d.get("nonphysical_at")
        return (f"{str(d.get('verdict')):5s} grade={d.get('grade')} "
                f"nonphys_at={np_at if np_at is not None else '-'}")

    print(f"  {'option':22s} " + " ".join(f"{c:>28s}" for c in CB_CASES))
    comm = {}
    for c in CB_CASES:
        p = os.path.join(commdir, f"cyl_muscl_hllc_{c}.json")
        comm[c] = json.load(open(p)) if os.path.exists(p) else None
    print(f"  {'committed out/json':22s} " + " ".join(f"{row(comm[c]):>28s}" for c in CB_CASES))
    for opt in OPTIONS:
        got = {}
        for c in CB_CASES:
            p = os.path.join(CROSS, "carbuncle", opt, f"cyl_muscl_hllc_{c}.json")
            got[c] = json.load(open(p)) if os.path.exists(p) else None
        print(f"  {opt:22s} " + " ".join(f"{row(got[c]):>28s}" for c in CB_CASES))
    print("\n  `nonphysical_at` is the step at which that benchmark's own positivity")
    print("  guard first fired. The committed MUSCL cases carry a non-null value, so")
    print("  this is a SECOND, independent instance of the same defect -- on a strong")
    print("  bow shock rather than an expansion.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", choices=["pm", "rs", "cb", "all"], default="all")
    args = ap.parse_args()
    if args.group in ("pm", "all"):
        pm = load_module("pm_sweep", os.path.join(EXAMPLES, "bench_prandtl_meyer", "sweep.py"))
        pm_report(pm)
    if args.group in ("rs", "all"):
        rs_report()
    if args.group in ("cb", "all"):
        cb_report()
    return 0


if __name__ == "__main__":
    sys.exit(main())
