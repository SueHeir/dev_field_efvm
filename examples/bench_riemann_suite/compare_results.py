#!/usr/bin/env python3
"""Compare two `results.json` files from this benchmark, case by case.

Why this exists separately from `sweep.py --xplat`
--------------------------------------------------
`sweep.py --xplat` is the live cross-platform check: it runs the matrix on the
Macs, reruns it locally, and compares the two sets of *per-case records* in
`out/`. That requires both runs in one invocation, because `out/` is not
committed (it holds whole density profiles).

This script does the weaker but durable version: it compares two committed
`results.json` summaries, which is all that survives in git. That is enough to
establish whether the *scored* quantities agree across two runs -- the L1 error,
the band, the shock offsets, the positivity minima, the step counts and the
verdicts -- which is what every gate in this suite actually reads.

It deliberately ignores `host` and `wall_seconds`: those are expected to differ
between runs and between machines, and on a shared box they differ between two
runs on the *same* machine.

Usage
-----
    python3 compare_results.py OLD.json NEW.json [-o OUT.json]

    # the committed cross-platform record, regenerated:
    git show <rev>:examples/bench_riemann_suite/results.json > /tmp/old.json
    python3 compare_results.py /tmp/old.json examples/bench_riemann_suite/results.json

Exit status is 0 if every scored field matches exactly, 1 otherwise, so it can
be used as a check and not only as a report.
"""

from __future__ import annotations

import argparse
import json
import sys

# The scored, machine-independent fields. `host` and `wall_seconds` are excluded
# on purpose -- see the module docstring.
CASE_FIELDS = [
    "eps",
    "band",
    "eps_over_band",
    "l1_verdict",
    "drho_exact",
    "k_measured",
    "min_rho",
    "min_p",
    "positivity_verdict",
    "positivity_violation",
    "steps",
    "stop_reason",
]
SHOCK_FIELDS = ["wave", "x_exact", "x_numeric", "cells_off", "verdict"]


def key(c: dict) -> tuple:
    return (c["test"], c["scheme"], c["n"])


def compare(old: dict, new: dict) -> dict:
    diffs: list[str] = []

    if old.get("verdict") != new.get("verdict"):
        diffs.append(f"verdict: {old.get('verdict')} != {new.get('verdict')}")

    o = {key(c): c for c in old["cases"]}
    n = {key(c): c for c in new["cases"]}
    only_old = sorted(set(o) - set(n))
    only_new = sorted(set(n) - set(o))
    for k in only_old:
        diffs.append(f"{k}: present in OLD only")
    for k in only_new:
        diffs.append(f"{k}: present in NEW only")

    shared = sorted(set(o) & set(n))
    fields_compared = 0
    for k in shared:
        a, b = o[k], n[k]
        for f in CASE_FIELDS:
            fields_compared += 1
            if a.get(f) != b.get(f):
                diffs.append(f"{k}.{f}: {a.get(f)!r} != {b.get(f)!r}")
        sa, sb = a.get("shocks") or [], b.get("shocks") or []
        if len(sa) != len(sb):
            diffs.append(f"{k}.shocks: {len(sa)} shocks != {len(sb)}")
            continue
        for i, (x, y) in enumerate(zip(sa, sb)):
            for f in SHOCK_FIELDS:
                fields_compared += 1
                if x.get(f) != y.get(f):
                    diffs.append(f"{k}.shocks[{i}].{f}: {x.get(f)!r} != {y.get(f)!r}")

    return {
        "cases_compared": len(shared),
        "scored_fields_compared": fields_compared,
        "scored_field_differences": len(diffs),
        "identical": not diffs,
        "differences": diffs,
        "hosts_old": sorted({c.get("host", "?") for c in old["cases"]}),
        "hosts_new": sorted({c.get("host", "?") for c in new["cases"]}),
        "verdict_old": old.get("verdict"),
        "verdict_new": new.get("verdict"),
        "note": (
            "Compares committed results.json summaries only, not the per-case "
            "profiles in out/. `host` and `wall_seconds` are excluded by design. "
            "Equality here is equality of the JSON-serialised values, which "
            "carry the precision results.json was written with -- it is NOT a "
            "bitwise claim about the underlying f64 state."
        ),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("old")
    ap.add_argument("new")
    ap.add_argument("-o", "--out", help="write the report as JSON here")
    args = ap.parse_args()

    with open(args.old) as fh:
        old = json.load(fh)
    with open(args.new) as fh:
        new = json.load(fh)

    rep = compare(old, new)
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(rep, fh, indent=2)
            fh.write("\n")

    print(f"cases compared        : {rep['cases_compared']}")
    print(f"scored fields compared: {rep['scored_fields_compared']}")
    print(f"differences           : {rep['scored_field_differences']}")
    print(f"hosts (old)           : {', '.join(rep['hosts_old'])}")
    print(f"hosts (new)           : {', '.join(rep['hosts_new'])}")
    print(f"verdict               : {rep['verdict_old']} -> {rep['verdict_new']}")
    for d in rep["differences"][:40]:
        print("  DIFF", d)
    if len(rep["differences"]) > 40:
        print(f"  ... and {len(rep['differences']) - 40} more")
    print("IDENTICAL" if rep["identical"] else "DIFFERENT")
    return 0 if rep["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
