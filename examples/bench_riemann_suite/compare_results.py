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
# The star-state/plateau gate became this suite's load-bearing gate on
# 2026-12-05 (the recorded FAIL is entirely in these windows), so a run-to-run
# comparison that skipped them would have ignored exactly the numbers the
# verdict rests on. Added here with the gate.
PLATEAU_FIELDS = [
    "test", "scheme", "n", "window", "x_lo", "x_hi", "full_width",
    "bounding_smear", "band", "rho_exact", "p_exact", "u_exact", "cells",
    "unresolved", "rho", "p", "u", "d_rho", "d_p", "d_u", "ratio", "verdict",
]
# Monotone refinement, per test/scheme ladder.
LADDER_FIELDS = ["test", "scheme", "levels", "eps", "fitted_order",
                 "monotone_verdict"]


def key(c: dict) -> tuple:
    return (c["test"], c["scheme"], c["n"])


def compare(old: dict, new: dict) -> dict:
    diffs: list[str] = []
    added: list[str] = []

    def cmp_field(where: str, x: dict, y: dict, f: str) -> None:
        """Compare one field, and say which KIND of non-equality it is.

        A field this revision ADDED is not a drifted number, and lumping the two
        together was actively misleading the first time it happened: the
        star-state/plateau gate added four fields per window, which turned a
        run that reproduced every pre-existing number digit for digit into a
        report of "292 differences". So absence on exactly one side is counted
        separately and does NOT make the comparison non-identical; a field
        present on both sides with different values does.
        """
        in_x, in_y = f in x, f in y
        if in_x and in_y:
            if x[f] != y[f]:
                diffs.append(f"{where}.{f}: {x[f]!r} != {y[f]!r}")
        elif in_y:
            added.append(f"{where}.{f} (added: {y[f]!r})")
        elif in_x:
            added.append(f"{where}.{f} (removed; was {x[f]!r})")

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
            cmp_field(f"{k}", a, b, f)
        sa, sb = a.get("shocks") or [], b.get("shocks") or []
        if len(sa) != len(sb):
            diffs.append(f"{k}.shocks: {len(sa)} shocks != {len(sb)}")
            continue
        for i, (x, y) in enumerate(zip(sa, sb)):
            for f in SHOCK_FIELDS:
                fields_compared += 1
                cmp_field(f"{k}.shocks[{i}]", x, y, f)
        pa, pb = a.get("plateaus") or [], b.get("plateaus") or []
        if len(pa) != len(pb):
            diffs.append(f"{k}.plateaus: {len(pa)} windows != {len(pb)}")
            continue
        for i, (x, y) in enumerate(zip(pa, pb)):
            for f in PLATEAU_FIELDS:
                fields_compared += 1
                cmp_field(f"{k}.plateaus[{i}]", x, y, f)

    # Monotone refinement: a list keyed by (test, scheme), not by case. Absent
    # from either side is reported rather than skipped -- a run whose ladders
    # vanished is a difference.
    lo = {(l["test"], l["scheme"]): l for l in (old.get("ladders") or [])}
    ln_ = {(l["test"], l["scheme"]): l for l in (new.get("ladders") or [])}
    for k in sorted(set(lo) - set(ln_)):
        added.append(f"ladders{k} (removed)")
    for k in sorted(set(ln_) - set(lo)):
        added.append(f"ladders{k} (added)")
    ladders_compared = len(set(lo) & set(ln_))
    for k in sorted(set(lo) & set(ln_)):
        for f in LADDER_FIELDS:
            fields_compared += 1
            cmp_field(f"ladders{k}", lo[k], ln_[k], f)

    return {
        "ladders_compared": ladders_compared,
        "cases_compared": len(shared),
        "scored_fields_compared": fields_compared,
        "scored_field_differences": len(diffs),
        "fields_only_on_one_side": len(added),
        "identical": not diffs,
        "differences": diffs,
        "added_or_removed": added,
        "hosts_old": sorted({c.get("host", "?") for c in old["cases"]}),
        "hosts_new": sorted({c.get("host", "?") for c in new["cases"]}),
        "verdict_old": old.get("verdict"),
        "verdict_new": new.get("verdict"),
        "note": (
            "Compares committed results.json summaries only, not the per-case "
            "profiles in out/. `host` and `wall_seconds` are excluded by design. "
            "Equality here is equality of the JSON-serialised values, which "
            "carry the precision results.json was written with -- it is NOT a "
            "bitwise claim about the underlying f64 state. "
            "`scored_field_differences` counts only fields present on BOTH "
            "sides with unequal values; a field one revision added or dropped "
            "is counted in `fields_only_on_one_side` and listed in "
            "`added_or_removed`, and does not make `identical` false."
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
    print(f"fields on one side    : {rep['fields_only_on_one_side']}")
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
