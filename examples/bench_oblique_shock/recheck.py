#!/usr/bin/env python3
"""Is a committed result still what this tree produces? -- leaf by leaf.

A committed JSON is only evidence if the tree still produces it. The usual way
to check that is to re-run and eyeball the headline numbers, which cannot tell
"identical" from "agrees to the printed digits". This compares two directories
of this benchmark's per-case JSONs **value by value**, over every leaf of the
nested structure -- every band, every error, every residual-history sample,
every beta-history sample -- and reports the exact keys that differ.

    python3 -I examples/bench_oblique_shock/recheck.py results results_recheck
    python3 -I examples/bench_oblique_shock/recheck.py --md results results_x

Two keys are expected to differ on any honest re-run and are reported
separately rather than silently ignored:

  * ``run.wall_secs`` -- the measured wall clock, which is a property of the
    machine and its load, not of the solver;
  * ``host``          -- which Mac ran it.

Anything else differing is a real change: the tree no longer reproduces the
record, and that is the finding. Exit status is 0 only when the sole
differences are those two keys; 1 if any other leaf moved; 2 on a usage or
file-level problem (a case present in one directory and not the other is
reported, not skipped).

No dependencies beyond the standard library, so it runs anywhere the benchmark
does, including a Mac with no scientific Python.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

# Keys whose value is a property of the run's machine rather than of the
# discretisation. Named here, once, so the report can say how many it allowed.
HOST_KEYS = {"host", "run.wall_secs"}
SKIP = {"summary"}


def leaves(obj, prefix: str = ""):
    """Every scalar in a nested JSON value, keyed by its dotted path."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from leaves(v, f"{prefix}.{k}" if prefix else k)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from leaves(v, f"{prefix}[{i}]")
    else:
        yield prefix, obj


def case_files(d: str) -> dict[str, str]:
    out = {}
    for name in sorted(os.listdir(d)):
        if not name.endswith(".json"):
            continue
        label = name[:-5]
        if label in SKIP:
            continue
        out[label] = os.path.join(d, name)
    return out


def compare(a_dir: str, b_dir: str, subset: bool = False):
    """Compare two directories of per-case JSONs.

    `subset` is for the ordinary partial re-check: one group was re-run, so B
    holds fewer cases than A. A case in A and not in B is then *skipped and
    counted*, never silently dropped. A case in B and not in A is always a
    problem -- it means the re-run produced a record the committed set does not
    have, which the caller needs to see either way.
    """
    a, b = case_files(a_dir), case_files(b_dir)
    rows, problems, skipped = [], [], []
    for label in sorted(set(a) | set(b)):
        if label in a and label not in b:
            (skipped if subset else problems).append(
                f"{label}: present only in {a_dir}")
            continue
        if label not in a:
            problems.append(f"{label}: present only in {b_dir}")
            continue
        la = dict(leaves(json.load(open(a[label]))))
        lb = dict(leaves(json.load(open(b[label]))))
        keys = set(la) | set(lb)
        moved = sorted(k for k in keys if la.get(k, object()) != lb.get(k, object()))
        rows.append(dict(label=label, leaves=len(keys),
                         allowed=[k for k in moved if k in HOST_KEYS],
                         real=[k for k in moved if k not in HOST_KEYS],
                         host_a=la.get("host"), host_b=lb.get("host"),
                         wall_a=la.get("run.wall_secs"),
                         wall_b=lb.get("run.wall_secs")))
    return rows, problems, skipped


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("a", help="directory of committed per-case JSONs")
    ap.add_argument("b", help="directory of re-run per-case JSONs")
    ap.add_argument("--md", action="store_true",
                    help="emit a markdown table instead of plain lines")
    ap.add_argument("--subset", action="store_true",
                    help="B holds only some of A's cases (one group re-run); "
                         "the missing ones are counted and named, not failed")
    args = ap.parse_args()
    for d in (args.a, args.b):
        if not os.path.isdir(d):
            print(f"not a directory: {d}", file=sys.stderr)
            return 2
    rows, problems, skipped = compare(args.a, args.b, subset=args.subset)
    if not rows and not problems:
        print("no cases compared", file=sys.stderr)
        return 2
    tot = sum(r["leaves"] for r in rows)
    real = sum(len(r["real"]) for r in rows)
    allowed = sum(len(r["allowed"]) for r in rows)
    if args.md:
        print(f"| case | leaves | differing | host A → B | wall (s) A → B |")
        print(f"|---|---|---|---|---|")
        for r in rows:
            d = ", ".join(f"`{k}`" for k in r["real"] + r["allowed"]) or "none"
            hosts = ("same" if r["host_a"] == r["host_b"]
                     else f"{r['host_a']} → {r['host_b']}")
            print(f"| `{r['label']}` | {r['leaves']} | {d} | {hosts} | "
                  f"{r['wall_a']:.1f} → {r['wall_b']:.1f} |")
        print(f"\n**{tot - real - allowed} of {tot}** leaf values identical over "
              f"{len(rows)} cases; **{real}** real differences and {allowed} in "
              f"the two machine-dependent keys ({', '.join(sorted(HOST_KEYS))}).")
    else:
        for r in rows:
            mark = "OK " if not r["real"] else "DIFF"
            print(f"{mark} {r['label']:28s} {r['leaves']:5d} leaves  "
                  f"real={r['real'] or '-'}  allowed={r['allowed'] or '-'}")
        print(f"{tot - real - allowed} of {tot} leaf values identical over "
              f"{len(rows)} cases; {real} real differences, {allowed} allowed.")
    if skipped:
        print(f"\n{len(skipped)} case(s) in {args.a} were not re-run and are "
              f"not judged here: "
              f"{', '.join(p.split(':')[0] for p in skipped)}")
    for p in problems:
        print(f"PROBLEM: {p}", file=sys.stderr)
    return 1 if (real or problems) else 0


if __name__ == "__main__":
    sys.exit(main())
