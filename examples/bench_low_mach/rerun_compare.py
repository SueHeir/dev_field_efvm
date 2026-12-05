#!/usr/bin/env python3
"""Run-to-run check: one record set against another, field by field.

This benchmark's entry rests on a claim that has been made seven times --
"the base moved and the physics did not" -- and until this script existed that
claim was produced by an ad-hoc comparison each time and written up as a
sentence. A sentence is not a check. This is the check, committed next to the
records so the next person forced into an eighth re-run runs it instead of
re-deriving it, and so a reader can disagree with the result by running it.

What it compares
----------------
Every recorded field EXCEPT the three that are expected to move and whose
movement means nothing:

  * `wall_s`  -- wall clock. Contention-dependent; the core-minute total has
                 read 17.1 to 20.1 across reproductions of bit-identical
                 physics, which is exactly why it is not evidence.
  * `host`    -- which Mac mini (or which box) ran the shard. Placement has
                 been covered in all three shapes and does not move a digit.
  * `arch`    -- excluded ONLY when the two sets are the same target, which is
                 checked: a cross-target comparison is x86_compare.py's job,
                 because across targets exact equality is the wrong test and
                 would be expected to fail.

Everything else is compared for EXACT equality, including `ke_history`, the
per-sample kinetic-energy series, which the "240 non-volatile fields" figure in
the README does not cover -- that figure counts the 16 scalars per record over
15 records, and the histories are 15 more series on top of it. Exact equality is
the right test here, and a deliberately brittle one: both sides are the same
binary on the same target, so anything but bit-equality is a real change and
should have to be explained rather than absorbed by a tolerance.

Usage
-----
  examples/bench_low_mach/rerun_compare.py OLD_DIR [NEW_DIR]

NEW_DIR defaults to this benchmark's committed `results/`. Each directory is
read as every `*.jsonl` in it, one record per line, newest line winning for a
repeated key -- the same rule `sweep.py` uses. Exit status is 0 only if the key
sets agree and every compared field is equal.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

CASE = Path(__file__).resolve().parent
VOLATILE = ("wall_s", "host")


def load(d: Path) -> dict[tuple, dict]:
    files = sorted(d.glob("*.jsonl"))
    if not files:
        raise SystemExit(f"no *.jsonl records in {d}")
    out: dict[tuple, dict] = {}
    for path in files:
        for line in path.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                out[(r["case"], r["group"], round(r["mach"], 12), r["n"])] = r
    return out


def main() -> int:
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    old_dir = Path(sys.argv[1])
    new_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else CASE / "results"
    old, new = load(old_dir), load(new_dir)

    print(f"old: {len(old)} records from {old_dir}")
    print(f"new: {len(new)} records from {new_dir}")

    errors: list[str] = []
    only_old = sorted(set(old) - set(new))
    only_new = sorted(set(new) - set(old))
    for k in only_old:
        errors.append(f"present in old, MISSING in new: {k}")
    for k in only_new:
        errors.append(f"present in new, MISSING in old: {k}")

    # A cross-target comparison is a different question and a different script.
    archs = {r["arch"] for r in old.values()} | {r["arch"] for r in new.values()}
    if len(archs) > 1:
        errors.append(
            f"the two sets span {sorted(archs)}; exact equality is the wrong "
            f"test across targets -- use x86_compare.py"
        )

    scalars = 0
    series = 0
    moved: list[str] = []
    for k in sorted(set(old) & set(new)):
        a, b = old[k], new[k]
        keys = sorted(set(a) | set(b))
        for f in keys:
            if f in VOLATILE:
                continue
            if f not in a or f not in b:
                errors.append(f"{k}: field {f!r} present on one side only")
                continue
            if f == "ke_history":
                series += 1
            else:
                scalars += 1
            if a[f] != b[f]:
                moved.append(f"{k}: {f}: {a[f]!r} -> {b[f]!r}")

    print(f"\ncompared {scalars} scalar fields and {series} ke_history series "
          f"over {len(set(old) & set(new))} matched records")
    print(f"excluded as volatile: {', '.join(VOLATILE)}")
    hosts_old = sorted({r["host"] for r in old.values()})
    hosts_new = sorted({r["host"] for r in new.values()})
    print(f"hosts  old: {', '.join(hosts_old)}")
    print(f"hosts  new: {', '.join(hosts_new)}")
    wall_old = sum(r["wall_s"] for r in old.values()) / 60.0
    wall_new = sum(r["wall_s"] for r in new.values()) / 60.0
    print(f"core-minutes  old: {wall_old:.1f}   new: {wall_new:.1f}")

    if moved:
        print(f"\n{len(moved)} FIELD(S) MOVED:")
        for m in moved:
            print("  " + m)
    if errors:
        print("\nERRORS:")
        for e in errors:
            print("  " + e)
    if moved or errors:
        print("\nVERDICT: NOT identical")
        return 1
    print("\nVERDICT: every compared field is bit-identical")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
