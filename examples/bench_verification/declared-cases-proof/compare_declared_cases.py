#!/usr/bin/env python3
"""Before/after proof for the 2026-12-05 `Results::expect_cases` adoption.

Two different claims, because the change is two different things:

1. **The four gates that already reported through `cfd_verify`** — the three
   default-feature `bench_verification` gates plus `freestream-amr` and
   `vortex-ranks` — must be byte-identical once the *one* row the coverage rule
   adds is removed. Every measurement row, every band, every status, every
   verdict. This script strips the `(declared-cases)` row from the after CSVs
   and demands exact equality, then prints what was added, so the added row is
   visible rather than absorbed.

2. **The two gates that had no CSV at all** — `p4est_multirank` and
   `restart_determinism` — cannot be compared row by row, because before this
   change they printed hand-formatted booleans and wrote nothing. For those,
   the script pulls the numbers out of the *before transcript* by regex and the
   *after CSV*, and tabulates them side by side. The verdict comparison is the
   process exit code, which is the only thing a caller ever consumed.

Exits 1 if any measurement moved, or any exit code changed.

    python3 -I compare_declared_cases.py BEFORE_DIR AFTER_DIR
"""
import re
import sys
from pathlib import Path

BEFORE, AFTER = Path(sys.argv[1]), Path(sys.argv[2])
COVERAGE_CASE = "(declared-cases)"
fail = 0


def hdr(t):
    print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


def rows(path):
    return [l for l in path.read_text().strip().split("\n")]


# ── 1. the gates that already had a CSV ─────────────────────────────────────
hdr("1. Gates that already reported through cfd_verify: CSV identical apart\n"
    "   from the single coverage row, at full {:.17e} precision")
seen = 0
for sub in ("results_default", "results"):
    for bpath in sorted((BEFORE / sub).glob("*.csv")):
        apath = AFTER / sub / bpath.name
        if not apath.exists():
            print(f"  *** MISSING AFTER *** {sub}/{bpath.name}")
            fail = 1
            continue
        b, a = rows(bpath), rows(apath)
        added = [l for l in a if f",{COVERAGE_CASE}," in l]
        kept = [l for l in a if f",{COVERAGE_CASE}," not in l]
        seen += 1
        if kept == b:
            extra = f"  + {len(added)} coverage row" if added else "  (no coverage row)"
            print(f"  IDENTICAL  {sub}/{bpath.name}  ({len(b)} lines){extra}")
            for l in added:
                print(f"               added: {l}")
        else:
            fail = 1
            print(f"  *** A MEASUREMENT MOVED *** {sub}/{bpath.name}")
            for i in range(max(len(b), len(kept))):
                lb = b[i] if i < len(b) else "<missing>"
                la = kept[i] if i < len(kept) else "<missing>"
                if lb != la:
                    print(f"      line {i + 1}:\n        before: {lb}\n        after : {la}")
print(f"  -> {seen} CSVs compared")

# ── 2. the two converted gates ──────────────────────────────────────────────
hdr("2. Gates converted from hand-printed booleans: same numbers, same verdict.\n"
    "   `before` is parsed out of the transcript (there was no CSV); `after` is\n"
    "   read from the CSV, which carries the full {:.17e} value.")

# (log stem, before-transcript regex -> value, after CSV metric, how to compare)
P4EST = [
    (r"cross-rank ghost cells exchanged\s*:\s*(\S+)", "ghost_cells_exchanged", "int"),
    (r"uniform flow preserved across partition\s*:\s*(\S+)", "cells_off_uniform", "pass_is_zero"),
    (r"closed-box mass conserved globally\s*:\s*(\S+)", "mass_rel_drift", "pass_is_under_band"),
    (r"cross-rank coarse/fine faces\s*:\s*(\S+)", "cross_rank_cf_faces", "int"),
    (r"coarse/fine seam geometrically closed\s*:\s*(\S+)", "closure_residual", "pass_is_under_band"),
]
RESTART = [
    (r"restart checkpoint bitwise replay\s*:\s*(\S+)", "cells_not_bitwise_identical", "pass_is_zero"),
    (r"fixed-problem rank-count digest\s*:\s*\((\d+),", "digest_lo", "int"),
    (r"fixed-problem rank-count digest\s*:\s*\(\d+,\s*(\d+)\)", "digest_hi", "int"),
    (r"rank-count invariant digest\s*:\s*(\S+)", "digest_matches_reference", "pass_is_zero"),
]


def csv_cells(path):
    out = {}
    for line in rows(path)[1:]:
        f = line.split(",")
        out[f[2]] = (f[3], f[4], f[5])
    return out


def check(gate, specs, nps):
    global fail
    print(f"\n  -- {gate} --")
    print(f"    {'np':>3}  {'quantity':<34} {'before (transcript)':<22} {'after (CSV)':<26} {'verdict':<8}")
    for np in nps:
        blog = BEFORE / f"{gate}_np{np}.log"
        acsv = AFTER / "results" / f"{gate}_np{np}.csv"
        if not acsv.exists():
            acsv = AFTER / "results" / f"{gate}.csv"
        if not blog.exists() or not acsv.exists():
            print(f"    {np:>3}  *** missing input ({blog.name} / {acsv.name}) ***")
            fail = 1
            continue
        btext = blog.read_text(errors="replace")
        cells = csv_cells(acsv)
        for rx, metric, kind in specs:
            m = re.search(rx, btext)
            bval = m.group(1) if m else "<not found>"
            if metric not in cells:
                print(f"    {np:>3}  {metric:<34} *** metric absent from after CSV ***")
                fail = 1
                continue
            aval, aband, astat = cells[metric]
            ok = "?"
            if kind == "int":
                ok = "SAME" if (m and float(bval) == float(aval)) else "MOVED"
            elif kind == "pass_is_zero":
                ok = "SAME" if (bval == "PASS") == (float(aval) == 0.0) else "MOVED"
            elif kind == "pass_is_under_band":
                ok = "SAME" if (bval == "PASS") == (float(aval) <= float(aband)) else "MOVED"
            if ok == "MOVED":
                fail = 1
            shown = aval if len(aval) < 26 else aval[:23] + "..."
            print(f"    {np:>3}  {metric:<34} {bval:<22} {shown:<26} {ok:<8}")


check("p4est_multirank", P4EST, [1, 2, 4])
check("restart_determinism", RESTART, [1, 2])

# ── 3. exit codes ───────────────────────────────────────────────────────────
hdr("3. Process exit codes — the only verdict a caller ever consumed")
for name in ("exitcodes_default.txt", "exitcodes.txt"):
    b, a = BEFORE / name, AFTER / name
    if not b.exists() or not a.exists():
        print(f"  *** missing {name} ***")
        fail = 1
        continue
    if b.read_text() == a.read_text():
        print(f"  IDENTICAL  {name}")
        for line in b.read_text().strip().split("\n"):
            print(f"               {line}")
    else:
        fail = 1
        print(f"  *** DIFFERS *** {name}")
        print("    before:\n      " + "\n      ".join(b.read_text().strip().split("\n")))
        print("    after:\n      " + "\n      ".join(a.read_text().strip().split("\n")))

print("\n" + "=" * 78)
print("RESULT: " + ("SOMETHING MOVED" if fail else
                    "every measurement and every exit code identical; the only "
                    "addition is\n        one coverage row per declaring gate, listed above"))
print("=" * 78)
sys.exit(fail)
