#!/usr/bin/env python3
"""Side-by-side before/after proof for the cfd_verify / cfd_solver::diagnostics
harvest.

Compares, for every affected gate:
  * the CSV result rows at full {:.17e} precision (the authoritative artifact);
  * the gate transcript printed to stdout (the indented metric lines and the
    `N/M checks passed -> PASS` verdicts), which is what a human reads;
  * the process exit code.

Reports any number that moved. Exits 1 if anything differs.
"""
import re
import sys
from pathlib import Path

BEFORE = Path(sys.argv[1])
AFTER = Path(sys.argv[2])

fail = 0


def transcript(path):
    """The gate-output lines of a log: metric rows, verdicts, and the gate
    banners. Drops build chatter, `wrote <path>` (the out dir differs by
    construction) and mac-run plumbing."""
    out = []
    for line in path.read_text(errors="replace").splitlines():
        line = re.sub(r"\x1b\[[0-9;]*m", "", line)
        if line.startswith("[mac-run]"):
            continue
        if re.match(r"^\s*(Compiling|Finished|Checking|Downloaded|Updating|warning:|Compiling)", line):
            continue
        if line.startswith("wrote ") or line.startswith("mac-run rc="):
            continue
        # OpenMPI's TCP BTL interface-pairing warning on this box. It is
        # stderr noise with a per-run job id and a nondeterministic rank
        # interleave, carries no gate information, and is present identically
        # before and after; keeping it would drown the comparison.
        if "mca_btl_tcp_proc" in line or "Unable to find reachable pairing" in line:
            continue
        # macOS emits this once per spawned cargo/rustc process under
        # `cargo test`; it is per-pid noise from the libmalloc stack logger and
        # carries no gate information.
        if "MallocStackLogging" in line:
            continue
        # The provenance banner the runner echoes (host, arch, rustc). Recorded
        # on purpose, compared on purpose: it is environment, not gate output,
        # and the two runs printed different amounts of it.
        if line.startswith("MACHOST="):
            continue
        if not line.strip():
            continue
        out.append(line.rstrip())
    return out


def cmp_lines(label, a, b):
    global fail
    if a == b:
        print(f"  IDENTICAL  {label}  ({len(a)} lines)")
        return
    fail += 1
    print(f"  *** DIFFERS *** {label}")
    n = max(len(a), len(b))
    shown = 0
    for i in range(n):
        x = a[i] if i < len(a) else "<missing>"
        y = b[i] if i < len(b) else "<missing>"
        if x != y:
            print(f"      line {i + 1}:")
            print(f"        before: {x}")
            print(f"        after : {y}")
            shown += 1
            if shown >= 25:
                print("      ... (more)")
                break


print("=" * 78)
print("1. CSV result rows, full {:.17e} precision")
print("=" * 78)
for sub in ("results_default", "results"):
    bdir, adir = BEFORE / sub, AFTER / sub
    bcsv = sorted(bdir.glob("*.csv")) if bdir.is_dir() else []
    if not bcsv:
        print(f"  (no before CSVs in {sub}/)")
        fail += 1
        continue
    print(f"  -- {sub}/ --")
    for p in bcsv:
        q = adir / p.name
        if not q.exists():
            print(f"  *** MISSING AFTER *** {sub}/{p.name}")
            fail += 1
            continue
        cmp_lines(f"{sub}/{p.name}", p.read_text().splitlines(), q.read_text().splitlines())
    for q in sorted(adir.glob("*.csv")) if adir.is_dir() else []:
        if not (bdir / q.name).exists():
            print(f"  *** NEW AFTER (no before) *** {sub}/{q.name}")
            fail += 1

print()
print("=" * 78)
print("2. Gate transcripts (stdout), line by line")
print("=" * 78)
logs = sorted(
    p.name
    for p in BEFORE.glob("*.log")
    if p.name not in ("build_mpi.log", "build_default.log")
)
for name in logs:
    b = BEFORE / name
    a = AFTER / name
    if not a.exists():
        print(f"  *** MISSING AFTER *** {name}")
        fail += 1
        continue
    cmp_lines(name, transcript(b), transcript(a))

print()
print("=" * 78)
print("3. Exit codes")
print("=" * 78)
for name in ("exitcodes.txt", "exitcodes_default.txt"):
    b, a = BEFORE / name, AFTER / name
    if b.exists() and a.exists():
        cmp_lines(name, b.read_text().splitlines(), a.read_text().splitlines())
# EXITCODE lines inside the mac log
for side, d in (("before", BEFORE), ("after", AFTER)):
    f = d / "mac_default.log"
    if f.exists():
        ec = [l for l in f.read_text(errors="replace").splitlines() if "EXITCODE" in l]
        print(f"  {side} mac: {ec}")

print()
print("=" * 78)
print("VERDICT: " + ("ALL IDENTICAL" if fail == 0 else f"{fail} DIFFERENCE(S)"))
print("=" * 78)
sys.exit(1 if fail else 0)
