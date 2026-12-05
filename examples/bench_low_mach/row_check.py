#!/usr/bin/env python3
"""Check this benchmark's `examples/VALIDATION.md` row against its own fragment.

`tools/registry.py index` generates the whole index from every
`examples/*/bench.toml`, and `check` verifies the committed index matches. Both
are **red on pristine `origin/main`** for three reasons that belong to other
benchmarks (`bench_prandtl_meyer` has no fragment at all; `bench_sedov_blast`'s
fragment names a band constant its `sweep.py` no longer defines;
`bench_stokes_first`'s fragment quotes a string its README no longer contains).
Until those are fixed, nothing in this repository can regenerate the index, so
this benchmark's row has to be maintained by hand as the literal text its own
fragment would emit.

"Would emit" is the part worth checking rather than asserting. This script calls
`registry.py`'s own `row_text()` on `bench_low_mach/bench.toml` alone -- the same
function the whole-tree generator calls, resolving the same globs, the same
`results/gate.log` captures and the same README quotes -- and compares the
rendered cell with the committed line, character for character.

    examples/bench_low_mach/row_check.py        # exit 0 = row matches fragment

Exit 1 on a mismatch (with a diff), exit 2 if the fragment itself does not
resolve against this tree. It reads two files and runs no solver, so it is cheap
enough to run on every edit to either the fragment or the row.

It is deliberately NOT a substitute for `registry.py check`: it covers one row,
and it cannot see the one thing the whole-tree check exists for -- a manifest
entry with no row, or a row with no manifest entry.
"""

from __future__ import annotations

import difflib
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ROW_PREFIX = "| [bench_low_mach]"


def load_registry():
    path = ROOT / "tools" / "registry.py"
    spec = importlib.util.spec_from_file_location("registry", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    reg = load_registry()
    frags = reg.load_fragments()
    man_by_id, _ = reg.load_manifest()
    try:
        frag = next(f for f in frags if "bench_low_mach" in str(f["_path"]))
    except StopIteration:
        print("FATAL: examples/bench_low_mach/bench.toml is not a loaded fragment",
              file=sys.stderr)
        return 2
    rows = frag.get("row", [])
    if len(rows) != 1:
        print(f"FATAL: expected exactly 1 row in the fragment, found {len(rows)}",
              file=sys.stderr)
        return 2
    row = rows[0]
    try:
        result, _json_backed = reg.row_text(frag, row, man_by_id)
    except reg.Fatal as exc:
        print(f"FATAL: the fragment does not resolve against this tree: {exc}",
              file=sys.stderr)
        return 2
    generated = f"| {row['label']} | {row['col2']} | {row['col3']} | {result} |"

    index = ROOT / "examples" / "VALIDATION.md"
    committed = [l.rstrip("\n") for l in index.read_text(encoding="utf-8").splitlines()
                 if l.startswith(ROW_PREFIX)]
    if len(committed) != 1:
        print(f"FAIL: {len(committed)} rows in examples/VALIDATION.md start with "
              f"{ROW_PREFIX!r}; expected exactly 1", file=sys.stderr)
        return 1
    if committed[0] == generated:
        print(f"OK: the committed examples/VALIDATION.md row is byte-identical to "
              f"what bench.toml renders ({len(generated)} chars)")
        return 0
    print("FAIL: the committed row and the fragment disagree", file=sys.stderr)
    for line in difflib.unified_diff(
        [committed[0]], [generated], "committed", "rendered-from-bench.toml", lineterm="", n=0
    ):
        print(line, file=sys.stderr)
    print("\nFix whichever is wrong. The row is generated text; bench.toml is the source.",
          file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
