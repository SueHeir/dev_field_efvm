#!/usr/bin/env python3
"""Fail if a shared validation document lists the same benchmark twice.

Why this exists
---------------
On 2026-12-05 `examples/VALIDATION.md` on main carried FIVE `bench_sedov_blast`
rows, three `bench_stokes_first` rows and two identical `bench_cfl_consistency`
rows in one table. The five Sedov rows disagreed with each other: "14 PASS / 5
FAIL / 12 WITHHELD of 31", "18 PASS / 9 FAIL / 3 WITHHELD of 30", "23 PASS / 13
FAIL / 0 WITHHELD of 36", "35 PASS / 1 FAIL of 36" twice. A reader could take
any verdict they liked out of that table, which is worse than having no table.

Nothing wrote those rows on purpose. They are what a UNION MERGE does to a
document several branches each append to: both sides of every conflicting hunk
are kept, so a row that moved becomes a row that exists twice. `git merge
-X union`, or a `.gitattributes` `merge=union`, turns an edit into a duplicate
silently and reports success.

`examples/_sweeplib/registry.py check` already makes this impossible for VALIDATION.md,
which it generates: a duplicated row means the committed file is not what the
fragments produce, and that check is in CI. This script exists for the two
reasons that check does not cover:

  1. `examples/VERIFICATION.md` and `README.md` are NOT generated. They are
     hand-maintained, every agent appends to them, and they are merged the same
     way -- so the same accident lands there with nothing to catch it.
  2. It names the defect. A freshness failure says "regenerate the index"; it
     does not say "this table says two different things about Sedov". When the
     union merge happens again, the CI log should say which it is.

What counts as a duplicate
--------------------------
Two kinds of thing, both scoped so that legitimate repetition is not an error:

  * A CASE TABLE lists the same case twice. A case table is a markdown table
    whose first header cell is `case`; that is the convention VALIDATION.md and
    README.md's "Validated Cases" both use, and it is what keeps this script
    away from the many other tables in README.md whose first column repeats by
    design (two `origin/main` rows, two `cost of ...` rows). The case NAME is
    pulled out of the first cell -- a link target, a path, or a code span --
    so a duplicate is caught even if the two rows' labels are worded
    differently. Different tables in the same file are independent:
    `bench_cfl_consistency` is legitimately a validation row AND a
    verification row, because those are two different gates in one binary.

  * The same HEADING text appears twice in one file. A benchmark written up as
    a section rather than a row (VERIFICATION.md's form) duplicates as a
    repeated heading, and two identical `## <bench>` sections are the same
    defect in the same place.

Stdlib only, and no arguments needed: it checks the three shared documents by
default, or whichever paths are given on the command line.

    python3 -I .github/scripts/assert-no-duplicate-rows.py
"""

from __future__ import annotations

import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

DEFAULTS = (
    "examples/VALIDATION.md",
    "examples/VERIFICATION.md",
    "README.md",
)

# `| case | evidence tier | ... |` -- the first column of a case table.
CASE_HEADER = "case"
# `|---|---|---|` or `| --- | :--- |`
RULE = re.compile(r"^\|[\s|:-]+\|$")


def cells(line: str) -> list[str]:
    """The cells of one markdown table row.

    `\\|` is an escaped pipe INSIDE a cell (examples/_sweeplib/registry.py emits those, and a
    row that quotes |u - u_exact| would otherwise look like three cells), so it
    is protected before the split and restored after.
    """
    body = line.strip()
    body = body[1:] if body.startswith("|") else body
    body = body[:-1] if body.endswith("|") else body
    parts = body.replace("\\|", "\0").split("|")
    return [p.replace("\0", "\\|").strip() for p in parts]


def case_name(cell: str) -> str:
    """The case a first cell names, as a key.

    Tries, in order: a markdown link's target, a code span, then the cell's own
    text with markdown stripped. Taking the link target first is what makes
    this robust to re-wording: `[bench_x](bench_x/README.md)` and
    `[bench_x, 4 cases](bench_x/README.md)` are the same row.
    """
    link = re.search(r"\]\(([^)]+)\)", cell)
    if link:
        target = link.group(1).strip()
        target = re.sub(r"#.*$", "", target)
        target = re.sub(r"/?(README\.md)?/?$", "", target)
        if target:
            return target.lstrip("./")
    code = re.search(r"`([^`]+)`", cell)
    if code:
        return code.group(1).strip().lstrip("./")
    return re.sub(r"[*_`\[\]]", "", cell).strip()


def tables(lines: list[str]):
    """Every markdown table, as (header_cells, [(lineno, row_cells), ...])."""
    i = 0
    while i < len(lines):
        if (lines[i].lstrip().startswith("|") and i + 1 < len(lines)
                and RULE.match(lines[i + 1].strip())):
            header = cells(lines[i])
            rows = []
            j = i + 2
            while j < len(lines) and lines[j].lstrip().startswith("|"):
                rows.append((j + 1, cells(lines[j])))
                j += 1
            yield header, rows
            i = j
            continue
        i += 1


def check_file(path: str) -> list[str]:
    errors = []
    full = os.path.join(REPO, path)
    if not os.path.exists(full):
        return [f"{path}: not in the tree"]
    lines = open(full, encoding="utf-8").read().splitlines()

    n_tables = 0
    for header, rows in tables(lines):
        if not header or header[0].strip().lower() != CASE_HEADER:
            continue
        n_tables += 1
        seen: dict[str, int] = {}
        for lineno, row in rows:
            if not row or not row[0]:
                continue
            key = case_name(row[0])
            if not key:
                continue
            if key in seen:
                errors.append(
                    f"{path}:{lineno}: the case table starting at line "
                    f"{header_line(lines, rows)} lists {key!r} a second time "
                    f"(first at line {seen[key]}). One row per case: keep the "
                    f"one that matches that benchmark's current README and "
                    f"results, and delete the rest. If VALIDATION.md is the "
                    f"file, do not hand-edit it -- it is generated: fix the "
                    f"fragment and run `python3 examples/_sweeplib/registry.py index`.")
            else:
                seen[key] = lineno

    headings: dict[str, int] = {}
    for n, line in enumerate(lines, 1):
        m = re.match(r"^(#{1,6})\s+(.*\S)\s*$", line)
        if not m:
            continue
        key = m.group(2).strip()
        if key in headings:
            errors.append(f"{path}:{n}: the heading {key!r} already appears at "
                          f"line {headings[key]}. Two sections with the same "
                          f"title are the same duplication a union merge makes "
                          f"of a table row; keep the current one.")
        else:
            headings[key] = n

    if path.endswith("VALIDATION.md") and not n_tables:
        errors.append(f"{path}: no table whose first column is "
                      f"{CASE_HEADER!r}, so this check inspected no row. The "
                      f"document's shape changed and this script needs "
                      f"updating -- it must not pass by finding nothing.")
    return errors


def header_line(lines: list[str], rows) -> int:
    return rows[0][0] - 2 if rows else 0


def main(argv: list[str]) -> int:
    paths = argv[1:] or list(DEFAULTS)
    errors = []
    for path in paths:
        errors += check_file(path)
    if errors:
        print("duplicate rows in a shared validation document:",
              file=sys.stderr)
        for e in errors:
            print("  * " + e, file=sys.stderr)
        return 1
    print(f"no duplicate case rows or headings in: {', '.join(paths)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
