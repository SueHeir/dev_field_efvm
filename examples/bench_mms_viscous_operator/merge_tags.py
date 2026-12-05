#!/usr/bin/env python3
"""Concatenate the per-host result files into one tag.

The ladder is split across the two Mac minis (one host per pair of cases) so
both work at once, which means each host writes its own `*.<tag>.csv`. This
merges them, keeping one header, and refuses to merge if two hosts produced
*different numbers* for the same (case, variant, region, quantity, n) row --
which would mean the same case ran twice and disagreed.

    merge_tags.py mac mac1 mac2
"""
import sys
from pathlib import Path

RESULTS = Path(__file__).resolve().parent / "results"
out_tag, in_tags = sys.argv[1], sys.argv[2:]

# CSVs: dedup on the identifying columns, error on a value disagreement.
for kind, keycols in (("ladder", 5), ("summary", 3)):
    header, body, seen = None, [], {}
    for t in in_tags:
        lines = (RESULTS / f"{kind}.{t}.csv").read_text().splitlines()
        if header is None:
            header = lines[0]
        assert header == lines[0], f"{kind}.{t}.csv: header mismatch"
        for r in lines[1:]:
            k = tuple(r.split(",")[:keycols])
            if k in seen:
                if seen[k] != r:
                    sys.exit(f"{kind}: hosts disagree on {k}:\n  {seen[k]}\n  {r}")
                continue
            seen[k] = r
            body.append(r)
    (RESULTS / f"{kind}.{out_tag}.csv").write_text("\n".join([header] + body) + "\n")
    print(f"wrote results/{kind}.{out_tag}.csv  ({len(body)} rows from {in_tags})")

# Verdicts are prose; keep every line, labelled by the host tag it came from.
out = []
for t in in_tags:
    out.append(f"# ---- from tag {t} ----")
    out += (RESULTS / f"verdicts.{t}.txt").read_text().splitlines()
(RESULTS / f"verdicts.{out_tag}.txt").write_text("\n".join(out) + "\n")
print(f"wrote results/verdicts.{out_tag}.txt")
