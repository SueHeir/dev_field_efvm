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

# ── gate.<tag>.json: the same merge, for the machine-readable copy ───────────
#
# `tools/registry.py` builds this benchmark's row in examples/VALIDATION.md out
# of ONE file, so the two hosts' JSONs have to become one. The rules are the
# same as for the CSVs and for the same reason: the merge must not be able to
# improve the result. Bands must agree exactly between hosts (a differing band
# means the two halves were not gated the same way, which is fatal); tallies
# add; the gate list is the union, keyed like summary.csv, and a disagreement
# on a shared key is fatal; every non-vacuity aggregate takes the WORSE of the
# two hosts; `pass` is the AND.
import json

WORST = {                       # key -> how two hosts combine
    "taylor_green_identity": max,          # tolerance is an upper bound
    "worst_self_check": max,               #   "
    "worst_mixed_ratio": min,              # lower bound: at least a fraction
    "worst_stretch_ratio": min,            #   "
    "min_floor_margin": min,               #   "
    "div_u_min_live": min,                 #   "
    "div_u_max_solenoidal": max,           # upper bound: must be ~0
}
GATE_KEY = ("case", "variant", "quantity")

docs = []
for t in in_tags:
    with open(RESULTS / f"gate.{t}.json", encoding="utf-8") as fh:
        docs.append(json.load(fh))

merged = {
    "bench": docs[0]["bench"],
    "tag": out_tag,
    "merged_from": in_tags,
    "hosts": [d["host"] for d in docs],
    "ladder": docs[0]["ladder"],
    "cases": [c for d in docs for c in d["cases"]],
    "bands": docs[0]["bands"],
}
for d in docs[1:]:
    if d["bands"] != merged["bands"]:
        sys.exit(f"gate: {d['tag']} was gated against different bands than "
                 f"{docs[0]['tag']} -- refusing to merge two different gates")
    if d["ladder"] != merged["ladder"]:
        sys.exit(f"gate: {d['tag']} ran a different ladder than {docs[0]['tag']}")

merged["tally"] = {k: sum(d["tally"][k] for d in docs) for k in docs[0]["tally"]}

nvs = {}
for key, how in WORST.items():
    vals = [d["nonvacuity"][key] for d in docs if d["nonvacuity"][key] is not None]
    nvs[key] = how(vals) if vals else None
nvs["bitwise_cells"] = sum(d["nonvacuity"]["bitwise_cells"] for d in docs)
nvs["bitwise_ok"] = all(d["nonvacuity"]["bitwise_ok"] for d in docs)
merged["nonvacuity"] = nvs

gates, by_key = [], {}
for d in docs:
    for g in d["gates"]:
        k = tuple(g[c] for c in GATE_KEY)
        if k in by_key:
            if by_key[k] != g:
                sys.exit(f"gate: hosts disagree on {k}:\n  {by_key[k]}\n  {g}")
            continue
        by_key[k] = g
        gates.append(g)
merged["gates"] = gates

# The extremes are over the UNION of the gates, which is not the same as the
# worse of the two hosts' extremes only when a host ran no gate at all -- so
# recompute them from `gates` rather than combining them, and assert that the
# result is consistent with each host's own.
live = [g for g in gates if not g["withheld"]]
merged["extremes"] = {
    "fitted_order_min": min(g["fitted_order"] for g in live),
    "fitted_order_max": max(g["fitted_order"] for g in live),
    "finest_pair_order_min": min(g["finest_pair_order"] for g in live),
    "finest_pair_order_max": max(g["finest_pair_order"] for g in live),
    "worst_finest_rel": max(g["finest_rel"] for g in live),
    "all_monotone": all(g["monotone"] for g in live),
}
for d in docs:
    e = d["extremes"]
    m = merged["extremes"]
    if e["fitted_order_min"] < m["fitted_order_min"] or \
       e["fitted_order_max"] > m["fitted_order_max"]:
        sys.exit(f"gate: {d['tag']}'s own extremes fall outside the merged "
                 f"ones, so the union lost a gate")
merged["pass"] = all(d["pass"] for d in docs)

(RESULTS / f"gate.{out_tag}.json").write_text(
    json.dumps(merged, indent=2) + "\n")
print(f"wrote results/gate.{out_tag}.json  ({len(gates)} order gates, "
      f"{merged['tally']['checks']} checks, pass={merged['pass']})")
