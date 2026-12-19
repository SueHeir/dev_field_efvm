#!/usr/bin/env python3
"""Compare two architecture legs of bench_sedov_blast, field by field.

    compare_legs.py <leg_a_dir> <leg_b_dir> [--sectors]

For every case present in both legs this prints, per JSON field path, the worst
absolute and relative difference, and then the worst difference restricted to
the three families the goal cares about:

    contours[*].rays / r_min / r_max / asymmetry / r_mean   -- the root-finding extraction
    front_mw.*                                             -- the first-moment extraction
    everything else                                         -- the fields themselves

With `--sectors` it also compares the raw `[sector][shell]` mass and volume
accumulators written by `SEDOV_DUMP_SECTORS`, which is what separates a
difference in the solution field from a difference in which cell landed in
which bin.

Exit status is always 0: this is a measurement, not a gate.
"""
import json
import math
import sys
from pathlib import Path


# Declared volatile: a timing is not a result, and the host/arch strings differ
# by construction. Everything else in the record is compared.
VOLATILE = {"/wall_seconds", "/host", "/arch", "/binning/sector_tie_rule"}


def walk(node, path=""):
    """Yield (path, value) for every leaf under `node`."""
    if isinstance(node, dict):
        for k, v in node.items():
            yield from walk(v, f"{path}/{k}")
    elif isinstance(node, list):
        for i, v in enumerate(node):
            yield from walk(v, f"{path}[{i}]")
    else:
        yield path, node


def family(path):
    if "/contours[" in path:
        return "contour (root-find)"
    if "/front_mw/" in path:
        return "front_mw (first moment)"
    return "field / scalar"


def reldiff(a, b):
    s = max(abs(a), abs(b))
    return abs(a - b) / s if s > 0 else 0.0


def compare_json(fa, fb):
    a, b = json.load(open(fa)), json.load(open(fb))
    la, lb = dict(walk(a)), dict(walk(b))
    only = (set(la) ^ set(lb))
    rows = []
    for p in sorted(set(la) & set(lb)):
        if p in VOLATILE:
            continue
        x, y = la[p], lb[p]
        if isinstance(x, bool) or isinstance(y, bool) or x is None or y is None:
            if x != y:
                rows.append((p, float("nan"), float("nan"), x, y))
            continue
        if isinstance(x, str) or isinstance(y, str):
            continue  # label/host/arch differ by construction
        if not isinstance(x, (int, float)) or not isinstance(y, (int, float)):
            continue
        if isinstance(x, int) and isinstance(y, int):
            if x != y:
                rows.append((p, abs(x - y), reldiff(x, y), x, y))
            continue
        if math.isnan(x) and math.isnan(y):
            continue
        if x != y:
            rows.append((p, abs(x - y), reldiff(x, y), x, y))
    return rows, sorted(only)


def compare_sectors(fa, fb):
    """Compare the raw (sector, shell) accumulators. Returns (keys_differ, rows)."""
    def load(f):
        d = {}
        for line in open(f):
            if line.startswith("#"):
                continue
            si, k, sh, m, v = line.split()
            d[(int(si), int(k), int(sh))] = (float(m), float(v))
        return d
    a, b = load(fa), load(fb)
    keys_differ = sorted(set(a) ^ set(b))
    rows = []
    for key in sorted(set(a) & set(b)):
        for j, what in ((0, "mass"), (1, "volume")):
            x, y = a[key][j], b[key][j]
            if x != y:
                rows.append((f"snap{key[0]}/sector{key[1]}/shell{key[2]}/{what}",
                             abs(x - y), reldiff(x, y), x, y))
    return keys_differ, rows


def report(title, rows, n_total=None):
    print(f"\n### {title}")
    if n_total is not None:
        print(f"compared values: {n_total}")
    print(f"differing values: {len(rows)}")
    if not rows:
        print("worst difference: 0.0 (bit-for-bit identical)")
        return
    by_fam = {}
    for r in rows:
        by_fam.setdefault(family(r[0]), []).append(r)
    print(f"{'family':<26} {'differ':>7} {'worst abs':>12} {'worst rel':>12}  worst path")
    for fam, rs in sorted(by_fam.items()):
        w = max(rs, key=lambda r: (r[1] if r[1] == r[1] else 0.0))
        print(f"{fam:<26} {len(rs):>7} {w[1]:>12.3e} {w[2]:>12.3e}  {w[0]}")
    print("\nworst 12 individual differences:")
    for r in sorted(rows, key=lambda r: -(r[1] if r[1] == r[1] else 0.0))[:12]:
        print(f"  {r[1]:.6e} rel {r[2]:.3e}  {r[0]}   {r[3]!r} vs {r[4]!r}")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    do_sectors = "--sectors" in sys.argv
    da, db = Path(args[0]), Path(args[1])
    cases = sorted(p.stem for p in da.glob("*.json") if (db / p.name).exists())
    print(f"leg A: {da}\nleg B: {db}\ncases: {', '.join(cases)}")
    for c in cases:
        a_json, b_json = da / f"{c}.json", db / f"{c}.json"
        ja, jb = json.load(open(a_json)), json.load(open(b_json))
        n_total = len([k for k in dict(walk(ja)) if k not in VOLATILE])
        rows, only = compare_json(a_json, b_json)
        print(f"\n{'='*72}\ncase {c}: {ja.get('arch')} @ {ja.get('host')}"
              f"  vs  {jb.get('arch')} @ {jb.get('host')}")
        if only:
            print(f"!! field paths present in only one leg: {only[:8]}")
        report(f"{c}: committed record fields", rows, n_total)
        if do_sectors:
            sa, sb = da / f"{c}.sectors", db / f"{c}.sectors"
            if sa.exists() and sb.exists():
                kd, srows = compare_sectors(sa, sb)
                if kd:
                    print(f"\n!! (snapshot,sector,shell) bins present in only one leg: "
                          f"{len(kd)} e.g. {kd[:6]}")
                else:
                    print("\nbinning: identical set of populated (snapshot, sector, shell) bins")
                report(f"{c}: raw (sector, shell) accumulators", srows)


if __name__ == "__main__":
    main()
