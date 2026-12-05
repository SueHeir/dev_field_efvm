#!/usr/bin/env python3
"""Old-against-new comparison of two `bench_stokes_first` record sets.

Answers two questions the re-run of README §7.5 has to answer, and keeps them
apart because they have different answers:

1. **Which recorded digits moved, and by how much?** Every numeric leaf of every
   case record is walked and paired by path. The relative difference is
   classified at `ROUNDOFF` (`1e-12`), the same threshold README §4.2 uses for
   the self-convergence floor and the repository's record audit uses to separate
   round-off from a real change. Fields that describe the *run* rather than the
   *physics* -- host, arch, target, os, profile, wall clock, the wall-clock cap
   -- are listed separately and never counted as a moved digit.

2. **Which gated verdicts moved?** Rather than retyping a fit, this imports
   `sweep.py` and runs its three gate functions over each record set in turn,
   with the bands exactly as that file declares them. So the old column is the
   old records scored by today's rule, and the new column is the new records
   scored by the same rule -- which is the only comparison in which a change of
   verdict means something about the numbers rather than about the rule.

Usage:
    python3 examples/bench_stokes_first/compare_rerun.py \\
        --old examples/bench_stokes_first/out/prev_824bd57 \\
        --new examples/bench_stokes_first/out/json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from pathlib import Path

CASE = Path(__file__).resolve().parent

ROUNDOFF = 1e-12

# Fields that describe the run, not the result. A difference here is reported,
# but it is provenance, not a moved digit.
PROVENANCE_KEYS = {"host", "arch", "target", "os", "profile",
                   "wall_seconds", "max_secs"}


def load_sweep():
    spec = importlib.util.spec_from_file_location("stokes_sweep", CASE / "sweep.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def walk(obj, path="", out=None, prov=None):
    """Flatten a record into {path: number} plus {path: provenance value}."""
    out = {} if out is None else out
    prov = {} if prov is None else prov
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in PROVENANCE_KEYS:
                prov[f"{path}{k}"] = v
            else:
                walk(v, f"{path}{k}.", out, prov)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            walk(v, f"{path}[{i}].", out, prov)
    elif isinstance(obj, bool):
        prov[path.rstrip(".")] = obj
    elif isinstance(obj, (int, float)):
        out[path.rstrip(".")] = float(obj)
    elif isinstance(obj, str):
        prov[path.rstrip(".")] = obj
    return out, prov


def reldiff(a: float, b: float) -> float:
    if a == b:
        return 0.0
    if math.isnan(a) or math.isnan(b):
        return float("inf")
    den = max(abs(a), abs(b))
    return abs(a - b) / den if den > 0 else 0.0


def census(old_dir: Path, new_dir: Path) -> dict:
    cases = sorted(p.name for p in new_dir.glob("*.json")
                   if p.name != "provenance.json")
    rows, worst, prov_moves = [], [], []
    tot = tot_diff = tot_round = tot_mat = 0
    for name in cases:
        po, pn = old_dir / name, new_dir / name
        if not po.exists():
            rows.append((name, None, None, None, None, "NEW FILE"))
            continue
        o, op = walk(json.loads(po.read_text()))
        n, np_ = walk(json.loads(pn.read_text()))
        shared = sorted(set(o) & set(n))
        n_diff = n_round = n_mat = 0
        case_worst = (0.0, "")
        for k in shared:
            r = reldiff(o[k], n[k])
            if r == 0.0:
                continue
            n_diff += 1
            if r <= ROUNDOFF:
                n_round += 1
            else:
                n_mat += 1
            if r > case_worst[0]:
                case_worst = (r, k)
            worst.append((r, name, k, o[k], n[k]))
        rows.append((name, len(shared), n_diff, n_round, n_mat,
                     f"{case_worst[0]:.3e} at {case_worst[1]}" if n_diff else "-"))
        tot += len(shared)
        tot_diff += n_diff
        tot_round += n_round
        tot_mat += n_mat
        for k in sorted(set(op) | set(np_)):
            if op.get(k) != np_.get(k):
                prov_moves.append((name, k, op.get(k), np_.get(k)))
        only_o = sorted(set(o) - set(n))
        only_n = sorted(set(n) - set(o))
        if only_o or only_n:
            rows[-1] = rows[-1][:5] + (rows[-1][5] + f"  [keys only old: {len(only_o)}, only new: {len(only_n)}]",)
    worst.sort(reverse=True)
    return dict(rows=rows, worst=worst, prov=prov_moves,
                tot=tot, tot_diff=tot_diff, tot_round=tot_round, tot_mat=tot_mat)


def score(sweep, json_dir: Path) -> dict:
    """Run sweep.py's three gates over `json_dir` with its own bands."""
    sweep.JSON_DIR = json_dir
    rep = sweep.Report()
    space = sweep.gate_space(rep)
    time_ = sweep.gate_time(rep)
    thick = sweep.gate_thickness(rep)
    if rep.fails:
        verdict = f"FAIL ({len(rep.fails)})"
    elif rep.withheld:
        verdict = f"WITHHELD ({len(rep.withheld)})"
    else:
        verdict = "PASS"
    n_checks = sum(1 for l in rep.lines if l.lstrip().startswith("[PASS]")
                   or l.lstrip().startswith("[FAIL]"))
    n_pass = sum(1 for l in rep.lines if l.lstrip().startswith("[PASS]"))
    return dict(space=space, time=time_, thick=thick, rep=rep,
                verdict=verdict, n_checks=n_checks, n_pass=n_pass)


def fmt(x, spec=".4e"):
    return "-" if x is None else format(x, spec)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", default=str(CASE / "out" / "prev_824bd57"))
    ap.add_argument("--new", default=str(CASE / "out" / "json"))
    args = ap.parse_args()
    old_dir, new_dir = Path(args.old), Path(args.new)

    sweep = load_sweep()

    print("=" * 78)
    print("bench_stokes_first — old against new, every digit that moves")
    print("=" * 78)
    print(f"old: {old_dir}")
    print(f"new: {new_dir}")
    for d, tag in ((old_dir, "old"), (new_dir, "new")):
        p = d / "provenance.json"
        if p.exists():
            pr = json.loads(p.read_text())
            print(f"  {tag} produced at {pr.get('short', '?')}"
                  f"{' (DIRTY)' if pr.get('dirty') else ''}, "
                  f"crates oid {pr.get('fingerprint', {}).get('crates', '?')[:10]}")
    print()

    c = census(old_dir, new_dir)
    print("--- 1. value census, per case record "
          f"(round-off threshold {ROUNDOFF:.0e} relative) ---")
    print(f"{'record':<24} {'values':>7} {'differ':>7} {'round-off':>10} "
          f"{'material':>9}  worst")
    for name, nv, nd, nr, nm, w in c["rows"]:
        print(f"{name:<24} {fmt(nv, 'd') if nv is not None else '-':>7} "
              f"{fmt(nd, 'd') if nd is not None else '-':>7} "
              f"{fmt(nr, 'd') if nr is not None else '-':>10} "
              f"{fmt(nm, 'd') if nm is not None else '-':>9}  {w}")
    print(f"{'TOTAL':<24} {c['tot']:>7} {c['tot_diff']:>7} "
          f"{c['tot_round']:>10} {c['tot_mat']:>9}")
    print()

    print("--- 2. the 25 largest relative moves ---")
    print(f"{'rel.diff':>10}  {'record':<24} {'path':<34} {'old':>14} {'new':>14}")
    for r, name, k, a, b in c["worst"][:25]:
        print(f"{r:>10.3e}  {name:<24} {k:<34} {a:>14.6e} {b:>14.6e}")
    if not c["worst"]:
        print("  (none — every compared value is bit-identical)")
    print()

    print("--- 3. provenance / non-physics fields that moved ---")
    for name, k, a, b in c["prov"]:
        print(f"  {name:<24} {k:<20} {a!r} -> {b!r}")
    if not c["prov"]:
        print("  (none)")
    print()

    print("--- 4. gated verdicts, both record sets scored by today's sweep.py ---")
    old = score(sweep, old_dir)
    new = score(sweep, new_dir)
    print(f"{'quantity':<46} {'old':>14} {'new':>14}")

    def row(label, a, b, spec=".4f"):
        print(f"{label:<46} {fmt(a, spec):>14} {fmt(b, spec):>14}")

    for i in range(3):
        t = new["space"]["times"][i] if new["space"] else old["space"]["times"][i]
        row(f"gate 1 spatial order @ t={t:.1e}",
            old["space"]["orders"].get(i) if old["space"] else None,
            new["space"]["orders"].get(i) if new["space"] else None)
    for i, ny in enumerate(sweep.SPACE_NY):
        for j in range(3):
            row(f"  L2 rel, ny={ny} @ sample {j}",
                old["space"]["l2"][j][i] if old["space"] else None,
                new["space"]["l2"][j][i] if new["space"] else None, ".4e")
    for i, t in enumerate(new["time"].get("times", []) or old["time"].get("times", [])):
        ko = old["time"]
        kn = new["time"]
        row(f"gate 2 rungs kept @ t={t:.1e}",
            ko.get("n_keep", [None] * 3)[i] if ko.get("n_keep") else None,
            kn.get("n_keep", [None] * 3)[i] if kn.get("n_keep") else None, "d")
        for j in range(5):
            row(f"  d_{j + 1} = ||u_k-u_k+1||/U @ t={t:.1e}",
                ko["diff"][i][j] if ko.get("diff") else None,
                kn["diff"][i][j] if kn.get("diff") else None, ".4e")
    if old["thick"] or new["thick"]:
        row("gate 3 theta(t) exponent",
            old["thick"]["run"]["theta_t_exponent"] if old["thick"] else None,
            new["thick"]["run"]["theta_t_exponent"] if new["thick"] else None, ".6f")
        row("gate 3 worst |theta/theta_exact - 1|",
            max(abs(s["theta_ratio"] - 1.0) for s in old["thick"]["run"]["samples"])
            if old["thick"] else None,
            max(abs(s["theta_ratio"] - 1.0) for s in new["thick"]["run"]["samples"])
            if new["thick"] else None, ".4e")
    print()
    print(f"{'gated checks passed':<46} "
          f"{str(old['n_pass']) + '/' + str(old['n_checks']):>14} "
          f"{str(new['n_pass']) + '/' + str(new['n_checks']):>14}")
    print(f"{'VERDICT':<46} {old['verdict']:>14} {new['verdict']:>14}")
    print()
    print("--- 5. the new record set's own verdict table ---")
    for line in new["rep"].lines:
        print(line)
    for f in new["rep"].fails:
        print(f"  FAILED: {f}")
    for w in new["rep"].withheld:
        print(f"  WITHHELD: {w}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
