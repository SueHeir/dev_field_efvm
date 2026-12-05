#!/usr/bin/env python3
"""Compare a re-produced record set against the committed one, field by field.

`tools/audit_record_provenance.sh` rebuilds a benchmark at two revisions and
leaves what it produced under `WORKDIR/produced/<short-rev>/<bench>/`. This
script turns those two directories into the number the provenance gate cannot
give: *by how much* the committed digits moved.

The method is `examples/bench_stokes_first` README section 7.4's, generalised:

    leg A   produced at the revision the committed records came from. If leg A
            is bit-for-bit identical to the committed records, then the
            committed digits are reproducible from their own tree on this host,
            so leg B's differences are the source change and not the machine.
    leg B   produced at today's tree on the SAME host. Differences here are the
            staleness, and the largest relative difference is its magnitude.

Leg A is what makes the verdict mean anything. Without it, "today's build
differs from the committed records" is equally well explained by "those records
came off a different machine", which for this repository is often true -- every
`bench_stokes_first` number came off an Apple-silicon Mac.

What counts as a difference
---------------------------
Numbers, compared as numbers (so `1.0` and `1` are equal, and a reformatted
float is not a finding), plus strings and structure. Deliberately ignored:
`IGNORE_KEYS` -- the host name, the architecture, the rustc version and the
wall-clock seconds. Those differ between any two runs on any two machines and
have nothing to do with whether the physics digits moved. Everything else is
compared, including run configuration such as `max_secs`: if a case's inputs
differ between legs then the legs are not comparable and that is itself worth
seeing, not hiding.

CSV records have no keys, so timing columns are dropped by *column name*
(`IGNORE_COLUMNS`) and the dropped names are printed with every comparison.

`--bitwise` additionally reports whole-file sha256 identity, which is the
strictest statement and the one section 7.4 quotes ("0 of 192 cells differ").

Usage
-----
    tools/compare_audit_records.py --bench bench_sedov_blast \
        --committed examples/bench_sedov_blast/out \
        --leg-a audit_work/produced/8953c30/bench_sedov_blast \
        --leg-b audit_work/produced/<head>/bench_sedov_blast

Exit 0 always for a successful comparison: this is a report, not a gate. Exit 2
if a directory is missing, so an absent leg is never read as agreement.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

#: Fields that differ between any two runs and say nothing about the digits.
IGNORE_KEYS = frozenset({
    "host", "hostname", "arch", "rustc", "cargo", "target_triple",
    "wall_s", "wall_secs", "wall_seconds", "elapsed_s", "elapsed_seconds",
    "timestamp", "date", "generated", "commit", "short", "hosts_new",
    "hosts_old", "run_host", "machine", "os", "platform",
})

#: Below this relative difference, two runs agree to f64 round-off and the
#: difference is the machine (FMA contraction, libm, core count), not the
#: solver. Section 7.4's leg A was byte-identical because it ran on the host the
#: records came from; an audit leg that crosses architectures cannot be, and
#: calling that "does not reproduce" would discard a usable leg A.
ROUNDOFF_TOL = 1e-12

#: CSV *column* names that are a wall-clock timing or a host identity. A CSV
#: has no keys, so `IGNORE_KEYS` cannot reach into one; without this list a
#: `secs` column makes every run disagree with every other run by O(0.1) and
#: the comparison says "material" when nothing numerical moved.
#:
#: Kept deliberately short, and every ignored column is PRINTED with the
#: comparison. An ignore list is the one place in this tool where a careless
#: addition silently weakens the check, so a reader must be able to see what
#: was dropped without reading the source. `steps`, `reached` and every
#: observable stay compared: a step count that moves is a real finding.
IGNORE_COLUMNS = frozenset({
    "secs", "seconds", "wall", "wall_s", "wall_secs", "wall_seconds",
    "us_per_step", "steps_per_s", "cpu_s", "elapsed_s", "elapsed_seconds",
    "host", "hostname", "arch", "timestamp", "date",
})


#: Record fields that name the PLATFORM a record was produced on. These are in
#: `IGNORE_KEYS` -- they must not count as a moved digit -- but ignoring them
#: entirely was a mistake: the audit's own architecture rule says leg A has to
#: run on the architecture the record declares, and the only way to check that
#: rule was obeyed is to read these fields and compare them.
PLATFORM_KEYS = frozenset({"arch", "target", "target_triple", "host",
                           "hostname", "machine", "platform"})

#: Record fields that say the run STOPPED SOMEWHERE ELSE. A benchmark with a
#: wall-clock cap does not run the same number of steps on two machines: it
#: runs for the same number of SECONDS. When `stop_reason` differs between the
#: committed record and a leg, the two did not solve the same problem, and
#: every digit downstream is incomparable -- not stale, not wrong, incomparable.
#:
#: `bench_billig_standoff` is why this exists. Its committed records stopped
#: `plateau` on an Apple-silicon Mac; an x86_64 leg A of the same cases at the
#: same revision stopped `wall_cap` after a quarter of the steps, and the
#: comparison reported 2487 of 15494 values differing, worst 1.0 -- which this
#: tool then described as "something in this benchmark is not deterministic".
#: That conclusion was false and would have been published as a defect.
STOP_KEYS = frozenset({"stop_reason", "stopped", "stop", "steps_done",
                       "steps", "reached", "steady"})


def declared(path: Path, keys: frozenset[str]) -> dict[str, set[str]]:
    """Values a record file declares for `keys`, however it is formatted.

    JSON is walked recursively. A CSV is read two ways, because the benchmarks
    here use both: `# host=... target=... stop_reason=...` comment lines, and
    ordinary named columns. Returns a set per key, because one file can carry
    several cases.
    """
    found: dict[str, set[str]] = {}

    def add(k: str, v) -> None:
        if v is None:
            return
        found.setdefault(k.strip().lower(), set()).add(str(v))

    text = path.read_text(errors="replace")
    if path.suffix == ".json":
        try:
            def rec(o):
                if isinstance(o, dict):
                    for k, v in o.items():
                        if k.lower() in keys and not isinstance(v, (dict, list)):
                            add(k, v)
                        else:
                            rec(v)
                elif isinstance(o, list):
                    for x in o:
                        rec(x)
            rec(json.loads(text))
            return found
        except json.JSONDecodeError:
            pass
    if path.suffix in (".csv", ".tsv"):
        for line in text.splitlines():
            if line.lstrip().startswith("#"):
                for tok in line.lstrip("# 	").split():
                    if "=" in tok:
                        k, _, v = tok.partition("=")
                        if k.lower() in keys:
                            add(k, v)
        rows = list(csv.reader(text.splitlines()))
        head = header_of(rows)
        cols = {j: n for j, n in enumerate(head) if n in keys}
        if cols:
            for row in rows[1:]:
                for j, n in cols.items():
                    if j < len(row):
                        add(n, row[j])
    return found


def comparability(committed: dict[str, Path], have: dict[str, Path],
                  shared: list[str]) -> tuple[list[str], list[str]]:
    """Platform and stop-point mismatches between a leg and the committed set.

    Returned, never raised: this is a report. But the verdict must refuse to
    call a stop-point mismatch a defect, because it is not one.
    """
    plat: list[str] = []
    stop: list[str] = []
    for name in shared:
        for keys, bucket in ((PLATFORM_KEYS, plat), (STOP_KEYS, stop)):
            dc = declared(committed[name], keys)
            dl = declared(have[name], keys)
            for k in sorted(set(dc) & set(dl)):
                if dc[k] != dl[k]:
                    bucket.append(f"{name}: {k} = "
                                  f"{','.join(sorted(dc[k]))} (committed) vs "
                                  f"{','.join(sorted(dl[k]))} (leg)")
    return plat, stop


def classify(differing: int, worst: float, structural: int = 0) -> str:
    """Name the kind of disagreement, which is not the same as its size.

    `structural` counts keys present on one side only and length mismatches.
    Those are *schema* changes -- a new diagnostic field added to a record --
    and calling them "round-off" would be wrong in a way that matters: the
    digits are identical, the record just carries a field it did not before.
    Lumping that in with a numeric difference is how a reviewer ends up
    re-running a benchmark that never needed it.
    """
    if differing == 0:
        return "exact"
    if differing == structural:
        return "schema"
    if worst <= ROUNDOFF_TOL:
        return "roundoff"
    return "material"


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def relerr(a: float, b: float) -> float:
    """Relative difference of `a` from reference `b`; 0 when both are equal."""
    if a == b:
        return 0.0
    if math.isnan(a) and math.isnan(b):
        return 0.0
    d = abs(a - b)
    scale = max(abs(a), abs(b))
    return d / scale if scale else 0.0


class Diff:
    """Accumulated per-file comparison."""

    def __init__(self) -> None:
        self.leaves = 0          # numeric/scalar leaves compared
        self.differing = 0       # leaves that differ at all
        self.worst = 0.0         # largest relative difference seen
        self.worst_at = ""       # where that was
        self.structural: list[str] = []   # keys present on one side only
        self.ignored: set[str] = set()    # columns dropped as timing/host

    def note(self, path: str, a, b) -> None:
        self.leaves += 1
        if isinstance(a, bool) or isinstance(b, bool) or \
           not isinstance(a, (int, float)) or not isinstance(b, (int, float)):
            if a != b:
                self.differing += 1
                self.structural.append(f"{path}: {a!r} vs {b!r}")
            return
        x, y = float(a), float(b)
        # NaN != NaN in IEEE 754, so the `x != y` test below reports two
        # identical NaNs as a difference. For a benchmark whose committed
        # record legitimately CONTAINS NaN -- bench_carbuncle's MUSCL cylinder
        # cases diverge, which is the finding that benchmark exists to record
        # -- that produced 9486 phantom differences out of 86370 values at a
        # worst relative difference of exactly 0.0, which reads to any reviewer
        # as a defect. Two NaNs in the same slot are the same record.
        if math.isnan(x) and math.isnan(y):
            return
        r = relerr(x, y)
        if r != 0.0 or x != y:
            self.differing += 1
            if r > self.worst:
                self.worst, self.worst_at = r, path


def walk(a, b, d: Diff, path: str = "") -> None:
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k in IGNORE_KEYS:
                continue
            if k not in a or k not in b:
                d.structural.append(
                    f"{path}/{k}: {'absent in leg' if k not in a else 'absent in committed'}")
                d.differing += 1
                continue
            walk(a[k], b[k], d, f"{path}/{k}")
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            d.structural.append(f"{path}: length {len(a)} vs {len(b)}")
            d.differing += 1
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, d, f"{path}[{i}]")
    else:
        d.note(path or "/", a, b)


def header_of(rows: list[list[str]]) -> list[str]:
    """The first row, if it is a header rather than data.

    A row is a header when no cell in it parses as a float. Guessing wrong in
    the other direction would be the dangerous one -- it would let a numeric
    first row name the ignored columns -- so the test is on the whole row.
    """
    if not rows:
        return []
    for cell in rows[0]:
        try:
            float(cell)
        except ValueError:
            continue
        return []
    return [c.strip().lower() for c in rows[0]]


def compare_csv(pa: Path, pb: Path, d: Diff) -> None:
    ra = list(csv.reader(pa.read_text().splitlines()))
    rb = list(csv.reader(pb.read_text().splitlines()))
    if len(ra) != len(rb):
        d.structural.append(f"row count {len(ra)} vs {len(rb)}")
        d.differing += 1
    # Both headers must agree on which columns to drop; if they disagree the
    # schema changed, which the column loop below reports on its own.
    head_a, head_b = header_of(ra), header_of(rb)
    skip = {j for j, name in enumerate(head_a)
            if name in IGNORE_COLUMNS and j < len(head_b) and head_b[j] == name}
    for j in sorted(skip):
        d.ignored.add(head_a[j])
    for i, (rowa, rowb) in enumerate(zip(ra, rb)):
        if len(rowa) != len(rowb):
            d.structural.append(f"row {i}: {len(rowa)} vs {len(rowb)} columns")
            d.differing += 1
        for j, (ca, cb) in enumerate(zip(rowa, rowb)):
            if j in skip:
                continue
            col = head_a[j] if j < len(head_a) else f"col{j}"
            try:
                walk(float(ca), float(cb), d, f"row{i}/{col}")
            except ValueError:
                d.note(f"row{i}/{col}", ca, cb)


def compare_file(pa: Path, pb: Path) -> Diff:
    d = Diff()
    if pa.suffix == ".json":
        try:
            walk(json.loads(pa.read_text()), json.loads(pb.read_text()), d)
            return d
        except json.JSONDecodeError:
            pass
    if pa.suffix in (".csv", ".tsv"):
        compare_csv(pa, pb, d)
        return d
    # Unknown format: byte comparison only.
    d.leaves = 1
    if pa.read_bytes() != pb.read_bytes():
        d.differing = 1
        d.structural.append("bytes differ (format not parsed)")
    return d


def index(root: Path) -> dict[str, Path]:
    """Record files under `root`, keyed by filename (legs use flat layouts)."""
    out: dict[str, Path] = {}
    for p in sorted(root.rglob("*")):
        if p.is_file() and p.suffix in (".json", ".csv", ".tsv", ".dat") \
                and p.name != "records.provenance.json":
            out.setdefault(p.name, p)
    return out


def report_leg(label: str, committed: dict[str, Path], leg: Path,
               bitwise: bool) -> dict:
    print(f"\n{'=' * 78}\n{label}: {leg}\n{'=' * 78}")
    if not leg.is_dir():
        print("  MISSING — this leg did not run; no comparison is possible.")
        return {"ran": False}
    have = index(leg)
    shared = sorted(set(committed) & set(have))
    if not shared:
        print(f"  no record filenames in common "
              f"(committed: {len(committed)}, produced: {len(have)})")
        return {"ran": True, "files": 0}
    plat, stop = comparability(committed, have, shared)
    if plat:
        print(f"  PLATFORM: this leg declares a different platform than the "
              f"committed records, in {len(plat)} record(s):")
        for m in plat[:4]:
            print(f"    ~ {m}")
        if any(m.split(": ", 1)[1].split(" =")[0] in ("arch", "target",
                                                        "target_triple")
               for m in plat):
            print("    (a cross-ARCHITECTURE leg cannot be bit-exact; see the "
                  "architecture rule in the audit document)")
        else:
            print("    (same architecture, different machine: this leg can "
                  "still be bit-exact, and an agreement here is evidence the "
                  "record set is host-to-host reproducible)")
    if stop:
        print(f"  NOT COMPARABLE: this leg STOPPED SOMEWHERE ELSE than the "
              f"committed records, in {len(stop)} record(s):")
        for m in stop[:4]:
            print(f"    ! {m}")
        print("    (a wall-clock-capped case runs for the same seconds, not "
              "the same steps; the digits below are not a drift measurement)")
    print(f"{'record':34s} {'leaves':>7s} {'differ':>7s} {'worst rel':>11s}  identical")
    tot = dif = nstruct = 0
    worst = 0.0
    worst_at = ""
    identical_files = 0
    ignored: set[str] = set()
    for name in shared:
        d = compare_file(have[name], committed[name])
        same_bytes = (sha256(have[name]) == sha256(committed[name])) if bitwise else None
        identical_files += 1 if same_bytes else 0
        tot += d.leaves
        dif += d.differing
        nstruct += len(d.structural)
        ignored |= d.ignored
        if d.worst > worst:
            worst, worst_at = d.worst, f"{name}{d.worst_at}"
        print(f"{name:34s} {d.leaves:7d} {d.differing:7d} "
              f"{d.worst:11.3e}  {'yes' if same_bytes else 'no'}")
        for s in d.structural[:3]:
            print(f"    ! {s}")
    print(f"{'-' * 78}\n{'TOTAL':34s} {tot:7d} {dif:7d} {worst:11.3e}  "
          f"{identical_files}/{len(shared)} files byte-identical")
    if worst_at:
        print(f"  worst at: {worst_at}")
    if ignored:
        print(f"  columns NOT compared (timing/host): "
              f"{', '.join(sorted(ignored))}")
    verdict = classify(dif, worst, nstruct)
    print(f"  agreement: {verdict.upper()} "
          f"(round-off threshold {ROUNDOFF_TOL:.0e}"
          f"{f'; {nstruct} schema-only difference(s)' if nstruct else ''})")
    return {"ran": True, "files": len(shared), "leaves": tot, "differing": dif,
            "worst": worst, "worst_at": worst_at, "class": verdict,
            "structural": nstruct,
            "ignored_columns": sorted(ignored),
            "byte_identical": identical_files,
            "platform_mismatch": plat,
            "stop_mismatch": stop}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", required=True)
    ap.add_argument("--committed", required=True, type=Path)
    ap.add_argument("--leg-a", type=Path, help="produced at the records' own revision")
    ap.add_argument("--leg-b", type=Path, help="produced at today's tree")
    ap.add_argument("--bitwise", action="store_true", default=True)
    ap.add_argument("--json-out", type=Path)
    #: Compare only the record files whose names contain one of these strings.
    #:
    #: This is NOT a way to drop an inconvenient case, and the printed subset
    #: line exists so that nobody can use it as one. It is how a leg reports
    #: the part of a record set it can legitimately speak for, which some record
    #: sets force on an auditor:
    #:
    #:   * `bench_sedov_blast/out` mixes seven x86_64 cases with six aarch64
    #:     ones in ONE directory, so no single host may compare all thirteen;
    #:   * `bench_billig_standoff` has four cases that stop at a residual
    #:     `plateau` -- reproducible anywhere -- and one that stops at a
    #:     WALL CLOCK, which is reproducible nowhere but the original machine.
    #:     Without a subset, that one case short-circuits the whole benchmark to
    #:     NOT COMPARABLE and the four reproducible ones go unmeasured, which is
    #:     exactly what happened in this audit's first two passes.
    #:
    #: Every verdict printed under a subset names the subset, and the cases left
    #: out are WITHHELD -- a real verdict about the cases it names, and silence
    #: about the ones it does not.
    ap.add_argument("--cases", nargs="+", metavar="SUBSTR",
                    help="only compare record files whose name contains one of "
                         "these (the rest are WITHHELD, and the subset is "
                         "printed with every verdict)")
    args = ap.parse_args(argv)

    if not args.committed.is_dir():
        print(f"error: {args.committed} is not a directory", file=sys.stderr)
        return 2
    committed = index(args.committed)
    print(f"{args.bench}: {len(committed)} committed record file(s) in {args.committed}")

    out = {"bench": args.bench, "committed_files": len(committed)}
    if args.cases:
        kept = {n: p for n, p in committed.items()
                if any(c in n for c in args.cases)}
        withheld = sorted(set(committed) - set(kept))
        if not kept:
            print(f"error: --cases {args.cases} matches none of the "
                  f"{len(committed)} committed record files", file=sys.stderr)
            return 2
        print(f"  SUBSET: comparing {len(kept)} of {len(committed)} committed "
              f"record file(s), selected by {args.cases}")
        print(f"  WITHHELD ({len(withheld)} file(s)): "
              f"{', '.join(withheld) if withheld else 'none'}")
        committed = kept
        out["subset"] = sorted(kept)
        out["withheld"] = withheld
    if args.leg_a:
        out["leg_a"] = report_leg("LEG A (records' own revision)", committed,
                                  args.leg_a, args.bitwise)
    if args.leg_b:
        out["leg_b"] = report_leg("LEG B (today's tree)", committed,
                                  args.leg_b, args.bitwise)

    a, b = out.get("leg_a", {}), out.get("leg_b", {})
    scope = (f" — SUBSET of {len(out['subset'])} record file(s), "
             f"{len(out['withheld'])} WITHHELD" if args.cases else "")
    print(f"\n{'=' * 78}\nVERDICT for {args.bench}{scope}\n{'=' * 78}")

    # A leg that stopped somewhere else did not solve the same problem, and no
    # verdict below is valid for it. This is checked FIRST and short-circuits,
    # because the alternative -- letting the numeric comparison speak -- is
    # exactly how this tool once described a wall-clock cap as
    # non-determinism in bench_billig_standoff.
    blocked = [(n, leg["stop_mismatch"]) for n, leg in (("A", a), ("B", b))
               if leg.get("ran") and leg.get("stop_mismatch")]
    if blocked:
        for n, ms in blocked:
            print(f"  NOT COMPARABLE — leg {n} stopped somewhere else than the "
                  f"committed records ({len(ms)} record(s), e.g. {ms[0]}).")
        print("  No staleness verdict is possible for this benchmark from these "
              "legs. The cases are capped by WALL CLOCK, so a slower or faster\n"
              "  host runs a different number of steps and the digits are "
              "incomparable by construction -- not stale, not wrong, "
              "incomparable.\n"
              "  To get a verdict: run the leg on the host the record declares, "
              "or re-run both legs to a step count rather than a time cap.")
        out["verdict"] = "not_comparable"
        if args.json_out:
            args.json_out.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
        return 0

    if a.get("ran") and b.get("ran") and a.get("files") and b.get("files"):
        ca, cb = a.get("class"), b.get("class")
        if ca in ("exact", "roundoff", "schema") and cb == "material":
            how = ("byte-identical" if ca == "exact" else
                   f"equal to round-off (worst {a['worst']:.2e})")
            print(f"  STALE. Leg A reproduces the committed records — {how}, "
                  f"{a['byte_identical']}/{a['files']} files byte-identical — so "
                  f"these digits ARE reproducible from their own tree, and the\n"
                  f"  machine is not the explanation. Leg B, same host, differs "
                  f"in {b['differing']} of {b['leaves']} compared values, worst "
                  f"relative difference {b['worst']:.3e} at {b['worst_at']}.\n"
                  f"  The committed numbers are NOT what today's tree produces. "
                  f"Magnitude of the staleness: {b['worst']:.3e} relative.")
        elif ca == "material":
            print(f"  INCONCLUSIVE. Leg A does not reproduce the committed "
                  f"records ({a['differing']} of {a['leaves']} values differ, "
                  f"worst {a['worst']:.3e} — above the {ROUNDOFF_TOL:.0e} "
                  f"round-off threshold).\n  Either the records did not come from "
                  f"this host, or the case list is not the one that produced "
                  f"them. Leg B's differences cannot be attributed to the source "
                  f"change, so this benchmark needs a leg A on its own platform.")
        elif cb in ("exact", "roundoff", "schema"):
            extra = ""
            if cb == "schema":
                extra = (f"\n  Leg B's only differences are {b['structural']} "
                         f"schema change(s) -- a field present on one side and "
                         f"not the other, with every compared value identical. "
                         f"The record format grew; the physics did not move.")
            print(f"  REPRODUCES. Both legs agree with the committed records "
                  f"(leg A {ca}, leg B {cb}, worst numeric difference "
                  f"{b['worst']:.2e}): the source drift the fingerprint reports "
                  f"does NOT move these digits.{extra}\n"
                  f"  This benchmark does not need re-running. Re-cut its stamp "
                  f"at HEAD with --reproduces verified and drop it from GRACE.")
    elif a.get("ran") and a.get("files") and not b.get("ran"):
        # Leg A alone is a real, quotable result: it says whether the committed
        # records are reproducible from the tree that made them at all. That is
        # a precondition for blaming any later difference on a source change,
        # and when it FAILS it is a worse finding than staleness -- the records
        # are not reproducible from their own revision, so something in the
        # benchmark is not deterministic.
        ca = a.get("class")
        if ca in ("exact", "roundoff", "schema"):
            print(f"  LEG A ONLY — committed records ARE reproducible from "
                  f"their own revision ({ca}, {a['differing']} of {a['leaves']} "
                  f"values differ, worst {a['worst']:.2e}).\n"
                  f"  This establishes the precondition and nothing more: with "
                  f"no leg B at today's tree on this host, whether the digits "
                  f"have since MOVED is not measured here. WITHHELD, not passed.")
        elif a.get("platform_mismatch"):
            # Do NOT call this a failure. The leg crossed platforms, which the
            # audit has MEASURED to produce differences eight orders above the
            # round-off threshold with no source change at all
            # (bench_local_time_stepping: 52179 of 338772 values, 1.72e-04).
            print(f"  LEG A CROSSED PLATFORMS — {a['differing']} of "
                  f"{a['leaves']} values differ, worst {a['worst']:.3e} at "
                  f"{a['worst_at']}, but this leg ran on a different platform "
                  f"than the committed records declare:\n"
                  f"    {a['platform_mismatch'][0]}\n"
                  f"  That difference is not attributable to the source. "
                  f"WITHHELD: re-run leg A on the platform the record names.")
        else:
            print(f"  LEG A FAILS — the committed records are NOT reproducible "
                  f"from the revision that produced them: {a['differing']} of "
                  f"{a['leaves']} values differ, worst {a['worst']:.3e} at "
                  f"{a['worst_at']}.\n  This is a stronger finding than "
                  f"staleness. Re-running the same cases on the same "
                  f"architecture from the same source did not return the "
                  f"committed digits, so something in this benchmark is not "
                  f"deterministic, and the record set cannot be used to detect "
                  f"drift until that is explained.")
    else:
        print("  INCOMPLETE — at least one leg did not produce comparable records.")

    if args.json_out:
        args.json_out.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
