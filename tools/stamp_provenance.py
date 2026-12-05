#!/usr/bin/env python3
"""Stamp a benchmark's committed record set with the source that produced it.

A stamp (``examples/bench_<name>/records.provenance.json``) says: *these
committed numbers came from a tree in which `crates/`, `Cargo.toml`,
`Cargo.lock` and this benchmark's own `*.rs` had exactly these git object ids.*
`ci/assert-record-provenance.py` recomputes those ids from the tree in hand and
fails when they have moved, which is the thing that was missing when
`bench_stokes_first`'s predecessor shipped records produced at `8bce9f5` and
merged at `43b1469` with `crates/cfd_solver` reworked in between (that
benchmark's README §7.4).

Why a sidecar file and not a field in `bench.toml` or a row in
`validation/manifest.toml`: stamping must never edit a file somebody else's
change owns. One new file per benchmark directory conflicts with nothing.

Usage
-----
    # stamp one benchmark from the tree as it stands
    tools/stamp_provenance.py stamp bench_stokes_first

    # stamp from the revision the committed records were actually produced at,
    # recovered from history (see --rev auto below). This is the honest way to
    # stamp a record set older than stamping.
    tools/stamp_provenance.py stamp bench_sedov_blast --rev auto

    # every benchmark that has committed records and no stamp
    tools/stamp_provenance.py stamp --all-unstamped --rev auto

    # what history says about where each record set came from
    tools/stamp_provenance.py history

    # drift verdict for one or all stamps (no grace list; that is CI's)
    tools/stamp_provenance.py check

`--rev auto` resolves to the commit whose author wrote the current content of
the benchmark's record files, found with default git history simplification so
that a merge which merely carried the records across is skipped in favour of
the branch commit that wrote them. That distinction is the entire §7.4 defect:
the merge commit's tree is *not* the tree the numbers came from.

`--reproduces` records how much the stamp is worth, and CI reads it:

    verified    somebody rebuilt and reproduced the committed digits from this
                fingerprint. State in --note what was run.
    unverified  the fingerprint is recorded; nobody has re-run the records.
    stale       the records are known NOT to reproduce from the current tree.

Nothing here re-runs a benchmark, re-reads a band, or edits a record. Repairing
a stale record set is a separate job on purpose: a tool that could both detect
and silently "fix" drift would destroy the evidence that there was any.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "examples"))
from _sweeplib import provenance as prov  # noqa: E402


def benches(root: Path) -> list[str]:
    return sorted(p.name for p in (root / "examples").glob("bench_*") if p.is_dir())


def resolve_rev(root: Path, bench: str, rev: str) -> tuple[str, list[str]]:
    """(revision to stamp, record files it covers)."""
    bench_dir = f"examples/{bench}"
    records = prov.record_files(root, bench_dir, "HEAD")
    if rev != "auto":
        return rev, records
    produced = prov.produced_at(root, records)
    if not produced:
        raise prov.ProvenanceError(
            f"{bench}: no committed record files, so --rev auto has nothing to "
            f"resolve. Pass an explicit --rev, or leave this benchmark unstamped.")
    return produced, records


def cmd_stamp(root: Path, args) -> int:
    targets = list(args.bench)
    if args.all_unstamped:
        for b in benches(root):
            if (root / "examples" / b / prov.STAMP_NAME).exists():
                continue
            if not prov.record_files(root, f"examples/{b}", "HEAD"):
                continue
            targets.append(b)
    if not targets:
        print("nothing to stamp", file=sys.stderr)
        return 1
    rc = 0
    for bench in sorted(set(targets)):
        bench_dir = f"examples/{bench}"
        d = root / bench_dir
        if not d.is_dir():
            print(f"error: {bench_dir} is not a directory", file=sys.stderr)
            rc = 1
            continue
        try:
            rev, records = resolve_rev(root, bench, args.rev)
        except prov.ProvenanceError as exc:
            print(f"error: {exc}", file=sys.stderr)
            rc = 1
            continue
        # The records were written at `rev`; their *current* content is what the
        # stamp is about, so fingerprint them from HEAD while fingerprinting the
        # sources from `rev`. If those two disagree the record set was touched
        # after `rev` and `--rev auto` would have found that later commit.
        stamp = prov.write_provenance(
            d / prov.STAMP_NAME, root, bench_dir, rev=rev,
            extra=args.extra, records=records,
            note=args.note, reproduces=args.reproduces)
        print(f"{bench}: stamped at {stamp['short']} "
              f"({len(stamp['fingerprint'])} source paths, "
              f"{len(stamp['records'])} records, {stamp['reproduces']})")
    return rc


def cmd_history(root: Path, args) -> int:
    print(f"{'benchmark':28s} {'recs':>4s}  {'produced':8s} {'landed':8s}  moved since production")
    rc = 0
    for bench in benches(root):
        bench_dir = f"examples/{bench}"
        records = prov.record_files(root, bench_dir, "HEAD")
        if not records:
            print(f"{bench:28s} {0:4d}  {'-':8s} {'-':8s}  (no committed records)")
            continue
        produced = prov.produced_at(root, records)
        landed = prov.landed_at(root, records)
        paths = prov.bench_source_paths(root, bench_dir, rev=produced)
        fp_prod = prov.tree_fingerprint(root, paths, produced)
        fp_head = prov.tree_fingerprint(root, paths, "HEAD")
        fp_land = prov.tree_fingerprint(root, paths, landed)
        moved = sorted(k for k in set(fp_prod) | set(fp_head)
                       if fp_prod.get(k) != fp_head.get(k))
        merge_moved = sorted(k for k in set(fp_prod) | set(fp_land)
                             if fp_prod.get(k) != fp_land.get(k))
        print(f"{bench:28s} {len(records):4d}  "
              f"{prov.git(root, 'rev-parse', '--short', produced):8s} "
              f"{prov.git(root, 'rev-parse', '--short', landed):8s}  "
              f"{', '.join(moved) if moved else 'NOTHING'}")
        if merge_moved:
            print(f"{'':28s} {'':4s}  {'':8s} {'':8s}  "
                  f"...and it already differed at the merge that landed it: "
                  f"{', '.join(merge_moved)}")
    return rc


def cmd_check(root: Path, args) -> int:
    rc = 0
    for bench in args.bench or benches(root):
        p = root / "examples" / bench / prov.STAMP_NAME
        if not p.exists():
            print(f"{bench}: no stamp")
            continue
        try:
            stamp = prov.load_provenance(p)
        except prov.ProvenanceError as exc:
            print(f"{bench}: {exc}")
            rc = 1
            continue
        drift = prov.check_provenance(root, stamp)
        print(f"{bench}: {'DRIFTED' if drift else 'ok'} [{stamp['reproduces']}] — "
              f"{drift.message()}")
        if drift:
            rc = 1
    return rc


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("stamp", help="write or rewrite a benchmark's stamp")
    s.add_argument("bench", nargs="*", help="benchmark directory names")
    s.add_argument("--all-unstamped", action="store_true",
                   help="every bench_* with committed records and no stamp")
    s.add_argument("--rev", default="HEAD",
                   help="revision to fingerprint; 'auto' = where the records "
                        "were produced, from history (default: HEAD)")
    s.add_argument("--extra", action="append", default=[],
                   help="additional repo-relative source path (repeatable), for "
                        "a benchmark that drives a binary outside its directory")
    s.add_argument("--reproduces", default="unverified",
                   choices=("verified", "unverified", "stale"))
    s.add_argument("--note", default="", help="what was run, in one sentence")
    s.set_defaults(fn=cmd_stamp)

    s = sub.add_parser("history", help="where each committed record set came from")
    s.set_defaults(fn=cmd_history)

    s = sub.add_parser("check", help="drift verdict per stamp (CI applies grace)")
    s.add_argument("bench", nargs="*")
    s.set_defaults(fn=cmd_check)

    args = ap.parse_args(argv)
    root = prov.repo_root(Path.cwd())
    return args.fn(root, args)


if __name__ == "__main__":
    sys.exit(main())
