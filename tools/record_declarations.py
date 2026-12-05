#!/usr/bin/env python3
"""Census: what does each committed record set DECLARE about where it came from?

The single most load-bearing rule in
`docs/RECORD-PROVENANCE-AUDIT-2026-12-05.md` is *rebuild leg A on the
architecture the record itself declares*. Three of that audit's four wrong
verdicts came from breaking it, and it can only be obeyed if someone reads the
fields. This script reads them, for every committed record in the repository, and
prints one row per benchmark:

* the architectures its records declare, **with a count per architecture**, so a
  record set that mixes two of them is visible as a mix rather than as whichever
  value the first file happened to carry;
* the hosts, likewise;
* the stop reasons, because a record that stopped on a wall clock is not
  reproducible by anyone who does not have the original machine;
* how many of its record files declare *nothing at all*, which is the gap the
  `cfd-efvm-records-declare-host-and-arch` followup exists to close.

It measures nothing and runs nothing: it is a reader of committed files, and its
whole purpose is that the audit's architecture rule should be checkable instead
of inferred. `bench_sedov_blast` is why it exists -- its thirteen committed
cases sit in ONE directory and split seven x86_64 to six aarch64 across two
different Macs, so **no single host can audit that directory**, and an audit
that assumed otherwise withheld six cases for "budget" when the real reason was
architecture.

Mixing is judged PER DIRECTORY, and that distinction is the whole point.
`bench_prandtl_meyer` commits `results/` (aarch64) beside `results_linux/`
(x86_64) and `bench_stokes_first` commits an `out/hostcmp/x86_64-linux_at-...`
beside its arm64 records: those are two single-architecture record sets kept
apart on purpose, each auditable on its own host, and they are the pattern to
copy rather than a defect. A single directory whose files disagree is the
blocking case, because a leg has nowhere to stand.

Exit status is 0 whatever it finds: this is a report, not a gate. The gate is
`ci/assert-record-provenance.py`, which asks a different question.

Usage:
    python3 -I tools/record_declarations.py [--bench bench_x] [--per-file]
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

#: Reuse the comparator's own field reader rather than reimplementing it: it
#: already knows that these benchmarks declare provenance three different ways
#: (JSON fields at any depth, `# key=value` CSV comment lines, and named CSV
#: columns), and a second implementation would drift from the tool whose
#: verdicts this census is supposed to make checkable.
def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_cmp = _load("_cmp", ROOT / "tools" / "compare_audit_records.py")
#: Which files count as records is defined once, in the library the gate uses,
#: so this census and the gate cannot disagree about what a record is.
_prov = _load("_prov", ROOT / "examples" / "_sweeplib" / "provenance.py")

ARCH_KEYS = frozenset({"arch", "target", "target_triple"})
HOST_KEYS = frozenset({"host", "hostname"})
STOP_KEYS = frozenset({"stop_reason", "stopped", "stop"})


def family(spelling: str) -> str:
    """One architecture family, however the record spells it.

    `aarch64`, `aarch64-macos` and `arm64-darwin` are the same machine described
    three ways; treating those as three architectures would make every record
    set look mixed and the flag would mean nothing.
    """
    s = spelling.lower()
    if "aarch64" in s or "arm64" in s:
        return "aarch64"
    if "x86_64" in s or "amd64" in s:
        return "x86_64"
    return s


def declarations(path: Path) -> dict[str, set[str]]:
    keys = ARCH_KEYS | HOST_KEYS | STOP_KEYS
    try:
        return _cmp.declared(path, frozenset(keys))
    except Exception as exc:                                # pragma: no cover
        return {"__error__": {f"{type(exc).__name__}: {exc}"}}


def record_paths(bench: Path) -> list[Path]:
    out = []
    for p in sorted(bench.rglob("*")):
        if not p.is_file() or not p.name.endswith(_prov.RECORD_SUFFIXES):
            continue
        if p.name == "records.provenance.json":
            continue
        if any(part in _prov.RECORD_EXCLUDE_DIRS + ("sweep", "logs")
               for part in p.parts):
            continue
        out.append(p)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", help="only this benchmark directory name")
    ap.add_argument("--per-file", action="store_true",
                    help="one row per record file instead of per benchmark")
    #: Tests point this at a synthetic tree. A census whose only possible input
    #: is the real repository cannot be tested against a record set that
    #: deliberately mixes architectures inside one directory, which is the one
    #: behaviour here worth pinning.
    ap.add_argument("--examples-dir", default=None,
                    help="directory holding the bench_* dirs (default: examples/)")
    args = ap.parse_args(argv)

    ex = Path(args.examples_dir) if args.examples_dir else ROOT / "examples"
    benches = sorted(p for p in ex.glob("bench_*") if p.is_dir())
    if args.bench:
        benches = [p for p in benches if p.name == args.bench]
        if not benches:
            print(f"no such benchmark: {args.bench}", file=sys.stderr)
            return 64

    mixed = []
    for bench in benches:
        paths = record_paths(bench)
        if not paths:
            print(f"{bench.name}: no committed record files")
            continue
        arch, host, stop = Counter(), Counter(), Counter()
        per_dir: dict[str, set[str]] = {}
        silent = 0
        for p in paths:
            d = declarations(p)
            a = {v for k, vs in d.items() if k in ARCH_KEYS for v in vs}
            h = {v for k, vs in d.items() if k in HOST_KEYS for v in vs}
            s = {v for k, vs in d.items() if k in STOP_KEYS for v in vs}
            if args.per_file:
                print(f"  {p.relative_to(ex)}: arch={sorted(a) or '-'} "
                      f"host={sorted(h) or '-'} stop={sorted(s) or '-'}")
            per_dir.setdefault(str(p.parent.relative_to(ex)), set()).update(
                family(v) for v in a)
            arch.update(a or ["(undeclared)"])
            host.update(h or ["(undeclared)"])
            stop.update(s or ["(undeclared)"])
            if not a:
                silent += 1

        def fmt(c: Counter) -> str:
            return ", ".join(f"{k}x{v}" for k, v in sorted(c.items()))

        # Mixedness is judged per DIRECTORY. Two single-architecture
        # directories are a deliberate cross-platform record set; one directory
        # whose files disagree leaves a leg nowhere to stand.
        bad_dirs = sorted(d for d, fams in per_dir.items() if len(fams) > 1)
        split_dirs = len({d for d, fams in per_dir.items() if fams}) > 1 \
            and len({f for fams in per_dir.values() for f in fams}) > 1
        tag = ""
        if bad_dirs:
            tag = ("  <-- MIXED ARCHITECTURE IN ONE DIRECTORY: "
                   "no single host can audit it")
            mixed.append((bench.name, bad_dirs,
                          sorted({f for d in bad_dirs for f in per_dir[d]})))
        elif split_dirs:
            tag = "  (two architectures, kept in separate directories: fine)"
        print(f"{bench.name}: {len(paths)} record file(s){tag}")
        print(f"    arch: {fmt(arch)}")
        print(f"    host: {fmt(host)}")
        print(f"    stop: {fmt(stop)}")
        if silent:
            print(f"    {silent} of {len(paths)} file(s) declare NO architecture "
                  f"at all -- leg A's host has to be inferred for those")

    if mixed:
        print("\nDirectories whose own files disagree about the architecture "
              "(the audit's architecture rule cannot be satisfied by one host "
              "for these, so a leg has to take a per-architecture SUBSET and "
              "say so):")
        for name, dirs, fams in mixed:
            print(f"  {name}: {' + '.join(fams)} in {', '.join(dirs)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
