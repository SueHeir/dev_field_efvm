#!/usr/bin/env python3
"""Fingerprint what can change a recorded number, and notice when it has.

Why this exists
---------------
`examples/bench_stokes_first` measured a defect in this repository's evidence,
not in its physics (its README §7.4). Its predecessor produced every committed
record at the branch tip ``8bce9f5``; the branch was merged at ``43b1469``;
in between, ``crates/cfd_solver`` was reworked on `main` (+443/-95 in
``lib.rs``, the conservative viscous energy flux) and the records were never
regenerated. A binary built from a ``git archive`` of ``8bce9f5`` reproduces
the committed digits **bit-for-bit** — 0 of 192 profile cells differ — while
today's build differs in **192 of 192**. Nothing in the repository noticed, and
the drift was large enough to move a gated five-point fit from 2.4580 to
2.3412.

So the committed numbers of a validation gate are only evidence while the tree
they were produced from still produces them, and that is a property no amount
of re-reading the README can establish. This module makes it mechanical.

What is fingerprinted, and what is deliberately not
---------------------------------------------------
**Not the commit id.** A commit id moves for a documentation typo, so gating on
it cries wolf until somebody deletes the gate; and it does *not* move when a
benchmark is re-checked on a branch that has drifted, which is the case that
matters. What is fingerprinted is the git object id of each path whose content
can change a recorded digit:

* ``crates`` — the solver, the fluxes, the EOS, the boundary conditions. The
  whole tree, as one object id: a change anywhere in it can move a number, and
  per-crate granularity would just invite an argument about which crate a
  benchmark "really" uses.
* ``Cargo.toml`` and ``Cargo.lock`` — the dependency graph. A FIELD or GRASS
  pin bump changes the mesh and the scheduler underneath an unchanged solver.
* every tracked ``*.rs`` under the benchmark's own directory — the driver that
  chooses the case, the initial condition and the diagnostic.
* anything else the benchmark declares in ``extra`` (a shared example binary it
  drives, a reference-data generator).

Deliberately excluded: the benchmark's README, its plots, its ``bench.toml``
registry fragment, and the records themselves. Editing prose must not look like
drift. (`Cargo.lock` is in the list even though a lockfile-only change is rare,
because it is the one place a silent upstream substitution shows up.)

The contract
------------
``write_provenance`` writes a stamp beside a record set saying *which tree
produced it*. ``check_provenance`` recomputes the fingerprint from the tree in
hand and reports every path that has moved since. A stamp does not prevent
drift; it converts a silent invalidation into a loud one, which is the whole
difference between §7.4's defect and a defect somebody can act on.

A stamp can be written for a revision other than ``HEAD`` (``rev=``). That is
not a convenience: it is the only honest way to stamp a record set that was
produced before stamping existed. Stamping such a set as if it were made from
today's tree would manufacture exactly the false assurance this module is
here to remove.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

__all__ = [
    "DEFAULT_SOURCE_PATHS",
    "ProvenanceError",
    "Drift",
    "git",
    "repo_root",
    "bench_source_paths",
    "tree_fingerprint",
    "paths_dirty",
    "repo_commit",
    "write_provenance",
    "load_provenance",
    "check_provenance",
    "describe",
]

#: Paths that can change any benchmark's recorded digits, regardless of which
#: benchmark it is. See the module docstring for why the commit id is not one.
DEFAULT_SOURCE_PATHS: tuple[str, ...] = ("crates", "Cargo.toml", "Cargo.lock")

#: Filename of the per-benchmark stamp, as a sidecar in the benchmark directory.
#: A sidecar rather than a field in `bench.toml` so that stamping a benchmark
#: never edits a file another agent's goal owns.
STAMP_NAME = "records.provenance.json"

#: Version of the stamp format. Bump it only for an incompatible change; the
#: gate refuses a stamp it does not understand rather than passing it.
STAMP_VERSION = 1


class ProvenanceError(RuntimeError):
    """A stamp is unreadable, malformed, or from a format we do not know."""


class Drift:
    """The outcome of comparing a stamp against a tree.

    ``moved`` is the sorted list of source paths whose object id differs (or
    which appeared or vanished). ``ok`` is true exactly when nothing moved.
    ``dirty_then`` records whether the tree that produced the records had
    uncommitted changes in the fingerprinted paths, in which case the stamp
    *understates* what was really run and even an empty ``moved`` is only as
    good as the person who ran it.
    """

    def __init__(self, stamp: dict, now: dict, moved: list[str]) -> None:
        self.stamp = stamp
        self.now = now
        self.moved = moved

    @property
    def ok(self) -> bool:
        return not self.moved

    @property
    def dirty_then(self) -> bool:
        return bool(self.stamp.get("dirty"))

    @property
    def dirty_now(self) -> bool:
        return bool(self.now.get("dirty"))

    def __bool__(self) -> bool:  # `if drift:` reads as "did it drift"
        return bool(self.moved)

    def message(self) -> str:
        return describe(self)


def git(root: Path | str, *args: str, check: bool = False) -> str:
    """Run git in `root` and return stdout, stripped.

    Returns ``""`` on any failure unless ``check``. Swallowing errors is right
    for the fingerprint path — a path that does not exist at a revision simply
    has no object id, and `check_provenance` must still produce a verdict from
    a shallow clone or an export with no `.git` at all — but wrong for the
    stamping tool, which must not write a stamp full of empty strings.
    """
    try:
        p = subprocess.run(["git", *args], cwd=str(root), text=True,
                           capture_output=True, timeout=120)
    except (OSError, subprocess.SubprocessError) as exc:
        if check:
            raise ProvenanceError(f"git {' '.join(args)} failed: {exc}") from exc
        return ""
    if p.returncode != 0:
        if check:
            raise ProvenanceError(
                f"git {' '.join(args)} exited {p.returncode}: {p.stderr.strip()}")
        return ""
    return p.stdout.strip()


def repo_root(start: Path | str | None = None) -> Path:
    """The work-tree root of the repository containing `start`."""
    start = Path(start) if start is not None else Path(__file__).resolve().parent
    start = start if start.is_dir() else start.parent
    out = git(start, "rev-parse", "--show-toplevel", check=True)
    return Path(out)


def _tracked_rs(root: Path, bench_dir: str, rev: str) -> list[str]:
    """Tracked ``*.rs`` directly under `bench_dir` at `rev`, repo-relative.

    Read from the *revision*, not from the working tree, so stamping a historic
    revision sees the sources that revision had. `git ls-tree` is used rather
    than a glob for the same reason, and because an untracked scratch `.rs`
    must not enter a fingerprint that is supposed to be reproducible from the
    repository alone.
    """
    listing = git(root, "ls-tree", "--name-only", f"{rev}:{bench_dir}")
    return sorted(f"{bench_dir}/{n}" for n in listing.splitlines()
                  if n.endswith(".rs"))


def bench_source_paths(root: Path | str, bench_dir: str, *,
                       extra: list[str] | tuple[str, ...] = (),
                       rev: str = "HEAD") -> list[str]:
    """Every path whose content can change `bench_dir`'s recorded numbers.

    `bench_dir` is repo-relative (``examples/bench_stokes_first``). The result
    is deterministic and sorted within each group so two stamps of the same
    tree are byte-identical.
    """
    root = Path(root)
    paths = list(DEFAULT_SOURCE_PATHS)
    paths += _tracked_rs(root, bench_dir.rstrip("/"), rev)
    paths += sorted(set(extra) - set(paths))
    return paths


def tree_fingerprint(root: Path | str, paths: list[str] | tuple[str, ...],
                     rev: str = "HEAD") -> dict[str, str]:
    """Map each path to its git object id at `rev`.

    A path absent at `rev` is omitted rather than mapped to ``""``, so that
    "this path did not exist then" and "this path exists but is empty" are not
    the same fingerprint. `check_provenance` treats appearance and disappearance
    as drift, which is what they are.
    """
    fp: dict[str, str] = {}
    for path in paths:
        oid = git(root, "rev-parse", f"{rev}:{path}")
        # `rev-parse` echoes its argument back when it cannot resolve it on some
        # versions; a real object id is 40 (or 64, SHA-256) lowercase hex chars.
        if oid and len(oid) in (40, 64) and all(c in "0123456789abcdef" for c in oid):
            fp[path] = oid
    return fp


def paths_dirty(root: Path | str, paths: list[str] | tuple[str, ...]) -> bool:
    """True if any of `paths` has uncommitted changes in the work tree."""
    return bool(git(root, "status", "--porcelain", "--", *paths))


def repo_commit(root: Path | str, paths: list[str] | tuple[str, ...],
                rev: str = "HEAD") -> dict:
    """What produced a record set: the revision, and the source fingerprint.

    ``dirty`` is only meaningful for ``rev == "HEAD"`` — a historic revision
    cannot be dirty — and is reported as ``False`` otherwise rather than being
    silently taken from the current work tree.
    """
    root = Path(root)
    return {
        "commit": git(root, "rev-parse", rev),
        "short": git(root, "rev-parse", "--short", rev),
        "dirty": paths_dirty(root, paths) if rev == "HEAD" else False,
        "fingerprint": tree_fingerprint(root, paths, rev),
    }


def write_provenance(dest: Path | str, root: Path | str, bench_dir: str, *,
                     rev: str = "HEAD",
                     extra: list[str] | tuple[str, ...] = (),
                     records: list[str] | tuple[str, ...] = (),
                     note: str = "",
                     reproduces: str = "unverified") -> dict:
    """Write a stamp for `bench_dir`'s record set and return it.

    `reproduces` is the honest status of the claim, and the gate reads it:

    * ``verified`` — the committed digits were reproduced from this exact
      fingerprint, bit-for-bit, by someone who ran it.
    * ``unverified`` — the fingerprint is recorded, but nobody has re-run the
      records against it.
    * ``stale`` — the records are known *not* to reproduce from the current
      tree. Recorded rather than repaired, so the finding survives in the
      repository instead of in a chat log.

    `records` is the list of record files the stamp covers, with their object
    ids, so that a later reader can tell whether the record set itself changed
    under a stamp that did not.
    """
    root = Path(root)
    paths = bench_source_paths(root, bench_dir, extra=extra, rev=rev)
    if reproduces not in ("verified", "unverified", "stale"):
        raise ProvenanceError(f"unknown reproduces status {reproduces!r}")
    stamp = {
        "stamp_version": STAMP_VERSION,
        "bench": Path(bench_dir).name,
        "produced_at": repo_commit(root, paths, rev),
        "source_paths": paths,
        "extra_source_paths": sorted(extra),
        "reproduces": reproduces,
        "records": tree_fingerprint(root, list(records), rev) if records else {},
        "note": note,
    }
    # Flatten the two fields the gate compares to the top level too: a stamp
    # should be readable by `jq .fingerprint` without knowing the schema.
    stamp["commit"] = stamp["produced_at"]["commit"]
    stamp["short"] = stamp["produced_at"]["short"]
    stamp["dirty"] = stamp["produced_at"]["dirty"]
    stamp["fingerprint"] = stamp["produced_at"]["fingerprint"]
    Path(dest).write_text(json.dumps(stamp, indent=2, sort_keys=True) + "\n")
    return stamp


def load_provenance(path: Path | str) -> dict:
    """Read a stamp, refusing anything we do not understand."""
    path = Path(path)
    try:
        stamp = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise ProvenanceError(f"{path}: unreadable stamp: {exc}") from exc
    if not isinstance(stamp, dict):
        raise ProvenanceError(f"{path}: stamp is not an object")
    ver = stamp.get("stamp_version")
    if ver != STAMP_VERSION:
        raise ProvenanceError(
            f"{path}: stamp_version {ver!r}, this tool understands {STAMP_VERSION}")
    if not isinstance(stamp.get("fingerprint"), dict) or not stamp["fingerprint"]:
        raise ProvenanceError(f"{path}: stamp has no fingerprint")
    if not isinstance(stamp.get("source_paths"), list) or not stamp["source_paths"]:
        raise ProvenanceError(f"{path}: stamp has no source_paths")
    return stamp


def check_provenance(root: Path | str, stamp: dict, rev: str = "HEAD") -> Drift:
    """Compare a stamp against the tree at `rev`.

    The comparison is over the *union* of the paths the stamp recorded and the
    paths the benchmark has at `rev`. Taking only the stamp's list would make a
    source file *added* to the benchmark since the stamp invisible -- the stamp
    would keep passing while a brand-new limiter drove the numbers -- and taking
    only the current list would make a *deleted* one invisible. Both are drift.
    """
    root = Path(root)
    paths = set(stamp.get("source_paths") or stamp["fingerprint"])
    bench = stamp.get("bench")
    if bench:
        try:
            paths |= set(bench_source_paths(
                root, f"examples/{bench}",
                extra=stamp.get("extra_source_paths") or (), rev=rev))
        except Exception:
            # No git, or the benchmark directory is gone at `rev`. Fall back to
            # the stamped list; every path will then fail to resolve and read as
            # moved, which is the safe direction.
            pass
    paths = sorted(paths)
    now = repo_commit(root, paths, rev)
    was, is_ = stamp.get("fingerprint") or {}, now["fingerprint"]
    moved = sorted(k for k in set(was) | set(is_) if was.get(k) != is_.get(k))
    return Drift(stamp, now, moved)


def describe(drift: Drift) -> str:
    """One-paragraph human verdict, in the shape bench_stokes_first prints."""
    s, n = drift.stamp, drift.now
    head = (f"records produced at {s.get('short', '?')}"
            f"{' (DIRTY TREE)' if drift.dirty_then else ''}; this tree is at "
            f"{n.get('short', '?')}"
            f"{' (DIRTY TREE)' if drift.dirty_now else ''} — ")
    if drift.ok:
        body = "result-bearing source UNCHANGED since"
    else:
        body = ("source that can change these digits has MOVED since: "
                + ", ".join(drift.moved)
                + ". Re-run the sweep before trusting these numbers;")
    tail = (f" compared on {len(n.get('fingerprint') or {})} path(s): "
            + ", ".join(sorted(n.get("fingerprint") or {})))
    return head + body + tail


# ── where a committed record set actually came from ─────────────────────────
#
# A stamp is only available for a record set somebody stamped. For the ten
# benchmarks that predate stamping, the production revision has to be recovered
# from history, and the §7.4 defect is precisely that the obvious answer is the
# wrong one: the commit that *landed* the records on `main` is the merge, and
# the tree the records were produced from is the branch tip the merge brought
# in. `git log -- <records>` with default history simplification already walks
# into the side branch (the merge is TREESAME to it for those paths), while
# `--first-parent` stops at the merge. The difference between the two is the
# window in which `main` can have moved underneath the records, which is
# exactly what happened at 8bce9f5 -> 43b1469.

#: Record files are data the build produced. Reference data (an independent
#: analytic/digitised solution) is *not* a record: it does not come from our
#: build, so our source fingerprint says nothing about it.
RECORD_SUFFIXES = (".json", ".csv", ".dat", ".tsv")
RECORD_EXCLUDE_DIRS = ("reference",)


def record_files(root: Path | str, bench_dir: str, rev: str = "HEAD") -> list[str]:
    """Tracked record files under `bench_dir` at `rev`, repo-relative, sorted.

    Excludes `reference/` (independently sourced data, not produced here) and
    the stamp itself (which would make every stamp change its own fingerprint).
    """
    bench_dir = bench_dir.rstrip("/")
    listing = git(root, "ls-tree", "-r", "--name-only", f"{rev}:{bench_dir}")
    out = []
    for name in listing.splitlines():
        if not name.endswith(RECORD_SUFFIXES):
            continue
        parts = name.split("/")
        if any(p in RECORD_EXCLUDE_DIRS for p in parts[:-1]):
            continue
        if parts[-1] == STAMP_NAME:
            continue
        out.append(f"{bench_dir}/{name}")
    return sorted(out)


def produced_at(root: Path | str, records: list[str] | tuple[str, ...],
                rev: str = "HEAD") -> str:
    """The commit whose *author* wrote the current content of `records`.

    Default history simplification, so a merge that only carried the records
    across is skipped in favour of the branch commit that wrote them.
    """
    if not records:
        return ""
    return git(root, "rev-list", "-1", rev, "--", *records)


def landed_at(root: Path | str, records: list[str] | tuple[str, ...],
              rev: str = "HEAD") -> str:
    """The first-parent commit on `rev` at which `records` reached this branch.

    Equal to `produced_at` for a record set committed directly; the merge
    commit for one that arrived on a side branch.
    """
    if not records:
        return ""
    return git(root, "rev-list", "-1", "--first-parent", rev, "--", *records)
