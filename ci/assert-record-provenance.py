#!/usr/bin/env python3
"""Fail when a committed record set's source fingerprint no longer matches the tree.

The defect this gate exists for
-------------------------------
`examples/bench_stokes_first` README §7.4 measured it. Its predecessor produced
every committed record at the branch tip `8bce9f5`. The branch merged at
`43b1469`. In between, `main` reworked `crates/cfd_solver` (+443/-95 in
`lib.rs` — the conservative viscous energy flux) and the records were never
regenerated. A binary built from a `git archive` of `8bce9f5` reproduces the
committed digits **bit-for-bit, 0 of 192 profile cells differ**, while today's
build differs in **192 of 192**. The drift moved a gated five-point fit from
2.4580 to 2.3412 and nothing in the repository noticed.

That is an evidence-integrity defect, not a physics one, and it silently
invalidates whatever part of examples/VALIDATION.md and examples/VERIFICATION.md
rests on the affected records. It is also structural: the fleet merges many
benchmark branches a day, so "main moved under a finished branch" is the normal
case, not an accident.

What is checked
---------------
For every `examples/bench_*/` that has committed record files:

1. It must carry a stamp, `records.provenance.json` (written by
   `tools/stamp_provenance.py`). A benchmark that commits numbers without
   saying which tree produced them is the original defect, so this is a hard
   failure — a new benchmark has to stamp. The failure message gives the exact
   command.
2. The stamp's fingerprint — the git object ids of `crates`, `Cargo.toml`,
   `Cargo.lock` and the benchmark's own `*.rs` — must still match this tree.
   A mismatch means the committed numbers are no longer known to be what this
   tree produces. Hard failure, *unless* the benchmark is in `GRACE` below.

The grace set
-------------
`GRACE` is the explicit, shrinking list of benchmarks whose stamp is recorded
but not yet gating, each with a reason and the FOLLOWUP goal that retires it.
It exists because the audit in `docs/RECORD-PROVENANCE-AUDIT-2026-12-05.md`
found drift that already happened: making it a hard failure on day one would
turn a dozen concurrent benchmark goals red for a defect none of them caused,
and a gate that has to be switched off to get work done gets deleted. Granting
grace is how the finding stays visible while the repairs are scheduled.

Two properties keep the list from becoming a dumping ground:

* Every entry needs a `followup` goal id. A grace entry with no plan to end it
  is a suppressed failure wearing a hat.
* A benchmark in `GRACE` whose fingerprint *does* match the tree is itself a
  failure ("remove it from GRACE"). The list can only shrink without a
  deliberate edit, and it cannot quietly outlive the drift it covers.

What is deliberately NOT checked
--------------------------------
Whether the numbers are *right*. This gate cannot re-run a benchmark — the
Billig and cylinder-drag ladders are minutes of compute each — so it proves
only that the tree still is the tree the numbers came from. Re-running is the
benchmark's own `sweep.py`, and the audit document is where the one-off
bit-for-bit comparison lives.

Run from the repository root. Exit 0 = every record set is accounted for;
exit 1 = at least one hard failure; exit 2 = the check could not be performed
(no git, no `examples/`), which must not be mistaken for a pass.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "examples"))
from _sweeplib import provenance as prov  # noqa: E402


# benchmark -> (reason, followup goal id)
#
# Populated 2026-12-05 from docs/RECORD-PROVENANCE-AUDIT-2026-12-05.md. Every
# entry here is a record set whose result-bearing source has already moved since
# the records were produced; the audit says by how much, where it was measured.
# Delete an entry when its benchmark has been re-run and re-stamped — and the
# gate will tell you to, because a matching fingerprint under grace is an error.
GRACE: dict[str, tuple[str, str]] = {
    # All ten entries were added on the day the gate landed, because the audit
    # found that all ten had already drifted -- the defect is repo-wide, not
    # specific to bench_stokes_first. Each reason names the fingerprinted paths
    # that moved. Re-running a benchmark and re-stamping it is a goal of its
    # own, per benchmark, because each needs its own band re-scored by its own
    # sweep.py and this gate must never be the thing that re-runs it.
    #
    # Nine of the ten now say MEASURED, and eight of those say the digits did
    # NOT move. They stay in the list anyway, and the reason is worth stating
    # plainly: a stamp is only green while its fingerprint matches the tree in
    # hand, so a stamp cut at this branch tip goes red the next time main
    # touches crates/ -- which, at a dozen concurrent benchmark goals a day, is
    # the same afternoon. Dropping a measured-good benchmark out of GRACE here
    # would therefore turn the whole repository red on merge for a benchmark
    # that is fine. Their followups re-cut the stamp against a settled tree;
    # until then the measurement lives in this reason and in the stamp's own
    # `reproduces: verified` and `note` fields, where it is not lost.
    "bench_stokes_first": (
        "crates/, Cargo.toml and Cargo.lock moved since 8c4b0f3; this is the "
        "benchmark that measured the defect (README 7.4) and the audit "
        "re-confirmed a worst relative difference of 9.998e-01 (685 of 2238 "
        "compared values, leg A agreeing to 2.82e-16)",
        "cfd-efvm-stokes-first-rerun-and-restamp"),
    "bench_billig_standoff": (
        "crates/, Cargo.toml, Cargo.lock and its own main.rs moved since "
        "faef02b, and already differed at the merge that landed the records. "
        "The only benchmark here that Level 2 CANNOT settle as the records "
        "stand: its cases stop on a WALL-CLOCK cap, so a leg on any host but "
        "the one the records came from runs a different number of steps "
        "(7707 vs the committed 7925, stop_reason wall_cap vs plateau) and the "
        "digits are incomparable by construction -- not stale, incomparable",
        "cfd-efvm-billig-standoff-rerun-and-restamp"),
    "bench_carbuncle": (
        "crates/, Cargo.toml, Cargo.lock and cylinder_carbuncle.rs moved "
        "since c621aaa -- but it is MEASURED and clear on mini-2 (arm64, the "
        "target every committed JSON declares): leg A at c621aaa and leg B at "
        "this branch's tree both reproduce the committed records exactly, 0 of "
        "86370 compared values, over all seventeen cases. Eight of those cases "
        "were captured on the other Mac and reproduced bit-exactly on this "
        "one, so the set is host-to-host reproducible. It needs a re-STAMP at "
        "a settled main, never a re-run",
        "cfd-efvm-carbuncle-restamp-verified"),
    "bench_cfl_consistency": (
        "crates/, Cargo.toml and Cargo.lock moved since d81ac36 -- but it is "
        "MEASURED and clear on elizabeth-hpc, the only host that can run this "
        "gate at all (it needs --features mpi_backend and therefore p4est, "
        "which the Macs do not have): leg A at d81ac36 and leg B at this "
        "branch's tree each reproduce the committed results.json "
        "BYTE-IDENTICALLY, 0 of 64 compared values. Complete record set, no "
        "case withheld. It needs a re-STAMP at a settled main, never a re-run",
        "cfd-efvm-cfl-consistency-restamp-verified"),
    "bench_local_time_stepping": (
        "Cargo.toml moved since f3c2f6c; crates/ did not. MEASURED and clear: "
        "on mini-2, the arm64 host data/gate.log records these numbers were "
        "captured on, leg A at f3c2f6c and leg B at this branch's tree both "
        "reproduce the committed records exactly -- 0 of 338772 compared "
        "values, 9 of 10 files byte-identical -- and both revisions compile to "
        "a byte-identical binary, so the drift provably cannot move these "
        "digits. It needs a re-STAMP at a settled main, never a re-run",
        "cfd-efvm-local-time-stepping-restamp-verified"),
    "bench_oblique_shock": (
        "crates/, Cargo.toml, Cargo.lock and oblique.rs moved since 13ac61e -- "
        "but the audit MEASURED this one and its digits did not move: leg A is "
        "bit-exact on both aarch64 and x86_64 (0 of 2968 values) and leg B at "
        "this branch's tree 727c393 is exact too (0 of 2968, the field CSV "
        "byte-identical). It needs a re-STAMP, not a re-run; it stays graced "
        "only because a stamp cut at this branch tip would fail the moment "
        "main moves again, which is precisely what this list exists to absorb",
        "cfd-efvm-oblique-shock-restamp-verified"),
    "bench_prandtl_meyer": (
        "crates/, Cargo.toml, Cargo.lock and its own main.rs moved since "
        "9fb1a2c, and already differed at the merge that landed the records -- "
        "but it is MEASURED and clear: on mini-2, the arm64 host every record "
        "in results/ declares, leg A at 9fb1a2c and leg B at this branch's "
        "tree both reproduce the committed records exactly, 0 of 16069 "
        "compared values. grid_n384 and the five 192-cell cases were not "
        "re-run. It needs a re-STAMP at a settled main, not a re-run",
        "cfd-efvm-prandtl-meyer-restamp-verified"),
    "bench_riemann_suite": (
        "crates/, Cargo.toml and Cargo.lock moved since 6f36de1 -- but it is "
        "MEASURED and clear on elizabeth-hpc, the host all 40 committed cases "
        "declare: leg A at 6f36de1 and leg B at this branch's tree both "
        "reproduce the committed results.json exactly, 0 of 869 compared "
        "values, over the whole 5x2x4 matrix with no rung withheld. It needs a "
        "re-STAMP at a settled main, never a re-run",
        "cfd-efvm-riemann-suite-restamp-verified"),
    "bench_sedov_blast": (
        "crates/, Cargo.toml and Cargo.lock moved since 8953c30 -- but it is "
        "MEASURED and clear on x86_64, the architecture out/hllc_n200.json "
        "itself declares: leg A at 8953c30 and leg B at this branch's tree "
        "both reproduce the committed records exactly over the six cases at "
        "N<=200, 0 of 13212 compared values. The seven N>=400 cases are not "
        "re-run. The first pass ran leg A on mini-2 (arm64) instead and read "
        "the resulting 2 values / 4.03e-05 as non-determinism; three repeat "
        "runs per host show the solver is run-to-run deterministic on both, so "
        "that is an architecture sensitivity in a contour-ray diagnostic, not "
        "noise, and it has its own goal",
        "cfd-efvm-sedov-blast-restamp-verified"),
    "bench_verification": (
        "crates/, Cargo.toml and Cargo.lock moved since 9f4fce4; this one "
        "carries the VERIFICATION.md conservation and rank-invariance records "
        "-- and it is MEASURED and clear on elizabeth-hpc, the only host here "
        "with the p4est and mpirun its gates 1b and 3 need: leg A at 9f4fce4 "
        "and leg B at this branch's tree each reproduce all twelve committed "
        "record files BYTE-IDENTICALLY, 0 of 1146 compared values, at the same "
        "rank counts (np1/np2/np4). Complete record set. It needs a re-STAMP "
        "at a settled main, never a re-run",
        "cfd-efvm-verification-restamp-verified"),
}


def main() -> int:
    try:
        root = prov.repo_root(Path.cwd())
    except prov.ProvenanceError as exc:
        print(f"error: not a git repository ({exc})", file=sys.stderr)
        return 2
    ex = root / "examples"
    if not ex.is_dir():
        print(f"error: {ex} does not exist; this check is not looking at "
              f"dev_field_efvm", file=sys.stderr)
        return 2

    benches = sorted(p.name for p in ex.glob("bench_*") if p.is_dir())
    if not benches:
        print("error: no examples/bench_* directories found; the check has "
              "nothing to assert and must not report success", file=sys.stderr)
        return 2

    failures: list[str] = []
    graced: list[str] = []
    gated = 0
    skipped = 0

    for bench in benches:
        bench_dir = f"examples/{bench}"
        records = prov.record_files(root, bench_dir, "HEAD")
        stamp_path = ex / bench / prov.STAMP_NAME

        if not records:
            # Nothing committed that a build produced: a reference-data-only
            # benchmark (bench_blast_waves) has nothing to go stale.
            if stamp_path.exists():
                failures.append(
                    f"{bench}: has a provenance stamp but no committed record "
                    f"files. Either the records were deleted (remove the stamp) "
                    f"or they are in a directory this check does not recognise "
                    f"as records (see RECORD_SUFFIXES / RECORD_EXCLUDE_DIRS in "
                    f"examples/_sweeplib/provenance.py).")
            else:
                skipped += 1
            continue

        if not stamp_path.exists():
            failures.append(
                f"{bench}: commits {len(records)} record file(s) with no "
                f"provenance stamp, so nothing says which tree produced those "
                f"numbers — the exact hole that invalidated "
                f"bench_stokes_first's predecessor (its README section 7.4). "
                f"Fix with:\n"
                f"      tools/stamp_provenance.py stamp {bench} --rev auto \\\n"
                f"          --reproduces unverified --note '<what you ran>'\n"
                f"    Use --rev HEAD (not auto) if you produced the records "
                f"from this tree, and --reproduces verified only if you "
                f"actually reproduced the committed digits.")
            continue

        try:
            stamp = prov.load_provenance(stamp_path)
        except prov.ProvenanceError as exc:
            failures.append(f"{bench}: {exc}")
            continue

        drift = prov.check_provenance(root, stamp)
        reason = GRACE.get(bench)

        if not drift:
            if reason:
                failures.append(
                    f"{bench}: is in GRACE ({reason[0]}) but its fingerprint "
                    f"now matches the tree. Remove it from GRACE in "
                    f"ci/assert-record-provenance.py — a grace entry that "
                    f"outlives its drift is a check that is off for no reason.")
            else:
                gated += 1
                print(f"ok     {bench}: {drift.message()}")
            continue

        if reason:
            graced.append(bench)
            print(f"GRACE  {bench}: {drift.message()}")
            print(f"       grace: {reason[0]} (followup: {reason[1]})")
            continue

        failures.append(
            f"{bench}: {drift.message()}\n"
            f"    The committed numbers in {bench_dir} are no longer known to "
            f"be what this tree produces. Re-run the benchmark's sweep.py and "
            f"re-stamp with `tools/stamp_provenance.py stamp {bench}`; or, if "
            f"the change provably cannot move these digits, say so in a GRACE "
            f"entry with a followup goal.")

    print(f"\n{gated} gated, {len(graced)} in grace, {skipped} with no "
          f"build-produced records, {len(failures)} failing")

    if failures:
        print("\nrecord-provenance gate FAILED:", file=sys.stderr)
        for f in failures:
            print(f"  - {f}", file=sys.stderr)
        return 1

    if gated == 0 and not graced:
        print("error: no benchmark was actually checked; this check is not "
              "asserting anything", file=sys.stderr)
        return 2

    return 0


if __name__ == "__main__":
    sys.exit(main())
