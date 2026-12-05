# Record-provenance audit, 2026-12-05

**A report, not a repair.** Nothing here re-ran a benchmark, re-scored a band or
edited a record. Every non-reproducing benchmark becomes its own named FOLLOWUP,
because repairing one means re-running its sweep and re-scoring its band against
its own reference — a job per benchmark, not a line in an audit.

## The defect being audited

`examples/bench_stokes_first` README §7.4 measured an evidence-integrity defect
in this repository, not a physics one. Its predecessor produced every committed
record at the branch tip `8bce9f5`; the branch merged at `43b1469`; in between,
`main` reworked `crates/cfd_solver` (+443/−95 in `lib.rs`, the conservative
viscous energy flux) and the records were never regenerated. A binary built from
a `git archive` of `8bce9f5` reproduces the committed digits bit-for-bit — 0 of
192 profile cells differ — while today's build differs in **192 of 192**. The
drift moved a gated five-point fit from 2.4580 to 2.3412. Nothing in the
repository noticed.

The question this audit asks is whether that was one benchmark's bad luck.
**It was not.** It is the normal case: the fleet merges several benchmark
branches a day, so "`main` moved under a finished branch" is the default
outcome, and until today nothing measured it.

## Method

Two independent levels of evidence, deliberately kept apart.

**Level 1 — source fingerprint (cheap, complete, all 11 benchmarks).** For each
`examples/bench_*/`, recover from git history the revision whose tree produced
the *current content* of its committed record files, then compare the git object
ids of the paths that can change a recorded digit — `crates/`, `Cargo.toml`,
`Cargo.lock`, and the benchmark's own `*.rs` — between that revision and
today's `HEAD` (`ba7f127`). Paths, not the commit id: a commit id moves for a
documentation typo, and does *not* move when a branch drifts under finished
records, which is the case that matters. Run with
`tools/stamp_provenance.py history`. This says **whether** the numbers are still
known to reproduce. It cannot say whether they actually changed.

**Level 2 — two-leg rebuild and bit-for-bit comparison (expensive, partial).**
§7.4's method, generalised by `tools/audit_record_provenance.sh` and
`tools/compare_audit_records.py`:

- **leg A** — build from a `git archive` of the revision the records were
  produced at, run the cases, compare to the committed records.
- **leg B** — build from today's tree, **on the same host**, run the same
  cases, compare again.

Leg A is what makes leg B mean anything. Without it, "today's build differs from
the committed records" is equally well explained by "those records came off a
different machine", which here is often true — every `bench_stokes_first` number
came off an Apple-silicon Mac. Running both legs on one host removes the
platform as a variable; it is the *difference between the legs* that is the
finding, not either leg's absolute agreement.

Round-off is separated from a real change at a relative threshold of `1e-12`. A
leg A that crosses architectures cannot be byte-identical, and treating that as
"does not reproduce" would throw away a usable leg.

### Host

Level 2 ran on **elizabeth-hpc, x86_64 Linux** (both legs, same host). The Macs
were the intended host per the CFD track's rule, and were unavailable: `mini-1`
reported `BAD — cargo -V failed/hung: timeout` for the whole window (ssh
connects; every user binary hangs at dyld start), and `mini-2` was pinned at
`active=4/4` by concurrent fleet goals with a load average of 7–8 on 12 cores.
This does not weaken the result: the two-leg method requires only that both legs
share *one* host, and §7.4 itself established its leg A/leg B pair on x86_64
Linux. It does mean the absolute digits below are x86_64 and the committed
records are aarch64, which is exactly why leg A is reported alongside leg B
rather than leg B alone.

## Level 1 result — which gates' numbers are no longer known to reproduce

**All ten benchmarks that commit build-produced records have drifted.** Not one
is still backed by the tree that produced it.

| benchmark | records | produced at | landed at | result-bearing source that moved since |
|---|---:|---|---|---|
| `bench_billig_standoff` | 23 | `faef02b` | `668cae3` | `crates`, `Cargo.toml`, `Cargo.lock`, own `main.rs` |
| `bench_carbuncle` | 17 | `c621aaa` | `bbce1a5` | `crates`, `Cargo.toml`, `Cargo.lock`, `cylinder_carbuncle.rs` |
| `bench_cfl_consistency` | 1 | `d81ac36` | `9f27474` | `crates`, `Cargo.toml`, `Cargo.lock` |
| `bench_local_time_stepping` | 10 | `f3c2f6c` | `d642334` | `Cargo.toml` only |
| `bench_oblique_shock` | 2 | `13ac61e` | `df37836` | `crates`, `Cargo.toml`, `Cargo.lock`, `oblique.rs` |
| `bench_prandtl_meyer` | 25 | `9fb1a2c` | `7666d5a` | `crates`, `Cargo.toml`, `Cargo.lock`, own `main.rs` |
| `bench_riemann_suite` | 1 | `6f36de1` | `4eafe63` | `crates`, `Cargo.toml`, `Cargo.lock` |
| `bench_sedov_blast` | 13 | `8953c30` | `bd5ee20` | `crates`, `Cargo.toml`, `Cargo.lock` |
| `bench_stokes_first` | 59 | `8c4b0f3` | `3e393b6` | `crates`, `Cargo.toml`, `Cargo.lock` |
| `bench_verification` | 12 | `9f4fce4` | `1bf19e1` | `crates`, `Cargo.toml`, `Cargo.lock` |
| `bench_blast_waves` | 0 | — | — | n/a: reference data only, nothing to go stale |

`crates/` — the solver, fluxes, EOS and boundary conditions — moved under **nine
of the ten**. `bench_local_time_stepping` is the one mild case: only
`Cargo.toml` moved, so it is the cheapest to retire and the least likely to have
moved a digit.

### Four were already stale the moment they landed

For `bench_billig_standoff`, `bench_oblique_shock`, `bench_prandtl_meyer` and
`bench_stokes_first`, the fingerprint differed **at the merge commit that landed
the records**, not merely at today's `HEAD`. Their committed numbers never
matched `main` at any point: `main` had already moved while the branch was open,
which is §7.4's defect exactly, reproduced four more times.

This is the structural finding. A per-branch check would not have caught it —
each of those branches was self-consistent. What was missing is a check that
compares the records against the tree they are *merged into*, which is what the
gate added here does on every push.

## Level 2 result — by how much

### `bench_stokes_first` — MEASURED, stale by O(1)

Independently re-derived here from the three directories that benchmark already
committed for §7.4 (`out/superseded_ny32` as the committed records,
`out/hostcmp/x86_64-linux_at-8bce9f5` as leg A, `out/x86` as leg B — all three
x86_64 Linux), scored by `tools/compare_audit_records.py`:

| leg | compared values | differing | worst relative difference | verdict |
|---|---:|---:|---:|---|
| A (at `8bce9f5`) | 2238 | 7 | `2.82e-16` | reproduces, to f64 round-off |
| B (today's tree) | 2238 | 685 | `9.998e-01` | **material** |

Leg A agrees with the committed records to `2.82e-16` — the f64 round-off floor,
on a *different architecture* from the one the records came from. Leg B, same
host, same cases, differs in **685 of 2238** compared values with a worst
relative difference of **0.9998**. The committed numbers are not what today's
tree produces, the machine is not the explanation, and the magnitude is O(1) —
not a tolerance question. Worst offender:
`time_ny32_k01920.json/samples[0]/drho_rel_max`.

This also validates the audit tooling against a known answer before it is
trusted anywhere else: it returns §7.4's published verdict without being told it.

### `bench_oblique_shock`, `bench_prandtl_meyer`, `bench_sedov_blast` — WITHHELD

The two-leg rebuild for these three was queued on elizabeth-hpc (job `7696`,
`build` group, exports and warm dependency cache already staged under
`~/scratch/fleet-tmp/cfd-efvm-record-provenance-gate-and-stale-audit/audit`) and
did not reach the front of a 4-wide queue holding 33 concurrent fleet jobs
inside this goal's time budget. **No magnitude is claimed for them.** Their
Level 1 verdict stands on its own: the source moved, so the numbers are no
longer known to reproduce.

Each is a FOLLOWUP below. Re-running the comparison needs no new code — the
staged exports, `tools/audit_record_provenance.sh` and
`tools/compare_audit_records.py` are all committed and the method is validated.

### The remaining six — WITHHELD

`bench_billig_standoff`, `bench_carbuncle`, `bench_cfl_consistency`,
`bench_local_time_stepping`, `bench_riemann_suite` and `bench_verification` have
no case list in `tools/audit_record_provenance.sh` and were not rebuilt. Their
Level 1 verdict stands; no magnitude is claimed.

## What landed, and what it does and does not prove

`ci/assert-record-provenance.py` now fails when a record-bearing benchmark has
no stamp, or when a stamp's fingerprint no longer matches the tree. All ten
benchmarks above are in its `GRACE` list with a reason and a followup goal id,
because all ten had already drifted before the gate existed: a gate that turns a
dozen concurrent goals red for a defect none of them caused is a gate somebody
deletes.

**Be clear about what that means today: the gate currently asserts nothing
positive about the ten existing record sets.** What it does assert, from this
commit onward:

- a **new** benchmark that commits numbers without a stamp fails — the hole is
  closed going forward, which is the case that matters most;
- a graced benchmark whose fingerprint matches the tree again fails, so the
  grace list can only shrink and cannot outlive the drift it covers;
- a stamp it cannot parse fails rather than being skipped.

Because "10 in grace, 0 failing" is indistinguishable by exit code from a gate
that has been switched off, `ci/record-provenance-selftest.sh` proves by
mutation that all three still bite.

### Honest weaknesses

1. **The gate cannot see physics.** It proves the tree still is the tree the
   numbers came from, never that the numbers are right. Only a re-run does that.
2. **`crates/` is fingerprinted whole.** A change to an unrelated crate reads as
   drift for every benchmark. This over-reports by design — per-crate
   granularity would invite an argument about which crate a benchmark "really"
   uses, and that argument is how a check gets weakened. The cost is that nine
   of ten entries blame `crates` without saying which part.
3. **Nine magnitudes are unmeasured.** Level 1 is complete; Level 2 covers one
   benchmark of ten. "The source moved" is not "the answer changed" — the
   remaining nine could in principle be unaffected, and
   `bench_local_time_stepping` (`Cargo.toml` only) plausibly is.
4. **Retroactive stamps are `unverified`, and that is load-bearing.** Every
   stamp written today names the revision history says produced the records; not
   one was confirmed by re-running. Stamping them `verified` would manufacture
   exactly the false assurance this work exists to remove.
5. **Level 2 ran on x86_64 Linux, not the aarch64 Macs the records came from.**
   Mitigated by reporting leg A beside leg B rather than leg B alone, but a
   same-architecture leg A would be stronger evidence and is what the followups
   should use when a Mac is free.
