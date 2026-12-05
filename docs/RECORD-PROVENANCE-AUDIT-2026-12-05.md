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

### Hosts

Level 2 ran on **both** available hosts, which turned out to matter:

- **`mini-2` (Elizabeths-Mac-Mini-2, aarch64/arm64 Darwin, M6)** — leg A for
  `bench_oblique_shock`, `bench_prandtl_meyer` and `bench_sedov_blast`. This is
  the architecture every committed record in this repository came from, so these
  are same-architecture comparisons and the strongest leg A available.
- **elizabeth-hpc (x86_64 Linux)** — the leg A/leg B pair for
  `bench_oblique_shock`, and the `bench_stokes_first` re-derivation.

`mini-1` was unusable for the whole window (`BAD — cargo -V failed/hung:
timeout`: ssh connects, every user binary hangs at dyld start) and `mini-2` sat
at `active=4/4` with a load average of 7–8 on 12 cores from concurrent fleet
goals, so Mac time was a single slot that arrived late. That is why the Mac legs
are leg A only.

Each verdict below states which host produced it. No verdict mixes hosts for its
leg A/leg B pair, which is the one rule the method cannot bend.

## Level 2 result — by how much

| benchmark | leg A | leg B | verdict |
|---|---|---|---|
| `bench_stokes_first` | `2.82e-16`, x86_64 | **685/2238 differ, worst `9.998e-01`** | **STALE, O(1)** |
| `bench_oblique_shock` | exact, 0/2968, aarch64 **and** x86_64 | 0/2968 numeric, 1 added field | **REPRODUCES** |
| `bench_prandtl_meyer` | exact, 0/16069, aarch64 | not run | leg A only — WITHHELD |
| `bench_sedov_blast` | **2/6606 differ, worst `4.03e-05`**, aarch64 | not run | **LEG A FAILS — non-determinism** |
| 6 others | not run | not run | Level 1 only — WITHHELD |

### `bench_stokes_first` — STALE, by O(1)

Re-derived from the three directories that benchmark already committed for §7.4
(`out/superseded_ny32` as the committed records,
`out/hostcmp/x86_64-linux_at-8bce9f5` as leg A, `out/x86` as leg B — all x86_64
Linux), scored by `tools/compare_audit_records.py`:

| leg | compared values | differing | worst relative difference | class |
|---|---:|---:|---:|---|
| A (at `8bce9f5`) | 2238 | 1 | `2.82e-16` | reproduces, to f64 round-off |
| B (today's tree) | 2238 | 685 | `9.998e-01` | **material** |

Leg A agrees to `2.82e-16` — the f64 round-off floor — from a *different*
architecture than the records came from. Leg B, same host and cases, differs in
**685 of 2238** values, worst relative difference **0.9998**, at
`time_ny32_k01920.json/samples[0]/drho_rel_max`. The committed numbers are not
what today's tree produces, the machine is not the explanation, and the
magnitude is O(1) — not a tolerance question.

This also validates the tooling against a known answer before it is trusted
anywhere else: it returns §7.4's published verdict without being told it.

### `bench_oblique_shock` — REPRODUCES. The source moved; the digits did not.

The most important single result in this audit, because it is the one that says
the gate over-reports and that measurement is therefore not optional.

| leg | host | compared values | differing | worst |
|---|---|---:|---:|---:|
| A at `13ac61e` | aarch64 `mini-2` | 2968 | 0 | `0.0` |
| A at `13ac61e` | x86_64 elizabeth-hpc | 2968 | 0 | `0.0` |
| B at `7925717` | x86_64 elizabeth-hpc | 2968 | 0 numeric | `0.0` |

Leg A is **bit-exact on both architectures**. Leg B's only difference from the
committed records is a `max_secs` field that today's record carries and the
committed one does not — a schema addition, with every one of 2968 compared
values identical. `field_onepoint_m3_t20_n64.csv` is byte-identical throughout.

So `bench_oblique_shock` is one of the four benchmarks whose fingerprint
differed *at the merge that landed its records* — and its numbers are
nevertheless fine. Level 1 flagged it; Level 2 cleared it. **It does not need
re-running**, and its `GRACE` entry should be retired by re-cutting its stamp at
`HEAD` with `--reproduces verified`, not by a sweep.

### `bench_prandtl_meyer` — leg A exact, leg B WITHHELD

On `mini-2`, the records' own architecture, leg A at `9fb1a2c` reproduces the
committed records **exactly: 0 of 16069 compared values differ** across
`m3_t20`, `grid_n48`, `grid_n96`, `shakedown_n64` and `field_m3_t20.csv`, with
the CSV byte-identical.

That establishes the precondition and nothing more: these records are
reproducible from the tree that made them, so if a leg B later differs, the
difference is attributable to the source change. **Whether the digits have since
moved is not measured, and no magnitude is claimed.** The leg B pair was running
on elizabeth-hpc as job `7696` and did not finish inside this goal's budget —
`m3_t20` alone reached only step 1000 of its 1500 s cap in 269 s, and the four
cases times two legs do not fit.

### `bench_sedov_blast` — leg A FAILS. A worse finding than staleness.

On `mini-2`, from the records' own revision `8953c30`, on the records' own
architecture, re-running `hllc_n100`, `hllc_n200` and `hllc_n400` did **not**
return the committed digits:

| record | compared | differing | worst relative difference |
|---|---:|---:|---:|
| `hllc_n100.json` | 2202 | 0 | `0.0` |
| `hllc_n200.json` | 2202 | **2** | **`4.03e-05`** |
| `hllc_n400.json` | 2202 | 0 | `0.0` |

Two values in `hllc_n200.json`, at `snapshots[3]/contours[0]/rays[7]`, differ by
`4.03e-05` — four orders of magnitude above the `1e-12` round-off threshold, so
this is not the machine. Same source, same architecture, same case, different
answer.

**A record set that cannot reproduce itself cannot be used to detect drift at
all**, so this is a stronger finding than any staleness. It is localised to a
contour-ray diagnostic rather than the solution fields, which points at the
contour extraction (an iterative/geometric search) rather than the solver, but
this audit did not chase it down. Its own FOLLOWUP below, and it should be fixed
*before* anyone re-runs and re-stamps that benchmark — re-stamping a
non-deterministic record set would just bless the noise.

### The remaining six — WITHHELD

`bench_billig_standoff`, `bench_carbuncle`, `bench_cfl_consistency`,
`bench_local_time_stepping`, `bench_riemann_suite` and `bench_verification` have
no case list in `tools/audit_record_provenance.sh` and were not rebuilt. Their
Level 1 verdict stands; no magnitude is claimed for any of them.

### A flaw in the audit script, found by running it

On `mini-2`, leg B at `7925717` failed to compile:
`error[E0432]: unresolved import cfd_solver::TimeTarget` in
`crates/cfd_output/src/snapshot.rs:23`. **This is not a broken `main`** — at
`7925717` `crates/cfd_solver/src/lib.rs:38–39` does declare `mod time_target`
and re-export it, and the same revision built and ran successfully on
elizabeth-hpc minutes later. The Mac failure is an artifact of
`tools/audit_record_provenance.sh` sharing one `CARGO_TARGET_DIR` across
revision exports on a cold cache. It cost this audit both Mac leg Bs, and it is
a FOLLOWUP.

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
3. **Six magnitudes are unmeasured, and two are half-measured.** Level 1 is
   complete; Level 2 fully resolves two benchmarks of ten. "The source moved" is
   demonstrably not "the answer changed" — `bench_oblique_shock` proves that
   directly — so the six untested benchmarks must not be read as stale, and
   `bench_local_time_stepping` (`Cargo.toml` only) is the most likely to be
   fine.
4. **Retroactive stamps are `unverified`, and that is load-bearing.** Every
   stamp written today names the revision history says produced the records; not
   one was confirmed by re-running. Stamping them `verified` would manufacture
   exactly the false assurance this work exists to remove.
5. **Every leg B ran on x86_64 Linux, never on the aarch64 Macs the records
   came from.** The leg As are same-architecture and exact, which is what makes
   them quotable, but no benchmark here has a Mac leg A/leg B *pair*; the Mac
   could not build today's tree (see the script flaw above). A same-architecture
   pair is strictly stronger evidence and is what every followup should use.
6. **`bench_sedov_blast`'s non-determinism undermines its own Level 1 row.** If
   a benchmark's records do not reproduce from their own tree, the fingerprint
   cannot tell drift from noise for it. The gate still correctly says "not
   known to reproduce"; it just cannot be the instrument that settles it.
