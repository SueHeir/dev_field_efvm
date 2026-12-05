# Record-provenance audit, 2026-12-05

**A report, not a repair.** No committed record, plot or pass band in this
repository was edited, re-scored or regenerated. Benchmarks were rebuilt and
re-run *into throwaway directories* — that is what Level 2 below is — and the
results compared; nothing was written back. Every non-reproducing benchmark
becomes its own named FOLLOWUP, because repairing one means re-running its sweep
and re-scoring its band against its own reference: a job per benchmark, not a
line in an audit.

**This document has two passes, and the second corrected the first.** The first
pass measured one benchmark at Level 2 and reported three further verdicts, one
of which — `bench_sedov_blast`'s "records do not reproduce from their own tree"
— was a method error and is withdrawn below. The second pass took Level 2 from
one measured benchmark to five, added a leg B at this branch's own tree for
four of them, and found that **four of the five benchmarks whose Level 1 row it
checked reproduce their committed records exactly**. Where the two passes
disagree, the second pass's numbers are the ones with a stated host, a stated
case list and a repeat-run control, and the first pass's claim is marked
withdrawn rather than quietly deleted.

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
this branch's tree. Paths, not the commit id: a commit id moves for a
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

Round-off is separated from a real change at a relative threshold of `1e-12`.

**Run leg A on the architecture the record itself declares.** An earlier version
of this document said a cross-architecture leg A "cannot be byte-identical" and
that the `1e-12` threshold absorbs the difference. The second pass measured that
claim and it is false by eight orders of magnitude: `bench_local_time_stepping`,
rebuilt on x86_64 from the very revision that produced its records, differs from
those (arm64) records in **52 179 of 338 772 values, worst `1.72e-04`** — while
on arm64 the same two legs are exact. A residual history is a sum over cells
whose ordering and FMA contraction differ between architectures, and the
difference compounds over thousands of steps; no sane round-off threshold
separates it from a real change.

The fix is not a looser threshold, which would hide real staleness. It is to
read the `arch` field the record carries and rebuild on that architecture. Both
of the second pass's corrections come from this one rule being broken: see
`bench_sedov_blast` below, where ignoring it produced a reported defect that
does not exist.

### Hosts

Level 2 ran on **both** available hosts, and which host ran which leg is not a
detail — it is the difference between two of the verdicts below being right and
being wrong.

- **`mini-2` (Elizabeths-Mac-Mini-2, arm64 Darwin, M6)** — the leg A/leg B pair
  for `bench_local_time_stepping` (whose `data/gate.log` records it was captured
  through `mac-run`), and leg A for `bench_prandtl_meyer` and
  `bench_oblique_shock`.
- **elizabeth-hpc (x86_64 Linux)** — the leg A/leg B pairs for
  `bench_oblique_shock` and `bench_sedov_blast` (whose committed records declare
  `arch: x86_64`), the `bench_stokes_first` re-derivation, and the
  cross-architecture `bench_local_time_stepping` pair quoted above as evidence
  that crossing architectures is not a round-off question.

`mini-1` was unusable for both windows (`BAD — cargo -V failed/hung: timeout`:
ssh connects, every user binary hangs at dyld start) and `mini-2` sat at
`active=4/4` from concurrent fleet goals, so Mac time arrived in single slots.

**The claim "every committed record in this repository came off an Apple-silicon
Mac" was in the first pass of this document and is false.** It is true of
`bench_prandtl_meyer` and `bench_local_time_stepping`; it is not true of
`bench_sedov_blast`, whose own record says `arch: x86_64`, and it is what caused
the one wrong verdict here. Each benchmark's record set states its own
architecture, and that field, not an assumption about the fleet, is what selects
the leg A host.

Each verdict below states which host produced it. No verdict mixes hosts for its
leg A/leg B pair, which is the one rule the method cannot bend.

## Level 2 result — by how much

Every leg B below ran at **`727c393`**, this branch's tree — the tree the
stamps fingerprint — except `bench_stokes_first`'s, which is re-derived from
directories that benchmark already committed. A leg B at some other revision
measures a real thing but does not speak to the stamp in hand, which is what
limited the first pass.

| benchmark | leg A (records' own revision) | leg B (this branch's tree) | verdict |
|---|---|---|---|
| `bench_stokes_first` | exact to `2.82e-16`, x86_64 | **685/2238 differ, worst `9.998e-01`** | **STALE, O(1)** |
| `bench_local_time_stepping` | exact, 0/338 772, arm64 | exact, 0/338 772, arm64 | **REPRODUCES** |
| `bench_oblique_shock` | exact, 0/2968, arm64 **and** x86_64 | exact, 0/2968, x86_64 | **REPRODUCES** |
| `bench_sedov_blast` | exact, 0/13 212, x86_64 | exact, 0/13 212, x86_64 | **REPRODUCES** (6 of 13 cases) |
| `bench_prandtl_meyer` | exact, 0/16 069, arm64 | not run | leg A only — WITHHELD |
| 5 others | not run | not run | Level 1 only — WITHHELD |

Six of ten benchmarks now have a Level 2 verdict and **four of the six have a
same-host leg A/leg B pair**, which the first pass had for none. One is stale.
Three reproduce. One has leg A only. Five are untested.

The headline the first pass wrote — "all ten have drifted, four landed stale" —
is correct at Level 1 and must not be read as a statement about digits. Of the
four benchmarks whose *fingerprint* already differed at the merge that landed
their records (`bench_billig_standoff`, `bench_oblique_shock`,
`bench_prandtl_meyer`, `bench_stokes_first`), two are now measured and they
split: `bench_stokes_first` is stale by O(1), `bench_oblique_shock` reproduces
bit-for-bit. On the evidence in hand, "landed stale" at Level 1 predicts a moved
digit in **one of the two cases where it has been checked**, so it is a trigger
to measure, never a verdict — and `bench_local_time_stepping` and
`bench_sedov_blast`, flagged by Level 1 for post-merge drift rather than at the
merge, both reproduce as well. Three of the four benchmarks measured for drift
were fine.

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
| A at `13ac61e` | arm64 `mini-2` | 2968 | 0 | `0.0` |
| A at `13ac61e` | x86_64 elizabeth-hpc | 2968 | 0 | `0.0` |
| B at `7925717` | x86_64 elizabeth-hpc | 2968 | 0 numeric | `0.0` |
| B at **`727c393`** (this branch) | x86_64 elizabeth-hpc | 2968 | **0** | `0.0` |

Leg A is **bit-exact on both architectures**. The second pass added the leg B
the first pass was missing: at `727c393`, the tree this branch's stamp actually
fingerprints, every one of 2968 compared values is identical and
`field_onepoint_m3_t20_n64.csv` is byte-identical. (The earlier leg B at
`7925717` also matched numerically; its one difference was a `max_secs` field
that revision's record carries and the committed one does not — a schema
addition, not a digit.)

So `bench_oblique_shock` is one of the four benchmarks whose fingerprint
differed *at the merge that landed its records* — and its numbers are
nevertheless fine, against this branch's tree and not merely against some
intermediate revision. Level 1 flagged it; Level 2 cleared it. **It does not
need re-running.** Its stamp now says `reproduces: verified`; it stays in
`GRACE` only because a stamp re-cut at this branch tip would fail the next time
`main` touches `crates/`, which is the same afternoon.

### `bench_local_time_stepping` — REPRODUCES, and the binary proves it

The cheapest benchmark in the audit to settle (its whole committed record set is
one invocation, ~30 s of solver time) and the mildest Level 1 case: only
`Cargo.toml` moved, `crates/` did not. It was measured on `mini-2`, the arm64
host its own `data/gate.log` records the numbers were captured on through
`mac-run`.

| leg | host | compared values | differing | worst | byte-identical files |
|---|---|---:|---:|---:|---:|
| A at `f3c2f6c` | arm64 `mini-2` | 338 772 | 0 | `0.0` | 9/10 |
| B at `727c393` | arm64 `mini-2` | 338 772 | 0 | `0.0` | 9/10 |
| A at `f3c2f6c` | x86_64 elizabeth-hpc | 338 772 | **52 179** | **`1.72e-04`** | 8/10 |
| B at `727c393` | x86_64 elizabeth-hpc | 338 772 | **52 179** | **`1.72e-04`** | 8/10 |

On the records' own architecture both legs are exact across all ten record
files — the four residual histories, the three `sod` residual histories and
`summary.csv` — with nine of ten byte-identical. (`summary.csv` is the tenth;
its only difference is the `secs` column, which is a wall-clock timing and is
reported as not compared.)

**A stronger statement than either comparison:** at both revisions, on both
architectures, the benchmark compiles to a *byte-identical binary* — sha256
`76d501ac…` on arm64, `ff96bd68…` on x86_64, the same hash at `f3c2f6c` and at
`727c393`. The `Cargo.toml` change Level 1 flagged therefore cannot move these
digits, independently of any run. That is the cleanest possible demonstration
that Level 1 over-reports: it fingerprints the manifest because a manifest can
change a recorded digit, and here provably did not.

The x86_64 rows are the evidence for the architecture rule stated in the method.
The two x86_64 legs are identical *to each other* — same 52 179 values, same
worst `1.72e-04` — so the source change contributes nothing; the entire
disagreement is the architecture. A cross-architecture leg A would have declared
this benchmark non-reproducible at `1.72e-04`, eight orders above the `1e-12`
threshold, and been wrong.

### `bench_prandtl_meyer` — REPRODUCES, on the records' own host

| leg | host | compared values | differing | worst |
|---|---|---:|---:|---:|
| A at `9fb1a2c` | arm64 `mini-2` | 16 069 | 0 | `0.0` |
| B at `6cfef4c` (this branch) | arm64 `mini-2` | 16 069 | **0** | `0.0` |

Both legs ran on `mini-2`, the architecture every record in `results/` declares,
and both return the committed records exactly across `m3_t20`, `grid_n48`,
`grid_n96`, `shakedown_n64` and `field_m3_t20.csv`, with the CSV byte-identical.

The first pass had leg A only: its leg B was running on elizabeth-hpc as job
`7696` and did not fit the budget — which was the right call to abandon for a
second reason it did not know, since elizabeth-hpc is the wrong architecture for
this record set. On `mini-2` the whole pair takes 90 s of wall-clock.

Leg B ran at `6cfef4c` rather than `727c393` because the Mac clones the pushed
branch and the branch had advanced. The two revisions have **identical git
object ids for all five fingerprinted source paths** (`crates` `9ec5e0c8`,
`Cargo.toml` `d51e0aa1`, `Cargo.lock` `ed9f21e9`, `main.rs` `6f3caf2a`, `pm.rs`
`51d20b27`), so the leg speaks to this branch's stamp exactly as if it had run
at `727c393`. That equality is the whole reason this gate fingerprints paths
instead of commit ids.

**Not measured:** `grid_n384` (a 3600 s cap) and the five 192-cell
matrix/diagnostic cases are omitted from the audit case list, so this verdict
covers four of the benchmark's nine case records. Those six are WITHHELD.

### `bench_sedov_blast` — the first pass's worst finding does not exist

The first pass reported this benchmark's records as **non-reproducible from
their own revision** — "a worse finding than staleness" — on the strength of two
values in `hllc_n200.json`, at `snapshots[3]/contours[0]/rays[7]`, differing by
`4.03e-05` when rebuilt at `8953c30` on `mini-2`. **That verdict is withdrawn.**
It was a method error, and it is worth spelling out because it is the same error
anyone repeating this audit will make.

The committed record declares its own architecture:
`examples/bench_sedov_blast/out/hllc_n200.json` carries `"arch": "x86_64"`. The
first pass rebuilt leg A on an arm64 Mac, on the stated assumption that every
committed record in this repository came off Apple silicon. For this benchmark
that assumption is false, and the record says so.

Rebuilt on x86_64 instead — the records' own architecture, same host for both
legs:

| leg | host | cases | compared values | differing | worst |
|---|---|---:|---:|---:|---:|
| A at `8953c30` | x86_64 elizabeth-hpc | 6 | 13 212 | **0** | `0.0` |
| B at `727c393` | x86_64 elizabeth-hpc | 6 | 13 212 | **0** | `0.0` |
| A at `8953c30` | arm64 `mini-2` | 1 | 2202 | 2 | `4.03e-05` |

The six cases are `hllc_n100`, `hllc_n200`, `ugen_n200`, `rdep2_n200`,
`rdep8_n200` and `rdepfix_n200` — every rung at `N ≤ 200`. The seven expensive
cases (`hllc_n400`, `hllc_n800`, `muscl_n400`, `ugen_n400`, the two `amr_n400`
variants and `rdepfix_n400`) did not fit the budget and are WITHHELD; a run of
the full thirteen was started and killed when `hllc_n800` alone outran the time
left.

And the non-determinism claim was tested directly rather than inferred. The same
binary was run **three times on each host** on the `hllc_n200` case; on both
hosts all three runs agree with each other in all 2202 compared values. The solver is run-to-run
deterministic, so the arm64 disagreement is not noise:

| probe | runs | compared values | differing |
|---|---:|---:|---:|
| `8953c30` on elizabeth-hpc (x86_64) | 3 | 2202 | 0 |
| `8953c30` on `mini-2` (arm64) | 3 | 2202 | 0 |

**What is left is a real but much narrower finding.** A contour-ray diagnostic
disagrees between architectures by `4.03e-05` while the solution fields it is
extracted from agree to f64 round-off. That is a geometric/iterative search
amplifying a `~1e-16` input difference by eleven orders of magnitude, which
makes `contours[*]/rays[*]` unusable as a cross-platform comparison quantity and
is worth fixing on its own merits. It is not an invalid record set, and it does
not block re-running or re-stamping. Its FOLLOWUP is renamed accordingly.

### The remaining five — WITHHELD

`bench_billig_standoff`, `bench_carbuncle`, `bench_cfl_consistency`,
`bench_riemann_suite` and `bench_verification` were not rebuilt. Their Level 1
verdict stands; **no magnitude is claimed for any of them**, and given that four
of the five benchmarks measured for drift turned out fine, they must not be read
as stale.

Each has a concrete reason it was not cheap, and the reasons differ enough to be
worth recording for whoever picks them up:

- **`bench_cfl_consistency`** needs `--features mpi_backend`, and therefore a
  p4est install. It cannot run on the Macs at all (fleet policy: no p4est
  there), so both of its legs must be elizabeth-hpc.
- **`bench_riemann_suite`** commits a single `results.json` that is **not
  written by the benchmark binary** — `sweep.py` derives it from 40 per-case
  JSONs under `out/`, and `out/` is not committed. A Level 2 leg therefore needs
  the whole 5×2×4 matrix *plus* the Python recompute stage (numpy/matplotlib),
  not just a binary and a case list. That is a structural observation about
  auditability, not a criticism of the benchmark: a committed record derived by
  a script from uncommitted intermediates costs strictly more to verify than one
  the binary writes directly. `tools/audit_record_provenance.sh` now carries its
  matrix driver, so the remaining work is the recompute stage.
- **`bench_verification`** carries MPI rank-invariance records at `np1`, `np2`
  and `np4`; reproducing them means reproducing a rank decomposition, which is
  Linux-only here and is the one record set where "same host" also has to mean
  "same rank count".
- **`bench_billig_standoff`** and **`bench_carbuncle`** are the two expensive
  2-D sets (a Mach-6 blunt body to `r80`, a Mach-20 cylinder). They are a
  compute budget, not a tooling problem.

### Two flaws in the audit script, found by running it — both now fixed

**One shared `CARGO_TARGET_DIR`.** On `mini-2`, leg B at `7925717` failed to
compile: `error[E0432]: unresolved import cfd_solver::TimeTarget` in
`crates/cfd_output/src/snapshot.rs:23`. **This was not a broken `main`** — at
`7925717` `crates/cfd_solver/src/lib.rs:38–39` does declare `mod time_target`
and re-export it, and the same revision built and ran successfully on
elizabeth-hpc minutes later. The script shared one target directory across
revision exports, on the argument that cargo keys a path dependency's
fingerprint on its path and so cannot confuse two exports. That argument was
wrong on a cold cache, and it cost the first pass both of its Mac leg Bs. The
script now uses one target directory per revision: a full rebuild per revision,
and the failure mode gone. The second pass ran four Mac legs with no recurrence.

**A comparator that could not read a CSV's columns.** `IGNORE_KEYS` drops
timing and host *keys* from a JSON record, but a CSV has no keys, so a `secs`
column made every comparison of `bench_local_time_stepping`'s `summary.csv`
report a material difference of order 0.1 — for a wall-clock number. That alone
ruled out the cheapest benchmark in the audit for a reason unrelated to its
digits. `tools/compare_audit_records.py` now drops timing and host columns by
name, **prints every name it dropped** with the comparison, and refuses to treat
a numeric first row as a header so that no data row can nominate the columns to
skip. `tools/test_compare_audit_records.py` pins both directions: `secs` is
dropped; `max_secs`, `steps` and every observable are not.

## What landed, and what it does and does not prove

`ci/assert-record-provenance.py` now fails when a record-bearing benchmark has
no stamp, or when a stamp's fingerprint no longer matches the tree. All ten
benchmarks above are in its `GRACE` list with a reason and a followup goal id,
because all ten had already drifted before the gate existed: a gate that turns a
dozen concurrent goals red for a defect none of them caused is a gate somebody
deletes.

**Four of the ten are measured-good and still graced, and that is deliberate.**
`bench_local_time_stepping`, `bench_oblique_shock`, `bench_prandtl_meyer` and
`bench_sedov_blast` reproduce their committed records against this branch's own
tree, and their stamps now say `reproduces: verified` with the hosts, case
lists and value counts in the `note`. Dropping them out of `GRACE` would mean
re-cutting their fingerprints at this branch tip — and a fingerprint cut at a
branch tip goes red the next time `main` touches `crates/`, which at a dozen
concurrent benchmark goals a day is the same afternoon. Merging that would turn
the whole repository red for benchmarks that are fine. Their followups re-cut
the stamps against a settled tree; the measurement meanwhile lives in the stamp
and in the grace reason, where nothing loses it.

**Be clear about what that means today: the gate still asserts nothing positive
about the ten existing record sets.** What it does assert, from this commit
onward:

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
   numbers came from, never that the numbers are right. Only a re-run against
   the benchmark's own reference does that, and nothing here re-scored a band.
2. **`crates/` is fingerprinted whole.** A change to an unrelated crate reads as
   drift for every benchmark. This over-reports by design — per-crate
   granularity would invite an argument about which crate a benchmark "really"
   uses, and that argument is how a check gets weakened. The cost is now
   measured rather than asserted: of the five benchmarks whose Level 1 row was
   checked at Level 2, **four were fine**.
3. **Five magnitudes are unmeasured.** Level 1 is complete; Level 2 resolves
   five benchmarks of ten, and two of those five cover part of their case list
   (`bench_sedov_blast` 6 of 13 cases, `bench_prandtl_meyer` 4 of 9 record
   cases). The five untested benchmarks must not be read as stale.
4. **Every stamp's fingerprint is still cut at the records' own revision, not
   at this tree.** Four now carry `reproduces: verified`, which is exactly as
   strong as its `note`: it means *these digits were reproduced from this
   fingerprint, on a named host, for a named case list*. It does not mean the
   benchmark is validated, and it does not retire the grace entry.
5. **No benchmark has both a same-architecture pair and a complete case list.**
   The second pass fixed the first half of the first pass's weakness here —
   there are now four same-host leg A/leg B pairs, two of them on arm64 — but
   the audit case lists are shortened for the expensive rungs by design, and a
   complete re-run is a re-run, which this report is not.
6. **Three of the audit's own verdicts have now been wrong at some point.** The
   first pass's `bench_sedov_blast` non-determinism finding, its claim that all
   records came off Apple silicon, and its claim that a cross-architecture leg A
   differs only at round-off were each confidently stated and each false. All
   three came from one root cause: reasoning about where a number came from
   instead of reading the `arch` and `host` fields the record carries. Any
   future pass should start by reading those fields for every record set,
   and should treat any single-leg measurement with suspicion.
7. **Two benchmarks' records are harder to audit than the others, structurally.**
   `bench_riemann_suite`'s committed `results.json` is derived by `sweep.py`
   from uncommitted per-case JSONs, and `bench_cfl_consistency` needs a p4est
   build that the Macs cannot provide. Neither is a defect, but a record the
   binary writes directly is strictly cheaper to verify than one a script
   assembles, and that is worth knowing when a new benchmark chooses its
   record format.

## Followups, one per benchmark

These are the goal ids `ci/assert-record-provenance.py` names in each `GRACE`
entry, so the gate and this report cannot drift apart. Four kinds, and the kind
matters — handing a "re-run and re-stamp" goal to a benchmark that only needs a
re-stamp wastes a sweep and risks re-scoring a band that was fine.

**Needs a re-run, because its digits are measured to have moved:**

- `cfd-efvm-stokes-first-rerun-and-restamp` — leg B differs in 685 of 2238
  values, worst `9.998e-01`. The one genuinely stale record set in the audit.

**Needs only a re-stamp at a settled tree, because the digits are measured not
to have moved:**

- `cfd-efvm-local-time-stepping-restamp-verified` — exact both legs on arm64,
  0 of 338 772; both revisions compile to a byte-identical binary.
- `cfd-efvm-oblique-shock-restamp-verified` — exact both legs, 0 of 2968, leg A
  on both architectures.
- `cfd-efvm-prandtl-meyer-restamp-verified` — exact both legs on arm64, 0 of
  16 069 over four of nine case records.
- `cfd-efvm-sedov-blast-restamp-verified` — exact both legs on x86_64 over the
  cheap end of its case list; see the architecture note below.

**Unmeasured, so neither is known yet. Measure before deciding:**

- `cfd-efvm-billig-standoff-rerun-and-restamp`
- `cfd-efvm-carbuncle-rerun-and-restamp`
- `cfd-efvm-cfl-consistency-rerun-and-restamp` (needs p4est; Linux only)
- `cfd-efvm-riemann-suite-rerun-and-restamp` (needs the matrix *and* the
  `sweep.py` recompute stage, because the committed record is derived)
- `cfd-efvm-verification-rerun-and-restamp` (MPI; "same host" must also mean
  "same rank count")

**A defect in its own right, found by this audit and not a staleness at all:**

- `cfd-efvm-sedov-blast-contour-arch-sensitivity` — a contour-ray diagnostic
  disagrees by `4.03e-05` between arm64 and x86_64 while the fields it is
  extracted from agree to `~1e-16`. Fix the amplification, or stop treating
  `contours[*]/rays[*]` as a cross-platform comparable.
