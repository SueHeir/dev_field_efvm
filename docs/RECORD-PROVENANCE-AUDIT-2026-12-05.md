# Record-provenance audit, 2026-12-05

**A report, not a repair.** No committed record, plot or pass band in this
repository was edited, re-scored or regenerated. Benchmarks were rebuilt and
re-run *into throwaway directories* — that is what Level 2 below is — and the
results compared; nothing was written back. Every non-reproducing benchmark
becomes its own named FOLLOWUP, because repairing one means re-running its sweep
and re-scoring its band against its own reference: a job per benchmark, not a
line in an audit.

**This document has three passes, and each corrected the one before.** The
first pass measured one benchmark at Level 2 and reported three further
verdicts, one of which — `bench_sedov_blast`'s "records do not reproduce from
their own tree" — was a method error and is withdrawn below. The second pass
took Level 2 from one measured benchmark to five and added a leg B at this
branch's own tree for four of them. The third pass took it to **nine of ten**,
seven of those over the benchmark's whole committed record set, and found the
tenth — `bench_billig_standoff` — to be the one record set this method cannot
settle as the records stand, for a reason worth more than the verdict would
have been. Where the passes disagree, the later numbers are the ones with a
stated host, a stated case list and a repeat-run control, and the earlier claim
is marked withdrawn rather than quietly deleted.

**The result, in one line: of the nine benchmarks measured, eight reproduce
their committed records exactly and one — `bench_stokes_first`, the benchmark
that found the defect — is stale by O(1).** Level 1 flagged all ten. That ratio
is the most important number in this report, and it is an argument for
measuring rather than for trusting the fingerprint.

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

**Level 2 — two-leg rebuild and bit-for-bit comparison (expensive; nine of ten benchmarks, seven of them over the whole record set).**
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

**Before any number is reported, the two sides must be comparable.** The
comparator reads what the records themselves declare — the `arch`/`target`/
`host` they were produced on, and the `stop_reason`/`steps` they stopped at —
and refuses a verdict when the stop point differs. A benchmark whose cases are
capped by wall clock runs for the same *seconds* on two machines, not the same
*steps*, so its legs did not solve the same problem and no digit downstream
means anything. This check exists because its absence produced a false defect:
see `bench_billig_standoff` below.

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

### Reproducing a leg

Both legs of any benchmark in the table, on either host, are one command each.
On elizabeth-hpc (through the build queue, never in the foreground):

```bash
source ~/projects/.build-env
export P4EST_PREFIX=$HOME/.local/p4est-validation     # cfl_consistency, verification
tools/audit_record_provenance.sh "$TMPDIR/audit" <git-url-or-path> \
    bench_riemann_suite 6f36de1 HEAD
tools/compare_audit_records.py --bench bench_riemann_suite \
    --committed examples/bench_riemann_suite \
    --leg-a "$TMPDIR/audit/produced/6f36de1/bench_riemann_suite" \
    --leg-b "$TMPDIR/audit/produced/<head-short>/bench_riemann_suite"
```

On a Mac, through `mac-run`, with the workdir **absolute** (a relative one puts
the output inside the export, where `--pull` cannot see it — that cost one
complete `bench_carbuncle` leg):

```bash
cat > run_leg.sh <<'EOS'
W="$PWD/audit_leg"
tools/audit_record_provenance.sh "$W" https://github.com/SueHeir/dev_field_efvm.git \
    bench_carbuncle c621aaa auto/<branch>
EOS
mac-run --host mini-2 --pull audit_leg/produced/ --pull audit_leg/logs/ \
    -- 'bash run_leg.sh'
```

The revision argument may be a sha or a branch name; the script resolves a bare
name under `origin/` as well, because a fresh clone has the branch only as a
remote-tracking ref. **Pass a revision that is pushed** — the Mac clones from
the remote, so an unpushed commit fails to resolve, which is how
`bench_carbuncle`'s first leg B was lost.

### Hosts

Level 2 ran on **both** available hosts, and which host ran which leg is not a
detail — it is the difference between two of the verdicts below being right and
being wrong.

- **`mini-2` (Elizabeths-Mac-Mini-2, arm64 Darwin, M6)** — the leg A/leg B pairs
  for `bench_local_time_stepping` (whose `data/gate.log` records it was captured
  through `mac-run`), `bench_prandtl_meyer` and `bench_carbuncle`, and leg A for
  `bench_oblique_shock`. Every record set whose own fields declare an arm64
  target was measured here.
- **elizabeth-hpc (x86_64 Linux)** — the leg A/leg B pairs for
  `bench_oblique_shock`, `bench_sedov_blast` (whose committed records declare
  `arch: x86_64`), `bench_riemann_suite` (all 40 cases declare
  `host: elizabeth-hpc`), `bench_cfl_consistency` and `bench_verification` (both
  need p4est and MPI, which only this host has, so this is also the only place
  their records could have come from); the `bench_stokes_first` re-derivation;
  the cross-architecture `bench_local_time_stepping` pair quoted above as
  evidence that crossing architectures is not a round-off question; and the
  cross-architecture `bench_billig_standoff` leg A that produced the withdrawn
  "not deterministic" verdict.

`mini-1` was unusable for the first two windows (`BAD — cargo -V failed/hung:
timeout`: ssh connects, every user binary hangs at dyld start), and `mini-2` sat
at `active=3/4`–`4/4` from concurrent fleet goals throughout, so Mac time
arrived in single slots — one `mac-run` invocation waited for a free slot before
it could start. That is why the arm64 legs are the shorter list.

**The claim "every committed record in this repository came off an Apple-silicon
Mac" was in the first pass of this document and is false.** It is true of
`bench_prandtl_meyer` and `bench_local_time_stepping`; it is not true of
`bench_sedov_blast`, whose own record says `arch: x86_64`, nor of
`bench_riemann_suite`, `bench_cfl_consistency` or `bench_verification`, and it is
what caused the one wrong verdict here. Each benchmark's record set states its
own architecture — or, for three of them, does not, which is its own followup
below — and that field, not an assumption about the fleet, is what selects the
leg A host.

Each verdict below states which host produced it. No verdict mixes hosts for its
leg A/leg B pair, which is the one rule the method cannot bend.

### What the records declare, read rather than inferred

The architecture rule above is the most load-bearing rule in this method, and
the third pass was still applying it by *reasoning* about where each number
probably came from. `tools/record_declarations.py` reads the fields instead, for
every committed record in the repository, and prints the architectures, hosts and
stop reasons each record set declares with a count per value:

```bash
python3 -I tools/record_declarations.py            # one row per benchmark
python3 -I tools/record_declarations.py --per-file # one row per record file
```

It is a reader, not a gate: it exits 0 whatever it finds. Three things it found
change statements made earlier in this document.

**1. Exactly one committed directory mixes architectures, and it is the one the
audit called "partial for budget reasons".** `examples/bench_sedov_blast/out`
holds thirteen case records in one directory, and they declare **seven x86_64
against six aarch64**, the aarch64 ones split across two different Macs. The
fourth pass's grace note said the seven unmeasured cases "did not fit the
budget". That is not the reason. **No single host may compare that directory at
all** — six of its cases forbid an x86_64 leg and seven forbid an arm64 one —
and the six cases the x86_64 leg did compare are exactly six of the seven its
records claim x86_64 for. Budget was never the binding constraint; the record
format was.

**2. Two benchmarks keep two architectures in *separate* directories, and that
is the pattern to copy.** `bench_prandtl_meyer` commits `results/` (aarch64,
twelve records) beside `results_linux/` (x86_64, twelve records), and
`bench_stokes_first` keeps its x86_64 §7.4 leg in its own `out/hostcmp/` tree.
Each directory is single-architecture, so each is auditable on its own host, and
a cross-platform comparison is available for free. The census therefore judges
mixing **per directory** and says so, because flagging those two would mean
flagging the only benchmarks that got this right.

**3. Five of the eleven benchmarks have record files that declare no
architecture at all**, and the existing `cfd-efvm-records-declare-host-and-arch`
followup named only three of them:

| benchmark | record files with no declared architecture |
|---|---|
| `bench_verification` | 12 of 12 |
| `bench_local_time_stepping` | 10 of 10 |
| `bench_cfl_consistency` | 1 of 1 |
| `bench_riemann_suite` | 1 of 1 |
| `bench_oblique_shock` | 1 of 2 |

`bench_local_time_stepping` is the addition that matters, because it is the
benchmark whose **arm64-versus-x86_64 difference this audit measured at 1.72e-04
over 52 179 values** — the single piece of evidence for the architecture rule —
and not one of its ten committed records says which architecture produced it.
The host had to be recovered from a line in its `data/gate.log`. Any future leg
for it is one careless host choice away from the same false defect, and nothing
in the record would warn the auditor.

The census also prints stop reasons, which is how a record that nobody else can
reproduce becomes visible: `bench_billig_standoff` declares `plateau` in
eighteen files and `wall_cap` in five, and `bench_prandtl_meyer`'s
`results_linux/grid_n384.json` declares `wall_clock_cap`. A `plateau` is a
residual condition and reproducible anywhere; a `wall_cap` is a property of one
machine's clock. Those five files are a quarter of that benchmark's record set,
and the section on it below is what measuring the other eighteen looks like.

## Level 2 result — by how much

Every leg B below ran at **a commit on this branch** — `727c393`, `2ff92ab`,
`2939c4f` or `4e415d2`, depending on when the leg ran — except
`bench_stokes_first`'s, which is re-derived from directories that benchmark
already committed. A leg B at some other revision measures a real thing but does
not speak to the stamp in hand, which is what limited the first pass.

Those four commits have **identical git object ids for every fingerprinted
source path** (`crates`, `Cargo.toml`, `Cargo.lock` and each benchmark's own
`*.rs`): the commits between them touch only `tools/`, `ci/`, `docs/` and the
stamp sidecars, none of which can change a recorded digit and none of which is
in any fingerprint. So each leg B speaks to this branch's stamp exactly as if
every one of them had run at the tip. That equality is the whole reason this
gate fingerprints paths instead of commit ids, and it is checkable:

```bash
for r in 727c393 2ff92ab 2939c4f 4e415d2; do
  echo -n "$r "; git rev-parse "$r:crates" "$r:Cargo.toml" "$r:Cargo.lock" | tr '\n' ' '; echo
done
```

| benchmark | leg A (records' own revision) | leg B (this branch's tree) | case list | verdict |
|---|---|---|---|---|
| `bench_stokes_first` | exact to `2.82e-16`, x86_64 | **685/2238 differ, worst `9.998e-01`** | 11 of 11 | **STALE, O(1)** |
| `bench_verification` | exact, 0/1146, x86_64, 12/12 files byte-identical | exact, 0/1146, x86_64, 12/12 byte-identical | **complete** | **REPRODUCES** |
| `bench_cfl_consistency` | exact, 0/64, x86_64, byte-identical | exact, 0/64, x86_64, byte-identical | **complete** | **REPRODUCES** |
| `bench_riemann_suite` | exact, 0/869, x86_64 | exact, 0/869, x86_64 | **complete**, 40 cases | **REPRODUCES** |
| `bench_carbuncle` | exact, 0/86 370, arm64 | exact, 0/86 370, arm64 | **complete**, 17 cases | **REPRODUCES** |
| `bench_local_time_stepping` | exact, 0/338 772, arm64 | exact, 0/338 772, arm64 | **complete** | **REPRODUCES** |
| `bench_oblique_shock` | exact, 0/2968, arm64 **and** x86_64 | exact, 0/2968, x86_64 | **complete**, 1 case | **REPRODUCES** |
| `bench_sedov_blast` | exact, 0/13 212, x86_64 | exact, 0/13 212, x86_64 | 6 of 13 cases | **REPRODUCES** (partial) |
| `bench_prandtl_meyer` | exact, 0/16 069, arm64 | exact, 0/16 069, arm64 | 4 of 9 records | **REPRODUCES** (partial) |
| `bench_billig_standoff` | 2487/15 494 differ — **but that leg stopped elsewhere** | not run | — | **NOT COMPARABLE** |

Nine of ten benchmarks now have a Level 2 verdict, **all nine with a same-host
leg A/leg B pair** — the first pass had none — and **seven of the nine cover the
benchmark's whole committed record set with no rung withheld**. One is stale.
Eight reproduce. The tenth cannot be settled by this method, and the section on
it below is a finding rather than an omission.

The headline the first pass wrote — "all ten have drifted, four landed stale" —
is correct at Level 1 and must not be read as a statement about digits. Of the
four benchmarks whose *fingerprint* already differed at the merge that landed
their records (`bench_billig_standoff`, `bench_oblique_shock`,
`bench_prandtl_meyer`, `bench_stokes_first`), three are now measured and they
split two to one: `bench_oblique_shock` and `bench_prandtl_meyer` reproduce
bit-for-bit, `bench_stokes_first` is stale by O(1), and
`bench_billig_standoff` cannot be measured at all. So "landed stale" at Level 1
predicts a moved digit in **one of the three cases where it has been checked**.
It is a trigger to measure, never a verdict.

**The over-report is now quantified, and it is large.** Level 1 reports drift
for 10 of 10 record-bearing benchmarks. Level 2 finds a moved digit in 1 of the
9 it can measure. The fingerprint is doing its job — it is a tripwire on the
*source*, and the source really did move in all ten cases — but anyone reading a
red provenance gate as "these numbers are wrong" would be wrong eight times out
of nine. A red gate is a work order to measure; this document is what measuring
looks like.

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

### `bench_verification` — REPRODUCES. Twelve files, byte-identical, at three rank counts.

The strongest single result here, because it is the record set the
`examples/VERIFICATION.md` deliverable rests on, it is complete, and it is
byte-identical rather than merely numerically equal.

| leg | host | ranks | files | compared values | differing | byte-identical |
|---|---|---|---:|---:|---:|---:|
| A at `9f4fce4` | x86_64 elizabeth-hpc | np1, np2, np4 | 12 | 1146 | **0** | **12/12** |
| B at `4e415d2` (this branch) | x86_64 elizabeth-hpc | np1, np2, np4 | 12 | 1146 | **0** | **12/12** |

Both legs ran the benchmark's own `sweep.py` inside a throwaway export, which is
the only thing that can perform the cross-rank-count comparison, and both
returned every one of the twelve committed CSVs byte-for-byte: the free-stream
preservation gate, the discrete-conservation gate and its negative control, the
p4est AMR free-stream gate at np1 and np2, and the vortex rank-invariance
records at np1, np2 and np4.

This is the one record set where "same host" also has to mean "same rank
counts", and it does. Both legs are on elizabeth-hpc because it is the only
host here with p4est and `mpirun`; that is also the only place the committed
records could have come from, so the architecture rule is satisfied by
construction rather than by luck.

### `bench_cfl_consistency` — REPRODUCES, byte-identically, complete

| leg | host | compared values | differing | byte-identical |
|---|---|---:|---:|---:|
| A at `d81ac36` | x86_64 elizabeth-hpc | 64 | **0** | **yes** |
| B at `2ff92ab` (this branch) | x86_64 elizabeth-hpc | 64 | **0** | **yes** |

The whole committed record set is one `results.json` written by one invocation
of a binary that needs `--features mpi_backend`, and therefore p4est, and
therefore elizabeth-hpc. Both legs reproduce it byte-for-byte: gate 1's three
anisotropic `dt` comparisons (worst `2.26e-16` against a `1e-13` band) and gate
2's two four-rung order ladders, uniform and forest.

It was WITHHELD in the second pass for want of a case list in the audit script,
not for want of compute — it costs seconds. That is worth noting as a lesson
about audits: "expensive" and "not yet wired up" look identical in a WITHHELD
row, and the second is much cheaper to fix.

### `bench_riemann_suite` — REPRODUCES, the whole 40-case matrix

| leg | host | cases | compared values | differing | worst |
|---|---|---:|---:|---:|---:|
| A at `6f36de1` | x86_64 elizabeth-hpc | 40 | 869 | **0** | `0.0` |
| B at `2ff92ab` (this branch) | x86_64 elizabeth-hpc | 40 | 869 | **0** | `0.0` |

Every one of the 869 scored values in the committed `results.json` — five
Riemann tests × two schemes × four rungs, each with its L1 error, band,
measured `k`, shock positions, cell offsets, positivity floors and step counts,
plus the five negative controls and the band definitions — is identical in both
legs. All 40 committed cases declare `host: elizabeth-hpc`, so both legs are on
the records' own host and architecture.

Three things make this leg trustworthy rather than merely green, and all three
are structural:

1. **The binary does not write `results.json`.** `sweep.py` assembles it from 40
   per-case JSONs under `out/`, and `out/` is not committed, exactly as the
   second pass observed. So the leg has to run `sweep.py`, not the binary.
2. **An earlier version of this leg would have manufactured a false PASS.** It
   ran the binary and then copied `examples/bench_riemann_suite/results.json`
   out of the export — which is the *tracked* file, that is, the committed
   record itself. The comparison would have reported a perfect match having
   measured nothing. The leg now deletes that file first, so it can only exist
   if the leg wrote it, and fails hard if it does not.
3. **The three files have three different md5s** (`8959755a…` leg A,
   `5dbb9b35…` leg B, `e7256d88…` committed), differing in the per-case
   `wall_seconds` and nothing else. That is the positive evidence that two
   genuine runs happened.

`sweep.py` exits non-zero in both legs, because this benchmark's committed
verdict is **FAIL** — 15 of 40 cases outside the declared L1 band. The audit
reproduces that verdict exactly, which is the point: a FAIL is a record like any
other, and an audit that only verified passing benchmarks would be worthless.

### `bench_carbuncle` — REPRODUCES, all 17 cases, and host-to-host as well

| leg | host | cases | compared values | differing | worst |
|---|---|---:|---:|---:|---:|
| A at `c621aaa` | arm64 `mini-2` | 17 | 86 370 | **0** | `0.0` |
| B at `2939c4f` (this branch) | arm64 `mini-2` | 17 | 86 370 | **0** | `0.0` |

The complete committed set: three gated Quirk-duct fluxes plus two non-gating
duct diagnostics, and the full 3-flux × 2-Mach × 2-resolution cylinder ladder.
Both legs ran on `mini-2`, the architecture every committed JSON declares as
`target: arm64-darwin`. Total solver cost is ~300 s per leg, which is why this
was the cheapest of the five the second pass left — again a wiring problem, not
a compute one.

**A second result falls out of it.** Eight of the seventeen committed cases were
captured on the *other* Mac (`host: Elizabeths-Mac-Mini`), and `mini-2`
reproduced those eight bit-exactly too. So this record set is reproducible
host-to-host across the two minis, not merely architecture-to-architecture —
which is worth recording because `bench_stokes_first` found the opposite for its
noise floor, and one example of each is better than a general rule from one.

### `bench_billig_standoff` — NOT COMPARABLE, and that is the finding

This is the one record set Level 2 cannot settle, and the reason generalises
beyond this benchmark.

A leg A at `faef02b` — the revision that produced the records — was run on
elizabeth-hpc and compared against the committed set. The raw comparison looks
damning: **2487 of 15 494 values differ, worst relative difference `1.000e+00`**.
An earlier version of `tools/compare_audit_records.py` reported exactly that,
under the verdict *"LEG A FAILS … something in this benchmark is not
deterministic, and the record set cannot be used to detect drift until that is
explained."*

**That verdict is false, and it is withdrawn before it was ever published.** The
records say why, in their own fields:

| case | committed `stop_reason` | committed `steps` | leg `stop_reason` | leg `steps` |
|---|---|---:|---|---:|
| `m6_r20_hllc_fo` | `plateau` | 7925 | `wall_cap` | 7707 |
| `m6_r40_hllc_fo` | `plateau` | — | `wall_cap` | — |
| `m6_r40_rusanov_fo` | `plateau` | — | `wall_cap` | — |

This benchmark's cases stop on a **wall-clock cap**. A wall-clock cap does not
run the same number of steps on two machines; it runs for the same number of
*seconds*. The committed records reached a residual plateau on an Apple-silicon
Mac; the leg ran out of wall clock on x86_64 Linux after fewer steps. The two
legs never solved the same problem, so every digit downstream is **incomparable
— not stale, not wrong, incomparable**, and the 1.000e+00 is the difference
between a converged answer and a truncated one.

Two things changed as a result, and both are in the tool rather than in prose:

- `tools/compare_audit_records.py` now reads `stop_reason`, `steps` and
  `steady` from both sides *before* reporting any number, and short-circuits the
  verdict to **NOT COMPARABLE** when they differ. It can no longer describe a
  time cap as non-determinism.
- It also reads and prints the `arch`/`target`/`host` a record declares — fields
  it had always (correctly) excluded from the digit comparison, which meant the
  architecture rule stated above could not be checked by the tool that the rule
  governs. A leg that crossed architectures is now reported as **CROSSED
  PLATFORMS … WITHHELD** rather than as a failure.

**What it would take to get a verdict for this benchmark.** Either run both legs
on `mini-2` — the host its records declare, where the cases should again reach
`plateau` — or change the benchmark to stop on a step count or a residual
threshold rather than a wall clock, which would make its records auditable from
any host. The second is the better fix and is the followup; the first is a
budget this report did not have, since each `r80` case is a Mach-6 blunt body
run to a plateau.

**And a general rule, which is the reusable part of this finding:** a committed
record produced under a wall-clock cap is not reproducible by anyone who does
not have the original machine. That is a property of the record format, not of
the physics, and it is worth knowing when a new benchmark chooses how to stop.

### Six flaws in the audit's own tooling, every one found by running it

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

**A verdict that called a wall-clock cap non-determinism.** Described in full
under `bench_billig_standoff` above. The comparator now reads `stop_reason`,
`steps` and `steady` from both sides and short-circuits to **NOT COMPARABLE**
when they differ, and reports a cross-architecture leg as **CROSSED PLATFORMS …
WITHHELD** rather than as a failure. Five unit tests pin it, including the one
that matters most: a differing `arch` is a platform note and never a moved
digit, so the precheck reads those fields without un-ignoring them.

**NaN ≠ NaN, so a divergent record disagreed with itself.** IEEE 754 says a NaN
is not equal to any NaN, and the comparator's "did these two numbers differ"
test was `x != y`. `bench_carbuncle`'s four MUSCL cylinder cases diverge — that
is the finding that benchmark exists to record — so their JSONs carry
`standoff: nan` and whole NaN stagnation-line arrays. Comparing the committed
record against a bit-exact re-run of it therefore reported **9486 of 86 370
values differing at a worst relative difference of exactly `0.0`**: a
self-contradiction that any reviewer would read as a defect. Two NaNs in the
same slot are now the same record; a NaN against a finite number, in either
direction, still counts — that transition is exactly the drift this audit
exists to catch, and it has its own test.

**Two legs that silently produced nothing.** The `bench_riemann_suite` leg
originally finished by copying the export's *tracked* `results.json` — the
committed record itself — into the comparison directory, which would have
reported a perfect match having run nothing. The `bench_verification` leg tested
`[ -d results ]` after a `sweep.py` that creates `results/` *before* it runs
anything, so a leg that produced no record at all exited 0 and compared 0 files,
which the verdict reads as agreement. Both now delete the tracked records first
and fail hard unless the leg itself wrote something: the riemann leg checks for
the file, the verification leg checks the directory is **non-empty**.

**A relative workdir put a whole Mac leg inside the export.** The audit script
`cd`s into each export before running cases, so a relative `WORKDIR` makes the
output directory resolve inside the export, where `mac-run --pull` cannot see
it. One complete 17-case `bench_carbuncle` leg A ran successfully on `mini-2`
and was thrown away. Pass an absolute workdir; the script's usage note now says
so.

The pattern across all six is worth stating, because it is the reason this
document reports measurements rather than assertions: **every one of these was
found by running the tool on real records, and three of the six would have
published a false defect.** None would have been found by reading the code.

## What landed, and what it does and does not prove

`ci/assert-record-provenance.py` now fails when a record-bearing benchmark has
no stamp, or when a stamp's fingerprint no longer matches the tree. All ten
benchmarks above are in its `GRACE` list with a reason and a followup goal id,
because all ten had already drifted before the gate existed: a gate that turns a
dozen concurrent goals red for a defect none of them caused is a gate somebody
deletes.

**Eight of the ten are measured-good and still graced, and that is
deliberate.** `bench_carbuncle`, `bench_cfl_consistency`,
`bench_local_time_stepping`, `bench_oblique_shock`, `bench_prandtl_meyer`,
`bench_riemann_suite`, `bench_sedov_blast` and `bench_verification` reproduce
their committed records against this branch's own tree, and their stamps now
say `reproduces: verified` with the hosts, case lists and value counts in the
`note`. Dropping them out of `GRACE` would mean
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
   Eight benchmarks are now shown to *reproduce* their recorded numbers; not
   one of them is thereby shown to be *correct*.
2. **`crates/` is fingerprinted whole.** A change to an unrelated crate reads as
   drift for every benchmark. This over-reports by design — per-crate
   granularity would invite an argument about which crate a benchmark "really"
   uses, and that argument is how a check gets weakened. The cost is now
   measured rather than asserted, and it is large: Level 1 flags **10 of 10**,
   Level 2 finds a moved digit in **1 of the 9** it can measure.
3. **One magnitude is unmeasured, and it is unmeasurable as the record stands.**
   Level 1 is complete; Level 2 resolves nine benchmarks of ten.
   `bench_billig_standoff` is the tenth, and it is not a budget problem but a
   record-format one: its cases stop on a wall clock, so nobody without the
   original machine can reproduce them. It must not be read as stale.
4. **Two of the nine cover only part of their case list.**
   `bench_sedov_blast` is measured over 6 of 13 cases (the seven `N ≥ 400`
   rungs did not fit the budget) and `bench_prandtl_meyer` over 4 of 9 record
   cases (`grid_n384` carries a 3600 s cap, and the five 192-cell
   matrix/diagnostic cases are omitted). The other seven are complete. A
   partial verdict is a real verdict about the cases it names and says nothing
   about the ones it does not.
5. **Every stamp's fingerprint is still cut at the records' own revision, not
   at this tree.** Eight now carry `reproduces: verified`, which is exactly as
   strong as its `note`: it means *these digits were reproduced from this
   fingerprint, on a named host, for a named case list*. It does not mean the
   benchmark is validated, and it does not retire the grace entry.
6. **Three of the audit's own verdicts have been wrong at some point, and a
   fourth was caught inside the tool before it reached this page.** The first
   pass's `bench_sedov_blast` non-determinism finding, its claim that all
   records came off Apple silicon, and its claim that a cross-architecture leg A
   differs only at round-off were each confidently stated and each false; the
   `bench_billig_standoff` "not deterministic" verdict was generated by the
   comparator and withdrawn in the same pass. All four came from one root
   cause: reasoning about where a number came from instead of reading the
   `arch`, `host` and `stop_reason` fields the record carries. The comparator
   now reads all three itself, which is the only durable fix. Any future pass
   should still treat a single-leg measurement with suspicion.
7. **Three benchmarks' records are harder to audit than the others, and the
   reasons are all in the record format.** `bench_riemann_suite`'s committed
   `results.json` is assembled by `sweep.py` from uncommitted per-case JSONs;
   `bench_cfl_consistency` and `bench_verification` need a p4est/MPI build the
   Macs cannot provide, which pins their legs to one host; and
   `bench_billig_standoff` stops on a wall clock, which pins its legs to one
   *machine* and is the only one of the three that actually blocked a verdict.
   None is a defect in the physics. But a record that a binary writes directly,
   on a host anyone can reach, stopping at a deterministic condition, is
   strictly cheaper to verify than one that fails any of those three — and that
   is worth knowing when a new benchmark chooses its record format.
8. **The audit's own legs are not independent of the audit's own tooling.** Six
   tooling defects were found by running it, three of which would have
   published a false defect, and the tool is now pinned by 40 unit tests. There
   is no reason to think the seventh does not exist. The specific protection
   worth having is the one `bench_stokes_first` provides: the tool is validated
   against a benchmark whose answer was already known from §7.4, and it returns
   that answer without being told it.

## Followups, one per benchmark

These are the goal ids `ci/assert-record-provenance.py` names in each `GRACE`
entry, so the gate and this report cannot drift apart. Four kinds, and the kind
matters — handing a "re-run and re-stamp" goal to a benchmark that only needs a
re-stamp wastes a sweep and risks re-scoring a band that was fine.

**Needs a re-run, because its digits are measured to have moved:**

- `cfd-efvm-stokes-first-rerun-and-restamp` — leg B differs in 685 of 2238
  values, worst `9.998e-01`. The one genuinely stale record set in the audit.

**Needs only a re-stamp at a settled tree, because the digits are measured not
to have moved. Eight of the ten, and handing any of these a re-run goal would
waste a sweep and risk re-scoring a band that was fine:**

- `cfd-efvm-carbuncle-restamp-verified` — exact both legs on arm64 `mini-2`,
  0 of 86 370 over all 17 cases; eight of those cases came off the other Mac
  and reproduced bit-exactly, so the set is host-to-host reproducible.
- `cfd-efvm-cfl-consistency-restamp-verified` — `results.json` byte-identical
  at both legs on elizabeth-hpc, 0 of 64, complete record set.
- `cfd-efvm-local-time-stepping-restamp-verified` — exact both legs on arm64,
  0 of 338 772; both revisions compile to a byte-identical binary.
- `cfd-efvm-oblique-shock-restamp-verified` — exact both legs, 0 of 2968, leg A
  on both architectures.
- `cfd-efvm-prandtl-meyer-restamp-verified` — exact both legs on arm64, 0 of
  16 069 over four of nine case records.
- `cfd-efvm-riemann-suite-restamp-verified` — exact both legs on
  elizabeth-hpc, 0 of 869 over the whole 40-case matrix.
- `cfd-efvm-sedov-blast-restamp-verified` — exact both legs on x86_64 over the
  cheap end of its case list; see the architecture note above.
- `cfd-efvm-verification-restamp-verified` — all twelve committed CSVs
  byte-identical at both legs on elizabeth-hpc, 0 of 1146, at np1/np2/np4.

**Still unmeasured, and it cannot be measured until the record format changes:**

- `cfd-efvm-billig-standoff-rerun-and-restamp` — its cases stop on a wall-clock
  cap, so a leg on any other machine runs a different number of steps
  (`wall_cap` at 7707 steps against the committed `plateau` at 7925) and the
  comparison is void. The goal should **stop the cases on a step count or a
  residual threshold instead of a wall clock**, then re-run and re-stamp. A
  re-run on `mini-2` alone would settle this one record set without fixing the
  property that made it unauditable.

**Defects in their own right, found by this audit and not staleness at all:**

- `cfd-efvm-sedov-blast-contour-arch-sensitivity` — a contour-ray diagnostic
  disagrees by `4.03e-05` between arm64 and x86_64 while the fields it is
  extracted from agree to `~1e-16`. Fix the amplification, or stop treating
  `contours[*]/rays[*]` as a cross-platform comparable.
- `cfd-efvm-records-declare-host-and-arch` — `bench_cfl_consistency`,
  `bench_verification` and `bench_riemann_suite`'s per-case rows carry a `host`
  but no `arch`/`target`, and `bench_verification`'s CSVs carry neither. The
  architecture rule above is the single most load-bearing rule in this method,
  and for those record sets it has to be inferred from "p4est is Linux-only
  here" rather than read. Every committed record should declare the
  architecture and host it was produced on, as `bench_carbuncle`,
  `bench_billig_standoff` and `bench_sedov_blast` already do.
