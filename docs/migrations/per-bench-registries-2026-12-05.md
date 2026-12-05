# Per-bench registries: what changed, and the before/after evidence

**Date:** 2026-12-05. **Branch:** `auto/cfd-efvm-per-bench-registries`.
**Base:** `f8f318e`.

This is the record for a restructure with no physics in it: every gate in this
repo had to be provable to report the same PASS/FAIL and the same numbers after
the move as before it. The *reason* for the move is in the root `Cargo.toml`,
`validation/manifest.toml` and `CONTRIBUTING.md`; this file is the evidence.

## What moved

| before (shared, appended to by every bench) | after (owned, or generated) |
|---|---|
| root `Cargo.toml` `[[bin]]` list, 15 entries | `autoexamples = true`; cargo discovers `examples/<dir>/main.rs` as example target `<dir>`. 6 `[[example]]` blocks remain for what auto-discovery cannot express, as a closed set |
| `validation/manifest.toml`, 20 entries | `examples/<case>/manifest.toml` (14 files), `crates/<crate>/manifest.toml` (2 files); `validation/manifest.toml` keeps the rules and no entries |
| `validation/run.sh`, one hand-written block per gate | runs the plan `validation/collect.py` builds from the fragments |
| `examples/VALIDATION.md`, hand-edited table rows | generated from the `doc_*` keys + `validation/VALIDATION.md.in`; CI diffs it |
| root `.gitignore` | generic rules only; per-bench rules in `examples/bench_<name>/.gitignore` |

The command for every example binary changed once, and only in form:

```bash
cargo run --release -p dev_field_efvm --bin     <name> -- <args>   # before
cargo run --release -p dev_field_efvm --example <name> -- <args>   # now
```

with the artefact at `target/release/examples/<name>` instead of
`target/release/<name>`. Updated everywhere it was quoted: the two gates that
run their binary under `mpirun`, `examples/bench_blast_waves/sweep.py` (which
executes the binary by path), the three other `sweep.py` scripts, every
per-example `README.md`, `config.toml` header and `main.rs` doc comment, and
`examples/make_validation_plots.py`.

## Losslessness of the declarations

* The 20 entries were moved **verbatim**, by a script that cut the exact line
  range of each entry out of the old file, so every comment inside an entry
  (notably the whole argument attached to `carbuncle`) moved with it. The three
  comment blocks that belonged to the set rather than to an entry (the
  `settling_sphere_stokes` note, the VERIFICATIONS preamble, the DEMOS preamble)
  are kept in `validation/manifest.toml`.
* `python3 validation/collect.py check` passes: 16 fragments, 15 validations,
  3 verifications, 2 demos, no duplicate ids, every key `run.sh` needs present.
* **Every one of the 20 generated index rows is byte-identical** to the rows in
  the `examples/VALIDATION.md` this branch replaces:

      diff <(grep '^|' <old VALIDATION.md>) <(grep '^|' examples/VALIDATION.md)   # empty

  The only differences in that file are the generated-file banner and two
  paragraphs that now describe the split.

## Equivalence of what run.sh executes

`VALIDATION_DRY_RUN=1 validation/run.sh full` prints the plan without running
it. Compared with the commands hand-written in the pre-split script, after the
documented `--bin` → `--example` and artefact-path substitutions:

* **17 of 18 commands are byte-identical.**
* The 18th is the `mpi_backend` build: the old script built
  `restart_determinism` and `p4est_multirank` in one `cargo build`; the plan
  builds each in its own entry's command. Same cargo work, split in two.
* Order within `full` changed in one respect: `p4est_isentropic_vortex_order`
  and `bench_cfl_consistency` now run before the heavy non-p4est gates instead
  of after them, because one `order` key drives both the run sequence and the
  index, and the index's order is the committed one. Same set, same `set -e`
  semantics.
* `carbuncle` is still not run, for the reason its fragment carries
  (`run_by_run_sh = false`), and is now *named in the log* as not-run with its
  recorded outcome rather than only being explained in a comment.
* `cfl_consistency_vortex_order` and `cfl_consistency_dt_agreement` share one
  `command`, so the plan groups them: the binary is invoked once and both
  verdicts come from that single run, exactly as before.

## Two harness bugs this restructure found and fixed

Both were found by running the thing, not by reading it.

1. **`IFS=<tab> read` collapses empty fields** (mini-1, 2026-12-05). A tab is
   IFS whitespace, so `ids<tab>kinds<tab><tab>command` lost its empty capability
   field and every capability-free gate parsed its own command as its capability
   list: all seven smoke gates reported SKIPPED for a nonsense reason, nothing
   ran, and `run.sh` still exited 0. Fixed by reading the line whole and
   splitting with `cut`; an unrecognised capability or unparseable line is now a
   hard exit 70, and a run in which *no* planned invocation executed now fails
   instead of summarising.
2. **`mpirun` eats the loop's stdin.** A first, ad-hoc rehearsal script looped
   over the plan with `done < planfile` and no `</dev/null` on the gate command;
   `mpirun` consumed the remaining lines, so `p4est_multirank` never ran and the
   script exited 0 anyway. `validation/run.sh` already redirects
   `</dev/null`. The rehearsal was re-run with the redirect and asserts the
   count of invocations it executed, which is how the protection is evidenced
   below rather than assumed.

## Gate results after the restructure

Hosts: `elizabeth-hpc` (x86_64-unknown-linux-gnu, release,
`P4EST_PREFIX=~/.local/p4est-validation`) for the p4est/MPI gates, because the
Mac minis have no p4est; `mini-1` / `mini-2` (aarch64-apple-darwin, release) via
`mac-run` for the rest.

### p4est / MPI gates — `elizabeth-hpc`, x86_64-unknown-linux-gnu, release, rustc 1.96.1

Run through **`validation/run.sh`'s own plan loop** (same whole-line + `cut`
parsing, same `</dev/null`), filtered to the four invocations that require
p4est, and asserting that exactly four ran:

| gate | after | recorded before | verdict |
|---|---|---|---|
| `p4est_isentropic_vortex_order` | L1 3.580629e-3 / 1.936596e-3, orders 0.806 / 0.887, fitted 0.846 | same | PASS, identical |
| `cfl_consistency_dt_agreement` | worst relative dt difference 2.264e-16 (band 1e-13) | 2.264e-16 | PASS, identical |
| `cfl_consistency_vortex_order` | uniform L1 8.762939e-3 / 5.226953e-3 / 2.883452e-3 / 1.526171e-3 (fitted 0.842); forest 6.260592e-3 / 3.580629e-3 / 1.936596e-3 / 1.011409e-3 (fitted 0.878); gap 0.035 | same to every digit | PASS, identical |
| `restart_determinism` | np=1 and np=2 both PASS, digest (21398001286, 21099935807) | same digest | PASS, identical |
| `p4est_multirank` | 40 cross-rank ghost cells, 64 coarse/fine faces, uniform / mass / seam all PASS | same | PASS, identical |

`examples/bench_cfl_consistency/results.json` is committed, and after these runs
`git status` was clean — it came back **byte-identical**, as did the rest of the
tree (the output the gates write under `examples/*/out/` is ignored by the new
root rule, which is itself part of the evidence that the `.gitignore` change
works).

### Smoke set — `elizabeth-hpc`, through the new `validation/run.sh`

`cargo build --release --workspace --all-targets` first (the CI step, serial
graph, new manifest): all 15 example targets present in
`target/release/examples/`. Then `validation/run.sh smoke`, which reported
`ALL VALIDATIONS PASSED (mode=smoke, 7 invocations)`:

| gate | after | recorded before |
|---|---|---|
| `isentropic_vortex_convergence` | L1 2.774181e-3 / 1.467073e-3, fitted 0.889 | identical |
| `isentropic_vortex_muscl_convergence` | L1 2.122594e-4 / 4.820156e-5, fitted 2.064 | identical |
| `poiseuille_channel` | relative L2 7.613e-4, wrong-mu control 3.661e-1 | 7.610e-4 — moved, see below (the one viscous gate in the smoke set) |
| `sod_exact_convergence` | L1 1.070826e-2 / 6.782218e-3; both negative controls rejected | identical |
| `periodic_advected_pulse` | fitted order 0.791, max mass drift 3.035e-14 | identical |
| `poisson_mms` | fitted order 2.001, finest L2 1.004109e-4 | identical |
| `sphere_drag_resolved` | volume 0.10%, uniform residual 4.3e-12, buoyancy 0.58% | identical |

### Heavy gates — Mac minis via `mac-run`, aarch64-apple-darwin, release

Reproduced exactly:

| gate | host | after | recorded before |
|---|---|---|---|
| `isentropic_vortex` | mini-2 | fitted order 0.911 | identical |
| `blast_waves` | mini-1, 1553 s | PASS. eps 3.27307e-1 / 2.71124e-1 / 2.09573e-1 / 1.53287e-1 (hllc1, 0.992/0.990/0.975 of W&C Table I), 2.15094e-1 / 1.42287e-1 / 8.40180e-2 / 4.69258e-2 (muscl_rk3, 1.328/1.429/1.519), 3.82610e-1 / 3.39221e-1 / 2.78272e-1 / 2.17240e-1 (rusanov1); fitted orders 0.365 / 0.735 / 0.274; positions 0.6477 / 0.6468 / 0.6493 and 0.8654 / 0.8662 / 0.8627, collision contact 0.7642; peaks 5.2075 / 6.2659 / 4.8012, muscl peak at x = 0.7784; d2/d1 = 0.3735; no positivity violation in any of the 15 cases, reference min rho 1.458756e-1, min p exactly 1.0e-2 | identical to every recorded digit |

| gate | host | after | recorded before |
|---|---|---|---|
| `cylinder_drag_re20` | mini-2, 456 s-class | PASS. Cd 5.6564 vs 5.5795 (1.38%), ptp 0.16%, Cl 0.0129 | Cd 5.6312 (0.93%), ptp 0.19%, Cl 0.0124 (mini-1) |
| `sphere_drag_re20` | mini-2 | PASS. Cd 2.5413 vs 2.6095 (2.61%), ptp 2.57% | Cd 2.5402 (2.66%), ptp 2.65% (mini-2 recorded) |
| `dkt_sedimentation` | mini-2 | PASS. draft 51%, kiss 3.53 cells, tumble 5.46d with overtake, max Mach 0.269 | draft 51.7%, kiss 3.47 cells, tumble 5.754d, Mach 0.286 (mini-1) |

The whole four-gate sequence took 4797 s on mini-2. These three rows moved in
their 3rd or 4th significant figure, and the next section is about why: they are
viscous, and the viscous operator changed in the commit this branch is based on.

### The four gates whose numbers moved — and why it is `f8f318e`, not this branch

Four gates did not reproduce their recorded value to every digit:
`poiseuille_channel`, `cylinder_drag_re20`, `sphere_drag_re20` and
`dkt_sedimentation`. **Those are exactly the four VISCOUS gates in the set.**
Every inviscid or elliptic gate reproduced its record to every printed digit,
`blast_waves` included — a 51207-step reference run and several dozen printed
digits, on its own record's host.

The commit this branch is based on, `f8f318e`
("cfd-efvm-viscous-energy-term-unit-only", merged 2026-12-05), rewrote the
viscous energy flux: +443 lines in `crates/cfd_solver/src/lib.rs`, because the
shear-work term `tau:grad u` was being discarded, so viscous heating was exactly
zero on any parallel shear flow. Its diffstat is three files — the solver, a new
unit-test module, and seven lines of the Poiseuille test — and **no manifest**.
It did not re-run the validation set, and this restructure's re-run is the first
full one since. So the recorded `measured` lines for the viscous gates were
already stale when this branch started.

| gate | recorded (pre-`f8f318e`) | re-measured | band | host |
|---|---|---|---|---|
| `poiseuille_channel` | relative L2 7.610e-4 | **7.613e-4** (control 3.661e-1 unchanged) | 5.0e-3 | elizabeth-hpc, x86_64-linux |
| `cylinder_drag_re20` | Cd 5.6312 (0.93%), ptp 0.19%, Cl 0.0124 | **Cd 5.6564 (1.38%), ptp 0.16%, Cl 0.0129** | 5% / 2% | mini-2 |
| `sphere_drag_re20` | Cd 2.5402 (2.66%), ptp 2.65% | **Cd 2.5413 (2.61%), ptp 2.57%** | 5% / 3% | mini-2 |
| `dkt_sedimentation` | draft 51.7%, kiss 3.47 cells, tumble 5.754d, Mach 0.286 | **draft 51%, kiss 3.53 cells, tumble 5.46d, Mach 0.269** | 40% / 5 cells / 0.5d / 0.30 | mini-2 |

All four still PASS, every band untouched. The largest move is the DKT tumbling
separation, 5.754d to 5.46d, which is a 5% change in a quantity gated at
>= 0.50d — i.e. the gate has an order of magnitude of headroom there and the
move does not threaten it, but it is the one a physics owner should look at,
because adding the missing viscous heating is exactly the kind of change that
would alter a two-particle wake interaction.

**The restructure itself is numerically inert, and that was measured, not
argued.** On one host (elizabeth-hpc), the base commit's `bin` target and this
branch's `example` target, same source, same truncated config (2000 RK substeps
so the control costs a minute instead of an hour):

* printed step traces **bit-identical** — `diff` of the two numeric traces is
  empty;
* identical verdict digits (Cd relative error 108.77%, ptp 23.62%, Cl 0.3524 —
  a FAIL in both, correctly, because 2000 substeps is nowhere near the plateau
  the real gate waits for).

So compiling an example target instead of a bin target does not move a bit, and
the four viscous gates moved because the physics under them changed.

The recorded `measured` lines are deliberately **left in place** rather than
overwritten, with the re-measured value, its host and this attribution annotated
beside them in each of the four fragments. Refreshing the record for a landed
physics change is a physics-owning edit, not something a structural PR should do
quietly; it is written up as a follow-up.

## What this does NOT do

* Eleven of the fourteen example directories keep their pre-convention names
  (`cylinder_drag_validation`, not `bench_cylinder_drag`). Auto-discovery does
  not care, but the `examples/bench_<name>/` convention is only uniform for new
  work.
* `examples/VERIFICATION.md` does not exist in this repo and was not created:
  `examples/VALIDATION.md` carries the validation, verification and demo tables
  in one generated file, and splitting it would break inbound links for no gain.
* Six `[[example]]` blocks remain in the root `Cargo.toml`. They are a closed
  set and a new bench needs none of them, but they are still there to be read.
* The generated index is the one file two benches landing together can still
  collide on. The resolution is `collect.py write-index`, never a hand merge.

---

# Second pass, same day: rebased onto `bfe0b0c`, and what above is superseded

**Date:** 2026-12-05, later. **Base:** `origin/main` @ `bfe0b0c`, 60 commits and
two further benchmarks after the base this file was first written against.

Everything above describes the FIRST pass of this restructure and parts of it
are **no longer true of the tree**. Read this section as the correction list.

## Superseded claims above

| said above | true now |
|---|---|
| gate entries live in `examples/<case>/manifest.toml` and `crates/<crate>/manifest.toml` | they live in `examples/<case>/bench.toml` and `validation/rows/<id>.toml`, beside the `[[row]]` that renders them, so a bench has ONE declaration file |
| `examples/VALIDATION.md` is generated from `doc_*` keys + `validation/VALIDATION.md.in` | it is generated by `tools/registry.py` from `[[row]]` blocks whose numbers are read out of each benchmark's committed result files |
| "16 fragments, 15 validations, 3 verifications, 2 demos" | 30 fragments, 22 validations, 8 verifications, 2 demos |
| `collect.py write-index` resolves an index conflict | `python3 tools/registry.py index` does |
| "`examples/VERIFICATION.md` does not exist in this repo and was not created" | **false on this base.** It existed on `main`, 770 lines, and it is now the repo's SECOND generated index — see below |
| 15 `[[bin]]` entries removed, 6 `[[example]]` blocks remain | the two benchmarks `main` added while this branch was parked brought their `[[bin]]` blocks with them; those are gone too, and the closed set is still 9 `[[example]]` blocks (4 auto-discovery cannot name, 2 carrying `#[test]`s, 3 behind a feature) |

## What this pass added

**1. The two benchmarks `main` landed the old way were rebased onto the
convention.** `bench_shu_osher` and `bench_amr_interface_order` each arrived
with a `[[bin]]` block and an entry appended to `validation/manifest.toml` —
the fourth and fifth benches to do exactly what this restructure exists to
stop. Their blocks are deleted (`bench_amr_interface_order`'s
`required-features = ["mpi_backend"]` is replaced by the `#[cfg(not(feature =
...))] fn main` guard its own `main.rs` already carries, which keeps the
property the key existed for: without the feature the gate exits 2, never 0),
and their entries moved into their own `bench.toml` with `order` and
`requires_caps` added.

**2. `examples/VERIFICATION.md` is now generated too — as an INDEX, not a
summary.** It was a 770-line hand-edited file, and it had already been damaged
by the collision this branch is about: it carried **two** concatenated
`# dev_field_efvm ... Verification` titles, one at line 1 and one at line 191,
because two documents had been merged into it. Prose cannot be derived from a
result file the way a table row can, so it is split by owner instead:

| page | owner | was |
|---|---|---|
| `crates/cfd_test_harness/VERIFICATION.md` | the crate whose gate the measurements are about | lines 1–190 |
| `examples/bench_verification/VERIFICATION.md` | the benchmark that runs those gates | lines 191–547 |
| `examples/bench_amr_interface_order/VERIFICATION.md` | the benchmark that measured it | lines 550–770 |

`examples/VERIFICATION.md` is regenerated from the `[[doc]]` block each of those
three directories now declares in its own fragment. **The split is lossless and
was checked mechanically rather than by eye:** the three page bodies
concatenated, plus the `---` separator line dropped between the second and third,
reconstruct the 771-line original byte for byte. The only edits inside the pages
are relative-link repointing (the move changes directory depth) and a
provenance comment at the top of each. `tools/registry.py check` fails if the
index is stale, if a declared page is not in the tree, or if two fragments claim
the same page.

A crate can own a fragment now: `crates/<name>/bench.toml`, with a `[bench]
name` matching the directory and no gate entry at all, is valid and is read by
both `tools/registry.py` and `validation/collect.py`.

**3. Two defects the first pass left behind.**

* **Three of `tools/registry_selftest.sh`'s negative controls had ROTTED** —
  their `perl` mutation no longer matched anything, so the control "passed" by
  doing nothing. Two were aimed at prose the first pass had deleted (the
  manifest's hand-kept list of skipped gates, `run.sh`'s naming of one of them)
  and one at an oblique-shock result file `main` had since moved. They are
  retargeted at what the check actually asserts today: the derived skip count
  in each of the three files that quotes the one-liner, and the
  `run_by_run_sh_reason` that has to travel with the entry. The script now has
  **14 controls**, four of them new, and every one exits non-zero and leaves
  both generated indexes byte-identical. (The third pass below merges main's own
  two new controls and takes the count to 17.)
  both generated indexes byte-identical.
* **`validation/collect.py` carried four copies of its TOML-subset helpers**
  (`_TRIPLE`, `_consume_value`, `_AOT_RE`, `_TBL_RE`, `_KEY_RE`), 116 lines of
  dead code that the last definition shadowed. Removed. `collect.py plan full`
  and `collect.py notrun full` are byte-identical before and after
  (md5 `1b949e32…` and `5b6a75b0…`), and `collect.py check` — which compares
  that parser against `tomllib` on every committed fragment — still passes.

**4. `--bin` → `--example` in what the first pass missed.**
`examples/bench_riemann_suite/sweep.py` (4 invocations and 10 artefact paths)
and the two new benchmarks' drivers, READMEs and `main.rs` headers, plus
`tools/make_movies.py`'s remote build line and the three
`docs/migrations/verify-*.sh` scripts. Two places deliberately keep `--bin`:
`examples/bench_local_time_stepping/data/gate.log`, which is committed evidence
and a verbatim transcript of a run that really did use `--bin`, and
`examples/bench_oblique_shock/STATUS.md`, which records what was run on a past
tree. Rewriting either would make it claim a command it did not execute.

## What this pass still does NOT do

* The eleven pre-convention example directory names are unchanged, as above.
* `ci/assert-mpi-gate.py` **fails on this tree and fails identically on
  `origin/main`** (five `#[test]`s in `crates/cfd_output/src/movie.rs` that do
  not take `cfd_test_harness::serialize_mpi()` first). Byte-for-byte the same
  output on both trees apart from one pointer sentence this PR repointed, so it
  is a pre-existing red gate on `main` and not this restructure's: left for a
  follow-up rather than fixed here.
* 18 index rows are still hand-transcribed rather than read from a committed
  result file. `registry.py check` lists them and `check --require-json` exits
  non-zero on them, so the debt is reported, not hidden.

## Before/after evidence for the second pass

Nothing under `crates/` changed in this branch relative to `origin/main` —
`git diff --stat origin/main HEAD -- crates/` is empty apart from four doc
comments repointed at the moved `VERIFICATION.md` pages — so every number below
is expected to be *identical*, and the thing actually under test is the harness:
whether the plan-driven `validation/run.sh` still runs the same gates and still
reports the same verdicts.

**1. The gate set is the same, mechanically.**
`python3 -I docs/migrations/compare-runsh-plan.py <origin/main's run.sh>`,
against `origin/main` @ `7925717`: 26 commands in main's hand-written script,
27 in the collected plan, and the **only** difference is that main built the two
`mpi_backend` example targets in ONE `cargo build` invocation where the plan
builds each in its own. Same targets, same features, same `mpirun` lines.

**2. The gates that ran reproduce their recorded numbers.**
`validation/run.sh full` on elizabeth-hpc (x86_64-unknown-linux-gnu, release,
`P4EST_PREFIX=$HOME/.local/p4est-validation`), qsub `build` queue job **7690**,
log `~/scratch/fleet-tmp/cfd-efvm-per-bench-registries/logs/hpc-full.log`.
Both builds first: `cargo build --release --workspace --all-targets` and the
same with `--features mpi_backend`, each exit 0.

| gate | recorded | this run | |
|---|---|---|---|
| `isentropic_vortex_convergence` | fitted 0.888, L1 5.024006e-3 / 2.765523e-3 / 1.466025e-3 | identical | PASS |
| `isentropic_vortex_muscl_convergence` | fitted 2.062 | identical | PASS |
| `poiseuille_channel` | relative L2 **7.610e-4**, wrong-mu control 3.661e-1 | **7.613e-4**, control 3.661e-1 | PASS (see below) |
| `sod_exact_convergence` | L1 1.729423e-2 / 1.094240e-2 / 6.782194e-3; wrong-gamma 2.551618e-2 and 2.432698e-2 | identical | PASS |
| `periodic_advected_pulse` | fitted 0.790, max mass drift 3.002e-14 | identical | PASS |
| `poisson_mms` | fitted 2.001, finest L2 1.004e-4 | 2.001, 1.004109e-4 | PASS |
| `sphere_drag_resolved` | 0.10% / 4.3e-12 / 0.58% | identical | PASS |
| `verification_freestream_preservation` | max relative drift 1.633901e-16, 12 checks | 1.6339e-16, 12/12 | PASS |
| `verification_conservation` | mass 1.99e-13, energy 6.11e-14, 45 checks + control | mass 1.9933e-13, energy 6.1124e-14, 45/45, control tripped as required | PASS |
| `isentropic_vortex` | fitted 0.910 | identical | PASS |
| `p4est_isentropic_vortex_order` | fitted 0.846, finest L1 1.937e-3 | 0.846, 1.936596e-3 | PASS |

**ONE NUMBER DOES NOT MATCH ITS RECORD, AND IT IS NOT THIS PR'S.**
`poiseuille_channel` measures a relative L2 of **7.613e-4** where its `measured`
line and its index row both say **7.610e-4** — a 0.04 % difference, three orders
inside the 5e-3 band, with the wrong-mu negative control reproducing to all four
printed digits (3.661e-1). It cannot be caused by this branch: `cfd_solver` is
byte-identical to `origin/main` here. It is a hand-transcribed record on `main`
that one of main's solver changes moved and nobody re-ran — exactly the class of
drift the derived-number index exists to stop, and this gate is one of the 18
rows that is still transcribed because it prints to stdout and stores nothing.
**The record is deliberately NOT edited here.** Refreshing a physics record is a
physics-owning change; a structural PR quietly overwriting a measured number is
the move that makes a structural PR untrustworthy. It is reported as a follow-up.

**3. The final tree builds and its own checks pass.** qsub job **7712**, log
`hpc-final.log`, on the tree as pushed: `cargo build --release --workspace
--all-targets` exit 0, the same with `--features mpi_backend` exit 0,
`cargo metadata | ci/assert-example-tests.py` exit 0 — i.e. every `#[test]`
under `examples/` still belongs to a target cargo runs, which is the property
the bin→example move could silently have broken.

**4. WITHHELD, with the reason.** The heavy half of `run.sh full` —
`cylinder_drag_re20`, `sphere_drag_re20`, `dkt_sedimentation` (~20 min),
`blast_waves` (~25 min), `bench_oblique_shock`, `prandtl_meyer`,
`restart_determinism`, `p4est_multirank`, `verification_mpi_rank_invariance` —
had not completed inside this goal's wall-clock budget. Job 7690 was still
running at `cylinder_drag_re20` when this was written; its output continues to
land in `hpc-full.log` and the remaining verdicts can be read from there. Those
gates are `full`-mode and cost over an hour serially on a box shared with ~24
other fleet agents. They are recorded as WITHHELD rather than claimed.

**5. The Macs were not usable.** `mac-run --status`: `mini-1` **BAD**
(`cargo -V failed/hung: timeout` — the wedged-`amfid` fault the mac-fleet skill
records for that host, which needs a local login), `mini-2` **OK but
`active=4/4`**, saturated by other fleet agents for the whole of this goal. A
`mac-run --host mini-2 --wait 3000` job queued at the start of the goal never
got a slot and was cancelled before finishing rather than left running. So the
aarch64 leg of this verification is WITHHELD too, and the Linux leg above is
what there is.

**6. The smoke set is GREEN on the final pushed tree.** qsub job **7712**,
log `hpc-final.log`: `validation/run.sh` (smoke) collected a **10-invocation**
plan from the fragments and ended with
`ALL VALIDATIONS PASSED (mode=smoke, 10 invocations)`, exit **0**. That includes
`viscous_couette`, the gate rebased onto the convention in this pass — it ran
through the plan-driven harness and reported `[gate] verdict: PASS (fail=0
withheld=0)` on all 14 of its band checks plus both negative controls — and
`verification_conservation`'s mass-leak control, which must and does trip its
band (`9.9725e-11` against `1.0e-11`). The run also exercised the thing most at
risk from the bin→example move: every gate invoked its binary as
`target/release/examples/<name>` and found it.

Note for whoever lands this: `origin/main` moved again while this was being
verified (`b135a0e`, `bench_billig_standoff`'s R/dx = 80 rungs). This branch is
merged up to `7925717`, so `git diff origin/main HEAD` will show that
benchmark's new `data/` files as deletions — they are main-side ADDITIONS this
branch has not merged yet, not removals. One more `git merge origin/main`, then
`python3 tools/registry.py index`, is all it needs.

---

# Third pass, same day: merged onto `961035e`, and the three benchmarks that
# landed the old way while it waited

**Date:** 2026-12-05, later still. **Base:** `origin/main` @ `961035e`, twelve
merge-commits after the base the second pass was verified on.

Nothing in the two sections above is withdrawn by this one. What follows is
what the merge had to decide, and what was re-measured afterwards.

## The collision happened three more times while this branch waited

`bench_mms_viscous_operator`, `bench_viscous_periodic_shear` and
`bench_ausm_entropy_fix` each landed on `main` in the ordinary way: a `[[bin]]`
block appended to the root `Cargo.toml`, an entry appended to
`validation/manifest.toml`, a block appended to the hand-written
`validation/run.sh`, and long-form prose appended to the shared
`examples/VERIFICATION.md`. That is the sixth, seventh and eighth benchmark to
do it, and it is the reason this branch keeps having to be merged rather than
being merged into.

They are rebased onto the convention here, one shared file at a time.

### Root `Cargo.toml`: four `[[bin]]` blocks in, one `[[example]]` block out

| bench | main had | now | why |
|---|---|---|---|
| `bench_viscous_periodic_shear` | `[[bin]]` | **nothing** | its entry point IS `main.rs`, so auto-discovery names it; its `mpi_uniform` requirement is enforced by its own `#[cfg(not(feature = ...))] fn main`, which exits 2 |
| `bench_mms_viscous_operator` | `[[bin]]` | one `[[example]]`, `test = true` | 11 `#[test]`s live in that `main.rs`, and an example defaults to `test = false`. Dropping the block would have deleted those tests from `cargo test --workspace` **silently**; `ci/assert-example-tests.py` is what noticed |
| `bench_ausm_entropy_fix` | two `[[bin]]` | two `[[example]]` | two entry points in one directory, neither of them `main.rs` — the same shape as `bench_carbuncle`. A FOLLOWUP names the fix (one `main.rs` dispatching both arms on argv), which edits that benchmark's driver and its `sweep.py` and is its owner's call |

The closed set is 16 blocks, from 13. **That growth is now checked rather than
described:** `ci/assert-example-tests.py` fails if the count stated in
`Cargo.toml`'s own header does not equal the blocks in the file, so a new block
cannot arrive with a stale sentence next to it, and a reviewer sees the set grow
in the diff. Both arms were measured on elizabeth-hpc: with the header saying
`# -> 15` against 16 real blocks it exits **1** with the count in the message;
restored, it exits **0** and reports `34 example targets total, of which 16 are
declared in the root Cargo.toml and the rest auto-discovered`.

### `validation/manifest.toml` and `validation/run.sh`

`main` added two entries (`mms_viscous_operator_crossvalidation`,
`ausm_entropy_fix_sound_speed`) and changed three this branch had already moved.
Both halves are carried, in the direction that keeps the entry beside its code:

* the two new entries are moved into the fragment of the directory that owns
  them, verbatim apart from the two keys the fragment form needs (`order`,
  `requires_caps`) and the repo-wide `--bin` → `--example` rename;
* `main`'s edits to `bench_oblique_shock`'s `measured`, `bench_sedov_blast`'s
  G5 `checks` entry, `measured` and `weakness`, and `riemann_suite`'s
  `reference` are applied to the moved copies, so no physics owner's correction
  is lost in the move. They were applied **by exact-text substitution**: the old
  value had to be present byte for byte in the fragment before the new one
  replaced it, which is what makes "verbatim move" checkable rather than
  claimed.
* `main`'s appended `run.sh` block for `bench_mms_viscous_operator` is that
  entry's `command`, and the plan collects it. The skip count went 9 → 10
  (`ausm_entropy_fix_sound_speed` is `run_by_run_sh = false`, by main's own
  reasoning, which travels with the entry).

### `examples/VERIFICATION.md`: three appended sections, split to three pages

| page | owner | was |
|---|---|---|
| `examples/bench_mms_viscous_operator/VERIFICATION.md` | the benchmark that measured it | main's lines 910–989 |
| `examples/bench_viscous_periodic_shear/VERIFICATION.md` | same | main's 990–1154 |
| `examples/bench_verification/VERIFICATION-harvest.md` | the directory whose plumbing the refactor moved | main's 1158–1387 |

and `main`'s additions to the *test-harness* section — the second rot of
`ci/assert-mpi-gate.py` and the merged-tree re-verification, 85 new lines — are
carried into `crates/cfd_test_harness/VERIFICATION.md`, the page that section
became in the second pass, by the same exact-text substitution.

`examples/bench_verification/` now owns **two** pages. That is deliberate and
CONTRIBUTING says so: they are about different things (the finite-volume core's
verification evidence, and the before/after proof that moving that benchmark's
result sink into a crate changed no verdict), and two files in one directory are
still two files — two sections of one shared document are not.

## Two defects in the generator that the merge surfaced

Both were found by running it, and both would have bitten the next benchmark
rather than this branch.

1. **`registry.py`'s "every benchmark has a row" rule made a `[[doc]]`-only
   fragment fatal.** `main` added `unindexed()`, which requires a fragment to
   declare a `[[row]]` or to say `indexed = false` with a reason. The second
   pass had introduced a legitimate third case: `crates/cfd_test_harness/`
   owns a verification page and no gate, so it has no row and needs no escape —
   it is in the OTHER index. `index` aborted with exit 2 on the merged tree.
   The rule is now "neither a `[[row]]` nor a `[[doc]]`", and the selftest
   control for the hole was tightened to remove the doc as well, so it still
   fails for the right reason.
2. **`collect.py`'s `requires`-prose / `requires_caps` cross-check read a
   NEGATION as a requirement.** `mms_viscous_operator_crossvalidation` says it
   needs "nothing beyond the default feature set (no MPI, no p4est)", and a
   substring test for `p4est` turned that into "says `requires` p4est but does
   not list it in requires_caps" — a fatal error on a correct entry. The check
   is negation-aware now (`affirms()`), and the control for it was measured both
   ways: rewriting that prose to `(needs p4est)` makes `collect.py check` fatal
   again, and restoring it makes it pass.

## Before/after evidence for the third pass

Nothing under `crates/` differs from `origin/main` in this branch except four
doc comments repointed at the moved `VERIFICATION.md` pages, so every gate
number below is expected to be IDENTICAL to main's record. What is actually
under test is the harness: that the plan-driven `validation/run.sh` runs the
same gates, finds the example artefacts at their new paths, and reports the same
verdicts and the same digits.

### 1. The gate set is the same as main's, mechanically

`python3 -I docs/migrations/compare-runsh-plan.py <origin/main's run.sh>`
against `origin/main` @ `961035e`: **28 commands in main's hand-written script,
29 in the collected plan, and the only difference is the documented one** — main
builds the two `mpi_backend` example targets in ONE `cargo build` where the plan
builds each in its own entry's command. Same targets, same features, same
`mpirun` lines. (Exit 1, because the comparator reports any difference; the
difference is the one the second pass recorded and the reason it is not zero.)

### 2. mini-1 (aarch64-apple-darwin, release, via `mac-run`): build, the whole
### test suite, and the smoke set

One `mac-run --host auto` job, 158 s wall, exit **0**, on `mini-1`
(Apple M6, `aarch64-apple-darwin`, release):

* `cargo build --release --workspace --all-targets` — exit 0. This is the step
  the bin→example move could have broken outright, and it builds **34 example
  targets** (16 declared, 18 auto-discovered).
* `cargo test --release --workspace` — **290 tests passed, 0 failed** across 39
  test binaries, which includes the three examples that carry their own
  `#[test]`s. That is the property `ci/assert-example-tests.py` exists to
  protect, measured rather than asserted.
* `validation/run.sh` (smoke) — collected an **11-invocation** plan from the
  fragments and ended with `ALL VALIDATIONS PASSED (mode=smoke, 11
  invocations)`. Every gate invoked its binary as
  `target/release/examples/<name>` and found it.

| gate | main's record | this run on mini-1 | |
|---|---|---|---|
| `isentropic_vortex_convergence` | fitted 0.888, L1 2.765523e-3 / 1.466025e-3 | identical | PASS |
| `isentropic_vortex_muscl_convergence` | fitted 2.062 | identical | PASS |
| `poiseuille_channel` | relative L2 **7.610e-4**, control 3.661e-1 | **7.613e-4**, control 3.661e-1 | PASS (the pre-existing drift the second pass recorded; not this branch's — see below) |
| `sod_exact_convergence` | L1 1.094240e-2 / 6.782194e-3, wrong-γ 2.551618e-2 / 2.432698e-2 | identical | PASS |
| `viscous_couette` | 27 PASS, 0 FAIL, both negative controls 3.333e-01 / 2.000e+00 | identical | PASS |
| `periodic_advected_pulse` | fitted 0.790, max mass drift 3.002e-14 | identical | PASS |
| `poisson_mms` | fitted 2.001, finest L2 1.004109e-4 | identical | PASS |
| `sphere_drag_resolved` | 0.10% / 4.3e-12 / 0.58% | identical | PASS |
| `cfl_consistency_dt_agreement` | worst relative dt difference 2.264e-16 | identical, 5/5 cases | PASS |
| `verification_freestream_preservation` | max relative drift 1.6339e-16, 12 checks | 12/12 | PASS |
| `verification_conservation` | mass 1.9933e-13, energy 6.1124e-14, 45 checks + control | identical, 45/45, control tripped at 9.9725e-11 against its 1.0e-11 band as required | PASS |

Every digit main recorded for these gates reproduced, including
`poiseuille_channel`'s 0.04 % disagreement with its own record, which therefore
reproduces on a second architecture and a third host and is not a one-host
artefact. It remains **deliberately uncorrected here**: refreshing a measured
physics record is a physics owner's edit, and a structural PR quietly
overwriting one is what would make a structural PR untrustworthy.

### 3. elizabeth-hpc (x86_64-unknown-linux-gnu, release, rustc 1.96.1): both
### builds, every static check, the smoke set, and all five p4est/MPI gates

One `qsub -q build` job, **8444**, log
`~/scratch/fleet-tmp/cfd-efvm-per-bench-registries/logs/hpc-verify.log`,
`P4EST_PREFIX=$HOME/.local/p4est-validation`. Every step's exit code was
captured and printed rather than inferred from a pipeline:

| step | exit |
|---|---|
| `cargo build --release --workspace --all-targets` | **0** |
| `cargo build --release --workspace --all-targets --features mpi_backend` | **0** |
| `cargo metadata … \| ci/assert-example-tests.py` | **0** |
| `tools/registry.py check` | **0** |
| `tools/registry_selftest.sh` (17 controls) | **0** |
| `ci/assert-no-duplicate-rows.py` + its selftest | **0** / **0** |
| `validation/collect.py check` (35 fragments, 26 validations, 8 verifications, 2 demos) | **0** |
| `validation/run.sh smoke` → `ALL VALIDATIONS PASSED (mode=smoke, 11 invocations)` | **0** |

Then the five invocations of the `full` plan that declare a `p4est` or `mpirun`
capability, run through the same whole-line + `cut` parsing `run.sh` uses, with
`</dev/null` on each (the two faults the first pass found), asserting that
exactly five ran — **"p4est/mpi invocations executed: 5"**:

| gate | main's record | this run | |
|---|---|---|---|
| `p4est_isentropic_vortex_order` | fitted 0.846, L1 6.260592e-3 / 3.580629e-3 / 1.936596e-3 | identical | PASS |
| `cfl_consistency_vortex_order` (+ gate 1 in the same binary) | uniform 8.762939e-3 / 5.226953e-3 / 2.883452e-3 / 1.526171e-3 (fitted 0.842); forest 6.260592e-3 / 3.580629e-3 / 1.936596e-3 / 1.011409e-3 (fitted 0.878); gap 0.035; worst dt difference 2.264e-16 | identical to every digit | PASS |
| `restart_determinism` | np=1 and np=2 both PASS, digest (21398001286, 21099935807) | identical, both rank counts | PASS |
| `p4est_multirank` | 40 cross-rank ghost cells, 64 coarse/fine faces, uniform / mass / seam all PASS | identical | PASS |
| `verification_mpi_rank_invariance` | 102 gated checks, negative control trips | 102 passed, 0 failed, control tripped | PASS |

**The tree came back clean except for wall-clock fields.** `git status` after the
run showed exactly one modified tracked file,
`examples/bench_cfl_consistency/results.json`, and the whole diff is **five
`wall_secs` values** — 0 of the 12 changed lines contains anything else, every
`dt_structured`, `dt_generic`, `rel_diff` and `h_vs_spacing_rel` bit-identical:

    git diff examples/bench_cfl_consistency/results.json \
      | grep '^[+-]' | grep -v '^[+-][+-]' | grep -vc wall_secs    # -> 0

The file was restored rather than committed with new timings. Everything else
the gates wrote landed under `examples/*/out/` and `examples/*/results/`, which
the root `.gitignore`'s generic rules cover — which is itself the evidence that
the `.gitignore` split works.

### 4. WITHHELD, and what is outstanding

The heavy aarch64 half — `cylinder_drag_re20`, `sphere_drag_re20`,
`dkt_sedimentation`, `blast_waves` and `mms_viscous_operator_crossvalidation` —
was launched as a second `mac-run` job on the other Mac at the same time as the
leg above.

* `cylinder_drag_re20` on `mini-2` **PASS: Cd 5.6564 against Schäfer–Turek's
  5.5795 (1.38 %, band 5 %), peak-to-peak 0.16 % (band 2 %), Cl diagnostic
  0.0129.** Those are the second pass's re-measured values to every printed
  digit, on a different host from the one that measured them — so the viscous
  move attributed to `f8f318e` reproduces, and this restructure moves nothing.
* The three gates whose *invocation* this merge changed were run on `mini-1`
  (Apple M6, `aarch64-apple-darwin`, release) as their own `mac-run` job, and
  all three PASS:

  | gate | what the merge changed about it | this run |
  |---|---|---|
  | `mms_viscous_operator_crossvalidation` | `--bin` → `--example`; the entry moved out of `validation/manifest.toml` and the `run.sh` block out of the script | **ALL CHECKS PASSED**, 57 checks, 0 not passing. Fitted/finest-pair orders reproduce main's record to every digit: trig3d-uniform 1.977/1.997 (mom), 1.879/1.978 (work), 2.017/2.003 (cond, energy); taylor-green-uniform 2.009/2.000, 1.890/1.964, 1.905/1.976; trig3d-stretched 1.930/1.993, 1.879/1.976, 1.956/1.992; trig3d-stretched-sutherland 1.930/1.992, 1.880/1.975, 1.965/1.995 |
  | `prandtl_meyer` | runs as `cargo test --release --example bench_prandtl_meyer`, i.e. the `test = true` block is what makes its tests run at all | **16 passed, 0 failed**, then `bench_prandtl_meyer: PASS — every GATED point inside its pre-stated band (1 point withheld)` |
  | `bench_oblique_shock` | judge-only gate over committed JSON, `--bin` → `--example` in its drivers | `bench_oblique_shock GATE: PASS (matrix + ladder; the near-detachment probe reported, not gated)` |

  `prandtl_meyer` is the load-bearing one of the three: it is the gate that
  proves a `#[test]`-carrying example is still RUN after the bin→example move,
  and 16 tests ran.

## What the third pass still does NOT do

* **`sphere_drag_re20`, `dkt_sedimentation` and `blast_waves` are WITHHELD on
  this tree.** `sphere_drag_re20` reached substep 4000 of its 9000 (Cd(marker)
  2.5414 at that point, against a recorded plateau value of 2.5413 — not a
  verdict, because the gate averages over the last 10 % of a completed run and
  this run was not completed) when this goal's wall clock ran out; the
  `mac-run` job was then **stopped** rather than left running, and
  `mac-run --status` reports `mini-1 active=0/4, mini-2 active=0/4` after it.
  `dkt_sedimentation` and `blast_waves` were queued behind it on the same Mac
  and never started. They do not fit this goal's wall clock (`dkt_sedimentation` is a 62000-step
  run, `blast_waves` 15 cases and ~26 min on an M6). Both reproduced to every
  recorded digit in the FIRST pass of this restructure, on a tree whose
  `crates/` content differs from this one only by main's own commits, and
  nothing in this pass touches either benchmark's declaration beyond the
  `--bin` → `--example` rename their `measured` lines already carry. They are
  recorded as not-run rather than claimed, and a FOLLOWUP asks for them. The
  log is
  `~/scratch/fleet-tmp/cfd-efvm-per-bench-registries/logs/mac-b.log`; the one
  gate that leg DID complete, `cylinder_drag_re20`, is in the table above.
* **The eleven pre-convention example directory names are unchanged**
  (`cylinder_drag_validation`, not `bench_cylinder_drag`), as in both earlier
  passes.
* **`bench_ausm_entropy_fix` still needs two `[[example]]` blocks**, and
  `bench_carbuncle`, `bench_ausm_plus_up` and `bench_cfl_consistency` need two
  each. Each pair is one benchmark with two entry points and no `main.rs`, and
  the fix is that benchmark's own: one `main.rs` dispatching the arms on argv,
  as `bench_verification` does. Doing it from here would edit three other
  goals' drivers and their `sweep.py` files, which is how a structural PR turns
  into a merge conflict — the thing this branch exists to prevent.
* **`bench_viscous_periodic_shear` has no row in `examples/VALIDATION.md` and
  no entry in the run plan.** It arrived with neither (it is written up in
  `examples/VERIFICATION.md` and gated by its own `sweep.py`), and it declares
  that absence with `indexed = false` and a reason that `registry.py check`
  prints on every run. Giving it a gate entry is a decision about a FAILING
  benchmark's membership in the suite, which belongs to its owner.
* **18 index rows are still hand-transcribed** rather than read from a committed
  result file; `registry.py check` lists them by name and
  `check --require-json` exits non-zero on them, so the debt is reported rather
  than hidden.
* **`ci/assert-mpi-gate.py` is green again on this tree** (main fixed the 22
  violations the second pass recorded as a pre-existing red gate), and it ran as
  part of the Linux leg above. That finding is closed, by main, not by this
  branch.

## One more thing the third pass fixed: the proof scripts stopped being runnable

`examples/bench_verification/harvest-proof/run_{default,mac,mpi}_gates.sh` and
`docs/promote-proof/{run_gates,final_verify_ci}.sh` are recipes, not
transcripts: they build and run the example binaries to produce the logs
committed beside them. Every one of them still said `cargo build --release
--bin <name>` and `./target/release/<name>`, which cannot work after the move —
so five scripts in the tree would have failed on their first line. They are
rewritten to `--example` / `target/release/examples/<name>`, each with a note
saying so and saying that **the logs beside them are left exactly as recorded**,
because those logs are evidence of a run that really did use `--bin` and
rewriting them would make them claim a command they did not execute. (That is
the same rule the second pass applied to
`examples/bench_local_time_stepping/data/gate.log` and
`examples/bench_oblique_shock/STATUS.md`, which stay as they are.)
