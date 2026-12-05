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
