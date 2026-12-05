<!-- MOVED HERE 2026-12-05, out of examples/VERIFICATION.md, which is now a
     GENERATED index over pages like this one. The prose below is what was
     there, with only the relative links repointed: a long-form write-up
     belongs in the directory that owns the evidence, so that two benchmarks
     adding verification evidence at once touch two different files. This page
     is declared by the `[[doc]]` block in the registry fragment beside it;
     regenerate the index with `python3 tools/registry.py index`. -->

# dev_field_efvm Software Verification

Evidence that the dev_field_efvm **test and CI machinery** itself is sound:
reproducible, parallel-correct, and not lying about what it ran. Following
DIRT's split ([`dirt/examples/VERIFICATION.md`](https://github.com/SueHeir/dirt)),
this file is for software/harness verification. Numerical verification
(self-consistency gates) and physical validation both live in
[`VALIDATION.md`](../../examples/VALIDATION.md), whose declarative source of truth is
[`validation/manifest.toml`](../../validation/manifest.toml).

Nothing here is evidence that the CFD physics is right. It is evidence that a
green CI run means something.

## Test-harness MPI thread safety

**Evidence tier:** measured failure rate of the real CI command, on two hosts,
with an on-binary control. Not a reference comparison — there is no external
reference for "does this test binary abort".

**What was wrong.** With the `mpi_backend` comm compiled in, the CI step
`Test workspace (mpi_backend + p4est AMR tests)` went red at random, which made
every other cfd goal's verification unreliable: a red run carried no information
about the change that triggered it.

The cause is in the test harness, not the solver. Several test binaries declare
more than one `#[test]`, and each test builds its **own** GRASS `App`; FIELD's
`CommPlugin` hands each `App` its own `MpiCommBackend` over `MPI_COMM_WORLD`, and
`cfl_system` / `cfl_generic_system` then call `MPI_Allreduce` on it once per step.
libtest runs those tests concurrently, one per core. So several threads of one
process sit inside `PMPI_Allreduce` at the same time, while `grass_mpi` has
bootstrapped MPI with `mpi::initialize()` — plain `MPI_Init`, i.e.
**`MPI_THREAD_SINGLE`**. OpenMPI then corrupts its own state, three ways
observed: `free(): invalid size` (SIGABRT, exit 134), SIGSEGV (exit 139), and a
fatal `MPI_ERR_OP` claiming `MPI_MIN` is not defined on `MPI_DOUBLE` (exit 10) —
a trampled op/datatype handle.

**The guarantee the production path relies on.** One MPI-calling thread per
process. A dev_field_efvm run is a single `App`, built and driven by the thread
that created it; no solver, boundary, AMR or output system in this repo hands
`CommResource` to a worker thread. That is exactly — and only — what
`MPI_THREAD_SINGLE` licenses, and it is the promise behind
`unsafe impl Send + Sync for MpiCommBackend` in `grass_mpi`. Production does not
rely on concurrent MPI and must not come to. A future system that wants a
collective from a worker thread needs `MPI_THREAD_MULTIPLE` requested in
`grass_mpi`'s bootstrap *and* the granted level checked — not an assumption that
it already works.

**The fix.** `cfd_test_harness::serialize_mpi()`, a process-wide mutex taken as
the first statement of every test in an affected binary and released only after
the `App` and its communicator have been dropped (itself an MPI call). At most
one thread is then inside MPI, and the lock's happens-before edge orders each MPI
call after the previous one — the same single-threaded-access property production
has. Five binaries are gated: `cfd_solver`'s lib tests (7), `cfd_steady`'s lib
tests (14), `test_cfd`'s lib tests (5), `test_cfd`'s `p4est_muscl` (2) and
`p4est_regrid` (2).

`cfd_steady`'s binary was added by the local-time-stepping work and is the second
binary with a *measured* rate, not an inferred one — and the only one that failed
**deterministically** rather than intermittently. Its `residual_system` calls
`all_reduce_sum_f64` every step, so all 14 tests reach MPI on every run rather
than only at CFL time: before the guard, `cargo test --release -p cfd_steady
--features mpi_backend` aborted on the *first* attempt on elizabeth-hpc with
`free(): invalid size` / `double free or corruption (!prev)` and SIGABRT after 7
of 14 tests had reported. With the guard it is 14/14 on 5 consecutive runs, and
14/14 again on `mini-1` (`cargo test --release -p cfd_steady --features
mpi_backend`, Open MPI 5.0.11) after rebasing onto main @ 3d62e40, and 14/14
once more on the final rebase onto main @ 4eafe63 under default features. A
collective on every step is the worst case for this hazard, which is why it needed
no 60-run campaign to see it.

This is a harness fix only: no solver, flux, CFL, boundary or AMR code changed,
and no validation number moved.

### Measured rates

Reproducer: [`ci/mpi-thread-flake-repro.sh`](../../ci/mpi-thread-flake-repro.sh).
`--both` runs the `cfd_solver` lib test binary `N` times with the gate off
(`CFD_TEST_MPI_GATE=off`, which restores the old behaviour) and `N` times with it
on. Both arms use **one binary**, which is what rules out the two ways this
comparison could be faked: comparing two different builds, or comparing against a
build that silently had no MPI linked in. The script prints the binary's sha256
and asserts that `MPI_Allreduce` is an undefined dynamic symbol in it, so a zero
count cannot come from an MPI-free build.

| host | arch, MPI, rustc | binary sha256 | libtest threads | arm | runs | aborts | rate |
|---|---|---|---|---|---|---|---|
| `mini-2` | aarch64-apple-darwin, Open MPI v5.0.11, rustc 1.100.1 | `28fd9c31…` | default (= 12 cores) | gate OFF | 120 | **15** | 12.5% |
| `mini-2` | " | `28fd9c31…` | default | gate ON | 120 | **0** | 0% |
| elizabeth-hpc | x86_64-unknown-linux-gnu, Open MPI v5.0.10, rustc 1.96.1 | `a0bfca51…` | default (= 32 threads) | gate OFF | 120 | **6** | 5.0% |
| elizabeth-hpc | " | `a0bfca51…` | default | gate ON | 120 | **0** | 0% |
| elizabeth-hpc | " | `a0bfca51…` | `--test-threads=1` | gate OFF | 60 | **0** | 0% |
| elizabeth-hpc | " | `a0bfca51…` | `--test-threads=1` | gate ON | 60 | **0** | 0% |

All six rows are release builds of `cfd_solver`'s 7-test lib binary under
`--features cfd_solver/mpi_backend`. Within each host the two (or four) rows are
**the same binary**, named by its sha256 above. The two hosts differ in binary
because they are different architectures.

The exit codes of the dead runs name three distinct corruptions: **134**
(SIGABRT — `free(): invalid size` from the allocator), **139** (SIGSEGV inside
`PMPI_Allreduce`), and **10** and **2**, which are OpenMPI's fatal-handler exits
carrying an MPI error class. For 10 the log says what it was —
`*** An error occurred in MPI_Allreduce: the reduction operation MPI_MIN is not
defined on the MPI_DOUBLE datatype ... MPI_ERR_OP: invalid reduce operation` —
which is `MPI_MIN` and `MPI_DOUBLE`, two compile-time constants, having been
trampled. The `--test-threads=1` rows are the control that identifies
concurrency, not the collective itself, as the trigger: zero deaths in 60 runs
with the gate switched off.

Corroborating samples taken on the *pre-fix* source tree, before the gate
existed at all (so a different binary, hence reported separately):

| host | binary | runs | aborts | exit codes |
|---|---|---|---|---|
| `mini-1` (Open MPI v5.0.11, rustc 1.100.1) | pre-fix tree | 60 | 3 | 134, 2, 10 |
| elizabeth-hpc (Open MPI v5.0.10, rustc 1.96.1) | `ebdb81e0…` | 60 | 3 | 10, 139, 10 |
| elizabeth-hpc | same preserved `ebdb81e0…` | 120 | 9 | 10, 139×6, 134 |

Taken together that is 12/180 (6.7%) on elizabeth-hpc and 3/60 (5.0%) on
`mini-1` before the gate existed, consistent with the gate-OFF arms above. An
earlier worker recorded 7/60 and 12/60 on elizabeth-hpc under different load on
2026-12-05 (see [bench_cfl_consistency](../../examples/bench_cfl_consistency/README.md)), which
is the same defect at a rate these sample sizes cannot separate.

### The whole CI job, re-run

Every step of `.github/workflows/ci.yml` was run end to end on elizabeth-hpc
(`P4EST_PREFIX=$HOME/.local/p4est-validation`) and all eight passed: the new
`assert-mpi-gate.py` step, both `--locked` workspace builds, both single-copy
assertions, `cargo test --workspace` serial, `cargo test --workspace --features
dev_field_efvm/mpi_backend,test_cfd/mpi_backend`, and the "five p4est AMR tests
are enabled, not skipped" assertion. No validation number moved.

### Anti-rot gate

The abort is invisible in a single CI run: at a few percent per run it needs tens
of repeats to show up. A regression therefore cannot be caught by running the
tests, so it is caught statically instead.
[`ci/assert-mpi-gate.py`](../../ci/assert-mpi-gate.py) fails if any test file that
declares two or more `#[test]`s and mentions `CommPlugin`, `FieldDefaultPlugins`
or `ForestGrid::new` in code has a test that does not take the gate first. Adding
a second `#[test]` to one of the three single-test p4est binaries — which is safe
today only because one test cannot race itself — is exactly the change this
catches.

It runs as its own CI job, `Assert MPI-thread gate`, with a bare checkout and no
cargo, no OpenMPI and no p4est. It used to be the fifth *step* of the single
`build + test + validation` job, behind two `cargo build --workspace
--all-targets` runs, and that is how it managed to rot: on 2026-12-05 it stood
red on `main` with **22 violations** — `cfd_solver`'s `positivity.rs` (9 tests,
2 building a live `App`) and `cfd_output`'s `residual.rs` (7 tests, 1 `App`) and
`movie.rs` (6 tests, 5 building an `App` through an `app_with` helper) — under a
check name that says nothing about MPI, so every cfd worker saw a red CI and none
read it as the gate. As its own job it reports on its own terms in under a second
and cannot be masked by an unrelated build failure.

`cfd_solver`'s case is the one worth remembering: `tests.rs` was fully gated and
`positivity.rs`, in the **same lib binary**, was not gated at all. The gate is a
plain mutex, so it excludes only its participants — one abstainer in a binary
restores the original flake in full while every gated test still looks correct.
Partial compliance is therefore not partial safety, which is why the remedy for a
violation is the guard and not an exemption.

That remedy was chosen against the alternative the goal offered — narrowing the
file-granularity rule and recording an exemption — and the code rules the
alternative out. `residual.rs` builds `App::new()` + `FieldDefaultPlugins` +
`prepare()` inside `plugin_samples_completed_steps_only`, and `positivity.rs`
does the same in both of its end-to-end plugin tests. Each file therefore
*does* construct a live communicator, so a file-level exemption would have
exempted the MPI-touching tests along with the pure-unit ones. There was no
narrowing to make; the guard is on every test of both files.

#### The gate rotted a second time the same day, by the other mechanism

While this branch sat on a `main` that then moved 129 commits, the gate went red
again on `main` — this time through the **single-test exemption**, which until
now was only a predicted failure mode. `cfd_solver/tests/sod_exact_convergence.rs`
had one `#[test]`, so it was exempt: one test cannot race itself. The AUSM+-up
goal added `sod_ausm_plus_up_matches_exact_riemann_profile` and
`sod_ausm_plus_up_wrong_gamma_negative_control` to it, and all three of its tests
call the `simulate` helper that builds an `App` with `FieldDefaultPlugins`. The
file went from legitimately exempt to a 3-test MPI-touching binary with nothing
gated, in a commit whose subject is a flux function — exactly the "no other
visible change" the exemption was flagged for. The three tests are now gated.

Both rots happened on 2026-12-05, by two different mechanisms, in goals about
something else. That is the argument for the separate CI job: a check that only
rots sideways has to be legible on its own terms or it stays red.

#### Re-verified on the merged tree, 2026-12-05

The gate and the test suite were re-run after merging today's `origin/main`
(129 commits) into the fix branch. Both configurations are covered because the
Macs have no p4est, so the `mpi_backend` + p4est arm — the one the gate actually
protects — has to run on Linux.

| where | command | result |
|---|---|---|
| `mini-2` (`Elizabeths-Mac-Mini-2`, arm64-apple-darwin, rustc 1.100.1) | `python3 -I ci/assert-mpi-gate.py` | `OK — 10 multi-test MPI-touching test file(s), every test gated`, exit 0 |
| `mini-2` | `cargo test --workspace` (serial comm backend) | exit 0; 55 test binaries, **215 passed, 0 failed**; 101 s wall against a warm remote `target/` |
| elizabeth-hpc (x86_64-linux, rustc 1.96.1, `P4EST_PREFIX=$HOME/.local/p4est-validation`) | `python3 -I ci/assert-mpi-gate.py` | exit 0 |
| elizabeth-hpc | `cargo build --workspace --all-targets --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | exit 0 |
| elizabeth-hpc | `cargo test --workspace --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | exit 0; 64 test binaries, **222 passed, 0 failed**; all five p4est AMR tests ran and passed, none skipped |

The Mac timing is a warm-cache incremental figure on a Mac that was already
running three other fleet jobs; it is recorded for provenance, not as a
performance claim.

This is a single pass of each suite, not a repeat-run flake measurement. The
0/240-run evidence that the guard actually suppresses the abort is the earlier
table above, taken on the gated tree; this pass only shows that the three newly
gated tests still pass and that nothing else moved.

Two *other* CI steps are red on `main` today for reasons outside this change,
and the claim above is deliberately about the test suite and the gate, not about
the whole job. On elizabeth-hpc (rustc 1.96.1):

- `cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings …`
  exits 101 on two `unnecessary_cast` errors in
  `examples/bench_oblique_shock/main.rs:1172` and `:1191`
  (`(theta_deg as f64).to_radians()` where `theta_deg` is already `f64`).
- `python3 -I tools/registry.py check` exits 2: `examples/bench_prandtl_meyer/`
  is a benchmark with no `bench.toml` fragment, so the generated index would not
  know it exists. `tools/registry_selftest.sh` then exits 1 for the same reason.

Both reproduce on an untouched `origin/main` checkout (registry check: exit 2;
selftest: exit 1) and neither file appears in this change —
`git diff origin/main...HEAD -- examples/bench_oblique_shock tools/` is empty.
They are recorded here rather than fixed, because fixing another goal's
benchmark from this one is how a one-line gate fix turns into a merge conflict.

### Honest weakness

- **A rate is not a proof.** 0/120 bounds the per-run abort probability at about
  2.5% (95%, one-sided); it does not prove zero. Against the 12.5% and 5.0%
  measured with the gate off on the same binaries that is a decisive result —
  120 runs at 5% would miss entirely with probability 0.95^120 ≈ 0.002 — but a
  residual mechanism rarer than roughly 1 in 120 would not show here.
- **Two hosts, 240 gated runs, not a soak.** CI runs the suite once per push, so
  the rate that matters is per-run; but nobody has run the gated suite thousands
  of times, and the pre-fix flake was itself only visible in aggregate.
- **The gate serialises, it does not make MPI thread-safe.** The threads still
  *exist*; they are merely never in MPI at once. Strictly, `MPI_THREAD_SINGLE`
  promises nothing even about serialised calls from *different* threads, and
  under the gate `MPI_Init` itself is still called by whichever libtest worker
  reaches `CommPlugin` first rather than by the main thread. That distinction has
  no measured consequence on either host and two MPI implementations — the mutex
  supplies the ordering and visibility that were missing — but it is a weaker
  claim than conformance. The fully conforming fixes are to request
  `MPI_THREAD_MULTIPLE` (and check the granted level), which lives in
  `grass_mpi`'s bootstrap and so outside this repo, or to drive every test body
  from one dedicated thread, which would mean making all sixteen test bodies
  `Send + 'static` and moving p4est construction off the main thread. Both are
  recorded as followups rather than done here; the measured rate is what this
  entry claims.
- **Only `cfd_solver`'s binary has a measured rate.** `test_cfd`'s lib tests and
  the two multi-test p4est binaries have the identical hazard and got the
  identical fix, but no abort was ever *observed* in them, so their before-rate
  is unmeasured rather than zero. They also need p4est, which the Mac minis do
  not have, so they cannot be sampled on the hosts used here.
- **The rate is load-dependent, so it brackets a magnitude, not a constant.**
  The same elizabeth-hpc binary gave 5.0% here and an earlier worker measured
  7/60 and 12/60 under different load; `mini-2` gave 12.5%. Treat "a few to ~15
  percent of runs" as the honest description, not any single figure.

## Reproducibility of the validation gates

[restart_determinism](../../examples/restart_determinism/README.md) and
[p4est_multirank](../../examples/p4est_multirank/README.md) verify bitwise checkpoint replay,
rank-count-invariant digests and cross-rank ghost exchange; the
[bench_cfl_consistency](../../examples/bench_cfl_consistency/README.md) gate pins that
`cfl_system` and `cfl_generic_system` agree. All three are listed with their
results in [`VALIDATION.md`](../../examples/VALIDATION.md#verifications-self-consistency-not-physical-validation);
they are numerical verification rather than harness verification, so they are
recorded there and only cross-referenced here.
