# dev_field_efvm Software Verification

Evidence that the dev_field_efvm **test and CI machinery** itself is sound:
reproducible, parallel-correct, and not lying about what it ran. Following
DIRT's split ([`dirt/examples/VERIFICATION.md`](https://github.com/SueHeir/dirt)),
this file is for software/harness verification. Numerical verification
(self-consistency gates) and physical validation both live in
[`VALIDATION.md`](VALIDATION.md), whose declarative source of truth is
[`validation/manifest.toml`](../validation/manifest.toml).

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
has. Four binaries are gated: `cfd_solver`'s lib tests (7), `test_cfd`'s lib
tests (5), `test_cfd`'s `p4est_muscl` (2) and `p4est_regrid` (2).

This is a harness fix only: no solver, flux, CFL, boundary or AMR code changed,
and no validation number moved.

### Measured rates

Reproducer: [`ci/mpi-thread-flake-repro.sh`](../ci/mpi-thread-flake-repro.sh).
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
2026-12-05 (see [bench_cfl_consistency](bench_cfl_consistency/README.md)), which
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
[`ci/assert-mpi-gate.py`](../ci/assert-mpi-gate.py), wired into CI as
`Assert every multi-test MPI-touching test binary serialises MPI`, fails if any
test file that declares two or more `#[test]`s and mentions `CommPlugin`,
`FieldDefaultPlugins` or `ForestGrid::new` in code has a test that does not take
the gate first. Adding a second `#[test]` to one of the three single-test p4est
binaries — which is safe today only because one test cannot race itself — is
exactly the change this catches.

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

[restart_determinism](restart_determinism/README.md) and
[p4est_multirank](p4est_multirank/README.md) verify bitwise checkpoint replay,
rank-count-invariant digests and cross-rank ghost exchange; the
[bench_cfl_consistency](bench_cfl_consistency/README.md) gate pins that
`cfl_system` and `cfl_generic_system` agree. All three are listed with their
results in [`VALIDATION.md`](VALIDATION.md#verifications-self-consistency-not-physical-validation);
they are numerical verification rather than harness verification, so they are
recorded there and only cross-referenced here.

## Smooth-flow order, long-time dissipation and rank invariance (bench_vortex_order)

These three are **numerical** verification rather than harness verification, so
by the split stated at the top of this file they would otherwise sit in
[`VALIDATION.md`](VALIDATION.md#verifications-self-consistency-not-physical-validation);
they are recorded here in full because they are the deliverable of one goal, and
cross-referenced from there. Nothing in this section is evidence about the test
machinery.

[`bench_vortex_order`](bench_vortex_order/README.md) turns the Yee1999 isentropic
vortex into three gates. Gate 1 is a **validation** and so is indexed in
[`VALIDATION.md`](VALIDATION.md) as well: the vortex is a closed-form solution of
the 2-D compressible Euler equations published by someone else (Yee, Sandham &
Djomehri 1999, every constant taken from NASA/CR-208350 §3.1), and the expected
orders — 1 for piecewise-constant Godunov, 2 for MUSCL — are properties of the
*schemes*, not of this code. Gates 2 and 3 are **verifications** and are recorded
only here: Yee et al. stop at `t = 100`, which is 10 crossings of this box, so the
50-crossing dissipation numbers have no external reference and are gated on
self-consistency under refinement; and rank-count invariance compares the code to
itself by construction.

| gate | what it pins | mode | result |
|---|---|---|---|
| gate 1 — observed order of accuracy | the formal spatial order of each flux x reconstruction combination, in L1 and L2 of **density and entropy**, on a 5-level ladder 32^2..512^2 after one domain crossing | full (both Macs) | **FAIL recorded, by design** — MUSCL+MC+HLLC PASSes all four metrics (fitted order 1.956 / 2.000 / 2.078 / 2.146 in L1(rho) / L2(rho) / L1(s) / L2(s), fit residuals 0.033–0.060); MUSCL+MC+Rusanov FAILs L1(rho) at 1.667 against band [1.70, 2.25] and passes the other three; **both first-order rows FAIL all four** (HLLC 0.536 / 0.519 / 0.414 / 0.231, Rusanov 0.339 / 0.303 / 0.231 / −0.068). The first-order failure is **saturation, not miswiring**: the same ladder at 0.1 crossings gives 0.908 / 0.844, and the exact vortex's own L1 norm over this box is 1.7583e-2, which the first-order errors sit on. 9 of 16 gated points not PASS; no band widened. |
| gate 2 — long-time dissipation | how much of a vortex the solver still carries over 50 domain crossings: peak-vorticity decay, peak-density-deficit decay and entropy production per crossing, at 64^2/128^2/256^2, with the CFL held fixed across resolutions | full (both Macs) | **FAIL recorded, by design** — MUSCL+MC+HLLC **PASS** at both mesh doublings: compared at a common 26 crossings, λ_deficit falls 7.715× (64→128) and 8.223× (128→256) against a pre-stated band ≥ 2.5, and at 128² the vortex keeps **78 % of peak |ω| and 73 % of core depth after 50 crossings**. First-order HLLC **FAILs both doublings**: compared at a common 47 crossings its λ_ω is 9.5743e-2 / 9.8073e-2 / 9.5848e-2 at 64² / 128² / 256² — three grids over a 4× refinement agreeing to 2 %, so the ratios are 0.976 and 1.023 — i.e. **its long-time dissipation does not converge under refinement at all**, and cumulative entropy production (1.0501e-2 / 1.0486e-2 / 1.0486e-2) agrees. Second law held and positivity held everywhere. **WITHHELD:** neither 256² run reached 50 crossings (26 and 47; 5400 s cap, ~208 s and ~115 s per crossing single-threaded). |
| gate 3 — MPI rank-count invariance | whether the same 128^2 problem gives the same L1 density error on 1, 2, 4 and 8 ranks, and whether the agreement is bitwise or only to a reduction-order tolerance | full, needs MPI | **FAIL recorded, by design** — first-order HLLC **PASS**: np = 1/2/4/8 agree to a max relative deviation of **5.115e-15** against a 1e-12 band, and the agreement is **NOT bitwise** — the four IEEE-754 patterns differ in the last two or three mantissa bits, purely from the non-associative per-rank partial sums of the L1 reduction (dt comes from an exact, order-independent `all_reduce_min_f64`). MUSCL+MC+HLLC **FAIL** by a factor of **6.3**: L1 goes 8.454e-5 → 4.108e-4 → 5.292e-4 → 6.185e-4, i.e. **7.3× the serial error at 8 ranks**, because `cfd_solver` reconstructs a face's far side only when `is_local_cell(other)` and zeroes non-local slopes, so every rank-partition seam drops to first order. A property of the shipped scheme, not of this benchmark; not fixed here. Re-run **bit-identical** after merging current `main`. |

**What these three do not cover** — read
[the benchmark's own weakness section](bench_vortex_order/README.md#5-where-this-is-weak)
rather than this line. The headline limits: smooth periodic flow activates **no
limiter and no shock path**, so these gates are complementary to, and must be read
alongside, [`bench_blast_waves`](bench_blast_waves/README.md) and
[`bench_carbuncle`](bench_carbuncle/README.md), where the flux that is most
accurate here (HLLC) is the one that fails. The long-time gate holds the CFL fixed
across resolutions so that numerical dissipation is not confounded with
time-integration error; the price is that the two cannot be *separated* by that
sweep. Uniform Cartesian mesh only, 2-D, inviscid.
