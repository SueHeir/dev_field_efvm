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
has. Five binaries are gated: `cfd_solver`'s lib tests (7), `cfd_steady`'s lib
tests (14), `test_cfd`'s lib tests (5), `test_cfd`'s `p4est_muscl` (2) and
`p4est_regrid` (2).

`cfd_steady`'s binary was added by the local-time-stepping work and is the second
binary with a *measured* rate, not an inferred one — and the only one that failed
**deterministically** rather than intermittently. Its `residual_system` calls
`all_reduce_sum_f64` every step, so all 14 tests reach MPI on every run rather
than only at CFL time: before the guard, `cargo test --release -p cfd_steady
--features mpi_backend` aborted on the *first* attempt on linux-x86_64 with
`free(): invalid size` / `double free or corruption (!prev)` and SIGABRT after 7
of 14 tests had reported. With the guard it is 14/14 on 5 consecutive runs, and
14/14 again on `macos-arm64-a` (`cargo test --release -p cfd_steady --features
mpi_backend`, Open MPI 5.0.11) after rebasing onto main @ 3d62e40, and 14/14
once more on the final rebase onto main @ 4eafe63 under default features. A
collective on every step is the worst case for this hazard, which is why it needed
no 60-run campaign to see it.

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
| `macos-arm64-b` | aarch64-apple-darwin, Open MPI v5.0.11, rustc 1.100.1 | `28fd9c31…` | default (= 12 cores) | gate OFF | 120 | **15** | 12.5% |
| `macos-arm64-b` | " | `28fd9c31…` | default | gate ON | 120 | **0** | 0% |
| linux-x86_64 | x86_64-unknown-linux-gnu, Open MPI v5.0.10, rustc 1.96.1 | `a0bfca51…` | default (= 32 threads) | gate OFF | 120 | **6** | 5.0% |
| linux-x86_64 | " | `a0bfca51…` | default | gate ON | 120 | **0** | 0% |
| linux-x86_64 | " | `a0bfca51…` | `--test-threads=1` | gate OFF | 60 | **0** | 0% |
| linux-x86_64 | " | `a0bfca51…` | `--test-threads=1` | gate ON | 60 | **0** | 0% |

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
| `macos-arm64-a` (Open MPI v5.0.11, rustc 1.100.1) | pre-fix tree | 60 | 3 | 134, 2, 10 |
| linux-x86_64 (Open MPI v5.0.10, rustc 1.96.1) | `ebdb81e0…` | 60 | 3 | 10, 139, 10 |
| linux-x86_64 | same preserved `ebdb81e0…` | 120 | 9 | 10, 139×6, 134 |

Taken together that is 12/180 (6.7%) on linux-x86_64 and 3/60 (5.0%) on
`macos-arm64-a` before the gate existed, consistent with the gate-OFF arms above. An
earlier worker recorded 7/60 and 12/60 on linux-x86_64 under different load on
2026-12-05 (see [bench_cfl_consistency](bench_cfl_consistency/README.md)), which
is the same defect at a rate these sample sizes cannot separate.

### The whole CI job, re-run

Every step of `.github/workflows/ci.yml` was run end to end on linux-x86_64
(`P4EST_PREFIX=$HOME/.local/p4est-validation`) and all eight passed: the new
`assert-mpi-gate.py` step, both `--locked` workspace builds, both single-copy
assertions, `cargo test --workspace` serial, `cargo test --workspace --features
dev_field_efvm/mpi_backend,test_cfd/mpi_backend`, and the "five p4est AMR tests
are enabled, not skipped" assertion. No validation number moved.

### Anti-rot gate

The abort is invisible in a single CI run: at a few percent per run it needs tens
of repeats to show up. A regression therefore cannot be caught by running the
tests, so it is caught statically instead.
[`ci/assert-mpi-gate.py`](../ci/assert-mpi-gate.py) fails if any test file that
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
| `macos-arm64-b` (arm64-apple-darwin, rustc 1.100.1) | `python3 -I ci/assert-mpi-gate.py` | `OK — 10 multi-test MPI-touching test file(s), every test gated`, exit 0 |
| `macos-arm64-b` | `cargo test --workspace` (serial comm backend) | exit 0; 55 test binaries, **215 passed, 0 failed**; 101 s wall against a warm remote `target/` |
| linux-x86_64 (x86_64-linux, rustc 1.96.1, `P4EST_PREFIX=$HOME/.local/p4est-validation`) | `python3 -I ci/assert-mpi-gate.py` | exit 0 |
| linux-x86_64 | `cargo build --workspace --all-targets --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | exit 0 |
| linux-x86_64 | `cargo test --workspace --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | exit 0; 64 test binaries, **222 passed, 0 failed**; all five p4est AMR tests ran and passed, none skipped |

The Mac timing is a warm-cache incremental figure on a Mac that was already
running three other fleet jobs; it is recorded for provenance, not as a
performance claim.

This is a single pass of each suite, not a repeat-run flake measurement. The
0/240-run evidence that the guard actually suppresses the abort is the earlier
table above, taken on the gated tree; this pass only shows that the three newly
gated tests still pass and that nothing else moved.

Two *other* CI steps are red on `main` today for reasons outside this change,
and the claim above is deliberately about the test suite and the gate, not about
the whole job. On linux-x86_64 (rustc 1.96.1):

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
  The same linux-x86_64 binary gave 5.0% here and an earlier worker measured
  7/60 and 12/60 under different load; `macos-arm64-b` gave 12.5%. Treat "a few to ~15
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
# dev_field_efvm Numerical and Software Verification

This document records evidence that the dev_field_efvm finite-volume core is
*numerically sound and parallel-correct* — that it conserves what the
discretisation says it conserves, leaves alone what it should leave alone, and
gives the same answer however the mesh is partitioned. These are release gates.
They are **not** evidence that the CFD physics reproduces an experiment, a
theory, or another code.

Scientific validation and accuracy evidence live in
[`VALIDATION.md`](VALIDATION.md).

**Evidence tiers** (decreasing strength):

* ***Exact-invariant*** — the discretisation satisfies an algebraic identity
  exactly, so the reference answer is known a priori to be zero change and the
  only admissible residual is floating-point round-off. The strongest kind of
  verification evidence available, because there is no modelling error to hide a
  coding error behind. It is also the narrowest: an exact invariant says nothing
  about accuracy.
* ***Self-consistency*** — the same problem solved two ways (two partitions, two
  schemes) must agree. Catches plumbing bugs; cannot catch a shared error in
  both paths.
* ***Analytical*** — a closed-form reference solution. Used here only as the
  *vehicle* for gate 3; the accuracy claim it supports lives in `VALIDATION.md`.

Every entry below states its pass band, where that band comes from, the measured
result, and plainly where the test is weak.

> **A note on how the bands were set.** Each band was derived from a round-off
> model *before* the first run and has not been moved since. The model: the
> per-step floating-point residual of a telescoping sum over `N_f` faces is
> `~ sqrt(N_f)·ε` with `ε = 2.22e-16`, accumulating as a random walk over `N_s`
> substeps to `~ sqrt(N_s · N_f)·ε`. For the largest case here (`N_f ≈ 5.3e4`,
> `N_s = 3000`) that bound is `≈ 2.8e-12`; the bands sit one decade above it.
> Every measurement below came in between one and four *orders of magnitude*
> under its band, so no band is load-bearing at the margin.

---

## Numerical verification

### Free-stream preservation on the uniform FIELD mesh

**Evidence tier: exact-invariant.** For a spatially constant state `u₀` every
numerical flux is the exact physical flux `F(u₀)·n`, so the discrete divergence
is `Σ_f F(u₀)·n_f A_f = F(u₀) · Σ_f n_f A_f = 0` — a closed cell surface has zero
vector area. This is the fixed-grid form of the geometric conservation law
(Thomas & Lombard, *Geometric conservation law and its application to flow
computations on moving grids*, AIAA J. **17**(10):1030–1037, 1979). A wrong face
area, a flipped normal, or a limiter that manufactures a slope on constant data
breaks it immediately.

[`bench_verification`](bench_verification/) runs a uniform flow **oblique to the
grid** — `U = (103, 71, 37) m/s` in air at 1 atm, direction cosines all distinct
and irrationally related so nothing can cancel against a mesh axis — on a
32×32×8 cubic-cell mesh for **1000 SSP-RK3 steps** (3000 substeps), on six
scheme/boundary combinations.

**Pass band:** max relative per-component drift `≤ 1e-12`.

**Result: PASS.** All six cases drift by exactly `1.633901e-16`:

| scheme | boundaries | max relative drift |
|---|---|---|
| HLLC | triply periodic | `1.633901e-16` |
| Rusanov | triply periodic | `1.633901e-16` |
| MUSCL+HLLC, minmod | triply periodic | `1.633901e-16` |
| MUSCL+HLLC, monotonized-central | triply periodic | `1.633901e-16` |
| HLLC | transmissive | `1.633901e-16` |
| MUSCL+HLLC, minmod | transmissive | `1.633901e-16` |

That number is not approximately round-off; it **is** one unit in the last place
of `ρv = 1.225 × 71 = 86.97500000000001`, whose ulp is `1.4210854715202004e-14`,
i.e. `1.63390108826697355e-16` relative — matching the measurement to all 18
printed digits. The entire 1000-step drift of the whole field is a single ulp in
one momentum component. The six cases agreeing bit-for-bit is itself the expected
result and a check in its own right: on constant data HLLC, Rusanov and both
MUSCL limiters must all reduce to the same physical flux, and they do.

**Where this is weak.** It is a *static Cartesian* mesh — the easy half of the
geometric conservation law. The hard half (curvilinear or deforming grids, where
the metric identities close only if areas and normals are computed consistently)
is not tested anywhere in this repo. And the gate says nothing about accuracy: a
scheme that returned `u₀` for every input would pass it perfectly.

![Free-stream preservation](bench_verification/plots/freestream_preservation.png)

### Free-stream preservation across p4est refinement jumps

**Evidence tier: exact-invariant.** The same identity, with the sharper
requirement that at a 2:1 coarse/fine interface the four fine sub-face areas
telescope exactly to the coarse face area. A dropped sub-face, a
double-counted one, or a mis-signed coarse-side scatter cannot cancel here.

Same free stream, same 1000 SSP-RK3 steps, on a p4est forest of 8×8×2 base trees
over `[0,1]²×[0,0.25]`, in two refinement patterns × two fluxes, at `np = 1` and
`np = 2`:

* **`slab-2jump`** — level 2 for `x < 0.5`, level 1 for `0.5 ≤ x < 0.75`, level 0
  beyond: two planar 2:1 jumps normal to `x` while the flow is oblique to `x`.
  4384 cells, 320 coarse/fine faces.
* **`checkerboard`** — every other base cell refined one level, coarse/fine
  interfaces blanketing the domain. 576 cells, 896 coarse/fine faces.

**Pass band:** max relative per-component drift `≤ 1e-12`, plus preconditions
that the forest really carried coarse/fine faces and — at `np > 1` — that at
least one of them straddled the partition.

**Result: PASS.** All eight case/rank-count combinations (4 cases × 2 rank counts) drift by exactly
`1.633901e-16`, bit-identical to the uniform-mesh result: adding two refinement
jumps to the mesh does not add one ulp of error to a free stream. At `np = 2`
the checkerboard put **128 coarse/fine faces across the partition boundary** on
each of its two flux cases (256 summed over the two, which is what the
`cross_rank_cf_faces_total` row reports), so
the cross-rank coarse/fine seam is covered, not assumed.

**Where this is weak, and one thing worth recording.** The `slab-2jump` geometry
turned out to be unable to verify the *cross-rank* seam on its own: p4est's
space-filling-curve cut at `np = 2` does not cross those jump planes at all
(measured: zero cross-rank coarse/fine faces). The checkerboard pattern exists
precisely to force the issue, the same trick
[`p4est_multirank`](p4est_multirank/) uses. A gate that had only run the slab
geometry would have looked like multi-rank AMR coverage and been vacuous. Beyond
that: first-order only — `MusclPlugin` is bounded to `CartesianMesh`, which
`field_p4est::ForestMesh` does not implement, so MUSCL across a refinement jump
is untested; and the forest is static, so no regrid or solution transfer is
exercised.

**The gate is step-size-independent, and that was tested by accident.** This
branch was rebased onto a `main` that had meanwhile replaced
`cfl_generic_system`'s signal-speed estimate — the forest CFL path this gate
runs on — changing the time step it takes. The re-run moved every `final_time`
on this gate by a factor of **1.1464187904740288** and left `max_rel_drift`
**bit-identical** at `1.633901e-16`. The factor is the closed-form ratio of the
two formulae on a cube,

```text
    3(|V| + a)  /  [(|u| + a) + (|v| + a) + (|w| + a)]
        = (391.38 + 3a) / (211 + 3a) = 1.1464187904740069,   a = 340.2940 m/s
```

matching the measurement to 13 significant figures. So the 15 % larger step is
fully accounted for by the intended change, and a free stream stays a free
stream independently of `dt` — which is what an exact invariant should do, and
is now evidence rather than an assumption. It also means this gate is insensitive
to the CFL number and would not catch a stability regression; that is
[`bench_cfl_consistency`](bench_cfl_consistency/)'s job.

### Discrete conservation in a closed box

**Evidence tier: exact-invariant** for mass and energy; the momentum row is split
(see below). Interior faces are scattered twice with opposite sign, so
`Σ_c V_c du_c/dt` telescopes to the boundary flux alone (LeVeque, *Finite Volume
Methods for Hyperbolic Problems*, CUP 2002, §4.1). With slip walls the wall mass
and energy fluxes are identically zero.

An off-centre smooth pressure/density blob (peak 5× ambient `p`, 3× ambient
`ρ`, at rest — the taper carries `p = p₀(1 + 4s)` and `ρ = ρ₀(1 + 2s)` with
`s ∈ [0,1]`) relaxes for **1000 SSP-RK3 steps** in a 32×32×8 box, under HLLC, Rusanov
and MUSCL+HLLC/minmod, in a slip-wall box and in a triply periodic one.

**Pass band:** relative drift of each conserved total `≤ 1e-11` (mass and energy
normalised by themselves; momentum, which starts at exactly zero, by `M₀·a₀`).

**Result: PASS.**

| scheme | box | mass | momentum (worst component) | energy |
|---|---|---|---|---|
| HLLC | slip wall | `1.99e-13` | `6.02e-3` *(diagnostic)* | `6.11e-14` |
| HLLC | periodic | `2.00e-13` | `2.33e-18` | `6.37e-14` |
| Rusanov | slip wall | `1.92e-13` | `7.75e-4` *(diagnostic)* | `4.83e-14` |
| Rusanov | periodic | `2.11e-13` | `1.94e-18` | `6.30e-14` |
| MUSCL+HLLC/minmod | slip wall | `1.92e-13` | `6.68e-3` *(diagnostic)* | `5.30e-14` |
| MUSCL+HLLC/minmod | periodic | `1.99e-13` | `5.58e-17` | `5.81e-14` |

**The momentum finding.** Total momentum in a slip-wall box is **not** a
conserved quantity and must not be gated as one: the walls exert a real pressure
impulse, `dP/dt = -∮ p n dA`. The measurement says so unambiguously — `6e-3`
relative, nine orders of magnitude above round-off, and *correct*. A gate that
had demanded round-off momentum drift in a slip-wall box would either have
failed a healthy solver or, with a symmetric initial condition, have silently
degenerated into a test of the discretisation's left–right symmetry. So the
slip-wall box gates mass and energy and records momentum as a diagnostic, and
the momentum half of the conservation statement is carried by the **periodic**
box, which has no boundary at all and lands at `1e-17`–`1e-19`.

**The gate has teeth.** A negative control injects a `1e-13`-per-step mass leak
into the identical slip-wall HLLC problem; it reaches `9.97e-11`, a decade over
the band, and is correctly reported `FAIL`. The control is run by `sweep.py`
every time and the sweep fails if the band is *not* tripped.

**Where this is weak.** Both boxes are serial, so none of this is multi-rank
conservation evidence (that is [`p4est_multirank`](p4est_multirank/)'s global
mass check, at a looser `1e-10` band over 40 steps). The periodic box is
serial-*only* by construction: FIELD carries no periodic rank-wrap exchange and
`cfd_boundary::validate_periodic_mesh` refuses a decomposed periodic mesh rather
than wrap rank-local data, so the momentum gate can never be run under MPI as
written. Inviscid only — viscous fluxes are not in this gate. And "conserved to
round-off" is not "accurate": a badly dissipative scheme conserves mass
perfectly.

![Conservation drift](bench_verification/plots/conservation_drift.png)

---

### AUSM⁺-up flux-function identities

**Evidence tier:** self-consistency of the flux function against three
identities that are exact in exact arithmetic. No external reference and no
physical comparison — this says the flux is the function Liou 2006 §3.3 writes
down, not that the function is right about the world. The physical half lives
in [`bench_ausm_plus_up`](bench_ausm_plus_up/README.md) and in
`VALIDATION.md`'s `ausm_plus_up` row.

**Why it belongs here.** `cfd_riemann::AusmPlusUp` landed as a third flux
plugin, and the carbuncle arm of its benchmark leans on exactly these
properties: Quirk's §2.4 reading of the carbuncle is that the seed is a
*broken* mirror symmetry at the captured front, and the hypersonic bow-shock
case leans on one-sided upwinding being exact rather than nearly exact. A
benchmark cannot separate "the flux is mirror-symmetric and the carbuncle is
still there" from "the implementation quietly is not symmetric". This gate can.

| identity | what is asserted | band | why the band is round-off and not a tolerance |
|---|---|---|---|
| consistency | `F(U, U) = F(U)`, the physical flux | `1e-12` relative | `M_p` and `p_u` both vanish with the jump, `M⁺ + M⁻ = M` ([M1]) and `P⁺ + P⁻ = 1` ([P1]), so the collapse onto the physical flux is algebraic, not asymptotic |
| supersonic upwinding | with both states supersonic, the flux is **exactly** the upwind state's physical flux | `1e-12` relative | `M̄² ≥ 1` kills `M_p` at `σ = 1`, and `P⁺_(5)(M_L)P⁻_(5)(M_R) = 0` kills `p_u`. The two states differ by 5× in both `ρ` and `p`, so any leak from the downwind side is visible far above the band |
| mirror symmetry | `F(mirror U_R, mirror U_L)` is the reflected flux | `1e-12` relative | the discrete consequence of Liou's [M4]/[P4] |
| `[M1]`–`[M6]`, `[P1]`–`[P6]` | the split-Mach and split-pressure propositions themselves, swept over `M ∈ [−3, 3]` and `f_a ∈ [0, 1]`, monotonicity included | exact inequalities | these are the hypotheses Liou's monotonicity and positivity proofs rest on; if they do not hold of this code, the proofs do not apply to it |
| `α(f_a = 1) = 3/16` | the primary's Eq. (76) reduces to TM-106524's AUSM⁺ constant | `1e-12` relative | the numerical cross-check between the two sources the implementation is read from |
| `m_co ∈ (0, 1]` | `m_co = 0` is **rejected**, not floored | `should_panic` | `M_p` carries `1/f_a`, and `f_a → 0` as `M̄ → 0`, so `m_co = 0` is a division by zero on a quiescent interface |

**Result: PASS, on two architectures, at the same commit.**
`cargo test --release -p cfd_riemann` — 17 tests, 0 failures, on both:

| host | arch, toolchain | tests |
|---|---|---|
| linux-x86_64 | `x86_64-unknown-linux-gnu`, rustc 1.96.1 | 17 passed, 0 failed |
| `macos-arm64-b` | `aarch64-apple-darwin`, rustc stable | 17 passed, 0 failed |

The log of the macOS leg is committed at
`bench_ausm_plus_up/out/log/mac-run-crossarch.log`, and it carries the Sod/Toro
gate's output in the same run — every printed digit of which matches the
x86_64-linux run of the same commit (see that benchmark's README, weakness 9).

**Honest weakness.** These are identities, so they are *cheap* to satisfy: a
flux could pass all six and still be a bad flux. Two of them in particular
constrain less than they look like they do. Consistency is a statement about a
uniform state, which no interesting interface is. And the whole gate is
evaluated at `m_co = 1` and `m_co = M_max` only — `m_co` is a free parameter,
and the properties are asserted at two of its values rather than swept over it.
The worst-case measured residual quoted in `bench_ausm_plus_up/README.md` §4
(`1.1e-13`, i.e. the band sits ~10× above it) is that benchmark's measurement,
not re-measured here; this section reports the assertion and its verdict.

---

## Parallel correctness

### MPI rank-count invariance of the isentropic vortex

**Evidence tier: self-consistency.** Partitioning is a software decision. The
same problem at 1, 2 and 4 ranks must give the same answer to round-off, or
every MPI number in this repo is unmoored.

The Shu isentropic vortex (Shu, ICASE Report 97-65, 1998, §4.1) on a 64×64×1
uniform FIELD mesh over `[0,10]²`, HLLC + SSP-RK3, CFL 0.4, 300 steps to
`t ≈ 3.1186`, transmissive sides. FIELD's `UniformMeshPlugin` factors the rank
count into a process grid and rebuilds the local partition, so one source runs at
`[1,1,1]`, `[2,1,1]` and `[2,2,1]`. Each rank dumps its owned cells keyed by a
**partition-independent global `(gi, gj)` label** recovered from the centroid;
`sweep.py` merges them, checks no cell is owned twice and the label sets are
identical, then compares all five conserved components cell by cell against the
1-rank trajectory.

**Pass band:** relative disagreement `≤ 1e-12`, on the per-cell field, on the
globally reduced L1 density error, and on the final time.

**Result: PASS.**

| ranks | decomposition | halo cells received | L1 density error |
|---|---|---|---|
| 1 | `[1,1,1]` | 0 | `1.02512163123213811e-2` |
| 2 | `[2,1,1]` | 256 | `1.02512163123212735e-2` |
| 4 | `[2,2,1]` | 512 | `1.02512163123212510e-2` |

| comparison vs 1 rank | 2 ranks | 4 ranks |
|---|---|---|
| max relative per-cell field deviation | `3.33e-15` | `4.76e-15` |
| relative L1-error disagreement | `1.05e-14` | `1.27e-14` |
| relative final-time disagreement | `0` (exact) | `1.42e-16` |
| components bit-identical to serial | 34.6 % | 33.7 % |

The residual is summation order, not physics: the per-cell flux scatter visits a
cell's faces in a partition-dependent order, and the L1 norm is reduced per rank
before the global sum. That the timestep agrees to `0` at `np = 2` and `1` ulp at
`np = 4` is the expected behaviour of `cfl_system`, whose global `min` over local
`max`es is reduction-order-independent by construction. The halo counts are
recorded as a precondition so a multi-rank run that exchanged nothing cannot
pass vacuously.

**Where this is weak.** Four ranks on one box: this is decomposition invariance,
not scaling, and every rank shares one node's memory system. Only the uniform
mesh and only first-order HLLC: MUSCL and the viscous operator are gated
separately, in
[Conservation across rank seams](#conservation-across-rank-seams-and-halo-periodic-faces).
The decompositions reachable from 1/2/4 ranks on a 64×64×1 grid are
all slab or 2×2 cuts; no 3-D rank grid and no odd rank count is covered. And
transmissive, not periodic, sides — for the reason given above.

![Rank-count invariance](bench_verification/plots/rank_invariance.png)

---

## Where these numbers came from

| gate | host | arch / toolchain |
|---|---|---|
| all three, full sweep | linux-x86_64 (`build`/`sim` queues) | x86_64 Linux, rustc 1.96.1, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| free-stream (uniform mesh) | `macos-arm64-a` via `mac-run`, 37 s | arm64 Darwin, rustc stable |
| conservation + negative control | `macos-arm64-b` via `mac-run`, 30 s | arm64 Darwin, rustc stable |
| re-run after rebase onto `main`, 2026-12-05: all three, full sweep, 102/102, 3 min 13 s | linux-x86_64 (`sim` queue) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| re-run after rebase onto `main`, 2026-12-05: free-stream + conservation + control, 70/70, 48 s | `macos-arm64-a` via `mac-run` | arm64 Darwin, rustc stable |
| independent re-run from a clean worktree (no `target/`), 2026-12-05: all three, full sweep, 102/102, 2 min 11 s | linux-x86_64 (`build` queue, job 6516) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| independent re-run, 2026-12-05: free-stream + conservation + control, 70/70, 103 s | `macos-arm64-b` via `mac-run` | arm64 Darwin, rustc stable |
| re-run on the rebase onto `main` tip `315831b` (adds `crates/cfd_diag`), 2026-12-05: all three, full sweep, 102/102 | linux-x86_64 (`build` queue, job 6585) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| re-run on the same rebase, 2026-12-05: free-stream + conservation + control, 57/57, 46 s | `macos-arm64-b` via `mac-run` | arm64 Darwin, rustc stable |
| final confirmation re-run, 2026-12-05: all three, full sweep, 102/102, 2 min 31 s — regenerated CSVs and plots came back **byte-identical** to the committed ones (`git status` clean) | linux-x86_64 (`build` queue, job 6653) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| final confirmation re-run, 2026-12-05: free-stream 12/12 + conservation 45/45 + control, 48 s | `macos-arm64-a` via `mac-run` | arm64 Darwin, rustc stable |
| re-run after rebase onto `main` tip `9f27474` (lands the `cfl_generic_system` change above), 2026-12-05: all three, full sweep, 102/102, 2 min 25 s | linux-x86_64 (`build` queue, job 6717) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| re-run on the same rebase, 2026-12-05: free-stream 12/12 + conservation 45/45 + control, 70/70, 52 s | `macos-arm64-b` via `mac-run` | arm64 Darwin, rustc stable |
| re-run after rebase onto `main` tip `f8f318e` (lands the conservative viscous energy flux), 2026-12-05: all three, full sweep, 102/102, 2 min 39 s — regenerated CSVs **and** plots came back **byte-identical** to the committed ones (`git status` clean), so that change provably does not touch these inviscid gates | linux-x86_64 (`build` queue, job 6817) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| re-run on the same rebase, 2026-12-05: conservation 45/45 + negative control | `macos-arm64-b` via `mac-run` | arm64 Darwin, rustc stable |

The gates that need p4est or `mpirun` are **Linux-only on this fleet** — neither
Mac mini has p4est installed — so the AMR and rank-invariance results have no
second-architecture confirmation. On the `f8f318e` rebase the free-stream
gate's macOS leg was *not* re-run: both Mac minis were saturated (4/4 and 5/4
slots) by other fleet jobs and the queued `macos-arm64-a` run never got a slot, so it
was cancelled rather than left waiting. The cross-architecture free-stream
result below is therefore from the earlier rebases, not from `f8f318e`; the
Linux leg on `f8f318e` reproduced byte-identically, which is what establishes
that rebase.

The cross-architecture checks that were possible are worth stating exactly,
because the two gates behave differently and that difference is informative.

*Free-stream preservation is bit-identical across architectures*: all six cases
on arm64 Darwin returned `1.6339e-16`, the same single ulp of `ρv` as on
x86_64 Linux, 12/12 checks passed. That is what a free stream should do — the
arithmetic never accumulates anything but the representation of `u₀` itself, so
there is nothing for FMA contraction or libm to disagree about.

*Conservation drift is not bit-identical, and should not be*: the macOS run
passed 45/45 with the negative control tripping identically, but e.g.
HLLC/periodic `momentum_x` is `2.33e-18` on Linux against `9.42e-19` on macOS,
and HLLC/slipwall `momentum_z` `4.59e-18` against `1.60e-18`, while mass and
energy agree to the printed digits (`1.99e-13`, `6.11e-14`). These quantities
*are* accumulated round-off over a thousand steps of real flow, so FMA
contraction and libm differences move them — by a factor of a few, inside a band
set two decades up. It is why the bands sit where they do rather than at the
measurements.

## How to reproduce

```bash
source ~/projects/.build-env
export P4EST_PREFIX=$HOME/.local/p4est-validation   # gates 1b + 3 only
$BENCH_PYTHON examples/bench_verification/sweep.py
```

Prints `ALL CHECKS PASSED` and exits 0. Without a p4est install or `mpirun` the
AMR and rank-invariance gates report **SKIPPED** and the rest still run; a skip
is never counted as a pass. Individual gates:

```bash
cargo run --release --example bench_verification -- freestream-uniform
cargo run --release --example bench_verification -- conservation
cargo run --release --example bench_verification -- conservation-control
mpirun -np 2 target/release/examples/bench_verification freestream-amr     # mpi_backend
mpirun -np 4 target/release/examples/bench_verification vortex-ranks       # mpi_backend
```

## What is not verified here

* **No curvilinear, stretched or moving-grid free-stream check.** Everything
  above is a static Cartesian or static octree mesh with cubic cells. The
  geometric conservation law on a deforming grid — the case that matters for the
  moving-body and re-entry work — has no gate.
* **No viscous or multi-rank conservation in these three gates.** They are
  inviscid, and the 1e-11/1000-step conservation gate is serial. Both are gated
  in [Conservation across rank seams](#conservation-across-rank-seams-and-halo-periodic-faces).
* **MUSCL order across a refinement jump** is measured by
  [`bench_amr_interface_order`](#muscl-order-of-accuracy-across-a-21-amr-seam).
* **No IBM, no coupling, no chemistry.** These gates cover the finite-volume
  core only.
* **These are not accuracy claims.** Order-of-accuracy evidence lives in
  `crates/cfd_solver/tests/isentropic_vortex_convergence.rs` and
  `isentropic_vortex_muscl_convergence.rs` and is indexed from
  [`VALIDATION.md`](VALIDATION.md).

---

## MUSCL order of accuracy across a 2:1 AMR seam

**Gate:** [`examples/bench_amr_interface_order`](bench_amr_interface_order/README.md)
· manifest entry `amr_interface_order` · **run by `validation/run.sh full`**
since 2026-12-05 (it carried `run_by_run_sh = false` until then; see
[below](#how-this-gate-got-into-runsh-without-widening-anything)).

**Result:** **`DECLARED FAIL, reproduced (not passed)`** — the exit status is the
declared-failing-set contract, not the band verdict, so a zero status means the
recorded result reproduced key for key and **never** means PASS.

**Evidence tier:** code order-of-accuracy verification against an **exact
solution of this code's own governing equations** — a smooth constant-pressure
entropy (contact) wave of the compressible Euler equations (LeVeque, *Finite
Volume Methods for Hyperbolic Problems*, CUP 2002, `doi:10.1017/CBO9780511791253`).
Not a validation: it says the discretization converges at its design rate, not
that the physics matches a measurement.

### Why this gate had to exist

Every AMR result in this repository rests on the reconstruction keeping its
formal order across a coarse/fine refinement seam, and the repo had **no evidence
either way**. The one pre-existing order gate on a forest,
`crates/test_cfd/tests/p4est_isentropic_vortex_order.rs`, rides the
*piecewise-constant* path whose design order is 1, so it cannot tell a
reconstruction that kept its 2nd order at a seam from one that lost it.
`p4est_muscl.rs` shows only that MUSCL on a forest conserves mass and is *less*
dissipative than 1st order — strictly weaker than an order.

The followup that asked for this recorded the blocker as "`MusclPlugin` is
bounded to `CartesianMesh`, which `field_p4est::ForestMesh` does not implement".
**That was stale and is corrected here:** `ForestMesh` *does* implement
`CartesianMesh` at the pinned FIELD commit (`8732e027`,
`crates/field_p4est/src/mesh.rs:408`). There was no bound to relax and **no
change to FIELD was required or made**.

### Case, and the three configurations

A smooth density pulse `rho = rho0 + A exp(-½((x - x0 - u0 t)/sigma)²)` at
constant `p` and constant `u`, run to `t_final`, on a four-rung ladder
`n = 64, 128, 256, 512`, single rank, Rusanov + SSP-RK3, fixed `h`-proportional
`dt`. Deliberately the same exact solution as the already-validated uniform-grid
gate [`periodic_advected_pulse`](periodic_advected_pulse/README.md), so the
uniform ladders here can be checked against an existing gate rather than only
against themselves. Errors are taken against the exact cell **average** (5-point
Gauss–Legendre), not the centroid value, whose `h² rho''/24` offset is itself
`O(h²)` and would floor a 2nd-order fit.

| config | mesh | `h` |
|---|---|---|
| `uniform_fine` | `2n` trees, level 0 | `L/2n` everywhere |
| `uniform_coarse` | `n` trees, level 0 | `L/n` everywhere |
| `interface` | `n` trees, everything with `x < 0.5` refined to level 1 | `L/2n` then `L/n` |

`interface` carries exactly **one planar 2:1 seam normal to the flow** — the
orientation that loads the x-slope stencil hardest — spanning the full `y`–`z`
cross-section, with each coarse cell on it abutting **four** finer cells, i.e.
the real `NeighborSet::Finer` / 4-slice `axis_neighbors` path. The pulse starts
on the fine side and finishes on the coarse side, so the smooth feature **crosses
the seam** at `t_final/2`. The whole matrix is run again with reconstruction
**off** (`first_order`) and with a more clipping limiter (`muscl_minmod`), which
is what lets an order loss be attributed to the **interface** rather than to the
scheme.

### Pass bands, declared before the first production run

Committed in `main.rs` (`BANDS`) by the branch's first commit, *before* any
number existed, and **never widened**.

| scheme | design order | band on fitted L1 order | gated? |
|---|---|---|---|
| `first_order` | 1.0 | [0.80, 1.25] | **yes** (control) |
| `muscl_mc` | 2.0 | [1.80, 2.30] | **yes** (claim under test) |
| `muscl_minmod` | — | — | no, reported only |

plus monotone decrease of L1 over the four rungs for every gated ladder. The
1.80 lower edge is the same threshold as the repo's existing uniform-grid MUSCL
order gate (`crates/cfd_solver/tests/isentropic_vortex_muscl_convergence.rs`).
`muscl_minmod` is ungated because `cfd_solver`'s own docs state minmod zeroes the
slope at every smooth extremum and so has no clean design order on smooth flow.

### Result: `DECLARED FAIL, reproduced (not passed)` — PASS on the claim under test, FAIL on the control

| scheme | `uniform_fine` | `uniform_coarse` | `interface` | design | band | verdict |
|---|---|---|---|---|---|---|
| `muscl_mc` | 1.867 | 1.904 | **1.934** | 2 | [1.80, 2.30] | **PASS** |
| `muscl_minmod` | 1.638 | 1.507 | 1.558 | — | — | reported |
| `first_order` | 0.671 | 0.532 | 0.582 | 1 | [0.80, 1.25] | **FAIL** |

**The seam costs no measurable order.** `muscl_mc` / `interface` fits **1.934**
(1.942 before 2027-01-01, when the slopes beside a seam did not use the real distances)
against a design order of 2, inside the pre-declared band, and is **not below**
either uniform control. Its L1 is bracketed by the two controls at every rung
(at `n = 512`: 2.31e-5 fine < 5.45e-5 interface < 8.47e-5 coarse) — exactly as a
mesh that is half fine and half coarse should be — and the same bracketing holds
for the other two schemes, so it is a property of the mesh mixture, not of one
scheme.

A **seam-local** diagnostic is also reported, with its discrimination rule
declared before it was measured: L∞ over a ±2-coarse-cell band about the seam at
`t_final/2`, **with the pulse centre sitting exactly on the seam**. For
`muscl_mc` the interface value **1.556** sits *between* the two uniform controls
(1.535, 1.635) and its L∞ agrees with `uniform_fine`'s to ≈5 % at every rung, so
whatever makes that number ≈1.55 rather than 2 is shared by the uniform meshes
and is **not** a property of the seam. It is reported, not gated: its noise
properties are not characterised here and inventing a band after seeing the
numbers would be fitting the band to the result. The honest statement is
therefore *"the seam is indistinguishable from a uniform mesh of the same
spacing"* — weaker than *"locally 2nd order"*, and what the data supports. The
per-cell error profile is smooth through `x = 0.5` and in fact *dips* there:
no spike, no wake.

The comment on `MusclSlopes` once warned that the order degrades toward 1 at a
coarse/fine seam. This benchmark never showed that: its flow changes only normal
to one plane seam. With a wave that crosses seams in two directions, the cells
beside the seams converged at an order of 1.5. The slopes there now use the real
distances to the neighbours, which raises it to 1.9. The warning is gone.

### The recorded FAIL, which is not re-baselined

The **`first_order` control** misses its pre-declared [0.80, 1.25] band in all
three configurations (0.671 / 0.532 / 0.582). The band
is not widened and the ladder is not re-chosen. (The binary **used to exit 1** on
exactly this; since 2026-12-05 the status is the declared-failing-set contract
instead, so it exits **0** *because the FAIL reproduced* — see
[below](#how-this-gate-got-into-runsh-without-widening-anything), and do not read
that zero as a pass.) The diagnosis is carried as a
labelled, non-gating extension of the control ladder to `n = 1024, 2048`, whose
successive-pair orders climb monotonically `0.382 → 0.934` without reaching 1:
Rusanov on a contact wave is too diffusive for a four-rung window at this
`sigma/h`. **The band was mis-specified for the chosen ladder** — a real,
recorded failure of this benchmark's design, not a free pass.

The `muscl_mc` conclusion never depended on the control hitting its band. It
depends on the three configurations agreeing *within* each scheme, and at first
order they also do (`interface` 0.582 sits between `uniform_coarse` 0.532 and
`uniform_fine` 0.671, as its half-fine/half-coarse mixture implies).

### How this gate got into `run.sh` without widening anything

That recorded FAIL kept this entry out of `validation/run.sh` until 2026-12-05,
flagged `run_by_run_sh = false` with a reason that was true about `set -e` and
disastrous in its consequence: **the only gate in this repo that proves MUSCL
keeps its 2nd order across a 2:1 coarse/fine seam was also the only gate CI never
ran**, so a change that silently *repaired* the control or silently *worsened*
the claim under test would have gone unnoticed in both directions.

What changed is the **exit rule**, and nothing else — no band, no measured order,
no physics. The set of gated checks that are out of band is now committed, keyed
per check, in
[`expected_failures.txt`](bench_amr_interface_order/expected_failures.txt):

```
first_order_uniform_fine    FAIL
first_order_uniform_coarse  FAIL
first_order_interface       FAIL
```

and at the end of every run the reproduced non-`PASS` set over all six gated
checks is diffed against it **key for key**. Exit 0 if and only if the two match
exactly — at which point the run, this page and the generated
[`VALIDATION.md`](VALIDATION.md) row all report the same phrase,
**`DECLARED FAIL, reproduced (not passed)`**. A key that **appears** (a
regression), **disappears** (a repair, which must be re-declared rather than
absorbed), **changes verdict** (`FAIL` → `WITHHELD` is an unfinished run, not a
reproduction) or **names no gated check** is non-zero and `set -e` stops the
suite.

This is strictly stronger than the rule it replaced *on the claim under test*:
`exit 1 if any gated ladder is out of band` was already saturated by the
control's FAIL and so could not have detected `muscl_mc` also failing. Under the
contract it is a key that appears, and the suite goes red.

It is run in `full` mode inside the same `have_p4est` guard as the other p4est
gates, so a box without p4est reports `SKIPPED verification amr_interface_order`
by name and `run.sh` withholds the words "ALL VALIDATIONS PASSED". Re-judging the
committed result needs no solver, no p4est and no Mac:
`sweep.py --gate` re-derives the diff from `out/json/results.json` and the
declaration (and fails if the recorded flag and the recorded per-check verdicts
disagree); `sweep.py --plot` regenerates the README tables and all three plots
from the same JSON. Removing the flag took the repo's flagged count **from ten
to nine**, the first time it has gone down, and `tools/registry.py check`
re-derives that count, so neither of the two prose paragraphs stating it could go
stale over the change. (Ten to nine, not nine to eight: other benchmarks kept
taking the flag upstream while this was in flight — `ausm_plus_up` on one base
and `ausm_entropy_fix_sound_speed` on the next — so both files' numerals and both
prose counts had to be re-derived on every rebase, which is exactly why the count
is quoted from a run instead of counted by hand. A wrong one is a failed CI step
here, not a stale sentence — the negative control was re-run on this base:
forcing the numeral back to 10 gives `check` exit 1 and names all nine flagged
ids and the mismatch, and restoring it gives exit 0.) The same contract is the obvious
candidate for the remaining `carbuncle`-style entries, which exit 0 on a
recorded FAIL or WITHHELD; adopting it there is a followup.

### Provenance, and two reproductions

Run on **linux-x86_64** (Linux x86_64, release, single rank) through the fleet
queue, 2026-12-05. 36 gated cases + 6 diagnostic cases, 336.9 s in one process on
the first run. Earlier revisions of this paragraph said the Macs could not run it
at all, and that was checked on the day rather than quoted: `mac-run` on macos-arm64-b
found no `p4est.h` under `/opt/homebrew/include`, `/usr/local/include` or
`$HOME/.local`, even though its login shell exported a `P4EST_PREFIX` (so that
variable being set was not evidence of an install), and macos-arm64-a was unreachable
with `cargo -V` timing out. **p4est 2.8.7 has since been installed on both
minis**, with `P4EST_PREFIX` exported from `~/compute/env.sh` — verified on
macos-arm64-b on 2026-12-05 (`~/compute/opt/p4est`, with `include/p4est.h`
and `lib/libp4est.a` + `lib/libsc.a` present), so the p4est half of
"the Macs cannot run this" is genuinely fixed.

**And the matrix has now been run there**, which takes this gate off the
linux-x86_64-only list: one `mac-run` job on macos-arm64-a, 2026-12-05, both exit rules
back to back — see (5) below.

Getting there needed two environment variables, because the `mpi_backend` graph
does not compile on a mini with the default environment: `csrc/shim.c:7: fatal
error: 'mpi.h' file not found`, with cc invoked as
`-I ~/compute/opt/p4est/include -I /opt/homebrew/Cellar/open-mpi/5.0.9/include`
and `=== before BUILD FAILED rc=101 ===`. `field_p4est/build.rs` probes
`pkg-config` for `ompi` and falls back to that **hard-coded** homebrew Cellar path
when the probe fails (lines 51–63 at the pinned FIELD commit `8732e02`). An
earlier revision of this paragraph said the probe "misses" because the MPI in use
is the source build under `~/compute/opt/openmpi`; that diagnosis was wrong and
is corrected here rather than dropped — **`pkg-config` is not installed on either
mini at all**, so the probe cannot run (checked on both:
`command -v pkg-config` finds nothing, and nothing is in `/opt/homebrew/bin`,
`/usr/local/bin` or `/usr/bin`, although `~/compute/env.sh` does export
`PKG_CONFIG_PATH` at an `ompi.pc` that is there). Exporting
`CFLAGS=-I$HOME/compute/opt/openmpi/include` and
`LIBRARY_PATH=$HOME/compute/opt/openmpi/lib` inside the `mac-run` command gets
past it, patches nothing and installs nothing. The hard-coded fallback is still a
FIELD build-script defect and is carried as a followup, not patched from here.
The committed artifacts stay the linux-x86_64 x86_64 measurement on purpose in
any case: every earlier reproduction of this matrix was on that host, which is
what makes the bit-identity claims below mean anything, and the Mac run is a
cross-platform check against them.

The matrix has been re-run from scratch on **four successive rebases plus the
exit-rule change**, and reproduced bit-identically every time but the last, where
one unit in the last place of one non-gated diagnostic separates two
architectures:

1. **Over the CFL unification** (`bench_cfl_consistency` landing its shared
   `cfl_generic_system` formula). Every field of all 42 cases bit-identical to the
   pre-rebase `results.json`, per-case wall clock excluded; all three PNGs
   byte-identical.
2. **Over 126 further commits of `main`** — the per-bench registry that now
   generates [`VALIDATION.md`](VALIDATION.md), the conservative viscous energy
   flux in `cfd_solver`, the positivity and residual probes, `cfd_steady` and
   local time stepping, and `cfd_output`'s movie recorder. Re-run 2026-12-05
   through the `sim` queue, 360.0 s in one process: **42 of 42 cases, 714 compared
   fields, zero differences**; all nine ladders, all nine seam-local orders and
   all three diagnostic ladders bit-identical; the nine profile CSVs and all
   three PNGs byte-identical.
3. **Over 14 further commits**, one of which forced a code change here:
   `cfd-efvm-muscl-config-flag-and-clippy-retry` deleted `SolverConfig::muscl`
   (dead everywhere, including here — spatial order is which flux plugin is
   added) and added a pinned clippy gate. Re-run again after dropping the field
   and after fixing six clippy errors in `main.rs`: **42 of 42 cases, 714
   compared fields identical**, every ladder identical, nine profile CSVs and
   three PNGs byte-identical; `results.json` differs from the previous run only
   in the 42 per-case wall clocks. Clippy now exits 0 on **both** the serial
   graph (the CI gate) and the `mpi_backend` graph (which the CI gate does not
   cover, and where this benchmark lives). Both graphs were re-checked at
   1.96.1 after the exit-rule change and are still clean.
4. **Across the exit-rule change itself**, which is the one that mattered most
   to check because it is the only one that touched this benchmark's own code.
   Both rules were built and run back to back in one linux-x86_64 job from the
   same tree with the same arguments, and the exit codes were read out of the job
   log rather than inferred: **BEFORE exit 1** (394.1 s), **AFTER exit 0**
   (322.6 s), `sweep.py --gate` **exit 0**. The three `results.json` files
   (committed, before, after) were flattened and compared field for field:
   **995 compared fields, zero differences in all three pairings**, excluding only
   the 42 per-case wall clocks and the newly added `declared_fail_contract` block;
   the nine profile CSVs are byte-identical and all three PNGs regenerate
   byte-identically. The FAIL is the same FAIL and the fitted orders are the same
   orders.
5. **On the other architecture**, after rebasing onto `origin/main` @ `28a4242`
   (141 further commits). The same before/after pair, in one `mac-run` job on
   **macos-arm64-a** (Darwin arm64, `rustc 1.100.1`, release,
   single rank, p4est 2.8.7 at `~/compute/opt/p4est`), same tree, same
   arguments, 485 s of wall clock for both builds and both runs. Exit codes read
   out of the job log: **BEFORE exit 1** (241 s, `6 gated ladder(s); overall:
   FAIL`), **AFTER exit 0** (234 s, `declared-failing-set contract HELD: DECLARED
   FAIL, reproduced (not passed) — 3 of 6 gated check(s) outside their
   pre-declared band, exactly the 3 declared`), `sweep.py --gate` on the JSON that
   run had just written **exit 0**. So the exit-rule change is **1 → 0 on both
   architectures**. Field for field over the flattened JSONs, **995 compared
   fields**: aarch64 before vs aarch64 after **zero differences**; committed
   x86_64 vs aarch64 after **one** difference — `cases[41].l1_mid`,
   `8.391846186341521e-4` against `8.391846186341522e-4`, one ULP, in the
   **reported-not-gated** mid-time seam diagnostic of a **non-gating**
   `--fo-extra` case (`interface` / `first_order` / n = 2048, 9216 cells, 33536
   steps). All six gated fitted orders are bit-identical across the two
   architectures. That ULP is recorded rather than smoothed over: it says this
   ladder is *not* bitwise identical across architectures, so a future
   last-digit cross-platform difference is a platform difference and not
   automatically a regression — the gate is the band and the declared set.

None of the commits in (2) *should* be able to reach this benchmark — it is
inviscid, pins `fixed_dt`, and uses neither `cfd_steady` nor `cfd_output` — but
"should not" is only worth something once it has been checked. The only change to
`results.json` across (2) is the **added** `ladders_by_key` block, which exists so
the generated `VALIDATION.md` row can address a ladder by name instead of by a
positional index into a list.

`VALIDATION.md` **is** regenerated here, and this benchmark's row is in it. That
is a change from what this section said on the earlier bases, and the earlier
text is corrected rather than carried: `tools/registry.py index` writes nothing
unless *every* fragment in the tree resolves, and on those bases three fatals in
three *other* benchmarks stopped it (`bench_prandtl_meyer` and
`bench_viscous_periodic_shear` carried no `bench.toml`; `bench_stokes_first`'s
quoted `"70 of 71"` where its README said `71 of 71`), so the row could only be
produced in a scratch copy with throwaway stubs and was not committed. All three
have since been fixed on `main` by their own benchmarks' goals, not by this one.

On this base — rebased onto `origin/main` @ `961035e` — the discovery step runs
clean, and it caught something real on the way: `main` had regenerated
`examples/VALIDATION.md` from its own `bench.toml`, so the committed row for this
benchmark was the **pre-contract** row again, plain
`FAIL (3 of 6 gated ladders in band)` — the reading this whole change exists to
make impossible.

| step | exit | what it said |
|---|---|---|
| `python3 -I tools/registry.py check`, before regenerating | **1** | one error: `examples/VALIDATION.md is stale` |
| `python3 -I tools/registry.py index` | **0** | wrote the contract row |
| `python3 -I tools/registry.py check`, after | **0** | no errors, at 9 flagged entries |

The one changed line of `examples/VALIDATION.md` in this branch's diff is that
row, and it now opens **`DECLARED FAIL, reproduced (not passed)`** and says that
exit 0 from this gate means reproduced and never passed. The row is quoted in
[the benchmark README §7](bench_amr_interface_order/README.md#7-reproducing).

One practical note, because it bit this work: `registry.py` needs python ≥ 3.11
for `tomllib` and the Macs ship only the system python 3.9, so a bare
`python3 -I tools/registry.py check` on a mini fails with
`ModuleNotFoundError: No module named 'tomllib'` — which is a host limitation and
not a finding about the tree. Run that step on linux-x86_64 (or through
`tools/registry_selftest.sh`, which falls back to `uv run --python 3.12`).

### Where this one is weak

Nine weaknesses are listed in full in the
[benchmark README §6](bench_amr_interface_order/README.md#6-weaknesses--where-this-test-is-weak).
The load-bearing ones:

* **One seam orientation.** A single plane normal to the flow, gradient normal to
  it. A seam *parallel* to a strong gradient, an angled seam, a corner of three
  seams, and a cell with different levels on two axes are all untested — the
  4-slice `axis_neighbors` path is exercised, the 2- and 3-axis mixed-level
  stencils are not.
* **Quasi-1D.** The solution is `y`/`z`-invariant by construction, so the `y` and
  `z` slopes are identically zero everywhere and only the x stencil is loaded.
* **Static refinement, single rank.** The forest is built once and never adapts,
  so nothing here covers a dynamic regrid or the solution-transfer operator. And
  a seam straddling an MPI partition takes the `axis_neighbors ⇒ empty slice ⇒
  1st order on that axis` fallback, which this benchmark never reaches — which is
  why the "no MUSCL under MPI" gap above still stands.
* **`uniform_coarse` is not an independent ladder.** It is literally the same
  mesh family as `uniform_fine` shifted one rung, and the L1 values agree to
  every printed digit. Useful as a determinism check, but there are really two
  distinct mesh families here, not three.
* **Close to the noise floor at `n = 512`.** The far-field residual sits at
  ≈1.0e-6 and does not fall with `h` (a fixed artefact of the zero-gradient `x`
  faces); the finest `uniform_fine` L1 is 2.31e-5, only ≈23× that. One more rung
  would start measuring the boundary treatment rather than the reconstruction.
* **`muscl_mc` fits 1.87–1.94, not 2.00, even on a uniform mesh.** The shortfall
  is the same on every configuration so it does not affect the comparison, but
  the absolute claim should be read as "≥1.8, consistent with 2", not "2.00".
* **Rusanov only, one exact solution, one amplitude and width.** No HLLC, no
  sensitivity study, and no case where the limiter engages hard — a
  *discontinuity* crossing a seam is a different, untested question.

---

## Viscous operator cross-validation (numerical verification, indexed here by request)

**Where the evidence lives:** [`bench_mms_viscous_operator`](bench_mms_viscous_operator/README.md),
with its declarative entry in [`validation/manifest.toml`](../validation/manifest.toml)
(`mms_viscous_operator_crossvalidation`) and its registry fragment
[`bench_mms_viscous_operator/bench.toml`](bench_mms_viscous_operator/bench.toml),
from which [`VALIDATION.md`](VALIDATION.md) is generated. By this repo's own
split that is where it belongs — it compares the code against a closed-form
reference it did not produce, so it is a *validation* entry, not
software/harness verification. It is recorded here as well because it is the
gate that answers two of this file's own "what is not verified here" bullets,
and because the goal that created it asked for a row here.

**Caveat on the index, stated rather than hidden:** `VALIDATION.md` does not yet
carry the generated row, because `tools/registry.py` cannot run on this tree at
all — three fragments that are not this benchmark's are broken on `main`
(`examples/bench_prandtl_meyer/` has no `bench.toml`, and
`bench_sedov_blast/bench.toml` points at a band and quotes a literal that its
own `sweep.py` and README no longer contain), and the generator is
all-or-nothing by design. The fragment here was proved to resolve by driving
`registry.py`'s own readers over it alone; the rendered row is quoted in the
benchmark's README §4.1.

**Evidence tier:** closed-form analytic reference. The continuum Newtonian
stress tensor `τ_ij = μ(∂_ju_i + ∂_iu_j) − ⅔μδ_ij∇·u` and the viscous energy
flux `G = τ·u − q`, `q = −κ∇T`, differentiated by hand in the benchmark's
`field.rs` — which never calls `cfd_solver`. Not an experiment.

**Pass band (declared before the first run,
`git log --diff-filter=A -- examples/bench_mms_viscous_operator/bands.toml`):**
fitted order of the volume-weighted L2 error ∈ [1.70, 2.30], order from the two
finest levels ∈ [1.75, 2.25], error strictly monotone, on a ladder
N = 8/16/32/64/128, for `∇·τ`, `∇·(τ·u)`, `∇·(κ∇T)` and the total viscous
energy term, in four cases (uniform, Taylor–Green, stretched-mesh, stretched +
Sutherland `μ(T)`) × two input variants. Formal order 2.

**Result: PASS** — 32/32 order gates and 26 non-vacuity checks, nothing
WITHHELD, no band widened. 1.930–2.017 fitted / 1.992–2.003 finest-pair for
`∇·τ`; 1.879–1.890 / 1.964–1.978 for the shear work; 1.905–2.017 / 1.976–2.003
for conduction and for the total. Over **every** one of the 32 gates the fitted
order lies in [1.872, 2.017] and the finest-pair order in [1.959, 2.003], and
all 32 L2 ladders are strictly monotone. Relative error 1.0e-4 to 1.1e-3 at
N = 128. Run 2026-12-05 on macos-arm64-a and macos-arm64-b (`aarch64-apple-darwin`, release),
concurrently. The reconstructed flux divergence is **bitwise** the `rhs` that
`cfd_solver::assemble_viscous` writes, at all 2 396 672 owned cells of the
ladder, in each case — which is what makes it evidence about the shipped
operator rather than about a copy of it.

**Re-verified on `main` @ 6c11274**, 129 commits after the run above: every
committed `ladder.*`, `summary.*` and `verdicts.*` file reproduces
**byte-identically** on both Macs, and `sweep.py`'s independent NumPy
recomputation still agrees to 4.515e-10 against its 1e-9 tolerance. The C3
negative control was re-applied on the same tree and still takes the gate out
in exactly the same way (8 of 57 checks fail, all `work`, relative error
1.0000, `energy` still PASS at 2.0303), with the corrupted file restored and
its md5 verified equal to the committed one afterwards.

**Why it exists.** `bench_mms_order`'s viscous half is self-consistent by
construction: its analytic source is derived from a model of the viscous
operator written in its own `mms.rs`, and its consistency test
finite-differences that same model. It passed while `cfd_solver` carried only
`u·(∇·τ) + κ∇²T` and discarded `τ:∇u` — every watt of viscous heating. This
gate compares the operator against the continuum instead, and its C3 negative
control reproduces exactly that defect: with the stress work dropped from the
energy flux, the separately-gated `∇·(τ·u)` fails at a relative error of 1.000
while the **total** viscous energy flux still passes at order 2.030, because
conduction is four orders larger. That is why the two are gated separately.

**Honest weakness.** It is code verification, not validation: it says the
operator discretises those three terms at second order, not that the continuum
model is the right physics (Stokes' hypothesis, constant `Pr`, perfect gas, no
bulk viscosity, no thermal non-equilibrium). Single rank. No IBM mask. y/z
stretching only. And one thing it found rather than gated: in the single owned
cell layer next to a ghost the momentum RHS **does not converge at all** —
L∞ converges to a non-zero constant, 3.543 → 4.929 across N = 8..128 on Taylor–Green — attributed exactly to
`ViscousCellState::has_grad = false` on ghost cells, since the variant that
differs only in giving ghosts an exact gradient is second order over the same
full interior. The conduction term is unaffected. That layer is excluded from
the gated norm by declaration, with the reason, and measured and reported
separately rather than hidden.

## Conservation across rank seams and halo-periodic faces

**Test:** `crates/field_efvm_solver/tests/rank_seam_conservation.rs` and
`crates/test_cfd/tests/p4est_muscl_rank_seam.rs`, run on 1, 2 and 4 ranks by
`.github/scripts/rank-seam-tests.sh --forest` (a CI step) ·
**Evidence tier: exact-invariant and self-consistency** · **Result: PASS**

A face on a rank seam, or on an axis made periodic by the halo plan, is evaluated
once from each side. Conservation needs both sides to use the same left and right
states. The state halo alone gives that only at first order. MUSCL also needs the
neighbour's limited slopes and positivity scale, and the viscous operator needs
the neighbour's cell-centred velocity gradient. The owner computes these and the
solver exchanges them at every RK stage, after the last limiter.

Corner ghosts are not involved: a slope needs only axis neighbours, and an owner
has every neighbour its own gradient needs. A face-only halo is enough.

The uniform-mesh test runs 134 cases: first-order HLLC (generic and structured
fast path) and MUSCL with both limiters in conserved, primitive and
characteristic variables, with and without the clip and the slope guard; inviscid
and viscous; closed box and halo-periodic; uniform and stretched; plus a 3-D
periodic box. The forest test covers 2:1 faces that cross ranks. Bands: relative
drift `<= 1e-12` in mass, energy and (periodic only) momentum, and per-cell
difference from the one-rank run `<= 1e-11`.

| Largest value over all cases | without the exchange | with it |
|---|---:|---:|
| MUSCL mass drift, 1 rank, halo-periodic | `3.9e-3` | `9.0e-15` |
| MUSCL mass drift, 4 ranks | `3.9e-3` | `4.3e-15` |
| MUSCL energy drift, 4 ranks | `6.3e-3` | `4.0e-15` |
| MUSCL per-cell difference from one rank, 4 ranks | `5.2e-2` | `0` |
| First-order viscous energy drift, 4 ranks | `1.6e-6` | `3.7e-15` |
| Forest MUSCL mass drift, 4 ranks | `3.6e-3` | `2.6e-15` |

**Where this is weak.** 60 steps (40 on the forest), at most 4 ranks on one host,
and smooth data without shocks. Immersed bodies are covered below. The axisymmetric mesh and
viscous operator refuse to run on more than one rank. Periodicity imposed by
`StructuredBoundaryPlugin` on a mesh without a halo wrap does not exchange
gradients, so viscous energy still drifts there: build the mesh with
`with_halo_periodicity` instead.

## Immersed bodies across rank seams

**Test:** `crates/field_efvm_ibm/tests/body_rank_seam.rs` and
`tests/immersed_loads_rank_seam.rs`, run on 1, 2 and 4 ranks by
`.github/scripts/rank-seam-tests.sh` (a CI step) ·
**Evidence tier: self-consistency** · **Result: PASS**

A wall cell mirrors the fluid at its image point, which must lie within its rank's
halo. Across a seam that needs four things a single state exchange before the mirror
does not give:

- the neighbour's solid flags before wall cells are chosen;
- edge and corner ghosts, including those that also lie outside the domain;
- the mirror states themselves, and a field-valued wall temperature, before the flux;
- for a moving body, the cells the neighbour has just rebuilt, before the mirror.

The test runs 113 cases against an undecomposed run at every RK stage: cylinder,
sphere, plane, box, triangulated and moving bodies; first order, MUSCL and
clipped primitive MUSCL; adiabatic, slip, isothermal, radiative and field-valued
walls; the wall-flux correction; stretched, periodic and 3-D meshes; both halo
topologies; both fresh-cell policies. Band: per-cell difference in the fluid
`<= 1e-11`, scaled by the component's largest value. The same band holds for
`WallForce`, `MarkerForce` and the per-body marker load and torque, compared on every
rank after every step and scaled by 1e5 Pa on a strip one body radius wide.

| Largest difference from the undecomposed run | before | after |
|---|---:|---:|
| Fluid state, 2 ranks (58 of 93 cases failed before) | `1.2e-1` | `1.0e-14` |
| Fluid state, 4 ranks | at least `8.9e-2` | `1.0e-14` |
| Fluid state, moving body with `ConservativeRedistribute`, 4 ranks | `3.8e-1` | `1.0e-14` |
| `WallForce` and `MarkerForce` on any rank, 2 and 4 ranks (100 of 106 cases failed before) | `1.3e1` | `7.4e-14` |
| Gathered load on an immersed cylinder, 4 ranks, from the probe reading old halo cells | `9.8e-3` | `1.2e-14` |

**Forces.** `WallForce` and `MarkerForce` hold the whole body's force on every rank, so
they must not be reduced again. The functions that integrate a marker list cover one
rank: pass them the list from `markers_sampled_by_rank` and sum over ranks, as
`dkt_sedimentation` does.

Both are the force from the fluid alone. A face, or a marker, on a wall of the domain or
beyond it does not count, so a body flush with a wall gets no pressure on the covered
side, and its force is not the net or buoyancy force. Faces across a periodic boundary do
count. A body that crosses one needs a copy one period away; the two together count once.
Without the copy `WallForce` includes the cut face, and `MarkerForce` is not a number.

[`exact_forces.rs`](../crates/field_efvm_ibm/tests/exact_forces.rs) compares both with
forces computed from the geometry alone, on 1, 2 and 4 ranks: uniform pressure, linear
pressure and uniform shear; nine body types; meshes one and eight cells thick; bodies
free, flush with or cut by a wall, an edge or a corner, and at or across periodic
boundaries wrapped by the halo or by `StructuredBoundaryPlugin`.

| Checks, on each rank count | failed before | band |
|---|---:|---|
| `WallForce` against the exact force on the cell faces | 764 of 1604 | `1e-9` of the force on one body face |
| `MarkerForce` against the surface integral, or the same body away from the boundary | 319 of 585 | `1.5e-2`, the marker spacing; `1e-9` |
| `MarkerForce` on cells longer along x, and on graded meshes | 51 of 475 | the same |
| Wall heat and area against the exact values on the cell faces | 3708 of 6032 | `1e-9`, relative |
| Heat and area of the staircase faces of a cylinder | 429 of 528 | the same |

**Wall heat.** `compute_wall_heat_flux` counts the faces that `WallForce` counts and
returns the total heat and area on every rank, so they must not be reduced again.
`compute_wall_heat_flux_per_cell` covers one rank. The same test compares the totals, the
heat of every wall cell and the largest local flux with exact values: uniform and linear
temperature, and isothermal, field-valued, radiative and adiabatic walls. `WallForce` and
the heat also run on cells three times longer along x than along y and z, and on meshes
graded in x and y. The heat uses the fluid temperature at the cell centre beside each face,
as the solver does, and the area is that of the staircase, `4/pi` times a cylinder's own.

[`cylinder_diagnostics.rs`](../crates/field_efvm_ibm/tests/cylinder_diagnostics.rs) checks
that the faces from `collect_cylinder_staircase_faces` carry this heat when the shipped
plugins fill the ghost cells. Not covered: on a graded axis that `StructuredBoundaryPlugin`
wraps, with end cells of different width, the seam faces use the width of the ghost cell.

**Marker samples.** `MarkerForce` reads the fluid one cell width along x out from each
marker, or less where that is more than one cell along y or z, so the point stays within the
ghosts. A marker that finds no fluid cell makes `MarkerForce` not a number. The heat probes
(`compute_marker_heat_flux`, `sample_surface_point` and the profiles built on them) use the
offset the caller gives. `markers_sampled_by_rank` returns an error if that offset reaches
past the ghosts, so integrate the list it returns; without it the integral leaves those
markers out, and the profiles skip them or, in `compute_marker_heat_flux_profile`, give 0.

A developing inviscid flow moved across the periodic boundary keeps both forces to `1e-9`.
Beside a boundary that `StructuredBoundaryPlugin` wraps, the *viscous* flow itself differs
from the flow inside, by about `1e-4` in these forces; the halo wrap has no such error.

**What is refused.** If an image point lies inside the mesh but past the rank's halo,
every rank panics with the same message, at setup or at the step where a moving body
first needs it. The message names the axis and says what to change. This happens in two
ways, and the test covers both:

- *At the surface:* cells two or more times longer on one axis than another, or a
  grid so coarse that the body is a few cells wide. Any body can do this.
- *Deep inside the body, next to a domain boundary.* Planes, boxes, spheres and moving
  bodies mirror solid cells of any depth there. For planes, boxes and spheres on a mesh
  one cell thick, that is every solid cell. A CFL step reads all of those mirrors. At a
  fixed step, MUSCL slopes at the wall read only the ones next to a wall cell, and first
  order reads none; the others are not refused.

The check looks at reach, not at the size of the error, so it also refuses some runs that
would have matched. One rank is never refused.

**Where this is weak.** 40 steps, at most 4 ranks on one host, no shocks, no p4est.

---

## Viscous conservation on a triply periodic decaying shear layer (1/2/4/8 ranks)

**Benchmark:** [`bench_viscous_periodic_shear`](bench_viscous_periodic_shear/) ·
**Evidence tier: exact-invariant** · **Result: 157 of 158 gated rows PASS**; the one
FAIL is an error in this benchmark's own band · **Platform:** `x86_64` Linux,
OpenMPI, release · **Date:** 2026-12-25

### What it gates

A cube with **no boundary at all** — triply periodic, built on FIELD's new
`HaloPeriodicity` rank-wrap halo — carrying a sinusoidal shear layer plus two
cross modes on a uniform drift, with `μ = 0.75 Pa·s` (`Re ≈ 56`), HLLC, SSP-RK3
and a fixed `dt`. In such a domain total mass, **all three** momentum components
and total energy are exact invariants of the discrete system. Run at 1, 2, 4 and
8 MPI ranks on two mesh levels (`32³`/400 steps and `64³`/800 steps — the same
physical time), gating per-rank-count drift, rank-count invariance of the totals,
four non-vacuity floors, an independent numpy recomputation of the initial
totals, a leaky-boundary negative control and an **inviscid control**.

Why it had to exist: `bench_verification`'s conservation gate and every walled
viscous box give the energy row a free pass (an adiabatic wall has zero mass and
heat flux by construction, so total energy comes out invariant whether or not the
viscous energy flux `Σ_i τ_{i,d} ū_i − q_d` telescopes) and make momentum
un-gateable (a wall exerts a real impulse). Only a boundary-free box makes all
five rows live at once.

### Pass bands — derived, declared before the first run, not moved

With `ε = 2.22e-16`, headroom `10`, `N_c = n³` cells and `N_f = 3n³` faces (on a
triply periodic mesh every face is interior), `N_sub = 3·steps`:

```text
  band_drift(n, steps)        = 10 ε ( sqrt(N_sub N_f) + sqrt(N_c) )
  band_rank_initial(n)        = 10 ε · 2 sqrt(N_c)
  band_rank_final(n, steps)   = 2 band_drift + band_rank_initial
```

= `2.452e-11` at `32³`/400 and `9.760e-11` at `64³`/800. The same closed form is
written in `main.rs` and in `sweep.py`, and `sweep.py` asserts the two agree to
`1e-15` before gating. The Rust binary writes raw numbers and the bands and **no
verdict**; every PASS/FAIL is computed in `sweep.py`.

### Result

**Mass, all three momenta and energy PASS at every rank count on both levels**, at
`1.5e-14` to `2.5e-12`. No gate, band or case was changed. The energy row:

| level | run | 1 rank | 2 ranks | 4 ranks | 8 ranks | band |
|---|---|---|---|---|---|---|
| `32³`, 400 steps | this | 2.33e-14 | 2.18e-14 | 2.47e-14 | 2.36e-14 | 2.452e-11 |
| `32³`, 400 steps | previous | 7.91e-08 | 1.05e-07 | 1.10e-07 | 1.20e-07 | 2.452e-11 |
| `64³`, 800 steps | this | 8.10e-14 | 4.27e-14 | 5.20e-14 | 4.97e-14 | 9.760e-11 |
| `64³`, 800 steps | previous | 3.43e-08 | 4.54e-08 | 4.80e-08 | 5.21e-08 | 9.760e-11 |

The previous run failed all eight, because a seam ghost had no velocity gradient. The
solver now exchanges the gradients
([Conservation across rank seams](#conservation-across-rank-seams-and-halo-periodic-faces)).

Controls, all PASS: the `validate_periodic_mesh` truth table (6/6); the initial
totals against an independent numpy recomputation (worst row 7.5e-13 vs
2.27e-12); the leaky-boundary negative control (worst row 4.19e-4, **1.7e7×** the
band, so the gate has teeth); the four non-vacuity floors (KE drops 10–11 %,
tangential derivatives still at 93–94 % of their analytic initial value, `ρ > 0`,
round-off floor nine orders below the energy converted); and
the **inviscid control**: the identical box, IC, halo, reduction and step count
with `SolverConfig::viscous = false`, at `2.74e-14` (`32³`) and `8.42e-14` (`64³`),
the same size as the viscous run.

### The defect the previous run found, now fixed

This subsection describes the previous run. `--mode seam` now gives exactly 0 on every axis.

`assemble_viscous` builds both faces of every cell from the canonical
`(low, high)` pair, so an interior face is bit-identical from both of its owners
and telescopes exactly. A **seam** face is evaluated twice — as
`(last interior, high ghost)` and as `(low ghost, first interior)` — and a ghost
had `has_grad == false`, so `viscous_face_flux` took its `(true,false)` branch
on one copy and its `(false,true)` branch on the other, pulling the tangential
gradient from the *last* interior cell in one and the *first* in the other.
Those cells are `(n−1)h` apart, so the two fluxes assigned to one physical face
differ at `O(h)`.

`--mode seam` measures that with no time integration in the measurement
(`n = 16³`): the seam-face viscous energy flux differed between its two
copies by up to **11.7 %** (`3.49e2 W/m²` on z), with `|Δτ|` up to `10.2 Pa`.

Momentum survives because the only tangential entries reaching
`stress[i] = μ(g[i][n] + g[n][i])` are `∂u_n/∂x_j`, whose seam mismatch sums to
zero over the seam plane by periodicity in `x_j`. The energy flux is
`Σ_i τ_{i,n} ū_i`, a product of the mismatched stress with the local velocity,
which does not. Hence exactly one of the five rows fails — the one no walled box
could have tested.

Reproducer (serial, no MPI launcher, seconds):

```bash
cargo build --release -p dev_field_efvm \
    --example bench_viscous_periodic_shear --features mpi_uniform
./target/release/examples/bench_viscous_periodic_shear --mode seam  --n 16 --steps 160
./target/release/examples/bench_viscous_periodic_shear --mode shear --n 16 --steps 160
./target/release/examples/bench_viscous_periodic_shear --mode shear --n 16 --steps 160 --inviscid
```

Energy row with the viscous term on: `8.87e-08` before, `1.23e-14` now. With it off:
`1.09e-14`. Band `5.53e-12`.

**This corrects a recorded claim.** `assemble_viscous`'s rustdoc and the followup
`cfd-efvm-viscous-tangential-halo` both describe the one-sided tangential
gradient, and both say *"the normal derivative, the conduction term and the
conservation property are unaffected"*. The conservation property **is**
affected, on the energy row, at `O(h)`, on one rank, at any seam without the
gradient exchange.

### The remaining FAIL is this benchmark's own band

`G3 initial_mass` at `64³`, 1 vs 2 ranks: `3.223e-12` against `2.274e-12`.
`band_rank_initial`'s `sqrt(N_c)` is a random-walk model, right for the
mixed-sign momentum and energy rows (which land at `3e-14`–`5e-13`) and **wrong**
for the mass row, which is `N_c` copies of exactly `ρ₀h³` so every rounding
biases the same way. The correct deterministic bound is `2(N_c−1)ε = 1.164e-10`
(Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002,
Thm 4.1), and the measurement is 36× inside it. `sweep.py` prints that bound as
a diagnostic beside the gate. The band is **not** moved; the FAIL stands and
`cfd-efvm-periodic-shear-mass-band-rederive` is proposed to re-derive it.

### The `cfd_boundary` predicate this needed

`cfd_boundary::validate_periodic_mesh` previously refused *any* decomposed
periodic mesh (`any_periodic && !halo_plan().is_serial()`), which pinned every
periodic benchmark in the repo to one rank — including the periodic momentum arm
of the conservation gate above. It is now per axis and reads against FIELD's
`HaloPeriodicity` contract: a periodic axis is accepted on any rank count if the
halo plan wraps it, accepted on an undecomposed mesh if it does not, and refused
otherwise with the axis named. `periodic_wrap_system` now skips any axis the plan
wraps — mandatory, since the `Halo` phase runs first and under a rank split those
ghosts hold a *different rank's* data than the rank-local opposite slab. Six unit
tests in `crates/cfd_boundary/src/lib.rs` plus `--mode predicate` cover the truth
table. Nothing else in `cfd_boundary` changed.

The FIELD pin moves `8732e027 → 2d9e56c8` for `HaloPeriodicity`; the bump and the
predicate change were verified together on `macos-arm64-a` —
`cargo build --release --workspace` clean, `cargo test --release --workspace`
**215 passed / 0 failed across 56 test binaries**.

**This supersedes the "serial-*only* by construction" weakness recorded under
"Discrete conservation in a closed box" above**, and the matching sentence in
[`bench_verification/README.md`](bench_verification/README.md): FIELD now has the
rank-wrap exchange and the predicate no longer refuses a decomposed periodic
mesh. Those two texts are owned elsewhere and are not edited here.

### Where this is weak

Nine weaknesses in
[the benchmark README §6](bench_viscous_periodic_shear/README.md#6-weaknesses--where-this-test-is-weak).
The load-bearing one, stated before any number was measured: **a periodic box is
the easiest conservation test there is.** Every face is interior, every flux is
scattered twice from the same data, and the telescoping identity is close to
arithmetically forced. A PASS here would say only that the viscous flux is a
difference of face fluxes and that the periodic halo feeds both sides of a face
the same data. It says **nothing about a wall** — not `NoSlipWall`'s momentum
reflection, not the adiabatic energy condition, not the shear stress a wall
reports. Also: `μ` is 4×10⁴ times air's; conserved is not accurate; one mesh
family, face-only halo, no AMR, no graded mesh;
and rank-invariance of a *total* is implied by conservation and is therefore not
independent evidence that the solver is rank-invariant.

---

## Behaviour preservation of the 2026-12-05 sink + diagnostics harvest

`examples/bench_verification/main.rs` carried its own result sink and its own
copies of three mesh reductions. Both were harvested — the sink into
[`crates/cfd_verify`](../crates/cfd_verify/README.md), the reductions into
`cfd_solver::diagnostics` — and `bench_verification`, `p4est_multirank` and
`restart_determinism` switched over with the inline copies deleted. This section
is the evidence that nothing moved.

**What moved, and what did not.** No band, no physics, no initial condition and
no entry in `validation/manifest.toml` changed. All four reductions visit cells
in ascending index order and accumulate in a plain `f64`, exactly as the inline
copies did, so the result is bit-identical rather than merely within tolerance.

| harvested | from | to |
|---|---|---|
| `struct Results` (`check` / `note` / `require` / `finish`, the CSV) | `examples/bench_verification/main.rs` | `cfd_verify::Results`, 11 unit tests |
| `max_rel_drift`, `totals`, `rho_stats` | same file | `cfd_solver::diagnostics`, 14 unit tests |
| `owned_cells` (the halo-skipping loop) | all three binaries | `cfd_solver::diagnostics::owned_cells` |
| `count_cells_beyond` (absolute-tolerance cell count, written twice) | `examples/p4est_multirank/main.rs` | `cfd_solver::diagnostics::count_cells_beyond` |

### The side-by-side

Each gate was run on a **pristine checkout of `main` at `3d62e40`** and on the
changed tree, on the same host, and both the stdout transcript and the
`{:.17e}` CSV were diffed. Exit codes were captured directly into a file
(`cmd; echo "rc=$?"`), never through a pipe.

| gate | ranks | before | after | exit (before → after) |
|---|---|---|---|---|
| `freestream-uniform` | 1 | `12/12 checks passed -> PASS`, `max_rel_drift` 1.6339e-16 on all six cases | identical | 0 → 0 |
| `conservation` | 1 | `45/45 checks passed -> PASS`, e.g. muscl-minmod/periodic mass 1.9915e-13, energy 5.8132e-14 | identical | 0 → 0 |
| `conservation-control` | 1 | `band tripped as required -> control PASS` (sink reports `0/1 -> FAIL`, inverted on purpose), mass 9.9725e-11 | identical | 0 → 0 |
| `freestream-amr` | 1, 2, 4 | `13/13 checks passed -> PASS` at each; `cross_rank_cf_faces_total` 0 / 256 / 1024 | identical | 0 → 0 |
| `vortex-ranks` | 1, 2, 4 | `2/2 checks passed -> PASS`; `l1_density_error` 1.02512163123212735e-2 at every rank count | identical | 0 → 0 |
| `p4est_multirank` | 1, 2, 4 | all three checks PASS; ghosts exchanged 0 / 40 / 88, cross-rank C/F faces 0 / 64 / 128 | identical | 0 → 0 |
| `restart_determinism` | 1, 2 | bitwise replay PASS, digest `(21398001286, 21099935807)`, rank-count invariant PASS | identical | 0 → 0 |

Artefacts diffed, all **byte-identical**: 3 default-feature result CSVs
(`conservation.csv` 61 rows, `freestream_uniform.csv` 19,
`conservation_negative_control.csv` 2); 16 `mpi_backend` CSVs including the raw
per-rank vortex field dumps (`vortex_np1_rank0.csv` 4097 rows, and the np=2 and
np=4 splits) and the three `vortex_summary_np*.csv`; and 15 stdout transcripts.
The only lines excluded from the transcript diff are cargo build chatter, the
`wrote <path>` line (the `--out` directory differs by construction) and
OpenMPI's `mca_btl_tcp_proc` interface-pairing warning, whose job id and rank
interleave vary per run and which is present identically on both sides.

**Re-verified after rebasing onto `main` tip `d642334`** (which added
`crates/cfd_steady` and local time stepping). The whole comparison was re-run,
base against branch, on the new merge base: 19 CSVs, 15 transcripts and both
exit-code files, **all identical** — see
[`harvest-proof/POST-REBASE-d642334.txt`](bench_verification/harvest-proof/POST-REBASE-d642334.txt).
As a by-product, `main` moving `3d62e40` → `d642334` also left every number in
these gates unchanged.

**Re-verified twice more, each time `main` moved under the branch.** `main` is
busy — it moved twice while this branch was being finished — and a
behaviour-preservation claim measured two bases ago is not a claim about what
will merge, so the whole comparison was re-run from scratch each time, from a
fresh `git clone --local` of pristine `main` as the before tree:

| base | what `main` had just landed | result |
|---|---|---|
| `8b1269a` | `cfd_solver::time_target`, AUSM+-up, `bench_amr_interface_order`, deletion of `SolverConfig::muscl` | 19 CSVs, 15 transcripts, both exit-code files **ALL IDENTICAL**, comparator exit 0 |
| `f6f0253` | Liou Eq. (28)/(30) interface sound speeds, the Sedov compensated reduction, periodic MPI unblocked in `cfd_boundary`, **and the MPI-thread gate turned green** | 19 CSVs, 15 transcripts, both exit-code files **ALL IDENTICAL**, comparator exit 0 — [`harvest-proof/POST-REBASE-f6f0253.txt`](bench_verification/harvest-proof/POST-REBASE-f6f0253.txt) |

At each base, all **14 gate invocations** (3 default-feature, 11 `mpi_backend`
across np = 1, 2, 4) and both cargo builds exited 0 on each tree — 16 exit codes
per side, 32 in all, each captured with `cmd; echo "rc=$?"` straight into a file
rather than through a pipe. So the harvest is bit-exact on `3d62e40`,
`d642334`, `8b1269a` and `f6f0253`, and as a by-product each of those `main`
moves also left every number in these gates unchanged.

Only the newest base's artefacts are kept (`POST-REBASE-f6f0253.txt` and the
`…-f6f0253` evidence files); the `8b1269a` ones were deleted rather than carried,
because keeping four generations of an identical "ALL IDENTICAL" invites reading
a stale one as current. `POST-REBASE-d642334.txt` and the original
`BEFORE-AFTER-2026-12-05.txt` are kept because they are the only record of the
two earlier bases.

On the Mac side of the `f6f0253` re-run the three default-feature gates were run
before and after on **`macos-arm64-b`** (aarch64-apple-darwin,
rustc 1.100.1) — both passes pinned to the *same* host, because the transcript
carries `rustc -V` and two different Macs would read as a difference. Their
**98 compared gate lines are identical line for line**, `rustc -V` included,
with all three `EXITCODE … = 0` on both sides —
[`macos-arm64-b-before-gate-transcript-f6f0253.log`](bench_verification/harvest-proof/macos-arm64-b-before-gate-transcript-f6f0253.log)
and [`…-after-…`](bench_verification/harvest-proof/macos-arm64-b-after-gate-transcript-f6f0253.log).
The raw logs differ only in cargo's own `Compiling`/`Finished` chatter and
`mac-run`'s wall-clock line, which the comparator drops for the reasons listed
in [`harvest-proof/README.md`](bench_verification/harvest-proof/README.md). The
after run rebuilt more crates, and **that is not a performance number**.
No timing is reported here and none of these numbers are performance data.

### The whole workspace, with and without `mpi_backend`, at the branch tip

Measured at this branch's tip, each exit code captured into a file rather than
read off a pipe:

| what | where | result |
|---|---|---|
| `cargo test --release --locked --workspace` | `macos-arm64-b`, aarch64-apple-darwin | **257 passed, 0 failed, 61 binaries, rc = 0** |
| `cargo test --release --locked --workspace` | linux-x86_64, x86_64-linux | **257 passed, 0 failed, 61 binaries, rc = 0** |
| `cargo build --release --locked --workspace --all-targets --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | linux-x86_64 | **rc = 0** |
| the same `--features …mpi_backend` test suite, `-- --test-threads=1` | linux-x86_64 | **264 passed, 0 failed, 70 binaries, rc = 0** |
| `cargo build --locked --workspace --all-targets` (CI's build step) | linux-x86_64 | **rc = 0** |
| `cargo +1.96.1 clippy --locked -p cfd_verify -p cfd_solver --all-targets -- -D warnings` + CI's four `-A`s | linux-x86_64 | **rc = 0, no warnings** |

The two architectures agree on the count exactly, which is the point of running
both: **257 / 61 / 0** on an Apple M6 and on x86_64. (At the previous base
`8b1269a` the same matrix read 241 / 57 / 0 and 248 / 66 / 0; the growth is
`main`'s own new tests arriving, not this branch's.) That total includes the new
crate's **11 unit tests and its doctest** and the **14 `diagnostics` tests** —
among them `require_row_with_no_data_fails_rather_than_passing_vacuously`, the
one this harvest exists for. `--test-threads=1` on the `mpi_backend` row is the
repo's already-documented serial control for the MPI-thread flake, not a
workaround invented to get a green line here.

Hosts: the `mpi_backend` gates and the full-precision default-feature CSVs on
linux-x86_64 (x86_64-unknown-linux-gnu, Open MPI, p4est at
`$HOME/.local/p4est-validation`), because the Mac minis have no p4est. The three
default-feature gates were *also* run before and after on `macos-arm64-a`
(aarch64-apple-darwin) and their 98-line transcripts are
identical there too, with all three exit codes 0 on both sides. No timing is
reported here and none of these numbers are performance data.

### One behaviour that did change, deliberately

`cfd_verify::Results::verdict` is `checks > 0 && failed == 0`. The inline sink
returned `failed == 0`, so a gate that emitted only `note` rows — or whose
`check`/`require` calls were all skipped by an early `return`, a `cfg`, or a loop
over an empty case list — printed `0/0 checks passed -> PASS` and exited 0.
"Nothing failed" is not the claim "something passed". Every gate in the repo
today has at least one gated row, so no current verdict moves; the change closes
the hole before something walks into it, and
`gate_with_no_gated_rows_is_not_a_pass` pins it.

The companion test is the one this harvest exists for:
`require_row_with_no_data_fails_rather_than_passing_vacuously` builds the exact
shape of `freestream_amr`'s `coarse_fine_faces` precondition on a mesh that
turned out to carry no refinement jump — the measurement comes back `0.0`, the
drift `check` beside it passes perfectly on a mesh with nothing to get wrong,
and the gate verdict is `false`.

### A pre-existing defect this work measured

The harvest did not touch MPI, but running the `mpi_backend` suite surfaced the
flake described under [Test-harness MPI thread safety](#test-harness-mpi-thread-safety)
again. It is **already live on `main`** and is not caused by this change:

* [`ci/assert-mpi-gate.py`](../ci/assert-mpi-gate.py) fails on a pristine
  `3d62e40` checkout, and on the current `main` tip `d642334`, with an offender
  list byte-identical to this branch's — 22 ungated tests in
  `crates/cfd_output/src/movie.rs` (6), `crates/cfd_output/src/residual.rs` (7)
  and `crates/cfd_solver/src/positivity.rs` (9). `positivity.rs` builds a real
  `App` with `FieldDefaultPlugins` in two of its tests and takes no
  `serialize_mpi()` guard. That is exactly the regression the anti-rot gate was
  written to catch, and it is currently catching it.

  Re-measured on `main` tip `8b1269a`: still failing on a pristine checkout, and
  the offender list had **grown to 28** (the same 22, plus 3 in
  `crates/cfd_solver/tests/sod_exact_convergence.rs` and 3 in
  `crates/cfd_solver/tests/time_target_landing.rs`, landed by other branches);
  `assert-mpi-gate.py`'s whole output was byte-identical between that pristine
  tree and this one, both exit 1.

  **This has since been fixed on `main`, and the paragraphs above are kept as
  history rather than as a current claim.** Re-measured again on `main` tip
  `f6f0253`, which contains `cfd-efvm-mpi-thread-gate-green`:
  `assert-mpi-gate.py` now reports `OK — 10 multi-test MPI-touching test
  file(s), every test gated`, **rc = 0, zero offenders**, on a pristine clone
  *and* on this branch, with byte-identical output. So the defect this work
  measured was real when measured and is no longer live; this branch neither
  introduced it nor fixed it, and does not regress the now-green gate.
  Captured in
  [`harvest-proof/mpi-gate-pristine-main-f6f0253.txt`](bench_verification/harvest-proof/mpi-gate-pristine-main-f6f0253.txt)
  and [`…-this-branch-f6f0253.txt`](bench_verification/harvest-proof/mpi-gate-this-branch-f6f0253.txt).
* Measured abort rate of `cfd_solver`'s lib test binary under
  `--features cfd_solver/mpi_backend` on linux-x86_64, debug profile, libtest's
  default thread count:

  | tree | tests in binary | runs | aborts | exit codes |
  |---|---|---|---|---|
  | pristine `main` `3d62e40` | 25 | 40 | **4** (10.0%) | 134, 10, 10, 10 |
  | this branch | 39 | 40 | **1** (2.5%) | 134 |

  Same two signatures the section above documents: 134 is `free(): invalid size`
  from the allocator, 10 is OpenMPI's fatal handler carrying `MPI_ERR_OP`. The
  14 tests this branch adds to that binary touch no mesh resource, no `App` and
  no MPI, so they cannot call a collective; on these sample sizes the two rates
  are not distinguishable and the honest reading is "unchanged, and pre-existing".
* **A second pre-existing failure, found the same way — and it is a moving
  target.** CI's clippy step
  (`cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings`,
  with CI's four `-A` exceptions) was red on pristine `main` at **both** bases
  checked, but on *different* lints, which is the real finding:

  | base | pristine `main` | this branch |
  |---|---|---|
  | `8b1269a` | 2 × `unnecessary_cast` in `examples/bench_oblique_shock/main.rs:1172,1191` (`(theta_deg as f64)` where `theta_deg` is already `f64`), rc = 101 | the same two, rc = 101 |
  | `f6f0253` | 1 × `unused import: FvMesh` in `crates/cfd_boundary/src/lib.rs:683`, rc = 101 | the same one, rc = 101 |

  At each base the branch's error list is **identical** to pristine `main`'s, so
  this change adds no lint error and removes none, and the two crates it touches
  are clippy-clean on their own (`-p cfd_verify -p cfd_solver --all-targets`,
  rc = 0, no warnings) — as is CI's plain
  `cargo build --locked --workspace --all-targets` (rc = 0). Recorded in
  [`harvest-proof/clippy-gate-f6f0253.txt`](bench_verification/harvest-proof/clippy-gate-f6f0253.txt)
  and left unfixed: both files are outside this goal. That the offending lint
  changed completely between two same-day bases says the clippy step is being
  broken and repaired faster than any one branch can verify against it, which
  is worth a standing gate rather than per-branch archaeology — followup
  emitted.
* The documented serial control is clean on both trees: with
  `--test-threads=1`, 0 aborts in 12 runs each, 39/39 and 25/25 tests passing.
  Concurrency, not the collective, is the trigger — as the section above says.
* The current numbers for that suite are in
  [the branch-tip matrix above](#the-whole-workspace-with-and-without-mpi_backend-at-the-branch-tip)
  (264 / 70 / 0 under `mpi_backend`, 257 / 61 / 0 without). The older counts
  this section used to quote — 170 and 163 — were measured at the `d642334`
  base and are superseded; they are not comparable to the numbers above, because
  `main` has since added test binaries of its own.

The fleet goal `cfd-efvm-mpi-thread-gate-green` **has since landed on `main`**
and `ci/assert-mpi-gate.py` is green at base `f6f0253` on a pristine clone and
on this branch alike, so there is nothing left here to fix or to follow up:
`positivity.rs`, `movie.rs` and `residual.rs` are gated now. What this section
records is a defect that was real while it was being measured, together with
the measurement, rather than a standing complaint.

---

## Historical harvest & revalidation records (folded 2026-12-08)

The following five verification records originally lived as standalone files under
`docs/migrations/`, `docs/promote-proof/`, and `examples/VISCOUS-REVALIDATION-2026-12-05.md`
and were folded here as part of the DIRT top-level layout cleanup (preserving all
host/date provenance, checksums, and measured digits).

### `cfd_diag` front-locator migration (2026-12-05)

- **Host:** `macos-arm64-b` (Apple M6, `aarch64-apple-darwin`, Darwin 27.2.0), release builds.
- **`bench_blast_waves --gate` (`origin/main` `7c47c3a` inline `detect_features` vs `cfd_diag::detect_features`):**
  139-line gate stdout byte-identical (`md5 1b4ed44cb5646320a106558d62ae921f`, re-checked
  after clippy fixes `md5 8520473e2d3e0ade428eb95ee1db8583`), `RESULT: PASS`, exit 0,
  across all 15 cases (`hllc1`, `muscl_rk3`, `rusanov1` at N = 200..1600 plus `muscl_rk3`
  at 3200/6400/12800).
- **`bench_carbuncle` cylinder JSONs (inline vs `cfd_diag::locate_front` + `nose_protrusion`):**
  field-by-field IDENTICAL for `cyl_hllc_m10_n20.json` (PASS), `cyl_hllc_m10_n40.json` (FAIL),
  and `cyl_rusanov_m20_n40.json` (PASS); all three 26-line stdout logs IDENTICAL.
- **`bench_billig_standoff` (`case_m6_r20_hllc_fo.csv` & `shape_m6_r20_hllc_fo.csv`):**
  column-by-column IDENTICAL (`rough_cells = 4.646768e-1`, `asym_cells = 4.277902e-2`,
  `delta_over_r_meas = 5.531735620e-1`; all 120 rows of `shape_m6_r20_hllc_fo.csv`
  byte-identical; only wall time differed: 130.9 s vs 140.9 s).
- **Post-application re-verification (2026-12-08, `macos-arm64-b`, `aarch64-macos`, release):**
  After applying both parked patches (`bench_billig_standoff-to-cfd_diag.patch`,
  `bench_carbuncle-to-cfd_diag.patch`) onto `main`, both patched binaries were built
  and executed on `macos-arm64-b` and compared against the committed records:
  - `bench_carbuncle_cylinder` (`cyl_hllc_m10_n20`): `verdict = PASS`, `grade = 2`,
    `stop_reason = steps_complete`, `steps_done = 6000`, `N = 0.0`, `P = 0.6880677126`,
    `P_at_y = -0.1`, `fit_a = -0.744904349`, `fit_b = 0.4307734655`, `fit_points = 16`,
    `asymmetry_cells = 0.0`, `standoff = 0.225`, `p_wall_over_pinf = 132.4938475`, and
    all `stagline`/`front`/`field` arrays identical to committed
    `examples/bench_carbuncle/out/json/cyl_hllc_m10_n20.json` (`resid_orders = 7.334384287`
    vs `7.334361256`, rel diff `3.1e-6`).
  - `bench_billig_standoff` (`m6_r20_hllc_fo`): `CASE-STATUS: STEADY`,
    `stop_reason = plateau`, `CARBUNCLE: CLEAN` (`carbuncle_suspect = false`),
    `steps = 7925` (exact), `delta_over_r_meas = 0.5531695212` vs `0.5531735620`
    (rel diff `7.3e-6`), `delta_over_r_billig = 0.4394656652` (exact),
    `rel_err = 0.2587320581` vs `0.2587412528` (rel diff `3.6e-5`),
    `rough_cells = 0.4655342` vs `0.4646768` (`rough_tol_derived = 0.6433269` vs
    `0.6433654`), `quant_rough_cells = 0.1286654` vs `0.1286731`, `quant_rows = 40`
    (exact), `w_cells_med = 1.189432` vs `1.189430`, `asym_cells = 0.04746615` vs
    `0.04277902` (well within `asym_tol = 0.5`). The `8.2e-6` `sim_time` shift
    (`0.03966853734` vs `0.03966821147`) reflects upstream solver/dependency updates
    on `main` since the committed record, independent of `cfd_diag`.

### Shared convergence reduction re-derivation (`cfd_diag::convergence` & `_sweeplib/convergence.py`, 2026-12-05)

- **Goal:** `cfd-plugin-efvm-convergence-diag`. Merged 9 hand-written copies of
  `restrict`, `l1_error`, `frac_error`, `fitted_order`, `log_log_slope`/`fit_slope`,
  and `screen_rungs` into `crates/cfd_diag/src/convergence.rs` and
  `examples/_sweeplib/convergence.py` using the mean-centred regression estimator.
- **Result:** 49 committed numbers re-derived across `bench_shu_osher` (20 numbers,
  e.g. G1 `4.6169e-4`, G2 `muscl_minmod` order `0.469`), `bench_blast_waves`,
  `bench_cfl_consistency`, and `bench_stokes_first` — **49/49 string-identical, 0 moved**.
- **Numerical check vs `numpy.polyfit` (numpy 2.5.0):** `fitted_order` diff `7.8e-16`
  abs (`2.1e-15` rel); `restrict` vs `reshape.mean` max element diff `1.1e-16`.

### `TimeTargetPlugin` landing verification (2026-12-05)

- **Side-by-side:** `origin/main @ bd5ee20` (old `t >= t_final` overshoot loop) vs
  `TimeTargetPlugin` + `advance_to_time_target` on `linux-x86_64` (x86_64 Linux,
  release) and cross-checked on `macos-arm64-a` / `macos-arm64-b` (`aarch64-apple-darwin`).
- **Exit codes:** all gates exit 0 on both sides (`sod_exact_convergence`,
  `isentropic_vortex_convergence`, `isentropic_vortex_muscl_convergence`,
  `isentropic_vortex`, `periodic_advected_pulse`, plus `time_target_landing` unit/integration tests).
- **Measured overshoot removed (`time_target_landing.rs`, N=120/240, cfl=0.37131596254):**
  old loop stopped `3.678e-7` apart across rungs (`4.192258e-4` vs `4.188580e-4`);
  `TimeTargetPlugin` lands both rungs identically at `4.17390000000000014e-4` (spread `0.0`).
- **`sod_exact_convergence`:** N=100/200/400 L1 moved from `1.733831e-2 / 1.070826e-2 / 6.782218e-3`
  (orders `0.695 -> 0.659`) to `1.729423e-2 / 1.094240e-2 / 6.782194e-3`
  (orders `0.660 -> 0.690`, monotonically approaching asymptote); wrong-gamma negative
  control and mass conservation (`5.62500000e-5`) unchanged; all bands PASS.

### `cfd_riemann` / `cfd_eos` harvest proof (2026-12-05)

- **Goal:** `cfd-plugin-efvm-riemann-reference-and-rotated-flux`. Base `8b1269a` vs
  harvest tip on `macos-arm64-a` and `macos-arm64-b`,
  `rustc 1.100.1`.
- **`ARM=b` (`RotatedFlux` + `gasdynamics`):** all 7 logs and 7 JSONs byte-identical
  after path scrubbing:
  - Quirk duct `Dmax`: `quirk_rusanov = 1.544716391371e-7` (PASS),
    `quirk_hllc = 4.861305903093e-1` (FAIL), `quirk_muscl_hllc = 3.756956979346e-1` (FAIL),
    `quirk_hllc_textbook = 4.685180688848e-1` (FAIL), `quirk_hllc_eps0 = 1.066120000662e-4` (PASS).
  - Cylinder: `cyl_rusanov_m10_n20` (`P = -1.936416185e-1`, `N = 0.0`, `pt2/pinf = 1.292169684e2`, PASS)
    and `cyl_hllc_m10_n20` (`P = 6.880677126e-1`, `N = 0.0`, `pt2/pinf = 1.292169684e2`, PASS).
- **`ARM=a` (`cfd_riemann::exact`):**
  - 40-case Toro `riemann_matrix.log` identical; 254-line `riemann_suite_gate.log`
    identical except host/CPU-time line (8.11 s macos-arm64-a vs 8.09 s macos-arm64-b), preserving
    the exact 15 declared-band FAILs.
  - `sod_exact_convergence` identical across HLLC (`1.729423e-2 / 1.094240e-2 / 6.782194e-3`),
    AUSM+-up (`2.467885e-2 / 1.587972e-2 / 1.005054e-2`), wrong-gamma controls, and mass
    (`5.62500000e-5`), 3/3 passed.

### Viscous-stress revalidation of the four viscous examples (2026-12-05)

Re-measured after commit `eabf27d` replaced `tau_ij = mu du_i/dx_j` with the full
Newtonian stress `tau_ij = mu (du_i/dx_j + du_j/dx_i) - (2/3) mu div(u) delta_ij` and
conservative viscous energy flux (together with CFL unification `d81ac36`), then
re-verified byte-for-byte on merged tree `c94af8a` on `macos-arm64-b` (`aarch64-apple-darwin`,
release). No band was widened and no reference was swapped:

| example | reference & band | before (2026-11-28) | after (`c94af8a`, macos-arm64-b) | verdict |
|---|---|---|---|---|
| `cylinder_drag_validation` | Schaefer-Turek DFG 2D-1 `Cd = 5.5795` (5%, 2% ptp) | `Cd 5.6312` (0.93%), ptp 0.19%, `Cl 0.0124` | `Cd 5.6564` (1.38%), ptp 0.16%, `Cl 0.0129`, resid 1.77 orders | PASS |
| `sphere_drag_validation` | Schiller-Naumann `Cd = 2.6095` (5%, 3% ptp) | `Cd 2.5402` (2.66%), ptp 2.65% | `Cd 2.5413` (2.61%), ptp 2.57%, resid 1.31 orders | PASS |
| `dkt_sedimentation` | qualitative DKT (`draft >= 40%`, `kiss <= 5.0` cells, `tumble >= 0.50d`, `M <= 0.30`) | 51.7% / 3.47 cells / 5.754d / 0.286 | 50.6% / 3.53 cells (`t*u_g/d = 10.24`) / 5.463d / 0.269 | PASS |
| `sphere_drag_resolved` | analytic sphere volume (2%), null force (2e-2), Archimedes (5%) | 0.10% / 4.3e-12 / 0.58% | 0.10% / 4.35e-12 / 0.58% | PASS |
