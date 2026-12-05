# `bench_viscous_ranks` — measured results

Run 2026-12-05 on **elizabeth-hpc** (`x86_64-unknown-linux-gnu`, release,
OpenMPI via `/usr/bin/mpirun`, `P4EST_PREFIX=~/.local/p4est-validation`).
Full console log: [`results/sweep.log`](results/sweep.log).

    $BENCH_PYTHON examples/bench_viscous_ranks/sweep.py --no-build
    → ALL CHECKS PASSED  (exit 0)

Reproduced byte-for-byte across two independent invocations of the whole ladder
(07:38 and 07:50 UTC); every number below is identical in both.

## Decomposition actually used

FIELD factors the rank count into a process grid. The halo-cell counts the runs
report confirm which grid each rank count got, so the table is measured rather
than assumed:

| ranks | process grid | subdomain per rank | ghost cells received (all ranks) | gradient tensors received |
|---|---|---|---|---|
| 1 | `[1,1,1]` | 32×32×32 | 0 | 0 |
| 2 | `[2,1,1]` | 16×32×32 | 4 096 | 4 096 |
| 4 | `[2,2,1]` | 16×16×32 | 8 192 | 8 192 |
| 8 | `[2,2,2]` | 16×16×16 | 12 288 | 12 288 |

At 8 ranks **all three axes carry a subdomain seam**, so all three face
orientations are exercised. Every ghost cell received a gradient tensor, which is
the `grad_halo_nonvacuous` precondition.

## Gate 1 — the viscous RHS is bitwise rank-count invariant  ✅ PASS

Tolerance **exactly `0.0`**, declared in `main.rs` before the first run.

| ranks | max \|Δ viscous RHS\| vs 1 rank | band | components bit-identical | status |
|---|---|---|---|---|
| 2 | `0.000000e+00` | `0.0` | **100 %** (163 840 / 163 840) | PASS |
| 4 | `0.000000e+00` | `0.0` | **100 %** | PASS |
| 8 | `0.000000e+00` | `0.0` | **100 %** | PASS |

Not "below a band" — *every one of the five conserved components of all 32 768
owned cells is the same `f64`* as the serial run produced. (The `rho` component
is identically zero in both, as it must be: the viscous operator adds nothing to
the continuity equation. The claim has force in the four that move.)

## Gate 2 — negative control: without the exchange it breaks  ✅ PASS

Same comparison with `--no-grad-halo`, which suppresses only the gradient
exchange and leaves everything else identical. Must **exceed** `1e-6`.

| ranks | max \|Δ viscous RHS\| vs 1 rank | floor | status |
|---|---|---|---|
| 2 | `3.275362e-04` | `> 1e-6` | PASS (correctly disagrees) |
| 4 | `3.275362e-04` | `> 1e-6` | PASS |
| 8 | `3.275362e-04` | `> 1e-6` | PASS |

Nine orders of magnitude between the two ladders, on identical inputs. That gap
is the whole evidence that gate 1 measures something: the one-sided tangential
gradient is a real `O(h)` error at every seam, and the exchange removes it
exactly rather than merely reducing it.

Supporting non-vacuity figure, reported by the runs themselves:
`max_tangential_grad_jump = 3.070652e-02` — the largest disagreement between the
two sides of a seam face about a *tangential* gradient component. It is
`3.07e-2` and not zero, so the two sides genuinely had something to differ
about; a field varying along only one axis would have made this zero and the
gate vacuous.

## Gate 3 — the evolved state after 200 viscous steps  ✅ PASS

Band `1e-11` relative, declared in `main.rs`. 200 SSP-RK3 steps, HLLC + viscous,
CFL 0.4, slip walls; the kinetic energy fell to 93.97 % of its analytic initial
value, so the flow really evolved.

| ranks | max rel. state deviation | max abs. deviation | rel. KE disagreement | rel. final-`t` disagreement |
|---|---|---|---|---|
| 2 | `1.771989e-14` | `3.552714e-15` | `1.324742e-14` | `1.707588e-16` |
| 4 | `1.983057e-14` | `2.664535e-15` | `8.592919e-15` | `1.707588e-16` |
| 8 | `2.002692e-14` | `2.886580e-15` | `1.109919e-14` | `1.707588e-16` |

Band `1e-11` for all four columns; worst observed `2.0e-14`, three decades
inside. This gate is banded rather than bitwise, and not because of this change:
`flux_system` scatters each face's inviscid flux to the two adjacent cells, so a
cell's six contributions are summed in an order that depends on which of its
faces are local, and floating-point addition is not associative.
`examples/bench_verification` gate 3 carries the same `1e-12`-class band for the
same reason.

### One correction, made after the first run, and what it was

The first version of `sweep.py` normalised gate 3's deviation by each cell's
**local** reference value, and that comparison **FAILED**: `1.947e-9`, `3.782e-9`
and `2.718e-9` at 2, 4 and 8 ranks against the `1e-11` band.

The cause was the metric, not the solver. The worst offender at 2 and 4 ranks is
`rho_u` at global cell `(3, 5, 16)`, where the reference value is
`-4.655393e-08` — the Taylor–Green velocity passes through zero on whole planes,
and that cell sits on one. The *absolute* difference there is `3.7e-16`, a few
ULPs of the field's own scale (`max |rho_u| = 9.73e-2`). Dividing a few ULPs by
`4.7e-8` manufactures a `4e-9` "relative deviation" that is a statement about
the reference value's smallness, not about the two runs disagreeing.

`examples/bench_verification` already documents this exact trap, in
`max_rel_drift`: *"Each component is normalised by its own magnitude in `u0`,
which is why the free-stream state has all three velocity components non-zero: a
zero reference would make the normalisation meaningless."* This benchmark had
deviated from that house convention by accident.

**What changed and what did not.** The `1e-11` band number is **untouched** — it
was derived in `main.rs` as a round-off-growth bound
(`sqrt(3·200)·sqrt(N_f)·eps ≈ 1.7e-12`, one decade of margin) and that
derivation is a statement about *absolute* round-off relative to the field's
scale, which is the normalisation now used. The ill-conditioned local
normalisation is still computed and still reported, as the ungated diagnostic
`max_local_rel_state_deviation` (`1.947e-9` / `3.782e-9` / `2.718e-9`), together
with `max_abs_state_deviation` (`3.55e-15` / `2.66e-15` / `2.89e-15`), which
needs no normalisation to read at all. Nothing was hidden and no band was
widened; the change is a correction to a mis-specified metric, recorded here
because it was made after seeing a FAIL and a reader is entitled to judge it.

Gate 1 — the gate this benchmark exists for — was unaffected: it passed bitwise
on the first run, before any of this.

## What this does not establish

The honest limits are listed in [`README.md`](README.md) ("Where this test is
weak"). The two that matter most:

* **A mesh graded along a decomposed axis is untested**, and is the case most
  likely to still fail — not through the gradient halo, but because
  `field_core::UniformMesh` extrapolates ghost cell-centre coordinates from the
  *local* first-cell width. On this uniform dyadic grid that reproduces the true
  neighbour centre exactly; on a graded grid it would not, and
  `assemble_viscous` reads those coordinates. Pre-existing, substrate-level, and
  the subject of a follow-up.
* **Layout-independent is not correct.** These gates say the operator gives the
  same answer however the domain is cut. That the answer is *right* is what the
  eleven `cfd_solver::viscous_tests` unit tests and
  `crates/cfd_solver/tests/poiseuille_channel_validation.rs` are for.

## Re-run after rebasing onto `main` (2026-12-05, 08:22–08:28 UTC)

The branch was rebased from `bd5ee20` onto `4eafe63` (29 commits: the Riemann
suite, the movie writer, the Billig M=6 rung). The rebase was clean — nothing on
`main` had touched `crates/cfd_solver` — but a gate is only as current as its
last run, so the whole chain was re-run on the rebased tree on **elizabeth-hpc**
(release, `--features dev_field_efvm/mpi_backend,test_cfd/mpi_backend`,
`P4EST_PREFIX=~/.local/p4est-validation`):

| step | result |
|---|---|
| `cargo build --release --workspace --all-targets` | ok |
| `cargo test --release --workspace` | **132 passed, 0 failed**, 52 test binaries — includes the five p4est AMR tests, so the feature wiring is live |
| `cfd_solver::viscous_tests` | **11 passed, 0 failed**; negative control printed `max \|Δ RHS\| = 1.0741840728466609e-2` |
| `sweep.py --no-build` (1/2/4/8 ranks) | **ALL CHECKS PASSED**, exit 0 |

Every gate number came back **byte-for-byte identical** to the figures above:
`git status` reported no modification to any committed CSV or plot after the
sweep had rewritten all of them. That is a third independent reproduction of the
ladder, and it is on the tree that will actually merge.

## Re-run after the SECOND rebase, onto `main` @ `b135a0e` (2026-12-05, 14:08–14:35 UTC)

The branch sat again while **134 more commits** landed on `main`, and this time
the rebase was *not* clean: `main` had touched `crates/cfd_solver` in thirteen
commits, and three separate things on `main` broke this branch outright. All
three were caught by a build or a lint, none by inspection, and each is recorded
here because each one is a reason the earlier "clean rebase" reasoning is not a
substitute for re-running:

1. **A real content conflict in `compute_viscous_gradients`.** `4d33dd7` had
   rewritten the same gradient loop to satisfy `clippy::needless_range_loop`
   (`for (m, grad_m) in grad.iter_mut().enumerate()`), while this branch had
   moved the loop into a new shared function reading `u[c].velocity()` instead of
   `cells[c].vel`. Resolved by taking both: `main`'s iterator form with this
   branch's `u`-based source. Same arithmetic, same order.
2. **A clippy gate that did not exist when this branch was written.**
   `94edd62`/`a8341b3` added `cargo +1.96.1 clippy --workspace --all-targets -D
   warnings` to CI, and the two gradient-overlay loops this branch adds are
   exactly the shape it rejects. Measured on `mini-2` (`aarch64-apple-darwin`):
   **2 errors before the fix, 0 after**, both rewritten to
   `cells.iter_mut().enumerate()`.
3. **A deleted `SolverConfig` field.** `94edd62` removed the dead `muscl` flag;
   `main.rs` here still set it, so the bin did not compile (E0560). The line is
   simply gone — this bench is first-order inviscid by design and never used it.

Chain re-run on **elizabeth-hpc** (`x86_64-unknown-linux-gnu`, release,
`P4EST_PREFIX=~/.local/p4est-validation`, queue jobs 7793 and 7818):

| step | result |
|---|---|
| `cargo build --release --workspace --all-targets --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | ok |
| `sweep.py --no-build` (1/2/4/8 ranks) | **ALL CHECKS PASSED**, exit 0 |
| `cargo test --release -p cfd_solver --lib viscous` | **12 passed, 0 failed** — the 11 in `viscous_tests` plus `tests::viscous_operator_matches_laplacian`; negative control printed `max \|Δ RHS\| = 1.0741840728466609e-2` |
| `cargo test --release --workspace --features …mpi_backend… -- --test-threads=1` | **219 passed, 0 failed** across 64 test groups, including all five p4est AMR tests |
| `cargo +1.96.1 clippy --locked --workspace --all-targets -D warnings` (serial graph, mini-2) | 0 warnings |
| `cargo test --release --workspace` (serial comm backend, mini-2) | **212 passed, 0 failed** |

**Every gate number is again byte-for-byte identical** to the tables above: the
sweep rewrote all 20 CSVs and both PNGs and `git status` reported no modification
to any of them. That is the fourth independent reproduction of the ladder, the
second on a tree that merges, and the first across a rebase that genuinely had to
resolve `cfd_solver`.

### One failure seen, and why it is not this change

The *first* full-suite attempt (libtest default threads, one per core) aborted in
`crates/cfd_solver/tests/sod_exact_convergence.rs` with `free(): invalid size`
inside `PMPI_Allreduce`. That is the signature, verbatim, of the
`MPI_THREAD_SINGLE` harness hazard this repo already documents and fixes —
[`examples/VERIFICATION.md` § Test-harness MPI thread safety](../VERIFICATION.md#test-harness-mpi-thread-safety)
— and `sod_exact_convergence` is a binary with **three** `#[test]`s that does
**not** take `cfd_test_harness::serialize_mpi()`, so it is outside the five
binaries that fix gates. It cannot be reached by this change: that test sets
`viscous: false`, so `SolverPlugin` never registers `viscous_gradient_system` and
never performs the gradient exchange at all.

Measured rather than argued, on that one binary, 10 runs per arm: **0/10 aborts
at libtest default threads, 0/10 serial** — i.e. the few-percent intermittent the
repro script describes, not a deterministic regression. Under
`--test-threads=1`, the documented serial control, the whole workspace is 219/219.
The ungated binary is reported as a follow-up; widening the existing
`serialize_mpi` guard to it is not done from here, because it is harness code
three other workers are touching and it has nothing to do with the viscous
operator.

### And once more on the tree that actually merges, `main` @ `e56f97c`

`main` moved another ~20 commits while the above was being written (the CFL
split, the viscous drag re-measurement). Those touched
`crates/cfd_solver/src` **not at all** — checked, not assumed:
`git log b135a0e..e56f97c -- crates/cfd_solver/src` is empty, and the four files
this gate depends on (`cfd_solver/src/lib.rs`, `viscous_tests.rs`,
`bench_viscous_ranks/main.rs`, `sweep.py`) are byte-identical before and after
the rebase. The only conflict was one `[[bin]]` block in the root `Cargo.toml`,
resolved append-only.

Re-run anyway, because "the sources are identical" is still an argument about the
diff (elizabeth-hpc, queue job **7829**, 14:27–14:31 UTC):

| step | result |
|---|---|
| `cargo build --release --workspace --all-targets --features …mpi_backend…` | ok |
| `sweep.py --no-build` (1/2/4/8 ranks) | **ALL CHECKS PASSED** — gate 1 `0.000000e+00 <= 0.0e+00` at np2/np4/np8, gate 2 `3.275362e-04 > 1.0e-06`, gate 3 `1.771989e-14` / `1.983057e-14` / `2.002692e-14` `<= 1.0e-11` |
| `cargo test --release -p cfd_solver --lib viscous` | **12 passed, 0 failed** |
| `cargo test --release --workspace --features …mpi_backend… -- --test-threads=1` | **219 passed, 0 failed** |
| `git status` after the sweep rewrote all 20 CSVs and both PNGs | **empty** |

Fifth independent reproduction, and the one on the tree this branch merges from.

## Re-run after the THIRD rebase, onto `main` @ `6c11274` (2026-12-05, 15:16–15:34 UTC)

The branch sat again while **16 more commits** landed on `main` (the oblique-shock
M = 5 row floor, the Sedov G5 per-step band). This rebase was clean, and for a
checkable reason rather than a hopeful one: `git log e56f97c..6c11274 --
crates/cfd_solver` is **empty**, so nothing on `main` touched the crate this
change lives in. The only textual overlap was the one appended row in
`examples/VALIDATION.md` and one block in `validation/manifest.toml`, both
resolved append-only.

All five load-bearing files are **byte-identical across the rebase** — checked by
blob hash, not by eye: `cfd_solver/src/lib.rs`, `cfd_solver/src/viscous_tests.rs`,
`bench_viscous_ranks/main.rs`, `bench_viscous_ranks/sweep.py` and
`bench_viscous_ranks/bench.toml`. Re-run anyway, because "the sources are
identical" is an argument about the diff and not a measurement.

Chain re-run on **elizabeth-hpc** (`x86_64-unknown-linux-gnu`, release,
`P4EST_PREFIX=~/.local/p4est-validation`, queue job **8006**):

| step | result |
|---|---|
| `cargo build --release --workspace --all-targets --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | ok |
| `sweep.py --no-build` (1/2/4/8 ranks) | **ALL CHECKS PASSED**, exit 0 |
| `cargo test --release -p cfd_solver --lib viscous` | **12 passed, 0 failed** — the 11 in `viscous_tests` plus `tests::viscous_operator_matches_laplacian` |
| `cargo test --release --workspace --features …mpi_backend… -- --test-threads=1` | **224 passed, 0 failed** across 65 test groups |
| `git status` after the sweep rewrote all 20 CSVs and both PNGs | **empty** |

Gate numbers, re-measured on this tree and **byte-for-byte identical** to the
tables above:

| gate | measured | band | verdict |
|---|---|---|---|
| 1, np2/np4/np8 | `0.000000e+00`, `bitexact_component_frac = 1.000000e+00` | `<= 0.0e+00` | PASS |
| 2, np2/np4/np8 | `3.275362e-04` | `> 1.0e-06` | PASS |
| 3, np2/np4/np8 | `1.771989e-14` / `1.983057e-14` / `2.002692e-14` | `<= 1.0e-11` | PASS |

Supporting diagnostics unchanged: `halo_recv_cells` 4 096 / 8 192 / 12 288,
`ghost_gradients_received` 1.228800e4 at np8, `max_tangential_grad_jump`
`3.070652e-02`. The unit-test negative control printed
`max |Δ RHS| = 1.0741840728466609e-2` under `--nocapture`, as before. This is the
**sixth** independent reproduction of the ladder and the third on a tree that
merges.

Serial comm backend, on **mini-1** (`aarch64-apple-darwin`, release):
`cargo test --release --workspace` → **217 passed, 0 failed** across 55 groups
(fewer groups than the Linux run because the `mpi_backend` targets are absent
there, which is the point of running it).

### The index row is derived, not transcribed — checked mechanically

`examples/VALIDATION.md` is a generated file, and this branch's row was placed by
hand because two **pre-existing** faults on `main` stop the generator before it
writes. So the row was re-derived and compared: with the generator run over this
benchmark's fragment and manifest block alone, the row it emits is **byte-identical
(2 903 bytes) to the row committed here**. Every number the index quotes is
therefore read out of this benchmark's own committed CSVs at generate time,
beside the band the Rust gate took from the tolerance declared in `main.rs`.

The two blockers are both on `main` and neither is reachable from this diff —
verified by running the generator against a pristine `origin/main` tree, where it
fails identically:

1. `examples/bench_prandtl_meyer/` has **no `bench.toml` at all**, which
   `registry.py` treats as fatal.
2. `examples/bench_sedov_blast/bench.toml` is stale against the G5 re-declaration
   that landed in these very 16 commits: it reads
   `sweep.py:BANDS.G5_energy_drift`, which no longer resolves, and quotes
   `1.3e-16` from a README that has moved on.

Both are reported as follow-ups rather than fixed here: they are other
benchmarks' fragments, in a file several workers are editing concurrently.

### Clippy: this branch is clean, `main`'s gate is not

The CI gate is `cargo +1.96.1 clippy --locked --workspace --all-targets -D
warnings` with four deliberate `-A`s (`.github/workflows/ci.yml`). Run verbatim on
this tree it **fails with 2 errors — both on `main`, neither in this diff**:
`unnecessary_cast` at `examples/bench_oblique_shock/main.rs:1172` and `:1191`,
introduced by `30afa2e`, which is one of the 16 commits just merged. That file is
byte-identical to `origin/main` here and this branch does not touch it.

This branch's own code passes the same lint set:

| scope | host | result |
|---|---|---|
| `clippy -p cfd_solver --all-targets` (CI `-A` set) | mini-1 | **0 warnings** |
| `clippy --bin bench_viscous_ranks --features mpi_backend` (CI `-A` set) | elizabeth-hpc, job 8018 | **0 warnings** |

The benchmark binary is `required-features = ["mpi_backend"]`, so the Macs have no
p4est to lint it with; that is the one clippy run that has to be on Linux.

A first attempt at this check reported three errors in `crates/cfd_steady` — that
was the stricter command, run without CI's `-A` flags, and
`neg_cmp_op_on_partial_ord` is one of the four CI allows on the written-out
grounds that `!(x > 0.0)` is this codebase's deliberate NaN guard. Recorded
because the wrong command is an easy mistake to repeat.

---

## Re-earned a third time, on `main` @ f6f0253 (2026-12-05, afternoon)

`main` moved **40 commits** under this branch after the re-run recorded above, so
the whole chain was re-run rather than argued from the diff. Host elizabeth-hpc
throughout (`x86_64-unknown-linux-gnu`, release, OpenMPI,
`P4EST_PREFIX=~/.local/p4est-validation`).

| what was run | job | result |
|---|---|---|
| `cargo build --release --bin bench_viscous_ranks --features mpi_backend` | 8200 | ok |
| `sweep.py --ranks 1,2,4,8` (the whole ladder, 12 MPI runs) | 8204 | **ALL CHECKS PASSED**, exit 0 |
| `cargo test --workspace` (serial comm backend) | 8206 | ok |
| `cargo build --workspace --all-targets --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | 8210 | ok |
| `cargo test --workspace --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | 8221, 8228 | **240 passed, 0 failed**, 3 ignored |
| `cargo test --release -p cfd_solver --lib viscous_tests` | 8228 | **11 passed, 0 failed** |

Every gate number came back **byte-for-byte identical** to the table at the top of
this file: gate 1 exactly `0.0` against a tolerance of `0.0` at 2, 4 and 8 ranks;
gate 2 `3.275362e-04`; gate 3 `1.771989e-14` / `1.983057e-14` / `2.002692e-14`.
`git status` was empty after the sweep had rewritten all 20 CSVs and both PNGs —
the **seventh** independent reproduction, the fourth on a tree that merges.

The index row is still **derived**: run over this tree the generator emits a row
byte-identical, all **2 903 bytes**, to the one committed in `examples/VALIDATION.md`.

### What the rebase broke, and it was the signature doing its job

One call site. `main` landed `examples/bench_mms_viscous_operator` while this
branch was parked, and it calls `assemble_viscous` — which took a sixth argument
here. That call now passes `None`: the benchmark is single rank, so there are no
subdomain ghosts to receive a gradient, and `None` is bit-for-bit the
five-argument call it replaces. Nothing else in the tree calls the function;
`bench_viscous_periodic_shear`, also new on `main`, goes through
`viscous_cell_states`.

Three conflicts, all in the append-at-the-end registry files this repo warns
about (`Cargo.toml` `[[bin]]`, `validation/manifest.toml`,
`examples/VERIFICATION.md`). Resolved by keeping `main`'s block and appending this
branch's after it, which is the convention those files ask for.

## The fix closes a recorded conservation FAIL on `main` — measured, both trees

This is worth more than the re-run, and it was not known when the gate was built.
`examples/bench_viscous_periodic_shear` landed on `main` (commit `28a4242`) with a
**recorded FAIL**, and its §7.1 names this change as the remedy:

> `cfd-efvm-viscous-tangential-halo` already records the one-sided tangential
> gradient, and `assemble_viscous`'s own rustdoc says so. But it […] states that
> *"the normal derivative, the conduction term and **the conservation property**
> are unaffected"*. **That last clause is wrong, and this benchmark is the
> measurement.** […] The fix is the same fix (a halo-exchanged cell-gradient
> field, or a 26-neighbour halo in FIELD) but its priority is different: it is not
> a parallel-reproducibility nicety, it is a conservation defect.

So it was measured, with that benchmark's own reproducer, unmodified, on both
trees, on the same host, from the same source — `--mode shear --n 16 --steps 160`,
**1 rank**, `μ = 0.75 Pa·s`, 160 SSP-RK3 steps, triply periodic:

| tree | relative energy drift | band (that benchmark's, declared there) | verdict |
|---|---|---|---|
| pristine `origin/main` @ f6f0253 (job 8239) | `8.868159e-08` | `5.5347e-12` | **FAIL**, by four decades |
| this branch (job 8238) | `8.592547e-15` | `5.5347e-12` | **PASS**, three decades inside |
| either tree, `--inviscid` control | `9.050816e-15` | `5.5347e-12` | PASS |

Seven decades, on one rank. The viscous row lands at the **round-off floor its own
inviscid control reports**, and the inviscid control is identical in every printed
digit on both trees — so the change is inert where `viscous = false`, which is
what a fix to the viscous path should be. The other four rows (mass and the three
momenta) were already at `1e-14` and stay there.

**Why a serial run was ever affected,** which is the part that makes this more
than a parallel nicety: a periodic ghost arrives through the mesh's **halo plan**
(FIELD's self-owned periodic blocks — that run reports
`self-owned periodic blocks/rank = 6`), not through `cfd_boundary::boundary_system`.
`viscous_gradient_system`'s exchange therefore fills a periodic ghost on one rank
exactly as it fills a subdomain ghost on many, and the seam face stops being
two-valued. The defect and the fix were never really about rank count; rank count
is just where they were first noticed.

**What this does NOT say, stated because the number is still on the screen.** That
benchmark's `--mode seam` probe still reports the two-sided mismatch —
`1.801209e2` / `1.111186e2` / `3.555079e2` W/m² per axis, worst `1.19e-1`
relative — and it is *right* to. That probe calls `viscous_cell_states` directly
and never sees an exchanged store, which is the `grads = None` path. The fix lives
in the scheduled path (`viscous_gradient_system`, then `assemble_viscous` with
`Some`), not in the locally-formed gradients the probe inspects. Anyone reading
that table should read it as a measurement of the fallback, not of the solver.

That benchmark's README, `bench.toml` and manifest entry still record the FAIL,
and this branch does **not** edit them: they are another goal's files, in
directories several workers are touching. Re-gating them is a follow-up.

### The environment `main` changed under this branch

Both of these are `main`'s, both verified against a pristine `origin/main` tree,
and neither is reachable from this diff.

1. **The registry generator's blocker set moved.** `bench_sedov_blast`'s stale
   fragment, blocker 2 in the section above, was **fixed on `main`** (`fe9194c`).
   Two new ones replaced it, so `python3 -I tools/registry.py check` still exits
   2 on `main` and on this branch alike: `examples/bench_viscous_periodic_shear/`
   and `examples/bench_prandtl_meyer/` ship with **no `bench.toml` at all**, and
   `examples/bench_stokes_first/bench.toml` quotes a `'70 of 71'` its own README
   has moved past. All three reproduce on the pristine tree; all three are other
   benchmarks' files. This is why this branch's `VALIDATION.md` row is still
   hand-placed, and why it is re-derived against the generator instead of trusted.
2. **CI clippy is red on `main` for a new reason.** The gate run verbatim now
   fails with `error: unused import: FvMesh` at
   `crates/cfd_boundary/src/lib.rs:683`, from `316066b` — in a file whose blob
   hash (`0b45dade`) is identical to `origin/main` here and which this branch does
   not touch. The two `bench_oblique_shock` `unnecessary_cast` errors recorded
   above are **gone**, fixed on `main`.

This branch's own code is clean under the identical lint set and the same four
deliberate `-A` flags, re-checked on this tree (job 8236):

| scope | result |
|---|---|
| `clippy --locked -p cfd_solver --all-targets` | **rc 0, 0 warnings** |
| `clippy --locked -p dev_field_efvm --features mpi_backend --bin bench_viscous_ranks --bin bench_mms_viscous_operator` | **rc 0, 0 warnings** |

## A defect found in this branch's own `validation/run.sh` wiring, and fixed

Found while reviewing the rebased diff rather than by a failing gate, which is
why it is written down. The line this branch added to `validation/run.sh` read

    "${BENCH_PYTHON:-python3}" examples/bench_viscous_ranks/sweep.py --no-build

and `--no-build` was wrong. The `cargo build` earlier in that same `full`-mode
block builds only `--bin restart_determinism --bin p4est_multirank`, so on a
clean checkout `target/release/bench_viscous_ranks` does not exist when the line
runs, and `run.sh` is a `set -e` script.

Measured on a clean `git archive HEAD` tree with no `target/` at all
(`$TMPDIR/cleantree2`, elizabeth-hpc, job 8265), both arms from the same tree:

| arm | what ran | result |
|---|---|---|
| A — the line as this branch had it | `sweep.py --no-build --ranks 1,2` | **rc 1**, `mpirun` exit 183 on all six invocations, then a Python traceback: `RuntimeError: np=1: expected 1 dumps matching vrhs_withhalo_np1_rank*.csv, found 0` |
| B — the fixed line | `sweep.py --ranks 1,2,4,8` | **rc 0, ALL CHECKS PASSED** |

So `validation/run.sh full` would have gone red on a clean checkout, and it would
have read as this gate failing rather than as a missing binary. The fix drops
`--no-build`: `sweep.py` builds exactly `--bin bench_viscous_ranks --features
mpi_backend` and is a no-op when that is already current, so letting it build is
both correct and cheap. Adding the bin to the shared `cargo build` line above
would also work and is deliberately not done — that line is shared with other
benchmarks, and this repo's append-only convention exists to keep concurrent
workers out of each other's lines.

Arm B is also the **ninth** reproduction of the whole ladder, and the first from
a cold tree: built from scratch in a `git archive` export with no `target/`, it
reproduced **73 of 73** committed artefacts — all 26 result CSVs, `sweep.log`'s
companions and both PNGs — **byte-identically**. That is a clean-clone
reproduction, not an incremental re-run in a warm worktree.

## Final state of this branch, as committed

| check | command | result |
|---|---|---|
| the ladder, 1/2/4/8 ranks | `sweep.py --ranks 1,2,4,8` (job 8251) | **ALL CHECKS PASSED**, `git status` empty afterwards |
| the clean-tree ladder | arm B above (job 8265) | **ALL CHECKS PASSED**, 73/73 artefacts byte-identical |
| viscous unit tests | `cargo test -p cfd_solver --lib viscous_tests` | **11 passed, 0 failed** |
| cfd_solver in full, incl. doctests | `cargo test -p cfd_solver` (job 8248) | **44 passed, 0 failed** |
| whole workspace, serial backend | `cargo test --workspace` (job 8206) | ok |
| whole workspace, MPI + p4est | `cargo test --workspace --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` (job 8250) | **240 passed, 0 failed, 3 ignored** |
| clippy, CI's exact lint set | `-p cfd_solver --all-targets`; both touched bins under `mpi_backend` (job 8248) | **rc 0, 0 warnings** |
| the index row is derived | generator over this tree vs committed row | **byte-identical, 2 903 bytes** |
