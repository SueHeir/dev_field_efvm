# Verification: the shared convergence reduction reproduces every committed digit

**Goal:** `cfd-plugin-efvm-convergence-diag`.
**Date:** 2026-12-05.
**What is being verified:** that `crates/cfd_diag/src/convergence.rs` and
`examples/_sweeplib/convergence.py` — the merged replacement for nine
hand-written copies of one convergence reduction — produce exactly the numbers
the hand-written copies produced, as those numbers stand committed in the
repository today.

**No benchmark is switched over in this change.** Four benchmarks are affected
and all four are either owned by another goal or not yet on `main`, so each
gets its own switch-over FOLLOWUP. This document is the evidence those
follow-ups start from: it establishes that a switch-over *should* be a no-op in
the numbers, so that if one of them does move a digit, the move is a finding
about that benchmark and not about the shared code.

## What was merged

| shared symbol | the copies it replaces |
|---|---|
| `restrict` | `bench_shu_osher::restrict` (Rust) + its `sweep.py` copy; `bench_blast_waves::block_average` (Rust) + its `sweep.py` copy; `bench_shu_osher` (single-resolution branch) `block_average` — **5 copies, 2 names, one six-line function** |
| `l1_error` | `bench_shu_osher::l1_error` (Rust) + its `sweep.py` copy |
| `frac_error` | `bench_blast_waves::frac_error` (Rust) + its `sweep.py` copy |
| `fitted_order` | `bench_shu_osher` and `bench_blast_waves` Rust copies, which are **verbatim duplicates of each other**, plus Python copies in `bench_shu_osher`, `bench_blast_waves`, `bench_cfl_consistency` and `bench_riemann_suite` — **6 copies** |
| `log_log_slope` / `fit_slope` | `bench_low_mach::log_log_slope` (Rust, with its planted-exponent unit test); `bench_stokes_first::sweep.fit_slope` (Python) |
| `screen_rungs`, `NOISE_FLOOR`, `RATIO_MIN`, `MIN_RUNGS` | `bench_stokes_first::sweep.screen_rungs` and its three `BAND_TIME_*` constants — **the only copy that exists anywhere** |

The last row is why this merge is worth doing rather than merely tidy. The
per-rung screen tells **round-off saturation** (discard the rung and every
finer one — the step count only grows, so a ladder cannot climb back off the
floor) apart from a **genuine convergence stall above the floor** (FAIL the
gate; never discard). Its absence was the documented cause of
`bench_stokes_first`'s gate-2 FAIL, and every other refinement ladder in this
repository is currently exposed to the same defect with no way to say so.

## The one numerical decision, made explicitly

The harvested fits were written three ways: the normal-equation form
`(m·Sxy − Sx·Sy)/(m·Sxx − Sx·Sx)`, `numpy.polyfit`, and the mean-centred form
`Σ(x−x̄)(y−ȳ) / Σ(x−x̄)²`. They are one estimator and differ only in round-off,
but the centred form is the conditioned one: the normal-equation numerator is a
difference of two large nearly equal products, and `log N` over a ladder is a
short span far from zero — exactly where that cancellation bites.

Both mirrors use the **centred** form. The re-derivation below is the check
that this costs nothing: **49 committed numbers, 0 moved.**

The round-off difference against the forms being replaced was also measured
directly, under `~/.venvs/bench` (numpy 2.5.0), on `bench_blast_waves`'
committed `ε` ladder:

| compared | measured difference |
|---|---|
| shared `fitted_order` vs `-numpy.polyfit(log N, log ε, 1)[0]` | `0.36546816196180615` vs `0.36546816196180537` — 7.8e-16 absolute, 2.1e-15 relative |
| shared `restrict` vs `fine.reshape(n, k).mean(axis=1)` on a 6400-cell field | max element difference 1.1e-16 |

Eleven decimal places apart from a number printed to three. The sweeps also
pass numpy arrays, so that interoperation was checked rather than assumed:
every function accepts an `ndarray` and returns plain `float` / `list[float]`.

One further asymmetry is deliberate. The Python mirror reduces with
`math.fsum` (exactly rounded) where the Rust mirror uses a naive running sum,
so the independent Python recomputation is strictly the *less* noisy of the two
instruments. That is the right direction for a cross-check, and it means the
two mirrors agree to round-off rather than bit for bit — which is all two
independent implementations can honestly claim.

## The re-derivation

    python3 -I docs/migrations/rederive-convergence.py

Exit 0 if every re-derived number is string-identical to the committed digits,
1 otherwise. Full captured output: `docs/migrations/rederive-convergence.out`.
Every number is read out of a **committed record**, never from a re-run, and
the formatter matches the language that produced the committed digits (Rust's
`{:.6e}` writes `4.631186e-1`; Python's writes `4.631186e-01`).

Two of the four benchmarks are not on `main`; their records are read with
`git show <branch>:<path>` and **nothing from those branches is copied into
this worktree.**

### 1. `bench_shu_osher` — 20 numbers, 0 moved

Records: `origin/auto/cfd-efvm-shu-osher-minimal:examples/bench_shu_osher/out/*.json`,
which commit the full `rho` array of every case at 11 significant digits.
Exercises `restrict`, `l1_error`, `fitted_order`.

This is the strongest of the four, because the whole chain is re-derivable from
committed data: the N = 6400 `muscl_mc` reference is block-restricted onto each
ladder level, the L1 density error is taken against it, and the order is fitted
through the result.

| quantity | committed | re-derived |
|---|---|---|
| G1 relative L1, `muscl_mc` N=3200 vs N=6400 | `4.6169e-4` | `4.6169e-4` |
| G2 `muscl_minmod` L1 at N=200/400/800 | `4.631186e-1` / `3.706505e-1` / `2.415918e-1` | identical |
| G2 `muscl_minmod` pairwise orders | `0.321` / `0.617` | identical |
| **G2 `muscl_minmod` three-level fitted order** | **`0.469`** | **`0.469`** |
| G2 `muscl_mc` L1 at N=200/400/800 | `4.027390e-1` / `3.081171e-1` / `1.224028e-1` | identical |
| G2 `muscl_mc` pairwise orders | `0.386` / `1.332` | identical |
| G2 `hllc1` L1 at N=200/400/800 | `6.194115e-1` / `4.847878e-1` / `4.019701e-1` | identical |
| G2 `hllc1` pairwise orders | `0.354` / `0.270` | identical |
| ungated N=1600 L1, all three schemes | `1.036373e-1` / `4.677837e-2` / `3.184802e-1` | identical |

`0.469` is this benchmark's committed **FAIL** (band `p ≥ 0.8`). The shared code
reproduces the failure, to the digit. That is the result that matters: a
deduplication that quietly turned a FAIL into a PASS would be worthless.

### 2. `bench_blast_waves` — 3 numbers, 0 moved, and an honest gap

Records: `examples/bench_blast_waves/README.md`, the committed `ε` table.
Exercises `fitted_order`.

| quantity | committed | re-derived |
|---|---|---|
| fitted order, `hllc1` | `0.365` | `0.365` |
| fitted order, `muscl_rk3` | `0.735` | `0.735` |
| fitted order, `rusanov1` | `0.274` | `0.274` |

**This one is incomplete and the gap is in the benchmark, not in the method.**
`bench_blast_waves` gitignores `out/`, so its per-case density fields are not
in the repository. The orders fitted *through* the committed `ε` values are
re-derivable; the `ε` values themselves are not, because recomputing them needs
`restrict` and `frac_error` applied to fields that were never committed. For
this benchmark, those two functions are supported only by transcription review
(they are character-for-character the harvested bodies, modulo the error type)
and by their own unit tests. Closing that gap requires re-running the ladder,
which belongs to the switch-over FOLLOWUP, not here.

### 3. `bench_low_mach` — 5 numbers, 0 moved

Records: `origin/auto/cfd-efvm-low-mach-asymptotic-only:examples/bench_low_mach/results/asymptotic-*.jsonl`.
Exercises `log_log_slope`.

| quantity | committed | re-derived |
|---|---|---|
| A1 pressure exponent `q` in `Δp/p̄ ∝ M^q` (gated, N=64) | `2.0169` | `2.0169` |
| A2 velocity exponent `s` in `‖u−u_inc‖₂ ∝ M^s` | `0.0112` | `0.0112` |
| A3 worst relative L2 velocity error | `1.3688e-2` | `1.3688e-2` |
| `q` at N=32 (robustness group) | `1.97` | `1.97` |
| `q` at N=128 (robustness group) | `2.00` | `2.00` |

This is the one case with a **physical** abscissa (Mach number) rather than a
mesh one, which is exactly why `log_log_slope` and `fitted_order` stay separate
names with a documented sign convention rather than being collapsed into one
function with a flag.

### 4. `bench_stokes_first` — 21 numbers, 0 moved

Records: `examples/bench_stokes_first/out/json/time_ny16_k*.json`, on `main`.
Exercises `screen_rungs` and `fit_slope`.

The only one of the four that exercises the per-rung screen **on real data**,
including a real saturated rung:

| sample time | committed `‖u_k − u_{k+1}‖/U` ladder | committed screen | committed order | re-derived |
|---|---|---|---|---|
| 5.0000e-03 s | 1.1678e-07, 1.4206e-08, 1.7517e-09, 2.1749e-10, 2.7096e-11 | fit, 5 of 5 | `3.0176` | identical |
| 1.0000e-02 s | 1.4116e-08, 1.7397e-09, 2.1593e-10, 2.6894e-11, 3.3474e-12 | fit, 5 of 5 | `3.0099` | identical |
| 2.0000e-02 s | 1.9209e-09, 2.3848e-10, 2.9706e-11, 3.6962e-12, **4.2088e-13** | fit, **4 of 5** | `3.0070` | identical |

At `t = 2e-2 s` the fifth consecutive difference, `4.2088e-13`, is below the
`1e-12` floor. The shared `screen_rungs` discards it and every finer rung, keeps
4 of 5, and the fit over the retained rungs gives `3.0070` — the committed
digit. The discard *note* is reproduced too, word for word apart from
"integrator" becoming "scheme" (the shared code cannot know what the ladder is
refining).

## Unit tests

Both mirrors ship the same three cases the goal names, with the same numbers,
so changing a rule in one makes the other fail:

| case | Rust test | Python test |
|---|---|---|
| planted exponent | `log_log_slope_recovers_a_planted_exponent` (`bench_low_mach`'s own test, verbatim: ε = 3.7·Mᵖ over five decades, p ∈ {1, 2, −1}) and `fitted_order_recovers_a_planted_order_on_a_refinement_ladder` | `test_log_log_slope_recovers_a_planted_exponent`, `test_fitted_order_recovers_a_planted_order` |
| saturated ladder, must be discarded | `a_saturated_ladder_discards_the_floor_rungs_and_every_finer_one` — three rungs decaying by 8, then the difference parks at ~9e-13; keeps 3 of 6, and the test also *quantifies the defect*: fitting the floor rungs too drags the order from 3.000 to 2.187, out of the band | `test_a_saturated_ladder_is_discarded` |
| stalled above the floor, must FAIL | `a_ladder_that_stalls_above_the_floor_must_fail_and_is_not_discarded` — a ratio-1.25 rung at 1e-5, five orders of magnitude above the floor; `Verdict::Stall`, **no** discard note, and a message the gate fails with | `test_a_ladder_that_stalls_above_the_floor_fails_and_is_not_discarded` |

Plus, on both sides: the floor is tested **before** the ratio (a saturated
difference stops decaying by construction, so the other order would report
every saturated ladder as a convergence failure); too-few-surviving-rungs is
**WITHHELD, not FAIL** (nothing was measured, so nothing was disproved); the
screen **cannot manufacture a pass** (a ladder every rung of which only just
survives `RATIO_MIN = 4` still fits below `bench_stokes_first`'s band edge of
2.70); and `RATIO_MIN` is **overridable**, with a test showing that a clean
first-order ladder inheriting 4.0 would be wrongly reported as a stall.

## Honest statement of where this is weak

1. **`bench_blast_waves`'s `ε` values are not re-derived** (§2). `restrict` and
   `frac_error` are proved for that benchmark by transcription and unit test
   only, because its records are gitignored. The switch-over FOLLOWUP must
   re-run the ladder.
2. **The two mirrors are not bit-identical to each other**, by design
   (`math.fsum` vs a naive sum). They are pinned to the same committed digits,
   not to each other's last bit.
3. **`restrict`'s conservation test is a round-off pin, not a proof.** It
   asserts that total mass is preserved to `1e-14` relative over a 6400-cell
   field; exact conservation of a naive running sum is not available and is not
   claimed.
4. **`RATIO_MIN = 4.0` is `bench_stokes_first`'s number, not a constant of
   nature.** It is `2²` for a factor-2 refinement under a band whose lower edge
   is 2.70. Any benchmark adopting the screen must re-derive its own; the
   docstring says so and a test demonstrates the failure mode of not doing it.
   A reviewer should treat a bench that inherits the default without comment as
   a defect.
5. **A re-derivation is not a re-run.** It proves the shared *reduction* agrees
   with the committed numbers given the committed inputs. It says nothing about
   whether the solver still produces those inputs — that is the separate
   concern `examples/_sweeplib/provenance.py` (a concurrent goal) exists for,
   and the two are complementary.
6. **`bench_shu_osher`'s records carry 11 significant digits**, so the
   re-derived L1 values agree with the committed 7-digit values but could not
   have revealed a discrepancy below ~1e-10 relative.

## What was actually run, and its exit code

Exit codes were captured directly (`cmd > log 2>&1; echo RC=$?`), never through
a pipe — `cargo test | tail` reports *tail's* status and has already produced a
false "success" in this project.

### x86_64 Linux, elizabeth-hpc

| command | where | exit code | result |
|---|---|---|---|
| `cargo test -p cfd_diag` | `build` queue, job 7615 | `RC=0` | 27 convergence tests + 29 locator tests, 0 failed |
| `cargo test -p cfd_diag` (after the NaN-message and `is_multiple_of` fixes) | local, warm target dir | `RC=0` | 28 convergence tests + 29 locator tests, 0 failed |
| `cargo +1.96.1 clippy --locked -p cfd_diag --all-targets -- -D warnings …` (the CI gate's exact lint set and pinned toolchain) | `build` queue job 7625 | `RC=101` | **FAILED**: `manual_is_multiple_of` on `fine.len() % n_coarse != 0` |
| the same clippy command after the fix | `build` queue job 7637, and again locally | `RC=0` | clean, 0 errors |
| `python3 -I examples/_sweeplib/test_convergence.py` | local (system `python3`, no numpy, no pytest) | `RC=0` | 27 tests, OK |
| `python3 -I docs/migrations/rederive-convergence.py` | local | `RC=0` | 49 numbers, 0 moved |

The clippy failure is recorded rather than quietly fixed because it is the
reason the pinned-toolchain gate exists: `fine.len() % n_coarse != 0` — the
exact expression harvested from two benchmarks — is `-D warnings` under clippy
1.96.1's `manual_is_multiple_of`. The replacement keeps the `n_coarse == 0`
test *first*, because `usize::is_multiple_of(0)` is `self == 0` and an empty
field would otherwise read as restrictable onto zero cells.

### aarch64 macOS, `mini-2` (Apple M6) — `Elizabeths-Mac-Mini-2.local`, `arm64-Darwin`

    mac-run --host auto -- 'bash .macjob-conv.sh'

| command | exit code | result |
|---|---|---|
| `cargo test --release -p cfd_diag` | `RC_RUST=0` | **28** convergence tests + **29** locator tests, 0 failed |
| `python3 -I examples/_sweeplib/test_convergence.py` | `RC_PY=0` | 27 tests, OK |
| `mac-run` itself | `MACRUN_RC=0` | the remote exit code, returned unmodified |

This is the **release** build, and it is a genuine cross-architecture check of
the one thing that could plausibly move: the four committed-digit pins
(`bench_shu_osher`'s orders, `bench_blast_waves`' orders, `bench_low_mach`'s
`q` and `s`, `bench_stokes_first`'s gate 2 and its saturated rung) are asserted
as formatted *strings*, and they match on `aarch64` at `-O3` as well as on
`x86_64` at `-O0`. The centred fit therefore does not depend on FMA
contraction or on the optimiser's reassociation at the precision these gates
are read to. Which is the right direction for the claim, since
`bench_shu_osher`'s and `bench_low_mach`'s records were produced on this very
host (`host: Elizabeths-Mac-Mini-2`).

Scheduling note, for the record: `mini-1` reported `BAD — cargo -V
failed/hung: timeout` for this goal's entire window and `mini-2` sat at its
`active=4/4` slot limit behind four other agents' jobs, so this run spent most
of an hour queued inside `mac-run` before it started. `mini-1`'s state is a
fleet-infrastructure finding, not a result of this change.

The full re-derivation (`rederive-convergence.py`) is **not** in the Mac run,
and that is a limitation rather than an oversight: `mac-run` rsyncs the
worktree *minus* `.git`, and the script reads two benchmarks' records with
`git show <branch>:<path>`. It ran on Linux only.
