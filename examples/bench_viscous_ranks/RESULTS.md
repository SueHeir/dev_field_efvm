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
