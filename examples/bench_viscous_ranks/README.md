# `bench_viscous_ranks` — bitwise rank-count invariance of the viscous operator

**Evidence tier: verification** (a property of the discretisation, checked
against itself under a change that must not matter), not validation: there is no
experiment or external reference here. The independent reference is the
**1-rank run**, which has no subdomain boundary at all and therefore nothing to
be invariant *to*.

    python3 examples/bench_viscous_ranks/sweep.py

builds with `--features mpi_backend`, runs the 1/2/4/8-rank ladder, performs the
cross-rank-count comparison (the only place that sees more than one rank count),
regenerates the plots, and exits non-zero on any FAIL.

## The defect

`cfd_solver::assemble_viscous` builds the **tangential** columns of the face
velocity gradient from the mean of the two adjacent cells' centred gradients.
Until 2026-12-05 a ghost cell had no centred gradient of its own: forming one
locally needs its tangential neighbours, which are corner/edge ghosts, and
FIELD's halo moves only the six axis-face slabs. So a face with a ghost on
either side fell back to a **one-sided** tangential gradient.

At a *physical* boundary that is decomposition-independent — the ghost is
gradient-less at every rank count. At a *subdomain* boundary it is not: the same
face takes a two-sided average in a serial run, so the tangential stress
differed by `O(h)` between rank layouts, at **every** subdomain boundary. The
viscous-energy worker recorded this against its own change, in
`assemble_viscous`'s own rustdoc; this benchmark is what replaced that note with
a measurement.

The fix exchanges the gradient **tensor** instead of trying to form it locally.
`cfd_solver::ViscousGradients` is a 10-`f64`/cell `FieldData` store that
`viscous_gradient_system` fills for owned fluid cells and moves over the six
axis-face slabs FIELD already has, in `PreFlux` — after the boundary ghosts are
filled, before the sweep that reads them. A ghost across a subdomain boundary
therefore carries exactly the centred gradient its owner computed, and the face
takes the same two-sided average a serial run takes. No 26-neighbour halo, and
no change to `field_core`.

## The case

A 3-D Taylor–Green velocity field in a slip-wall unit box, `32³` cells:

```text
  u = (  U sin(kx) cos(ky) cos(kz),
        -U cos(kx) sin(ky) cos(kz),
         W sin(kx) sin(ky) sin(kz) ),     k = π,  U = 0.1,  W = U/4
  p = p0 + ρU²/16 · (cos 2kx + cos 2ky)(cos 2kz + 2)
  ρ0 = p0 = 1,  γ = 1.4,  R = 1,  μ = 1e-3  ⇒  Re = ρUL/μ = 100
```

Three properties earn it the job:

* **Live mixed derivatives.** `∂u_x/∂y = −U k sin(kx) sin(ky) cos(kz)` varies
  with `x`, so the two cells either side of an `x`-face hold *different*
  tangential gradients and the two-sided average genuinely differs from the
  one-sided fallback. A field varying along only one axis would hide the defect
  completely: the two cells' tangential gradients would be bit-equal and
  averaging one with the other would change nothing. The gate measures that
  spread (`max_tangential_grad_jump`) and fails its own precondition if it is
  zero, so it cannot go vacuous unnoticed.
* **Tangent to all six walls.** `u·n = 0` on every face of the box —
  `sin(kx) = 0` at `x = 0, 1`, likewise in `y`, and `sin(kz) = 0` for `w` at
  `z = 0, 1` — so plain slip walls are consistent with the flow and no boundary
  condition has to approximate anything. The `w` component exists so that a
  `z`-face seam carries a live *tangential* column (`∂w/∂x`, `∂w/∂y`): with
  `w ≡ 0` those vanish identically and the `z` seam would exercise the
  tangential average only through `∇·u`. It costs exact incompressibility, which
  a compressible gate does not need. (The box is not periodic, deliberately:
  FIELD carries no periodic rank-wrap exchange, so a periodic box would be a
  *different problem* at `size > 1`.)
* **It decays viscously**, so gate 3 is a real viscous run and not a steady
  state the operator could pass by returning zero.

All cell centres are at `(g + ½)/32` — dyadic, hence exactly representable — so
the mesh arithmetic a decomposed run does (`origin + (offset + i)·dx + ½dx`, and
the ghost-coordinate extrapolation) is bit-identical to the serial one. That is
what makes a *bitwise* claim meaningful here rather than lucky.

FIELD factors the rank count into a process grid, so the ladder decomposes
`[1,1,1] → [2,1,1] → [2,2,1] → [2,2,2]`: at 8 ranks all three axes carry a
subdomain seam and all three face orientations are exercised.

## The gates and their pass bands

Declared in `main.rs`, written into the summary CSVs, and read back by
`sweep.py`. **Fixed before the first run**, for the reasons given.

| # | gate | metric | pass band | why that number |
|---|---|---|---|---|
| 1 | `viscous-rhs` | `max_abs_rhs_deviation` vs 1 rank | **exactly `0.0`** | An exact-arithmetic claim. Both layouts visit the same faces in the same axis order with the same operands — the per-cell RHS is built as one `d` accumulated over axes 0,1,2 and assigned once — so there is no reassociation for a round-off band to absorb. A non-zero value here is a real defect, not noise. |
| 2 | `viscous-rhs --no-grad-halo` | `max_abs_rhs_deviation_nohalo` | **must exceed `1e-6`** | The negative control. With the exchange suppressed the old one-sided fallback returns, and the difference must be truncation-sized (`O(h)`), not round-off — otherwise gate 1 proves nothing. The floor comes from the serial emulation in `cfd_solver::viscous_tests`, which measured `1.07e-2` at `h = 1`. |
| 3 | `evolved` | `max_rel_state_deviation` after 200 steps | `1e-11` relative | **Not** zero, and not because of this change: `flux_system` scatters each face's inviscid flux to the two adjacent cells, so a cell's six contributions are summed in an order that depends on which of its faces are local. That reassociation is a property of the inviscid sweep. Bound estimate `sqrt(3·200)·sqrt(N_f ≈ 1.0e5)·eps ≈ 1.7e-12`; the band sits one decade above it. `examples/bench_verification` gate 3 carries the same `1e-12`-class band for the same reason. |

Gate 1 is the headline. It is deliberately **not** a time-stepped run: the claim
is about `assemble_viscous`'s arithmetic, and isolating one assembly means the
comparison cannot be contaminated by the inviscid scatter that gate 3 has to
band. Every cell — interior *and* ghost — starts from the closed form, exactly as
the `cfd_solver::viscous_tests` unit tests do, so no boundary condition enters
the measurement either.

### Preconditions each run checks on itself

A gate that passed because it tested nothing is the failure mode these guard
against. Every one of them is a FAIL, not a warning:

* `cells_match_global_grid` — the decomposed runs really own `32³` cells between
  them.
* `halo_nonvacuous` — a multi-rank run really exchanged ghost cells.
* `grad_halo_nonvacuous` — the *gradient* exchange really delivered tensors to
  ghost cells (and the negative control really delivered none).
* `tangential_gradients_differ` — the two sides of a seam face really disagree
  about the tangential gradient, so there was something for the one-sided
  fallback to get wrong.
* `cell_labels_identical` — the merged global cell label sets match between rank
  counts, so the comparison is cell-for-cell and not a reindexing artefact.
* `kinetic_energy_decayed` (gate 3) — the flow actually evolved away from the
  initial condition.

## Results

See `RESULTS.md` in this directory, written from the run, and the raw CSVs in
`results/`:

| file | contents |
|---|---|
| `viscous_rhs_vs_ranks.csv` | the cross-rank comparison for gates 1 and 2 |
| `evolved_vs_ranks.csv` | the cross-rank comparison for gate 3 |
| `vrhs_{withhalo,nohalo}_summary_np*.csv` | per-run diagnostics and the declared bands |
| `evolved_summary_np*.csv` | per-run diagnostics and the declared band |
| `sweep.log` | the full console log of the committed run |

The raw per-rank field dumps (`vrhs_*_np*_rank*.csv`, `evolved_np*_rank*.csv`)
are **not** committed — 45 files, ~47 MB, one line per owned cell. They are the
*input* to the comparison, not its result, and `sweep.py` regenerates them in
about 90 s; `results/.gitignore` says so. Everything quoted in this file and in
`RESULTS.md` comes from the CSVs that *are* committed.

![Viscous RHS rank invariance](plots/viscous_rhs_rank_invariance.png)
![Evolved state rank invariance](plots/evolved_rank_invariance.png)

## A consequence measured outside this benchmark: a serial conservation defect

This benchmark gates *rank-count invariance*. The same change turns out to fix
something strictly stronger, and it was measured rather than argued, with another
benchmark's unmodified reproducer:
`examples/bench_viscous_periodic_shear` landed on `main` with a **recorded FAIL**
on its total-energy conservation row and named a halo-exchanged cell-gradient
field as the remedy — which is what this change is.

`--mode shear --n 16 --steps 160`, **one rank**, triply periodic, `μ = 0.75 Pa·s`,
elizabeth-hpc, same source on both trees:

| tree | relative energy drift | that benchmark's declared band | verdict |
|---|---|---|---|
| pristine `origin/main` @ f6f0253 | `8.868159e-08` | `5.5347e-12` | **FAIL** |
| this branch | `8.592547e-15` | `5.5347e-12` | **PASS** |
| either tree, `--inviscid` control | `9.050816e-15` | `5.5347e-12` | PASS |

Seven decades, on a single rank, landing on the round-off floor its own inviscid
control reports — and the inviscid control is identical in every printed digit on
both trees, so the change is inert where `viscous = false`. The reason a serial
run was affected at all is that a *periodic* ghost arrives through the mesh's halo
plan (that run reports `self-owned periodic blocks/rank = 6`), not through
`cfd_boundary::boundary_system`, so the gradient exchange fills it on one rank
exactly as it fills a subdomain ghost on many.

Two honest riders. That benchmark's `--mode seam` probe still reports the
two-sided seam mismatch (worst `1.19e-1` relative) and is right to: it calls
`viscous_cell_states` directly and never sees an exchanged store, which is the
`grads = None` path. And that benchmark's README, fragment and manifest entry
still record the FAIL — they are another goal's files and are not edited from
here. Full numbers and job ids in [`RESULTS.md`](RESULTS.md).

## Where this test is weak

Stated plainly, because a gate whose limits are unwritten gets over-read:

* **Uniform spacing only.** A mesh graded along a *decomposed* axis is not
  tested, and it is the case most likely to still fail — not because of the
  gradient halo, but because `field_core::UniformMesh` extrapolates its ghost
  cell-centre coordinates from the **local** first-cell width
  (`interior_edges[0] − d_left`). On a uniform dyadic grid that reproduces the
  true neighbour centre exactly; on a graded grid it would not, and
  `assemble_viscous` reads those coordinates for `h_lo`, `h_hi` and the gradient
  span. That is a pre-existing substrate property, independent of this change,
  and it is the subject of a follow-up goal. A graded-mesh channel is therefore
  **not** the case this gate uses, deliberately.
* **No immersed boundary.** The `SolidMask` path is not exercised, so a solid
  cell straddling a subdomain seam is uncovered. Solid *neighbours* already
  contribute no gradient at any rank count (`viscous_neighbour` zeroes it), so
  the exposure is the mask's own rank-boundary behaviour, not the tangential
  average.
* **First-order inviscid flux.** Gate 3 runs HLLC without MUSCL. MUSCL's slope
  limiter has its own known rank-boundary weakness (recorded in
  `examples/bench_verification`), and mixing the two would make a failure hard
  to attribute.
* **One node, 8 ranks.** This is a decomposition-invariance check, not a scaling
  or large-rank-count check. Every rank shares one box's memory system.
* **Gate 1 is one operator evaluation.** It says the operator is layout-
  independent; it says nothing about whether the operator is *right*. That is
  what the eleven `cfd_solver::viscous_tests` unit tests and
  `crates/cfd_solver/tests/poiseuille_channel_validation.rs` are for.
