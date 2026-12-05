# bench_mms_viscous_operator — the viscous operator against the continuum, not against itself

**Status at the time this file was created: DECLARATION ONLY. No code, no
numbers.** The bands, the ladder, the norms, the round-off floor and the four
negative controls are in [`bands.toml`](bands.toml), committed before the
example compiled. Everything measured is appended below afterwards.

## The hole this closes

`bench_mms_order` proves formal order of accuracy against a manufactured
solution. Its viscous half is **self-consistent by construction**: the analytic
source term it subtracts is differentiated from a model of the viscous operator
that lives in the benchmark's own `mms.rs`, and the benchmark's own consistency
test finite-differences *that same model*. Nothing in it ever looks at
`cfd_solver`.

So the viscous MMS passed while `cfd_solver`'s viscous operator was carrying
only `u·(∇·τ) + κ∇²T` — no `τ:∇u`, i.e. no viscous heating at all, and a
viscous operator that did not conserve energy. The benchmark's assumed operator
and the shipped operator were wrong in the same direction and the residual
cancelled. Its own worker reported the hole; this is the test that fills it.

Every future heat-transfer and TPS-coupling result rests on this operator, so
it needs a gate that compares it against the **continuum terms**, differentiated
independently, and not against another copy of itself.

## What it does

No time integration, no source term, no boundary condition, no Riemann solver.
For each resolution on the ladder:

1. Build a `UniformMesh` and set **every** cell, interior and ghost, from the
   analytic solution.
2. Call `cfd_solver::viscous_cell_states` and `cfd_solver::viscous_face_flux` —
   the production functions — and form the conservative flux divergence
   `Σ_axis (F₊ − F₋)/Δx_axis`.
3. Compare, cell by cell, against `∇·τ`, `∇·(τ·u)` and `∇·(κ∇T)` in closed form.
4. Check the order of convergence against the band declared in `bands.toml`.

The `work` term `∇·(τ·u)` is gated **separately** from the total energy flux,
because at `μ = 0.25, T ≈ 300 K` conduction is ~4 orders larger and would bury
it — which is how the historical defect survived.
