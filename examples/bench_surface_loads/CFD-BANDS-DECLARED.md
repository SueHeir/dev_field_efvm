# `cfd`: bands and diagnosis, declared before the gated ladder run

This file records the exact mathematical diagnosis of why the 2-sample probe on
the viscous solver's Hiemenz field (`bench_surface_loads -- cfd`) converges at
order ~0.93 with 4–7× larger error than the 1-sample probe, and declares the
pass bands for the gated `cfd` ladder (`ny = 32, 48, 64, 96` at `t = 8/a`)
**before** that gated ladder is executed and committed.

Declared 2026-12-07.

## Diagnosis: why 2-sample is first-order and worse than 1-sample on `cfd`

`cfd_surface::probe` has **no** arithmetic or stencil defect: on the exact
Hiemenz field (`probe`, §4.1) it achieves order 2.948 (super-convergent because
`f⁗(0) = 0`) and on the exact Stokes sphere (`sphere` arm A, §4.4) it achieves
order 1.879 matching its derived `4.33 (h/R)²` truncation error.

The cause on `cfd` is the interaction between **linear no-slip ghost reflection**
(`cfd_boundary::NoSlipWall`, `u_{-1} = -u_0`) and a flow with **nonzero wall
curvature** `u''(0) = (1/μ) ∂p/∂x ≠ 0`:

1. Near `y = 0`, the exact Taylor expansion with `u(0) = 0` is
   `u(y) = u'(0) y + ½ u''(0) y² + O(y³)`.
   Evaluating at `y_0 = +Δy/2` and `y_{-1} = -Δy/2`:
   ```
   u(+Δy/2) = +½ u'(0) Δy + (1/8) u''(0) Δy² + O(Δy³)
   u(-Δy/2) = -½ u'(0) Δy + (1/8) u''(0) Δy² + O(Δy³)
   ```
   The quadratic term is **even**, not odd. Anti-symmetric reflection
   `u_{-1} = -u_0` flips its sign, so `cfd_solver`'s wall-face viscous gradient
   is `(u_0 - u_{-1})/Δy = 2 u_0 / Δy = u'(0) + ¼ u''(0) Δy` when applied to
   the exact field — a first-order truncation error at the wall face, while all
   interior faces `(u_{j+1} - u_j)/Δy` are second-order (`O(Δy²)`).

2. Because the finite-volume scheme is conservative, steady-state momentum
   balance in cell 0 (`(u_1 - u_0)/Δy - 2 u_0 / Δy = u''(0) Δy`) and in
   interior cells (`(u_{j+1} - 2 u_j + u_{j-1})/Δy² = u''(0)`) is solved by a
   **uniform second-order velocity shift**:
   ```
   u_j = u_exact(y_j) − (1/8) u''(0) Δy² + O(Δy³),   j = 0, 1, 2, …
   ```
   This was verified directly on `bench_surface_loads -- cfd --ny 32 --diag`
   (mid-x column `i = 16`, `u''(0) = -a x / δ² = -7.1615e6 1/(m·s)`):
   `(u_num - u_exact) / (-(1/8) u''(0) Δy²) = 1.0217, 0.9807, 0.9567` at
   `j = 0, 1, 2`.

3. Applying the two probes to `u_j = u_exact(y_j) − (1/8) u''(0) Δy²`:
   * **1-sample probe** (`h₁ = Δy/2`, `τ_w = 2 μ u_0 / Δy`): algebraically
     identical to the solver's own conservative wall flux. The `-(1/8) u''(0) Δy²`
     shift cancels the `+(1/8) u''(0) Δy²` Taylor curvature term **identically**,
     leaving `τ_w` accurate to `O(Δy²)` (limited on fine grids by the
     `O(M²) ≈ 2.8e-3` compressibility floor of `M_max ≈ 0.053`).
   * **2-sample probe** (`h₁ = Δy/2`, `h₂ = 3Δy/2`, `τ_w = μ (9 u_0 - u_1) / (3 Δy)`):
     eliminates the Taylor curvature `½ u''(0) y²` but **cannot** eliminate the
     uniform shift `δu = -(1/8) u''(0) Δy²` because `w(0) = 0` is pinned with
     zero shift. The stencil amplifies `δu` by `(9 - 1)/(3 Δy) = 8/(3 Δy)` into
     a **first-order error**:
     ```
     δτ_w,2pt = μ · (8 / (3 Δy)) · (−(1/8) u''(0) Δy²) = −(1/3) μ u''(0) Δy.
     ```
     For Hiemenz, `f'''(0) = -1` so `u''(0) = -a x / δ²`, `|u''(0)| / u'(0) =
     1 / (f''(0) δ)`, `Δy = 6 δ / n_y`, and `RMS(x)/L = 1/√3`, giving the
     closed-form relative-L2 prediction:
     ```
     e_2pt_pred(n_y) = 2 / (√3 · f''(0) · n_y) ≈ 0.9368 / n_y.
     ```
     At `n_y = 32, 48, 64, 96` this predicts `2.927e-2, 1.952e-2, 1.464e-2,
     9.758e-3` — matching the measured errors (`2.654e-2, 1.837e-2, 1.403e-2,
     9.517e-3`) to 91%–97.5% and converging to ratio 1.00 as `n_y → ∞`.

`cfd_boundary::NoSlipWall` is intentionally owner-only (`ghost(interior, side,
eos)`), and linear reflection is standard 2nd-order cell-centred FVM (keeping
both interior velocity and conservative wall shear `O(Δy²)`). Therefore the
**solver-consistent** wall-shear estimator on a `NoSlipWall` boundary is the
1-sample probe at `h₁ = Δy/2`, and the 2-sample probe's first-order behaviour
is a **predicted, quantitative consequence** of linear reflection, not an
unexplained defect. A separate follow-up proposes an optional quadratic
two-interior-cell wall stencil in `cfd_solver` if unshifted near-wall velocity
is needed.

## Declared gates (`ny = 32, 48, 64, 96` at `t = 8/a`)

Every rung must reach `t_final >= 7.9 / a` (rungs capped earlier, such as
`ny = 128` when wall-clock-limited, are excluded from the gated fits).

| gate | band | derivation |
|---|---|---|
| `order_tau_1pt` (solver-consistent 1-sample `τ_w` order) | `>= 1.00` | solver-consistent wall flux cancels the reflection shift; at least 1st-order convergence toward the `O(M²)` floor |
| `finest_tau_err_1pt` (`ny = 96`, 1-sample `τ_w` rel-L2) | `< 5.0e-3` | ~2× above the `O(M²) ≈ 2.8e-3` compressibility floor at `M_max ≈ 0.053` |
| `order_tau_2pt` (2-sample `τ_w` order) | `>= 0.85` | derived 1st-order asymptote `e_2pt_pred = 2 / (√3 f''(0) n_y)` |
| `finest_tau_2pt_shift_rel` (`\|e_2pt(96) / e_2pt_pred(96) − 1\|`) | `< 0.10` | quantitative verification that the 2-sample error at `ny = 96` matches the derived reflection-shift formula `9.758e-3` within 10% |
| `finest_p_err` (`ny = 96`, nearest-sample `p_w` rel-L2) | `< 5.0e-5` | wall pressure error well below `O(M²)` |
| `max_tau_drift` (every rung, last 10% peak-`τ` drift) | `< 1.0e-4` | >10× below `finest_tau_err_1pt`, proving discrete steady state |
| `max_mach` (every rung, interior `M_max`) | `< 0.06` | pins the low-Mach incompressible-reference regime |
| `negative_control` (`ny = 96`, 1-sample `τ_w` vs wrong `f''(0) = 1.0`) | `> 0.05` | same 19% wrong-constant rejection test as `probe` |
