# `sphere`: bands and predictions, declared before the case was run

This file is committed **before** `stokes.rs` produces a single number, so that
the git history shows the bands were derived from the formal order of the method
and not fitted to the measurement. It is the same discipline §5.1 of the README
argues for, applied prospectively instead of retrospectively.

Declared 2026-12-05, on the tree that already carries the `ode`, `probe`,
`erosion` and `handoff` cases.

## Why this case exists

README §5.3 and §5.4 name the same thing as the largest gap in this benchmark:

> Nothing here establishes probe accuracy on a **curved immersed** wall, where
> the staircase mask, the marker normals and the trilinear sample all contribute
> error. That is the single largest gap, and it is the configuration a
> plume-on-a-plate case would actually use for the plate edges.

The `probe` case (§4.1) is a flat, grid-aligned boundary wall. `stations_from_markers`
— the immersed-wall half of `cfd_surface`'s reason for existing, and the half the
goal statement names first ("along an immersed or boundary wall") — is covered
only by a field-mapping unit test. `sphere` closes that, against an exact
solution rather than against another code.

## The reference: Stokes flow past a sphere (Stokes 1851)

Creeping flow (`Re → 0`) past a fixed sphere of radius `R` in a uniform stream
`U ẑ`, with `r̂`, `θ̂` the spherical unit vectors about `ẑ`:

```
u_r =  U cosθ (1 − 3R/2r + R³/2r³)
u_θ = −U sinθ (1 − 3R/4r − R³/4r³)
p   = p∞ − (3/2) μ U R cosθ / r²
```

This is an exact solution of the steady Stokes equations (Lamb 1932 §337;
Batchelor, *An Introduction to Fluid Dynamics*, §4.9; Landau & Lifshitz,
*Fluid Mechanics* 2nd ed. §20). Its wall values are closed form:

```
τ_w(θ) = (3/2) μ U sinθ / R,   direction −θ̂   (downstream)
p_w(θ) = p∞ − (3/2) μ U cosθ / R
```

and the probe's own model `τ_w = μ ∂u_t/∂n|₀` is **exact** for this flow, not an
approximation: the full stress is `σ_rθ = μ(r ∂(u_θ/r)/∂r + (1/r)∂u_r/∂θ)`, and at
`r = R` no-slip holds over the whole surface, so `∂u_r/∂θ = 0` and `u_θ/r = 0`
there, leaving `σ_rθ|_R = μ ∂u_θ/∂r|_R`. Differentiating gives
`∂u_θ/∂r|_R = −(3/2) U sinθ / R`, which is the `τ_w` above.

**The independent integral check is Stokes' drag law**, which no part of this
repository can produce:

```
F = 6π μ R U,   of which  4π μ R U  is viscous and  2π μ R U  is form drag.
```

Both splits are recovered here by integrating the probe's own per-station
`shear` and `pressure` over the marker lattice, so the gate is on the hand-off
record a DEM coupler would actually read, not on an internal quantity.

**The heat-flux reference** is the exact harmonic temperature field
`T(r) = T∞ + (T_w − T∞) R/r`, which satisfies `∇²T = 0`, equals `T_w` on the
sphere and `T∞` at infinity, and has `q_w = k_w (T∞ − T_w)/R` uniformly over the
wall. The probe fits `T − T_w` with the wall value imposed as structure, exactly
as it does for the slip velocity, so this is a reference for the same code path.
README §5.5 records that `q_w` is today verified only against a manufactured
*linear* field in a crate unit test; this is the first curved-wall check of it.

## The two arms, and why they are separated

* **Arm A, `analytic`** — the exact field is handed to the probe through a
  `FlowSampler` closure, so there is **no** interpolation error and no mask. Its
  error is the wall-normal fit's own error on a **curved** wall with
  **non-axis-aligned normals**. This is the direct analogue of §4.1 and it is
  what is **gated** below.
* **Arm B, `mesh`** — the same exact field is imposed on a uniform Cartesian
  mesh, a `SolidMask` is built from the sphere's signed distance, and the probe
  runs through `MeshSampler`. That adds the staircase mask and the renormalised
  trilinear sample. This is the configuration a real immersed run uses, and it
  is **REPORTED, not gated**, for the reason §5.1 gives: it has never been
  measured here, so any band chosen now would be a band chosen from the
  measurement.

## Declared gates (arm A)

Ladder in the offset scale: `h₁ = R/m`, `h₂ = 2R/m`, for
`m = 8, 16, 32, 64, 128, 256`. 2048 Fibonacci markers. Error metric is the
relative `L₂` over stations, normalised by `max|exact|`, as everywhere else in
this benchmark.

| gate | band | where the band comes from |
|---|---|---|
| observed order, 1-sample `τ_w` | ≥ 0.90 | formal order 1 of a one-offset fit |
| observed order, 2-sample `τ_w` | ≥ 1.80 | formal order 2 of a two-offset fit |
| finest-rung 2-sample `τ_w` error | < 3e-4 | derived below |
| observed order, 1-sample `q_w` | ≥ 0.90 | formal order 1, same fit |
| observed order, 2-sample `q_w` | ≥ 1.80 | formal order 2, same fit |
| shear **direction** error | < 1e-9 rad | exact by construction, see below |
| Stokes drag, `F/6πμRU − 1` at N = 20000 | < 1e-2 | `cfd_ibm`'s own documented claim |
| negative control (vs `3/2 → 1`) | > 0.05 | a 33 % wrong constant must be caught |

**Where `3e-4` comes from.** The two-offset fit's truncation error in `a₁` is
`−a₃h₁h₂` with `a₃ = (1/6) ∂³u_t/∂n³|₀` (README §4.1). For this flow

```
∂³u_θ/∂r³|_R = −(9/2 + 15) U sinθ / R³ = −19.5 U sinθ / R³  ⟹  a₃ = −3.25 U sinθ / R³,
a₁ = −(3/2) U sinθ / R,
```

so with `h₂ = 2h₁ = 2h` the **relative** error is `|a₃·2h²/a₁| = 4.33 h²/R²`,
independent of `θ`. At the finest rung `h = R/256` that is `6.6e-5`, and the
`L₂`-over-stations metric divides by `max sinθ` while averaging `sinθ`, which
scales it by ≈ 0.7 to ≈ **4.6e-5**. The band is 5× that estimate. This also
predicts the whole ladder, so the measured column can be checked against
`4.33 h²/R² × 0.7` row by row, and that comparison is printed.

**Why the direction error is gated at `1e-9` rad and not at the fit's order.**
At fixed `(θ, φ)` the tangential part of the slip velocity is `u_θ θ̂` for
*every* `r`, so the direction of the tangential slip does not vary along the
normal at all. The per-component fit must therefore return a shear vector
parallel to `θ̂` to round-off, whatever the offsets are. A failure here is a
structural bug in the projection, not a discretisation error, so the band is a
round-off band.

**Why the drag band is sourced and not guessed.** `crates/cfd_ibm/src/sphere.rs`
documents its own Fibonacci lattice as "~2000 gives a sub-percent solid-angle
quadrature". The drag gate runs at N = 20000, an order of magnitude finer, so
1 % is a band taken from an existing documented claim about the quadrature this
case uses, not from this case's output. The N ladder (500 / 2000 / 8000 / 20000)
is reported so the claim itself is visible.

## Declared predictions (arm B, reported not gated)

Written down now so the measurement can falsify them:

1. **The 2-sample fit loses its second order on the mesh.** Trilinear
   interpolation of a smooth field at an arbitrary point is `O(h_cell²)`. On a
   curved wall the sample points are at `r = R + h` and **cannot** be made to
   land on cell centres — the trick §4.1 relies on, and which `cell_centre_offsets`
   exists to provide, is unavailable here. An `O(h²)` error in `w(h)` divided by
   an offset `O(h)` is an `O(h)` error in `a₁`. So both the 1-sample and the
   2-sample fit should be **first order** in arm B, and the 2-sample fit's extra
   order should simply not appear.
2. **The order may be noisy rather than clean.** The trilinear error constant
   depends on where each sample lands inside its cell, which on a curved wall
   varies from station to station and does not vary smoothly with `h_cell`. A
   ragged ladder here is expected and is itself the result.
3. **The 2-sample fit may be the worse estimator**, as it already is on the
   solver's field (README §4.3), and for the same structural reason: it has no
   cancellation available.

If prediction 1 holds, the practical statement for a plume-on-a-plate case is
that the probe's higher-order option buys nothing on an immersed curved wall
and the first-order option should be the default there — which is a design
conclusion, and is the kind of thing this benchmark is for.
