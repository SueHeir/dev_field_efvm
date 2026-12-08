# `field_efvm_riemann` — the numerical fluxes, the exact solution, and the face frame

Three things, all about an interface between two cells:

```text
numerical flux:  RiemannFlux::flux(l, r, eos, dir)        -> Rusanov | Hllc | HllcTextbook | AusmPlusUp
face frame:      RotatedFlux(F)::flux_normal(o, n, eos, n̂) -> any F, on a non-axis-aligned face
exact solution:  RiemannProblem::star() / ::sample(&star, s) / ::waves(&star, t)
```

The first is production numerics. The second is the one piece of machinery that
makes the first usable on a face whose normal is not a mesh axis. The third is
**not** production numerics at all: it is the analytic reference the shock-tube
gates score the first against, and it deliberately shares nothing with it.

## Why `exact` and `RotatedFlux` are here, and what they replaced

Harvested 2026-12-05 by goal `cfd-plugin-efvm-riemann-reference-and-rotated-flux`.
Four near-duplicate implementations went away:

| source | what was harvested | now |
|---|---|---|
| `examples/bench_riemann_suite/exact.rs` | the whole generalised exact solver — `f_and_df`, `star`, the self-similar sampler, `waves`, `pressure_positivity_margin`, `density_range`, `density_cell_average` | [`exact`] — this *is* that file, moved with `git mv` |
| `crates/field_efvm_solver/tests/sod_exact_convergence.rs` | `f_and_df`, `star_state`, `exact_density`, hard-wired to Sod through module constants, plus an inline transcription of the right-shock speed | deleted; the test calls [`exact`] and reads its wave positions from [`RiemannProblem::waves`] |
| `examples/bench_carbuncle/quirk_duct.rs` | `RotatedFlux`, `frame`, `rotate_into`, `rotate_out` | [`RotatedFlux`], [`frame`], [`rotate_into`], [`rotate_out`] |
| `examples/bench_carbuncle/cylinder_carbuncle.rs`, `quirk_duct.rs` | `pitot_over_pinf`, `normal_shock_p_ratio`, the Rankine–Hugoniot post-shock state | `field_efvm_eos::gasdynamics` (same harvest, different layer — these are EOS-level algebra in `(M, γ)`) |

The harvest changed **no band, no physics and no number**. Each affected gate
was run at the base commit and again at this branch's tip, old against new, and
the logs are committed side by side in `docs/promote-proof/`; `docs/promote-proof/README.md`
reports the diff, including the one place a number *did* move and why.

## The exact solver: what makes it an independent reference

* It takes `gamma` as a plain `f64` field of [`RiemannProblem`]. It does **not**
  take a `field_efvm_eos::Eos`. A reference that called the production EOS would stop
  being a check on the production EOS.
* It touches no [`RiemannFlux`], no reconstruction, no limiter and no time
  integration. It shares a *crate* with those; it shares no code path.
* [`RiemannProblem::sample`] is the single place the wave structure is decided.
  [`RiemannProblem::density_at_speed`] is a projection of it, asserted equal, so
  the L1 gate and a profile plot cannot disagree about which side of a wave a
  point is on.
* The vacuum case is **refused**, loudly (Toro eq. 4.40). A reference that
  silently samples a problem it cannot represent is worse than one that stops.

**Primary source, and its honest limit.** Toro, *Riemann Solvers and Numerical
Methods for Fluid Dynamics*, 3rd ed. (2009), Ch. 4 — eqs. 4.6–4.7, §4.3, §4.5,
eq. 4.40. **The book could not be obtained by this fleet** on any route; the
acquisition log records `Toro2009` as `failed`, and
`examples/bench_riemann_suite/config.toml` carries the full provenance note. The
strongest primary-source contact available is the printed star-state digits of
Toro's Table 4.1/4.3 as quoted by third parties, and the unit tests pin against
them: `p* = 0.30313`, `u* = 0.92745` (Test 1), `p* = 0.00189`, `ρ* = 2.19e-2`
(Test 2), `ρ*_R = 5.999` (Test 3), `p* = 1691.6` and `max ρ = 31.04` (Test 4).
The remaining tests are *laws* rather than digits — Rankine–Hugoniot across
every shock, isentropy and the matching Riemann invariant through every fan,
pressure/velocity continuity across the contact — which is weaker as provenance
and stronger as a check, because none of them reuses the sampler's arithmetic.

## `RotatedFlux`: what it is, and what it is not

It rotates momentum into the face frame `(n̂, t̂₁, t̂₂)`, calls the inner
scheme's own `dir = 0` path, and rotates the momentum flux back. Mass and energy
are frame-invariant. It adds **no** dissipation, no limiter and no low-Mach fix:
a carbuncle-prone scheme stays carbuncle-prone inside it, which is exactly what
`bench_carbuncle` needs.

Measured, not assumed, in the unit tests:

* For an axis-aligned normal it reproduces the wrapped flux **bit-for-bit** on
  every axis and both signs, for states with zero third velocity component.
* For a fully 3-D state it is equal to **within 4 ulp**, not bit-for-bit, and the
  reason is named in the test: `frame([1,0,0])` is `(x̂, ẑ, −ŷ)`, so the
  kinetic-energy sum inside `cons_to_prim` is evaluated as `u² + w² + v²`
  instead of `u² + v² + w²`, and IEEE addition is commutative but not
  associative. The existing doc comment in `quirk_duct.rs` claimed bit-for-bit
  without qualification; that claim is now qualified. `quirk_duct` is 2-D with
  `w = 0`, so it is in the bit-exact case, and this is why its numbers did not
  move.
* A uniform state rotated through an angle gives the rotationally transformed
  flux, for all four schemes, over a sweep of angles.
* A Mach-6 shock-aligned Riemann problem laid out at an angle matches the
  unrotated one to `1e-12` of the flux scale, from `θ = 1e-6` to `θ = 3`.
* The tangential pair is arbitrary up to a rotation about `n̂`, and the flux does
  not depend on which one [`frame`] picked.

## Who needs these next

**The rotated frame** — these cannot run on a non-mesh-aligned face without it,
and all three currently work around that:

* **`bench_oblique_shock`** — the shock sits at an angle `β` to the grid by
  construction. The gate is a shock-angle measurement, so every face the shock
  crosses is one whose true normal is not a mesh axis; today the case leans on
  an axis-aligned mesh fine enough that the staircasing is below the band.
* **`bench_prandtl_meyer`** — the expansion fan's characteristics fan out over a
  continuous range of angles, so there is no mesh orientation that is aligned
  with the flow. A body-fitted or sheared mesh for the wall turn needs
  `flux_normal` on tilted faces throughout.
* **`bench_underexpanded_jet`** — the barrel shock is curved. A curved shock on a
  Cartesian grid is the configuration that produces the staircased-normal
  artefacts `RotatedFlux` exists to remove.
* **Any future cut-cell or body-fitted case.** A cut cell's wetted face normal is
  the *geometry's* normal, never an axis; `field_efvm_ibm`'s cut-cell path is the
  obvious first consumer, and the trait's own documentation already says the
  axis-aligned default must be overridden there.

**The exact solver** — these want an analytic reference they do not have:

* **`bench_shu_osher`** — its left state is a Mach-3 shock whose post-shock
  values it computes from Rankine–Hugoniot (gate G1). The *initial* decay before
  the entropy wave arrives is a Riemann problem, and [`RiemannProblem::waves`]
  gives the exact shock trajectory to compare its locator against.
* **`bench_blast_waves`** (Woodward & Colella) — its two interacting blast waves
  start as two Riemann problems, and the early-time solution is exact until the
  waves meet. That is a free gate on the first third of the run.
* **`bench_riemann_suite`** and **`crates/field_efvm_solver/tests/sod_exact_convergence.rs`**
  already call it; they are the two consumers this harvest united.

## Honest weaknesses

* **The primary reference is second-hand.** See above: the book is unobtained,
  so five star-state digits quoted by third parties are the whole of the
  primary-source contact. Obtaining Toro 2009 and pinning the full Table 4.1/4.3
  would strengthen every shock-tube gate in the repo at once.
* **The exact solver covers no vacuum and no non-ideal gas.** It asserts rather
  than extends. Re-entry work will need a real-gas Riemann solver, and that is a
  different object, not a parameter of this one.
* **`RotatedFlux` is first-order in the face normal.** It solves the 1-D problem
  along `n̂` at the face centroid, which is the standard rotated-Riemann
  approximation; it does not account for normal variation across a curved face.
  On a cut cell with a strongly curved wetted face that is a real truncation
  error and nothing here measures it.
* **No consumer exercises the tangential components under MPI.** `quirk_duct` is
  serial and 2-D. The rotation itself is local to a face, so there is nothing
  rank-dependent in it, but that is an argument rather than a measurement.

[`exact`]: src/exact.rs
[`RotatedFlux`]: src/rotated.rs
[`frame`]: src/rotated.rs
[`rotate_into`]: src/rotated.rs
[`rotate_out`]: src/rotated.rs
[`RiemannProblem`]: src/exact.rs
[`RiemannProblem::sample`]: src/exact.rs
[`RiemannProblem::density_at_speed`]: src/exact.rs
[`RiemannProblem::waves`]: src/exact.rs
[`RiemannFlux`]: src/lib.rs
