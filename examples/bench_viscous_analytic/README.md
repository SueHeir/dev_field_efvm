# `bench_viscous_analytic` — the viscous path against two closed-form solutions

**Analytical tier.** Two momentum-only validations of this repo's
Navier–Stokes viscous term against exact solutions of the incompressible
Navier–Stokes equations:

| case | what it is | what it pins |
|---|---|---|
| **A** | Stokes' first problem: an impulsively started no-slip wall under initially quiescent gas | the viscous operator's **order of accuracy** in space and time, and its **diffusion rate** (`√(νt)` scaling) |
| **B** | steady planar Couette: two no-slip walls in relative motion | the **sign and magnitude of the x-momentum viscous flux**, read out of the solver's own stencil, against the exact constant `τ = μU/H` |

Case B is the load-bearing one. Every entry-heating result this repo will ever
produce rests on the momentum viscous flux having the right sign and the right
coefficient at a wall; nothing in the repo checked that against an exact
*constant-stress* reference before this benchmark. The shipped plane-Poiseuille
gate (`crates/cfd_solver/tests/poiseuille_channel_validation.rs`) checks the
same operator through a *profile* comparison with a body-force driver, which
constrains `μ` but never looks at the wall flux itself.

**This benchmark deliberately contains no temperature gate and no
wall-heat-flux gate.** See [Sec. 6](#6-what-is-deliberately-excluded-and-the-next-rung).

Run it:

```bash
python3 examples/bench_viscous_analytic/sweep.py --plan     # case list + pass bands
python3 examples/bench_viscous_analytic/sweep.py --build    # one release build per Mac
python3 examples/bench_viscous_analytic/sweep.py --run      # 17 cases, fanned across both Macs
python3 examples/bench_viscous_analytic/sweep.py --plot     # fit, gate, figures, tables
```

`--plot` touches no compute: it reads `out/json/*.json`, which are committed,
and regenerates every number and figure below. `--plot` exits non-zero iff a
gated check is not PASS.

---

## 1. Result

<!-- RESULT:BEGIN -->
*(filled in by `sweep.py --plot`; see Sec. 7 for the measured tables)*
<!-- RESULT:END -->

---

## 2. The reference, and exactly how far its provenance goes

### 2.1 Case A — Stokes' first problem

The governing problem is transcribed **verbatim** from a source read in full,
MIT OpenCourseWare 2.25 *Advanced Fluid Mechanics* (Fall 2013), problem
"Stokes First Problem ATP", its Eqs. (1)–(5):

```text
  ρ ∂u/∂t = µ ∂²u/∂y² ,   0 < y < ∞                      (1)
  u(y = 0, t) = U                                        (2)
  u(y → ∞, t) → 0                                        (3)
  u(y, t = 0) = 0                                        (4)
  τ_W(t) = µ (∂u/∂y)|_{y=0}                              (5)
```

That source carries the problem and the wall-stress definition but stops at
dimensional analysis — it establishes `τ_W ∝ µU/√(νt)` and `δ = C√(νt)` (its
Eqs. (14), (18)) without printing the closed form. The closed form used as the
reference here is

```text
  u(y, t) / U = erfc(η) ,        η = y / (2 √(ν t)) ,      ν = µ/ρ.        (A)
```

**Provenance of (A), stated honestly.** The textbook attribution is
*Schlichting, Boundary-Layer Theory, 7th ed. (McGraw-Hill, 1979), Chap. V §4*.
That is **second-hand**: neither White's *Viscous Fluid Flow* nor Schlichting
was obtainable on this machine or online on 2026-12-05 (no copy on disk, no copy
in the fleet literature cache; the ERAU open textbook that reproduces (A)
returned HTTP 403). The section pointer comes from a peer-reviewed paper that
*was* read — I. C. Christov, "Stokes' first problem for some non-Newtonian
fluids: Results and mistakes", *Mechanics Research Communications* **37**(8),
717–723 (2010), arXiv:1009.4416, footnote 1, which attributes the problem and
its solution to "Schlichting, 1979, Chap. V §4" (and notes that calling it the
Rayleigh problem is a misattribution). **No equation number from White or
Schlichting is quoted anywhere in this benchmark, because none could be
verified.** This is recorded as weakness (6) in Sec. 5.

What makes (A) safe to gate against despite that is that it does not need a
citation to be checkable. Substituting (A) into (1)–(4) is a two-line exercise:
with `η = y/(2√(νt))`, `∂u/∂t = (U/√π) e^{-η²} · η/t` and
`ν ∂²u/∂y² = (U/√π) e^{-η²} · η/t`, and (A) satisfies (2), (3), (4) by
inspection (`erfc(0) = 1`, `erfc(∞) = 0`, and `η → ∞` as `t → 0⁺` for any
`y > 0`). The reference is therefore self-certifying, and the `erfc`
implementation that evaluates it is separately pinned — see Sec. 4.3.

**Derived constants, with their derivations.** The two integral thicknesses used
by the `√(νt)` growth gate follow from (A) and two standard definite integrals,
`∫₀^∞ erfc(η) dη = 1/√π` and `∫₀^∞ erfc²(η) dη = (2-√2)/√π`:

```text
  δ₁(t) = ∫₀^∞ (u/U) dy        = (2/√π) √(νt)            = 1.1283791670955126 √(νt)
  θ(t)  = ∫₀^∞ (u/U)(1 - u/U) dy = (2(√2-1)/√π) √(νt)     = 0.4673899554606649 √(νt)
```

(`dy = 2√(νt) dη`, so each integral is `2√(νt)` times its `η`-space value.) The
first of those two integrals is verified numerically by quadrature in
`common.rs::erfc_self_check`, so the `δ₁` constant is machine-checked and not
merely asserted; the `erfc²` integral is not independently re-derived here and
the `θ` constant is the one number in Case A taken on trust from the standard
result — which is why the gate is on **both** the fitted `t`-exponent (which is
independent of the constant) and the constant itself.

`θ` is the quantity the goal calls the momentum thickness, and it is the one
gated; `δ₁` is reported alongside it.

### 2.2 Case B — steady planar Couette

For steady, fully-developed, constant-property, incompressible flow between two
parallel plates a distance `H` apart, the lower at rest and the upper
translating in its own plane at `U`, with `∂/∂x = ∂/∂z = 0` and `v = w = 0`, the
momentum equation reduces to `d²u/dy² = 0` and the solution with no-slip at both
walls is

```text
  u(y) = U y / H ,          τ = µ du/dy = µ U / H   (constant in y).        (B)
```

**Provenance.** (B) is derived in two lines from the reduced momentum equation
above, so like (A) it is self-certifying; the derivation is spelled out in
`couette.rs`'s module docstring. Its standard textbook home is White's
*Viscous Fluid Flow* §3-2, "Couette flows" — **cited by section name only, and
not by equation number, for the same reason as Case A**: the book could not be
read here. (The shipped Poiseuille gate in `crates/cfd_solver/tests/` cites
"White 3rd ed. §3-2.3" for plane *Poiseuille* flow; §3-2 in that edition is the
Couette group, so that pointer looks misnumbered. This benchmark does not
propagate it and does not change it — see the FOLLOWUP in Sec. 8.)

The configuration (lower wall at rest, upper wall moving at `U∞`, flow depending
on `y` only) matches B. Cantwell, *Fundamentals of Compressible Flow* / AA210A
Ch. 8 "Viscous flow along a wall", §8.3 "Plane, Compressible Couette Flow",
which **was** read here (slide deck, equations typeset as images, no equation
numbers — so quoted by section, not by number). That chapter also contains the
*compressible* Couette energy integral and the recovery temperature of its
§8.9.1, which is precisely the next rung this benchmark cannot reach; see
Sec. 6.

---

## 3. The set-up, and where every pass band came from

### 3.1 Physical and numerical parameters (identical for both cases)

| quantity | value | why |
|---|---|---|
| `ρ₀` | 1.0 kg/m³ | |
| `T₀` | 300 K | ⇒ `p₀ = ρRT₀ = 86117.4 Pa`, `a₀ = 347.189 m/s` |
| `µ` | 1.0 Pa·s, `Viscosity::Constant` | pins `ν = 1 m²/s` as a *known number*; Sutherland `µ(T)` would make the reference depend on the temperature field, which this benchmark deliberately does not gate |
| `U` | 1.0×10⁻³ m/s | `M = U/a₀ = 2.88×10⁻⁶` |
| `L` (case A) / `H` (case B) | 1.0 m | |
| flux | **HLLC** (with this repo's Thornber low-Mach correction) | |
| integrator | SSP-RK3 | |
| CFL | 0.3, and every run uses `fixed_dt` | reproducibility: `dt` is computed by replicating `cfl_system`'s own `λ`, then rounded down so the sample times are exact whole numbers of steps |
| `nx`, `nz` | 3, 1 | `∂/∂x = ∂/∂z = 0`; slip walls in `z`, zero-gradient in `x` |
| ghost layers | 2 | |

**Why `U` is so small, and what it costs.** Two numerical-pollution terms scale
with `U` and had to be pushed below the discretisation error being measured:

1. *Tangential dissipation from the inviscid flux.* Rusanov's `O(½ρaΔy)`
   tangential dissipation is `~1.7×10²` here, i.e. two orders above the physical
   `µ`; the shipped Poiseuille gate documents the same problem and reports a
   26 % error with Rusanov. HLLC resolves the contact wave, and with the
   Thornber correction the residual tangential dissipation is
   `µ_num/µ ≈ ρUΔy/(2µ) = Re_cell/2`. At the finest Case-A grid that is
   `1×10⁻⁶` — three orders below the `7×10⁻⁶` discretisation error there.
   Each run records its own `re_cell`.
2. *Viscous heating.* `ΔT/T ~ U²/(c_p T) = 3×10⁻⁸`, so the constant-property
   incompressible reference holds to that, and the density excursion it drives
   is the same order. Each run records `dT_max_K`, `drho_rel_max` and
   `mach_max`.

The cost is that these gates live at `M ≈ 3×10⁻⁶` and `Re_H = 10⁻³`: deep in
the incompressible limit, which is where the reference is exact and nowhere near
where entry heating happens. That is weakness (1) in Sec. 5, and it is a real
limit on what these gates buy.

### 3.2 Case A geometry and sample times

`y ∈ [0, 1]`. `y`-lo is the impulsively started wall; `y`-hi is a zero-shear
slip wall standing in for the far field. Sample times `T₁ = 5×10⁻³`,
`T₂ = 10⁻²`, `T₃ = 2×10⁻²` s are factor-2 spaced, so all three are exact whole
multiples of one `dt`, and they are bracketed by two competing constraints:

* at `T₁` the similarity length `2√(νT₁) = 0.1414 m` must be resolved on the
  **coarsest** grid — it is 9 cells at `ny = 64`;
* at `T₃` the front must not have reached the far-field slip wall — the exact
  `erfc(L/(2√(νT₃))) = 5.6×10⁻⁷`, and the measured `u(y_top)/U` is *gated*
  (band `1×10⁻⁵`) rather than assumed, so a domain-truncation error can never
  hide inside the order fit.

Ladders: spatial `ny ∈ {64, 128, 256, 512}`; temporal `ny = 32` fixed with
`dt ∈ {4, 2, 1, 0.5}×10⁻⁵` s against a reference `dt = 1.25×10⁻⁶` s;
momentum thickness at `ny = 512`, 7 log-spaced times over `[T₃/8, T₃]`.

### 3.3 Where the bands came from — a model of the scheme, run before the solver

**Every band in `sweep.py::BANDS` was fixed before the solver was run once.**
They are not round numbers picked after seeing results. They come from a
standalone ~60-line Python model of the *same* discretisation — 1-D central
2nd-order diffusion, SSP-RK3, mirror ghost cells at a moving wall — which
predicts what the shipped scheme should do if it is correct:

| quantity | standalone model predicts | band fixed in advance | margin |
|---|---|---|---|
| spatial fitted order, each of 3 times | 2.0026, 2.0013, 2.0004 | `>= 1.8` | — |
| finest-grid (`ny=512`) L2 at `T₁` | 7.43×10⁻⁶ | `<= 3×10⁻⁵` | 4.0× |
| temporal fitted order (self-convergence) | 2.985 | `>= 2.5` | — |
| `θ(t)` fitted exponent | 0.49997 | `[0.48, 0.52]` | — |
| max `|θ/θ_exact − 1|` | 6.7×10⁻⁵ | `<= 1×10⁻²` | 150× |

The Case-B bands come from the discretisation's exactness rather than from the
model: for a **linear** profile the central difference and the mirror ghosts are
exact, so the only error left in `u` is the unconverged transient
(`exp(−t/τ_relax) = 1.1×10⁻⁷` at `t = 16 τ_relax`, `τ_relax = H²/(π²ν)`) plus the
`µ_num/µ ≈ 8×10⁻⁶` above. `B1`/`B2` are banded at `1×10⁻³` — roughly four
orders of margin on the expectation, and still three orders tighter than the
smallest error either negative control produces (33 % and 200 %). The
exact-profile read `B3` is banded at `1×10⁻¹⁰`, i.e. round-off, because for the
exact IC nothing else should be there at all.

---

## 4. What is actually measured, check by check

### 4.1 Case A — three gated measurements

* **A1, spatial order.** Relative `L2` of the cell-centre `u(y)` column against
  (A) at the clock the solver actually reached, at each of `T₁, T₂, T₃`, on the
  4-level `ny` ladder; least-squares slope of `log L2` vs `log Δy`. Gated:
  fitted order `>= 1.8` at each sample time, finest-grid `L2 <= 3×10⁻⁵`, and
  far-field leak `|u(y_top)|/U <= 1×10⁻⁵`.
  *Cell-average vs point value:* the solver's cell values are compared against
  the point value of (A) at the centroid. The difference between a cell average
  and a centroid value is itself `O(Δy²)`, so it adds to the error constant
  without changing the measured order; it is not subtracted out.
* **A2, temporal order.** `ny = 32` fixed, 4-level `dt` ladder, fitted slope of
  `L2(u_dt − u_ref)` vs `dt` with `u_ref` the `dt = 1.25×10⁻⁶` run on the same
  grid. Gated: `>= 2.5` (SSP-RK3 is formally 3rd order).
  **This is a self-convergence measurement, and it has to be** — see Sec. 5
  weakness (2). A non-gating 5th level at `dt = 8×10⁻⁵` (effective CFL ≈ 1.17)
  is run and reported to locate the stability limit, and is excluded from the
  fit by construction, not after the fact.
* **A3, `√(νt)` growth.** `θ(t)` by midpoint quadrature of the solver column at
  7 times, `ny = 512`. Gated: fitted exponent of `θ` vs `t` in `[0.48, 0.52]`
  (exact `1/2`), and `max |θ/θ_exact − 1| <= 1×10⁻²` against
  `θ = 0.46738996 √(νt)`. `δ₁` is reported.

### 4.2 Case B — the wall-flux read, and why it is not a post-hoc finite difference

The goal for Case B is wall shear "computed from the solver's own viscous flux
rather than from a post-hoc finite difference". **There is a wrinkle in this
solver that has to be stated rather than glossed over:** `cfd_solver`'s
`viscous_system` is *not* face-flux based. It adds `µ∇²u` in **non-conservative
Laplacian form with cell-centred `µ`**, by 2nd-order central differences reaching
into the ghost layers. There is no viscous face-flux object anywhere in the
code to read.

So "the solver's own viscous flux" is taken to mean the momentum flux the
shipped operator *actually applies*, re-formed from the same terms it forms.
`viscous_system` writes the x-momentum RHS at owned cell `j` as

```text
  µ(T_j) · [ (u_{j+1} − u_j)·inv_hp − (u_j − u_{j−1})·inv_hm ] · inv_hs2
    =  [ τ_{j+½} − τ_{j−½} ] · inv_hs2 ,
  τ_{j−½} = µ(T_j) · (u_j − u_{j−1}) / (y_j − y_{j−1}) .
```

`common.rs::column_face_shear` evaluates exactly that `τ_{j−½}`, reading `u` and
`T` out of `CfdState` — **including the BC-filled ghost cell** when `j` is the
wall-adjacent cell. It therefore uses the solver's `µ`, the solver's stencil
weights (from `cell_centroid`, so a non-uniform `y` grid would be handled the
way the solver handles it) and the solver's own no-slip ghost. It is not a
finite difference taken on the interior profile with an assumed wall value.

Two honest caveats on that claim:

* With `Viscosity::Constant` the cell-centred `µ` makes `τ_{j−½}` unambiguous.
  Under Sutherland `µ(T)` it would **not** be: `τ_{j−½}` seen from cell `j` and
  from cell `j−1` would differ, because the operator is not conservative. That
  is a real property of the shipped discretisation, recorded here as a finding
  (Sec. 8), not fixed in this goal.
* The read confirms the flux the operator forms; `B3` below is what confirms the
  operator *applies* it with the right sign.

The gated Case-B checks, at `ny ∈ {32, 64, 128}`:

* **B1** `max |u − u_exact|/U <= 1×10⁻³` after relaxing from rest for
  `16 τ_relax`, plus `u > 0` everywhere and `u` monotone increasing.
* **B2** `|τ/τ_exact − 1| <= 1×10⁻³` at **both** walls, both signs positive
  (`+µU/H`), and `max` over **every** `y` face `<= 5×10⁻³` — the constant-stress
  property of (B). Two negative controls must be *rejected* by the same band:
  the same measured `τ` against `1.5 µU/H` (a 33 % error) and against
  `−µU/H` (a 200 % error).
* **B3** the pure-discretisation read: initialise the **exact** profile (B),
  take **one substep**, and require (i) every face `τ` within `1×10⁻¹⁰`
  relative of `+µU/H`, and (ii) `max |rhs.ρu| / (µU/H²) <= 1×10⁻⁶` — the
  operator must annihilate the exact solution. B3 involves no time integration
  and no relaxation, so it reads the coefficient and the sign directly.
  `rhs.ρu` is captured in the `PostFlux` phase, i.e. after both `flux_system`
  (inviscid) and `viscous_system` have accumulated, so it is the *total*
  x-momentum RHS and the check binds the inviscid flux's tangential behaviour
  too.

### 4.3 Checks on the test's own machinery, before any solver number

Two things could make this benchmark lie without the solver being wrong, and
both are asserted at run time, in-process, before any case produces a number:

* **`erfc` itself.** The reference *is* `erfc`, so a wrong `erfc` would become
  the "analytic" answer. `common.rs::erfc_self_check` asserts the
  incomplete-gamma implementation against five independent values
  (`erfc(0)=1`, `erfc(½)=0.47950012218695348`, `erfc(1)=0.15729920705028513`,
  `erfc(2)=0.004677734981047266`, `erfc(3)=2.209049699858544×10⁻⁵`) to
  `<1×10⁻¹⁴` relative, plus two identities that depend on no remembered digits:
  `erfc(−x) + erfc(x) = 2`, and `∫₀^∞ erfc = 1/√π` by quadrature. The measured
  residuals are in every JSON under `reference_self_check`.
* **The moving-wall BC.** `MovingNoSlipWall` is example-local (this PR must not
  change `cfd_boundary`). `common.rs::assert_reduces_to_noslip` asserts that
  with a stationary wall it reproduces the shipped
  `cfd_boundary::NoSlipWall` ghost state to `<1×10⁻¹³` relative on all five
  components, for a state with all three velocity components non-zero — so it
  is a strict generalisation of the shipped BC and not a second, divergent
  no-slip implementation. Recorded in every JSON as
  `movingwall_vs_shipped_noslip_rel`.

### 4.4 Harness discipline

One process per ladder level, one JSON per process, pulled the moment that
level finishes; a hard per-case wall clock (`--max-seconds 900`) recorded as
`stop_reason` in the case's own JSON. A level inside its band but cut short is
`INCOMPLETE`, never `PASS`; no JSON at all is `NO_RESULT`. `sweep.py --plot`
refuses to fit a ladder unless every level reports `stop_reason = "complete"`.

---

## 5. Honest weaknesses

1. **An incompressible reference against a compressible solver, and at an
   absurdly low Mach number.** Both (A) and (B) are exact solutions of the
   *incompressible* equations. They are run here at `M ≈ 2.9×10⁻⁶` and
   `Re = 10⁻³` precisely so the mismatch is negligible — which means these
   gates say nothing about the regime the repo is being built for. They do not
   test `µ(T)`, viscous heating as a coupling, density-variation effects, or
   anything that only appears at finite Mach. A matching gate at a compressible
   Mach number needs a compressible exact solution, which means the
   compressible Couette energy integral, which needs the isothermal wall this
   repo lacks (Sec. 6).
2. **The temporal order is a self-convergence measurement, not a comparison to
   the closed form, and that is forced.** On a compressible explicit solver the
   acoustic CFL caps `dt` far below the diffusive time scale, so RK3's temporal
   error is ~7 orders below the spatial error: at `ny = 32`, `dt = 4×10⁻⁵`, the
   standalone model puts the temporal error at `2.3×10⁻¹⁰` against a spatial
   error of `6.8×10⁻⁴`. A `dt` ladder compared against (A) therefore measures a
   `dt`-independent constant and fits an order of ~0 — which is exactly what the
   reported `l2_vs_exact` column shows. The gated fit is against the finest-`dt`
   run on the same grid. Consequence: **A2 verifies the integrator's order, it
   does not validate it against anything external**, and it is reported as a
   verification-grade check inside an analytical-tier benchmark. The finest
   ladder level sits ~2–3 orders above the round-off floor, which is tight; the
   floor is reported next to the fit.
3. **One direction of the viscous operator only.** Both cases are 1-D in `y`
   with `v = w = 0`. The `x` and `z` second-derivative terms are present but
   identically zero, the cross-derivative structure of the full viscous stress
   tensor is never exercised, and — because `∇·u ≈ 0` to round-off — **the
   dilatational part of the viscous stress is never exercised either.** That is
   not only an untested path: the shipped `viscous_system` adds `µ∇²u` and
   **omits** the `∇(λ∇·u)` term altogether. For both of these flows that
   omission is exact, so these gates cannot see it. A compressible viscous case
   can, and will.
4. **Case B's discrete solution is exact, which makes B1 a weak profile test.**
   For a linear profile the central difference and the mirror ghosts are exact,
   so B1 is really a test that nothing *else* in the loop (the inviscid flux,
   the BC, the integrator) perturbs an exact steady state. It is a strong
   consistency check and a weak accuracy check; the accuracy content of this
   benchmark is in Case A's ladders and in B2/B3's absolute `τ`.
5. **No independent code and no experiment.** Both references are analytic. No
   second code was run, and nothing here is compared against measurement. The
   negative controls (wrong `µ`, flipped sign) establish that the metrics
   *resolve* the coefficient, not that the whole viscous model is physically
   right.
6. **The textbook citations are second-hand and carry no equation numbers.**
   Neither White nor Schlichting could be read on 2026-12-05 (Sec. 2.1). The
   goal asked for a quoted equation number from the primary source; that could
   not be delivered honestly and is recorded as missing rather than guessed. The
   two closed forms are instead derived in-place and the derivations are
   checkable, and the `erfc` evaluation is machine-pinned (Sec. 4.3). The one
   constant taken on trust is `∫₀^∞ erfc² = (2−√2)/√π` behind `θ`'s coefficient;
   the fitted `t`-exponent gate does not depend on it.
7. **A benchmark-local boundary condition.** `MovingNoSlipWall` is exercised by
   this benchmark and nothing else, and has no order-of-accuracy test of its
   own; Sec. 4.3's equivalence assertion is what stands in for one. Everything
   else on the path (`FluxPlugin::hllc`, `IntegratorPlugin::rk3`,
   `SolverPlugin{viscous:true}`, `BoundaryPlugin`) is the production path with
   no benchmark-local substitutions.
8. **Single-rank, uniform-mesh, `UniformMesh` only.** No MPI, no AMR, no p4est
   forest, no stretched wall-normal grid. The viscous stencil's non-uniform-`y`
   weights are *written* to handle stretching and are exercised with
   `hm = hp`, which is the degenerate case.
9. **Results are aarch64/macOS.** Every JSON records `host`, `arch`, `os` and
   `profile`. The verdicts sit orders of magnitude from their bands, so
   last-bit FP differences cannot move one; the `B3` round-off gate at
   `1×10⁻¹⁰` is the only check close enough to a floor to be worth re-checking
   on another target.

---

## 6. What is deliberately excluded, and the next rung

**No temperature gate. No wall-heat-flux gate. No recovery-temperature gate.**
Not an oversight, and not because they are hard: they are **not measurable in
this repo today**.

* `cfd_boundary` ships `NoSlipWall`, which is **adiabatic** — it copies the
  interior energy, i.e. imposes zero normal temperature gradient at the wall.
  There is no isothermal wall BC. The viscous-heating temperature profile of a
  Couette flow is set by the wall *temperatures*; with two adiabatic walls the
  problem has no steady temperature solution at all (the viscous dissipation has
  nowhere to go, and `T` rises without bound — here by a negligible
  `1.6×10⁻⁵ K` over the run, which is why it does not disturb the momentum
  gates, but is also why there is nothing to compare against).
* The Couette **recovery temperature** (Cantwell Ch. 8 §8.9.1, read here) is
  defined as the temperature an *insulated* wall reaches with the *other* wall
  held at `T∞`. That is one adiabatic wall and one isothermal wall. Without the
  isothermal wall the reference does not exist.
* The same applies to `κ∇²T` as a gated quantity: `viscous_system` computes it,
  and nothing in this repo compares it against a closed form.

**Stated next rung: `cfd-efvm-isothermal-wall-heatflux`.** Once an isothermal
wall BC exists, the natural follow-on benchmark is the compressible Couette
energy integral and its recovery temperature at `Pr = 0.72`, on this same
`ny` ladder, plus the Stokes-problem wall shear `τ_W(t) = µU/√(πνt)`
(from (A) and MIT 2.25 Eq. (5)) which is *also* omitted here — not for want of
a wall BC, but because at these parameters it is the same information as A1 and
A3 with a worse-conditioned near-wall measurement.

This benchmark also deliberately does **not** depend on, and does not touch,
the blocked Blasius work: there is no boundary-layer similarity solution, no
flat-plate leading edge, and no inflow profile anywhere in it. Both cases are
exact, closed-form, and 1-D.

**No band was widened and `cfd_solver` was not touched.** If a number below is
outside its band it is recorded as a FAIL with the number and the one-line
reproducer, per the goal.

---

## 7. Measured

<!-- TABLES:BEGIN -->
*(filled in by `sweep.py --plot` from `out/json/`)*
<!-- TABLES:END -->

---

## 8. Findings for elsewhere (not fixed here)

* `viscous_system` is a non-conservative Laplacian with cell-centred `µ`. Under
  `Viscosity::Sutherland` the implied face momentum flux is two-valued at every
  face (Sec. 4.2), so momentum is not discretely conserved across a face when
  `µ` varies — which is exactly the regime entry heating lives in. A
  conservative, face-averaged-`µ` viscous flux is a `cfd_solver` change and is
  out of scope for this goal.
* `viscous_system` omits the `∇(λ∇·u)` dilatational stress (Sec. 5 weakness 3).
* The shipped Poiseuille gate's citation "White 3rd ed. §3-2.3 (plane
  Poiseuille flow)" looks misnumbered (§3-2 is the Couette group in that
  edition). Not changed here; needs someone with the book.

## Files

| file | what |
|---|---|
| `stokes_first.rs` | Case A — `--mode space | time | thickness` |
| `couette.rs` | Case B — `--mode relax | exact` |
| `common.rs` | `erfc` + its self-check, `MovingNoSlipWall` + its equivalence assertion, `column_face_shear`, order fitting, JSON |
| `sweep.py` | `--plan / --build / --run / --plot`; the pass bands live in `BANDS` |
| `out/json/*.json` | one per case, committed; `verdict.json` is the aggregate |
| `plots/*.png` | regenerated by `--plot` from the committed JSON alone |
