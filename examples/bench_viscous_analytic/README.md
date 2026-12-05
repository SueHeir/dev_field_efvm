# `bench_viscous_analytic` — steady planar Couette flow against the exact solution

**Analytical tier.** One momentum-only validation of this repo's Navier–Stokes
viscous term against an exact solution of the incompressible Navier–Stokes
equations: **steady planar Couette flow**, two no-slip walls a distance `H`
apart in relative motion, gated on

1. the **max pointwise velocity error** against the exact linear profile
   `u = U y/H`, over a four-level wall-normal ladder, and
2. the **sign and magnitude of the wall shear stress**, taken from the
   **solver's own viscous flux** — proved to be the solver's, not re-derived —
   against the exact constant `σ_xy = μU/H`.

This is the single gate that pins the sign and the coefficient of the
x-momentum viscous flux at a wall. Every entry-heating result this repo will
ever produce rests on that flux; nothing in the repo checked it against an
exact *constant-stress* reference before this benchmark. The shipped
plane-Poiseuille gate
(`crates/cfd_solver/tests/poiseuille_channel_validation.rs`) exercises the same
operator through a *profile* comparison with a body-force driver, which
constrains `μ` but never looks at the wall flux itself.

**Scope, fixed by the goal `cfd-efvm-couette-wall-shear-only`.** Couette alone.
Stokes' first problem is a separate goal. Every temperature and wall-heat-flux
gate is deliberately absent — see [Sec. 6](#6-what-is-deliberately-excluded-and-the-next-rung).
No change to `cfd_solver` is in this PR; a wrong order or a wrong wall shear is
recorded as a FAIL with the number, never absorbed by a widened band.

Run it:

```bash
python3 examples/bench_viscous_analytic/sweep.py --plan     # case list + pass bands
python3 examples/bench_viscous_analytic/sweep.py --build    # one release build per Mac
python3 examples/bench_viscous_analytic/sweep.py --run      # 8 cases, fanned across both Macs
python3 examples/bench_viscous_analytic/sweep.py --plot     # fit, gate, figures, tables
```

`--plot` touches no compute: it reads `out/json/*.json`, which are committed,
and regenerates every number and figure below. It exits non-zero iff a gated
check is not PASS.

---

## 1. Result

<!-- RESULT:BEGIN -->
**Overall: PASS** — 27 PASS, 0 FAIL, 0 WITHHELD, over 4/4 exact and 4/4 relax runs.

| gate | what | measured | band | verdict |
|---|---|---|---|---|
| **B7** | MovingNoSlipWall(0,0,0) vs shipped NoSlipWall, worst component | `0.000e+00` | `<= 1e-13` | **PASS** |
| **B4** | exact ny=64: max |tau_face/tau_exact - 1| over all 65 y faces | `6.072e-15` | `<= 1e-12` | **PASS** |
| **B5** | exact ny=64: face-flux form vs the solver's own viscous RHS | `0.000e+00` | `<= 1e-10` | **PASS** |
| **B6** | exact ny=64: |viscous RHS| / (mu U / H^2) on u = U y/H | `4.441e-13` | `<= 1e-10` | **PASS** |
| **B4** | exact ny=128: max |tau_face/tau_exact - 1| over all 129 y faces | `1.301e-14` | `<= 1e-12` | **PASS** |
| **B5** | exact ny=128: face-flux form vs the solver's own viscous RHS | `0.000e+00` | `<= 1e-10` | **PASS** |
| **B6** | exact ny=128: |viscous RHS| / (mu U / H^2) on u = U y/H | `1.776e-12` | `<= 1e-10` | **PASS** |
| **B4** | exact ny=256: max |tau_face/tau_exact - 1| over all 257 y faces | `2.689e-14` | `<= 1e-12` | **PASS** |
| **B5** | exact ny=256: face-flux form vs the solver's own viscous RHS | `0.000e+00` | `<= 1e-10` | **PASS** |
| **B6** | exact ny=256: |viscous RHS| / (mu U / H^2) on u = U y/H | `7.105e-12` | `<= 1e-10` | **PASS** |
| **B4** | exact ny=512: max |tau_face/tau_exact - 1| over all 513 y faces | `1.102e-13` | `<= 1e-12` | **PASS** |
| **B5** | exact ny=512: face-flux form vs the solver's own viscous RHS | `0.000e+00` | `<= 1e-10` | **PASS** |
| **B6** | exact ny=512: |viscous RHS| / (mu U / H^2) on u = U y/H | `5.684e-11` | `<= 1e-10` | **PASS** |
| **B1** | relax ny=32: max_j |u_j - U y_j/H| / U | `9.351e-12` | `<= 1e-09` | **PASS** |
| **B2** | relax ny=32: |tau_wall/tau_exact - 1|, worse of the two walls | `3.002e-11` | `<= 1e-09` | **PASS** |
| **B3** | relax ny=32: sign of tau at both walls (exact: +mu U/H) | `lo=+1.000000e-03 hi=+1.000000e-03` | `both > 0` | **PASS** |
| **B1** | relax ny=64: max_j |u_j - U y_j/H| / U | `9.216e-12` | `<= 1e-09` | **PASS** |
| **B2** | relax ny=64: |tau_wall/tau_exact - 1|, worse of the two walls | `2.996e-11` | `<= 1e-09` | **PASS** |
| **B3** | relax ny=64: sign of tau at both walls (exact: +mu U/H) | `lo=+1.000000e-03 hi=+1.000000e-03` | `both > 0` | **PASS** |
| **B1** | relax ny=128: max_j |u_j - U y_j/H| / U | `9.480e-12` | `<= 1e-09` | **PASS** |
| **B2** | relax ny=128: |tau_wall/tau_exact - 1|, worse of the two walls | `3.331e-11` | `<= 1e-09` | **PASS** |
| **B3** | relax ny=128: sign of tau at both walls (exact: +mu U/H) | `lo=+1.000000e-03 hi=+1.000000e-03` | `both > 0` | **PASS** |
| **B1** | relax ny=256: max_j |u_j - U y_j/H| / U | `1.066e-11` | `<= 1e-09` | **PASS** |
| **B2** | relax ny=256: |tau_wall/tau_exact - 1|, worse of the two walls | `3.585e-11` | `<= 1e-09` | **PASS** |
| **B3** | relax ny=256: sign of tau at both walls (exact: +mu U/H) | `lo=+1.000000e-03 hi=+1.000000e-03` | `both > 0` | **PASS** |
| **B8a** | negative control: measured tau against a 1.5x-wrong mu | `3.333e-01` | `>= 1e-07` | **PASS** |
| **B8b** | negative control: measured tau against a sign-flipped viscous flux | `2.000e+00` | `>= 1e-07` | **PASS** |

### Runs, as measured

| mode | ny | dy [m] | dt [s] | steps | max rel vel err | tau_lo rel err | tau_hi rel err | max all-face tau dev | host | arch | wall [s] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| exact | 64 | 1.562500e-02 | 9.4271e-06 | 1 | 0.000e+00 | +0.000e+00 | +8.674e-16 | 6.072e-15 | Elizabeths-Mac-Mini-2 | aarch64-macos | 0.0 |
| exact | 128 | 7.812500e-03 | 3.8157e-06 | 1 | 0.000e+00 | +0.000e+00 | +8.674e-16 | 1.301e-14 | Elizabeths-Mac-Mini | aarch64-macos | 0.0 |
| exact | 256 | 3.906250e-03 | 1.3552e-06 | 1 | 0.000e+00 | +0.000e+00 | +8.674e-16 | 2.689e-14 | Elizabeths-Mac-Mini-2 | aarch64-macos | 0.0 |
| exact | 512 | 1.953125e-03 | 4.2645e-07 | 1 | 0.000e+00 | +0.000e+00 | -1.102e-13 | 1.102e-13 | Elizabeths-Mac-Mini | aarch64-macos | 0.0 |
| relax | 32 | 3.125000e-02 | 2.0593e-05 | 123005 | 9.351e-12 | -2.919e-11 | +3.002e-11 | 3.002e-11 | Elizabeths-Mac-Mini-2 | aarch64-macos | 7.7 |
| relax | 64 | 1.562500e-02 | 9.4271e-06 | 268698 | 9.216e-12 | -2.887e-11 | +2.996e-11 | 2.996e-11 | Elizabeths-Mac-Mini | aarch64-macos | 32.9 |
| relax | 128 | 7.812500e-03 | 3.8157e-06 | 663836 | 9.480e-12 | -2.977e-11 | +3.331e-11 | 3.331e-11 | Elizabeths-Mac-Mini-2 | aarch64-macos | 172.2 |
| relax | 256 | 3.906250e-03 | 1.3552e-06 | 1869125 | 1.066e-11 | -3.585e-11 | +3.342e-11 | 3.585e-11 | Elizabeths-Mac-Mini | aarch64-macos | 1045.4 |

### Fitted spatial order over the relax ladder — reported, not gated

* max pointwise velocity error vs `dy`: **-0.061**
* worse-wall `tau` error vs `dy`: **-0.092**

Neither number is an order of accuracy, and the benchmark does not gate
either. `u = U y/H` is **in the discrete solution space** of this scheme:
the 3-point Laplacian annihilates a linear profile exactly, and the
mirror ghost of a no-slip wall reproduces the same line through the ghost
centroid exactly (gates B4 and B6 measure precisely that). So the
remaining error is iteration residual and round-off, and its slope
against `dy` carries no information about the operator's truncation
order. Measuring that order needs a reference with non-zero curvature —
the job of Stokes' first problem — the other half of the goal this one
was split out of. See Sec. 5, weakness (3).

Figures: examples/bench_viscous_analytic/plots/validation.png
<!-- RESULT:END -->

---

## 2. The reference, and exactly how far its provenance goes

### 2.1 The problem and its exact solution

For steady, fully developed, constant-property, incompressible flow between two
parallel plates a distance `h` apart, the lower at rest and the upper
translating in its own plane at `U`, with `∂/∂x = ∂/∂z = 0`, `v = w = 0` and
`dp/dx = 0`, the momentum equation reduces to `μ d²u_x/dy² = 0`; with no-slip
at both plates,

```text
  (u_x)_{y=h} = U  and  (u_x)_{y=0} = 0                                 (Bib5)
  ⇒ C₁ = U/h,  C₂ = 0                                                   (Bib6)
  ⇒ u_x = U y / h                                                       (Bib7)
```

and *"the shear stress at the walls is `τ = μU/h`. Indeed a simple application
of the momentum theorem to a rectangular control volume within the device will
show that the shear stress, `σ_xy`, anywhere within the fluid is equal to
`μU/h`."*

The equation numbers `(Bib5)`–`(Bib7)` and the quoted sentence are **verbatim
from the primary source as read here**: C. E. Brennen, *An Internet Book on
Fluid Dynamics*, section **"Couette and Planar Poiseuille Flow"** (Caltech,
`brennen.caltech.edu/fluidbook/basicfluiddynamics/Navierstokesexactsolutions/couetteflow.pdf`),
retrieved and read in full on 2026-12-05. The constants this benchmark uses are
exactly those two: the profile slope `U/h` and the stress `μU/h`, with no
fitted or remembered coefficient anywhere.

### 2.2 The sign convention, from a second source read in full

Sign matters more than magnitude for this gate — a viscous operator with the
right coefficient and the wrong sign is anti-diffusive and would still produce
a linear Couette profile. The convention is taken from the Oxford B5.3
*Viscous Flow* lecture notes (Jim Oliver, after Peter Howell; University of
Oxford Mathematical Institute, `maths.ox.ac.uk`), retrieved and read in full on
2026-12-05, **§1.10.2 "Example: Shear stress in a Couette flow"**:

```text
  σ₁₂(H) = μ du/dy (H) = μ U / h        for every layer y = H = const.
  σ₁₂(0) = μ U / h                      on the lower plate
  −σ₁₂(H) = −μ U / h                    on the upper plate (Newton's third law)
```

with that source's own note that *"σ₁₂(H) > 0 for U > 0, as the fluid above
`y = H` is moving faster than fluid below, i.e. viscosity causes fluid above
`y = H` to 'drag along' fluid below"*. Its §1.10.1 gives the same profile
`u(y) = Uy/h` as the `G = 0` special case of `u(y) = −G y(h−y)/2μ + Uy/h`.

So the gated quantity is `σ_xy = μ ∂u/∂y` **evaluated as the solver's own
viscous operator evaluates it**, and the exact value is `+μU/H` at both walls
and at every interior face, positive for `U > 0`. Gate **B3** checks the sign
separately from the magnitude so a sign error cannot hide inside a magnitude
band.

### 2.3 White and Schlichting: asked for by the goal, NOT obtained — stated plainly

The goal for this work asks for the exact solution, *"its equation number and
its constants from White* Viscous Fluid Flow *or Schlichting directly"*. **That
was not achieved, and no equation number from either book is quoted anywhere in
this benchmark.** What was tried, on 2026-12-05:

* no copy of either book on this machine, in `~/projects`, or in the fleet
  literature cache `~/.openclaw/workspace/coordinator/artifacts/cfd_literature/`
  (207 entries, 134 PDFs; a filesystem search for `*white*` / `*schlicht*`
  returns only Millikan & White 1963, an unrelated vibrational-relaxation paper);
* three web searches (White §3-2 Couette; Schlichting Ch. 5 shear stress; a
  retrievable copy of White 3rd ed.) returned only secondary pages, lecture
  notes and solution-manual spam; none could be used to attribute an equation
  number to a book nobody here has read.

A listing of the Schlichting/Gersten contents does show Chapter 5 is *Exact
Solutions of the Navier–Stokes Equations* with a §5.3.3 *Start-up of Couette
Flow*, but that is a table of contents, not the equation, so it is recorded
here and not cited as a reference. The shipped Poiseuille test cites "White 3rd
ed. §3-2.3"; this benchmark does **not** propagate that pointer and does not
change it (see [Sec. 8](#8-findings-not-fixed-here)).

This is recorded as weakness (6) in [Sec. 5](#5-weaknesses-stated). What makes
it survivable is that `(Bib7)` does not need a citation to be checkable: it is a
two-line integration of `μ d²u/dy² = 0` under two no-slip conditions, printed
in full in Sec. 2.1 from a source that *was* read, confirmed independently by a
second source that *was* read, and `d²(Uy/H)/dy² = 0` by inspection. The
reference is self-certifying; the missing item is a bibliographic preference,
not a missing fact.

---

## 3. The set-up, and where every pass band came from

### 3.1 Physical and numerical parameters

| quantity | value | why |
|---|---|---|
| `ρ₀` | 1.0 kg/m³ | |
| `T₀` | 300 K | ⇒ `p₀ = ρRT₀`, `a₀ = 347.224 m/s` |
| `μ` | 1.0 Pa·s, `Viscosity::Constant` | pins `ν = 1 m²/s` as a *known number*; Sutherland `μ(T)` would make the reference depend on the temperature field, which this benchmark deliberately does not gate |
| `U` | 1.0×10⁻³ m/s | `M = U/a₀ = 2.88×10⁻⁶`, `Re_H = ρUH/μ = 10⁻³` |
| `H` | 1.0 m, `y ∈ [0, H]` | |
| flux | **HLLC** (with this repo's Thornber low-Mach correction) | |
| integrator | SSP-RK3 | |
| CFL | 0.3, every run uses `fixed_dt` | reproducibility: `dt` is computed by replicating `cfl_system`'s own `λ` exactly (see `dt_cfl` in `couette.rs`) |
| `nx`, `nz` | 3, 1 | `∂/∂x = ∂/∂z = 0`; zero-gradient in `x`, slip walls in `z`, so the `x` and `z` legs of the viscous stencil contribute identically zero |
| ghost layers | 2 | |
| `y`-lo BC | `MovingNoSlipWall(0,0,0)` | stationary no-slip adiabatic wall |
| `y`-hi BC | `MovingNoSlipWall(U,0,0)` | no-slip adiabatic wall translating at `+U` in `x` |

**Why `U` is so small, and what it costs.** Two numerical-pollution terms scale
with `U` and had to be pushed below the error being measured:

1. *Tangential dissipation from the inviscid flux.* Rusanov's `O(½ρaΔy)`
   tangential dissipation is `½·1·347.2·Δy`, i.e. `5.4` at `ny = 32` down to
   `0.34` at `ny = 512` — from 5.4× the physical `μ = 1` down to 0.34× it, so
   with Rusanov the measured stress would be the stress of a *different*
   viscosity at every level, and the ladder would be meaningless. The shipped
   Poiseuille gate documents the same mechanism and reports a 26 % error with
   Rusanov. HLLC resolves the contact wave, so the residual tangential
   dissipation scales with the flow speed rather than the sound speed,
   `μ_num/μ ≈ ρUΔy/(2μ) = Re_cell/2`. Each run records its own `re_cell`; at
   `ny = 256` that is `2×10⁻⁶`, five orders below anything gated. **This
   benchmark therefore says nothing about Rusanov**, which is a real scope
   limit, not a tuning choice.
2. *Viscous heating.* `ΔT/T ~ U²/(c_p T) ≈ 3×10⁻¹²`, so the constant-property
   incompressible reference holds far below any gated quantity. Each run
   records `dT_max_K`, `drho_rel_max`, `mach_max` and `v_over_U_max`.

The cost is that these gates live at `M ≈ 3×10⁻⁶` and `Re_H = 10⁻³`: deep in
the incompressible limit, where the reference is exact and nowhere near where
entry heating happens. That is weakness (1) in Sec. 5 and it is a real limit on
what this gate buys.

### 3.2 The two ladders

| ladder | `ny` | what it is |
|---|---|---|
| `--mode exact` | 64, 128, 256, 512 | exact profile in, **exactly one substep**, nothing integrated in time. Pure discretisation read. |
| `--mode relax` | 32, 64, 128, 256 | cold start from rest, integrated to steady state at `t = 25·H²/(π²ν) = 2.533 s`. The full solver loop. |

The `relax` ladder stops at 256 and the `exact` ladder starts at 64 because
their costs differ by five orders. `relax` cost is `O(ny³)`: the viscous
stability limit gives `dt ~ Δy²/ν` while the physical relaxation time
`H²/(π²ν)` is fixed, so steps `∝ ny²` and cells `∝ ny`. `exact` is one substep
at any `ny`. Both are four-level ladders as the goal requires.

`tau_mult = 25` comes from the Couette start-up series
`u = Uy/H − Σ_n (2U/nπ)(−1)^{n+1} sin(nπy/H) e^{−n²π²νt/H²}`, whose slowest
mode decays at `π²ν/H²` with amplitude `2U/π`. At `t = 25 τ_relax` the
remaining transient is bounded by `(2/π)e^{−25} U = 8.84×10⁻¹² U`. That bound
is written into every `relax` JSON as `transient_residual_bound` and is what
sets the B1/B2 bands below.

### 3.3 Pass bands — fixed before the solver was run, and from what

Every band was derived from the discretisation and written into `sweep.py`
before any production case ran. Nothing below was moved afterwards.

| gate | quantity | band | where the band comes from |
|---|---|---|---|
| **B1** | `relax`, each of 4 levels: `max_j |u_j − U y_j/H| / U` | `≤ 1e-9` | `u = Uy/H` lies in the discrete solution space (Sec. 4.2), so the predicted error floor is the start-up transient alone, `8.84e-12`, plus round-off `~1e-15`. Band = 100× that floor. |
| **B2** | `relax`, each level: `|τ_wall/τ_exact − 1|` at **both** walls | `≤ 1e-9` | same floor: `τ_w` is linear in the wall-adjacent cell value, so a velocity error `δ·U` moves `τ` by `2δ·ny` relative — at `ny=256`, `2·8.84e-12·256 = 4.5e-9`… which is **above** the band, so B2 is the *tighter* of the two gates and can fail while B1 passes. Kept at `1e-9` deliberately rather than loosened per level. |
| **B3** | `relax`, each level: sign of `τ` at both walls | both `> 0` | Oxford §1.10.2: `σ₁₂ = +μU/h` on both plates for `U > 0`. Sign is gated separately from magnitude. |
| **B4** | `exact`, each of 4 levels: `max` over all `ny+1` `y` faces of `|τ_face/τ_exact − 1|` | `≤ 1e-12` | with the exact profile in, the mirror ghost reproduces the exact line through the ghost centroid *exactly* (Sec. 4.3), so every face flux is `μU/H` in exact arithmetic. Round-off only. |
| **B5** | `exact`, each level: `max_j |pred_j − rhs^visc_j| / (μU/H²)` | `≤ 1e-10` | the face-flux form must reproduce `viscous_system`'s own output bit-for-bit up to round-off (Sec. 4.1). |
| **B6** | `exact`, each level: `max_j |rhs^visc_j| / (μU/H²)` | `≤ 1e-10` | the discrete Laplacian must annihilate a linear profile exactly; cancellation of two terms of size `μU/(HΔy)` leaves `~ε·ny` relative, i.e. `≤1e-13` at `ny=512`. |
| **B7** | every run: `MovingNoSlipWall(0,0,0)` vs shipped `cfd_boundary::NoSlipWall`, worst conserved component | `≤ 1e-13` | the two are algebraically identical (Sec. 4.4); without this gate the benchmark would be validating a wall only this example has. |
| **B8a** | negative control: measured `τ` compared against a 1.5×-wrong `μ` | `≥ 100 ×` B2 | a band that cannot reject a 50 %-wrong viscosity is not measuring viscosity. Predicted value `1/3`. |
| **B8b** | negative control: measured `τ` compared against a sign-flipped viscous flux | `≥ 100 ×` B2 | predicted value `2`. |
| — | fitted spatial order over the `relax` ladder | **reported, not gated** | see Sec. 4.2 and weakness (3): the fitted slope here is *not* an order of accuracy, and gating a number that carries no information would be worse than not gating. |

---

## 4. Why this is a read of the solver's own viscous flux

This is the subtle part of the benchmark and the reason it exists, so it is
spelled out rather than asserted.

### 4.1 The viscous flux is not a face flux in this solver, and it is read anyway

`cfd_solver::viscous_system` does not assemble face fluxes. It writes, for each
owned cell `j`, a **non-conservative Laplacian with cell-centred `μ`**:

```text
  rhs_ρu[j] = μ(T_j) · [ (u_{j+1} − u_j)·inv_hp − (u_j − u_{j−1})·inv_hm ] · inv_hs2
            = [ τ⁺_j − τ⁻_j ] · inv_hs2 ,
  inv_hm = 1/(y_j − y_{j−1}),   inv_hp = 1/(y_{j+1} − y_j),
  inv_hs2 = 2/((y_j − y_{j−1}) + (y_{j+1} − y_j)) ,
  τ⁻_j = μ(T_j)·(u_j − u_{j−1})·inv_hm ,     τ⁺_j = μ(T_j)·(u_{j+1} − u_j)·inv_hp .
```

`τ⁻_0` is therefore the momentum flux the shipped operator actually applies at
the lower wall, with `u_{−1}` taken from the solver's own BC-filled ghost layer;
`τ⁺_{ny−1}` is the same at the upper wall. Those are the two numbers gate B2
and gate B4 report, and they are **not** a post-hoc finite difference on the
interior profile: they are differences taken across the wall face, between the
wall-adjacent cell and the ghost cell the boundary condition filled.

Writing that formula out in the example is still a re-implementation, so the
benchmark **proves** it is the solver's operator instead of claiming it:

* a `ColumnProbe` system runs in the `PostFlux` phase — after `Boundary` has
  filled the ghosts and after both `flux_system` and `viscous_system` have
  accumulated into `CfdState::rhs`, but before `Update` touches `CfdState::u`.
  It captures the whole wall-normal column *including both ghost layers* and
  the x-momentum RHS. So the column it records is exactly the field the viscous
  stencil differenced, and the RHS is exactly what the solver wrote.
* `--mode exact` builds the case **twice**, once with `SolverConfig::viscous =
  true` and once with `false`, on bit-identical initial state (asserted at run
  time: `twin_state_delta`). The difference of the two captured RHS fields
  **is** `viscous_system`'s contribution, with nothing re-implemented.
* **Gate B5** then requires `[τ⁺_j − τ⁻_j]·inv_hs2` to equal that difference,
  for every owned cell, to `1e-10` of `μU/H²`.

If B5 passes, the wall number is the solver's own viscous flux as a measured
fact. If the example's formula were wrong — or if the `x` or `z` legs of the
stencil were contributing something, or `μ` were being taken from the wrong
cell — B5 would fail. The `relax` ladder reads `τ` through the same formula at
the same four discretisations the `exact` ladder certifies.

### 4.2 Couette's exact solution is in the discrete solution space — and what that means for "order"

`u = U y/H` is annihilated exactly by the 3-point second difference above, and
(Sec. 4.3) the no-slip mirror ghost reproduces the same straight line through
the ghost centroid exactly. The exact discrete steady state of this problem is
therefore the exact continuous solution, to round-off.

That makes Couette a very strong **consistency and wall-flux** gate: a wrong
coefficient, a wrong sign, a mis-located `μ`, a wall ghost that does not
interpolate to the wall velocity, or a sign error in `inv_hs2` all move `τ` off
`μU/H` immediately and by a large factor — which is what B2/B4 and the B8
controls measure.

It also means the fitted slope of the error ladder is **not** a measurement of
the operator's truncation order. With no truncation error to measure, the
measured error at each level is the iteration residual (the start-up transient,
`ny`-independent by construction) plus round-off, and the slope of *that*
against `Δy` is noise. The ladder is still run at four levels and the slope is
still reported, because an error that *did* grow with `Δy` would be a real
finding; but the gate is the absolute band at every level, and the honest
statement of what the slope means is in the Result block and in weakness (3).
Measuring the viscous operator's spatial order needs a reference with non-zero
curvature, which is Stokes' first problem — explicitly the other half of the
split goal and out of scope here.

### 4.3 Why the mirror ghost is exact for this problem

`MovingNoSlipWall` sets `u_g = 2 u_wall − u_i`. At the lower wall
(`u_wall = 0`), the wall-adjacent cell centroid is at `y_0 = Δy/2` with exact
value `u_0 = U(Δy/2)/H`, so `u_g = −U(Δy/2)/H`, which is the exact linear
profile evaluated at the ghost centroid `y = −Δy/2`. Hence

```text
  τ⁻_0 = μ (u_0 − u_g)/Δy = μ (2·U(Δy/2)/H)/Δy = μ U / H   exactly.
```

At the upper wall, `u_g = 2U − u_{ny−1} = U(H + Δy/2)/H`, again the exact line
at the ghost centroid, giving `τ⁺_{ny−1} = μU/H` exactly. B4's `1e-12` band is
therefore a round-off band, not an accuracy band — and because `τ` is read from
both walls *and* every interior face, an error localised at one wall cannot
average away.

### 4.4 `MovingNoSlipWall` and the wall this repo ships

`cfd_boundary` has no moving wall, so the benchmark carries one. It is a strict
generalisation: with `u_wall = [0,0,0]` it is algebraically identical to the
shipped `NoSlipWall`, because reflecting all three velocity components leaves
the kinetic energy unchanged, so "copy `ρe`" and "copy `p`" coincide. Gate
**B7** asserts that at run time, on a state with all three velocity components
non-zero, and records the worst relative component difference in every JSON. It
is example-local on purpose — this PR does not change `cfd_boundary` — and it
is the obvious promotion candidate out of this work (Sec. 8).

---

## 5. Weaknesses, stated

1. **Incompressible-limit solution against a compressible solver.** The
   reference is an exact solution of the *incompressible* Navier–Stokes
   equations; the code is a compressible finite-volume solver. The gate is run
   at `M = 2.88×10⁻⁶` and `Re_H = 10⁻³` so the two agree to far below the
   bands (each run records `mach_max`, `dT_max_K`, `drho_rel_max`), but that is
   exactly the regime where entry heating does *not* happen. A pass here says
   nothing about the viscous operator at `M > 1`, where the gate that matters
   would be compressible Couette with its own temperature profile — which needs
   the isothermal wall this repo does not have (Sec. 6).
2. **Only one direction of the viscous operator is exercised.** `∂/∂x = ∂/∂z =
   0` by construction, and the `x` and `z` legs of the stencil contribute
   exactly zero (that is *why* gate B5 can close). So this benchmark pins the
   `y` leg and the `y`-wall boundary coupling only. A bug in the `x` or `z` leg,
   in the cross-derivative terms the solver does not have at all, or in the
   dilatation term `∇(∇·u)` that `μ∇²u` omits, is invisible here.
3. **The fitted spatial order is not an order of accuracy.** See Sec. 4.2. The
   goal asked for "a four-level wall-normal ladder giving a fitted spatial
   order"; the ladder is run and the slope is reported, but because
   `u = Uy/H` is in the discrete solution space the number carries no
   information about truncation order and is therefore not gated. Treating it
   as an order would be the kind of false claim this benchmark exists to make
   impossible.
4. **The `relax` error floor is an iteration residual, not a discretisation
   error.** B1 and B2 at `1e-9` are gating a transient bound of `8.84e-12`
   (`tau_mult = 25`) plus round-off. They would catch a broken viscous
   coefficient by many orders; they are not a statement that the scheme's
   velocity error is `1e-9`-small in general.
5. **The wall shear is read through a formula written in the example.** B5
   proves that formula equals `viscous_system`'s own output on the exact
   profile at each of four `ny`, which is as close to "the solver's number" as
   an external example can get without editing `cfd_solver`. It is not the same
   thing as the solver exposing a wall-flux diagnostic — see the `PROMOTE:`
   candidate in Sec. 8. The B5 identity is established in `exact` mode only;
   the `relax` ladder reads `τ` with the same certified formula at the same
   discretisations, but its own states are not independently twin-run.
6. **White and Schlichting were not obtained.** The goal asked for the equation
   number and constants from one of those two books; neither is on this machine
   or reachable from it, so no equation number from either is quoted. The
   reference actually used, with its own equation number `(Bib7)`, is Brennen's
   *Internet Book on Fluid Dynamics*, read in full, confirmed by the Oxford
   B5.3 notes, also read in full. Full account in Sec. 2.3.
7. **`Viscosity::Constant`, so the cell-centred-`μ` ambiguity is hidden.**
   Under `Viscosity::Constant` the solver's cell-centred `μ` makes `τ⁺_j =
   τ⁻_{j+1}` and the face reading is unambiguous. Under Sutherland `μ(T)` it
   would not be: the same face would carry two different fluxes depending on
   which cell formed it. That is a real property of the shipped
   discretisation, recorded as a finding (Sec. 8) and **not** fixed here.
8. **Results are aarch64 / macOS.** Every JSON records `host`, `arch` and `os`.
   The verdicts sit orders of magnitude from their bands, so last-bit
   FP differences between macOS/aarch64 and Linux/x86_64 cannot move one; but
   the numbers in the Result block are Mac numbers and are labelled as such.
9. **The `y`-momentum RHS is not exactly zero and is not gated.** The
   `exact`-mode runs record `max_abs_rhs_rho_v_over_scale` at `O(1e-7)`: the
   inviscid HLLC flux across the wall face does not perfectly cancel against
   the copied-`ρ`, copied-`p` mirror ghost. It is reported in every JSON,
   drives `drho_rel_max` to `O(1e-13)` at steady state, and is far below every
   gated quantity — but it is a real, unexplained artefact, named here rather
   than omitted.
10. **B6's round-off residual grows like `ny²` and the gate does not extend
    past `ny ≈ 1024` unchanged.** Measured `max|rhs^visc|/(μU/H²)` is
    `4.44e-13`, `1.78e-12`, `7.11e-12`, `5.68e-11` at `ny = 64/128/256/512`:
    the Laplacian cancels two terms of size `U/(HΔy)`, so the relative
    cancellation error grows with `ny`, with an extra factor from the
    `ρu/ρ` round trip. At `ny = 512` the measurement sits at 57 % of its
    `1e-10` band. That is a property of the *measurement*, not of the solver,
    and the band was **not** widened to accommodate it — but a future finer
    level would need the residual rescaled by `Δy` rather than by `μU/H²`.
11. **No MPI, no AMR, one block, uniform mesh.** The wall-normal direction is
    uniformly spaced in every case (`y_edges = None`). A graded mesh would
    still be exact for a linear profile, so nothing was gained by stretching
    it, but it also means the non-uniform `inv_hs2` path is not exercised.

12. **Only HLLC is exercised.** The gate is run with one inviscid flux. With
    Rusanov the tangential numerical viscosity would be 5.4× the physical `μ`
    at the coarsest level and 0.34× it at the finest (Sec. 3.1), so a Rusanov
    ladder would measure a different effective viscosity at every level — the
    right design decision for this gate, but it means the benchmark says
    nothing about the viscous path under any other flux function.

---

## 6. What is deliberately excluded, and the next rung

**No temperature gate and no wall-heat-flux gate anywhere in this benchmark.**
That is a scope decision in the goal, and it is forced by the code:
`cfd_boundary::NoSlipWall` (and the `MovingNoSlipWall` here) is **adiabatic** —
it copies `p` and the interior temperature, i.e. zero wall-normal temperature
gradient. This repo has no isothermal wall. Without one:

* the compressible-Couette temperature profile has no boundary condition to be
  compared under;
* the Couette **recovery temperature** `T_r = T_w + Pr·U²/(2c_p)` has no `T_w`
  to be measured against;
* the wall heat flux `q_w = −κ ∂T/∂y|_w` is identically zero by construction,
  so "gating" it would gate the boundary condition, not the physics.

**The stated next rung is `cfd-efvm-isothermal-wall-heatflux`**: add an
isothermal viscous wall, then gate the compressible-Couette temperature profile
and `q_w` against the closed form. Only after that does the viscous *energy*
path have an external reference at a wall, which is what entry heating needs.
Also out of scope here, by the goal: Stokes' first problem (its own goal), and
any fix to `cfd_solver`.

---

## 7. Reproducing it

```bash
# from the repo root
python3 examples/bench_viscous_analytic/sweep.py --plan
python3 examples/bench_viscous_analytic/sweep.py --build   # mac-run, one build per Mac
python3 examples/bench_viscous_analytic/sweep.py --run     # 8 cases across both Macs
python3 examples/bench_viscous_analytic/sweep.py --plot    # rewrites Sec. 1 and plots/
```

Or one case directly:

```bash
cargo run --release --bin bench_viscous_couette -- \
    --mode exact --ny 256 --out /tmp/couette.json --max-seconds 120
cargo run --release --bin bench_viscous_couette -- \
    --mode relax --ny 128 --tau-mult 25 --out /tmp/couette.json --max-seconds 1020
```

Every case takes `--max-seconds` and writes its own JSON with a `stop_reason`,
so a cut-short case is recorded as such and is never reported as a PASS.
`out/json/*.json` are committed; `--plot` needs nothing else.

Files:

| file | what |
|---|---|
| `couette.rs` | the case: app construction, the `PostFlux` column probe, the viscous-twin difference, the stencil read, the JSON |
| `common.rs` | `MovingNoSlipWall` + its equivalence assertion, order fit, CLI/JSON helpers |
| `sweep.py` | the four stages, the pass bands, the gating, the figures, the Result block |
| `out/json/*.json` | one committed JSON per case — the evidence (the repo root `.gitignore` excludes `examples/*/out/`, so these are force-added, as `bench_carbuncle` does) |
| `plots/validation.png` | regenerated from the committed JSON by `--plot` |

---

## 8. Findings, not fixed here

These are recorded, not repaired; this PR changes no `cfd_*` crate.

* **`viscous_system` places `μ` at the cell centre, not the face.** The
  x-momentum RHS of cell `j` uses `μ(T_j)` for *both* of its faces, so under
  Sutherland `μ(T)` the same interior face carries two different momentum
  fluxes depending on which cell forms it, and the operator is not
  conservative in `μ`. Invisible under `Viscosity::Constant`, which is what
  this benchmark and the shipped Poiseuille gate both use. Worth a goal.
* **No wall-flux diagnostic exists in `cfd_solver`.** The only way to read the
  wall momentum flux is to re-form the stencil outside and prove the identity,
  which is what gate B5 does. A first-class `wall_shear` probe would make that
  proof unnecessary for every future wall gate.
* **No isothermal wall.** Section 6. The blocker for the entire wall-heat-flux
  ladder.
* **The shipped Poiseuille test's citation looks misnumbered.** It cites
  "White, *Viscous Fluid Flow*, 3rd ed., §3-2.3 (plane Poiseuille flow)". This
  benchmark could not obtain White (Sec. 2.3) so it cannot confirm or correct
  that, does not propagate it, and does not change it.
