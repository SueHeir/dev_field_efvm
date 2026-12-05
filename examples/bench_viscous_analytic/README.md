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
| **B5** | exact ny=64: probe's flux difference vs the solver's own viscous RHS | `0.000e+00` | `<= 1e-10` | **PASS** |
| **B6** | exact ny=64: |viscous RHS| / (mu U / H^2) on u = U y/H | `4.441e-13` | `<= 1e-10` | **PASS** |
| **B4** | exact ny=128: max |tau_face/tau_exact - 1| over all 129 y faces | `1.301e-14` | `<= 1e-12` | **PASS** |
| **B5** | exact ny=128: probe's flux difference vs the solver's own viscous RHS | `0.000e+00` | `<= 1e-10` | **PASS** |
| **B6** | exact ny=128: |viscous RHS| / (mu U / H^2) on u = U y/H | `1.776e-12` | `<= 1e-10` | **PASS** |
| **B4** | exact ny=256: max |tau_face/tau_exact - 1| over all 257 y faces | `2.689e-14` | `<= 1e-12` | **PASS** |
| **B5** | exact ny=256: probe's flux difference vs the solver's own viscous RHS | `0.000e+00` | `<= 1e-10` | **PASS** |
| **B6** | exact ny=256: |viscous RHS| / (mu U / H^2) on u = U y/H | `7.105e-12` | `<= 1e-10` | **PASS** |
| **B4** | exact ny=512: max |tau_face/tau_exact - 1| over all 513 y faces | `1.102e-13` | `<= 1e-12` | **PASS** |
| **B5** | exact ny=512: probe's flux difference vs the solver's own viscous RHS | `0.000e+00` | `<= 1e-10` | **PASS** |
| **B6** | exact ny=512: |viscous RHS| / (mu U / H^2) on u = U y/H | `5.684e-11` | `<= 1e-10` | **PASS** |
| **B1** | relax ny=32: max_j |u_j - U y_j/H| / U | `9.472e-12` | `<= 1e-09` | **PASS** |
| **B2** | relax ny=32: |tau_wall/tau_exact - 1|, worse of the two walls | `3.071e-11` | `<= 1e-09` | **PASS** |
| **B3** | relax ny=32: sign of tau at both walls (exact: +mu U/H) | `lo=+1.000000e-03 hi=+1.000000e-03` | `both > 0` | **PASS** |
| **B1** | relax ny=64: max_j |u_j - U y_j/H| / U | `9.646e-12` | `<= 1e-09` | **PASS** |
| **B2** | relax ny=64: |tau_wall/tau_exact - 1|, worse of the two walls | `3.171e-11` | `<= 1e-09` | **PASS** |
| **B3** | relax ny=64: sign of tau at both walls (exact: +mu U/H) | `lo=+1.000000e-03 hi=+1.000000e-03` | `both > 0` | **PASS** |
| **B1** | relax ny=128: max_j |u_j - U y_j/H| / U | `1.013e-11` | `<= 1e-09` | **PASS** |
| **B2** | relax ny=128: |tau_wall/tau_exact - 1|, worse of the two walls | `3.655e-11` | `<= 1e-09` | **PASS** |
| **B3** | relax ny=128: sign of tau at both walls (exact: +mu U/H) | `lo=+1.000000e-03 hi=+1.000000e-03` | `both > 0` | **PASS** |
| **B1** | relax ny=256: max_j |u_j - U y_j/H| / U | `6.907e-11` | `<= 1e-09` | **PASS** |
| **B2** | relax ny=256: |tau_wall/tau_exact - 1|, worse of the two walls | `3.244e-10` | `<= 1e-09` | **PASS** |
| **B3** | relax ny=256: sign of tau at both walls (exact: +mu U/H) | `lo=+1.000000e-03 hi=+1.000000e-03` | `both > 0` | **PASS** |
| **B8a** | negative control: measured tau against a 1.5x-wrong mu | `3.333e-01` | `>= 1e-07` | **PASS** |
| **B8b** | negative control: measured tau against a sign-flipped viscous flux | `2.000e+00` | `>= 1e-07` | **PASS** |

### Runs, as measured

| mode | ny | dy [m] | dt [s] | steps | max rel vel err | tau_lo rel err | tau_hi rel err | max all-face tau dev | host | arch | wall [s] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| exact | 64 | 1.562500e-02 | 9.4271e-06 | 1 | 0.000e+00 | +0.000e+00 | +8.674e-16 | 6.072e-15 | Elizabeths-Mac-Mini-2 | aarch64-macos | 0.0 |
| exact | 128 | 7.812500e-03 | 3.8157e-06 | 1 | 0.000e+00 | +0.000e+00 | +8.674e-16 | 1.301e-14 | Elizabeths-Mac-Mini-2 | aarch64-macos | 0.0 |
| exact | 256 | 3.906250e-03 | 1.3552e-06 | 1 | 0.000e+00 | +0.000e+00 | +8.674e-16 | 2.689e-14 | Elizabeths-Mac-Mini-2 | aarch64-macos | 0.0 |
| exact | 512 | 1.953125e-03 | 4.2645e-07 | 1 | 0.000e+00 | +0.000e+00 | -1.102e-13 | 1.102e-13 | Elizabeths-Mac-Mini-2 | aarch64-macos | 0.0 |
| relax | 32 | 3.125000e-02 | 2.0593e-05 | 123005 | 9.472e-12 | -2.955e-11 | +3.071e-11 | 3.071e-11 | Elizabeths-Mac-Mini-2 | aarch64-macos | 10.4 |
| relax | 64 | 1.562500e-02 | 9.4271e-06 | 268698 | 9.646e-12 | -2.974e-11 | +3.171e-11 | 3.171e-11 | Elizabeths-Mac-Mini-2 | aarch64-macos | 59.8 |
| relax | 128 | 7.812500e-03 | 3.8157e-06 | 663836 | 1.013e-11 | -3.156e-11 | +3.655e-11 | 3.655e-11 | Elizabeths-Mac-Mini-2 | aarch64-macos | 242.4 |
| relax | 256 | 3.906250e-03 | 1.3552e-06 | 1869125 | 6.907e-11 | -1.573e-10 | +3.244e-10 | 3.244e-10 | Elizabeths-Mac-Mini-2 | aarch64-macos | 1501.0 |

### Fitted spatial order over the relax ladder — reported, not gated

* max pointwise velocity error vs `dy`: **-0.867**
* worse-wall `tau` error vs `dy`: **-1.041**

Neither number is an order of accuracy, and the benchmark does not gate
either. `u = U y/H` is **in the discrete solution space** of this scheme:
every y face of a linear profile carries the same viscous flux
`mu dU/dy = mu U / H`, so the operator's flux difference vanishes
identically, and the mirror ghost of a no-slip wall reproduces the same
line through the ghost centroid exactly (gates B6 and B4 measure
precisely those two facts). So the remaining error is iteration residual
and round-off, and its slope against `dy` carries no information about
the operator's truncation order. Measuring that order needs a reference
with non-zero curvature: that is Stokes' first problem, the other half of
the goal this one was split out of, which landed separately as
`examples/bench_stokes_first/` and fits order 2.00 there. See Sec. 5,
weakness (3).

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

### 2.3 White and Schlichting: obtained at section, page and figure level — and the factor-of-two trap they contain

The goal for this work asks for the exact solution, *"its equation number and
its constants from White* Viscous Fluid Flow *or Schlichting directly"*. Two
earlier passes over this branch recorded that as **not obtained**. On
2026-12-05 it was **partly obtained**, first-hand, and the part that was
obtained changed something substantive — so this section now records what was
read, what was not, and the trap that reading them avoided.

**The retrieval route that worked**, after the ones that did not. The Internet
Archive's own `fulltext/inside.php` and `api.archivelab.org` endpoints return
*"Item not available"* for every edition of both books, because both are
lending-restricted; `books.googleapis.com` is over its daily query quota from
this host. What does work is **OpenLibrary's full-text endpoint**,
`https://openlibrary.org/search/inside.json?q=<phrase>`, which searches the
same scanned OCR *inside* lending-restricted items and returns matched
passages with surrounding context:

```bash
curl -s --get --data-urlencode 'q=In Fig. 3-1 two infinite plates are 2h apart' \
     https://openlibrary.org/search/inside.json
```

Every quotation below is a passage that endpoint returned on 2026-12-05 from
the item named, not a recollection and not a secondary source. OCR noise is
reproduced as it came back, marked `[sic]` where it matters.

#### What White gives — item `viscousfluidflow0000fran`, *Viscous Fluid Flow*, 2nd ed., 1991

| what | as returned |
|---|---|
| **p. 106**, section head | `106 viscous FLUID FLOW` / **`3-2 COUETTE FLOWS`** / *"These flows are named in honor of M. Couette (1890), who performed…"* |
| **§3-2.1** head and opening | **`3-2.1 Steady Flow between a Fixed and a Moving Plate`** / *"In Fig. 3-1 two infinite plates are **2h apart**, and the upper plate moves at speed U relative to the lower. The pressure p is assumed constant."* |
| **Fig. 3-1** caption | `FIGURE 3-1` / `y=—h,u=0,T=T,` *[sic]* / *"Couette flow between parallel plates."* |
| **Fig. 3-2** caption | *"Couette flow between a fixed and a moving plate: (a) the velocity profile; …"* |
| thermal boundary conditions | *"The upper plate is held at temperature 7, and the lower plate at T,"* *[sic — `T₁`, `T₀`]* |
| **§3-2.2** head and opening | **`Couette-Poiseuille Flow between Plates`** / *"Return now to our first Couette flow example, Fig. 3-1, and impose a constant pressure…"* |
| §3-5, back-reference | *"Unsteady Flow between Two Infinite Plates — Recall the linear Couette flow between a fixed and a moving plate…"* |

**The trap, and why it matters here.** White's two plates are **`2h` apart**,
with the fixed plate at **`y = −h`** (his Fig. 3-1 caption) and the moving one
at `y = +h`. His `h` is therefore the **half-gap**, not the gap. So White's
profile is *not* `u = U y/h`; in his own coordinates it is
`u = (U/2)(1 + y/h)`, and his wall shear is

```text
  σ_xy = μ du/dy = μ U / (2h)  =  μ U / (gap)
```

Had the string `τ = μU/h` been copied out of White and into this benchmark's
`H` — which this repo defines as the **full** wall-to-wall gap (Sec. 3.1) — the
expected wall stress would have been **wrong by a factor of 2**, and gates B2
and B4 would have failed at a relative `1.0`, or worse, been "fixed" by
doubling the band. The benchmark's own constant `σ_xy = μU/H` with `H` the full
gap is **confirmed** by White once his `h` is read correctly, and this is the
concrete reason the earlier passes were right to refuse to quote an equation
number they had not read: the symbol would have travelled without its
definition. **Schlichting & Gersten use the opposite convention** — *"the flow
between two parallel flat plates a distance `h` apart"* (below) — so the two
books disagree on what `h` means, which is exactly the hazard.

#### What Schlichting gives

*Boundary-Layer Theory*, 6th ed., 1968 — item `boundarylayerthe0000schl_h9u4`
(the identical passages come back from the 4th-ed. items
`boundarylayerthe0004schl` and `boundarylayerthe0000drhe`, 1960):

* **Chapter V, *"Exact solutions of the Navier-Stokes equations"*** (confirmed
  from that edition's own table of contents, which the endpoint also returns).
* *"…for the so-called **Couette flow between two parallel flat walls, one of
  which is at rest, the other moving** in its own plane with…"*
* *"…known as **simple Couette flow**, or simple shear flow. The general case of
  Couette flow is a superposition…"* — i.e. Schlichting's name for the `P = 0`
  member of the Couette–Poiseuille family is *simple Couette flow*, and the
  pressure-driven part superposes onto it, which is the same decomposition the
  Oxford notes give in §2.2.
* **Fig. 5.2** caption: *"Couette flow between two parallel flat walls P > 0,
  pressure decrease"*.
* a figure caption reading *"velocity distribution in a viscous fluid between
  two parallel flat walls (Couette flow)"*, continuing *"…throughout the
  fluid. Experiment…"* — the sentence about the stress being constant
  *throughout the fluid*, which is the property gate **B4** checks at every one
  of the `ny + 1` faces.

*Boundary-Layer Theory*, 8th rev. ed., Springer 2000 (Schlichting & Gersten) —
item `boundarylayerthe0000schl`:

* Chapter 5, *"Exact Solutions of the Navier-Stokes Equations"*.
* **p. 103**: *"we consider the flow between two parallel flat plates **a
  distance h apart** and with a pressure gradient `dp/dx`, where…"*, then
  *"with the dimensionless pressure gradient"* `… 2μU dx` *[sic]*, then **"The
  solution of **Eq. (5.3)**, with `P` as parameter…"*.
* So in the modern edition the governing Couette–Poiseuille solution is
  **Eq. (5.3), p. 103**, and `h` is the **full** gap — this benchmark's `H`.

#### What is still NOT obtained, and is therefore not claimed

**No equation number for the pure Couette profile itself, in either book.**
`(5.3)` in Schlichting & Gersten is the Couette–**Poiseuille** solution with
the pressure parameter `P`, of which simple Couette is the `P = 0` member; this
README does **not** assert that `u = Uy/h` carries the number `(5.3)`, nor
guess at `(5.1)` or `(5.2)`, because those lines were not returned. Likewise no
equation number is quoted from White's §3-2.1. The reason is mechanical and
worth recording for the next benchmark that tries this: the scans' OCR
reproduces running heads, section heads, figure captions and body prose
cleanly, but **garbles display equations** (`ea (-2) 2uU dx` for a displayed
`P = (−dp/dx)·h²/(2μU)`), and the right-flush equation numbers do not survive
as tokens adjacent to the equations they label, so a phrase search cannot
anchor one to the other. Section, page, figure and prose are citable this way;
a numbered display equation is not.

**What the benchmark actually rests on is unchanged.** The gated constants are
still the two in Sec. 2.1 — the slope `U/H` and the stress `μU/H`, with `H` the
full gap — taken from Brennen `(Bib7)`, read in full, and confirmed by the
Oxford B5.3 notes, read in full. White and Schlichting now **corroborate** them
at section/page/figure level, and White additionally corroborates the *stress*
constant once his half-gap `h` is converted. Nothing here is a load-bearing
citation that was not read first-hand.

The shipped Poiseuille test cites "White 3rd ed. §3-2.3"; this benchmark does
**not** propagate that pointer and does not change it. It is worth noting that
in the **2nd** edition read here, §3-2.3 is *"Flow between Rotating Concentric
Cylinders"*, not a channel flow at all — so that citation is either to a
different edition's numbering or is wrong, and checking it is left as a
FOLLOWUP (see [Sec. 8](#8-findings-not-fixed-here)).

**The sibling benchmark, for contrast.**
`examples/bench_stokes_first/README.md` §2.2 carries page-level-verified
citations for *Stokes' first problem* — White 2nd ed. §3-5, p. 137,
**Eq. (3-107)**; Schlichting 7th ed. Chap. V §V.a.4, p. 90, **Eq. (5.22)**.
Those are different sections with different numbering and this benchmark does
not infer one equation number from another.

This is recorded as weakness (6) in [Sec. 5](#5-weaknesses-stated), now
narrowed from "not obtained" to "obtained except for the display-equation
numbers". What makes the residual gap survivable is that `(Bib7)` does not need
a citation to be checkable: it is a two-line integration of `μ d²u/dy² = 0`
under two no-slip conditions, printed in full in Sec. 2.1 from a source that
*was* read, and `d²(Uy/H)/dy² = 0` by inspection.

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
| **B5** | `exact`, each level: `max_j |pred_j − rhs^visc_j| / (μU/H²)` | `≤ 1e-10` | `[τ⁺_j − τ⁻_j]/Δy_j`, assembled from the probe's calls into `viscous_face_flux`, must reproduce `viscous_system`'s own output up to round-off — the measurement that the probe called the operator the way `assemble_viscous` does (Sec. 4.1). |
| **B6** | `exact`, each level: `max_j |rhs^visc_j| / (μU/H²)` | `≤ 1e-10` | the flux difference must annihilate a linear profile exactly; cancellation of two face fluxes of size `μU/H` divided by `Δy` leaves `~ε·ny` relative, i.e. `≤1e-13` at `ny=512`. |
| **B7** | every run: `MovingNoSlipWall(0,0,0)` vs shipped `cfd_boundary::NoSlipWall`, worst conserved component | `≤ 1e-13` | the two are algebraically identical (Sec. 4.4); without this gate the benchmark would be validating a wall only this example has. |
| **B8a** | negative control: measured `τ` compared against a 1.5×-wrong `μ` | `≥ 100 ×` B2 | a band that cannot reject a 50 %-wrong viscosity is not measuring viscosity. Predicted value `1/3`. |
| **B8b** | negative control: measured `τ` compared against a sign-flipped viscous flux | `≥ 100 ×` B2 | predicted value `2`. |
| — | fitted spatial order over the `relax` ladder | **reported, not gated** | see Sec. 4.2 and weakness (3): the fitted slope here is *not* an order of accuracy, and gating a number that carries no information would be worse than not gating. |

---

## 4. Why this is a read of the solver's own viscous flux

This is the subtle part of the benchmark and the reason it exists, so it is
spelled out rather than asserted.

### 4.1 The number is produced by the solver's own two public entry points

`cfd_solver::assemble_viscous` is a **conservative face-flux difference**. For
the `y` axis it writes, for each owned cell `j`,

```text
  rhs_ρu[j] |_y = [ τ⁺_j − τ⁻_j ] / Δy_j ,
  τ^∓_j         = viscous_face_flux(1, lo, hi, h).stress[0]
                = μ_f · ( ∂u/∂y + ∂v/∂x )|_face ,
  μ_f           = ½(μ_lo + μ_hi) ,   ∂u/∂y = (u_hi − u_lo)/h ,
```

with `h` the centre-to-centre distance from `axis_centre_coords` and `Δy_j` the
cell thickness from `mesh.spacing(1, j)`. The `−⅔ μ ∇·u` term of the full
stress tensor lands on the face-*normal* component (`stress[1]` for a `y`
face), so it does not enter `τ_xy`; the `∂v/∂x` term comes from the two cells'
centred gradients and is identically zero here, because `v ≡ 0` and the flow is
`x`-invariant.

**This benchmark does not re-derive any of that.** `cfd_solver` makes
`viscous_cell_states` and `viscous_face_flux` public, and says so in
`viscous_cell_states`' own doc comment: *"a validation harness that wants the
viscous flux through a particular face calls this, then `viscous_face_flux`,
and gets exactly the numbers `assemble_viscous` used."* The `ColumnProbe` here
does exactly that:

* it runs in the `PostFlux` phase — after `Boundary` has filled the ghost
  layers and after both `flux_system` and `viscous_system` have accumulated
  into `CfdState::rhs`, but before `Update` touches `CfdState::u`. So the state
  it hands the solver's functions is the state the viscous operator just
  differenced, ghost cells included;
* it calls `viscous_cell_states(&mesh, &state.u, None, &gas, &visc)` — same
  arguments `assemble_viscous` builds, same empty mask (there is no IBM here,
  so `viscous_neighbour` is the identity) — and then
  `viscous_face_flux(1, &cells[c_lo], &cells[c_hi], h)` for every one of the
  `ny + 1` `y` faces of the column, recording `stress[0]`;
* `τ⁻_0` is therefore the momentum flux the shipped operator applies at the
  lower wall, formed across the wall face between the wall-adjacent cell and
  the ghost cell the boundary condition filled — **not** a post-hoc finite
  difference on the interior profile. `τ⁺_{ny−1}` is the same at the upper
  wall. Those are the numbers gates **B2** and **B4** report.

Calling the right function with the wrong arguments would still be a wrong
read, so the benchmark also **measures** that it assembled the operator the way
`assemble_viscous` does:

* `--mode exact` builds the case **twice**, once with `SolverConfig::viscous =
  true` and once with `false`, on bit-identical initial state (asserted at run
  time as `twin_state_delta`). The difference of the two captured x-momentum
  RHS fields **is** `viscous_system`'s contribution, with nothing
  re-implemented and no flag to trust.
* **Gate B5** requires `[τ⁺_j − τ⁻_j]/Δy_j`, assembled from the probe's own
  face fluxes, to equal that difference for every owned cell to `1e-10` of
  `μU/H²`.

If B5 passes, the wall number is the solver's own viscous flux as a measured
fact. If the probe had picked the wrong face spacing, the wrong axis, the wrong
stress component, or a state from the wrong phase, B5 would fail. The `relax`
ladder reads `τ` through the same calls, on its own steady state, at the same
discretisations the `exact` ladder certifies.

Because the heavy read costs one extra full-mesh gradient pass, it is switched
off during the `relax` ladder's millions of substeps and switched on for one
further **RK substep** run after the ladder's step count is reached. `steps` in
the Result table counts completed RK3 *steps*, so it is unchanged by that extra
stage; what moves is the reported field, by `probe_vs_final_state_delta` —
measured at `1e-15`–`1e-16` of `U` at every level, because the state it starts
from is already the steady state. That number is in every `relax` JSON, so the
cost of the read is reported rather than assumed negligible.

### 4.2 Couette's exact solution is in the discrete solution space — and what that means for "order"

`u = U y/H` is annihilated exactly by the flux difference above — every face
carries the same `μ_f ∂u/∂y = μU/H`, so `τ⁺_j − τ⁻_j = 0` — and (Sec. 4.3) the
no-slip mirror ghost reproduces the same straight line through the ghost
centroid exactly. The exact discrete steady state of this problem is
therefore the exact continuous solution, to round-off.

That makes Couette a very strong **consistency and wall-flux** gate: a wrong
coefficient, a wrong sign, a `μ` taken from the wrong place, a wall ghost that
does not interpolate to the wall velocity, or a wrong cell thickness in the
flux difference all move `τ` off `μU/H` immediately and by a large factor — which is what B2/B4 and the B8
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
  τ⁻_0 = μ_f (u_0 − u_g)/Δy = μ (2·U(Δy/2)/H)/Δy = μ U / H   exactly
```

(the face `μ_f = ½(μ_0 + μ_g) = μ` under `Viscosity::Constant`, and the ghost's
copied temperature makes the two equal under any `μ(T)` at an adiabatic wall).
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
   exactly zero (that is *why* gate B5 can close, and why a scalar `τ_xy` is
   the whole story here). So this benchmark pins the `y` leg and the `y`-wall
   boundary coupling only. The solver's face flux *does* carry the full
   symmetric stress tensor — `μ_f(∂u_i/∂x_n + ∂u_n/∂x_i)` with a `−⅔ μ ∇·u` on
   the normal component — but here `∂v/∂x ≡ 0` and `∇·u ≡ 0`, so a bug in the
   `x` or `z` leg, in the tangential (cross-derivative) columns of `∇u`, or in
   the dilatation term is invisible to this gate. The tangential columns are
   also the part `cfd_solver` documents as *not* bitwise rank-count invariant,
   and this benchmark never exercises them.
3. **The fitted spatial order is not an order of accuracy.** See Sec. 4.2. The
   goal asked for "a four-level wall-normal ladder giving a fitted spatial
   order"; the ladder is run at four levels and the slope is reported
   (`−0.867` for the velocity error, `−1.041` for the wall shear), but because
   `u = Uy/H` is in the discrete solution space the number carries no
   information about truncation order and is therefore not gated. A slope near
   `−1` is in fact what a round-off random walk gives here — error `∝ √(steps)`
   and `steps ∝ ny²`, so error `∝ ny ∝ Δy⁻¹` — and reading it as "first-order
   convergence" would be exactly the false claim this benchmark exists to make
   impossible. The operator's real order, measured against a reference with
   non-zero curvature, is 2.00, and it is measured in
   `examples/bench_stokes_first/`, the other half of the split goal.
4. **The `relax` error floor is an iteration residual and accumulated
   round-off, not a discretisation error.** B1 and B2 at `1e-9` are gating a
   start-up transient bounded by `8.84e-12` (`tau_mult = 25`) plus round-off
   accumulated over the step count. The measured split is visible in the
   ladder: `max_rel_vel_err` is `9.47e-12 / 9.65e-12 / 1.01e-11` at
   `ny = 32/64/128`, i.e. the transient bound to within 15 %, and then
   `6.91e-11` at `ny = 256` — 7.8× the bound, over 1 869 125 fixed-`dt` steps
   (5.6 million RK stages). So at the finest level the floor is **round-off
   accumulation**, not the transient, and that single level is what the fitted
   slope in Sec. 1 is tracking. Neither mechanism is a discretisation error,
   which is weakness (3); and neither is a statement that the scheme's velocity
   error is `1e-9`-small in general. What these gates would catch is a broken
   viscous coefficient or sign, by many orders — which is what they exist for.
5. **The read is the solver's function, called from outside; the *arguments*
   are the example's.** `τ` itself comes from `cfd_solver::viscous_face_flux`
   on states from `cfd_solver::viscous_cell_states`, so no stress formula is
   written in this benchmark. What the benchmark still chooses is *which* faces
   to ask about and with what spacing, and whether the state it passes is the
   one the operator saw. Gate B5 measures that choice against
   `viscous_system`'s own RHS at four `ny` — but **only in `exact` mode**. The
   `relax` ladder makes the same calls on its own steady state without an
   independent twin run, so for those four levels the identity is inherited,
   not re-measured. A first-class wall-shear diagnostic inside `cfd_solver`
   would remove even that gap; see the `PROMOTE:` candidate in Sec. 8.
6. **White and Schlichting are cited at section/page/figure level, but no
   display-equation number was obtained for the Couette profile itself.** Both
   books were read first-hand on 2026-12-05 through OpenLibrary's
   `search/inside.json` full-text endpoint, which reaches inside
   lending-restricted scans: White, *Viscous Fluid Flow*, 2nd ed. 1991, **p.
   106, §3-2 "Couette Flows"**, **§3-2.1 "Steady Flow between a Fixed and a
   Moving Plate"**, **Fig. 3-1**; Schlichting & Gersten, 8th ed. 2000, **Chap.
   5, p. 103, Eq. (5.3)** for the Couette–Poiseuille family; Schlichting, 6th
   ed. 1968, **Chap. V**, *"simple Couette flow"*, **Fig. 5.2**. What is still
   missing is a numbered display equation for `u = Uy/H` in either book: the
   scans' OCR garbles display equations and strips the right-flush equation
   numbers from the lines they label, so a phrase search cannot anchor one to
   the other. The load-bearing reference therefore remains Brennen `(Bib7)`,
   read in full and confirmed by the Oxford B5.3 notes, also read in full —
   with White and Schlichting as corroboration, not as the source. Reading
   White also caught a factor-of-two hazard: **his `h` is the half-gap**
   (plates `2h` apart, fixed wall at `y = −h`), so `τ = μU/h` copied out of
   White into this benchmark's full-gap `H` would have been wrong by 2×.
   Full account, with the exact passages, in Sec. 2.3.
7. **`Viscosity::Constant`, so the `μ(T)` path is never exercised.** The face
   `μ_f = ½(μ_lo + μ_hi)` is shared by the two cells that own the face, so the
   operator is conservative in `μ` whatever `μ(T)` does — but with
   `μ = Viscosity::Constant(1)` and `ΔT ~ 10⁻¹² K` this gate cannot tell
   `μ_f = ½(μ_lo + μ_hi)` from `μ_f = μ(T_lo)`, and says nothing about
   Sutherland's own evaluation. Constant `μ` is deliberate: it pins `ν` as a
   known number so the reference does not depend on a temperature field this
   benchmark does not gate.
8. **Results are aarch64 / macOS, and nothing here was run on
   Linux / x86_64.** Every JSON records `host`, `arch` and `os`. The committed
   evidence is split across the two Mac minis, and every gated number is
   bit-identical between them — `relax ny = 32` and `exact ny = 128/512`
   changed machine between the two runs of the ladder and did not move by one
   bit (Sec. 7) — so the *host* is not a weakness. The *target triple* still
   is: the verdicts sit orders of magnitude from their bands, so last-bit FP
   differences between macOS/aarch64 and Linux/x86_64 cannot move a verdict,
   but that is an argument and not a measurement. An x86_64-linux re-run is a
   FOLLOWUP, and until it exists the numbers in the Result block are Mac
   numbers and are labelled as such.
9. **The `y`-momentum RHS is not exactly zero and is not gated.** The
   `exact`-mode runs record `max_abs_rhs_rho_v_over_scale` =
   `9.31e-7 / 1.86e-6 / 3.73e-6 / 7.45e-6` at `ny = 64/128/256/512` — exactly
   proportional to `ny`, i.e. a fixed absolute flux imbalance divided by `Δy`:
   the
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
    it, but it also means the operator's non-uniform path — `h` from
    `axis_centre_coords` differing from `Δy` from `mesh.spacing` — is never
    exercised with `h ≠ Δy`.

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
cargo run --release --example bench_viscous_couette -- \
    --mode exact --ny 256 --out /tmp/couette.json --max-seconds 120
cargo run --release --example bench_viscous_couette -- \
    --mode relax --ny 128 --tau-mult 25 --out /tmp/couette.json --max-seconds 1020
```

Every case takes `--max-seconds` and writes its own JSON with a `stop_reason`,
so a cut-short case is recorded as such and is never reported as a PASS.
`out/json/*.json` are committed; `--plot` needs nothing else — except
matplotlib, which on `elizabeth-hpc` is in `~/.venvs/bench`
(`~/.venvs/bench/bin/python examples/bench_viscous_analytic/sweep.py --plot`);
the system `python3` has none, and `--gate` deliberately needs none at all.

**How the committed evidence was actually produced, 2026-12-05.** The committed
JSONs are the **fourth** full run of the ladder, all eight cases on **mini-2**
(`Elizabeths-Mac-Mini-2`, aarch64-apple-darwin, release, built there with
`rc=0`), made with this branch rebased onto `main` at **`10ed87a`** — today's
`main`, 23 commits ahead of the `7666d5a` the third run was measured on.

That re-run was **not** optional, for two reasons. First, `10ed87a` **deleted
`SolverConfig::muscl`**, a field that was initialised at 45 call sites and read
nowhere; `couette.rs` set it, so this branch **did not compile at all** against
today's `main` until the line was removed (the example adds
`FluxPlugin::hllc()` explicitly, which is what actually selects the 1st-order
sweep, so removing a field with no reader is exactly equivalent). Second, and
more to the point for a gate on the viscous flux, the same 23 commits
**rewrote the index loops inside `viscous_face_flux` and `viscous_cell_states`
as iterator chains** (`for i in 0..3` → `for (i, g_i) in g.iter_mut()
.enumerate()`), a clippy-driven refactor of the exact two functions this
benchmark reads its wall shear out of. Inheriting the old numbers across that
change would have been an untested assumption; re-measuring turns it into a
result, below.

**The re-run is also the measurement that the refactor was behaviour-
preserving.** All **eight** JSONs came back **bit-identical** to the third
run's committed copies, field by field over the flattened JSON — including
every one of the `ny + 1` per-face `τ` values at each of the four `exact`
levels — with the **only** differing field anywhere being `wall_seconds`.
Not `host` this time, because both runs were on mini-2; literally nothing but
the clock. Every case reported `stop_reason = complete`. So the clippy rewrite
of the viscous operator's loops changed no gated number by one bit, and that
is now recorded rather than assumed.

mini-1 was unusable again — `mac-run --status` reported
`mini-1 BAD cargo -V failed/hung: timeout`, the wedged-launcher condition the
`mac-fleet` skill documents — so the fan-across-both-Macs split was not
available and the ladder was run on the one healthy Mac, which is what the
goal asks for ("run the ladder on a Mac mini").

**The signal-propagation hazard this README already documented bit again, a
third time, and the fix is now known.** In the fourth run `relax ny = 32` and
`relax ny = 256` were both killed mid-flight (`rc=-15` at 562 s and `rc=130`
at 1733 s, each leaving `[mac-run] interrupted; stopping remote job` in its
driver log) at the moment an *unrelated* background poll in the agent's shell
hit its own time limit — the same signature recorded for the first and second
runs. Neither was passed off on the older JSON: `run_one` had already deleted
the stale file and wrote a `stop_reason = "killed_by_harness_timeout"` stub, so
`--gate` returned **WITHHELD (fail=0 withheld=6)** and exited non-zero.
Resubmitting the two cases through the **local fleet queue** (`qsub -q sim`)
recovered `ny = 32` (job 7478, `Success`), but `ny = 256` was then
`Killed by system or user` at 842 s with the same `interrupted` line — so the
queue is *not* a sufficient shield either. What finally worked for `ny = 256`
was `setsid nohup mac-run … &` launched detached, into its own session with no
controlling terminal, which ran 1501 s to `exit=0` and pulled its JSON. **Four
attempts at that one case, three of them killed by signals that had nothing to
do with the simulation.** The gate refusing to pass on a stub JSON through all
of it is the behaviour being recorded here.
mini-1 was unusable that afternoon — `mac-run --status` reported
`mini-1 BAD cargo -V failed/hung: timeout`, the wedged-launcher condition the
`mac-fleet` skill documents — so the fan-across-both-Macs split was not
available and the ladder was run on the one healthy Mac, which is what the
goal asks for ("run the ladder on a Mac mini").

The **third** run, for the record, was all eight cases on mini-2 with the
branch rebased onto `main` at `7666d5a`. The **second** run was made after the
rebase onto `main` at `d642334` (which adds `cfd_steady` and touches no `cfd_*` viscous code —
`git diff 3d62e40..d642334 -- crates/cfd_solver/src/lib.rs` is empty) and was
split across both Macs, four cases each: `relax ny = 32/128` and `exact ny =
128/512` on mini-2, `relax ny = 64/256` and `exact ny = 64/256` on **mini-1**
(`Elizabeths-Mac-Mini`).

**Every gated number has now reproduced bit-identically four times.** Across
two rebases and two host swaps, the eight JSONs differ from each other **only**
in `host`, `wall_seconds` and the two harness caps `max_seconds` — checked
field by field over the flattened JSON, including all `ny + 1` per-face `τ`
values at every level. In the third run the complete field-level diff against
the second run's committed JSONs is exactly seven `host` lines
(`Elizabeths-Mac-Mini` → `Elizabeths-Mac-Mini-2`) and eight `wall_seconds`
lines, and nothing else: `relax ny = 64/128/256` and `exact ny = 64/256/512`
changed machine and did not move by one bit, while wall clocks moved by up to
−19 % (`relax ny = 256`: 1568 s → 1277 s) under different fleet load. That is a
stronger statement about cross-host reproducibility than the two Macs being
nominally the same hardware, and it is why weakness (8) is about the *target
triple* and not about the individual mini.

The first run's own history is kept, because it is a harness lesson rather than
a result. In that session mini-2 was slot-saturated by other fleet jobs and
never freed one, so all eight cases ran on mini-1; three attempts at the two
finest `relax` levels acquired a slot and were then killed by `SIGINT` /
`SIGTERM` reaching `mac-run` from outside the benchmark (`mac-run: interrupted;
stopping remote job`, `rc=130`), and both only completed once the same
`mac-run` calls were issued from inside the local `fleet` queue (`qsub -q sim`)
rather than from the agent's own shell. **The same thing happened again in the
re-run, with the same signature**: `exact ny = 128` and `ny = 512` were queued
behind the long `relax` cases, and when an unrelated background poll in the
agent's shell hit its own time limit the signal reached their `mac-run`
processes too, killing both at 497 s and 466 s with `rc=-15`. Those two cases
were **not** reported as passes on the strength of the older JSON: `run_one`
deletes a stale JSON before each case and writes a
`stop_reason = "killed_by_harness_timeout"` stub when none comes back, so
`--gate` returned **WITHHELD (fail=0 withheld=14)** and exited non-zero until
both were genuinely re-run (foreground `mac-run --host mini-2 --no-sync`, each
`exit=0` with its JSON pulled). The gate refusing to pass on missing evidence
is the behaviour being recorded here.

**The third run found the actual cause, and it is not this benchmark's.**
`relax ny = 256` was killed with `rc=130` three times running — once inside
`sweep.py --run` at 1328 s, once from a `qsub -q sim` job at 348 s, and once
from a `setsid nohup` process in its own session — i.e. detaching it from the
agent's shell did **not** help, which rules out the second run's diagnosis.
What correlates exactly is that an agent's own polling shell died at the same
instant with exit 144. `mac-run` carries `trap on_signal INT TERM HUP` and
announces `interrupted; stopping remote job` before exiting 130, so some other
process on `elizabeth-hpc` is signalling processes **matched by name**: the
fleet tells every agent to "kill your remote runs before you finish", and a
sibling agent doing that with a pattern as broad as `pkill -f mac-run` takes
out every other agent's `mac-run` too — and any shell whose own command line
contains the string. The case completed on the first attempt that invoked a
copy of the script under a different filename (`remote_exec_c256`), finishing
in 1277 s with `exit=0`. That is a **fleet-harness defect, not a solver or
benchmark defect** — no gated number is affected, since a killed case can only
produce a `killed_by_harness_timeout` stub and a WITHHELD — and it is recorded
as a FOLLOWUP rather than worked around in `sweep.py`.

The rebased tree was also checked not to have broken anything else it shares a
workspace with: `cargo test --release --workspace` on mini-2 gives **137
passed, 0 failed, 3 ignored**. That figure is from the run made right after the
rebase onto `7666d5a` — i.e. on exactly this tree — and was **not** re-measured
during the third ladder run, because mini-2 had 4/4 slots held by other fleet
agents and the workspace test was dropped so the last outstanding ladder case
could have the slot. `cargo build --release --example bench_viscous_couette` on
mini-2 is green (`rc=0`), which is what `--build` does and what the third run
did re-measure,
and `validation/run.sh`'s new line — `sweep.py --gate` over the committed JSON,
no compute — exits 0 with `[gate] verdict: PASS (fail=0 withheld=0)`.

Wall clocks therefore say more about fleet contention than about the cases:
`relax ny = 256` took 1568 s of solver time inside a 1934 s `mac-run`, and
`ny = 128` 226 s. `cap_for()` in `sweep.py` is sized for that contention, with
the reason in its docstring; no gate reads it.

Files:

| file | what |
|---|---|
| `couette.rs` | the case: app construction, the `PostFlux` column probe, the viscous-twin difference, the stencil read, the JSON |
| `common.rs` | `MovingNoSlipWall` + its equivalence assertion, order fit, CLI/JSON helpers |
| `sweep.py` | the four stages, the pass bands, the gating, the figures, the Result block |
| `out/json/*.json` | one committed JSON per case — the evidence (the repo root `.gitignore` excludes `examples/*/out/`, so these are force-added, as `bench_carbuncle` does) |
| `plots/validation.png` | regenerated from the committed JSON by `--plot` |
| `bench.toml` | the registry fragment `tools/registry.py` reads to emit this benchmark's row of `examples/VALIDATION.md`; every number in that row is read out of `out/json/` at generate time beside the band it is gated against, which comes by AST out of `sweep.py`'s own `BAND_*` constants |

**On `examples/VALIDATION.md`.** That file became a *generated* file on `main`
(`cfd-efvm-validation-index-from-results`), so this benchmark adds its row the
only supported way: a `bench.toml` fragment in this directory, plus its
membership entry in `validation/manifest.toml`, which is what fixes row order.
`examples/VALIDATION.md` itself is **not** edited here.

That means the row appears the next time `python3 tools/registry.py index` is
run, and **that command does not currently succeed on `main`** — for two
reasons that are not this benchmark's and are not fixed here:

* `examples/bench_prandtl_meyer/` has no `bench.toml` at all (`FATAL: ... is a
  benchmark with no bench.toml registry fragment`), and
* `examples/bench_stokes_first/bench.toml` quotes the literal `70 of 71` from
  its own README, which that README no longer contains — it now says `71 of
  71`, because the FAIL was superseded after the fragment was written
  (`FATAL: ... the write-up this row quotes has moved on`).

Both reproduce on a clean `git archive origin/main`, with no part of this
branch present. This fragment was validated against the generator in a scratch
copy of `main` with those two pre-existing faults stubbed out: `registry.py
index` then exits 0 and emits this benchmark's row, reading `stencil_resid`,
`tau_exact`, `rhs_visc`, `noslip`, `vel_err`, `tau_relax` and the two negative
controls out of `out/json/`, counting the 8 cases with
`stop_reason = "complete"`, and checking the three `quote`s against this README.
Both faults are FOLLOWUPs.

---

## 8. Findings, not fixed here

These are recorded, not repaired; this PR changes no `cfd_*` crate.

* **No wall-flux *diagnostic* exists in `cfd_solver`, only the ingredients.**
  `viscous_cell_states` and `viscous_face_flux` are public and documented for
  exactly this use, which is what lets this benchmark read the solver's own
  number (Sec. 4.1) — but each consumer still has to pick the face, the
  spacing and the schedule phase itself, and then prove it picked right (gate
  B5). A first-class `wall_shear` probe system, owning the face enumeration and
  returning `τ_w` per boundary face, would make that proof unnecessary for
  every future wall gate and is the `PROMOTE:` candidate out of this work.
* **The `relax` ladder cannot run the B5 twin check.** Isolating the viscous
  RHS needs a second, bit-identical run with `viscous = false`, which for a
  cold-start relaxation is a second million-step integration *and* a different
  solution (it would never spin up a profile at all). So the identity is
  measured on the `exact` ladder and inherited by `relax`. A solver-side
  diagnostic that reported the viscous RHS separately from the inviscid one
  would close this; it is weakness (5).
* **No isothermal wall.** Section 6. The blocker for the entire wall-heat-flux
  ladder.
* **The shipped Poiseuille test's citation is probably misnumbered.** It cites
  "White, *Viscous Fluid Flow*, 3rd ed., §3-2.3 (plane Poiseuille flow)". In
  the **2nd** edition, which this benchmark did read (Sec. 2.3), **§3-2.3 is
  "Flow between Rotating Concentric Cylinders"** — not a channel flow at all —
  and plane Poiseuille sits inside §3-2.2 *"Couette-Poiseuille Flow between
  Plates"*. Either the 3rd edition renumbered, or the pointer is wrong. This
  benchmark does not propagate it and does not change it; confirming it needs
  the 3rd edition, which is not reachable from this host.
* **White's `h` is the half-gap and Schlichting's is the full gap.** Sec. 2.3.
  Any future wall-shear or channel gate in this repo that quotes `τ = μU/h`
  from a textbook must carry the gap convention with the symbol or it is wrong
  by 2×. Worth a line in `examples/VALIDATION.md` conventions, not added here.
* **A reusable literature-retrieval route was found.** OpenLibrary's
  `search/inside.json` endpoint reads full text *inside* lending-restricted
  Internet Archive scans, where `fulltext/inside.php`, `api.archivelab.org`
  and the Google Books API all fail from this host. Three fleet benchmarks have
  now recorded those three as dead ends; this one works and should be the first
  thing tried for a textbook citation. Command in Sec. 2.3.
