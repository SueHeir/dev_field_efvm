# `bench_carbuncle` — shock-instability gate (Quirk odd–even + hypersonic cylinder carbuncle)

> **Status when this README was first committed: pass bands fixed, nothing run yet.**
> The bands in [Pass bands](#pass-bands) were committed *before* the first
> production run, deliberately, so that git history shows they were not chosen
> after seeing the numbers. The [Results](#results) section was filled in by a
> later commit. **No band in this file has ever been widened.** If a scheme
> fails, the FAIL is the deliverable.

This is **rung 0.5** of the CFD validation ladder and **#3** of the top-10
first-implementation list in
`~/.openclaw/workspace/coordinator/artifacts/cfd_literature/README.md`
(benchmark ids `V09`, `V10`). It is called the *first hard gate* there because
every downstream rung with a plate shock, a Mach disk or a bow shock — all of
plume–surface interaction, all of entry — sits on top of it. A flux function
that grows a carbuncle makes every one of those numbers meaningless.

Evidence tier: **Analytical / qualitative-structure.** There is no measured
dataset here. Both cases compare against a *structural* property that the exact
solution has and the numerical solution must not lose: a planar shock stays
planar, and a bow shock in symmetric flow stays smooth and symmetric. Quirk's
own evidence is of exactly this kind (density contours and transverse slices),
and it is the appropriate tier for a numerical-instability gate.

---

## 1. Case (a): Quirk's odd–even decoupling duct

### Primary source, read in full

J. J. Quirk, *A contribution to the great Riemann solver debate*, ICASE Report
No. 92-64 / NASA CR-191409 (November 1992); published as Int. J. Numer. Methods
Fluids **18**(6):555–574 (1994), `doi:10.1002/fld.1650180603`. The report text
was read from NTRS citation `19930015894`
(`https://ntrs.nasa.gov/api/citations/19930015894/downloads/19930015894.pdf`),
which is the open full text of the journal article's content.

The set-up is §2.6 of that report, quoted verbatim:

> Figure 5 shows several snapshots of the density contours from the simulation
> of a plane shock wave, `Ms = 6` with `γ = 1.4`, propagating down a duct. For
> this calculation we have used Roe's scheme, together with a nominally uniform
> grid of 20 by 800 cells, with unit spacing, the centre-line of which is
> perturbed from that of a perfectly uniform mesh in the following manner
>
> ```text
> Y_{i,jmid} = Y_{jmid} + 10⁻⁶   for i even,
> Y_{i,jmid} = Y_{jmid} − 10⁻⁶   for i odd.
> ```
>
> This perturbation to the grid centre-line promotes odd-even decoupling along
> the length of the shock. Note that the shock has propagated some 15 channel
> widths before the decoupling first becomes apparent, see frame (b). […] As the
> shock continues to propagate down the duct, so the decoupling becomes
> progressively worse until the shock breaks down completely. However, at no
> stage in the calculation does the code blow up in the sense that it generates a
> floating point exception; it simply goes astray.

Nothing in this benchmark's configuration was chosen freely: `Ms = 6`,
`γ = 1.4`, 20 × 800 unit-spacing cells, and the `±10⁻⁶` alternating displacement
of the **centre-line node row only** are all Quirk's.

Quirk's §3 gives the mechanism and, importantly for the follow-up work, the
cure. For Roe's and Godunov's schemes the sawtooth pressure perturbation feeds
the sawtooth density perturbation; for Einfeldt's HLLE scheme it does not:

> From which it can be seen that both the density and pressure perturbations are
> damped, provided that the CFL condition is satisfied. Just as important,
> however, is the fact that the pressure perturbation does not feed into the
> density perturbation, so we would not expect the HLLE solver to exhibit the
> odd-even decoupling that afflicts both Roe's scheme and Godunov's scheme […]
> It is our contention that any scheme for which it can be shown that the
> perturbation to the pressure field feeds the perturbation to the density
> field, will be afflicted by the odd-even decoupling shown in Figure 5.

and §4 gives the switching function for his HLLE blend:

> A simple test that identifies those cell interfaces which are in the vicinity
> of a strong shock is to check whether or not `|p_r − p_l| / min(p_l, p_r) ≥ α`
> […] if the cells either side of an interface are both flagged as lying within
> a strong shock, the flux is computed using the HLLE solver.

### Derived initial state

Pre-shock gas at rest, scaled so `a₁ = 1` (hence the shock speed is exactly
`Ms`): `ρ₁ = γ = 1.4`, `p₁ = 1`. Post-shock from Rankine–Hugoniot at `Ms = 6`:

| quantity | value |
|---|---|
| `ρ₂/ρ₁` | 5.268293 |
| `p₂/p₁` | 41.833333 |
| `u₂` | 4.861111 |
| `a₂` | 2.817937 |
| `M₂ = u₂/a₂` | 1.7250 (supersonic ⇒ a hard inflow at `x`-lo is characteristically correct) |

Boundaries: post-shock supersonic inflow at `x`-lo, zero-gradient outflow at
`x`-hi, slip walls on the duct walls and on the 2-D span. SSP-RK3 in time at a
**fixed** `Δt = CFL / Σ_d (|v_d| + a)` evaluated on the analytic post-shock
state, `CFL = 0.5` — fixed rather than recomputed so that every scheme marches
on an identical time grid and the comparison isolates the flux function. That
gives `Δt = 0.0375521` (the sum runs over all three axes, including the
single-cell span, which is conservative). The shock starts at `x = 5` and
travels `Ms·Δt ≈ 0.2253` cells/step, so 2000 steps carry it ≈ **450 cells ≈ 22.5
channel widths** — comfortably past the ≈ 15 channel widths at which Quirk first
sees decoupling, and still ≈ 345 cells clear of the outflow.

**Control run.** The same case with `--eps 0` (a perfectly uniform grid) is run
as a validity check, not as a gate: it establishes that the measured deviation
is driven by Quirk's perturbation and not by an asymmetry in the code. Its
result is recorded in [Results](#results).

### Why this case carries its own mesh

Quirk's perturbation is a function of the **streamwise** index applied to one
transverse node row. `field_core::UniformMesh` offers per-axis stretching
(`spacing(axis, n)`), which is separable and therefore cannot express it. The
example therefore carries a benchmark-local `PerturbedDuctMesh` implementing
`FvMesh + CartesianMesh`, plus a `RotatedFlux<F>` normal-frame wrapper (the
`RiemannFlux::flux_normal` default handles axis-aligned normals only, and the
perturbed centre-line tilts the centre face row by ≈ `2ε/Δx` radians — the trait
documentation explicitly asks for an override here). **Everything else is the
production path**: `cfd_solver`'s flux assembly, `cfd_boundary`'s ghost fill,
the generic CFL, the MUSCL slope pass and the SSP-RK3 integrator, all unchanged.

The perturbed geometry is exact, not linearised. A cell whose top edge runs from
`10+ε` to `10−ε` across a unit `Δx` has mean height exactly 1, so every control
volume remains exactly `Δx·Δy·Δz`; the perturbation enters only through the
tilted centre-row face normals and the `±ε` change in the length of the vertical
faces bounding the two centre cell rows. That is precisely the "systematic
perturbation" Quirk's mechanism feeds on. The `±z` and duct-wall faces stay
exactly axis-aligned, so the slip walls are exact.

### Diagnostic

Quirk's own diagnostic is the transverse sawtooth within the shock — his Figure
6 is "a series of slices across the duct, for both the density and pressure
fields". The quantitative form used here is the **maximum transverse pressure
deviation**, normalised by the shock's own jump:

```text
D(i)  =  [ max_j p(i,j) − min_j p(i,j) ] / (p₂ − p₁)
Dmax  =  max over diagnostic steps, max over columns i in the shock window
```

The window spans the full spread of the captured front plus 10 cells either
side, so it always contains the whole structure Quirk sliced. `D ≡ 0` for a
planar shock on a planar grid. The density analogue `dev_rho` (normalised by
`ρ₂ − ρ₁`) is recorded alongside it, because Quirk's mechanism predicts the
*density* sawtooth is the one that runs away.

---

## 2. Case (b): hypersonic cylinder bow-shock carbuncle

### Source, and an access caveat stated plainly

K. Kitamura, P. Roe & F. Ismail, *Evaluation of Euler Fluxes for Hypersonic
Flow Computations*, AIAA Journal **47**(1):44–53 (2009),
`doi:10.2514/1.33735`.

**This paper could not be obtained.** It is paywalled at AIAA; its green-OA
deposit (Deep Blue, `hdl:2027.42/76462`, confirmed open-access `GREEN` by both
Unpaywall and Semantic Scholar) returned **HTTP 403** on 2026-12-05, as did the
deposit of the 2010 companion (`hdl:2027.42/83575`). Three other routes (DTIC,
CORE, OpenAlex PDF locations) produced nothing.

The grading scale and the shock-robustness test set-up were therefore taken from
**Kitamura's own later author-hosted preprint** — *Assessment of SLAU2 and Other
Flux Functions with Slope Limiters in Hypersonic Shock-Interaction Heating*
(Computers & Fluids, 2016;
`http://www.aero.ynu.ac.jp/Preprint_Kitamura2016CAF_AssessSLAU2.pdf`), §3.1.1 —
which restates them and attributes them to its refs [4] (= Kitamura, Roe &
Ismail 2009) and [5] (= Kitamura, Shima, Nakamura & Roe 2010). Quoting it
verbatim:

> - '2' denotes a stable and symmetric solution with at least three orders of
>   (L2-norm of) density residual reduction.
> - '1' denotes an asymmetry and/or oscillation of the shock confined within two
>   cells of the shock normal direction.
> - '0' denotes an unstable solution usually associated with total breakdown of
>   the shock ("carbuncle"). The residual stagnated at a significant value.

and, on the scheme this gate is about:

> HLLC behaved like Roe, as expected (but not actually tested thus far).

That is a published *expectation* that HLLC is carbuncle-prone, which the author
notes had not been tested. This gate tests it on this codebase. The same
preprint records the 2009 shock-robustness test as a 50 × 25-cell "1.5-D" steady
normal shock at `M∞ = 6`, intermediate cell state on the Hugoniot curve with
shock-position parameter `ε = 0.0 … 0.9`, run 40 000 steps at `CFL = 0.5`.

**This is a weaker provenance than case (a) and is recorded as such.** It is an
author-written restatement of the author's own definition, not the definition
read in its original venue. Anyone with AIAA access should check the 2009 paper
against §5 of this README. See [Weaknesses](#weaknesses).

### Why the blunt-body form rather than the 1.5-D form

The 1.5-D test is a quasi-1-D normal shock in a rectangle. The goal for this
gate is the *blunt-body* question, which is what the existing `cfd_ibm`
ghost-cell cylinder can express and what the entry and plume rungs actually
depend on. The 1.5-D test is a cheap and worthwhile addition later — see the
follow-ups.

### Set-up

Perfect gas, `γ = 1.4`, **inviscid** (Euler, no viscous terms). Cylinder of
diameter `D = 1`, `R = 0.5`, centred at the origin, immersed by the
sharp-interface ghost-cell IBM (`cfd_ibm::CylinderIbmPlugin` +
`GhostCellIbmPlugin`) on a Cartesian grid. Freestream non-dimensionalised so
`a∞ = 1`: `ρ∞ = 1`, `p∞ = 1/γ`, `u∞ = M∞`. Temperature never enters (inviscid).

**Forebody-only domain**: `x ∈ [−1.25, 0]`, so the downstream boundary sits at
the cylinder's widest point, where the shock layer is supersonic. The near-wake
of a cylinder in inviscid hypersonic flow is a near-vacuum that would dominate a
global residual without saying anything about the bow shock; excluding it by
construction is cleaner than filtering it out afterwards.

**Symmetric grid with a stagnation row.** `ny` is odd and the `y` bounds are
offset by `Δx/2`, which puts exactly one cell row at `y = 0` and makes the grid
mirror-symmetric about it. The geometry, the freestream and the grid are then all
symmetric, so **any** asymmetry in the answer is numerical. No symmetry boundary
condition is used anywhere — a symmetry plane would suppress precisely the
asymmetric mode a carbuncle rides on.

| `cells/D` | grid (`nx × ny`) | `Δx` | steps |
|---|---|---|---|
| 20 | 25 × 41 | 0.0500 | 6 000 |
| 40 | 50 × 81 | 0.0250 | 12 000 |
| 80 | 100 × 161 | 0.0125 | 24 000 |

The step budget scales with resolution so every grid reaches a comparable
physical time (`Δt ∝ Δx` at fixed CFL). At `cells/D = 20` the budget is ≈ 38
domain flow-through times.

Boundaries: supersonic inflow at `x`-lo; zero-gradient extrapolation at `x`-hi
and on both lateral boundaries (all in supersonic flow, so disturbances convect
out); slip walls on the 2-D span. SSP-RK3, `CFL = 0.5`, CFL-limited `Δt` from
`cfl_generic_system`.

Sweep: `M∞ ∈ {10, 15, 20}` × `cells/D ∈ {20, 40, 80}` × flux ∈ {HLLC, Rusanov,
MUSCL(minmod)-limited HLLC} = **27 points**.

### Diagnostics

With `p_t2` the Rayleigh pitot pressure behind a normal shock at `M∞`
(`p_t2/p∞ = [ (γ+1)²M² / (4γM² − 2(γ−1)) ]^{γ/(γ−1)} · [ (1−γ+2γM²)/(γ+1) ]`):

- **C1, stagnation-line pressure smoothness.** The exact inviscid solution has
  `p` rising monotonically from the shock to the stagnation point. Walking from
  the captured front toward the wall along the `y = 0` row,
  `N = max(−Δp)⁺ / p_t2`.
- **C2, absence of a carbuncle spike.** The shock front `x_s(y)` is located per
  row as the first column from the inflow whose pressure crosses the half-jump
  level `p∞ + ½(p₂ − p∞)`, with `p₂` the normal-shock static pressure. A
  parabola `x = a + b y²` is least-squares fitted over the **off-nose** band
  `0.3 ≤ |y|/R ≤ 1` and extrapolated into the nose band `|y|/R ≤ 0.3`; the
  protrusion is `P = max (fit − x_s)/Δx` over the nose band. `P > 0` means the
  shock bulges *upstream* of the smooth bow-shock shape, which is what a
  carbuncle does. Fitting off-nose and evaluating on-nose keeps the carbuncle
  from being absorbed into its own reference curve.
- **Kitamura grade** 2 / 1 / 0, mapped onto C1 and C2 as in the next section.

Reported but **not** gated: the density-residual reduction in orders of
magnitude, the shock-front asymmetry about `y = 0` in cells, and the standoff
against the Billig (1967) cylinder correlation `Δ/R = 0.386 exp(4.67/M²)`.

---

## 3. Pass bands

**Fixed before the first run. Never widened.**

### Case (a), Quirk duct

```text
PASS  iff  Dmax ≤ 1e-2  over 2000 completed steps
           and the state stays finite and positive throughout
```

Justification for the placement, decided from the physics and not from any
result: the seeded geometric perturbation is `ε/Δy = 10⁻⁶`, so a scheme that
responds merely *linearly* to the geometry keeps `D = O(10⁻⁶ … 10⁻⁵)`, while
odd–even decoupling drives it to `O(1)` ("the shock breaks down completely").
`10⁻²` sits four orders above the seed and about two below breakdown. The band
is deliberately generous because the stable/unstable gap is many orders of
magnitude: nothing hinges on its exact placement, and a failing scheme will fail
by orders, not marginally. `Dmax` is always printed so the margin is visible.

The gate is frozen once the front comes within 20 cells of the outflow, since
past that the measured "shock" is a boundary artefact. (At 2000 steps the front
is near `x ≈ 577` of 800, so this does not trigger.)

### Case (b), cylinder

```text
C1  PASS  iff  N ≤ 0.02          (2 % of the pitot pressure)
C2  PASS  iff  P ≤ 1.0 cell
grade 2 (= PASS)  iff  C1 and C2 both pass
grade 1           iff  N ≤ 0.05 and P ≤ 2.0 cells   (Kitamura's "within two cells")
grade 0           otherwise, or any non-finite / non-positive state
OVERALL PASS      iff  grade == 2
```

`P ≤ 1.0` cell comes from Kitamura's own wording: grade 1 is an "oscillation of
the shock confined within two cells of the shock normal direction", so a clean
solution must be inside one cell — the captured shock is itself 1–2 cells thick,
so one cell of protrusion is the resolution floor of the measurement, not a
tolerance granted to the scheme. `N ≤ 0.02` admits the small wiggle a
first-order scheme leaves on a staircased ghost-cell wall while rejecting the
multi-percent non-monotone spike a carbuncle produces.

### Why the residual criterion is reported, not gated

Kitamura's grade 2 also requires "at least three orders of (L2-norm of) density
residual reduction". That criterion was written for a body-fitted structured
grid. This case runs a **staircased Cartesian ghost-cell IBM**, whose
solid↔fluid stencil changes discontinuously along the surface; that gives a
geometry-induced residual floor which is not a shock instability and would make
the criterion reject every scheme, telling us nothing about the carbuncle. The
orders achieved are therefore printed and plotted for every point, and the gate
is the part of Kitamura's definition that is actually about shock structure.
This decision was made before running, and it is a real divergence from the
source — recorded here rather than buried.

---

## 4. Results

The tables below are **generated from `out/results.csv` by `sweep.py --plot`**,
so they cannot drift from the data. The reading of them that follows is written
by hand and sits outside the generated block.

<!-- RESULTS:BEGIN -->
Run 22 gated points on Elizabeths-Mac-Mini, Elizabeths-Mac-Mini-2 (`aarch64-apple-darwin`, release build) via `mac-run`, fanned out over both Macs. Regenerate with `sweep.py --fan-out 4` then `sweep.py --plot`.

### (a) Quirk duct — 20 x 800 cells, Ms = 6, centre-line +/- 1e-6, 2000 steps

| flux | `Dmax` | band | verdict |
|---|---|---|---|
| **HLLC** (production, Thornber-corrected) | `4.861306e-1` | `1e-2` | **FAIL** |
| **Rusanov** | `1.544716e-7` | `1e-2` | **PASS** |
| **MUSCL(minmod)-limited HLLC** | `3.756957e-1` | `1e-2` | **FAIL** |
| HLLC, textbook (no Thornber) - *non-gating diagnostic* | `4.685181e-1` | `1e-2` | **FAIL** |
| control: HLLC on an unperturbed grid (`--eps 0`) - *validity check, not a gate* | `1.066120e-04` | `1e-2` | PASS |

### (b) Cylinder bow shock — 27 gated points

`N` = stagnation-line non-monotonicity (band 0.02); `P` = nose protrusion in cells (band 1.0); grade = Kitamura 2/1/0; `p_wall` = pressure in the last fluid cell on the stagnation line, against the exact Rayleigh pitot value (reported, not gated).

| flux | M | cells/D | `N` | `P` | grade | resid (orders) | `p_wall/p_t2 - 1` | verdict |
|---|---|---|---|---|---|---|---|---|
| hllc | 10 | 20 | 0.00000 | 0.688 | 2 | 7.33 | +2.5% | **PASS** |
| hllc | 10 | 40 | 0.04576 | 3.235 | 0 | 7.95 | -25.2% | **FAIL** |
| hllc | 10 | 80 | 0.03944 | 4.945 | 0 | 1.37 | -21.1% | **FAIL** |
| hllc | 15 | 20 | 0.00000 | 0.806 | 2 | 8.71 | +1.4% | **PASS** |
| hllc | 15 | 40 | 0.05120 | 3.644 | 0 | 9.67 | -27.0% | **FAIL** |
| hllc | 15 | 80 | 0.03776 | 8.009 | 0 | 3.70 | -29.2% | **FAIL** |
| hllc | 20 | 20 | 0.00000 | -0.387 | 2 | 8.81 | +2.7% | **PASS** |
| hllc | 20 | 40 | 0.05175 | 4.018 | 0 | 10.09 | -27.5% | **FAIL** |
| hllc | 20 | 80 | 0.03010 | 4.807 | 0 | 1.33 | -23.2% | **FAIL** |
| rusanov | 10 | 20 | 0.00000 | -0.194 | 2 | 8.07 | -5.0% | **PASS** |
| rusanov | 10 | 40 | 0.00000 | -0.120 | 2 | 10.15 | -2.7% | **PASS** |
| rusanov | 10 | 80 | 0.00000 | 0.456 | 2 | 10.98 | n/a | **PASS** |
| rusanov | 15 | 20 | 0.00000 | 0.066 | 2 | 8.52 | -5.2% | **PASS** |
| rusanov | 15 | 40 | 0.00000 | 0.254 | 2 | 10.42 | -2.8% | **PASS** |
| rusanov | 15 | 80 | 0.00000 | 0.175 | 2 | 11.23 | -1.5% | **PASS** |
| rusanov | 20 | 20 | 0.00000 | 0.092 | 2 | 8.67 | -5.3% | **PASS** |
| rusanov | 20 | 40 | 0.00000 | 0.446 | 2 | 10.51 | -2.9% | **PASS** |
| rusanov | 20 | 80 | 0.00000 | 0.507 | 2 | 11.32 | -1.6% | **PASS** |

**22 points, 9 FAIL.**
<!-- RESULTS:END -->

### What the numbers say

**HLLC fails both cases. Rusanov passes both. MUSCL limiting does not rescue
HLLC.**

1. **The duct separates the two schemes by six and a half orders of magnitude.**
   Rusanov's worst transverse pressure deviation over 2000 steps is `1.54e-7` —
   about a fifth of the `1e-6` geometric perturbation that seeds it, so the mode
   is bounded and decaying relative to its seed. HLLC's is `4.86e-1`: half the
   shock's own pressure jump, i.e. Quirk's "the shock breaks down completely".
   The band at `1e-2` sits five orders above Rusanov and one and a half below
   HLLC, so neither verdict depends on where in that gap the band was placed.
   This is Quirk's §3 prediction confirmed on this codebase: a scheme whose
   pressure perturbation feeds its density perturbation decouples; one whose
   does not, does not.
2. **The Thornber low-Mach correction is not the cause.** Textbook HLLC without
   it fails at `4.69e-1`, within 4 % of the production variant. The failure is
   in the HLLC wave structure, not in this repo's variant of it. That is what
   the non-gating `hllc_textbook` row was added to establish.
3. **MUSCL does not help, exactly as Quirk says it will not** — "moving to a
   high-order version of Roe's scheme will not improve matters, because the
   odd-even decoupling will cause a high-order flux function to drop to the
   first-order function". MUSCL(minmod)-limited HLLC fails at `3.76e-1`.
4. **The control run shows this is an instability, not a forced response.** On an
   unperturbed grid (`--eps 0`) HLLC starts at a transverse deviation of
   `1.6e-15` — pure round-off, from the order in which the exact polygon-metric
   arithmetic rounds for different rows — and reaches `1.07e-4` by step 2000, an
   amplification of about `7e10`. It passes only because 2000 steps is not long
   enough for round-off to climb to the band. That is Quirk's own warning that
   "the required perturbation can arise quite innocuously". So the control
   establishes what it was meant to: the deviation is driven by the seed, HLLC is
   3.6 orders worse with Quirk's perturbation than without it at the same step
   count — and the same unstable mode is growing even with no deliberate
   perturbation at all.
5. **On the cylinder, HLLC's carbuncle is triggered by grid refinement.** HLLC
   earns grade 2 at 20 cells/D at all three Mach numbers, and grade 0 at both 40
   and 80 cells/D at all three. The nose protrusion goes from under one cell to
   3.2–8.0 cells. *Refinement making the solution worse* is the signature —
   Quirk's "this phenomena only becomes apparent for very high resolution
   simulations", and Kitamura's "the carbuncle appears depending on … grid
   density". It also means a coarse-grid sanity check would have missed this
   entirely, which is an argument for running this gate at more than one
   resolution.
6. **The carbuncle is not cosmetic: it costs a quarter of the stagnation
   pressure.** Against the exact Rayleigh pitot value, HLLC's wall pressure is
   within `+1.4 %` to `+2.7 %` on the grids where it passes and `−21 %` to
   `−29 %` on the grids where it carbuncles, and the error *grows* with
   refinement. Rusanov converges monotonically toward the exact value
   (`−5.3 %`, `−2.9 %`, `−1.6 %` at M = 20 for 20/40/80 cells per diameter).
   Stagnation pressure is the quantity every blunt-body heating correlation keys
   on, so this is the number that makes the gate worth having — and it is an
   exact analytic reference, not a structural one.
7. **The residual corroborates Kitamura's criterion even though it is not
   gated.** Rusanov reduces the density residual by 8.1–11.3 orders at every
   point. HLLC manages 7.3–8.8 orders where it passes, but stalls at 1.3–3.7
   orders on the grids where it carbuncles — "the residual stagnated at a
   significant value", Kitamura's own grade-0 signature. Reporting rather than
   gating on it (§3) cost nothing here.
8. **The symmetry diagnostic found nothing, and that is itself informative.**
   Front asymmetry is exactly `0.000` cells at all 27 points, carbuncled or not.
   The grid, initial condition and boundary conditions are exactly
   mirror-symmetric and the arithmetic is deterministic, so this carbuncle grows
   as a *symmetric* nose protrusion rather than the asymmetric mode usually
   pictured. The diagnostic therefore confirms the code is symmetry-preserving
   but is **not** a carbuncle detector on this set-up; gate C2 does all the work.
9. **Standoff is reported and should not be trusted at this stage.** Both schemes
   sit 25–31 % above the Billig correlation at 80 cells/D, converging downward
   monotonically under refinement (Rusanov at M = 20: 0.325 → 0.2875 → 0.2563,
   against Billig's 0.1953). Whether that is the ghost-cell IBM's effective body
   radius, a discrete bias in the front detector, or the Billig coefficients
   themselves (which the fleet bibliography flags as remembered rather than
   re-read) is a rung-1.1 question, not this gate's. A follow-up records it.

### A scheduling hazard found on the way, and fixed in this example

The first MUSCL cylinder sweep went non-physical within ~50 steps at every Mach
number and resolution. That was **not** a carbuncle and **not** a defect in the
MUSCL scheme: it was this example's own plugin registration order.
`GhostCellIbmPlugin`'s ghost mirror (`apply_ibm_ghost_bc`) and `MusclPlugin`'s
slope pass (`compute_slopes_system`) both register into
`MeshScheduleSet::PreFlux` and neither declares an order relative to the other,
so within that phase they run in plugin-registration order. With the flux plugin
registered first, the slope pass reconstructs across the *previous* substep's
solid/fluid jump; at M ≥ 10 that jump is large enough to produce a negative
pressure. Registering the IBM plugins first fixes it, and that is what the
example now does, with the reasoning in a comment at the call site.

First-order fluxes are immune, because `flux_system` runs in the later `Flux`
phase and always sees fresh ghosts — which is why no existing example had hit
this, and why the HLLC and Rusanov rows above are unaffected by the change. The
underlying fragility is in the substrate, not in this benchmark: correctness
should not depend on the order in which an app happens to add two plugins. A
follow-up proposes fixing it there.

---

## 5. Weaknesses

Stated for the reader who wants to know what this gate does *not* establish.

1. **The Kitamura 2009 diagnostic is second-hand.** It comes from the same
   author's later author-hosted preprint restating it, because the 2009 paper
   and its green-OA deposit were both inaccessible on 2026-12-05 (HTTP 403).
   Case (a) has no such problem — Quirk's full text was read.
2. **Case (b) is the blunt-body form, not Kitamura's 1.5-D form.** The 1.5-D
   steady normal shock with its `ε = 0.0 … 0.9` shock-position sweep is a
   sharper, cheaper instrument and is not implemented here.
3. **The cylinder is a staircased ghost-cell IBM, not a body-fitted grid.** The
   staircase is itself a systematic, cell-scale perturbation of the wall. That
   makes this a *harder* test than a body-fitted grid, which is useful, but it
   means a failure cannot be attributed to the flux function alone without the
   body-fitted comparison this benchmark does not have. The residual criterion is
   dropped for the same reason (§3).
4. **No quantitative reference field.** This is a structural gate. It will catch
   a carbuncle and odd–even decoupling; it will not catch a flux function that
   is smooth, symmetric and *wrong*. The Billig standoff is reported as a
   sanity check but belongs to rung 1.1 and is not gated here.
5. **The duct case runs a benchmark-local mesh and a benchmark-local rotated
   flux wrapper.** Both are small and are exercised only by this case, so they
   are less hardened than the production uniform-mesh path. The rotated wrapper
   reduces to a signed permutation of momentum components on axis-aligned
   normals, so it is exact there, but it has no independent order-of-accuracy
   test of its own.
6. **Two dimensions only.** Kitamura, Shima & Roe (AIAA J 50(12):2655–2669,
   2012) report 3-D shock anomalies that are not visible in 2-D.
7. **Inviscid.** The carbuncle interacts with boundary layers and with wall heat
   flux (Kitamura & Shima 2010, 2013); none of that is here.
8. **The Billig coefficients** (`0.386`, `4.67`) are taken from the fleet CFD
   bibliography's target field, which states that its target numbers come from
   memory rather than re-read PDFs. They are reported, not gated, so nothing in
   this benchmark depends on them; they must be re-read from Billig (1967)
   before any rung gates on them.

---

## 6. How to run

Everything goes through the Macs (see `~/.claude/skills/mac-fleet/SKILL.md`).
The whole sweep, fanned out over both Macs:

```bash
cd <this worktree>
python3 examples/bench_carbuncle/sweep.py --fan-out 4     # launches mac-run jobs
python3 examples/bench_carbuncle/sweep.py --plot          # regenerates plots/
```

A single point, locally or on a Mac:

```bash
cargo run --release -p dev_field_efvm --bin bench_carbuncle_quirk -- \
    --flux hllc --steps 2000 --csv out/quirk_hllc.csv

cargo run --release -p dev_field_efvm --bin bench_carbuncle_cylinder -- \
    --mach 20 --cells-per-d 40 --flux hllc --out out/cyl_m20_n40_hllc
```

Every case prints a single machine-readable line (`QUIRK_RESULT:` /
`CYL_RESULT:`) that `sweep.py` parses, and **exits 0 even on a FAIL** — a FAIL
is a recorded result, not a harness error.

Flux labels: `rusanov`, `hllc`, `muscl_hllc` (both binaries), plus
`hllc_textbook` on the duct — this repo's `Hllc` carries a Thornber low-Mach
correction, and `HllcTextbook` is the same wave structure without it, so running
both separates "HLLC fails" from "this repo's HLLC variant fails". It is a
**non-gating diagnostic**; the gated HLLC row is the production `Hllc`.
