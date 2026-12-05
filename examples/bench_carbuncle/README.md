# `bench_carbuncle` — shock-instability gate (Quirk odd–even duct + hypersonic cylinder carbuncle)

> **Pass bands were fixed before this run and have never been widened.** The
> bands in [§3 Pass bands](#3-pass-bands) are byte-identical to the ones
> committed by the predecessor goal `cfd-efvm-carbuncle-quirk-cylinder-gate`
> *before* its first production run. **A FAIL is the deliverable here**, not a
> problem to be tuned away: HLLC is expected on the literature to grow a
> carbuncle, and a gate that could not record that would be worthless.
>
> **This is a retry with a narrowed matrix.** The predecessor goal ran a
> 3-flux × 3-resolution × 3-Mach matrix inside one process and died of wall
> clock without reporting. What changed is **scope and run strategy, not the
> standard** — see [§2.4 Matrix](#24-the-matrix-and-what-was-cut) and
> [§6 Run strategy](#6-run-strategy). Every number in [§4 Results](#4-results)
> comes from this repository's own run, recorded in `out/json/`; no number was
> carried over from the predecessor branch.

This is **rung 0.5** of the CFD validation ladder and **#3** of the top-10
first-implementation list in
`~/.openclaw/workspace/coordinator/artifacts/cfd_literature/README.md`
(benchmark ids `V09`, `V10`). It is the *first hard gate* there because every
downstream rung with a plate shock, a Mach disk or a bow shock — all of
plume–surface interaction, all of entry — sits on top of it. A flux function
that grows a carbuncle makes every one of those numbers meaningless.

Evidence tier: **Analytical / qualitative-structure.** There is no measured
dataset here. Both cases compare against a *structural* property the exact
solution has and the numerical solution must not lose: a planar shock stays
planar, and a bow shock in symmetric flow stays smooth with a monotone
stagnation-line pressure. Quirk's own evidence is of exactly this kind (density
contours and transverse slices), and it is the appropriate tier for a
numerical-instability gate. One *quantitative analytic* reference is reported
alongside: the Rayleigh pitot pressure at the wall.

---

## 1. Case (a): Quirk's odd–even decoupling duct

### 1.1 Primary source, read in full, cited by equation number

J. J. Quirk, *A contribution to the great Riemann solver debate*, ICASE Report
No. 92-64 / NASA CR-191409 (November 1992); published as Int. J. Numer. Methods
Fluids **18**(6):555–574 (1994), `doi:10.1002/fld.1650180603`. **The full report
text was read** from NTRS citation `19930015894`
(`https://ntrs.nasa.gov/api/citations/19930015894/downloads/19930015894.pdf`),
retrieved and text-extracted on 2026-12-05. Equation numbers below are the
report's own numbering; the journal version renumbers nothing relevant but has
not been checked against, so they are cited as the report's.

**§2.6, the set-up**, quoted verbatim, including the *unnumbered displayed pair*
that defines the mesh perturbation (it sits between Eqs. (2) and (3) and carries
no number in the report):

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
> widths before the decoupling first becomes apparent, see frame (b). For this
> point in the calculation, Figure 6 shows a series of slices across the duct,
> for both the density and pressure fields, as one moves from the head to the
> foot of the shock. […] As the shock continues to propagate down the duct, so
> the decoupling becomes progressively worse until the shock breaks down
> completely. However, at no stage in the calculation does the code blow up in
> the sense that it generates a floating point exception; it simply goes astray.

Nothing in this benchmark's configuration was chosen freely: `Ms = 6`,
`γ = 1.4`, 20 × 800 unit-spacing cells, and the `±10⁻⁶` alternating displacement
of the **centre-line node row only** are all Quirk's.

**The equations that make this a falsifiable prediction, not just a picture:**

| Quirk eq. | what it is | why this gate uses it |
|---|---|---|
| **(1)** | the 1-D Euler equations in `y` with a passive shear component `u`, i.e. the model system his sawtooth analysis is performed on | fixes that the instability is a *transverse* (shock-parallel) sweep phenomenon, which is why the diagnostic is a transverse slice |
| **(3)** | the generic first-order conservative update `W_j^{n+1} = W_j^n − ν(G_{j+½} − G_{j−½})` | the evolution operator the two schemes below are substituted into |
| **(4)** | Roe's scheme reduced on sawtooth data to a two-component map | shows the acoustic terms cancel on sawtooth data, so nothing damps the mode |
| **(5)** | `ρ̃ⁿ = ρ̃⁰ − (2ν_y/ā)·p̃⁰·n` — the density perturbation fed **linearly in step count** by the pressure perturbation | **this is the prediction the gate tests.** Quirk: "the density perturbation is fed directly from the pressure perturbation […] if the pressure field is continuously perturbed in a systematic manner, no matter how small the pressure perturbations, ρ̃ will grow without bound". A moving strong shock is that systematic perturbation. |
| **§3.2** (unnumbered display) | Einfeldt's HLLE flux and its reduction `ρ̃ⁿ⁺¹ = (1−2ν_y)ρ̃ⁿ`, `p̃ⁿ⁺¹ = (1−2ν_y)p̃ⁿ` | the *contrast*: "both the density and pressure perturbations are damped […] the pressure perturbation does not feed into the density perturbation, so we would not expect the HLLE solver to exhibit the odd-even decoupling". A dissipative central-type flux is therefore predicted to **pass**, which is what the Rusanov row in this gate checks. |
| **(6)** | `|p_r − p_l| / min(p_l, p_r) ≥ α` — the strong-shock interface test for switching to HLLE | the cure. It is **not implemented here**; it is the content of the FOLLOWUP this gate exists to justify. |

Quirk's §3.1 also states, in prose and without an equation, the prediction that
settles whether a limiter can rescue a carbuncle-prone flux:

> moving to a high-order version of Roe's scheme will not improve matters,
> because the odd-even decoupling will cause a high-order flux function to drop
> to the first-order function.

which is why the MUSCL(minmod)-limited HLLC row is a gated case rather than a
curiosity.

### 1.2 Derived initial state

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
state, `CFL = 0.5` — fixed rather than recomputed so every scheme marches on an
identical time grid and the comparison isolates the flux function. That gives
`Δt = 0.0375521`. The shock starts at `x = 5` and travels `Ms·Δt ≈ 0.2253`
cells/step, so 2000 steps carry it ≈ **450 cells ≈ 22.5 channel widths** —
comfortably past the ≈ 15 channel widths at which Quirk first sees decoupling,
and still ≈ 345 cells clear of the outflow.

**Control run (non-gating).** The same case with `--eps 0`, a perfectly uniform
grid, is run as a validity check: it establishes that the measured deviation is
driven by Quirk's perturbation and not by an asymmetry in the code.

**Textbook-HLLC run (non-gating).** This repo's `Hllc` carries a Thornber
low-Mach correction. `HllcTextbook` is the same wave structure without it, so
running both separates "HLLC fails" from "this repo's HLLC variant fails".

### 1.3 Why this case carries its own mesh

Quirk's perturbation is a function of the **streamwise** index applied to one
transverse node row. `field_core::UniformMesh` offers per-axis stretching
(`spacing(axis, n)`), which is separable and therefore cannot express it. The
example carries a benchmark-local `PerturbedDuctMesh` implementing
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
perturbation" Quirk's Eq. (5) feeds on. The `±z` and duct-wall faces stay
exactly axis-aligned, so the slip walls are exact.

### 1.4 Diagnostic

Quirk's own diagnostic is the transverse sawtooth within the shock — his Figure 6
is "a series of slices across the duct, for both the density and pressure
fields". The quantitative form used here is the **maximum transverse pressure
deviation**, normalised by the shock's own jump:

```text
D(i)  =  [ max_j p(i,j) − min_j p(i,j) ] / (p₂ − p₁)
Dmax  =  max over diagnostic steps, max over columns i in the shock window
```

The window spans the full spread of the captured front plus 10 cells either side,
so it always contains the whole structure Quirk sliced. `D ≡ 0` for a planar
shock on a planar grid. The density analogue `dev_rho` (normalised by `ρ₂ − ρ₁`)
is recorded alongside it, because Eq. (5) predicts the *density* sawtooth is the
one that runs away.

---

## 2. Case (b): hypersonic cylinder bow-shock carbuncle

### 2.1 What defines a carbuncle, cited by section — Quirk §2.4

The *diagnostic* for case (b) comes from the same primary source that was read in
full. Quirk **§2.4 "The Carbuncle Phenomenon"**, verbatim:

> For steady-state, blunt-body calculations, Roe's scheme sometimes admits a
> spurious solution in which **a protuberance grows ahead of the bow shock, along
> the stagnation line**. It appears that this effect is more pronounced the more
> closely the grid is aligned to the bow shock. Also, a carbuncle is more likely
> to appear for high Mach number flows than for low Mach number flows. […] along
> the stagnation line, the bow shock is almost perfectly aligned with the grid.
> Consequently, parallel to the shock, Roe's scheme will not add any dissipation
> via the contact and shear waves, to counteract perturbations that appear
> through the acoustic waves.

Three design decisions in this case are read straight off that paragraph, and
they are the reason gate **C2** is shaped the way it is:

1. A carbuncle is **a protuberance ahead of the bow shock on the stagnation
   line**. So the quantitative diagnostic is a *signed upstream protrusion of the
   captured front, measured on the nose, against the shape the rest of the front
   has*. That is C2 below, verbatim from this sentence.
2. It is **worse when the grid is aligned with the shock**. A Cartesian grid with
   a stagnation cell row is exactly grid-aligned at the nose, so this set-up is
   where Quirk says to look.
3. It is **more likely at high Mach number**. Hence `M∞ = 10` and `20`, with
   Quirk's own Figure-3 carbuncle computed at `M∞ = 10`, i.e. the lower of the
   two Mach numbers gated here is already the one he demonstrates it at.

### 2.2 The 2/1/0 grading scale, and an access caveat stated plainly

The goal for this benchmark names "Kitamura and Shima 2009". The 2009 AIAA
Journal paper that defines the shock-robustness grading scale is **K. Kitamura,
P. Roe & F. Ismail**, *Evaluation of Euler Fluxes for Hypersonic Flow
Computations*, AIAA Journal **47**(1):44–53 (2009), `doi:10.2514/1.33735`;
Kitamura & Shima are co-authors of the 2010 companion (*…for Hypersonic Heating
Computations*, AIAA J **48**(4):763–776, `doi:10.2514/1.41605`). This README takes
the 2009 paper as the intended reference and notes the author-list discrepancy
rather than silently reconciling it.

**That paper could not be obtained, on either attempt.** It is paywalled at AIAA.
Its green-OA deposit (Deep Blue, `hdl:2027.42/76462`, listed open-access `GREEN`
by Unpaywall and Semantic Scholar) is behind a Cloudflare bot challenge as of
2026-12-05: the item page returns **HTTP 403**, the bitstream URL returns a
JavaScript shell instead of a PDF, and the DSpace REST endpoint returns a
Cloudflare "Just a moment…" interstitial. The 2010 companion's deposit
(`hdl:2027.42/83575`) behaves the same way. DTIC, CORE, arXiv, OSTI and
OpenAlex's PDF locations produced nothing. The fleet acquisition log records this
paper as `saved_libgen`, but no such file exists on this machine.

The grading scale was therefore taken from **Kitamura's own later author-hosted
preprint**, retrieved successfully on 2026-12-05 —
*Assessment of SLAU2 and Other Flux Functions with Slope Limiters in Hypersonic
Shock-Interaction Heating* (Computers & Fluids, 2016;
`http://www.aero.ynu.ac.jp/Preprint_Kitamura2016CAF_AssessSLAU2.pdf`), **§3.1.1**
— which restates it and attributes it to its own refs [4] (= Kitamura, Roe &
Ismail 2009) and [5] (= Kitamura, Shima, Nakamura & Roe 2010). Quoting §3.1.1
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
notes had not been tested. This gate tests it on this codebase.

The same preprint's **Eq. (2)**, `ρ_M = ε ρ_L + (1−ε) ρ_R` with
`ε = 0.0, 0.1, …, 0.9`, defines the 2009 "1.5-D" test's intermediate cell state
(50 × 25 cells, `M∞ = 6`, 40 000 steps at `CFL = 0.5`). **That equation is not
used here**, because this case is the blunt-body form, not the 1.5-D form — see
§2.3. It is quoted so that a reader can see exactly which part of the 2009 set-up
this benchmark declines to reproduce.

**This is weaker provenance than case (a) and is recorded as such.** The scale is
an author-written restatement of the author's own definition, not the definition
read in its original venue. Anyone with AIAA access should check the 2009 paper
against §3 of this README. See [§5 Weaknesses](#5-weaknesses). Note that the
*quantitative* diagnostic C2 does **not** depend on it — C2 comes from Quirk
§2.4, which was read in full. Kitamura's scale is used only to map (C1, C2) onto
the familiar 2/1/0 label.

### 2.3 Why the blunt-body form rather than the 1.5-D form

The 1.5-D test is a quasi-1-D steady normal shock in a rectangle. The question
this gate exists to answer is the *blunt-body* one, which is what the existing
`cfd_ibm` ghost-cell cylinder expresses and what the entry and plume rungs
actually depend on. The 1.5-D test is a cheap and sharper instrument and is a
worthwhile separate addition — see the follow-ups.

### 2.4 The matrix, and what was cut

Perfect gas, `γ = 1.4`, **inviscid** (Euler, no viscous terms). Cylinder of
diameter `D = 1`, `R = 0.5`, centred at the origin, immersed by the
sharp-interface ghost-cell IBM (`cfd_ibm::CylinderIbmPlugin` +
`GhostCellIbmPlugin`) on a Cartesian grid. Freestream non-dimensionalised so
`a∞ = 1`: `ρ∞ = 1`, `p∞ = 1/γ`, `u∞ = M∞`. Temperature never enters.

**Forebody-only domain**: `x ∈ [−1.25, 0]`, so the downstream boundary sits at
the cylinder's widest point, where the shock layer is supersonic. The near-wake
of a cylinder in inviscid hypersonic flow is a near-vacuum that would dominate a
global residual without saying anything about the bow shock; excluding it by
construction is cleaner than filtering it out afterwards.

**Symmetric grid with a stagnation row.** `ny` is odd and the `y` bounds are
offset by `Δx/2`, which puts exactly one cell row at `y = 0` and makes the grid
mirror-symmetric about it. Geometry, freestream and grid are then all symmetric,
so **any** asymmetry in the answer is numerical. No symmetry boundary condition
is used anywhere — a symmetry plane would suppress precisely the asymmetric mode
a carbuncle can ride on.

| `cells/D` | grid (`nx × ny`) | `Δx` | steps |
|---|---|---|---|
| 20 | 25 × 41 | 0.0500 | 6 000 |
| 40 | 50 × 81 | 0.0250 | 12 000 |

The step budget scales with resolution so both grids reach a comparable physical
time (`Δt ∝ Δx` at fixed CFL). At `cells/D = 20` the budget is ≈ 38 domain
flow-through times.

Boundaries: supersonic inflow at `x`-lo; zero-gradient extrapolation at `x`-hi
and on both lateral boundaries (all in supersonic flow, so disturbances convect
out); slip walls on the 2-D span. SSP-RK3, `CFL = 0.5`, CFL-limited `Δt` from
`cfl_generic_system`.

**Gated matrix: `M∞ ∈ {10, 20}` × `cells/D ∈ {20, 40}` × flux ∈ {HLLC, Rusanov,
MUSCL(minmod)-limited HLLC} = 12 points**, plus case (a)'s 3 gated points = **15
gated points** and 2 non-gating duct diagnostics.

**What was cut from the predecessor's 27-point matrix, and why.** The goal for
this retry fixes `M∞ ∈ {10, 20}` and two resolutions; the choices inside that are:

- **`M∞ = 15` dropped.** It sits between two gated Mach numbers and tests no
  distinct claim. Quirk §2.4's claim is monotone in Mach ("more likely […] for
  high Mach number"), so the endpoints carry it.
- **`cells/D = 80` dropped**, and `{20, 40}` kept rather than `{40, 80}`. This is
  the one substantive judgement call and it was made *before running*. The
  80-cell grid is 8× the cost of the 40-cell grid (4× the cells × 2× the steps)
  and was the single largest contributor to the predecessor's wall-clock death.
  `{20, 40}` is kept because it is the pair that can *bracket* a transition: if a
  flux is clean on the coarse grid and carbuncles on the fine one, that pair
  demonstrates the refinement-driven onset Quirk warns about ("this phenomena
  only becomes apparent for very high resolution simulations"), whereas
  `{40, 80}` could only show two carbuncles and no onset. The cost is that the
  *severity* at 80 cells/D is not measured here. A follow-up adds it.

### 2.5 Diagnostics

With `p_t2` the Rayleigh pitot pressure behind a normal shock at `M∞`,

```text
p_t2/p∞ = [ (γ+1)²M² / (4γM² − 2(γ−1)) ]^{γ/(γ−1)} · [ (1−γ+2γM²)/(γ+1) ]
```

- **C1, stagnation-line pressure smoothness.** The exact inviscid solution has
  `p` rising monotonically from the shock to the stagnation point. Walking from
  the captured front toward the wall along the `y = 0` row,
  `N = max(−Δp)⁺ / p_t2`.
- **C2, absence of a carbuncle spike** — Quirk §2.4's "protuberance […] ahead of
  the bow shock, along the stagnation line", made quantitative. The shock front
  `x_s(y)` is located per row as the first column from the inflow whose pressure
  crosses the half-jump level `p∞ + ½(p₂ − p∞)`, with `p₂` the normal-shock
  static pressure. A parabola `x = a + b y²` is least-squares fitted over the
  **off-nose** band `0.3 ≤ |y|/R ≤ 1` and extrapolated into the nose band
  `|y|/R ≤ 0.3`; the protrusion is `P = max (fit − x_s)/Δx` over the nose band.
  `P > 0` means the shock bulges *upstream* of the smooth bow-shock shape, which
  is exactly Quirk's protuberance. Fitting off-nose and evaluating on-nose keeps
  the carbuncle from being absorbed into its own reference curve.
- **Kitamura grade** 2 / 1 / 0, mapped onto C1 and C2 as in §3.

Reported but **not** gated: the density-residual reduction in orders of
magnitude; the shock-front asymmetry about `y = 0` in cells; the pressure in the
last fluid cell on the stagnation line against the exact `p_t2`; and the standoff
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
`10⁻²` sits four orders above the seed and about two below breakdown. The band is
deliberately generous because the stable/unstable gap is many orders of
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
solution must be inside one cell — and the captured shock is itself 1–2 cells
thick, so one cell of protrusion is the resolution floor of the measurement, not
a tolerance granted to the scheme. `N ≤ 0.02` admits the small wiggle a
first-order scheme leaves on a staircased ghost-cell wall while rejecting the
multi-percent non-monotone spike a carbuncle produces.

### Verdicts, and what a truncated run is allowed to claim

Each case emits exactly one of four verdicts. The third exists so that the hard
wall clock in §6 cannot be mistaken for a pass:

| verdict | meaning |
|---|---|
| **PASS** | inside the band **and** the full step budget completed |
| **FAIL** | outside the band, whether or not the budget completed. An instability already past the band has been *observed*; Quirk's Eq. (5) and §2.6 both say more steps make it worse, never better. |
| **INCOMPLETE** | inside the band but the run was cut short by the per-case wall clock. **Not a pass.** The question was not asked for long enough. |
| **NO_RESULT** | no JSON at all — a dead Mac, a harness-level kill. A harness fault, recorded rather than hidden. |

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

The table below is **generated from `out/json/*.json` by `sweep.py --plot`**, so
it cannot drift from the data. The reading of it that follows is written by hand
and sits outside the generated block.

<!-- RESULTS:BEGIN -->
Generated by `sweep.py --plot` from `out/json/*.json` — one JSON per case, written by the case itself the moment it finished. Hosts: Elizabeths-Mac-Mini, Elizabeths-Mac-Mini-2 (`arm64-darwin`, release build). Regenerate with `sweep.py --build && sweep.py --run && sweep.py --plot`.

### (a) Quirk odd-even duct — 20 x 800 unit-spacing cells, Ms = 6, centre-line +/- 1e-6, 2000 steps, ONE resolution

| flux | `Dmax` | band | steps | stop_reason | wall [s] | verdict |
|---|---|---|---|---|---|---|
| rusanov | `1.544716e-07` | `0.01` | 2000/2000 | steps_complete | 18 | **PASS** |
| hllc | `4.861306e-01` | `0.01` | 2000/2000 | steps_complete | 24 | **FAIL** |
| muscl_hllc | `3.756957e-01` | `0.01` | 2000/2000 | steps_complete | 30 | **FAIL** |
| hllc_textbook — *non-gating diagnostic* | `4.685181e-01` | `0.01` | 2000/2000 | steps_complete | 19 | **FAIL** |
| control: HLLC on an unperturbed grid (`--eps 0`) — *validity check, not a gate* | `1.066120e-04` | `0.01` | 2000/2000 | steps_complete | 24 | **PASS** |

### (b) Cylinder bow shock — Mach {10, 20}, {20, 40} cells/D, three fluxes

`N` = stagnation-line non-monotonicity (band 0.02); `P` = nose protrusion in cells (band 1.0); grade = Kitamura 2/1/0. `resid` and `p_wall/p_t2 - 1` are reported, not gated.

| flux | M | cells/D | `N` | `P` | grade | resid [orders] | `p_wall/p_t2 - 1` | steps | stop_reason | wall [s] | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| rusanov | 10 | 20 | 0.00000 | -0.194 | 2 | 8.07 | -5.0% | 6000/6000 | steps_complete | 2 | **PASS** |
| rusanov | 10 | 40 | 0.00000 | -0.120 | 2 | 10.15 | -2.7% | 12000/12000 | steps_complete | 22 | **PASS** |
| rusanov | 20 | 20 | 0.00000 | 0.092 | 2 | 8.67 | -5.3% | 6000/6000 | steps_complete | 3 | **PASS** |
| rusanov | 20 | 40 | 0.00000 | 0.446 | 2 | 10.51 | -2.9% | 12000/12000 | steps_complete | 20 | **PASS** |
| hllc | 10 | 20 | 0.00000 | 0.688 | 2 | 7.33 | +2.5% | 6000/6000 | steps_complete | 3 | **PASS** |
| hllc | 10 | 40 | 0.04576 | 3.235 | 0 | 7.95 | -25.2% | 12000/12000 | steps_complete | 23 | **FAIL** |
| hllc | 20 | 20 | 0.00000 | -0.387 | 2 | 8.81 | +2.7% | 6000/6000 | steps_complete | 3 | **PASS** |
| hllc | 20 | 40 | 0.05175 | 4.018 | 0 | 10.09 | -27.5% | 12000/12000 | steps_complete | 24 | **FAIL** |
| muscl_hllc | 10 | 20 | undefined (blow-up by step 50) | undefined (blow-up by step 50) | 0 | 0.00 | n/a | 6000/6000 | steps_complete | 4 | **FAIL** |
| muscl_hllc | 10 | 40 | undefined (blow-up by step 50) | undefined (blow-up by step 50) | 0 | 0.00 | n/a | 12000/12000 | steps_complete | 33 | **FAIL** |
| muscl_hllc | 20 | 20 | undefined (blow-up by step 50) | undefined (blow-up by step 50) | 0 | 0.00 | n/a | 6000/6000 | steps_complete | 4 | **FAIL** |
| muscl_hllc | 20 | 40 | undefined (blow-up by step 50) | undefined (blow-up by step 50) | 0 | 0.00 | n/a | 12000/12000 | steps_complete | 33 | **FAIL** |

**15 gated points, 8 not PASS.**
<!-- RESULTS:END -->

### Committed figures

| figure | what it shows |
|---|---|
| `plots/quirk_duct_deviation.png` | `D` and its density analogue against step, per flux, against the `1e-2` band and the `1e-6` seed. The `eps=0` control is dashed. |
| `plots/cylinder_fields.png` | `p/p∞` for every cylinder case, with the captured front and the off-nose parabola overlaid, so C2 can be read off the picture. |
| `plots/cylinder_diagnostics.png` | stagnation-line pressure (C1), front-minus-fit in cells (C2), residual histories, and `P` per case against its band. |

### What the numbers say

<!-- READING:BEGIN -->
**HLLC fails both cases. Rusanov passes both. MUSCL limiting does not rescue
HLLC, and on the IBM cylinder it is worse than useless.**

1. **The duct separates the two fluxes by six and a half orders of magnitude,
   exactly as Quirk Eq. (5) and §3.2 predict.** Rusanov's worst transverse
   pressure deviation over 2000 steps is `1.545e-7` — about a *fifth* of the
   `1e-6` geometric perturbation that seeds it, so the mode is bounded and
   decaying relative to its seed, which is §3.2's `ρ̃ⁿ⁺¹ = (1−2ν_y)ρ̃ⁿ`
   behaviour. HLLC's is `4.861e-1`: half the shock's own pressure jump, i.e.
   Quirk §2.6's "the shock breaks down completely". The band at `1e-2` sits five
   orders above Rusanov and one and a half below HLLC, so neither verdict depends
   on where in that gap the band was placed. `plots/quirk_duct_deviation.png`
   shows HLLC climbing as a straight line on a log axis from the seed — growth
   that is exponential in step count, i.e. an instability, not a forced response.

2. **The Thornber low-Mach correction is not the cause.** Textbook HLLC without
   it fails at `4.685e-1`, within 4 % of the production variant, and its curve
   lies on top of the production one. The failure is in the HLLC wave structure,
   not in this repo's variant of it. That is what the non-gating
   `hllc_textbook` row exists to establish.

3. **MUSCL does not help on the duct, exactly as Quirk §3.1 says it will not** —
   "moving to a high-order version of Roe's scheme will not improve matters,
   because the odd-even decoupling will cause a high-order flux function to drop
   to the first-order function". MUSCL(minmod)-limited HLLC fails at `3.757e-1`.
   It is worse than first-order HLLC early on — it is already at `5.36e-2`, five
   times over the band, at the very first diagnostic sample (step 25), while
   first-order HLLC is still at `1.94e-7` there — and then saturates at the same
   place.

4. **The control run shows this is an instability, not a forced response.** On an
   unperturbed grid (`--eps 0`) HLLC starts at a transverse deviation of order
   `1e-15` — pure round-off, from the order in which the exact polygon-metric
   arithmetic rounds for different rows — (`1.566e-15` at step 25) and reaches `1.066e-4` by step 2000, an
   amplification of about `7e10`. It passes only because 2000 steps is not long
   enough for round-off to climb to the band; its slope on the log plot is the
   *same* as the seeded run's, just displaced down by the nine orders between the
   two seeds. That is Quirk's own warning that the required perturbation "can
   arise quite innocuously", and it is why the control is a validity check rather
   than a gate.

5. **On the cylinder, HLLC's carbuncle is triggered by grid refinement — which is
   the whole reason this gate runs more than one resolution.** HLLC earns grade 2
   at 20 cells/D at both Mach numbers, and grade 0 at 40 cells/D at both. The
   nose protrusion goes from under one cell (`0.69`, `−0.39`) to `3.24` cells at
   `M = 10` and `4.02` cells at `M = 20`. *Refinement making the solution worse*
   is the signature — Quirk §2.4's "more pronounced the more closely the grid is
   aligned to the bow shock", and his note that the phenomenon "only becomes
   apparent for very high resolution simulations". A coarse-grid sanity check
   would have missed this entirely. It is visible as the bright nose lobe in the
   `hllc … 40 c/D` panels of `plots/cylinder_fields.png`.

   **The FAIL, stated the way the goal asks for it: `hllc`, `M∞ = 10`,
   40 cells/D (`N = 0.0458`, `P = 3.24` cells, grade 0); and `hllc`,
   `M∞ = 20`, 40 cells/D (`N = 0.0518`, `P = 4.02` cells, grade 0).** Both
   breach C1 *and* C2. No band was moved.

6. **The carbuncle is not cosmetic: it costs a quarter of the stagnation
   pressure.** Against the exact Rayleigh pitot value, HLLC's wall pressure is
   `+2.5 %` and `+2.7 %` on the grids where it passes and `−25.2 %` and `−27.5 %`
   on the grids where it carbuncles — and the error *grows* under refinement,
   which no convergent scheme does. Rusanov converges monotonically toward the
   exact value (`−5.3 %` → `−2.9 %` at `M = 20` for 20 → 40 cells per diameter).
   Stagnation pressure is the quantity every blunt-body heating correlation keys
   on, so this is the number that makes the gate worth having — and unlike C1 and
   C2 it is an exact analytic reference, not a structural one.

7. **The residual corroborates Kitamura's criterion even though it is not
   gated.** Rusanov reduces the density residual by 8.1–10.5 orders at every
   point. HLLC manages 7.3–8.8 orders where it passes. It does *not* stall on the
   carbuncled grids here (7.95 and 10.09 orders), which is a **partial
   disagreement with Kitamura's grade-0 description** ("the residual stagnated at
   a significant value"): on this set-up the carbuncle converges to a steady
   *spurious* state rather than to a limit cycle. That is one more reason §3's
   decision to report rather than gate on the residual was the right one — gating
   on it would have passed both carbuncled points.

8. **The symmetry diagnostic found nothing, and that is itself informative.**
   Front asymmetry is exactly `0.000` cells at every cylinder point, carbuncled
   or not. The grid, initial condition and boundary conditions are exactly
   mirror-symmetric and the arithmetic is deterministic, so this carbuncle grows
   as a *symmetric* nose protrusion rather than the asymmetric mode usually
   pictured. The diagnostic therefore confirms the code is symmetry-preserving
   but is **not** a carbuncle detector on this set-up; gate C2 does all the work.
   Had C2 been defined as an asymmetry measure — the obvious first guess — this
   gate would have reported a clean pass on a solution with a four-cell
   protuberance in it.

9. **MUSCL-limited HLLC on the ghost-cell cylinder does not produce a carbuncle;
   it produces a negative pressure.** All four MUSCL cylinder cases go
   non-physical by step 50 (the first diagnostic sample, so the true step is
   somewhere in 1–50), at both Mach numbers and both resolutions. C1 and C2 are
   undefined on a non-physical state, so the table says so rather than printing a
   number. Per §3 the verdict is still FAIL — "any non-finite / non-positive
   state" is grade 0 by the band fixed before running — but **the cause is a
   blow-up, not a measured carbuncle, and this benchmark does not establish which
   of the two it would have grown into.** See the note below on the ordering
   hazard: this is the same symptom the predecessor goal attributed to plugin
   registration order and believed it had fixed, and the fix is in place in this
   code and does *not* prevent it. A follow-up is proposed to diagnose it; it is
   out of scope here.

10. **Standoff is reported and should not be trusted at this stage.** Rusanov sits
    well above the Billig correlation and converges downward under refinement
    (`0.325` → `0.2875` against Billig's `0.1953` at `M = 20`). HLLC goes the
    *other* way, `0.225` → `0.2875`: its standoff is pushed outward by the
    carbuncle it grows, which is a further symptom rather than an independent
    measurement. Whether the residual offset is the ghost-cell IBM's effective body radius,
    a discrete bias in the front detector, or the Billig coefficients themselves
    (which the fleet bibliography flags as remembered rather than re-read) is a
    rung-1.1 question owned by a concurrent `bench_billig_standoff` goal, not
    this gate's. Nothing here is gated on it.

**What this gate therefore authorises.** No rung with a plate shock, a Mach disk
or a bow shock may be run on `Hllc` as shipped — not at any resolution, since
the clean coarse-grid answer is an artefact of under-resolution. `Rusanov` is
shock-stable on both tests and is the flux to use meanwhile, at the cost of its
dissipation. Quirk's Eq. (6) HLLE switch is the cure he proposes and it is the
subject of the first follow-up.
<!-- READING:END -->

### A scheduling hazard recorded in the code — and a correction

`examples/bench_carbuncle/cylinder_carbuncle.rs` registers the IBM plugins
**before** the flux plugin, with a long comment saying why.
`GhostCellIbmPlugin`'s ghost mirror (`apply_ibm_ghost_bc`) and `MusclPlugin`'s
slope pass (`compute_slopes_system`) both register into
`MeshScheduleSet::PreFlux` and neither declares an order relative to the other,
so within that phase they run in plugin-registration order. With the flux plugin
registered first, the slope pass reconstructs across the *previous* substep's
solid/fluid jump; at `M ≥ 10` that jump is large enough to produce a negative
pressure. First-order fluxes are immune, because `flux_system` runs in the later
`Flux` phase and always sees fresh ghosts — which is why no existing example had
hit it.

**The correction.** The predecessor goal's README claimed "Registering the IBM
plugins first fixes it". **This run shows that it does not.** With the IBM-first
ordering in place, every MUSCL cylinder case still goes non-physical by step 50,
at both Mach numbers and both resolutions. The predecessor's results table
contained no MUSCL cylinder rows at all, so its claim of a fix was never
demonstrated; this run is the first to put those four points on the record, and
they are on it as FAILs whose cause is a blow-up rather than a measured
carbuncle (§4 reading, point 9).

The ordering is still the right ordering on its own merits — the slope pass
should see the current substep's ghosts — so the registration and its comment
stay. What changes is the claim attached to them: it is an ordering that is
*correct*, not an ordering that is *sufficient*. Something else is also wrong on
the MUSCL + ghost-cell-IBM path at hypersonic Mach, and diagnosing it is a
follow-up, not this gate's scope. The underlying substrate fragility — that
correctness can depend on the order in which an app happens to add two plugins —
is a separate follow-up.

---

## 5. Weaknesses

Stated for the reader who wants to know what this gate does *not* establish.

1. **The Kitamura 2009 grading scale is second-hand**, from the same author's
   later author-hosted preprint restating it, because the 2009 paper and its
   green-OA deposit were both inaccessible on 2026-12-05 (paywall; Cloudflare
   challenge). The *quantitative* C2 diagnostic does not depend on it — that
   comes from Quirk §2.4, read in full — but the 2/1/0 label does.
2. **`cells/D = 80` and `M∞ = 15` are not measured.** The severity of the
   carbuncle at the finest grid the predecessor attempted is therefore unknown to
   this benchmark. See §2.4 for why, and the follow-ups for the fix.
3. **The four MUSCL cylinder points are FAILs whose cause is not identified.**
   They go non-physical before any shock structure forms, so they say that the
   MUSCL + ghost-cell-IBM path is unusable at `M ≥ 10` on this set-up, and
   nothing about whether MUSCL-limited HLLC would carbuncle. The duct's MUSCL
   row, which runs to completion, is the one that carries Quirk §3.1's
   "high-order will not help" claim.
4. **Case (b) is the blunt-body form, not Kitamura's 1.5-D form.** The 1.5-D
   steady normal shock with its `ε = 0.0 … 0.9` shock-position sweep is a sharper
   and cheaper instrument and is not implemented here.
5. **The cylinder is a staircased ghost-cell IBM, not a body-fitted grid.** The
   staircase is itself a systematic, cell-scale perturbation of the wall. That
   makes this a *harder* test than a body-fitted grid, which is useful, but it
   means a failure cannot be attributed to the flux function alone without the
   body-fitted comparison this benchmark does not have. The residual criterion is
   dropped for the same reason (§3).
6. **No quantitative reference field.** This is a structural gate. It will catch
   a carbuncle and odd–even decoupling; it will not catch a flux function that is
   smooth, symmetric and *wrong*. The pitot wall pressure is the one exact
   analytic number here, and it is reported, not gated.
7. **The duct case runs a benchmark-local mesh and a benchmark-local rotated flux
   wrapper.** Both are small and exercised only by this case, so they are less
   hardened than the production uniform-mesh path. The rotated wrapper reduces to
   a signed permutation of momentum components on axis-aligned normals, so it is
   exact there, but it has no independent order-of-accuracy test of its own.
8. **Two dimensions only.** Kitamura, Shima & Roe (AIAA J 50(12):2655–2669, 2012)
   report 3-D shock anomalies not visible in 2-D.
9. **Inviscid.** The carbuncle interacts with boundary layers and with wall heat
   flux (Kitamura & Shima 2010, 2013); none of that is here.
10. **The Billig coefficients** (`0.386`, `4.67`) are taken from the fleet CFD
   bibliography's target field, which states its target numbers come from memory
   rather than re-read PDFs. They are reported, not gated, so nothing here
   depends on them; they must be re-read from Billig (1967) before any rung gates
   on them. (A concurrent goal owns `examples/bench_billig_standoff`; this
   benchmark deliberately does not touch it.)
11. **Mac results are aarch64/macOS.** Every JSON records `host` and `target`.
    These are structural gates separated from their bands by orders of magnitude,
    so last-bit FP differences between macOS/aarch64 and Linux/x86_64 cannot
    change a verdict, but the provenance is recorded rather than assumed.

---

## 6. Run strategy

The predecessor goal died of wall clock with nothing reported. The four changes
that make that impossible here are structural, not a matter of being faster:

1. **Build once per host, as its own stage.** `sweep.py --build` runs
   `cargo build --release` on each Mac. `mac-run` keeps a persistent remote
   `target/` per worktree, so every later `cargo run --release` is a no-op
   recompile. Two builds is the floor with two hosts that do not share a
   filesystem.
2. **Every case is its own `mac-run` invocation with its own `--pull`, and
   writes one self-contained JSON.** A finished case's evidence is on local disk
   before the next case ends, so a timeout cannot destroy completed work.
   `--build` is also the **single upload point**: the run stage uses
   `mac-run --no-sync`, because mac-run uploads with `rsync -a --delete` and a
   concurrent upload would delete another running case's not-yet-pulled JSON.
   **Re-run `--build` after any source edit, even if nothing needs recompiling.**
3. **A hard per-case wall clock, recorded.** Each binary takes `--max-seconds`
   (1200 s here) and stops itself at that point, writing
   `stop_reason = "wall_clock"` into its JSON along with `steps_done`. A shell
   `timeout` at `cap + 120 s` is a backstop; if *that* fires there is no JSON, so
   `sweep.py` writes a stub with `stop_reason = "killed_by_harness_timeout"`.
   A truncated case is `INCOMPLETE`, never `PASS` (§3).
5. **Plots are a separate stage over committed JSON.** `sweep.py --plot` touches
   no compute and no Mac: it reads `out/json/*.json` and nothing else, and
   rewrites both `plots/` and the §4 table. The figures are therefore
   regenerable from a fresh clone without re-running anything.

The cases are launched round-robin across `mini-1` and `mini-2`, three at a time
per Mac (`mac-run` allows four slots; three leaves room for other agents), so
both Macs work at once.

```bash
cd <worktree root>
python3 examples/bench_carbuncle/sweep.py --plan     # the matrix, no compute
python3 examples/bench_carbuncle/sweep.py --build    # once per Mac
python3 examples/bench_carbuncle/sweep.py --run      # all 17 cases, both Macs
python3 examples/bench_carbuncle/sweep.py --plot     # plots + README table from JSON
```

If `mac-run` reports no usable Mac (exit 75), the mac-fleet fallback is the local
queue — **submit it, never run it in the foreground**:

```bash
qsub -N carbuncle -q build -- bash -lc \
  "source ~/projects/.build-env && cd <worktree> && \
   python3 examples/bench_carbuncle/sweep.py --local --build --run --jobs 4"
```

A single point, by hand:

```bash
cargo run --release --bin bench_carbuncle_quirk -- \
    --flux hllc --steps 2000 --json out/json/quirk_hllc.json --max-seconds 1200

cargo run --release --bin bench_carbuncle_cylinder -- \
    --mach 20 --cells-per-d 40 --flux hllc \
    --json out/json/cyl_hllc_m20_n40.json --max-seconds 1200
```

Every case **exits 0 even on a FAIL** — a FAIL is a recorded result, not a
harness error — and prints one machine-readable `QUIRK_RESULT:` / `CYL_RESULT:`
line in addition to its JSON.

Flux labels: `rusanov`, `hllc`, `muscl_hllc` (both binaries), plus
`hllc_textbook` on the duct.

### What is committed

`out/json/*.json` is **force-added** and is the evidence of record: one file per
case, carrying its own verdict, bands, `stop_reason`, host, target, and every
series the plot stage needs (for the cylinder: stagnation line, front with its
off-nose fit, residual history, and the pressure field). Raw per-case stdout logs
under `out/log/` are not committed. `plots/*.png` is committed and is regenerated
from the JSON by `--plot` alone.
