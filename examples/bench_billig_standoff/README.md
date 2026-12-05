# bench_billig_standoff — Billig bow-shock standoff and shape, 2-D cylinder

**Status:** VALIDATION — gated against an independent reference
**Evidence tier:** empirical correlation (the weakest of the useful tiers)
**Result:** <!-- STATUS-RESULT -->filled in by `sweep.py graph`<!-- /STATUS-RESULT -->
**Host:** <!-- STATUS-HOST -->filled in by `sweep.py graph`<!-- /STATUS-HOST -->

<!-- STATUS-HEADLINE -->
**Headline:** filled in by `sweep.py graph`.
<!-- /STATUS-HEADLINE -->

**Rung 1.1 / top-10 #5 of the fleet CFD validation ladder — the anchor benchmark
for the re-entry north star.**

A 2-D circular cylinder sits in a perfect-gas supersonic freestream. The bow
shock's **standoff distance** `Δ` is measured from the **density-gradient maximum
along the stagnation line** and gated against the Billig (1967) correlation at
**Mach 3, 4, 6, 8 and 10**, at **four grid resolutions** (`R/Δx = 10, 20, 40, 80`,
refinement ratio 2) so the measurement is shown **grid-converged before it is
compared to anything**. The **shock shape** is additionally reported against
Billig's hyperbola at **three body-radius stations** (`y/R = 0.5, 1.0, 1.5`, both
signs).

Evidence tier: **Empirical-correlation** — the weakest of the useful tiers. The
reference is a curve fit to one author's shock photographs, not a dataset and not
a theory. Section [Where this is weak](#where-this-is-weak) says so in detail,
and the per-Mach verdict can be `WITHHELD` rather than `PASS`/`FAIL` when the
measurement itself is not trustworthy.

---

## Provenance — read out of the primary source

> F. S. Billig, "Shock-Wave Shapes around Spherical- and Cylindrical-Nosed
> Bodies", *Journal of Spacecraft and Rockets* **4**(6):822–823, June 1967.
> DOI [10.2514/3.28969](https://doi.org/10.2514/3.28969). Received April 18, 1967.

The paper was **read directly**. `arc.aiaa.org` returns HTTP 403 to automated
requests, so the copy used is the one in the fleet's papers library
(`nas:Media/complete/papers/…{BILLIG, F. S.}(1967)[10.2514_3.28969]…pdf`,
2 pages, 273 403 bytes, stamped *"Downloaded by UNIVERSITY OF STRATHCLYDE on
October 16, 2014 | http://arc.aiaa.org | DOI: 10.2514/3.28969"*). The text was
extracted with `pypdf` and the three equations and Figs. 1–3 were re-read from
the page images, because the 1967 scan's OCR mangles superscripts
(`"1.386 cxp[l.8/(M_l)°-75]"` for Eq. 5, for instance). Nothing below comes from
`benchmarks.csv`, from a secondary source, or from memory.

### Attribution: the standoff fit is **not** Billig's

This matters, because "the Billig correlation" is the usual shorthand and it is
wrong about half of what it names. Billig, p. 822 right column, verbatim:

> "Ambrosio and Wortman³ correlated the experimental results for standoff
> distance from several sources as
> **Cone-spheres:** Δ/R = 0.143 exp(3.24/M²)  (2)
> **Wedge-cylinders:** Δ/R = 0.386 exp(4.67/M²)  (3)"

Ref. 3 there is *Ambrosio, A. and Wortman, A., "Stagnation point shock detachment
distance for flow around spheres and cylinders," ARS J. **32**, 281 (1962)*. So
the **standoff** correlation this benchmark gates against is Ambrosio &
Wortman's, reprinted by Billig. What is Billig's own is the hyperbola, Eq. (1),
and the vertex-curvature fits, which he introduces with

> "Similar reasoning was used by the writer in obtaining relationships for the
> vertex radius of curvature: **Sphere-cone:** R_c/R = 1.143 exp[0.54/(M−1)^1.2]
> (4)  **Cylinder-wedge:** R_c/R = 1.386 exp[1.8/(M−1)^0.75]  (5)"

The code keeps the `billig_` prefix, because Eqs. 1+3+5 together are the
composite method the literature calls Billig's and are exactly the combination
his own Fig. 2 plots for cylinders — but the credit above is the accurate one.

#### Chasing Ambrosio & Wortman: what was established, and what was not

This matters because the pass band below is bracketed rather than quoted, and
the one thing that would replace a bracketed band with a published uncertainty
is **the standoff fit's own authors' stated scatter**. That was pursued, and
here is exactly how far it got (2026-12-05):

- **The citation in Billig's reference list is wrong.** Billig's Ref. 3 reads
  *"ARS J. 32, 281 (1962)"*. Crossref has no ARS Journal record for that title.
  The paper is
  > A. Ambrosio and A. Wortman, "Stagnation-Point Shock-Detachment Distance for
  > Flow Around Spheres and Cylinders in Air", *Journal of the Aerospace
  > Sciences* **29**(7):875, July 1962.
  > DOI [10.2514/8.9622](https://doi.org/10.2514/8.9622).

  verified through the Crossref API (`api.crossref.org/works/10.2514/8.9622`):
  journal, volume 29, issue 7, page range 875–875, July 1962, both authors with
  their Space Technology Labs. affiliation. It is a **one-page Technical Note**.
- **It could not be obtained.** Semantic Scholar's record for the same DOI
  reports `openAccessPdf.status = "CLOSED"` and, verbatim, *"the following paper
  fields have been elided by the publisher: {'abstract'}"* — so not even the
  abstract is readable through that route. `arc.aiaa.org` returns HTTP 403 to
  automated requests (the same wall this benchmark already hit for Billig
  himself, which is why Billig came from the fleet's local papers library). The
  paper is **not** in that library: a search of all 206 PDFs in
  `nas:Media/complete/papers` returns nothing for either author.
- **A web search surfaced three numbers that look exactly like the answer** —
  an average absolute deviation of 4.48 %, an algebraic mean deviation of
  0.07 % and a standard deviation of 5.60 % — attributed to the Semantic Scholar
  record. The API says that record's abstract field is `null` and elided, so
  those figures could not be traced to the paper, to its abstract, or to any
  source this benchmark can cite. **They are therefore not used, and they are
  not in the code.** Quoting an unverifiable scatter figure as a published
  uncertainty would be worse than the bracketed band, not better.

So the ±5 % band below stands as a judgement bracketed by Billig's own text, the
follow-up to obtain the Technical Note through a library that has AIAA ARC
access stands open, and *their* stated validity range and accuracy claim remain
unread. What follows is Billig's restatement, which is what this benchmark
actually used.

One thing the chase does settle: had the 5.60 % standard deviation been
verifiable, it could **not** have been adopted here anyway, because ±5.60 % is
*wider* than the ±5 % already declared and this benchmark does not widen bands.
Only the 4.48 % figure would have been adoptable, and only as a tightening.

### The equations, as printed

Billig's Eq. (1), transcribed from the page image:

```
x = R + Δ − R_c cotan²θ [ (1 + y² tan²θ / R_c²)^(1/2) − 1 ]        (1)
```

with, in his words, "the detached shock wave is a hyperbola that is asymptotic to
the freestream Mach angle or, in the case of a cone or wedge afterbody, the
attached shock angle θ". This case has no afterbody, so `θ = μ = asin(1/M)`.
Billig measures `x` upstream-positive from the body; this benchmark puts the
cylinder at the origin with the flow along `+x`, so the curve is negated:

```
standoff          Δ/R    = 0.386 exp(4.67 / M²)              Eq. (3)
shock curvature   R_c/R  = 1.386 exp(1.8 / (M−1)^0.75)       Eq. (5)
shock shape       x_s(y) = −(R + Δ) + R_c cot²μ [ √(1 + (y tanμ / R_c)²) − 1 ]
                  μ = asin(1/M)                              Eq. (1), negated
```

A note on one circulating variant: some sources print `4.76` rather than `4.67`
for the cylinder exponent. The primary page reads **`4.67`** (confirmed on the
rendered equation, not only in the OCR), and `4.67` is what is used.

### Validity range, as the paper gives it

Billig states no "valid for M ∈ […]" sentence. What he gives instead is the data
the fits rest on, and that is the range:

- The fits are compared against "Data from Refs. 4–9" — Kim (circular cylinder,
  J. Phys. Soc. Japan 1956), Heberle–Wood–Gooderum (NACA TN 2000), Moeckel
  ("Mach numbers between 1.8 and 2.9", NACA RM E50D05), Oliver ("a nominal Mach
  number of 5.8", GALCIT Memo 26), Crawford–McCauley ("a Mach number of 6.8",
  NACA TN 3706) and Lees–Kubota.
- The highest point on his curvature plot is explicitly called out: "The point at
  **M = 12.3**; 1/M = 0.081 is from unpublished data of Makofski obtained in the
  Applied Physics Laboratory (APL) Hypersonic Gun Tunnel". His Fig. 3 abscissa
  runs to 1/M = 0.7, i.e. M ≈ 1.43.
- His **cylinder** shock-shape figure (Fig. 2) is drawn at **M = 1.8, 2.7, 4 and
  6** only.

So: the supporting envelope is roughly **M ≈ 1.4–12.3**, and this sweep's
M = 3, 4, 6, 8, 10 sits inside it. But **M = 8 and M = 10 are above the highest
cylinder shock-shape comparison Billig actually plots** (M = 6); at those two
Mach numbers the shape comparison is an extrapolation of his figure even though
the standoff is not. That is stated again in the per-Mach results.

One more thing the paper says that bears directly on this sweep: the correlations
"were based on tests made at relatively low temperature", so "it would be
expected that the results would agree with theories for a **perfect gas with
γ = 1.4**". A perfect-gas solver is therefore the *right* thing to compare
against this correlation — a real-gas solver would be expected to disagree (see
[Where this is weak](#where-this-is-weak)).

### What the pass band is justified by

`BAND_REL = 5 %` on `Δ/R`.

**Billig states no numeric accuracy figure.** His accuracy claim, quoted in full,
is qualitative:

> "The adequacy of this method is demonstrated by the close correspondence of
> data and theory for both spherical- and cylindrical-nosed bodies."

and of Ambrosio & Wortman's standoff fits specifically:

> "They acknowledged that this functional form differs from other existing
> relations involving density ratio across the normal shock but justify their use
> on the close correspondence with the data."

The only two places the paper attaches a *number* to the word "close" are:

1. **His own consistency check against theory.** "Equation (4), which was made to
   be consistent with Eq. (2), yields R_c/R = 1.143; the method of Hayes¹⁰ yields
   1.126 and that of Serbin¹¹ yields 1.133." That is **1.5 %** and **0.9 %**.
2. **His own threshold for "unimportant".** For the most severe real-gas case he
   examines, "R_c/R is 1.054 instead of 1.16 in Eq. (4), but this only decreases
   the y/R value at x = 0 from 1.64 to 1.49. For many calculations this
   difference would be relatively unimportant." 1.64 → 1.49 is **9.1 %**.

The ±5 % band is set **between those two numbers**: tighter than the 9 %
excursion Billig himself calls relatively unimportant, looser than the 0.9–1.5 %
at which he judges his fit consistent with theory. It is a judgement *bracketed
by* the paper, not a figure quoted *from* it, and it is stated that way rather
than dressed up as the paper's own tolerance. It also coincides with the ±5 %
the fleet CFD literature review proposes for this rung (V11) — a review that
labels its own bands "my suggestion, not values from the sources".

A `PASS` here therefore means "agrees to 5 % with an experimental curve fit whose
author claims only close correspondence", not "agrees with Billig's data to
within Billig's stated uncertainty" — he states none.

---


## What is measured

### Standoff — stagnation-line density-gradient maximum

The cylinder mesh has an **even** cell count across `y`, so no row sits exactly
on `y = 0`. The stagnation-line density profile is the average of the two rows at
`y = ±Δy/2`, which is the `y = 0` profile to `O(Δy²)` for a symmetric shock. On
that profile:

1. central-difference gradients `g_i = |ρ_{i+1} − ρ_{i−1}| / (2Δx)`;
2. discrete argmax over `x ≤ min(x_body(y) − 1.5 Δx, −0.25 R)`, which keeps the
   locator clear of the immersed-boundary ghost layer *and* of the shoulder
   expansion, both of which carry large density gradients of their own;
3. sub-cell refinement by the vertex of the parabola through
   `(g_{i−1}, g_i, g_{i+1})`, clamped to ±½ cell;
4. `Δ = −x_s − R`.

The two rows are *also* located independently and their difference is reported
(see carbuncle diagnostics). A detection floor of `0.1 ρ∞` per cell makes the
locator return "no shock" rather than noise when the front is outside the window;
the weakest case here (M = 3) has a normal-shock density ratio of 2.68 and clears
the floor by more than an order of magnitude.

### Shock shape — three body-radius stations

The same locator is applied row by row across the whole domain, giving `x_s(y)`.
The three stations `y/R = 0.5, 1.0, 1.5` are reported at **both** signs, against
Billig's hyperbola evaluated at the actual row centre (not the nominal station),
with the residual expressed in cells so it is comparable across grids.

### Steadiness — a standoff off a moving shock is not a measurement

`Δ(t)` is sampled every 25 completed RK3 steps. The primary gate is unchanged:
the run is **STEADY** when the peak-to-peak of the trailing 60-sample window,
relative to its mean, falls below `1.5 × 10⁻³` — and **not before** 10 domain
flow-through times `(x_hi − x_lo) R / u∞` have elapsed. The flow-through floor is
the important half: an early version of this benchmark satisfied a `3 × 10⁻³`
peak-to-peak gate at 7 flow-throughs while `Δ(t)` was still drifting
monotonically upward, which is a slow drift passing a short-window test, not a
plateau.

What is new is that the window's variation is **decomposed**, because the first
run of this sweep hit two cases (`m3_r20`, `m8_r20`) that were still outside the
gate at 37 550 and 35 275 steps — far past the 10-flow-through floor — and the
peak-to-peak number alone cannot say whether such a case needs more time or will
never settle. Both are now measured, over the same window:

| quantity | definition | what a large value means |
|---|---|---|
| `drift_rel` | `|slope| · (window span) / |mean|`, from a least-squares line through the window | the transient is still finishing: **give it more time** |
| `osc_rel` | peak-to-peak of the residual about that line, over `|mean|` | the solution is moving about a fixed level: **more time will not help** |

and two further channels are recorded in `history_<tag>.csv` alongside `Δ(t)`:

- `p_base_over_p_inf` — mean pressure over the **subsonic near wake**,
  `x ∈ (R, 1.25 R]`, `|y| ≤ 0.5 R`. This is the only part of the flow that is
  not supersonic, so it is the only part that can carry a slow global mode, and
  it is the obvious suspect for a low-Mach oscillation that the forebody alone
  cannot explain.
- `resid_rho` — the whole-field density residual,
  `RMS d(ρ/ρ∞)/d(t u∞/R)` over the fluid cells. This is the discriminator that
  `Δ(t)` on its own is not: a finishing transient drives it down monotonically,
  while a limit cycle leaves it on a plateau, and unlike `Δ(t)` it cannot be
  confused by the locator's sub-cell quantisation.

Both are plotted in [`plots/settling_diagnostics.png`](plots/settling_diagnostics.png)
and the conclusion the data supports is stated in
[Results](#results) under *the settling question*.

A case therefore stops for one of four reasons, recorded as `stop_reason` in
every CSV and in the per-case JSON:

| `stop_reason` | `steady` | meaning |
|---|---|---|
| `plateau` | `true` | the peak-to-peak gate was met past the floor. **The only reportable outcome.** |
| `oscillatory` | `false` | `drift_rel` fell below `2 × 10⁻⁴` and stayed there for 120 samples while the peak-to-peak gate kept failing. The transient is spent and the signal is still moving: a limit cycle. Reported **UNSTEADY with its amplitude**, never as a value. |
| `max_steps` | `false` | 120 000 steps without either. |
| `wall_cap` | `false` | the **hard per-case wall-clock cap** fired (600 / 1200 / 3600 / 9000 s at `R/Δx = 10 / 20 / 40 / 80`, each 2–4× the measured cost of a settling run at that resolution). |

The `oscillatory` stop is deliberately *not* a relaxation of the gate — it cannot
produce a `PASS`, and a Mach point with any non-`plateau` rung is `WITHHELD`. It
exists so that a case which will never settle is **named** in minutes instead of
consuming the sweep's whole budget, which is what happened the first time.

### Grid convergence — the gate before the comparison

For each Mach number, `Δ/R` is measured at `R/Δx = 10, 20, 40, 80`. Four grids
give **two independent three-grid Richardson extrapolations** — one from
`(10, 20, 40)` and one from `(20, 40, 80)` — and that is what the gate is built
on:

- **observed order** `p = log[(f₂−f₁)/(f₃−f₂)] / log 2` per triplet (refinement
  factor 2 throughout);
- **Richardson limit** `f_exact = f₃ + (f₃−f₂)/(2^p − 1)` per triplet;
- **fine-grid relative change** `e = |f₃−f₂| / |f₃|`;
- **GCI** `= 1.25 e / (2^p − 1)` (Roache's three-grid factor of safety).

A Mach point is compared to the correlation only when **all** of:

1. refinement is **monotone** across all four grids (converging, not oscillating);
2. the two observed orders agree, `|p_fine − p_coarse| ≤ 0.30` — the evidence that
   a *single* asymptotic rate governs the sequence, which is what makes
   Richardson extrapolation legitimate at all;
3. the two Richardson limits agree to **2 %** — i.e. adding the finest grid did
   not move the extrapolated answer. This is the operative "shown
   grid-converged" test;
4. `p_fine ∈ [0.3, 3.0]`.

Otherwise the point is **WITHHELD**.

**Why not simply "fine-grid change below 2 %".** That was the first form of this
gate and it is the wrong test here. The standoff is measured with a formally
**first-order** scheme on a **staircase** immersed body, and the quantity itself
is only a fraction of a body radius wide, so the fine-grid change is ≈ 5 % even
at `R/Δx = 80` and would need `R/Δx ≈ 300+` to reach 2 % — a 2-D run with ~4.4 M
cells per Mach point, which is not what four resolutions were meant to buy. The
criteria above are **stronger**, not weaker: a raw fine-grid change says nothing
about whether the sequence is in its asymptotic range, while order-and-limit
consistency across two independent triplets does, and it is what makes the
extrapolated value defensible. The large fine-grid change is not swept away — it
is reported as the GCI column, and the GCI is the honest numerical uncertainty on
the finest-grid number.

**Which value is gated, and why.** The gated quantity is the **Richardson limit**
`f_exact`, not the finest-grid value. The primary scheme is formally
**first-order** (see below), so the finest grid still carries a known `O(Δx)`
discretisation bias that the convergence study has just *quantified*; comparing
the biased value to a correlation would confound discretisation error with
correlation error. The finest-grid deviation and the GCI are printed in the same
table row so nothing is hidden — if the finest grid is outside the band while the
extrapolated limit is inside, the table says so explicitly.

---

## Numerics

| | |
|---|---|
| equations | compressible Euler, calorically perfect air (`γ = 1.4`, `R = 287.058`), `viscous = false` |
| flux (primary) | **HLLC, 1st-order Godunov** |
| flux (cross-checks) | Rusanov 1st-order; HLLC + MUSCL (minmod) — both at `R/Δx = 40` |
| time integration | SSP-RK3, CFL 0.4 |
| body | `cfd_ibm::Cylinder` + `GhostCellIbmPlugin` (sharp-interface ghost-cell IBM, `R = 1 m`) |
| inflow | `cfd_boundary::SupersonicInflow` at `x_lo` |
| other boundaries | `SupersonicOutflow` at `x_hi` and on both `y` faces; `SlipWall` on the 2-D span |
| domain | `x ∈ [−4R, 2R]`, `y ∈ [±3R]`, one cell of thickness `Δx` in `z` |
| freestream | `p∞ = 1000 Pa`, `T∞ = 250 K` (any perfect-gas state works — the correlation depends on Mach number alone) |

**Why 1st-order HLLC is the primary scheme.** It is the only inviscid
discretisation the repo's ghost-cell immersed boundary has a validated case for
(`examples/cylinder_drag_validation`, Schäfer–Turek DFG 2D-1). `MusclPlugin`'s
`compute_slopes_system` does **not** consult the solid mask: it builds limited
slopes in solid cells and across solid↔fluid faces from the mirrored ghost
states, so MUSCL-with-IBM is unvalidated machinery in this repo. It is run as a
cross-check, not as the claim.

**Why `z` is one cell of thickness `Δx`.** `cfl_system` sums
`(|w|+a)/Δz` into the spectral radius, so a *thin* 2-D span would crush the
timestep for no physical reason. Setting `Δz = Δx` keeps the 2-D run's `dt`
honest.

**Why the no-slip wall mirror is acceptable for an inviscid case.**
`GhostCellIbmPlugin` mirrors **all three** velocity components
(`u_ghost = 2u_wall − u_image`), i.e. a no-slip adiabatic wall. With
`viscous = false` there is no wall shear term, and at a solid↔fluid face the
direction-split Riemann problem has its normal velocity mirrored, so the contact
speed `u*_n → 0` and the tangential momentum flux `ρ u*_n u_t → 0`: the face
reduces to the slip-wall result up to `O(u*_n)`. No spurious inviscid boundary
layer is produced. This is an argument, not a measurement — a slip-mirror
cross-check is a listed follow-up.

---

## Carbuncle — the open gate this benchmark sits on top of

Rung **0.5** of the ladder is the carbuncle gate (Quirk's odd–even duct, the
M = 20 cylinder). **It is not closed in this repo.** HLLC is known to fail
Quirk's test and to grow a carbuncle on a hypersonic blunt-body shock (Quirk
1994; Pandolfi & D'Ambrosio 2001; Kitamura, Roe & Ismail 2009). A benchmark that
quietly time-averaged a carbuncling shock would report a number with no meaning,
so three diagnostics are computed for **every** case:

| diagnostic | definition | why |
|---|---|---|
| `ptp_rel` | peak-to-peak of `Δ(t)` over the trailing window, relative to its mean | an unsteady carbuncle never plateaus |
| `asym_cells` | `max |x_s(+y) − x_s(−y)| / Δx` over the stagnation rows and the three stations | a carbuncle breaks the `y → −y` symmetry |
| `rough_cells` | `max |x_s(j−1) − 2x_s(j) + x_s(j+1)| / Δx` over rows within 1 R of the stagnation line | a carbuncle buckles the front by `O(Δx)` row to row |

`asym_cells` keeps its fixed `0.5` cell threshold, and that is sound: the
locator's quantisation is *identical* on a row and its mirror, so this metric has
no quantisation floor to subtract.

`rough_cells` is different, and its threshold used to be wrong.

### The roughness threshold is measured, not estimated

The old threshold was `0.5` cell, justified as "an order of magnitude above the
locator's sub-cell quantisation noise", with the noise itself put at
`≈ Δx/R_c ≤ 0.03` cells. That estimate is the **geometry** of a smooth hyperbola
— the second difference of the curve itself — and it leaves out the thing that
actually sets the floor: `rough_cells` is a second difference of a *sub-cell
interpolated* position, so its noise floor is set by how precisely the
three-point parabola can place a discretely sampled front inside a cell. That
depends on how many cells the scheme spreads the shock over and on how fast the
front's sub-cell phase walks from row to row — both of which change with Mach
number and resolution. One hard-wired number cannot be right for all 30 cases,
and `0.5` turned out to be about **6×** the real floor at `R/Δx = 10`, where the
geometric estimate had put it at 17×.

So every case now **measures its own floor**, end to end, with no model of the
estimator at all:

1. fit the even quartic `x_fit(y) = c₀ + c₂y² + c₄y⁴` through the measured front
   over `|y| ≤ 1.5 R` by least squares. Even by construction, so it cannot absorb
   an asymmetry; stiff enough that it cannot follow a cell-to-cell buckle. This
   is the smooth reference, with this case's own standoff and curvature.
2. measure the **captured front thickness** on each row. For
   `ρ(x) = ρ_pre + Δρ/2 · (1 + tanh((x−x₀)/w))` the exact peak slope is
   `Δρ/(2w)`, so `w = Δρ / (2 max|∂ρ/∂x|)` — and both `Δρ` and the peak slope are
   read off that row's measured profile. `w/Δx` is reported as `w_cells_med`
   (median over the band); it comes out near **1.2 cells** for first-order HLLC.
3. build a **synthetic** density field: each row gets
   `ρ_pre + (ρ_post−ρ_pre)/2 · (1 + tanh((x − x_fit(y_j))/w_j))` from that row's
   own measured `ρ_pre`, `ρ_post` and `w_j`. This field is smooth in `y` by
   construction — its true front *is* `x_fit`.
4. run the **identical** `locate_gradient_max` over those synthetic rows, with
   the identical search window and the identical detection floor, and evaluate
   the **identical** `rough_cells` reduction on the result.

A perfect locator would return `x_fit` exactly, and step 4 would return the
quartic's own curvature term — reported separately as `geom_rough_cells`, and it
does come out at the ~0.03 cells the old estimate predicted. What the locator
actually returns is `quant_rough_cells`, and the gap between the two is the
sub-cell quantisation. The threshold is then

```
rough_tol_derived = carbuncle_rough_margin · quant_rough_cells + geom_rough_cells
```

with `carbuncle_rough_margin = 5`, and the discriminating number reported in
every table is **`rough_over_floor = rough_cells / quant_rough_cells`** — a
signal-to-noise ratio rather than a bare cell count. Five times the measured
floor is far above the locator's own noise and far below the `O(1)`-cell
row-to-row buckling a carbuncle produces, so a real carbuncle and a merely
marginal grid are now separable; against a single fixed `0.5` cell they were not.
Both terms, the ratio and the derived threshold are in `data/case_*.csv`,
`data/case_*.json` and `data/summary.md`, and
[`plots/roughness_floor.png`](plots/roughness_floor.png) plots the floor against
resolution next to the roughness actually measured.

A Mach point flagged on the finest grid is reported **WITHHELD**, never `PASS`.

---

## Running

```bash
python3 examples/bench_billig_standoff/sweep.py generate   # 30 per-case TOMLs
python3 examples/bench_billig_standoff/sweep.py start      # build + run, ONE Mac mini
python3 examples/bench_billig_standoff/sweep.py graph      # aggregate -> plots -> PASS/FAIL
python3 examples/bench_billig_standoff/sweep.py            # all three, in order
```

### One host, on purpose

`start` sends **all 30 cases to a single Mac mini** and `graph` **refuses to emit
a verdict** if the case rows disagree about which host they came from. That is
not fastidiousness. A grid-convergence ladder is a difference of differences: the
gate compares two independent Richardson extrapolations at the **2 %** level, and
nothing in that comparison bounds a last-bits libm or FMA-contraction difference
between two machines. The first run of this benchmark sharded Mach numbers across
`mini-1`/`mini-2` and then fell back to `elizabeth-hpc` when no Mac slot opened,
so its committed ladder mixed `aarch64-darwin` and `x86_64-linux` rows. Every CSV
and every JSON now carries `host` and `target` columns, and
[`data/summary.csv`](data/summary.csv) carries them too, so the claim is checkable
from the data rather than from this paragraph.

`--hosts` takes exactly one host; passing two is a usage error.

### Two phases, still one host

Within that one host the sweep runs as **two sequential `mac-run` jobs**:
`R/Δx = 10, 20, 40` (25 cases) 12-way, then `R/Δx = 80` (5 cases) 5-way. The
finest grid is 230 400 cells and ~150 MB resident per case; running five of those
alongside fifteen `R/Δx = 40` cases on one 12-core Mac mini is
memory-bandwidth-bound and the finest cases drop to **~4.5 steps/s** (measured on
`mini-2`, 2026-12-05), slow enough to hit their own wall cap without converging.
Run alone they roughly double that. Phases are not hosts: both run on the one
machine `graph` requires.

`graph` needs numpy + matplotlib, which on elizabeth-hpc live in `$BENCH_PYTHON`
(`~/.venvs/bench/bin/python3`) rather than the system python; it re-execs itself
there automatically.

A single case runs standalone against the documented template:

```bash
cargo run --release -p dev_field_efvm --bin bench_billig_standoff -- \
    examples/bench_billig_standoff/config.toml
```

### Outputs

| path | contents | tracked |
|---|---|---|
| `sweep/<tag>.toml` | generated per-case configs | no |
| `logs/<tag>.log` | per-case solver output | no |
| `data/case_<tag>.csv` | one reduced row per case | **yes** |
| `data/case_<tag>.json` | the same scalars as one self-describing JSON per case, so an interrupted sweep still leaves a durable record for every case that finished | **yes** |
| `data/shape_<tag>.csv` | `x_s(y)` front and captured thickness for every row | **yes** |
| `data/history_<tag>.csv` | `Δ/R(t)`, off-axis front positions, base pressure, whole-field residual, and the ptp/drift/osc triple | **yes** |
| `data/summary.csv` | per-Mach grid study + verdict, host-stamped | **yes** |
| `data/summary.md` | the same as markdown, pasted into [Results](#results) | **yes** |
| `data/crosschecks.csv` | scheme cross-checks at `R/Δx = 40` | **yes** |
| `plots/*.png` | the seven committed figures | **yes** |

---

## Results

**NO VERDICT. All five Mach points are `WITHHELD` because the sweep is
incomplete.** This section records a snapshot of a run that was still going when
it was written; it is committed so the harness's own output is on the record, not
because it is evidence about the solver.

What happened, exactly. The 30-case sweep was dispatched to the Mac minis first,
as the track requires (`sweep.py start --hosts mini-1,mini-2 --jobs 6`). Both
minis sat at **4/4 `mac-run` slots** with other fleet jobs for 20 minutes without
a slot opening, so the shards were cancelled and the sweep was re-dispatched to
the local queue instead:

```
qsub -N billig_sweep_local -q build -- cargo build --release --bin bench_billig_standoff \
    && python3 examples/bench_billig_standoff/sweep.py exec --jobs 12 --tags <all 30>
```

**Host for every number below: `elizabeth-hpc`, `x86_64-unknown-linux-gnu`,
release, 12-way.** Not a Mac. The `host` column in `data/case_*.csv` reads
`local` because `MAC_RUN_HOST` is unset off a Mac. Re-running the whole sweep on
one Mac mini is a tracked follow-up — a grid-convergence ladder must come from
one machine, and these rows are from a different one than the goal specifies.

Snapshot at the moment of writing — 8 of 30 cases returned, the `R/Δx = 40` cases
at roughly 4 700 steps and the `R/Δx = 80` cases at roughly 1 000:

```
    M    Billig      r=10      r=20      r=40      r=80   verdict   reason
    3    0.6485    0.9343        --        --        --   WITHHELD  missing grids [20, 40, 80]
    4    0.5168    0.7475    0.6601        --        --   WITHHELD  missing grids [40, 80]
    6    0.4395    0.6369    0.5532        --        --   WITHHELD  missing grids [40, 80]
    8    0.4152    0.6307        --        --        --   WITHHELD  missing grids [20, 40, 80]
   10    0.4045    0.6251    0.5011        --        --   WITHHELD  missing grids [40, 80]

VALIDATION: 0 PASS, 0 FAIL, 5 WITHHELD out of 5 Mach points
```

Two things this snapshot *does* establish, and one it does not.

- **The gate refuses to report a number it has not earned.** Every Mach point
  with an incomplete ladder is `WITHHELD`, not quietly compared on whatever grids
  happened to finish. That is the behaviour the design claims, exercised.
- **The coarse-grid standoff is strongly over-predicted and falling with
  refinement**, which is the expected signature of a first-order scheme on a
  staircase immersed body: at M = 6, `Δ/R` goes 0.6369 → 0.5532 against the
  correlation's 0.4395 (+44.9 % → +25.9 %). A first-order sequence halving its
  error per refinement would land near the correlation in the Richardson limit —
  **but that is a projection from two points, not a result**, and it is exactly
  what the four-grid gate exists to accept or reject. Do not quote it.
- It establishes **nothing** about whether this solver matches Billig. No row
  here may be cited as agreement or disagreement.

To finish: let `qsub` job `billig_sweep_local` drain (it writes `data/case_*.csv`
into this directory), then re-run

```bash
BENCH_PYTHON=~/.venvs/bench/bin/python3 ~/.venvs/bench/bin/python3 \
    examples/bench_billig_standoff/sweep.py graph
```

which overwrites `data/summary.csv`, `data/summary.md` and the five figures in
`plots/`, and paste the regenerated `data/summary.md` table in here.

<!-- RESULTS -->
regenerated by `sweep.py graph`
<!-- /RESULTS -->

---

## Where this is weak

Stated plainly, worst first.

1. **The reference is a correlation, not data — and not even a first-hand one.**
   Eq. (3) is Ambrosio & Wortman's (1962) least-squares fit to standoff
   measurements "from several sources", reprinted by Billig; this benchmark is
   therefore two steps removed from any shock photograph. Agreeing with it to 5 %
   proves agreement with a fit, not with a measurement, and the fit carries no
   published uncertainty: Billig claims only "close correspondence" (see
   [Provenance](#what-the-pass-band-is-justified-by)), and Ambrosio & Wortman's
   own paper could not be obtained here. Lobb (1964) and Nonaka (2000) hold
   actual measured standoff data and are the proper next reference.
2. **The pass band is bracketed by the paper, not quoted from it.** Billig states
   no numeric accuracy, so ±5 % is a judgement placed between his 0.9–1.5 %
   agreement with Hayes/Serbin and the 9.1 % excursion he calls "relatively
   unimportant" — see
   [What the pass band is justified by](#what-the-pass-band-is-justified-by).
   It is defensible and it is *not* the paper's own tolerance. A reviewer who
   wants a band with a published uncertainty behind it has to move to a data
   reference, not to a different reading of this one.
3. **Perfect gas, so there is no real-gas standoff reduction.** At the Mach
   numbers that matter for entry, vibrational excitation and dissociation raise
   the post-shock density and **shrink** the standoff substantially below the
   perfect-gas value — the Hornung (1972) / Wen & Hornung (1995) effect. Billig's
   correlation is itself a perfect-gas (cold-flow wind-tunnel) fit — Billig:
   the correlations "were based on tests made at relatively low temperature, it
   would be expected that the results would agree with theories for a perfect gas
   with γ = 1.4", and "real gas effects (lower effective γ) **reduce** the
   standoff distance and vertex radius of curvature" — so the comparison here is
   self-consistent, but **neither side is re-entry physics**. Billig also puts a
   scale on it: real-gas effects "will affect the shock-wave shape only at Mach
   numbers greater than about 8 and then not too significantly", which is why a
   perfect-gas M = 10 CFD run can legitimately be compared to this fit and a
   M = 10 *flight* standoff cannot.
   `Δ/R` from this benchmark must not be used as a re-entry standoff prediction.
   That is rung 3.2 (Lobb, Nonaka, Hornung/Wen) and needs a reacting EOS this
   repo does not have.
4. **Staircase immersed body.** The solid mask is set by cell-centroid
   inclusion, so the wall is represented at cell granularity and the ghost-cell
   mirror reconstructs the true surface only to `O(Δx)`. The standoff is
   therefore a **first-order-accurate** measurement of a quantity that is itself
   a fraction of a body radius: at `R/Δx = 10` the standoff spans only ~4–6
   cells. This is exactly why the four-grid study and the Richardson limit are
   not optional decoration here — the finest-grid value alone would be
   discretisation-dominated.
5. **The carbuncle gate upstream of this rung is open.** The diagnostics above
   detect and report contamination; they do not cure it. Any `WITHHELD` Mach
   point is a statement that this repo cannot yet measure a clean hypersonic bow
   shock at that condition, and the fix belongs in rung 0.5, not here.
   The roughness threshold is now derived from a measured floor rather than
   estimated (see
   [The roughness threshold is measured, not estimated](#the-roughness-threshold-is-measured-not-estimated)),
   which makes a real carbuncle separable from a marginal grid — but it is still
   a *detector*, and a detector with a 5× margin will not see a carbuncle that
   is only 2–3× the locator floor.
6. **The measured floor rests on one modelling step.** Steps 1–4 of the
   derivation use the real locator, the real search window and the real
   per-row `ρ_pre`, `ρ_post` and thickness — but the synthetic front's *shape*
   is a `tanh`, chosen because it makes `w` recoverable in closed form from the
   measured peak slope. A first-order HLLC shock is not exactly a `tanh`, and
   `w_cells_med ≈ 1.2` means the profile is sampled by about one cell, which is
   where a shape difference would matter most. What is measured is therefore the
   quantisation of *this* locator on a front with the measured thickness and
   jump, not on the measured profile itself. The number that would settle it is
   the one listed as a follow-up: the same derivation driven by a resampling of
   the solver's own profile.
7. **`drift_rel` cannot see a drift slower than its own window.** The
   `oscillatory` stop declares a limit cycle when the least-squares trend
   through a 60-sample window stays under `2 × 10⁻⁴` for 120 consecutive
   samples — 3 000 steps. A genuine settling transient with a time constant much
   longer than that would be misread as a limit cycle. It would be reported
   `UNSTEADY`, which is conservative (never a false `PASS`), but it would be
   reported for the wrong reason. The `resid_rho` channel is the independent
   check and is plotted beside it precisely so a reader can see which it was.
8. **The base-pressure channel is a region average, not a surface integral.**
   `p_base` is the mean pressure over fluid cells in `x ∈ (R, 1.25 R]`,
   `|y| ≤ 0.5 R` — a cheap probe of the near wake, chosen because it is the one
   subsonic region in the flow and therefore the only candidate carrier of a slow
   global mode. It is not a base-drag measurement, it is not grid-independent
   (the cell set changes with resolution), and nothing in this benchmark gates
   it. It is diagnostic evidence for the steadiness question and nothing more.
9. **Transverse and downstream boundaries are zero-gradient.**
   `SupersonicOutflow` on both `y` faces at `±3 R` is a pragmatic choice; the bow
   shock crosses them obliquely and some reflection is possible. The three
   comparison stations are at `|y| ≤ 1.5 R`, well inside, but the far-field shape
   beyond `|y| ≈ 2 R` in the committed shape plot should not be read as
   converged. The downstream boundary at `x = 2 R` is only `1 R` behind the
   cylinder base, where the near wake is subsonic; nothing in this benchmark
   measures the wake, and the forebody is supersonic so it cannot be fed from
   there, but the base region in the committed fields is not a result.
10. **At M = 8 and M = 10 the shock-*shape* comparison leaves the figure Billig
    drew.** His cylinder shape plot (Fig. 2) covers M = 1.8, 2.7, 4 and 6 only.
    The standoff fit's supporting data reach M = 12.3, so the Δ/R gate is inside
    the envelope at every sweep Mach number, but the station-by-station shape
    residuals at M = 8 and 10 are compared against an extrapolation of Eqs. (1)
    and (5) beyond where the author plotted them. Those two rows are labelled in
    the shape table and must not be cited as "matches Billig's measured shape".
11. **Two dimensions only, and one body shape.** This is a cylinder (planar) case.
    The sphere (axisymmetric) half of Billig's note is not exercised at all, and
    this repo has no axisymmetric solver path.
12. **Inviscid, so nothing here tests wall heat flux or skin friction** — the
    quantities that actually matter for a heat shield. That is rung 2 (Fay–Riddell,
    Wieting) and is untouched by this benchmark.
13. **One freestream state.** `p∞`/`T∞` are fixed; only the Mach number varies.
    The correlation is a function of Mach number alone, so this is consistent, but
    it means nothing here tests Reynolds- or temperature-dependent behaviour.

## License

MIT OR Apache-2.0
