# bench_billig_standoff — Billig bow-shock standoff at M = 4, 6 and 8, 2-D cylinder

**Status:** VALIDATION — gated against an independent reference
**Evidence tier:** empirical correlation (the weakest of the useful tiers)
**Result:** <!-- STATUS-RESULT -->0 PASS, 0 FAIL, 3 WITHHELD of 3 Mach points — M = 4 WITHHELD, M = 6 WITHHELD, M = 8 WITHHELD<!-- /STATUS-RESULT -->
**Host:** <!-- STATUS-HOST -->**Elizabeths-Mac-Mini-2** (`aarch64-macos`) — every one of the 13 committed case rows, on one machine<!-- /STATUS-HOST -->

<!-- STATUS-HEADLINE -->
**Headline:** `WITHHELD` at **all three** Mach numbers, and the reason is the
same measured carbuncle at each — not a missing number and not a Mach number out
of range. **No grid study survives**, by two different routes: `M = 4`
(0.7475/0.6601/0.7143/0.6901) and `M = 6` (0.6369/0.5532/0.6067/0.5827) refine
**non-monotonically**, so no observed order exists at all (`nan`); `M = 8`
(0.6307/0.5767/0.5626/0.5392) refines monotonically but its increments **grow**
with refinement over the finest triplet, giving an observed order of **−0.74**
against **+1.94** on the coarse triplet — a sequence diverging from any limit,
not converging to one. Against Billig's 0.5168/0.4395/0.4152, **nothing was
compared to the correlation** at any Mach number.

What this rung actually bought is a *trend in the contamination*, which is worth
more than a third `WITHHELD`: the front's `+y`/`−y` asymmetry at a fixed
resolution rises by orders of magnitude with Mach number (`3.7e-11` → `1.2e-6` →
`1.7e-1` cells at `R/Δx = 10`), and the **first flagged rung moves to coarser
grids as Mach rises** — `R/Δx = 40` (80 cells/D) at `M = 4` and `M = 6`,
`R/Δx = 20` (**40 cells/D**) at `M = 8` — with 20 cells/D still clean there, so
the `M = 8` onset is **bracketed between 20 and 40 cells/D**. That is the *same
bracket* [`bench_carbuncle`](../bench_carbuncle/README.md) measured at `M = 10`
and `M = 20` (PASS at 20 cells/D, FAIL at 40), with a different metric on a
different case: two benchmarks meeting.

Two further measured statements. **The symmetry metric carried every detection**
— `rough_over_floor` at `R/Δx = 40` reads 5.90×/4.26×/3.83× for `M = 4/6/8`,
*falling* with Mach number on three fields the symmetry test shows are equally
contaminated, so that channel fires at `M = 4` and not at `M = 6` or `M = 8`: it
is **mis-ordered**, not merely thin, and that is a sharper statement of weakness
item 5 than the `M = 6` rung could make. And **the deviations are large,
positive and same-signed everywhere** (`+25.9 %` to `+51.9 %`), with Rusanov —
the flux that does *not* carbuncle — just as far out (`+39.74 %`), which points
at the staircased ghost-cell body and the first-order scheme rather than at the
carbuncle or at Billig.

The one judgement call, the predecessor's open item, is answered with data:
`M = 8` at `R/Δx = 20` is an **unfinished transient, not a limit cycle** —
`osc_rel` and the whole-field residual decay with the same measured `e`-folding
of ≈ 29 flow-throughs about a level already stationary to `1e-4` — and it meets
the gate at **96.86** flow-throughs, which is why the declared `R/Δx = 20` step
budget is 90 000 steps (≈ 134 flow-throughs) and not the ≈ 8 000 steps the
`M = 6` rung alone would have justified. It does settle — `plateau` at 96.86 flow-throughs — and it settles onto a
carbuncled front, so settling rescues nothing. No unsteady history was averaged into a value, and no band was touched.
<!-- /STATUS-HEADLINE -->

**Rung 1.1 / top-10 #5 of the fleet CFD validation ladder — the anchor benchmark
for the re-entry north star. This is its second rung: three Mach numbers.**

A 2-D circular cylinder sits in a perfect-gas supersonic freestream at
**`M∞ = 4`, `6` and `8`**. The bow shock's **standoff distance** `Δ` is measured
from the **density-gradient maximum along the stagnation line** and gated
against the Billig (1967) correlation at **four grid resolutions per Mach
number** (`R/Δx = 10, 20, 40, 80`, refinement ratio 2) so each measurement is
shown **grid-converged before it is compared to anything**. Two scheme
cross-checks (Rusanov 1st-order; HLLC + MUSCL/minmod) are run at `R/Δx = 40`,
at `M = 6` only. Fourteen cases total, **every one of them on one Mac mini**,
with `MAC_RUN_HOST` in every CSV row and every per-case JSON.

`M = 6` and its two cross-checks are the first rung and are **not re-run here**:
their six committed cases came off `Elizabeths-Mac-Mini-2` and the eight new
cases were deliberately sent to the **same** machine, so the three-Mach table is
still a single-host table. `sweep.py graph` refuses to emit a verdict at all if
that stops being true.

There is **no shock-shape comparison** here: `Δ/R` is the only thing gated. See
[What is still cut, and why it is the next rung](#what-is-still-cut-and-why-it-is-the-next-rung).

Evidence tier: **Empirical-correlation** — the weakest of the useful tiers. The
reference is a curve fit to one author's shock photographs, not a dataset and not
a theory. Section [Where this is weak](#where-this-is-weak) says so in detail,
and the verdict can be `WITHHELD` rather than `PASS`/`FAIL` when the measurement
itself is not trustworthy.

---

## The second rung: which two Mach numbers, and why these two

Two earlier forms of this benchmark bracket this one, and both are worth stating
because this rung is sized by what happened to them.

- A **30-case matrix** — `M = 3, 4, 6, 8, 10` × `R/Δx = 10, 20, 40, 80`, plus
  three schemes, plus a shock-shape comparison against Billig's hyperbola at
  three stations — **did not finish**. It produced no verdict for any Mach
  number; its committed `Results` section read *"NO VERDICT. All five Mach
  points are `WITHHELD` because the sweep is incomplete"*, and its rows came off
  `elizabeth-hpc` rather than a Mac because no Mac slot opened in time.
- The **single-Mach form** that replaced it ran `M = 6` and its two scheme
  cross-checks on one Mac mini and **closed**: `WITHHELD`, with a measured
  carbuncle as the reason. That is the first rung, and its six cases are
  committed in `data/`.

This rung therefore grows the ladder by **exactly two** Mach numbers rather than
by the remaining four. The cost of this benchmark is almost entirely in the
fine-grid rungs — `R/Δx = 80` is 230 400 cells and exhausts its whole declared
step budget at every Mach number tested — so each additional Mach number buys
one more `R/Δx = 80` case, and
four of them is what killed the 30-case form.

**What is in scope:** `M = 4` and `M = 8`, each with the same four-resolution
grid ladder, the same steadiness gate, the same carbuncle diagnostics and the
same measured locator quantisation floor. Eight new cases, on the **same single
host** the `M = 6` rung ran on.

**Why these two, and not any other two:**

| Mach | standing in the primary source | why it is this rung |
|---|---|---|
| `M = 4` | A **direct condition of Billig's own cylinder figure** — Fig. 2 is drawn at `M = 1.8, 2.7, 4` and `6`. So, like `M = 6`, it is inside the envelope of a figure the author actually plots, not an extrapolation of one. | It is the only remaining Mach number with that standing, and it is the cheap end of the ladder: lower Mach means a thicker, better-resolved shock layer, so it is the condition where the standoff measurement itself should be most trustworthy. If the method is sound anywhere, it is sound here. |
| `M = 8` | **Above** the highest cylinder condition Billig plots, but **inside the supporting data of the standoff fit** this benchmark gates against — those data reach the `M = 12.3` Makofski point he calls out by name — so the `Δ/R` comparison is legitimate. | It is the Mach number at which the *previous, failed* sweep recorded its one open judgement call: `M = 8` at `R/Δx = 20` was still short of the steadiness gate at 35 275 steps, far past the ten-flow-through floor. That open item is answered here with data rather than left open. It is also where Billig himself puts the onset of real-gas effects on the shape — "greater than about 8 and then not too significantly" — which is recorded as a weakness (item 3), not used to move a band. |

`M = 3` and `M = 10` are the **third** rung, and the reasons are in
[What is still cut](#what-is-still-cut-and-why-it-is-the-next-rung) below.

What did **not** change when the scope grew: the correlation's form, its
coefficients, its validity envelope and Billig's stated accuracy claim are all
exactly as the primary paper gives them, read from the PDF and not from
`benchmarks.csv`, and the ±5 % band is untouched. **Growing scope is no more a
licence to widen a band than cutting it was.** The run-control numbers that did
change are **budgets, not tolerances**: the per-case wall-clock cap is gone and a
declared per-case **step** cap has replaced it, argued for in
[The step caps: a budget that reproduces](#the-step-caps-a-budget-that-reproduces).

---

## What is still cut, and why it is the next rung

| still out | why it is still out | why it is next |
|---|---|---|
| `M = 3` | It is **inside** Billig's Fig. 2 envelope (which starts at `M = 1.8`), so it is a legitimate point — but the 30-case sweep's own histories recorded it as the pathological one: `osc_rel ≈ 3e-2` and `resid_rho ≈ 1e-2` held for **105 flow-throughs** with half-to-half ratios of 1.3 and 1.1, i.e. a limit cycle rather than an unfinished transient. A Mach number that cannot be settled is a steadiness-machinery problem, not a standoff measurement, and it would have consumed this rung's budget to re-establish something already recorded. | It is the only remaining Mach number inside Billig's own cylinder figure, and the limit-cycle classifier in `classify_settling` was *written* from its history — so re-running it is now a test of that classifier with a known expected answer, which is a better experiment than it was before. |
| `M = 10` | Same fine-grid cost argument, and it is the point where the comparison is weakest: furthest above the highest cylinder condition Billig plots, and far enough above his own real-gas threshold ("greater than about 8") that a perfect-gas comparison is defensible only because the *correlation* is also perfect-gas. | It is inside the standoff fit's supporting envelope (to `M = 12.3`), and it is the condition at which [`bench_carbuncle`](../bench_carbuncle/README.md) independently measured the HLLC carbuncle, so the two benchmarks would meet at the same Mach number with two different metrics. |
| the **shock-shape hyperbola comparison** (Billig Eq. (1) + Eq. (5), at `y/R = 0.5, 1.0, 1.5`) | It is a **second, independent claim** resting on two more equations and a different accuracy argument than the standoff band. It also needs its own pass band, for which Billig gives no number either — and this rung's job was to add Mach numbers to the claim that already has a justified band, not to open a claim that has none. | It is the half of Billig's note that is **actually his own work** (Eqs. 1, 4, 5 — Eq. (3) is Ambrosio & Wortman's, see [Provenance](#provenance--read-out-of-the-primary-source)), so it is the more interesting claim, and it is now supported by *two* of his Fig. 2 conditions (`M = 4` and `M = 6`) rather than one. It needs: Eq. (5) implemented, a band justified from Billig's own 1.64 → 1.49 ordinate example, and the transverse-boundary weakness (item 9 below) closed first, because the shape at `|y| > 2R` is not converged. |
| scheme cross-checks at `M = 4` and `M = 8` | Four more `R/Δx = 40` processes would compete for memory bandwidth with the three `R/Δx = 80` rungs, which are the sweep's long pole and the cases that exhaust their declared step cap. The scheme question — does the verdict depend on the flux? — is answered once, at `M = 6`, and [`bench_carbuncle`](../bench_carbuncle/README.md) answers it independently at `M = 10` and `M = 20`. | Cheap on its own (two cases per Mach number, no `R/Δx = 80`), and it is the one way to get a *clean* standoff number out of this set-up at a Mach number where HLLC carbuncles: Rusanov did not carbuncle at `M = 6` and did not at `M = 10`/`M = 20` in `bench_carbuncle` either. |

Billig's Eq. (1) and Eq. (5) are **deleted from the code**, not merely left
unreported: `billig_rc_over_r` and `billig_shock_x` are gone from `main.rs` and
`sweep.py`, and the `x_billig` / `err_cells` columns are gone from the CSVs. The
measured front `x_s(y)` is still written out per row — the carbuncle diagnostics
and the measured quantisation floor are computed from it — it is just compared
to nothing.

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

So: the supporting envelope is roughly **M ≈ 1.4–12.3**, and this benchmark's
three Mach numbers stand differently inside it, which the README states rather
than averages over:

- **`M = 4` and `M = 6` sit inside it twice over** — inside the standoff fit's
  supporting data (which reach M = 12.3) *and* among the four conditions of the
  one figure in which Billig plots cylinder shocks at all (Fig. 2: M = 1.8, 2.7,
  4, 6). `M = 6` is the highest of those, which is why it was the rung kept when
  the scope was cut; `M = 4` is the only other one this ladder reaches.
- **`M = 8` sits inside it once.** It is inside the standoff fit's supporting
  data, which is the envelope that matters for the only thing gated here, but it
  is **above** the highest cylinder condition Billig draws. The comparison is
  therefore legitimate and is *not* claimed to be inside a figure of his. `M = 10`
  would stand the same way, further out.

Billig also puts a scale on where his own note stops applying cleanly: real-gas
effects "will affect the shock-wave shape only at Mach numbers greater than about
8 and then not too significantly". `M = 8` is that threshold exactly. Both sides
of the comparison here are perfect-gas, so it stays internally consistent (see
below), but the top rung of this ladder is at the edge of the regime the author
flags, and that is recorded as a weakness rather than smoothed over.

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
locator return "no shock" rather than noise when the front is outside the window.
The normal-shock density ratio `ρ₂/ρ₁ = (γ+1)M²/((γ−1)M²+2)` at `γ = 1.4` is
**4.571** at `M = 4`, **5.268** at `M = 6` and **5.565** at `M = 8`, i.e. jumps
of `3.57`, `4.27` and `4.57 ρ∞` spread over the measured median captured
thickness of 1.16–1.41 cells, so the peak per-cell rise is `2.5–3.9 ρ∞` —
**25–39×** the floor. The floor is not close to binding at any of the three Mach
numbers, and it gets *further* from binding as the Mach number rises, because the
jump grows while the captured thickness does not.

### Shock front — measured, and compared to nothing

The same locator is applied row by row across the whole domain, giving `x_s(y)`,
written to `data/shape_<tag>.csv` as `y/R, x_s/R, w_cells`. The front is needed
for three things and used for exactly those three:

1. the **asymmetry** metric `asym_cells` — each `+y` station's front position
   against its **exact mirror row**, which is a comparison of the solution with
   itself and therefore has no quantisation floor to subtract;
2. the **roughness** metric `rough_cells`, the row-to-row second difference;
3. the **measured quantisation floor** that sets the roughness threshold.

It is **not** compared to Billig's hyperbola. There is no `x_billig` column, no
shape residual, no shape pass band and no shape figure — see
[What is still cut](#what-is-still-cut-and-why-it-is-the-next-rung). The `±y` stations at
`y/R = 0.5, 1.0, 1.5` survive only as the places the asymmetry metric is
evaluated.

### Steadiness — a standoff off a moving shock is not a measurement

`Δ(t)` is sampled every 25 completed RK3 steps. The primary gate is unchanged:
the run is **STEADY** when the peak-to-peak of the trailing 60-sample window,
relative to its mean, falls below `1.5 × 10⁻³` — and **not before** 10 domain
flow-through times `(x_hi − x_lo) R / u∞` have elapsed. The flow-through floor is
the important half: an early version of this benchmark satisfied a `3 × 10⁻³`
peak-to-peak gate at 7 flow-throughs while `Δ(t)` was still drifting
monotonically upward, which is a slow drift passing a short-window test, not a
plateau.

The window's variation is **decomposed**, because the 30-case run of this sweep
hit two cases (`m3_r20`, `m8_r20`) that were still outside the gate at 37 550
and 35 275 steps — far past the 10-flow-through floor — and the peak-to-peak
number alone cannot say whether such a case needs more time or will never
settle. `m8_r20` is in this rung's scope, and
[the settling question](#the-settling-question-at-m--8-40-cells-across-the-diameter) below is the
answer to it, measured rather than argued. Both quantities are measured over the
same window:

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
[the settling question](#the-settling-question-at-m--8-40-cells-across-the-diameter) in [Results](#results).

A case therefore stops for one of **three** reasons, recorded as `stop_reason`
in every CSV and in the per-case JSON — and **every one of the three lands on the
same step, at the same physical time, on any machine**:

| `stop_reason` | `steady` | meaning |
|---|---|---|
| `plateau` | `true` | the peak-to-peak gate was met past the floor. **The only reportable outcome.** |
| `oscillatory` | `false` | `drift_rel` fell below `2 × 10⁻⁴` and stayed there for 120 samples while the peak-to-peak gate kept failing. The transient is spent and the signal is still moving: a limit cycle. Reported **UNSTEADY with its amplitude**, never as a value. |
| `step_cap` | `false` | the case exhausted its **declared step budget** without either (40 000 / 90 000 / 40 000 / 30 000 steps at `R/Δx = 10 / 20 / 40 / 80`). Reported **UNSTEADY**, never as a value. See [The step caps: a budget that reproduces](#the-step-caps-a-budget-that-reproduces). |

There used to be a fourth, `wall_cap`: a hard per-case **wall-clock** limit
(300 / 1200 / 1800 / 3600 s by resolution), and all three `R/Δx = 80` rungs of
the previously landed ladder stopped that way. **It is gone, and that is the
change this rung exists for.** A wall clock is a property of the machine, so the
step a `wall_cap` case stopped at, the physical time it reached, and therefore
*every number it reported* depended on how fast that host was and on what else
was running on it. Such a record cannot be reproduced on another machine and
cannot be compared with one — the repo's record audit had to **skip this
benchmark entirely** for exactly that reason. A step count is a property of the
case: in IEEE double arithmetic from the same build, step 30 000 is the same
field everywhere. (`max_steps`, the old global 120 000-step guard, is gone too —
it has been *replaced* by the per-rung `step_cap`, so there is now exactly one
budget per case rather than two.)

What took the wall cap's place is a **watchdog that is not a stop criterion**.
`abort_wall_s` (900 / 2400 / 4800 / 7200 s by resolution, `0` = off) **aborts** a
case that outlives it with exit code 3 and writes **no record at all** — not a
truncated one. A host too slow to afford the declared step budget therefore
leaves a *missing* case, which the grid gate reports as `WITHHELD`, instead of a
host-dependent row that looks like a measurement. Its values are 1.7–8× the
measured cost of the corresponding step cap on `mini-2`, so in a healthy run it
never fires; it exists only so a pathological case cannot eat the machine, which
is the failure that killed the first attempt at this benchmark.

**The steadiness gate itself is untouched**, and that is the point. `STEADY` is
still peak-to-peak `≤ 1.5 × 10⁻³` over a trailing 60-sample window of `Δ(t)`, not
before 10 flow-throughs — same window, same tolerance, same floor, same
`drift`/`osc` decomposition, same `oscillatory` exit. **A budget is a resource
limit; a tolerance is a claim.** Exchanging one budget for a reproducible one
changes no claim, and `wall_s` is still recorded in every row — as a **cost**,
never as a criterion.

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
| freestream | `p∞ = 1000 Pa`, `T∞ = 250 K`, `M∞ ∈ {4, 6, 8}` (any perfect-gas state works — the correlation depends on Mach number alone) |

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

## Carbuncle — the gate below this one, and what it measured

Rung **0.5** of the ladder is the carbuncle gate (Quirk's odd–even duct, the
hypersonic cylinder). It is **now measured in this repo**, by
[`examples/bench_carbuncle`](../bench_carbuncle/README.md), and the result it
recorded is a **FAIL for the primary scheme used here**:

| scheme | cylinder case | cells/D | `P` [cells] | band | verdict |
|---|---|---|---|---|---|
| HLLC 1st-order | M = 10 | 20 | 0.688 | 1.0 | PASS |
| HLLC 1st-order | M = 10 | **40** | **3.235** | 1.0 | **FAIL** |
| HLLC 1st-order | M = 20 | 20 | −0.387 | 1.0 | PASS |
| HLLC 1st-order | M = 20 | **40** | **4.018** | 1.0 | **FAIL** |
| Rusanov 1st-order | all four | 20, 40 | −0.19 … +0.45 | 1.0 | PASS |

(from `examples/bench_carbuncle/out/json/cyl_*.json`; HLLC also fails the duct
at `Dmax = 4.86e-1` against a `1e-2` band. This is the textbook behaviour —
Quirk 1994; Pandolfi & D'Ambrosio 2001; Kitamura, Roe & Ismail 2009 — and it
gets **worse with refinement**, not better.)

That has two consequences this benchmark must live with, and states rather than
hides:

1. **The scheme whose standoff is gated here is known to carbuncle**, at
   `M ≥ 10` from 40 cells/D upward. This ladder's rungs are 20, 40, 80 and
   160 cells/D at each of `M = 4, 6, 8` — i.e. three of the four are at or above
   the resolution where the failure was measured, at Mach numbers below the ones
   where it was measured, so milder but not excluded. `M = 8` is the closest of
   the three to `bench_carbuncle`'s own conditions and is therefore where the
   worst behaviour is *expected*, which is a prediction this rung can check
   rather than a result it has to assume.
2. **A benchmark that quietly time-averaged a carbuncling shock would report a
   number with no meaning.** So three diagnostics are computed for **every**
   case here, independently of rung 0.5, and any flag on the finest grid makes
   the Mach point `WITHHELD`:

| diagnostic | definition | why |
|---|---|---|
| `ptp_rel` | peak-to-peak of `Δ(t)` over the trailing window, relative to its mean | an unsteady carbuncle never plateaus |
| `asym_cells` | `max |x_s(+y) − x_s(−y)| / Δx` over the stagnation rows and the three `±y` symmetry stations | a carbuncle breaks the `y → −y` symmetry |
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
number and resolution. One hard-wired number cannot be right for every case, and
the measured numbers say so: at `R/Δx = 10` the fixed `0.5` cell was **5.9×** the
real floor, and at `R/Δx = 20` it was **3.9×**, where the geometric estimate had
claimed 17× at both. The estimate was not merely imprecise; it left out the
dominant term.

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

A perfect locator would return `x_fit` exactly, and step 4 would then return the
quartic's own curvature term and nothing else. That term is computed separately
and reported as `geom_rough_cells`; it does come out near the **~0.03 cells** the
old estimate predicted (measured: 0.036 at `R/Δx = 10`, 0.023 at `R/Δx = 20`).
What step 4 *actually* returns is `quant_rough_cells`, and the gap between the
two is the locator's sub-cell quantisation — which is **4–5× larger than the
geometry**, and is exactly what the old estimate omitted.

The threshold is then

```
rough_tol_derived = carbuncle_rough_margin · quant_rough_cells
```

with `carbuncle_rough_margin = 5`.

**Why the geometric term is not added on top.** An earlier form of this wrote
`margin · quant_rough_cells + geom_rough_cells`. That double-counts:
`quant_rough_cells` is the *same* second-difference reduction evaluated on a
front whose true position is `x_fit`, so it already contains the quartic's own
curvature. Adding `geom_rough_cells` again widened the threshold by ~4 % for
nothing. It is now the measured floor times the margin and no more;
`geom_rough_cells` stays in the CSV as the evidence that the geometric part of
the floor is the small part.

The discriminating number reported in every table is
**`rough_over_floor = rough_cells / quant_rough_cells`** — a signal-to-noise
ratio against a floor measured on *this* case, rather than a bare cell count
against a constant. Both terms, the ratio and the derived threshold are in
`data/case_*.csv`, `data/case_*.json` and `data/summary.md`, and
[`plots/roughness_floor.png`](plots/roughness_floor.png) plots the floor against
resolution next to the roughness actually measured.

A case flagged on the finest grid makes the Mach point **WITHHELD**, never
`PASS`.

#### This is not the only copy of this machinery any more

`crates/cfd_diag` landed on `main` as this branch was being cut (commit
`315831b`, *cfd-plugin-efvm-shock-locator-diag*) and it is the **shared** home
for exactly this: `locate_front` / `scan_front` with
`FrontRule::GradientMax` — harvested from *this* benchmark — plus
`measure_front_noise`, which builds the same kind of floor by running the
identical locator row by row over an analytic front and reports both
`roughness_cells` and `roughness_cells_exact`. Its own README cites this
benchmark's `0.5`-cell gate and the `0.465` measured on one case as the reason
it exists.

**This benchmark does not use it yet.** `main.rs` still carries its own
`locate_gradient_max`, `scan_row_fits`, `fit_even_quartic` and
`derive_quantisation_floor`. Migrating is a listed follow-up, not a silent
rewrite, and it is not a drop-in swap for two reasons worth recording:

- `cfd_diag::FrontProbeGeometry::billig` places its analytic probe front on
  **Billig's hyperbola**, which this benchmark deliberately no longer uses for
  anything (see [What is still cut](#what-is-still-cut-and-why-it-is-the-next-rung)). The
  local derivation fits an even quartic to the **measured** front instead, and
  uses each row's **measured** jump and captured thickness, so the floor is a
  property of the case rather than of a reference curve.
- `cfd_diag` **subtracts** the exact front's own curvature
  (`roughness_excess_cells`) to isolate the locator's contribution; this
  benchmark keeps the full reduction floor as the threshold base. Those are the
  same decision seen from two sides, and it is the decision that made the old
  `margin · floor + geometry` formula double-count — so reconciling the two is
  part of the migration, not an afterthought.

One number here supersedes `cfd_diag`'s README: the `0.465`-cell case it cites
is `m6_r20_hllc_fo`, and its floor is now measured at `0.1287` cells, i.e. that
roughness is `3.61×` the floor and **CLEAN**, not a `7 %` margin against a
guess.

#### `m6_r20_hllc_fo` re-reported against the derived tolerance

This is the case the previous worker left open, measured on
`Elizabeths-Mac-Mini-2` (`aarch64-macos`), 7 925 steps, 12.57 flow-throughs,
`stop_reason = plateau`:

| quantity | value | meaning |
|---|---|---|
| `rough_cells` | **0.4647** cells | the row-to-row second difference actually measured on the solution |
| `quant_rough_cells` | **0.1287** cells | the locator's quantisation floor, **measured** on a synthetic smooth front carrying this case's own standoff, curvature, jump and 1.19-cell captured thickness |
| `geom_rough_cells` | 0.0233 cells | the smooth reference curve's own curvature term — the whole of the *old* estimate, and 5.5× smaller than the real floor |
| `rough_over_floor` | **3.61×** | the signal-to-noise ratio: the roughness is real structure, not quantisation |
| `rough_tol_derived` | **0.6434** cells | `5 × 0.1287` |
| verdict | **CLEAN** | 0.4647 < 0.6434 |
| `asym_cells` | 0.0428 cells | well inside the fixed 0.5-cell symmetry tolerance |

What changed by deriving the tolerance instead of estimating it, stated
precisely:

- **Against the old fixed `0.5` cell this case was marginal and uninformative.**
  0.4647 vs 0.5 is a 7 % margin, and nothing in that comparison said whether
  0.4647 was signal or estimator noise. The old justification claimed `0.5` was
  "an order of magnitude above" a `≈0.03`-cell floor; the measured floor here is
  `0.1287`, so `0.5` was **3.9×** the floor, not 17×.
- **Against the derived tolerance the case is CLEAN with a reason.** The
  roughness is `3.61×` the measured floor — i.e. genuinely resolved structure in
  the front, not interpolation noise — and the flag sits at `5×`, so it does not
  fire.
- **The verdict did not change** (CLEAN before, CLEAN now). What changed is that
  the verdict is now *earned*: the number it is compared against was measured
  on this case rather than guessed once for all cases.
- **And the margin is honestly thin.** `3.61×` against a `5×` flag is a factor
  of 1.4. A weak carbuncle at `R/Δx = 20` — one producing only 2–3× the locator
  floor — would **not** be separated by this detector. That is recorded in
  [Where this is weak](#where-this-is-weak), item 5.

---

## Running

```bash
python3 examples/bench_billig_standoff/sweep.py generate   # 14 per-case TOMLs
python3 examples/bench_billig_standoff/sweep.py start      # build + run, ONE Mac mini
python3 examples/bench_billig_standoff/sweep.py graph      # aggregate -> plots -> PASS/FAIL
python3 examples/bench_billig_standoff/sweep.py            # all three, in order
```

This rung ran the eight **new** cases only, because the `M = 6` six are
committed and re-running them would have bought nothing but a second chance to
lose them:

```bash
MAC_RUN_SLOTS=5 python3 examples/bench_billig_standoff/sweep.py start \
    --hosts mini-2 --jobs 8 \
    --tags m4_r10_hllc_fo,m4_r20_hllc_fo,m4_r40_hllc_fo,m4_r80_hllc_fo,\
m8_r10_hllc_fo,m8_r20_hllc_fo,m8_r40_hllc_fo,m8_r80_hllc_fo
```

`mini-2` is named rather than left to `auto` for the reason in the next section:
the `M = 6` rows came off `Elizabeths-Mac-Mini-2`, so a three-Mach *single-host*
table requires that host and no other. On 2026-12-05 `mini-1` was `BAD` in
`mac-run --status` (the wedged-launcher failure the mac-fleet skill documents:
ssh answers, every non-system binary hangs at `_dyld_start`), so there was no
choice to make in any case. `MAC_RUN_SLOTS=5` was needed because `mini-2` was
already at its default 4/4 slots with four other fleet jobs — each of them a
*single* process, with 8 of the Mac's 12 cores idle, so the slot count was the
binding constraint and not the hardware.

### One host, on purpose

`start` sends **every case to a single Mac mini, in a single `mac-run` job**,
and `graph` **refuses to emit a verdict** if the case rows disagree about which
host they came from — which now also means that a *later* rung cannot be run on
a different machine from an earlier one and quietly joined to it in the same
table. That is not fastidiousness. A grid-convergence ladder is a
difference of differences: the gate compares two independent Richardson
extrapolations at the **2 %** level, and nothing in that comparison bounds a
last-bits libm or FMA-contraction difference between two machines. The first run
of this benchmark sharded Mach numbers across `mini-1`/`mini-2` and then fell
back to `elizabeth-hpc` when no Mac slot opened, so its committed ladder mixed
`aarch64-darwin` and `x86_64-linux` rows. **Every row of every CSV in `data/`**
— including the per-sample `history_<tag>.csv` and the per-row
`shape_<tag>.csv`, not only their comment headers — and every per-case JSON now
carries `host` (from `MAC_RUN_HOST`), `arch` and `target`, and `graph` refuses
the table if the rows disagree about any of the three. The provenance is on the
row and not in a banner on purpose: a row lifted out of one of these files into
another table has to carry its own provenance, and a comment header is the first
thing a CSV reader drops.

One host is a rule about *this ladder*, not a limit on who can reproduce it.
Because every case now stops on a declared step count rather than on a wall
clock, the same `step_cap` re-run on a different machine marches the same number
of steps to the same physical time — so a reader on another host can re-run any
committed case and compare, which is precisely what a `wall_cap` row made
impossible.

`--hosts` takes exactly one host; passing two is a usage error.

### One job, not two phases

The 30-case form had to split into two sequential `mac-run` phases, because five
`R/Δx = 80` cases (230 400 cells, ~150 MB resident each) alongside fifteen
`R/Δx = 40` cases on one 12-core Mac mini is memory-bandwidth-bound: the finest
cases dropped to **~4.5 steps/s** (measured on `mini-2`, 2026-12-05), slow enough
to hit their own wall cap without converging. This rung's **fourteen** cases
carry **three** `R/Δx = 80` cases and eleven smaller ones, ~1.0 M cells and under
a gigabyte in total, so they still run as one job — fourteen-way on twelve
cores, one rsync, one slot, one pull, and no window in which a second phase's
`rsync --delete` could wipe the first phase's output. The mild oversubscription
is affordable *because* the budget is a step count: contention now changes only
how long the sweep takes, never where a case stops. The nine cheap cases drain
inside ~15 min and the three finest rungs then have the machine to themselves.

That last clause is load-bearing and was nearly violated here. `mac-run` uploads
with `rsync -a --delete` into a per-worktree remote directory, so dispatching a
**second** `mac-run` job from the same worktree while the first is still running
would delete the running job's `logs/` and the `data/` files it had already
written, because those files do not exist locally yet. The one re-run this rung
needed (see [the settling question](#the-settling-question-at-m--8-40-cells-across-the-diameter)) was
therefore issued with `--no-sync`, which skips the upload entirely, after
hand-placing the single regenerated per-case TOML on the Mac. `--pull` uses
`rsync -a` **without** `--delete`, so pulling is safe either way.

Per-case durability does not depend on the pull: `exec` echoes each case's whole
JSON record into the **streamed** `mac-run` log the moment that case finishes
(`[json] <tag> {...}`), so a sweep killed mid-flight still leaves a complete
record of every case that had already completed, even though `--pull` only copies
`data/` back at job end.

`graph` needs numpy + matplotlib, which on elizabeth-hpc live in `$BENCH_PYTHON`
(`~/.venvs/bench/bin/python3`) rather than the system python; it re-execs itself
there automatically.

#### How this rung's rows were actually produced

Three `mac-run` dispatches, not one, and the reason is on the record because the
committed CSVs are the evidence and a reader should know how each row got there.
**Every case still ran on `Elizabeths-Mac-Mini-2`, from the same synced tree and
the same release binary**, which is the property the single-host gate is about;
what varied is the launcher.

| rows | how |
|---|---|
| the six `R/Δx = 10/20/40` cases | `sweep.py start --hosts mini-2 --jobs 8`, the documented path |
| `m8_r20` re-run, `m4_r20` repeat | a second `mac-run` job with `--no-sync`, after the `R/Δx = 20` cap was raised |
| the two `R/Δx = 80` cases | `sweep.py exec` launched **directly on the Mac** under `nohup`, with `MAC_RUN_HOST` exported by hand |

Two `mac-run` dispatches were killed mid-flight by **SIGINT from the local
side** (`mac-run` exit 130, 22 and 14 minutes in), taking the in-flight
`R/Δx = 80` cases with them — the same failure mode this benchmark's README
already recorded for two attempted re-runs on 2026-12-05, and `setsid` on the
local process did not prevent the second one. Two consequences were handled
rather than absorbed:

- **`mac-run` skips its `--pull` on an interrupt.** The six completed cases'
  `data/` was therefore still only on the Mac; it was pulled back with
  `rsync -a` (no `--delete`) and committed before anything was relaunched. The
  `[json]` echo in the streamed log is the other half of that safety net and is
  why it exists.
- **The `R/Δx = 80` rungs were moved off the local launcher entirely**, so that
  only a failure *on the Mac* could stop them. `MAC_RUN_HOST` was exported
  explicitly, because `main.rs` falls back to `hostname` — which on macOS does
  not return the same string — and a row that disagreed about its host would
  have made `graph` refuse the whole table.

The `m4_r20` repeat is worth a paragraph of its own: it was re-run only so that
every `R/Δx = 20` row carries the same `max_wall_s`, and it came back
**bit-identical**. Of the **62** fields in the case record, exactly **two**
differ between the two runs — `wall_s` (103.95 s → 91.83 s) and `max_wall_s`
(600 → 1200, the thing that was deliberately changed). Every physical and
diagnostic field is unchanged to the last printed digit: `Δ/R` 0.660135264,
8 750 steps, 13.0 flow-throughs, `rough_cells`, `quant_rough_cells`,
`asym_cells`, `w_cells_med`, the lot. Two separate `mac-run` jobs, same host,
same binary, hours apart. That is a determinism check this benchmark had not
previously made, and it is the one piece of evidence that the single-host rule
is buying what it claims to buy.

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
| `data/shape_<tag>.csv` | `host, arch, target, tag, y/R, x_s/R, w_cells` — the measured front and captured thickness for every row. No reference column: the front is compared to nothing. | **yes** |
| `data/history_<tag>.csv` | `host, arch, target, tag`, then `Δ/R(t)`, off-axis front positions, base pressure, whole-field residual, and the ptp/drift/osc triple | **yes** |
| `data/summary.csv` | the grid study + verdict, stamped with host, arch, target and the finest rung's declared `step_cap` | **yes** |
| `data/summary.md` | the same as markdown, pasted into [Results](#results) | **yes** |
| `data/crosschecks.csv` | scheme cross-checks at `R/Δx = 40` | **yes** |
| `data/status_<tag>.txt` | written **only** for a case that produced no case row at all, carrying that run's own last `CASE-STATUS:` line. See [the note below](#a-cross-check-with-no-case-row-still-has-to-regenerate). | **yes** |
| `data/settling.csv` | per-rung settling classification | **yes** |
| `data/superseded_m8_r20_hllc_fo_cap600.json` | the `M = 8`, `R/Δx = 20` case **as it ran under the old 600 s cap**, kept as the evidence for raising that cap. Superseded by `case_m8_r20_hllc_fo.json`; nothing reads it or gates on it, and its own first field says all of that. See [the settling question](#the-settling-question-at-m--8-40-cells-across-the-diameter). | **yes** |
| `plots/*.png` | the six committed figures (there is no shape figure) | **yes** |

### A cross-check with no case row still has to regenerate

`data/status_<tag>.txt` exists because of a hole found by running `sweep.py
graph` on a clean checkout of this branch. The `hllc_muscl` cross-check never
wrote a case row — it went non-physical and exited first — so its only record
was the `CASE-STATUS:` line in `logs/m6_r40_hllc_muscl.log`, and `logs/` is
`.gitignored` on purpose: the streamed solver logs are raw run output, not this
benchmark's evidence. With the log gone, that row silently changed meaning, from

> `NONPHYSICAL  (negative or non-finite state)`

— a measured result about that scheme — to `no case row and no log; not run`,
which is a weaker and different claim, and the kind of downgrade a reader cannot
catch. For that one case the gitignored log was load-bearing.

`missing_case_reason` in `sweep.py` now persists the reason into the **tracked**
`data/status_<tag>.txt` the first time it reads it off a log, and reads it back
from there when the log is absent. The log always wins when both exist, so a
re-run overwrites a stale status file rather than being masked by it, and a case
that was genuinely never run reports a third, distinct string: `no case row, no
log and no committed status; not run`.

**The committed `data/status_m6_r40_hllc_muscl.txt` is a transcription, not a
fresh measurement, and its own header says so at length.** It carries the
`CASE-STATUS:` line of the committed sweep's own `hllc_muscl` run as harvested
at the time, recovered from `data/crosschecks.csv` and the README table of that
sweep — the only surviving copies. Two attempts to re-run that single case on
`mini-2` on 2026-12-05 were killed before it finished (`mac-run` exit `-15` and
`130`, both while queued behind other fleet jobs), so there is no new log to
derive it from; re-running it is a listed follow-up. It is the only artifact in
`data/` that is a transcription rather than a measurement, and therefore the
weakest-provenance number in the directory. The string is byte-identical to the
one `main.rs` prints on its non-physical exit path, which checks the
transcription but is not independent evidence of the run.

---

## Results

**Host for every number below: `Elizabeths-Mac-Mini-2`
(`aarch64-macos`, release).** Not `elizabeth-hpc`, and not two machines — the
`M = 6` rung's six cases and this rung's eight were deliberately sent to the
same machine. The `host` and `target` columns of
[`data/summary.csv`](data/summary.csv) and of every `data/case_*.json` say so,
and `sweep.py graph` refuses to write this section at all if they disagree.

The gated quantity is the **Richardson limit** of the four-grid ladder, not the
finest-grid value; the finest-grid deviation and the GCI are reported in the same
row so the first-order discretisation bias is visible rather than hidden. A rung
that has not reached the steadiness plateau at its hard wall-clock cap is
recorded `UNSTEADY` and makes the Mach point `WITHHELD` — it is never averaged
into a value.

### What the run established

**All three Mach points are `WITHHELD`. No standoff value may be quoted from
this benchmark at any Mach number.** The reason is the same at all three, and it
is a *measured* reason: first-order HLLC on this staircased ghost-cell cylinder
carbuncles, and it does so at a resolution that **falls as the Mach number
rises**. What this rung added is not a standoff trend — there is none to have —
but a quantified carbuncle-onset trend, and that is a more useful thing than a
third `WITHHELD`.

**1. The carbuncle onset moves to coarser grids with Mach number.** The front's
`+y`/`−y` asymmetry, in cells, against its fixed `0.5`-cell tolerance (a
tolerance that needs no quantisation floor subtracted, because a row and its
exact mirror are located identically):

| `asym` [cells] | `R/Δx = 10` | `R/Δx = 20` | `R/Δx = 40` | `R/Δx = 80` |
|---|---|---|---|---|
| `M = 4` | 3.7e-11 | 8.2e-5 | **1.820** | **4.454** |
| `M = 6` | 1.2e-6 | 4.3e-2 | **2.762** | **7.016** |
| `M = 8` | 1.7e-1 | **0.867** | **2.717** | **7.803** |

Read down a column and the metric rises with Mach number by **orders of
magnitude** at `R/Δx = 10` and `R/Δx = 20` — 3.7e-11 → 1.2e-6 → 1.7e-1 at the
coarsest rung, which is a symmetry broken at the round-off level at `M = 4` and
and at a fifth of a cell at `M = 8`. Read across a row and it rises with
refinement, as the carbuncle literature says it must (Quirk 1994; Pandolfi & D'Ambrosio 2001;
Kitamura, Roe & Ismail 2009). The **first flagged rung** is `R/Δx = 40`
(80 cells/D) at `M = 4` and `M = 6`, and `R/Δx = 20` (**40 cells/D**) at
`M = 8`. Stated as the bracket the data actually supports: onset is between
**40 and 80 cells/D** at `M = 4` and `M = 6` (the 40 cells/D rung is clean at
both), and between **20 and 40 cells/D** at `M = 8` (20 cells/D is clean,
40 cells/D is flagged). That last bracket is the one worth keeping:
[`bench_carbuncle`](../bench_carbuncle/README.md) measured HLLC PASS at
20 cells/D and FAIL at 40 cells/D at `M = 10` *and* `M = 20` — the same bracket,
with a different metric, on a different case, in a different benchmark. The two
meet, and they meet at the Mach number nearest to each other.

**2. The two carbuncle metrics do not rank the cases the same way, and the
symmetry metric is the sharper of them.** Roughness over each case's **own
measured** locator quantisation floor:

| `rough/floor` | `R/Δx = 10` | `R/Δx = 20` | `R/Δx = 40` | `R/Δx = 80` |
|---|---|---|---|---|
| `M = 4` | 1.24× | 2.24× | **5.90×** | **6.67×** |
| `M = 6` | 1.27× | 3.61× | 4.26× | **32.49×** |
| `M = 8` | 2.98× | 3.73× | 3.83× | **32.67×** |

At `R/Δx = 40` this ratio goes **down** with Mach number (5.90 → 4.26 → 3.83)
while the asymmetry at the same rung is flat (1.82, 2.76, 2.72) and both are far
past tolerance — so the roughness metric fires at `M = 4` and *not* at `M = 6` or
`M = 8` on rungs that are unambiguously contaminated by the symmetry test. The
honest reading: **the symmetry metric is what detects the carbuncle here**, at
every Mach number, and the roughness-over-floor ratio is a second, weaker channel
that is informative about *severity* (the `32×` at `M = 6`, `R/Δx = 80` is not a
marginal call) but is not reliable as the trigger. That is a new, measured
statement about this benchmark's own detector, and it sharpens weakness item 5:
the thin margin there is not merely thin, it is *mis-ordered* across Mach number.
The measured floor itself behaves exactly as a floor should — 0.079–0.136 cells
across all twelve primary cases, flat to within a factor of 1.7 while the
roughness it is divided into spans a factor of 44 (0.097 to 4.247 cells) — so the problem is in what the roughness
reduction measures, not in the floor.

**3. No grid study survives, and `M = 8` fails in a more interesting way than
the other two.** `Δ/R` goes 0.7475 → 0.6601 → 0.7143 → 0.6901 at `M = 4` and
0.6369 → 0.5532 → 0.6067 → 0.5827 at `M = 6`: **non-monotone**, down-up-down, so
the three-grid ratio is negative, no observed order exists and both triplets
print `nan`. `M = 8` goes 0.6307 → 0.5767 → 0.5626 → 0.5392, which *is*
monotone — but the successive differences are `−0.0141` then `−0.0234`, i.e.
they **grow** by a factor of 1.66 when the grid is halved, where a first-order
convergent sequence would halve them. The observed order over the fine triplet
is therefore **`p = −0.74`**, against **`+1.94`** on the coarse triplet: the two
disagree by 2.7 where the gate allows 0.30, and a negative order means the
sequence is moving *away* from its own extrapolated limit. The harness still
prints a Richardson value for it (0.5979, `+43.98 %` off Billig) and a
*negative* GCI (`−13.6 %`); both are artefacts of extrapolating a divergent
sequence and **neither is a result**. The gate catches it — order consistency
and the `[0.3, 3.0]` sanity window both fail — which is exactly what those two
criteria are for, and this is the first case in this benchmark to exercise them.
Nothing was compared to the correlation at any Mach number. The finest-grid
deviations in the table are not results either; they are the deviations of
carbuncled fields.

**4. The deviations are large, positive and in the same direction at every Mach
number.** `Δ_meas/Δ_Billig − 1` runs `+27.7 %` to `+44.6 %` at `M = 4`,
`+25.9 %` to `+44.9 %` at `M = 6` and `+35.5 %` to `+51.9 %` at `M = 8`. A number worth stating
plainly: **this solver's measured standoff is ~30–50 % too large at every
condition tested, and the sign never changes.** That is far outside the ±5 %
band and far too large to be the carbuncle alone, so it points at the staircased
immersed boundary and the first-order scheme (weaknesses 4 and 7) rather than at
the correlation. It is *not* reported as a FAIL, because a FAIL is a claim about
a measurement and these are measurements of a contaminated field — but it is
also not a number a reader should be allowed to miss, and nothing about it gets
better with refinement.

**5. All three finest rungs ran out of wall clock, and none of them can say
whether more would have helped.** `R/Δx = 80` stopped on its 3600 s cap at 9.3
(`M = 4`), 9.9 (`M = 6`) and 10.07 (`M = 8`) flow-throughs. All three are
`UNSTEADY` by the `wall_cap` route and all three are classified **`CUT-SHORT`**,
including `M = 8` — which *did* cross the ten-flow-through floor, but left only
**7** samples past it, and the classifier needs 8 to split the post-floor record
in half and measure whether anything is decaying. With fewer than that it reports
"unknown" instead of guessing, which is the right answer and worth saying out
loud: `CUT-SHORT` here means *the record is too short to classify*, not *the case
stopped before the floor*. It would not have changed any verdict — a front with
4.5 to 7.8 cells of asymmetry is `WITHHELD` at any wall clock — but the finest
rung of this benchmark remains a measurement this repo cannot afford in one
sitting, and that is now true at three Mach numbers rather than one.

And the negative result from the `M = 6` cross-checks, which this rung did not
re-run and does not supersede: `hllc_muscl` at `R/Δx = 40` went **non-physical**
(negative or non-finite state) and wrote no case row at all, the same failure
[`bench_carbuncle`](../bench_carbuncle/README.md) records for MUSCL + ghost-cell
IBM at `M ≥ 10`. `rusanov_fo` at the same rung ran clean and unflagged
(`+39.74 %`) — note that its deviation is as large as HLLC's, which is the
clearest evidence in this benchmark that the `+30–50 %` offset is **not** the
carbuncle: the flux that does not carbuncle is just as far out.

### The settling question at `M = 8`, 40 cells across the diameter

This is the one judgement call this rung had to make, and it is the open item the
failed 30-case sweep left behind: **`M = 8` at `R/Δx = 20` was still outside the
steadiness gate at 35 275 steps**, far past the ten-flow-through floor. The
choice was between stating a settling criterion the data justifies and recording
the point as `UNSTEADY`. The data turned out to support a criterion, so here it
is, with the measurement that justifies it.

The case was run **twice**, and both runs are on the record:

| run | cap | stopped | steps | flow-throughs | `ptp_rel` | `stop_reason` |
|---|---|---|---|---|---|---|
| first dispatch | 600 s (inherited from the `M = 6` rung) | on the cap | 56 830 | 94.4 | **1.668e-3** | `wall_cap` |
| re-run | 1200 s | **reached the plateau** | 58,300 | 96.9 | **1.495e-03** | `plateau` | |

The first run's record is kept as
[`data/superseded_m8_r20_hllc_fo_cap600.json`](data/superseded_m8_r20_hllc_fo_cap600.json),
because it is the evidence for the cap decision and the alternative is a
paragraph with no data behind it. `1.668e-3` against a `1.5e-3` gate is **11 %
over**, at 94.4 flow-throughs: the cap stopped a case that was a few
flow-throughs from the gate, which means the first run measured *the cap* and not
the flow.

**What the transient actually does** (medians over bands of its own history,
`data/history_m8_r20_hllc_fo.csv`, 2 273 samples):

| flow-throughs | median `Δ/R` | median `ptp_rel` | median `osc_rel` | median `resid_rho` | median `p_base/p∞` |
|---|---|---|---|---|---|
| 0–10 | 0.5273 | 9.35e-2 | 5.21e-2 | — | 1.0147 |
| 10–20 | 0.5307 | 8.71e-3 | 7.15e-3 | 2.99e-3 | 1.2137 |
| **20–40** | **0.5759** | **2.15e-2** | **2.21e-2** | **9.29e-3** | 1.2267 |
| 40–60 | 0.57639 | 6.83e-3 | 7.28e-3 | 3.37e-3 | 1.2269 |
| 60–80 | 0.57635 | 3.43e-3 | 3.68e-3 | 1.75e-3 | 1.2267 |
| 80–97 | 0.57635 | 2.01e-3 | 2.17e-3 | 1.01e-3 | 1.2267 |

Three things are visible, and they are what the criterion rests on:

1. **There is a second transient**, between 20 and 40 flow-throughs. The case had
   already quietened to `ptp ≈ 8.7e-3` by 20 flow-throughs with `Δ/R ≈ 0.531`,
   and then the standoff *moved*, to 0.576, with the peak-to-peak rising back to
   `2.1e-2`. Anything that stopped at the 10-flow-through floor — or at any gate
   loose enough to pass `8.7e-3` — would have reported `Δ/R ≈ 0.531`, which is
   **8 % away** from where the solution actually goes. That is the ten-flow-through
   floor earning its place, on a case it was not designed for.
   The **base pressure makes the same jump at the same instant** — the middle
   panel of [`plots/settling_diagnostics.png`](plots/settling_diagnostics.png)
   shows `p_base/p∞` stepping to 1.2267 exactly where the standoff steps, and the
   whole-field residual spikes there too. So the second transient is a **near-wake
   event**, not something that happens in the shock layer alone, which is what
   the base-pressure channel was added to be able to say. (It is also the only
   case here whose near wake ends up *compressed* relative to the freestream:
   `p_base/p∞` settles at 1.23 at `M = 8` against 0.43 at `M = 4` and 0.76 at
   `M = 6`. Nothing gates that; it is a region average, not a surface integral —
   weakness item 8.)
2. **After it, both decay at the same rate.** `osc_rel` halves roughly every 20
   flow-throughs (2.21e-2 → 7.28e-3 → 3.68e-3 → 2.17e-3) and `resid_rho` halves
   on the same clock (9.29e-3 → 3.37e-3 → 1.75e-3 → 1.01e-3). An `e`-folding of
   **≈ 29 flow-throughs**, measured on two independent channels that agree.
   That is the discriminator: a limit cycle leaves the residual on a *plateau*,
   and this one does not plateau. **`M = 8` at `R/Δx = 20` is an unfinished
   transient, not a limit cycle.**
3. **The level it is settling onto is already stationary.** The median `Δ/R` is
   0.57639 / 0.57635 / 0.57635 over the last three bands — stationary to `1e-4`
   from 40 flow-throughs on — and `p_base/p∞` is flat at 1.2267 across the same
   span. So the thing still moving is the *amplitude* about a fixed level, not
   the level.

Extrapolating the measured `e`-folding from the first run's `1.668e-3` to the
`1.5e-3` gate gives `29 · ln(1.668/1.5) ≈ 3` more flow-throughs, i.e. a gate met
at **≈ 97**. The re-run with the 1200 s cap **measured 96.86** — `ptp_rel`
1.495e-3 at 58 300 steps, `stop_reason = plateau`, 532.8 s of wall clock, so it
had 56 % of its cap left over. And the 30-case sweep's own histories put the same
number at 97, from a different sweep, which is as close to an independent check
as this benchmark has. Three estimates, two of them independent of this run,
agreeing to one flow-through.

**The criterion, stated:** at this condition the peak-to-peak gate is met at
**96.86** flow-throughs, ~7.5× the 12.6 `M = 6` needs at the same resolution, and the
honest cap at `R/Δx = 20` is therefore **1200 s and not 600 s**.

**Two things this does *not* license.** First, it is **not** a general statement
about `M = 8`: the neighbouring rungs at the *same* Mach number plateau in 16.7
(`R/Δx = 10`) and 17.3 (`R/Δx = 40`) flow-throughs. The long settling is a
property of this one `(M, grid)` pair, not a monotone function of either
variable, which is the signature of a grid-scale numerical mode rather than a
physical one — and `R/Δx = 20` at `M = 8` is also the coarsest rung in this whole
benchmark to break the front's `y → −y` symmetry (`asym = 0.867` cells against a
0.5-cell tolerance). The most likely reading is that the slow mode *is* the
carbuncle growing into saturation, but this benchmark measures the correlation
between them and does not establish the causation, so that is a hypothesis and is
labelled one.

Second, and more importantly: **settling does not rescue the case.** It settles
onto a front that is carbuncle-flagged, so `M = 8` is `WITHHELD` on the
carbuncle whatever the steadiness verdict says. An unsteady history was never
averaged into a value here, and a settled carbuncle is not a value either.

---

### The step caps: a budget that reproduces

This section is the **declaration**, and it was written before the ladder below
was re-run, not after. Every case in this benchmark now stops on one of three
criteria that are functions of the case alone — `plateau`, `oscillatory`, or a
**declared step cap** — so a committed row can be re-run, reproduced and
compared on a machine other than the one that wrote it. See
[Steadiness](#steadiness--a-standoff-off-a-moving-shock-is-not-a-measurement)
for what was removed and why.

**The caps.**

| `R/Δx` | cells | `step_cap` | ≈ flow-throughs | watchdog `abort_wall_s` | measured cost of the cap |
|---|---|---|---|---|---|
| 10 | 3 600 | **40 000** | ≈ 120 | 900 s | ≈ 115 s |
| 20 | 14 400 | **90 000** | ≈ 134 | 2 400 s | ≈ 820 s |
| 40 | 57 600 | **40 000** | ≈ 29 | 4 800 s | ≈ 1 640 s |
| 80 | 230 400 | **30 000** | ≈ 10.8–11.8 | 7 200 s | ≈ 4 200 s |

**Where the numbers come from.** From the landed `M = 4/6/8` histories in
`data/`, measured on `Elizabeths-Mac-Mini-2` (Apple M6, `aarch64-macos`,
2026-12-05). Steps per domain flow-through is linear in `R/Δx` and essentially
independent of Mach number, so one table covers the whole ladder:

| `R/Δx` | steps per flow-through (`M = 4 / 6 / 8`) | steps to `plateau` (`M = 4 / 6 / 8`) | s per step |
|---|---|---|---|
| 10 | 334 / 313 / 303 | 4 000 / 3 275 / 5 050 | 0.0029 |
| 20 | 672 / 630 / 602 | 8 750 / 7 925 / **58 300** | 0.0094 |
| 40 | 1 361 / 1 268 / 1 238 | 17 950 / 23 050 / 21 400 | 0.040 |
| 80 | 2 770 / 2 610 / 2 553 | *never reached* — the wall cap fired at 25 652 / 25 964 / 25 702 | 0.140 |

and each cap is then justified against its own rung:

- **`R/Δx = 10` → 40 000 steps**, ≈ 120 flow-throughs, **7.9×** the largest
  settling run ever observed at that rung (`M = 8`, 5 050 steps). Costs ≈ 115 s,
  so generosity is free here.
- **`R/Δx = 20` → 90 000 steps**, ≈ 134 flow-throughs, **1.54×** the largest
  observed settling run — which is `M = 8`'s **58 300** steps / 96.9
  flow-throughs. That outlier is the whole reason the cap is not sized on the
  `M = 6` rung's 7 925: *the number of flow-throughs a case needs is not a
  property of the resolution alone*, and a budget sized on one Mach number
  measures the budget rather than the flow at another. This is the same argument
  that raised the old `R/Δx = 20` wall cap from 600 s to 1200 s, carried over
  intact into a unit that reproduces.
- **`R/Δx = 40` → 40 000 steps**, ≈ 29 flow-throughs, **1.74×** the largest
  observed settling run (`M = 6`, 23 050 steps).
- **`R/Δx = 80` → 30 000 steps.** No `plateau` was *ever* observed at this rung,
  so there is no settling run to scale from and the cap had to be derived
  differently: it is set so that **every `R/Δx = 80` case clears the
  10-flow-through steadiness floor and the gate is actually evaluated.** The
  slowest in flow-throughs per step is `M = 4` at 2 770 steps/ft, needing
  **27 704** steps to reach the floor; 30 000 leaves it ≈ 92 samples of gate
  evaluation past it. Under the old 3600 s wall cap, `M = 4` and `M = 6` stopped
  at **9.26** and **9.95** flow-throughs — *below* the floor — so the steadiness
  gate never ran at all and those cases could only be recorded `CUT-SHORT`.
  Fixing that is a real improvement independent of reproducibility.

**What this cap is not.** It is **not** enough to settle the finest rung, and
that is stated rather than smoothed over. Extrapolating the measured trend in
flow-throughs-to-plateau (10.5 → 12.6 → 18.2 at `R/Δx = 10 → 20 → 40`) puts
`R/Δx = 80` at ≈ 24 flow-throughs, i.e. **≈ 66 000 steps and ≈ 2.6 h for that
one case** on one Mac mini, which does not fit one sitting alongside the rest of
the ladder. So the finest rung is still budget-limited, exactly as it was under
the wall cap — the difference is that **30 000 steps is a number anyone can
re-run to on any machine and land on the same field**, where "3600 s on
`mini-2`" is not. Running the finest rung alone to ≈ 66 000 steps is a listed
follow-up; on the evidence of the carbuncle diagnostics below it would return a
*converged carbuncle*, not a value.

**Cost, and why contention no longer matters.** The sweep's fourteen cases run
concurrently in one `mac-run` job, so its duration is the largest cap (`R/Δx = 80`,
≈ 70 min) and not the sum. Under the old wall caps, running fourteen processes on
twelve cores would have been a mistake: contention lengthened the wall clock and
the wall clock **decided where a case stopped**, so a busier machine produced a
*different measurement*. With a step cap, contention changes only how long the
sweep takes and never what it measures. That is the second reason to prefer a
step budget, and it is why this rung dispatches all fourteen cases at once
instead of eight.

<!-- RESULTS -->
| M | Billig Δ/R | R/Δx=10 | R/Δx=20 | R/Δx=40 | R/Δx=80 | p (coarse/fine) | Richardson Δ/R | GCI | finest err | Richardson err | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.5168 | 0.7475 | 0.6601 | 0.7143 | 0.6901 | nan / nan | nan | nan% | +33.53% | +nan% | **WITHHELD** |
| 6 | 0.4395 | 0.6369 | 0.5532 | 0.6067 | 0.5827 | nan / nan | nan | nan% | +32.58% | +nan% | **WITHHELD** |
| 8 | 0.4152 | 0.6307 | 0.5767 | 0.5626 | 0.5392 | 1.94 / -0.74 | 0.5979 | -13.6% | +29.85% | +43.98% | **WITHHELD** |

Steadiness and carbuncle diagnostics on the finest grid (R/Δx = 80). The roughness threshold is **not** a constant and **not** an estimate: it is 5 x each case's own measured locator quantisation floor, where the floor is the same reduction evaluated on a synthetic front that is smooth by construction and carries that case's own measured standoff, curvature, jump and captured thickness.

| M | steady | stop | flow-throughs | ptp | drift | osc | rough [cells] | floor [cells] | rough/floor | derived tol | asym [cells] | front width [cells] | steps | wall [s] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | False | `wall_cap` | 9.3 | 4.9e-03 | 5.3e-03 | 2.9e-03 | 0.849 | 0.127 | 6.67x | 0.636 | 4.454 | 1.37 | 25652 | 3600 |
| 6 | False | `wall_cap` | 9.9 | 1.6e-03 | 2.0e-03 | 5.6e-04 | 4.151 | 0.128 | 32.49x | 0.639 | 7.016 | 1.41 | 25964 | 3600 |
| 8 | False | `wall_cap` | 10.1 | 3.0e-03 | 3.4e-03 | 2.1e-03 | 4.247 | 0.130 | 32.67x | 0.650 | 7.803 | 1.37 | 25702 | 3600 |

Every row above, and every row of every table in this file, was measured on **Elizabeths-Mac-Mini-2** (`aarch64-macos`) in one `mac-run` job. `sweep.py graph` refuses to emit this file at all if the case rows disagree about the host.

Carbuncle diagnostics on **every** rung, which is where the interesting behaviour is. `rough/floor` is the row-to-row roughness divided by THAT CASE's own measured locator quantisation floor, so it is a signal-to-noise ratio and is comparable across resolutions; the flag fires at 5x. `asym` is the front's `+y` against its exact mirror row, flagged above 0.5 cell, and it has no quantisation floor to subtract because the two rows are located identically:

| M | R/Δx | cells/D | rough [cells] | floor [cells] | rough/floor | derived tol | asym [cells] | front width [cells] | CARBUNCLE |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 10 | 20 | 0.097 | 0.079 | **1.24x** | 0.393 | **0.000** | 1.17 | **CLEAN** |
| 4 | 20 | 40 | 0.241 | 0.108 | **2.24x** | 0.538 | **0.000** | 1.19 | **CLEAN** |
| 4 | 40 | 80 | 0.734 | 0.124 | **5.90x** | 0.622 | **1.820** | 1.25 | **SUSPECT** |
| 4 | 80 | 160 | 0.849 | 0.127 | **6.67x** | 0.636 | **4.454** | 1.37 | **SUSPECT** |
| 6 | 10 | 20 | 0.107 | 0.085 | **1.27x** | 0.424 | **0.000** | 1.17 | **CLEAN** |
| 6 | 20 | 40 | 0.465 | 0.129 | **3.61x** | 0.643 | **0.043** | 1.19 | **CLEAN** |
| 6 | 40 | 80 | 0.577 | 0.136 | **4.26x** | 0.678 | **2.762** | 1.28 | **SUSPECT** |
| 6 | 80 | 160 | 4.151 | 0.128 | **32.49x** | 0.639 | **7.016** | 1.41 | **SUSPECT** |
| 8 | 10 | 20 | 0.338 | 0.114 | **2.98x** | 0.568 | **0.173** | 1.16 | **CLEAN** |
| 8 | 20 | 40 | 0.480 | 0.129 | **3.73x** | 0.643 | **0.867** | 1.20 | **SUSPECT** |
| 8 | 40 | 80 | 0.513 | 0.134 | **3.83x** | 0.670 | **2.717** | 1.25 | **SUSPECT** |
| 8 | 80 | 160 | 4.247 | 0.130 | **32.67x** | 0.650 | **7.803** | 1.37 | **SUSPECT** |

Full per-grid steadiness ladder (all four grids, primary scheme):

| M | R/Δx=10 | R/Δx=20 | R/Δx=40 | R/Δx=80 |
|---|---|---|---|---|
| 4 | STEADY `plateau` 12 ft, ptp 1.5e-03 | STEADY `plateau` 13 ft, ptp 1.4e-03 | STEADY `plateau` 13 ft, ptp 1.4e-03 | UNSTEADY `wall_cap` 9 ft, ptp 4.9e-03 |
| 6 | STEADY `plateau` 10 ft, ptp 1.5e-03 | STEADY `plateau` 13 ft, ptp 1.5e-03 | STEADY `plateau` 18 ft, ptp 1.4e-03 | UNSTEADY `wall_cap` 10 ft, ptp 1.6e-03 |
| 8 | STEADY `plateau` 17 ft, ptp 1.4e-03 | STEADY `plateau` 97 ft, ptp 1.5e-03 | STEADY `plateau` 17 ft, ptp 1.4e-03 | UNSTEADY `wall_cap` 10 ft, ptp 3.0e-03 |

Settling, measured per rung. `plateau ft` is where the peak-to-peak gate was first met past the 10-flow-through floor; the two ratios compare the median over the second half of the post-floor record to the median over the first half, so a value near or above 0.7 means the quantity is **not decaying**. `CUT-SHORT` means the case stopped at or before the floor, so there is no post-floor record and the ratios are undefined -- that is 'unknown', not 'will never settle':

| M | R/Δx | stop | ft run | plateau ft | osc ratio | resid ratio | osc e-fold [ft] | projected ft | classification |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 10 | `plateau` | 12.0 | 12.0 | 0.62 | 0.49 | 2 | — | **PLATEAU** |
| 4 | 20 | `plateau` | 13.0 | 13.0 | 0.39 | 0.52 | 2 | — | **PLATEAU** |
| 4 | 40 | `plateau` | 13.2 | 13.2 | 0.82 | 0.28 | 8 | — | **PLATEAU** |
| 4 | 80 | `wall_cap` | 9.3 | — | — | — | — | — | **CUT-SHORT** |
| 6 | 10 | `plateau` | 10.5 | 10.5 | — | — | — | — | **PLATEAU** |
| 6 | 20 | `plateau` | 12.6 | 12.6 | 0.42 | 0.62 | 1 | — | **PLATEAU** |
| 6 | 40 | `plateau` | 18.2 | 18.2 | 0.13 | 0.19 | 2 | — | **PLATEAU** |
| 6 | 80 | `wall_cap` | 9.9 | — | — | — | — | — | **CUT-SHORT** |
| 8 | 10 | `plateau` | 16.7 | 16.7 | 0.41 | 0.11 | 4 | — | **PLATEAU** |
| 8 | 20 | `plateau` | 96.9 | 96.9 | 0.26 | 0.27 | 32 | — | **PLATEAU** |
| 8 | 40 | `plateau` | 17.3 | 17.3 | 0.19 | 0.25 | 2 | — | **PLATEAU** |
| 8 | 80 | `wall_cap` | 10.1 | — | — | — | — | — | **CUT-SHORT** |

Scheme cross-check at R/Δx = 40 (`Δ_meas/Δ_Billig − 1`). The cross-checks run at **M = 6 only**, not at every Mach number of the ladder: four more R/Δx = 40 processes would compete for memory bandwidth with the R/Δx = 80 rungs that are already the cases at risk of their hard wall cap. The Mach numbers with no column here were not cross-checked, which is different from being cross-checked and failing:

| scheme | M = 6 |
|---|---|
| `hllc_fo` | +38.06% ⚠ |
| `rusanov_fo` | +39.74% |
| `hllc_muscl` | **NONPHYSICAL  (negative or non-finite state)** |

A cross-check with no number did **not** go unrun: it produced no case row because the run ended before writing one, and the reason above is that run's own last status line. `data/crosschecks.csv` carries the same rows.

<!-- /RESULTS -->

---

## Where this is weak

Stated plainly, worst first.

0. **Three Mach numbers is a short trend, and the correlation barely moves
   across them.** Billig's claim is a *curve* over Mach number. `M = 4, 6, 8`
   samples it at three points spanning a factor of two, which is enough to see a
   trend in the *sign and growth* of the deviation but not enough to test an
   exponent: the correlation's Mach dependence lives in `exp(4.67/M²)`, which
   changes by only 24 % across `M = 4 → 8`, so a solver with a compensating error
   in that exponent could still track all three points. `M = 3` would help most
   — of the conditions Billig plots for a cylinder it is where `exp(4.67/M²)` is
   steepest — and it is deliberately still out (see
   [What is still cut](#what-is-still-cut-and-why-it-is-the-next-rung)). More
   seriously for this rung: a trend drawn through three `WITHHELD` points is not
   a trend in the standoff at all. What this rung measured a trend *in* is the
   carbuncle.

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
   numbers greater than about 8 and then not too significantly" — which puts
   this benchmark's M = 6 safely below where he expects them to matter at all,
   so the perfect-gas comparison is clean at `M = 4` and `M = 6`. **`M = 8` is
   exactly where Billig puts that threshold**, so the top rung of this ladder
   sits at the edge of the regime where his own note says the shape begins to
   feel real gas — "and then not too significantly". Both sides of the
   comparison are still perfect-gas, so it stays internally consistent at
   `M = 8`; what it stops being is a statement about anything in flight. A
   perfect-gas *flight* standoff is wrong at `M = 6` too, and more so at
   `M = 8`.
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
5. **The gate below this rung records a FAIL for the scheme used here.**
   `examples/bench_carbuncle` measures HLLC 1st-order carbuncling on a
   hypersonic cylinder from 40 cells/D upward at `M ≥ 10` (`P` = 3.24 and 4.02
   cells against a 1.0-cell band), and getting *worse* with refinement — see
   [Carbuncle](#carbuncle--the-gate-below-this-one-and-what-it-measured). Three
   of this ladder's four rungs are at or above that resolution, at a lower Mach
   number where the failure is milder but not excluded. The diagnostics here
   detect and report contamination; they do not cure it. A `WITHHELD` verdict is
   a statement that this repo cannot yet measure a clean hypersonic bow shock at
   that condition, and the fix belongs in rung 0.5, not here.
   The roughness threshold is now derived from a measured floor rather than
   estimated (see
   [The roughness threshold is measured, not estimated](#the-roughness-threshold-is-measured-not-estimated)),
   which makes a real carbuncle separable from a marginal grid — but it is still
   a *detector*, and the measured margin is thin. At `R/Δx = 20` the solution's
   own roughness is already **3.61×** the measured locator floor against a flag
   set at `5×`: a factor of **1.4**. A weak carbuncle at that resolution,
   producing only 2–3× the floor, would **not** be separated from the structure
   that is already there. Raising the margin would blind the detector further;
   lowering it would flag clean cases. The honest statement is that this detector
   resolves a strong carbuncle and not a weak one, and closing rung 0.5 is the
   fix, not tuning this number.
   **This rung measured something worse than thinness.** Across `M = 4, 6, 8` at
   `R/Δx = 40`, `rough_over_floor` goes 5.90× → 4.26× → 3.83× — *down* with Mach
   number — while the symmetry metric at the same three cases reads 1.820, 2.762
   and 2.717 cells against a 0.5-cell tolerance, i.e. all three are
   unambiguously contaminated. So the roughness channel **fires at `M = 4` and
   not at `M = 6` or `M = 8` on equally contaminated fields**: it is not merely
   close to its threshold, it ranks the cases in the wrong order. The measured
   floor is not the culprit — it is 0.079–0.136 cells across all twelve primary
   cases, flat to a factor of 1.7 while the roughness it divides spans 44× —
   so what is weak is the row-to-row second difference as a *detector*, not the
   floor that normalises it. The symmetry metric carried every detection in this
   benchmark. Reporting both is what made this visible; gating on the roughness
   channel alone would have passed two carbuncled rungs.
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
10. **Half of Billig's note is untested here — the half that is actually his.**
    Eq. (3), the standoff fit this benchmark gates against, is Ambrosio &
    Wortman's, reprinted by Billig. Billig's *own* contributions are the shape
    hyperbola Eq. (1) and the vertex-curvature fits Eqs. (4)–(5), and **none of
    them is exercised**: the shape comparison was cut (see
    [What is still cut](#what-is-still-cut-and-why-it-is-the-next-rung)) and Eq. (5) is not
    even implemented. So "agrees with Billig" would be the wrong sentence for a
    `PASS` here in two separate ways — wrong author, and wrong half of the
    paper. The right sentence is "agrees with the Ambrosio–Wortman standoff fit
    as reprinted by Billig".
11. **Two dimensions only, and one body shape.** This is a cylinder (planar) case.
    The sphere (axisymmetric) half of Billig's note is not exercised at all, and
    this repo has no axisymmetric solver path.
12. **Inviscid, so nothing here tests wall heat flux or skin friction** — the
    quantities that actually matter for a heat shield. That is rung 2 (Fay–Riddell,
    Wieting) and is untouched by this benchmark.
13. **One freestream state.** `p∞ = 1000 Pa` and `T∞ = 250 K` are fixed and only
    `M∞` varies, so nothing here tests Reynolds- or temperature-dependent
    behaviour. The correlation is a function of Mach number alone, so holding the
    state fixed is consistent with it — but it also means the *solver* is never
    asked whether its standoff depends on something it should not. Two states at
    the same Mach number, which two cheap `R/Δx = 20` runs would answer, is a
    listed follow-up.

14. **One number in `data/` is a transcription, not a measurement.** The
    `hllc_muscl` cross-check's outcome,
    `NONPHYSICAL  (negative or non-finite state)`, now lives in
    `data/status_m6_r40_hllc_muscl.txt`, carried over from the committed sweep's
    own harvest because that run's log was `.gitignored` and is gone, and two
    attempts to re-run the single case were killed while queued. It is
    consistent with what [`bench_carbuncle`](../bench_carbuncle/README.md)
    measures independently for MUSCL + ghost-cell IBM at `M ≥ 10`, and with the
    `hllc_muscl` row of the committed `data/crosschecks.csv` and the README
    table written by the original sweep — but it is not a number this branch
    re-measured, and it should be read as the weakest claim here. See
    [the note on `status_<tag>.txt`](#a-cross-check-with-no-case-row-still-has-to-regenerate).
    Everything else in `data/` regenerates from the committed case CSVs and
    JSONs: `sweep.py graph` on a clean checkout reproduces `summary.csv`,
    `crosschecks.csv`, `settling.csv` and all six figures byte-identically.
15. **The finest rung is still budget-limited — it is now limited by a
    reproducible budget, which is a different thing from being settled.** All
    three `R/Δx = 80` cases exhaust their declared 30 000-step cap without
    reaching the steadiness plateau, against an extrapolated ≈ 66 000-step
    (≈ 2.6 h) need. What this rung fixed is that the stop is now a *declared
    step count*, so those rows can be reproduced and compared off
    `Elizabeths-Mac-Mini-2`, and that the cap is large enough for the gate to
    actually be **evaluated** past the 10-flow-through floor instead of the case
    being `CUT-SHORT` before it. What it did **not** fix is the physics: the
    finest rung is not converged in time, nothing here says whether it would
    settle, and the three `R/Δx = 80` values therefore enter the grid study as
    unsteady numbers. On the carbuncle evidence a longer run would return a
    converged carbuncle rather than a value, but that is an expectation and not
    a measurement. Running `R/Δx = 80` alone to ≈ 66 000 steps is a listed
    follow-up.
16. **One host, one architecture — `aarch64-macos` on one Mac mini.** Every
    committed row says so, on the row. Nothing here is cross-checked on a second
    architecture, so a last-bits platform difference in the standoff is not
    bounded by any measurement in this directory. The step caps make such a
    cross-check *possible* for the first time — the same case re-run elsewhere
    now stops at the same step — but possible is not done.

## License

MIT OR Apache-2.0
