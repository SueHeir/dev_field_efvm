# `bench_shock_position` — Kitamura's 1-D steady-shock stability map and total-enthalpy preservation

> **Pass bands were fixed before the first production run and have never been
> widened.** They were committed in the two binaries' module docs by this
> goal's own pre-build commit ("wip: kitamura 1-D shock-position +
> total-enthalpy benches (pre-build)") and are byte-identical here. **The FAILs
> below are the deliverable**, not a problem to tune away: this benchmark tests
> HLLC and Rusanov (non-`H`-preserving fluxes), and the whole point of part (b)
> is to measure how much that costs.

> **Changed 2026-12-31:** all second-order cases were run again (solver `43f9dd18`, `linux-x86_64`), because
> second-order slopes are now limited so that face states stay positive. **283 of 318 checks pass, before 219.**
> No run goes non-physical any more (before 54 of 300 in part (a), 9 of 12 in part (b)), and no check that passed
> before fails now. But four 1-D cells that were stable are now unstable ([§3.1](#31-the-papers-central-claim-is-reproduced)).
> [§3.3](#33-with-limited-slopes-mc-survives-but-it-is-still-unstable) and
> [§4.2](#42-second-order-mostly-reduces-the-peak-error) say what the new passes do not show.

This extends the merged [`bench_carbuncle`](../bench_carbuncle/README.md) gate.
That gate covers the **multidimensional** shock instability (Quirk's odd–even
duct, the 2-D bow-shock carbuncle). Kitamura's two papers show that is only half
the problem, so this benchmark adds the two families it does not cover:

| part | what it measures | status |
|---|---|---|
| **(a)** | 1-D steady-shock stability vs the shock's position *inside a cell* (`ε = 0.0 … 0.9`), `M₀ ∈ {1.5, 3, 6, 10, 20}`, 2 fluxes × 3 limiters | **ran: 272 / 300 matrix cells PASS** |
| **(b)** | total-enthalpy preservation `H/H₀` along the inviscid cylinder's stagnation line, first and second order | **ran: 11 / 18 gated checks PASS** |
| **(c)** | viscous stagnation heat flux vs Fay–Riddell as a function of wall cell Reynolds number | **WITHHELD** — see [§5](#5-part-c-withheld) |

Evidence tier: **analytical + qualitative-structure** for part (a) (the exact
solution is a stationary Rankine–Hugoniot shock; what is checked is that the
discrete solution converges and keeps it, a structural property), and
**published simulation** for part (b) (Kitamura et al. 2010 Fig. 6's 3 %
deviation for a non-`H`-preserving flux, used as an order-of-magnitude
reference, not a number to match — the mesh is not theirs; see
[§4.4](#44-what-part-b-does-not-prove)).

Everything in [§3](#3-part-a-results) and [§4](#4-part-b-results) is read out of
the committed CSVs under `out/csv/` and reduced into
[`out/json/summary.json`](out/json/summary.json) by
[`sweep.py --plot`](sweep.py); the prose around the tables is written by hand.
Regenerate with `python3 sweep.py --plot` on a checkout — it reads only
committed files and runs no simulation.

---

## 1. Primary sources, read from the PDF text

Both papers are in the Chief-of-Staff literature drop
(`~/.openclaw/workspace/coordinator/artifacts/cfd_literature/`), as PDFs in
`nas_pdfs/` with extracted text in `nas_txt/`. Every quotation below was read
from that extracted text on 2026-12-05 and is reproduced with the line number
of the extraction, so a reviewer can check it. Nothing here comes from
`benchmarks.csv` or `bibliography.md`, which are leads only.

**(A) Kitamura, Roe & Ismail**, *Evaluation of Euler Fluxes for Hypersonic Flow
Computations*, AIAA J. **47**(1):44–53 (2009), `doi:10.2514/1.33735`, §III.A
"One-Dimensional Problem: Steady Normal Shock".

* The set-up, Eq. (5) and the sentence after it (extraction lines 310–317):
  > The internal shock conditions (M: i = 13) are as follows: 1) The density is
  > given as `ρ_M = ε ρ_L + (1−ε) ρ_R` where the shock-position parameter
  > `ε = 0.0, 0.1, … 0.9`. 2) The other variables are calculated based on `ρ_M`
  > so that all variables lie on the Hugoniot curve, connected to `u_L` and `u_R`.
* The stability criterion, which is this benchmark's `STABLE` definition
  verbatim (lines 371–375):
  > If the L2-norm of density residual dropped at least 3 orders of magnitude,
  > the computation is stable (O in the figure). If, on the other hand, the
  > shock was moving back and forth and the computation did not converge, it is
  > unstable.
* The finding part (a) gates against (lines 380–385):
  > The Roe scheme with E-fix and the EC-Roe scheme with a large
  > entropy-coefficient (≥ 0.8) are 1-D stable in all cases, whereas others are
  > not. The other schemes are stable only for low Mach numbers (`M₀ < 2.0`,
  > except for AUSM and AUSM-up schemes) **or for particular shock positions,
  > depending on the schemes.** Thus, most schemes that are claimed as
  > carbuncle-free are actually not.

The emphasis is ours and is the whole reason this benchmark exists: stability
can depend on `ε` at fixed `M₀`, so a single-`ε` test (which is what every other
shock gate in this repo is) cannot see the failure.

**(B) Kitamura, Shima, Nakamura & Roe**, *Evaluation of Euler Fluxes for
Hypersonic Heating Computations*, AIAA J. **48**(4):763–776 (2010),
`doi:10.2514/1.41605`, §III.B "Property 2: Conservation of Total Enthalpy".

* The taxonomy that puts HLLC and Rusanov on the measured side (lines 1272–1275):
  > We call these flux functions H-preserving fluxes (groups 3 and 4) in the
  > rest of the paper, and this property is not accommodated in other popular
  > fluxes (non-H-preserving fluxes, groups 1 and 2): for example, Godunov,
  > Roe, and van Leer.
* The two quantitative claims part (b) gates against (lines 1287–1294):
  > On the other hand, in the two-dimensional setup (48 × 120 cells, Fig. 6a),
  > the total enthalpy calculated by a non-H-preserving flux deviated at most 3%
  > downstream the shock as well as inside the shock along `j = 60` cells […]
  > These deviations are, however, greatly suppressed when second-order
  > reconstruction is employed (Fig. 6c: note that the scale differs from
  > Fig. 6b). This is because these errors are of the order of truncation.

**Why HLLC and Rusanov, when neither is among the papers' fluxes.** They are
what this tier ships. For HLLC the published expectation is Kitamura's own, in
the author-hosted preprint already cited by `bench_carbuncle` (*Assessment of
SLAU2 …*, Computers & Fluids 2016, §3.1.1): *"HLLC behaved like Roe, as
expected (but not actually tested thus far)."* Rusanov's closest listed relative
is HLLE, the paper's group 2. Both of these are **analogies, not citations**,
and are recorded as a provenance weakness in
[`validation/manifest.toml`](../../validation/manifest.toml).

### 1.1 Figure 2 is an image, and that bounds what can be gated

The per-`(ε, M₀)` stable/unstable map the 2009 paper draws for its 12 fluxes is
**Fig. 2, a raster figure**; the text extraction returns only its caption, and
the AIAA PDF is paywalled for a re-render. So there is **no published per-cell
answer** to compare against at `M₀ ≥ 3`, and nothing here is gated on a number
read off a figure. The gates in [§2](#2-pass-bands) are taken from the papers'
*prose*, which is quotable. The stable/unstable map we measure is **recorded,
not gated**.

---

## 2. Pass bands

Fixed before the first run, in the module docs of
[`steady_shock_1d.rs`](steady_shock_1d.rs) and
[`enthalpy_cylinder.rs`](enthalpy_cylinder.rs).

### Part (a), per matrix cell

| id | band | provenance |
|---|---|---|
| **K-A1** | `M₀ < 2` must be `STABLE`, i.e. `res_orders ≥ 3` | source (A) lines 382–384: every scheme is "stable only for low Mach numbers (`M₀ < 2.0`…)", so `M₀ = 1.5` is the one row the paper says *must* work |
| **K-A2** | a cell recorded `STABLE` must still hold the shock: `\|drift\| ≤ 1` cell **and** `\|ρ_out/ρ_R − 1\| ≤ 0.01` | the paper's unstable mode can end with the shock "wiped out", at which point the residual drops to machine zero — a converged residual on an empty grid. K-A2 is what stops that counting as a pass |
| **K-A4** | no NaN, no `ρ ≤ 0`, no `p ≤ 0`, no wall-clock truncation | the paper's instability is an oscillation ("the shock was moving back and forth"), not a blow-up, so a blow-up is a defect in *this* tier rather than a reproduction of the paper |

`STABLE` itself is the paper's own criterion, quoted above: `res_orders =
log₁₀(res₀ / res_tail) ≥ 3`, with `res` the RMS per-step density change over the
50 owned cells. `res_tail` is the **maximum** over the final 10 % of samples,
not the last value, because the paper's AUSM `ε = 0.7` case converged to
`O(10⁻¹¹)` and *then* destabilised — a last-value criterion would score such a
case on a lucky sample at the bottom of a cycle.

**Recorded, not gated:** `STABLE`/`UNSTABLE` at `M₀ ≥ 3` (no published per-cell
answer — §1.1), `res_orders`, the post-shock perturbation
`P = max_{i∈[20,49]} |ρᵢ − ρ_R| / ρ_R` and its growth, and the shock drift.

### Part (b), per flux × `M∞`

| id | band | provenance |
|---|---|---|
| **K-B1** | first order: `max \|H/H₀ − 1\|` over the stagnation line `≤ 0.05` | source (B) line 1289's 3 %, loosened to 5 % because the mesh is not theirs (§4.4). The measured value is always printed, so the margin is visible rather than hidden by a generous band |
| **K-B2** | second order: `max \|H/H₀ − 1\|` **strictly smaller** than the first-order value, for each limiter | source (B) lines 1291–1294, "greatly suppressed". "Greatly" is not a number, so the gate is the direction of the inequality; the ratio is reported |

`H₀ = 1/(γ−1) + M∞²/2` is **exact** in the `a∞ = 1` units the case uses, not a
value sampled from the inflow cell, so the diagnostic cannot be fooled by a
drifting freestream.

---

## 3. Part (a) results

Full matrix: `ε ∈ {0.0, 0.1, … 0.9}` × `M₀ ∈ {1.5, 3, 6, 10, 20}` × `{HLLC,
Rusanov}` × `{none, minmod, MC}` = **300 cells**, each run to the paper's own
budget (`steps × CFL = 20,000`, i.e. 40,000 / 100,000 / 200,000 steps at the
CFL of the paper's Table 1: 0.5 / 0.2 / 0.1). 50 unit cells, `γ = 1.4`,
SSP-RK3 in time, Kitamura's Eq. (6) fixed-mass-flux outflow.

![1-D stability maps](plots/shock_position_maps.png)

| flux + limiter | PASS | STABLE | non-physical | min `res_orders` | worst `pert` growth |
|---|---|---|---|---|---|
| HLLC + none | **50 / 50** | 50 | 0 | 6.30 | 8.5e-5 |
| HLLC + minmod | **50 / 50** | 41 | 0 | 0.44 | 0.69 |
| HLLC + MC | 42 / 50 | 14 | 0 | −0.34 | 2.4 |
| Rusanov + none | 40 / 50 | 40 | 0 | 2.76 | 4.4 |
| Rusanov + minmod | **50 / 50** | 39 | 0 | 0.97 | 0.18 |
| Rusanov + MC | 40 / 50 | 0 | 0 | −0.41 | 3.5 |
| **total** | **272 / 300** | **184** | **0** | | |

A PASS above `M₀ = 1.5` does not mean STABLE: there the gate asks only that the run stays physical and that a
stable cell still holds its shock. Of the 272 passes, 184 are stable.

`S` = stable, `U` = unstable (converged less than 3 orders), `NP` = non-physical.

### 3.1 The paper's central claim is reproduced

**13 of the 30 `(flux+limiter, M₀)` rows have stability that depends on `ε`** —
some `ε` stable and some not, at one fixed Mach number. That is exactly source
(A)'s "or for particular shock positions, depending on the schemes", and it is
the thing no single-`ε` gate in this repo can see. The cleanest example is
Rusanov + minmod, whose unstable cells lie in **the middle, between ε = 0.2 and 0.5**,
at every `M₀` above 1.5:

| `M₀` | ε=0.2 | ε=0.3 | ε=0.4 | ε=0.5 | ε=0.6 |
|---|---|---|---|---|---|
| 3 | 9.26 (S) | 8.27 (S) | **1.27 (U)** | **1.82 (U)** | 9.34 (S) |
| 6 | 8.32 (S) | **1.46 (U)** | **0.97 (U)** | **1.20 (U)** | 12.24 (S) |
| 10 | **2.24 (U)** | **1.49 (U)** | 3.19 (S) | **1.01 (U)** | 12.36 (S) |
| 20 | **2.52 (U)** | **1.75 (U)** | 9.78 (S) | **1.11 (U)** | 12.23 (S) |

(`res_orders`, with the recorded state.) The jump is not marginal: a neighbouring `ε` often converges 3 to 11
orders further. At `M₀ = 3` the post-shock perturbation is 1e-06 and 2e-06 in the stable
cells either side, and 2e-03 inside the band. Before the slopes were limited the band was exactly
ε = 0.4 and 0.5 at `M₀ = 3, 6, 10`, and all ten cells at `M₀ = 20` blew up.

**Four cells that were stable are unstable since the slopes are limited.** They still pass, because above `M₀ = 1.5`
stability is not gated, and the rise of the stable count from 177 to 184 hides them: 11 cells became stable, 10 of
which blew up before.

| cell | `res_orders` before | now |
|---|---|---|
| Rusanov + minmod, `M₀ = 6`, `ε = 0.3` | 5.35 | 1.46 |
| Rusanov + minmod, `M₀ = 10`, `ε = 0.2` | 8.20 | 2.24 |
| Rusanov + minmod, `M₀ = 10`, `ε = 0.3` | 4.92 | 1.49 |
| HLLC + MC, `M₀ = 3`, `ε = 0.2` | 4.23 | 0.01 |

HLLC + minmod shows the mirror image: the unstable cells are at **low** `ε`
(0.0–0.2 at `M₀ = 6, 10`), not in the middle. So the location of the unstable
band in `ε` is scheme-dependent, which is again what source (A) says.

### 3.2 HLLC at first order shows no 1-D instability at all

HLLC + none converges to machine zero (`res_orders` 6.3 to ∞) at **every one of
its 50 cells**, with zero shock drift and a post-shock perturbation that *decays*
(growth factor ≤ 8.5e-5). On the published expectation that "HLLC behaved like
Roe", and with plain Roe being 1-D *unstable* in source (A) unless it carries
the E-fix, we expected to find instability here and did not. Two honest readings,
and this benchmark cannot separate them:

1. this tier's HLLC is entropy-satisfying enough at first order to avoid the 1-D
   mode, which would be a genuinely good result; or
2. 50 cells and 40,000–200,000 steps is not a long enough or fine enough test to
   excite it.

What makes reading (1) more than wishful is that the *same* HLLC, with minmod
added, **does** go 1-D unstable in 9 of its 50 cells — so the test is not simply
blind to the mode. The honest summary is that the 1-D anomaly in this tier is
introduced by the **reconstruction**, not by the first-order flux.

### 3.3 With limited slopes MC survives, but it is still unstable

Until 2026-12-31 the MonotonizedCentral limiter accounted for **44 of the 54 non-physical cells**: Rusanov + MC
died at every `ε` for `M₀ ≥ 6`, and HLLC + MC at every `ε` for `M₀ = 20` and at `ε ≥ 0.6` for `M₀ = 10`. Since
second-order slopes are limited so that face states stay positive, **none does**, and those 44 cells now pass.

**That is survival, not stability.** Only 14 of the 50 HLLC + MC cells converge by 3 orders, and **none** of the 50
Rusanov + MC cells does. MC is still the only limiter that breaks **K-A1**, the one row the paper says must work:
at `M₀ = 1.5` it is unstable for 8 of 10 `ε` with HLLC and for **all 10** with Rusanov, exactly as before.

### 3.4 Rusanov's `M₀ = 1.5` failure is a creeping shock, not the paper's instability

Rusanov + none fails K-A1 at `M₀ = 1.5` for all 10 `ε` — `res_orders` 2.76–2.82,
just under the paper's 3.0. That margin is small enough to be a run-length
artefact, so it was tested rather than guessed: the same 10 cells were rerun at
**6× the paper's budget** (`steps × CFL = 120,000`, 240,000 steps). Committed as
`out/csv/sp1d_rusanov_none_m15_long.csv`.

| | paper's budget (20,000) | 6× budget (120,000) |
|---|---|---|
| `res_orders` | 2.758 – 2.820 | 3.446 – 3.503 → all 10 now `STABLE` |
| shock drift | +4 to +5 cells | **+9 to +10 cells** |
| `pert_final` | 0.113 – 0.116 | **0.275** |

So the residual criterion is satisfied at the longer budget — and the shock has
moved *twice as far*. It is not oscillating: source (A)'s unstable mode is "the
shock was moving back and forth", and this is a monotone creep downstream whose
displacement grows with run length. The drift is also essentially **`ε`-independent**
(+9 or +10 at every `ε`), which the 1-D mode is not. The conclusion recorded in
`summary.json` is therefore *"slow convergence, not instability"* for K-A1, with
the substantive defect being the drift: at the longer budget all 10 cells pass
K-A1 and all 10 then fail **K-A2**, having moved a fifth of the domain.

**This is the diagnostic K-A2 was written for**, and it is the one result here
that would have been missed by implementing the paper's criterion alone. At
`M₀ = 1.5` the density jump is only 1.86, so Rusanov's dissipation is large
relative to the feature it is resolving, and the discrete steady state it is
heading for is not the one the initial condition specifies. Rusanov at low
supersonic Mach number does not hold a stationary shock in place.

### 3.5 The paper's footnote on the internal state is upheld

Source (A)'s footnote says of the intermediate-state rule:

> Though there are some alternative ways to determine internal shock states
> [e.g., all the primitive variables can be given as `u_M = ε u_L + (1−ε) u_R`],
> we confirmed that these have minor effects on our conclusions.

Checked rather than taken on trust. Both first-order columns were rerun with
`--internal primitive`, the footnote's own alternative (committed as
`out/csv/sp1d_*_none_primitive.csv`): **100 cells compared, 0 disagreements** in
recorded state (`S`/`U`/`NP`). The footnote holds here.

### 3.6 Reproduced on a second architecture

The Rusanov + minmod column — the one carrying §3.1's headline `ε`-dependence —
was rerun on `macos-arm64-b`, committed as `out/csv_mac/sp1d_rusanov_minmod_mac.csv`. All
50 cells agreed with the `linux-x86_64` run of 2026-12-05 **byte for byte in
every recorded field except wall time**. That was before the slopes were limited;
the runs of 2026-12-31 were made on `linux-x86_64` only.

### 3.7 Where part (a) is weak

* **50 cells, one resolution.** The paper's grid, and this one. There is no
  refinement study, so nothing here distinguishes "1-D stable" from "1-D
  unstable with a growth rate too slow to see in 2×10⁵ steps" (§3.2).
* **No `ε`-resolved reference to compare against** at `M₀ ≥ 3` (§1.1), so the
  measured map is recorded and only its *structure* — `ε`-dependence existing at
  all — is matched to the paper's prose.
* **SSP-RK3, not the paper's first-order time integration.** Deliberate: the
  measured quantity is a steady state, which the integrator does not set, and
  using the production integrator means the limiter dimension is the only thing
  varying. But it does mean a cell recorded unstable here is unstable *for this
  tier's scheme as shipped*, not for the paper's.
* **Neither flux is in the paper.** §1's analogies are the weakest link in the
  provenance chain.

---

## 4. Part (b) results

Inviscid cylinder, `D = 1`, forebody `x ∈ [−1.25, 0]`, 40 cells/`D` (nx = 50,
ny = 81, odd so one cell row sits exactly on `y = 0` — the stagnation line),
`cfd_ibm` sharp-interface ghost-cell immersed boundary with a free-slip wall, 12,000 SSP-RK3 steps at
CFL 0.5. Geometry, non-dimensionalisation and BCs are **identical to
`bench_carbuncle`'s cylinder** on purpose, so the two diagnostics are measured
on the same flow.

![H/H0 along the stagnation line](plots/enthalpy_stagnation_line.png)

| flux | `M∞` | 1st order `dev_all` | 1st order `dev_down` | K-B1 | minmod `dev_all` | K-B2 | MC | K-B2 |
|---|---|---|---|---|---|---|---|---|
| HLLC | 6 | 1.743e-1 | 4.24e-2 | **FAIL** | 2.726e-2 (0.16×) | **PASS** | 5.197e-2 (0.30×) | **PASS** |
| HLLC | 10 | 2.028e-1 | 4.80e-2 | **FAIL** | 4.130e-2 (0.20×) | **PASS** | 4.550e-2 (0.22×) | **PASS** |
| HLLC | 20 | 2.144e-1 | 5.47e-2 | **FAIL** | 9.892e-2 (0.46×) | **PASS** | 1.600e-1 (0.75×) | **PASS** |
| Rusanov | 6 | 1.135e-1 | 4.10e-2 | **FAIL** | 1.125e-1 (0.991×) | **PASS**, marginal | 9.937e-2 (0.88×) | **PASS** |
| Rusanov | 10 | 1.227e-1 | 4.37e-2 | **FAIL** | 1.257e-1 (1.02×) | **FAIL** | 1.110e-1 (0.90×) | **PASS** |
| Rusanov | 20 | 1.260e-1 | 4.50e-2 | **FAIL** | 8.086e-2 (0.64×) | **PASS** | 9.325e-2 (0.74×) | **PASS** |

**K-B1: 0 of 6 PASS. K-B2: 11 of 12 PASS, 1 FAIL** (before: 1 PASS, 2 FAIL, 9 not evaluable). `dev_all` is
`max |H/H₀ − 1|` over all fluid cells of the stagnation line; `dev_down` is the
same restricted to cells **downstream of** the captured front (more than 2 cells
behind it). All six first-order runs converged cleanly (`res_orders` 7.5–11.8) and
located a front, so these are converged numbers, not truncated ones.

### 4.1 The deviation is real, and it is concentrated inside the shock

`dev_all = dev_shock` in five of the six columns: the worst `H` error is inside the
captured shock. For Rusanov at `M∞ = 20` it lies just ahead of the ±2-cell band around the
front. It is never downstream. Against source (B)'s 3 %:

* **inside the shock**: worst 2.14e-1, i.e. **7.1× the paper's figure**;
* **downstream of the shock**: worst 5.47e-2, i.e. **1.8× the paper's figure**.

The paper's 3 % covers both regions in one number ("downstream the shock as well
as inside the shock"). Our downstream value is the same order as theirs on a
completely different mesh, which is reassuring; our in-shock value is not. The
likely reason is in §4.4 — their 48 × 120 grid is body-fitted and ours is
Cartesian with a staircased immersed boundary, so our captured shock is oblique
to the mesh almost everywhere, which is the configuration that generates the
most `H` error.

**K-B1 fails as specified, and the band is not being widened.** Reporting the
split is not a re-gate: `dev_all` is what K-B1 is declared on and it fails
2.3–4.3× over. The split is reported because the paper distinguishes the two
regions and because it localises the defect for whoever fixes it.

### 4.2 Second order mostly reduces the peak error

K-B2 asks that the largest deviation at second order is smaller than at first order. It is in 11 of 12 cases, by
4.9 to 6.4 times for HLLC at `M∞ = 6, 10` with minmod, and by much less for Rusanov. Read these passes with care:

- **None of the second-order runs has settled.** Their residual falls by 0.9 to 2.9 orders, against 7.5 to 11.8 at
  first order. The deviation is that of a flow still moving.
- **Rusanov + minmod at `M∞ = 6` is a marginal, unsettled PASS, and no evidence that the scheme improved.** The ratio
  is 0.991 against a limit of 1; the old record was a FAIL at 1.038. With the slope limit but the earlier no-slip wall
  it was 1.031, a FAIL. The run did not blow up before, so "stays physical now" is not the reason. Its residual falls
  by 2.8 orders, against 11.7 before. The change was not predicted, and its cause is not known. K-B2 asks for a run
  that stays physical and completes its steps; the residual is reported, not gated, so the unchanged gate gives PASS.
- **Rusanov + minmod at `M∞ = 10` still fails**, by 2% (before 14%).

#### What changed on 2026-12-27

Two faults were corrected, one after the other. No band changed.

| check | 2026-12-05 | body faces sealed at second order | free-slip wall as well |
|---|---|---|---|
| K-B1 HLLC `M∞` 6 / 10 / 20 | 0.157 / 0.195 / 0.226, FAIL | same | 0.174 / 0.203 / 0.214, FAIL |
| K-B1 Rusanov 6 / 10 / 20 | 0.114 / 0.122 / 0.127, FAIL | same | 0.114 / 0.123 / 0.126, FAIL |
| K-B2 HLLC 6, minmod | 0.53×, PASS | 0.62×, PASS | 0.22×, PASS |
| K-B2 Rusanov 6, minmod | 0.64×, PASS | 1.03×, **FAIL** | 1.04×, FAIL |
| K-B2 Rusanov 10, minmod | 0.64×, PASS | 1.08×, **FAIL** | 1.14×, FAIL |
| the other nine K-B2 | non-physical, FAIL | same | same |

- The second-order flux let gas cross the cylinder faces.
- The cylinder had a no-slip wall, which has no meaning in inviscid flow.

### 4.3 What changed on 2026-12-31

| K-B2 check | before | now | why |
|---|---|---|---|
| nine checks: all six with MC, minmod with HLLC at `M∞ = 10, 20` and Rusanov at 20 | FAIL, non-physical | PASS, 0.20× to 0.90× | limited slopes keep the run physical |
| Rusanov 6, minmod | FAIL, 1.038× | PASS, 0.991× | marginal, unsettled, not predicted; see §4.2 |
| Rusanov 10, minmod | FAIL, 1.14× | FAIL, 1.02× | |
| HLLC 6, minmod | PASS, 0.22× | PASS, 0.16× | |

The six first-order runs were repeated in the same jobs and give the same numbers. The four second-order HLLC cases
of [`bench_carbuncle`](../bench_carbuncle/README.md) changed in the same way.

### 4.4 What part (b) does not prove

* **The mesh is not the paper's.** Kitamura's Fig. 6 is a 48 × 120 body-fitted
  grid; this is a uniform Cartesian grid with a staircased immersed boundary.
  The *shock* is captured in the interior in both cases, which is where the `H`
  error is generated, so the comparison is meaningful — but the 3 % figure is a
  guide to the order of magnitude, not a number to match. That is why K-B1's
  band is 5 %, and why K-B2, a self-comparison on *this* mesh, carries most of
  the weight.
* **No `H`-preserving flux is tested in this benchmark.** The paper's sharpest
  statement — that `H`-preserving fluxes are flat across the shock where
  non-preserving ones oscillate — is not checked here because this benchmark's
  declared matrix covers only HLLC and Rusanov (as specified by the goal).
  `AusmPlusUp` has since merged on `main`, so extending part (b) to compare
  `AusmPlusUp` against HLLC and Rusanov is a clean follow-up. Part (b) as
  committed measures only the non-preserving branch, establishing the *size* of
  the error.
* **The paper itself ranks this property last.** Source (B)'s own summary
  (extraction lines 1819–1820): *"properties 1 and 3 are crucial, whereas
  property 2 is seemingly preferred to predict hypersonic surface heating
  accurately."* Property 2 is total-enthalpy preservation — the one measured
  here. So a K-B1 FAIL is **not** by itself evidence that this tier will get
  hypersonic heating wrong; that is what part (c) would measure, and it is
  withheld. Taking the K-B1 FAIL as a heating verdict would overclaim.
* **Inviscid, one resolution.** 40 cells/`D` only, no refinement, so the
  deviation is not shown to be of truncation order on *this* mesh the way the
  paper argues for theirs.

---

## 5. Part (c): WITHHELD

The parent goal makes part (c) conditional — *"Once
`cfd-efvm-isothermal-wall-heatflux` has merged"*. It has not.

**Evidence, re-checked 2026-12-06 against `origin/main` at `10f1d94`:**

* no `origin/auto/cfd-efvm-isothermal-wall-heatflux` remote branch exists, and
  no isothermal-wall heat-flux BC has merged onto `origin/main`;
* `crates/cfd_boundary` ships `SlipWall` and `NoSlipWall`, and **neither carries
  a wall temperature or a wall heat flux**. There is no isothermal-wall BC to
  impose `T_w`, so there is no `q_w` to read out;
* the only `isothermal` string anywhere under `crates/` on `origin/main` is in
  `cfd_solver/src/viscous_tests.rs`, a unit test.

So part (c) is **WITHHELD for a missing dependency**, not attempted and not
estimated. No number for it appears anywhere in this benchmark, and
`out/json/summary.json` records the status and this reason in its `part_c` key
so the absence is machine-readable rather than silent.

### 5.1 The specification, so the successor does not re-derive it

Read out of source (B) for whoever picks this up — the conditions are fully
specified in the paper and need no guessing:

| quantity | value | where in source (B) |
|---|---|---|
| geometry | 2-D blunt body, `r = 20 mm` (Nagoya University Shock Tunnel) | lines 1376–1378 |
| `M∞` | 8.1 | line 1379 |
| `p∞` | 370.7 Pa | line 1379 |
| `T∞` | 63.73 K | line 1380 |
| `Re` (on `r = 20 mm`) | 1.3 × 10⁵ | lines 1380–1381 |
| wall | no-slip, **isothermal `T_w = 300 K`** | lines 1381–1382 |
| baseline grid | 160 × 160, `Re_cell = 1.3` | line 1675 |
| grid criterion | `Re_cell ≲ 3` | lines 1675–1676, citing Klopfer & Yee, AIAA Paper 88-0233 (1988) |
| reference heat flux | `q_FR = 17.5 W/cm²` | lines 1702–1705 |
| reference | Fay & Riddell, *J. Aeronautical Sciences* **25**(2):73–85 (1958) | ref. [42], line 2102 |
| `γ`, `Pr` | 1.4, 0.72 | parent goal |

The paper's finding to gate against (lines 1702–1708): only AUSM and AUSMPW
(group 4) reached the Fay–Riddell stagnation value with smooth distributions;
HLLE, van Leer and Hänel were smooth but **underpredicted**. With this tier
shipping HLLC and Rusanov, an underprediction is the expected outcome, and the
measurement that matters is how it converges with `Re_cell` over the goal's
`0.5 – 10` range — which on a Cartesian immersed boundary is exactly the risk the
Chief-of-Staff review flags from Gnoffo & White 2004: *"stagnation heating is
very sensitive to algorithm options and to grid alignment; Cartesian immersed
boundaries are our version of that risk, so wall-heating convergence must be
shown, not assumed."*

---

## 6. Followups

Recorded here and emitted as proposed goals; **none of them is fixed in this
PR**, which stays inside this directory.

1. **MC limiter at low supersonic Mach number** (§3.3). It stays physical since
   2026-12-31, but it is the only limiter that breaks K-A1, and few of its cells
   converge. A change to this tier's reconstruction, not to a benchmark.
2. **Rusanov's low-Mach stationary-shock drift** (§3.4). `M₀ = 1.5`, drift
   growing to +10 cells of 50 at 6× the run-length budget, `ε`-independent.
3. **Part (c)**, once an isothermal wall BC exists (§5), with §5.1 as its spec.
4. **An `H`-preserving flux arm in part (b)** (§4.4) — `AusmPlusUp` is now
   merged on `main`; extending part (b) to run `AusmPlusUp` alongside HLLC and
   Rusanov would test the other branch of Kitamura 2010's comparison.

---

## 7. Run strategy

```text
python3 examples/bench_shock_position/sweep.py --build
python3 examples/bench_shock_position/sweep.py --run     # 15 independent jobs
python3 examples/bench_shock_position/sweep.py --plot    # summary.json + plots
python3 examples/bench_shock_position/sweep.py --check    # print the verdicts
```

The matrix is **hundreds of short processes with no dependencies between them**,
so `--run` fans it out: one job per `(flux, limiter)` column of part (a) and per
`(flux, M∞)` column of part (b), 15 jobs, each writing its own CSV. A job that
dies loses only its own column. `--run` prefers `mac-run` and falls back to
`qsub -q sim`; `--local` forces the fallback.

Every run carries a hard per-case wall-clock cap (`--max-seconds`, 600 s for
part (a) and 900 s for part (b)) recorded as `stop_reason` in the CSV. A case cut
short is **never** scored as a pass: part (a) gates it as a K-A4 FAIL and part
(b) invalidates both gates for that column.

### 7.1 How this run was actually executed

Both Macs were unusable when part (a) started — `mac-run --status` reported
`macos-arm64-a BAD cargo -V failed/hung: timeout` (the known wedged-launcher fault) and
`macos-arm64-b active=4/4`, all slots taken by other fleet workers; `mac-run` exited
with *"no free slot on macos-arm64-b within 900s — run locally via qsub instead"*. So
the production matrix ran on **linux-x86_64 (x86_64-linux)** through
`qsub -q sim`, 8 + 6 + 1 concurrent jobs. macos-arm64-b freed a slot later and was used
for the cross-architecture check in [§3.6](#36-reproduced-on-a-second-architecture).
Per-column wall times are in `summary.json` (`secs_total`); the whole 300-cell
part (a) matrix is 1872 s (31.2 min) of single-core time and part (b) 528 s
(12.6 min), which is why fanning it out matters: wall clock for the whole thing
was under 12 minutes.

### 7.2 Why this is not wired into `validation/run.sh`

Same reason as `bench_carbuncle`, and the manifest entry records it from the
other side. The declared, reproduced result **contains FAILs** — that is the
deliverable — and both binaries exit non-zero on a FAIL so the verdict is
visible in a terminal. `run.sh` is a `set -e` gate whose contract is "non-zero
exit = a number left its band", so wiring this in would either wedge the whole
set red forever on FAILs that are the point, or require suppressing the exit
code and thereby reporting green over a recorded FAIL. The entry carries
`run_by_run_sh = false`; re-run it on demand with §7's commands.

---

## 8. Files

| path | what |
|---|---|
| [`steady_shock_1d.rs`](steady_shock_1d.rs) | part (a); bands K-A1/A2/A4 in its module docs |
| [`enthalpy_cylinder.rs`](enthalpy_cylinder.rs) | part (b); bands K-B1/B2 in its module docs |
| [`sweep.py`](sweep.py) | `--build` / `--run` / `--plot` / `--check` |
| [`bench.toml`](bench.toml) | registry fragment; the `examples/VALIDATION.md` row is generated from it (see §8.1) |
| `out/csv/sp1d_*.csv` | part (a), one file per column, + the two `--internal primitive` and one 6× run-length diagnostic |
| `out/csv_mac/` | the §3.6 cross-architecture rerun |
| `out/csv/enth_*.csv` | part (b), one file per `(flux, M∞)` |
| `out/profiles/H_*.csv` | `H/H₀` along the stagnation line, per run |
| [`out/json/summary.json`](out/json/summary.json) | every number §3–§5 quote, reduced from the CSVs by `sweep.py --plot` |
| `plots/*.png` | regenerated by `sweep.py --plot` from committed files only |

### 8.1 Registration in `examples/VALIDATION.md`

`examples/VALIDATION.md` is a **generated** file driven by
[`bench.toml`](bench.toml) via `python3 tools/registry.py index`. The row for
`bench_shock_position` is generated from `out/json/summary.json` (with the one
declared `quote` for part (c)'s WITHHELD reason) and passes
`python3 -I tools/registry.py check` on `origin/main` (`10f1d94`).
