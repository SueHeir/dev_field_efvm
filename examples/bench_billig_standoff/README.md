# bench_billig_standoff — Billig bow-shock standoff and shape, 2-D cylinder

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

## Provenance — READ THIS BEFORE TRUSTING THE REFERENCE

The primary source is

> F. S. Billig, "Shock-wave shapes around spherical- and cylindrical-nosed
> bodies", *Journal of Spacecraft and Rockets* **4**(6):822–823, 1967.
> DOI [10.2514/3.28969](https://doi.org/10.2514/3.28969).

**I could not read it.** `doi.org/10.2514/3.28969` resolves (HTTP 302) to
`arc.aiaa.org/doi/10.2514/3.28969`, which returns **HTTP 403** to every
automated request — both the landing page and the `/doi/pdf/` route, with and
without a browser user agent (checked 2026-12-05). The Semantic Scholar and
OpenAlex records for the DOI confirm the citation but carry **no abstract**
(`"elided by the publisher"`), `openAccessPdf: CLOSED`, `has_fulltext: false`.
An NTRS citation search for the title returns `total: 0`. No copy exists in
`~/papers-relevant` or `~/nas-papers`. A Utah State lecture PDF that cites it
fails with an expired TLS certificate.

Consequences, stated plainly:

| What the goal asked for | Status |
|---|---|
| correlation **form** read out of the paper | **not from the paper** — read from secondary sources that print it while citing Billig 1967 |
| **coefficients** read out of the paper | **not from the paper** — same; cross-checked across three independent sources (below) |
| paper's **stated validity range** | **NOT OBTAINED.** No source consulted quotes a Mach range from Billig |
| paper's **own accuracy claim**, as the justification for the pass band | **NOT OBTAINED.** There is no quotation to give. The band below is therefore justified by something else, and says so |

### What the coefficients actually rest on

The cylinder standoff coefficients `0.386` and `4.67` appear verbatim, attributed
to "Billig, 1967", in independent sources, and agree with each other to three
decimals when evaluated at M = 2, 3, 5, 8, 12:

- a 2026 arXiv preprint on neural shock segmentation (arXiv:2609.17593) prints
  both the standoff and the curvature correlations and the hyperbola as its
  Eqs. 8–9, citing Billig;
- a 2026 arXiv preprint on a physics-informed SUPG framework for inviscid flow
  over a cylinder (arXiv:2608.14883) tabulates `Δ/R` at M = 2, 5, 8, 12 from the
  correlation;
- an open shock-tube/bow-shock solver repository
  (`github.com/badrelsayedNYU/shock-tube-solver`) prints
  `Δ/R = 0.386 exp(4.67/M∞²) (Billig, 1967)` and calls it "a curve fit to
  experimental data, not an exact solution".

One search result claimed `4.76` rather than `4.67` for the cylinder exponent.
**No page actually read here printed `4.76`**; three printed `4.67`, so `4.67` is
used. This is exactly the kind of ambiguity a primary read would settle, and it
is left recorded rather than resolved.

Also recorded: the widely-quoted **sphere** correlation `Δ/R = 0.143 exp(3.24/M²)`
is attributed by at least one peer-reviewed source (Phys. Lett. A,
[S0375960123005650](https://www.sciencedirect.com/science/article/abs/pii/S0375960123005650))
to **Ambrosio & Wortman (1962)**, not to Billig. This benchmark is a **cylinder**
case and does not use the sphere form, but the attribution confusion is a reason
to treat all "Billig" coefficients circulating in the literature with suspicion.

The correlation as used here, for a **cylinder** (`R` = body radius,
`M` = freestream Mach number):

```
standoff          Δ/R   = 0.386 exp(4.67 / M²)
shock curvature   R_c/R = 1.386 exp(1.8 / (M−1)^0.75)
shock shape       x_s(y) = −(R + Δ) + R_c cot²μ [ √(1 + (y tanμ / R_c)²) − 1 ]
                  μ = asin(1/M)   (freestream Mach angle)
```
with the cylinder centred on the origin and the flow along `+x`, so the windward
stagnation point is at `x = −R` and the shock vertex at `x = −(R + Δ)`.

`benchmarks.csv` in the fleet literature artifacts also carries these numbers.
They were **not** taken from there; it is cited only to note that its own README
flags its target numbers as "from memory, not re-read from the PDFs", which is
precisely why this was re-derived from print sources and why the gap above is
recorded instead of hidden.

### What the pass band is justified by, since the paper's claim is unavailable

`BAND_REL = 5 %` on `Δ/R`. Justification, in order of weight:

1. It is the band the fleet CFD literature review proposes for this benchmark
   (V11), explicitly labelled there as *"my suggestion, not values from the
   sources"*.
2. It is **wider** than every independent published CFD-vs-Billig agreement this
   benchmark was able to cite — "within approximately 2 %" at three hypersonic
   Mach numbers (arXiv:2608.14883), "within 1–2 % at M = 6–8" rising to "+6.8 %
   at M = 2" (the NYU solver) — so it is not a band chosen to be easy at the high
   Mach end.
3. It is **not** Billig's own accuracy claim and is not presented as one.

**This band is the weakest link in the benchmark.** Replacing it with the paper's
own stated accuracy is a tracked follow-up, not a detail. Until that happens, a
`PASS` here means "agrees with a widely-reused correlation to 5 %", not "agrees
with Billig's data to within Billig's stated uncertainty".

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

`Δ(t)` is sampled every 25 completed RK3 steps. The run stops when the
peak-to-peak of the trailing 60-sample window, relative to its mean, falls below
`1.5 × 10⁻³` — and **not before** 10 domain flow-through times
`(x_hi − x_lo) R / u∞` have elapsed. The flow-through floor is the important
half: an early version of this benchmark satisfied a 3 × 10⁻³ peak-to-peak gate
at 7 flow-throughs while `Δ(t)` was still drifting monotonically upward, which is
a slow drift passing a short-window test, not a plateau. A case that reaches
`max_steps` without settling is reported **UNSTEADY** and is excluded from the
verdict rather than averaged.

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
| `rough_cells` | `max |x_s(j−1) − 2x_s(j) + x_s(j+1)| / Δx` over rows within 1 R of the stagnation line | a carbuncle buckles the front by `O(Δx)` row to row; a smooth hyperbola gives `≈ Δx/R_c`, which is ≤ 0.03 cells at these resolutions |

Flag thresholds are `0.5` cell for both `rough_cells` and `asym_cells` — an order
of magnitude above the locator's sub-cell quantisation noise and an order of
magnitude below a real carbuncle, and **not** fitted to any result here. A Mach
point flagged on the finest grid is reported **WITHHELD**, never `PASS`.

---

## Running

```bash
python3 examples/bench_billig_standoff/sweep.py generate   # 30 per-case TOMLs
python3 examples/bench_billig_standoff/sweep.py start      # build + run on the Mac minis
python3 examples/bench_billig_standoff/sweep.py graph      # aggregate -> plots -> PASS/FAIL
python3 examples/bench_billig_standoff/sweep.py            # all three, in order
```

`start` shards the 30 cases across the healthy Mac minis by cost (one `mac-run`
per host, each running cases N-way in parallel) and pulls the CSVs back. `graph`
needs numpy + matplotlib, which on elizabeth-hpc live in `$BENCH_PYTHON`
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
| `data/shape_<tag>.csv` | `x_s(y)` front for every row | **yes** |
| `data/history_<tag>.csv` | `Δ/R(t)` transient | **yes** |
| `data/summary.csv` | per-Mach grid study + verdict | **yes** |
| `data/crosschecks.csv` | scheme cross-checks at `R/Δx = 40` | **yes** |
| `plots/*.png` | the five committed figures | **yes** |

---

## Results

<!-- RESULTS -->

---

## Where this is weak

Stated plainly, worst first.

1. **The reference is a correlation, not data.** Billig's relations are a curve
   fit to his own shock photographs. Agreeing with them to 5 % proves agreement
   with a fit, not with a measurement, and carries none of the fit's own
   uncertainty — which, as recorded above, could not be obtained. Lobb (1964) and
   Nonaka (2000) hold actual measured standoff data and are the proper next
   reference.
2. **The pass band has no primary-source justification.** See
   [Provenance](#provenance--read-this-before-trusting-the-reference). The band
   is a reviewer's suggestion cross-checked against third-party CFD comparisons.
   This is the single thing most worth fixing.
3. **Perfect gas, so there is no real-gas standoff reduction.** At the Mach
   numbers that matter for entry, vibrational excitation and dissociation raise
   the post-shock density and **shrink** the standoff substantially below the
   perfect-gas value — the Hornung (1972) / Wen & Hornung (1995) effect. Billig's
   correlation is itself a perfect-gas (cold-flow wind-tunnel) fit, so the
   comparison here is self-consistent, but **neither side is re-entry physics**.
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
6. **Transverse and downstream boundaries are zero-gradient.**
   `SupersonicOutflow` on both `y` faces at `±3 R` is a pragmatic choice; the bow
   shock crosses them obliquely and some reflection is possible. The three
   comparison stations are at `|y| ≤ 1.5 R`, well inside, but the far-field shape
   beyond `|y| ≈ 2 R` in the committed shape plot should not be read as
   converged. The downstream boundary at `x = 2 R` is only `1 R` behind the
   cylinder base, where the near wake is subsonic; nothing in this benchmark
   measures the wake, and the forebody is supersonic so it cannot be fed from
   there, but the base region in the committed fields is not a result.
7. **Two dimensions only, and one body shape.** This is a cylinder (planar) case.
   The sphere (axisymmetric) half of Billig's note is not exercised at all, and
   this repo has no axisymmetric solver path.
8. **Inviscid, so nothing here tests wall heat flux or skin friction** — the
   quantities that actually matter for a heat shield. That is rung 2 (Fay–Riddell,
   Wieting) and is untouched by this benchmark.
9. **One freestream state.** `p∞`/`T∞` are fixed; only the Mach number varies.
   The correlation is a function of Mach number alone, so this is consistent, but
   it means nothing here tests Reynolds- or temperature-dependent behaviour.

## License

MIT OR Apache-2.0
