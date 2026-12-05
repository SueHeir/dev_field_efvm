# bench_oblique_shock — attached oblique shock on a wedge: Mach–θ matrix, grid ladder, one near-detachment probe

**Evidence tier: Analytical.** Every reference number is a closed form evaluated
at machine precision from Anderson2006, 2nd ed., by equation number. No
experiment, no other code's output, no table lookup, nothing from
`benchmarks.csv`, nothing from memory.

**Status: GATE PASS — 10/10 gated cases, 8/8 bands each** (6-case Mach–θ matrix
at n_x = 64 + a 4-level grid ladder at M₁ = 3, θ = 20°), plus a near-detachment
probe at θ/θ_max = 0.98 that also passed 8/8 and is **not part of the gate** by
the declaration in §5.1 made before it ran, and a 6-rung cell-aspect-ratio arm
(§5.3) that is reported and not gated either. Run 2026-12-05; every one of the
17 cases has now been produced on **both** Macs, and the committed JSONs are the
first round's — see §7.1 and [RECHECK.md](RECHECK.md).

**There is one mesh rule, and the defective one is deleted from the tree.** The
β error bar here is set by how many wall-normal cell rows the exact wave climbs
across the fit window. The rule attempt 5 shipped clamped the wall-normal extent
and floored `ny` at 24 with `dy = dx`, so at M₁ = 5 the wave climbed only
**6.3** rows and the detector's own spread was **1.012°/1.064°** — 4× band B1's
0.25°, i.e. the instrument error exceeded the band it was being judged against.
Attempt 6 (`cfd-efvm-oblique-shock-m5-row-floor`) fixed `main.rs` to size the
wall-normal extent *and* resolution from the exact wave, so the shock crosses a
**declared 32 rows** at every (M₁, θ) — but then pinned nine of its eleven
cases, the whole ladder included, to the old rule via
`--mesh-sizing legacy-clamped`:

| M₁ = 5, n_x = 64 | rows crossed | detector spread | Δβ | fit columns |
|---|---|---|---|---|
| θ = 10°, clamped | 6.3 | 1.0115° | +0.0077° | 31 of 39 |
| θ = 10°, **wave-scaled** | **32.3** | **0.0210°** | **−0.0021°** | **38 of 38** |
| θ = 20°, clamped | 6.8 | 1.0645° | +0.2295° | 32 of 39 |
| θ = 20°, **wave-scaled** | **32.3** | **0.0143°** | **−0.0008°** | **38 of 38** |

**This attempt retires the clamped rule outright** — no `--mesh-sizing` flag, no
sizing column in `cases.tsv`, no code path that reproduces it (it survives only
as the unit test `the_retired_clamped_rule_starved_the_detector_at_m5`) — and
re-runs **all eleven** matrix, ladder and probe cases on the one rule. Measured:
every gated case now crosses **32.3 rows** (36.9 at n_x = 192, where the
square-cell count wins) and the detector spread across the whole gated table is
**0.0007°–0.0321°**, against 0.002°–1.064° before; the worst case is now 7.8×
*inside* band B1 where it was 4.3× outside it. **Band B1 was not touched, and no
band anywhere was changed.**

**The ladder still cannot measure an order of accuracy in β. That is this
attempt's headline, and it is a negative result.** With every rung at ≥ 32
crossed rows, |Δβ| fits **p = 0.68** while the detector's own spread falls at
**p = 3.13** — the instrument converges 4.6× faster than the quantity, which is
the signature of a number tracking a shrinking noise floor. Only 1 of the 4
rungs has |Δβ| above the spread measured *at that rung*, and only by 1.03×.
Retiring the clamped rule cut the spread 6× at n_x = 64 but cut |Δβ| 19×, so the
ratio moved the **wrong** way: fixing the instrument made β better *agreed* and
no better *resolved*. No order in β is quoted and none is gated. What the ladder
does measure is the post-shock jumps — **ρ₂/ρ₁ at p = 1.72 and M₂ at p = 2.30**,
where a captured-shock-dominated error on a formally 2nd-order MUSCL + TVD-RK3
scheme belongs — reported, **not gated**. p₂/p₁ comes out at **p = −1.08**, its
error growing over the four levels while staying three orders inside band B2;
published as measured, with no level dropped to straighten the fit.

**Read [RESULTS.md](RESULTS.md) §1.1 and §2.1 before citing that PASS.** Two
further things the table measured that the verdicts still do not say:

* **9 of the 10 gated cases have |Δβ| below their own detector spread.** The β
  agreement is as good as the instrument can see and no better claim is
  supported; the detector spread, not Δβ, is the error bar almost everywhere
  here;
* the ladder's residual floor is **1.44e-3, 5.75e-3, 3.37e-3, 4.85e-3** at
  n_x = 64 → 192: a 3.4× end-to-end ratio over a 4.0× max/min span, **not
  monotone**, and worst at n_x = 96 rather than at the finest level. Attempt 5's
  clean "the residual floor gets **13.5× worse** with refinement" — measured on
  the clamped rule's square cells, and still quoted by attempt 6 — is therefore
  **withdrawn** (§6 weakness 3). The physical point it was attached to survives
  — the leading-edge corner singularity has no length scale to refine — but the
  number does not. The 6-rung aspect arm (§5.3) then answers whether wall-normal
  stretching suppresses that floor with a flat **no**: the floor is not monotone
  in dx/dy across 0.97–10.0, exactly one rung reached machine level (1.935e-14,
  at the dx/dy the mesh rule itself picks, reproduced to the digit on two hosts
  under two labels), and *why that one mesh converges where its neighbours
  1.5× coarser and 1.4× finer in y do not is recorded as unexplained*.

No band was changed in response to any of this. **Attempt history and scope: see
[STATUS.md](STATUS.md).**

---

## 1. Scope

This is the **seventh** attempt at this gate (counted as STATUS.md counts them),
and the fourth to report. Attempts one to three
(`cfd-efvm-oblique-shock-wedge`, `-retry`, `-retry2`) all ended with no status
line; the third had actually *finished* eleven cases and still reported nothing.
The fourth (`cfd-efvm-oblique-shock-one-point`, PR #31) deliberately landed the
smallest thing that is still a gate — **one** case, M₁ = 3, θ = 20°, n_x = 64, a
fixed 8000-step budget, 8/8 bands PASS.

Attempt five (`-mach-theta-matrix`) added the matrix, the ladder and the probe.
Attempt six (`-m5-row-floor`) found the defect in their shared instrument — the
β detector was resolution-starved at M₁ = 5 — and fixed it in `main.rs`, but
applied the fix to only two of the eleven cases, leaving the other nine
(including the whole ladder) pinned to the superseded rule.

**This attempt retires that rule.** There is now exactly one mesh rule, no
`--mesh-sizing` flag, and all eleven matrix/ladder/probe cases are re-run and
re-reported on it; it also adds a six-rung cell-aspect-ratio arm (§5.3) to test
weakness 3's attribution of the residual limit cycle. It **adds no physics and
changes no band**: the solver, the reference relations of §3, the β extraction of
§4 and the bands B1–B8 of §5 are the landed ones, applied unchanged.

| | |
|---|---|
| **Mach–θ matrix** | M₁ ∈ {2, 3, 5} × θ ∈ {10, 20}°, at **one** resolution, n_x = 64 — 6 cases |
| **grid ladder** | n_x ∈ {64, 96, 128, 192}, **four** levels, on the already-gated point (M₁ = 3, θ = 20°) **only** |
| **near-detachment probe** | **exactly one** point — M₁ = 3, θ = 33.39° = 0.98 θ_max. See §5.1: its bands are evaluated and published unchanged, and it is declared a *probe* rather than a gate **before it ran**. |
| gated quantities | β, p₂/p₁, ρ₂/ρ₁, M₂, per case |
| stopping rule | a fixed RK3 step count per case, plus a hard wall-clock cap that **fails** band B8 if it fires |
| **cell-aspect-ratio arm** | **six** rungs at M₁ = 5, θ = 20°, n_x = 64 with `n_y` forced so dx/dy spans 0.97–10.0. See §5.3: declared a *diagnostic arm* rather than a gate **before it was judged**, because it measures the residual and its coarse rungs are deliberately below what the β detector can resolve. |
| gated cases | the 6 matrix cells + the 4 ladder levels = **10**. The probe and the six arm rungs are published with the same bands and the same arithmetic, and excluded from the exit code only. |
| total | 17 cases, 850 s predicted, one JSON each |

Still explicitly **not** here:

* no second resolution for the matrix — the ladder is on the gated point only, as
  the goal specifies, so the matrix supports no grid-convergence claim of its own;
* no bisection, and no search of any kind: the near-detachment θ is one declared
  number, not the output of a hunt for the point where the solver breaks;
* no residual-target stopping rule (see below).

### 1.1 Where every budget came from

The three attempts that died with no status line each died with a case table
they had not sized. This one sizes the table first, from the landed measurement
rather than from a guess. [`size_cases.py`](size_cases.py) reads
`results/onepoint_m3_t20_n64.json` and writes [`cases.tsv`](cases.tsv); nothing
downstream chooses a budget.

* **Settling time.** Every case is given **the same 20.5918 streamwise
  flow-throughs** that the landed run recorded (`run.flow_throughs`) — the
  budget over whose last quarter β moved 1.49 × 10⁻⁵°, four orders below the
  detector's own spread. The physical settling time is the thing being held
  fixed across the table, not the step count.
* **Converted to steps by the solver's own CFL rule.** GRASS's acoustic CFL
  *sums* the per-axis wave speeds, so with the freestream state setting the
  maximum and `dz = dx`,

  ```text
    λ  = (V₁cosθ + a₁)/dx + (V₁sinθ + a₁)/dy + a₁/dx ,   dt = CFL/λ
  ```

  which on the square-cell mesh the landed run used collapses to
  `dt = CFL·dx / (V₁(cos θ + sin θ) + 3a₁)` and
  `steps(T_ft) = T_ft · (n_x/CFL) · (cos θ + sin θ + 3/M₁) / cos θ`. **Every
  case here has dy < dx**, so the general form is the one used and the collapsed
  form is kept only as an independent check that generalising to `dy ≠ dx` did
  not change the isotropic answer (`size_cases.py` asserts the two agree).

  This is **not** fitted: `size_cases.py` asserts the rule reproduces the landed
  run's 8000 steps to better than one step and its `sim_time` to 10⁻⁴ relative,
  fed that run's own recorded mesh. If the solver's dt rule ever changes, that
  assert fires rather than the table silently drifting.

  One consequence worth saying out loud: because the mesh rule refines the
  wall-normal direction, `dt` is smaller than it was under the superseded rule
  and **every case now costs more steps for the same physical settling time** —
  `matrix_m3_t20_n64` goes from 8000 steps to 11851. Nothing was traded away to
  pay for that; the whole table is still 14 minutes serial.
* **Cost, and the cap.** 5.742 × 10⁻⁷ s per cell-step, from the landed
  `wall_secs` on Elizabeths-Mac-Mini. Each case's hard cap is 8× its predicted
  cost (floor 60 s). A case that hits the cap stops with
  `stop_reason = wall_clock_cap`, which **fails band B8** — so the cap can never
  rescue a result or be mistaken for a completed budget. It exists so one
  pathological case cannot eat the sweep, which is what a near-detachment point
  might have done.

The residual is still measured every step and published in full, and still
**does not decide when a run stops**. The third attempt measured why: on this
problem the density residual typically floors on a bounded limit cycle a few
flow-throughs in, so a residual target makes the run length a search with no
guaranteed answer. A fixed step count costs the same every time on every host.

**If a fixed budget does not steady the shock, that is the deliverable** for that
case: the residual history, the measured β drift and "not converged in N steps"
are the result, and `sweep.py` reports them as the finding rather than extending
the budget.

---

## 2. The problem, and the frame it is solved in

A wedge of half-angle θ in a Mach-M₁ stream is solved **in the frame of the
wedge surface**. The lower boundary (y = 0) is an inviscid slip wall aligned
with +x; the inflow arrives at angle −θ to it:

```text
  u₁ = M₁ a₁ cos θ        v₁ = −M₁ a₁ sin θ
```

so the wall turns the flow through exactly θ and the attached shock springs from
the leading edge at the origin.

```text
                              SupersonicInflow (freestream, exact)
       ┌────────────────────────────────────────────────┐
  in-  │ ↘ M₁                                          │
  flow │  ↘                            shock ___-----  │ supersonic
       │   ↘                     ___----                │ outflow
       │          ___----                               │
       │ _----          post-shock: V ∥ wall, M₂        │
       └────────────────────────────────────────────────┘
                    SlipWall  (the wedge surface)
```

This is the same physical problem as a wedge in an axis-aligned stream, rotated
by θ, and it is the right frame for a Cartesian finite-volume mesh: the wedge
surface becomes a **mesh-aligned** slip wall, which `cfd_boundary::SlipWall`
represents exactly. No immersed boundary, no cut cells. The shock in this frame
makes angle (β − θ) with the wall, so

```text
  β_measured = θ + atan(dy_shock/dx)
```

Freestream: p₁ = 101325 Pa, ρ₁ = 1.225 kg/m³, γ = 1.4, R = 287.058 J/(kg·K),
inviscid. Scheme: HLLC + MUSCL(minmod) + TVD-RK3, CFL 0.4.

---

## 3. The reference relations — Anderson2006, by equation number

Source: J. D. Anderson, Jr., *Hypersonic and High-Temperature Gas Dynamics*,
**2nd ed.**, AIAA Education Series, **2006**, DOI `10.2514/4.861956`
(`Anderson2006` in the fleet bibliography). Read from the local copy at
`cfd_literature/nas_pdfs/scidb_10.2514_4.861956.pdf`. All equations are from
**§2.2, "Hypersonic Shock Relations", pp. 36–41**.

| quantity | Anderson2006 2nd ed. | relation |
|---|---|---|
| θ–β–M | **Eq. (2.16)** | `tan θ = 2 cot β (M₁² sin²β − 1) / (M₁²(γ + cos 2β) + 2)` |
| p₂/p₁ | **Eq. (2.1)** | `1 + 2γ/(γ+1) (M₁² sin²β − 1)` |
| ρ₂/ρ₁ | **Eq. (2.3)** | `(γ+1) M₁² sin²β / ((γ−1) M₁² sin²β + 2)` |
| T₂/T₁ | unnumbered line in the **Eq. (2.5)** group | `(p₂/p₁)/(ρ₂/ρ₁)`, from `p = ρRT` |
| u₂/V₁ | **Eq. (2.6)** | `1 − 2(M₁² sin²β − 1)/((γ+1) M₁²)` |
| v₂/V₁ | **Eq. (2.8)** | `2(M₁² sin²β − 1) cot β / ((γ+1) M₁²)` |

Implemented in [`oblique.rs`](oblique.rs), which carries the same table.

### 3.1 M₂ has no equation number in §2.2, so it is composed from ones that do

Anderson2006 §2.2 stops at the velocity components. Rather than quote an M₂
formula from memory, M₂ here is **composed from numbered equations**: with u₂, v₂
from Eqs. (2.6) and (2.8) and T₂/T₁ from the Eq. (2.5) group,

```text
  M₂ = V₂/a₂ = M₁ √((u₂/V₁)² + (v₂/V₁)²) / √(T₂/T₁)
```

since V₁ = M₁√(γRT₁) and a₂/a₁ = √(T₂/T₁). **This composed value is the one the
gate uses.** The classical route — normal-shock M_{n,2} rotated out through
(β − θ) — is computed alongside it and published in the JSON as
`exact.m2_rotation_route`; `oblique::tests::the_two_m2_routes_agree` requires the
two to agree to 10⁻¹² over M ∈ {1.8, 2, 3, 5, 8} × θ ∈ {1, 5, 10, 15, 20}°.

### 3.2 One reading of the book that the reader should check us on

**Eq. (2.8) carries `cot β`. The PDF's extracted text layer renders it `cos β`.**
We read it as `cot β`, and that is a judgement about a source, so here is the
evidence rather than an assurance:

* Anderson's own Eq. (2.9) reduces Eq. (2.8) in the large-M₁ limit to
  `2(M₁² sin²β) cot β/((γ+1)M₁²) = 2 sin β cos β/(γ+1)`, which becomes Eq. (2.10).
  That reduction is an identity **only** if the factor in Eq. (2.8) is `cot β`.
* By the definition of the deflection angle, v₂/u₂ must equal `tan θ` exactly.
  With `cot β` it does, to 10⁻¹⁶. With `cos β`, at M = 3 and θ = 20° it gives
  0.2229 against `tan 20° = 0.3640`.

`oblique::tests::eq_2_8_uses_cot_not_cos` asserts both halves, including that
the `cos β` form *fails*, so the test cannot pass vacuously.

### 3.3 A check that does not depend on the book at all

An equation can be copied correctly from the wrong place, and no equation number
catches that. So `oblique::tests::matches_an_independent_numerical_jump_solution`
re-solves the same oblique shock from the **raw conservation laws** — mass,
shock-normal momentum, tangential-velocity invariance, energy — by damped Newton
on a finite-difference Jacobian, using **none** of the closed-form algebra above,
and requires agreement to 10⁻¹⁰.

### 3.4 The exact values at the gated point

M₁ = 3, θ = 20°, γ = 1.4, weak solution (θ_max = 34.073° at this M₁, so the
shock is firmly attached at θ/θ_max = 0.587):

| quantity | exact |
|---|---|
| β | **37.763634148°** |
| M_{n,1} = M₁ sin β | 1.8372162474 |
| p₂/p₁ | **3.7712574631** |
| ρ₂/ρ₁ | **2.4180659314** |
| T₂/T₁ | 1.5596173016 |
| M₂ | **1.9941316656** |

These are printed by the binary at startup, from the closed forms, not hard-coded.

---

## 4. What is measured, and how

* **β — from the density gradient**, as the goal specifies. In each column of the
  fit window the wall-normal gradient |∂ρ/∂y| is formed, its peak located, and a
  gradient-weighted centroid taken over a ±`HALF_WIN`-cell window about the peak
  to give a sub-cell shock height y_s(x). A least-squares line through y_s(x)
  gives dy/dx, hence β. Columns whose gradient never exceeds `REL_THRESH` × the
  column-mean gradient are rejected as containing no wave.
* **p₂/p₁, ρ₂/ρ₁, M₂** — area-averaged over a sampling box strictly between the
  wall and the fitted shock, clear of the leading edge and of the outflow. The
  relative spread of p over that box is published as
  `measured.post_shock_p_rel_spread`; a large spread would mean the box is not in
  uniform post-shock flow and the averages are meaningless.
* **β drift** — β is re-extracted from the live field every 250 steps. The full
  range of those samples over the **last quarter** of the run is published as
  `run.beta_drift_deg_last_quarter`. This is the direct answer to "had the gated
  quantity stopped moving when the budget ran out", which a residual norm over
  the whole field only implies indirectly.
* **β extraction spread** — β is re-extracted at every combination of centroid
  half-window ∈ {1..5} cells, gradient threshold ∈ {2, 4, 8, 16} × the column
  mean, and ρ versus p as the detected field. The full range over those settings
  is published as `measured.beta_deg_extraction_spread`. See §6. **This is
  measured per case**, so each rung of the grid ladder carries its own detector
  spread, which is what lets RESULTS.md say per level whether |Δβ| is above the
  floor or on it.

---

## 5. Pass bands — **unchanged** from the landed one-point gate

**No band in this table was touched by this attempt.** B1–B8 are byte-for-byte
the bands that `cfd-efvm-oblique-shock-one-point` fixed before its run and that
PR #31 landed, and they are applied **unchanged to all 17 cases** — including
the ones at M₁ = 2 and 5, the ones at n_x = 192, the near-detachment probe and
every rung of the cell-aspect-ratio arm.
They are not to be widened; a FAIL recorded truthfully is the successful outcome
of a gate.

Two of them were written for a 1728-cell mesh at M₁ = 3 and are now applied
outside that. That is deliberate and it is a *risk taken knowingly*, not an
oversight: B1's rationale below is tied to a 0.175° detector spread measured at
n_x = 64, and B2–B4's "one coarse cell's worth of smearing" is an n_x = 64
argument. Carrying them unchanged to M₁ = 2 and 5 and to n_x = 192 means the
band may be **too loose** at the fine levels (where the detector spread should
shrink) and **too tight** nowhere. Re-sizing a band per case would make the
table unfalsifiable, so the bands stay put and §6 says where they are the wrong
instrument.

| # | quantity | band | why this number |
|---|---|---|---|
| B1 | \|β_meas − β_exact\| | **≤ 0.25°** | The dominant error at n_x = 64 is not the solver, it is the detector: the third attempt measured a β extraction spread of **0.175°** at this resolution. A band tighter than the detector's own spread would be gating noise. 0.25° is that spread plus margin, and is ≈ 0.7 % of β. |
| B2 | \|p₂/p₁ error\| | **≤ 2 %** | Captured-shock post-shock plateau on a 1728-cell mesh; 2 % is roughly one coarse cell's worth of smearing in the averaging box. |
| B3 | \|ρ₂/ρ₁ error\| | **≤ 2 %** | As B2. ρ is also the field β is detected from, so an error here would show up twice. |
| B4 | \|M₂ error\| | **≤ 2 %** | As B2. M₂ is the most composite quantity measured (it needs p, ρ and both velocity components), so it is the strictest real test of the post-shock state. |
| B5 | θ(β_meas) from Eq. (2.16) vs the case's θ | **≤ 0.25°** | A **search-free** restatement of B1: Eq. (2.16) is explicit in θ(β), so this needs no root find at all. If B1 and B5 ever disagree in verdict, the root-find for β_exact is the suspect. |
| B6 | shock-line fit R² | **≥ 0.999** | β is only meaningful if y_s(x) is actually a straight line. A curved or scattered fit means the extraction found something that is not a plane oblique shock, and β would be a number without a referent. |
| B7 | post-shock p relative spread | **≤ 5 %** | Guards B2–B4: the averaging box must lie in uniform post-shock flow. |
| B8 | stop reason | **must be `fixed_step_budget`** | Anything else — `nonphysical`, or any other arm — means the declared stopping rule was not what actually ended the run, so the result is not the one specified. |

**Reported, and deliberately NOT gated:**

* whether the residual reached any particular drop. The run has no residual
  target; publishing a floor and then gating on it would reintroduce the thing
  this attempt removed. `resid_min_over_resid0`, `resid_min_step` and the full
  history are published, and RESULTS.md states plainly whether the shock steadied.
* `run.beta_drift_deg_last_quarter`. It is the *evidence for* the statement about
  convergence, and it is reported with that statement. It is not a band, because
  there is still no calibration of what drift threshold would mean anything —
  inventing one here would be exactly the kind of unsupported number this
  benchmark is supposed to avoid. (This attempt now has eleven drift
  measurements across M₁, θ and n_x, which is the raw material for such a
  calibration; turning them into a band is a follow-up, done deliberately and
  in advance of the run it would gate, not retrofitted here.)
* **the observed order of accuracy from the grid ladder.** The ladder's four
  levels give a slope, and §6 weakness 2 and RESULTS.md report it — but it is not a band.
  Gating an order of accuracy needs the error to be solver-dominated at every
  level, and §6 weakness 4's detector spread is the direct evidence that at n_x = 64 it
  is not. Quoting an order *and* gating it on four points whose finest two may
  sit on a detector floor would be a number dressed as a measurement.

### 5.1 The near-detachment point is a declared probe, not a gate

Fixed here **before it ran**, and the reason is not that it was expected to fail.

At θ/θ_max = 0.98 there is no prior measurement — in this repo or in the three
dead attempts — of what this solver does on a 2688-cell mesh with a 60.3° wave
near the detachment knee. B1–B8 were sized for a 37.8° wave at θ/θ_max = 0.587.
Applying them as a **gate** at 0.98 would be asserting in advance that the same
numbers are the right instrument there, which nothing supports; applying them as
a **published verdict** costs nothing and says exactly what happened.

So, concretely:

* all eight bands are **evaluated and published** for the probe, with the same
  numbers and the same arithmetic as every other case — nothing is skipped,
  relaxed or hidden;
* its verdict, PASS or FAIL band by band, appears in RESULTS.md as **its own
  entry**, alongside its residual history, its β history and its β drift;
* it does **not** enter `sweep.py`'s exit code. The gate this benchmark offers
  the repo is the 6-case matrix plus the 4-level ladder, all bands, all cases;
* `sweep.py` prints and records the probe's verdict either way, so a FAIL there
  is visible in the committed RESULTS.md and cannot be mistaken for an absence.

This is the one place where this attempt's declared scope is narrower than its
measurement, and it is written down here rather than discovered in the results.

### 5.2 B1 and B5 are WITHHELD, not scored, where the detector cannot resolve them

**Fixed here before the M₁ = 5 column was re-run**, and it is a change to what the
gate *claims*, not to any band. B1 is still 0.25°; B5 is still 0.25°.

B1 (|β_meas − β_exact|) and B5 (|θ(β_meas) − θ|) are two readings of **one**
number, β, taken from **one** instrument: the column density-gradient detector
of §4. §4 also publishes that instrument's resolution — the spread of β over the
detector's own declared settings (half-window ∈ {1..5}, threshold ∈ {2,4,8,16},
ρ and p). When that spread exceeds 0.25°, the detector **cannot see the band**,
and neither a PASS nor a FAIL on B1 or B5 carries information: a PASS means one
arbitrary setting happened to land inside a band narrower than the scatter, and
a FAIL means one happened to land outside it.

So, on any case where `measured.beta_deg_extraction_spread > BAND_BETA_DEG`:

* B1 and B5 are recorded as **WITHHELD**, together — they stand or fall on the
  same instrument, so withholding one without the other would be incoherent;
* **no β is quoted** for that case. RESULTS.md prints `⊘ withheld` in its β
  and Δβ cells, and publishes in their place the **measured spread** and the
  **wall-normal row count the mesh reached** — the two numbers that say *why*
  the value is withheld;
* the case's verdict is **WITHHELD**, not PASS. It is counted separately from
  the passes in the headline and in `results/summary.json`, and every β figure
  under `summary.worst_gated` is a max over the **scored** cases only, so a
  withheld number cannot re-enter a headline by the back door;
* the other six bands (B2, B3, B4, B6, B7, B8) are scored exactly as before —
  the post-shock jumps are area averages with no detector sensitivity at all,
  and withholding them would discard good measurements;
* a WITHHELD case is **not a FAIL** and does not set `sweep.py`'s exit code,
  which stays a failure detector. It is also **not a pass**. It is a refusal to
  claim.

**Why this is not a weakened gate.** The alternative on the table was to widen
B1 until the detector could resolve it, which would be exactly the automatic
rejection this project's rules name. The opposite alternative — leave the M₁ = 5
PASS standing with a footnote — is what attempt 5 did, and the footnote it
wrote (§6 weakness 4) says in plain words that the verdict means nothing. A
verdict that its own documentation disowns should not be printed as a verdict.
Withholding states the same fact in the place a reader actually looks.

**And it applies to every case, not to M₁ = 5.** The rule is a comparison
between two numbers both already in every JSON since schema `/2`; it is not
keyed to a Mach number, a label or a mesh rule. On the eleven cases attempt 5
landed it withheld exactly the two the floor starved and nothing else. On this
attempt's table it withholds **nothing** on the eleven gated/probe cases — the
largest spread there is 0.032°, 7.8× inside the band — and **exactly one** rung
of the aspect arm, the dx/dy ≈ 1 case at 0.672°, which was chosen to trip it.
The rule is therefore still non-vacuous and was last seen firing for real.

### 5.3 The cell-aspect-ratio arm is a declared diagnostic arm, not a gate

**Fixed here before the arm was judged**, for the same kind of reason as §5.1.

The arm re-runs **one** cell of the matrix — M₁ = 5, θ = 20°, n_x = 64 — with
the wall-normal cell count forced across six values by `--ny`, so that `dx/dy`
spans ~1 to ~10 while `ly`, the exact solution, the scheme and the settling time
(20.5918 streamwise flow-throughs) are all held fixed. It exists to answer the
one question weakness 3 below could not: **is the ~1e-4 residual limit cycle a
property of the leading-edge corner, or of the square cells the pre-fix records
used?**

It is reported and **excluded from `sweep.py`'s exit code**, because:

* the arm's coarse rungs are *chosen* to be below the β detector's resolving
  power — at `dx/dy ≈ 1` the exact wave climbs ~6.5 cell rows across the fit
  window, which is the starved-detector condition weakness 4 names. Gating a
  case whose mesh was set to starve the instrument would be gating the knob, not
  the solver;
* the quantity the arm measures is the **density residual**, which is reported
  and never gated anywhere in this benchmark (see the "deliberately NOT gated"
  list in §5) — so there is no band for it to pass or fail;
* one rung of the arm is, by construction, the mesh rule's own choice
  (`n_y = 70`, `dx/dy = 4.87`), and that case **is** gated, under its own label
  `matrix_m5_t20_n64`. Gating it twice would double-count it.

Every band is still evaluated and published per rung, with B1/B5 withheld by
§5.2 wherever the spread exceeds them, and RESULTS.md §6 prints the whole table.
Two **reporting thresholds** are declared here so the residual verdict is read
off a number rather than off a plot, and neither is a band: a last-quarter
log₁₀(residual) trend of **≤ −0.05 decades per 1000 steps** counts as "still
falling", and failing that, a scatter of **≥ 0.05 decades** about that trend
counts as a cycle rather than a flat floor. The 1e-10 cut used to label a rung
"machine level" is likewise a reporting threshold.

---

## 6. Where this test is weak — read this before citing it

Stated plainly, and none of these is hedged by a passing band.

1. **The grid ladder covers ONE point of the matrix, so the matrix itself still
   has no grid-convergence claim.** Four levels, n_x ∈ {64, 96, 128, 192}, exist
   only at M₁ = 3, θ = 20°. The other five matrix cells are single unrefined
   grids, and a single resolution cannot separate "the scheme is consistent"
   from "the errors happened to cancel at n_x = 64". So: the *ladder* supports a
   statement about observed convergence **at one (M₁, θ)**; the *matrix*
   supports a statement about agreement **at one resolution**; and nothing here
   supports the product of the two. In particular the M₁ = 2, θ = 20° cell sits
   at θ/θ_max = 0.871, where the wave is steep and the physics is closest to the
   knee — exactly where a coarse grid is least trustworthy, and exactly where
   there is no second level to check it against. Refining a second cell of the
   matrix is a follow-up, named as one.
2. **The ladder still does not measure an order of accuracy in β — measured, on
   the fixed mesh, and this is now a result rather than a caveat.** A convergence
   slope taken over levels whose errors sit on a detector floor is a slope of the
   floor. The whole point of retiring the clamped mesh rule was to find out
   whether the ladder could clear that bar once every level crossed ≥ 32 cell
   rows. **It cannot.** Measured over n_x ∈ {64, 96, 128, 192}, all four now on
   one rule:

   | n_x | rows crossed | \|Δβ\| (deg) | detector spread (deg) | \|Δβ\| above the spread? |
   |---|---|---|---|---|
   | 64  | 32.3 | 0.0012 | 0.0282 | no |
   | 96  | 32.3 | 0.0009 | 0.0067 | no |
   | 128 | 32.3 | 0.0003 | 0.0072 | no |
   | 192 | 36.9 | 0.00072 | 0.00070 | marginally (1.03×) |

   so **3 of 4 levels are detector-limited**, and the fourth clears its own
   spread by 3 %. The fitted slopes are |Δβ| at p = **0.68** against a detector
   spread falling at p = **3.13** — the instrument is converging four times
   faster than the quantity, which is the signature of a quantity tracking a
   shrinking noise floor. The fix did raise the row count and cut the spread
   (0.175° → 0.0282° at n_x = 64, 6×), but it cut |Δβ| by rather more
   (0.0228° → 0.0012°, 19×), so the ratio moved the wrong way. **Fixing the
   mesh did not make the ladder able to measure an order in β, and saying so is
   the honest outcome of having tried.**

   The three post-shock jumps are area averages with no detector-window
   sensitivity, so they are the only rows that could carry an order at all, and
   two of the three behave: ρ₂/ρ₁ at p = 1.72 and M₂ at p = 2.30, between 1 and
   2-ish, which is what a captured-shock-dominated error on a formally 2nd-order
   MUSCL + TVD-RK3 scheme should give. **p₂/p₁ does not: p = −1.08**, i.e. its
   error *grows* over these four levels (1.55e-5 at n_x = 192 against 1.09e-5 at
   n_x = 64 — both three orders inside band B2's 2 %, and both small enough that
   the slope between them is not a convergence statement about anything). It is published
   as measured; no level was dropped to straighten the fit. All of it is
   reported, never gated (§5).
3. **The corner at the leading edge is a genuine singularity, and refining the
   grid does not fix it — it resolves it better.** A Dirichlet supersonic inflow
   meets a slip wall at (0,0) with no length scale between them. On a Cartesian
   mesh the limiter chatters there indefinitely; this is the measured reason the
   density residual floors on a limit cycle rather than converging, and it is why
   a residual-target stopping rule was abandoned. The fit window excludes the
   corner region, which hides the symptom from β but does not remove the cause.

   **This attempt ran the controlled experiment that paragraph needed, and it
   came back negative.** Attempt six observed one case — `matrix_m5_t20_n64`,
   the first on the fixed mesh — drive its density residual to **1.935e-14** of
   its first-step value where every square-cell case floored near 1e-4 to 1e-3,
   and attributed the difference, unmeasured, to wall-normal stretching. The
   `aspect` arm (§5.3) tests exactly that: same M₁ = 5, θ = 20°, n_x = 64, same
   `ly`, same exact solution, same 20.5918 flow-throughs, **only `dx/dy`
   changed**:

   | dx/dy | 0.97 | 2.02 | 2.99 | **4.87** | 7.03 | 10.02 |
   |---|---|---|---|---|---|---|
   | n_y | 14 | 29 | 43 | **70** | 101 | 144 |
   | residual floor | 7.2e-3 | 1.0e-2 | 9.0e-3 | **1.9e-14** | 3.0e-4 | 6.3e-3 |
   | last-quarter tail | flat floor | flat floor | flat floor | **still falling** | limit cycle | limit cycle |

   **The floor is not a monotone function of dx/dy, and the 1.9e-14 is one
   isolated rung.** The slope of log(floor) against log(dx/dy) is −2.98 with
   that rung and **−0.76** without it, and the −0.76 is in turn carried by one
   more rung: drop dx/dy = 7.03 (3.0e-4) as well and the four that remain sit
   within 1.6× of each other, at 6.3e-3 to 1.0e-2, across a 10× range of aspect
   ratio. So
   *wall-normal stretching is not the explanation*, and the sentence attempt
   six's follow-up proposed — "stretching suppresses the corner limit cycle" —
   is **not supported by this measurement**. What is supported is narrower and
   stranger: at this one (M₁, θ, n_x) there is a mesh on which this problem
   converges to machine level while its neighbours at 1.5× coarser and 1.4×
   finer in the wall-normal direction do not. It is reproducible, not a one-off:
   the arm's `n_y = 70` rung is the same mesh the rule chooses for
   `matrix_m5_t20_n64`, reached once through the declared row count and once
   through `--ny 70`, and the two committed JSONs agree on **2039 of 2040** leaf
   values — the single exception being `run.wall_secs`. **Why remains unexplained and is now recorded as
   unexplained**, which is a sharper statement than the one it replaces.

   Three further things the arm sharpened, all of which revise attempt five's
   wording rather than confirming it:

   * **"floors on a limit cycle" was too strong.** Decomposing the last quarter
     of each residual history into a trend and a scatter (§4 of RESULTS.md) puts
     only **2 of the 6 arm rungs and 2 of the 11 matrix/ladder/probe cases** on
     an actual cycle — flat trend with ≥ 0.05 decades of oscillation. Five of
     the eleven were **still falling** when their budget ran out, and four sat on
     a *flat* floor with negligible oscillation. "The residual floors rather than
     converging" is true of some cases and not of others, and the per-case tail
     column in RESULTS.md now says which.
   * **"the residual floor gets monotonically worse with refinement" no longer
     holds on the fixed mesh.** Attempt five measured 2.63e-4 → 3.56e-3 over
     n_x 64 → 192, a clean 13.5× rise, on square cells. On the one rule the
     ladder floors are 1.44e-3, 5.75e-3, 3.37e-3, 4.85e-3 over n_x 64 → 192 — a
     **4.0× span** (max/min; 3.4× end to end, which is the number the registry
     row quotes), not a monotone trend, and the worst level is **n_x = 96**, not
     the finest. The underlying
     physical point survives (refining does not remove a feature with no length
     scale) but the clean number attached to it does not, and the number is
     withdrawn.
   * **The near-detachment probe still puts the corner under the most stress**:
     at θ = 33.39° the wave leaves the corner at 60.3° and the turning the wall
     demands is 1.7× the gated point's. On the fixed mesh its residual was
     *still falling* at the end of the budget (trend −0.14 dex/kstep) rather than
     parked, which is a different reading from attempt five's and is why its
     history is published.

   What the arm does **not** separate: a stretched cell changes both the
   limiter's view of the discontinuity at the corner and, through the summed
   acoustic CFL, the timestep. Those two are confounded here by construction,
   and distinguishing them needs a fixed-dt run, which this benchmark does not
   have. Nor does the arm establish anything at another (M₁, θ) or another n_x.
   Both are named follow-ups.
4. **Gradient-threshold and window sensitivity dominates the error bar.** The
   third attempt measured this and the result is not what the name suggests: the
   *threshold* is nearly irrelevant (β is unchanged at 2×, 4× and 16× the
   column-mean gradient) while the *centroid half-window* is what moves the
   answer. At n_x = 64 the spread over all detector settings was 0.175°, which is
   **larger than the β error being reported**. So the honest error bar on β at
   this resolution is the detector spread, not Δβ, and band B1 is sized to the
   detector rather than to the solver. The spread measured by *this* run is
   published in the JSON and drawn in the plot.

   **Eleven cases say this is not a property of one resolution**, and they also
   say what sets it. The spread exceeds the quoted |Δβ| on *every one* of the
   eleven, so the spread and not the error is the honest bar on β everywhere in
   this table. The variable it tracks is **how many wall-normal cell rows the
   exact wave climbs across the fit window**,

   ```text
     rows_crossed = tan(β − θ) * (FIT_HI − FIT_LO) * Lx / dy
   ```

   because the detector works column by column: if the shock climbs a small
   fraction of a cell per column, the per-column heights `y_s(x)` the
   least-squares fit sees are nearly a *constant* in index space, the centroid's
   own quantization dominates the slope, and columns at the wall end of the
   window are rejected outright (the detector needs `jstar ≥ half_win + 1`, so a
   ridge 2.6 rows off the wall is invisible to the `half_win = 3..5` settings —
   which is why `matrix_m5_t10_n64` fitted 31 of the 39 columns in its window
   while every well-resolved case fitted 38). Measured, over the whole table:

   | rows crossed | 6.3 | 6.8 | 12.0 | 12.3 | 18.5 | 19.4 | 21.6 | 24.6 | 25.3 | 36.9 |
   |---|---|---|---|---|---|---|---|---|---|---|
   | detector spread (deg) | 1.012 | 1.064 | 0.141 | 0.175 | 0.028 | 0.108 | 0.054 | 0.020 | 0.140 | 0.002 |

   **The two cases with the fewest rows are the two whose spread exceeds band B1
   itself**, by roughly 4×: 1.012° at M₁ = 5, θ = 10° and 1.064° at M₁ = 5,
   θ = 20°, against 0.25°. Those are also exactly the two cases that hit the old
   mesh rule's 24-row floor, because at M₁ = 5 the wave is shallow and
   `clamp(1.30·Lx·tan(β−θ), 0.30·Lx, 1.20·Lx)` with `dy = dx` stopped scaling.

   That table is the **pre-fix** record, kept because it is the evidence the
   relationship exists. The `aspect` arm (§5.3) extends it under control — one
   flow condition, `n_y` the only variable — and the monotonicity holds there
   too, over a 10× range:

   | rows crossed | 6.5 | 13.4 | 19.8 | 32.3 | 46.6 | 66.5 |
   |---|---|---|---|---|---|---|
   | detector spread (deg) | 0.672 | 0.124 | 0.003 | 0.014 | 0.008 | 0.006 |

   The first two rungs are the starved regime again (0.672° is 2.7× band B1, and
   §5.2 withholds B1/B5 on that rung — the rule firing for real on a case chosen
   to trip it); from ~20 rows up the spread is flat at a few thousandths of a
   degree and the monotonicity stops, which is the floor of the detector itself.
   **20–30 rows is therefore where the declared 32 sits: just past the knee,
   with no benefit visible from going further.**

   **What was done about it.** Not a band: B1 is still 0.25°. Two things, both
   declared before the re-run:

   1. **the instrument was fixed.** `main.rs` now defaults to a `wave_scaled`
      mesh rule that drops the clamp and the `dy = dx` tie and chooses `ny` from
      a **declared** minimum row crossing (32 rows). Because `ly` is itself
      proportional to the wave slope, the slope cancels — `rows_crossed =
      (FIT_HI − FIT_LO)/LY_FACTOR · ny` — so one `ny` delivers the declared row
      count at every (M₁, θ), which is what "scale the row count with the wave"
      means operationally. 32 rows is read off the table above, where the
      observed spread at ≥ 24 rows is 0.02°–0.14°; it is not a guess. `ny` is
      never taken below the square-cell count, so the rule can only refine the
      wall-normal direction, and at n_x = 192 the two rules already agree.
   2. **the verdict is withheld where the instrument still cannot resolve the
      band**, by the rule in §5.2 — B1 and B5 recorded WITHHELD, the spread and
      the row count published in place of a β, the case counted as neither a
      pass nor a fail.

   **What the re-run measured.** At 32.3 rows the M₁ = 5 detector spread is
   **0.0210°** (θ = 10°) and **0.0143°** (θ = 20°), against 1.0115° and 1.0645°
   on 6.3 and 6.8 rows — a fall of 48× and 74×, landing 12× and 17× inside band
   B1. Both cases now fit **38 of 38** columns in the fit window at *every one of
   the 11 detector settings*, where before they fitted 31 and 32 and one setting
   found too few columns to report at all; that column count is the mechanism in
   its most direct form. |Δβ| also fell, to 0.0021° and 0.0008°, but that is the
   *less* informative number: it is now well below the spread, so the β
   agreement at M₁ = 5 is unresolved-and-excellent rather than measured. The
   withholding rule of §5.2 was therefore **not** triggered on either case.
   `matrix_m5_t20_n64`, previously the worst gated case at 92 % of the band, is
   now the best.

   **Which cases this is live on: all of them, as of this attempt.** The clamped
   rule is deleted from the tree — there is no `--mesh-sizing` flag, no sizing
   column in `cases.tsv`, and no code path that reproduces it; it survives only
   as the unit test `the_retired_clamped_rule_starved_the_detector_at_m5`, which
   writes the retired arithmetic out inline and asserts it gives < 7 rows at
   M₁ = 5 where the rule in the tree gives ≥ 32. All eleven matrix, ladder and
   probe cases were re-run on the one rule. Measured, every case now crosses
   **32.3 rows** (36.9 at n_x = 192, where the square-cell count wins), and the
   detector spread over the whole table is **0.0007° to 0.032°** — against
   0.002°–1.064° before, with the worst case now **7.8× inside** band B1 instead
   of 4.3× outside it. `n_cases_spread_exceeds_b1_band` in
   `results/summary.json` is **0 of 11**, so §5.2 withholds nothing on the gated
   table; it withholds exactly one case in the whole run, the dx/dy ≈ 1 rung of
   the aspect arm, which was chosen to trip it.

   The price, stated: |Δβ| fell further than the spread did, so **every gated
   case except one now has |Δβ| below its own detector spread** — the β
   agreement across this table is "unresolved and excellent" rather than
   measured, and weakness 2 above is the direct consequence. Fixing the
   instrument did not make β a measurement of the solver; it made the table
   honest about the fact that it is not.
5. **The wedge geometry is exact here, but only because of the rotated frame —
   so this says nothing about staircased geometry, at any resolution.** The goal
   named "staircase wedge" as a weakness. It does not apply to this
   implementation — the surface is a mesh-aligned slip wall, so there is no
   staircase and no cut-cell error at the wall. That is a real strength, and it
   is also a **limitation on what the gate covers**: it says nothing about how
   this solver handles a wedge that is *not* mesh-aligned, which is the case that
   actually arises in the plume and re-entry problems this track is building
   toward. Treating this result as evidence about staircased geometry would be
   wrong.

   This matters more now than it did at one point, in a way that is easy to get
   backwards. **The grid ladder here refines a problem that has no geometric
   error to begin with.** A staircased wedge on a Cartesian mesh carries a wall
   error that is O(dx) and that *is* what a ladder would expose; this ladder
   cannot see it, because it is not there. So a clean convergence slope from weakness 2
   must not be read as evidence that *a* wedge converges in this solver at that
   rate — only that this mesh-aligned one does. The same caution applies across
   the matrix: changing M₁ and θ changes the wave angle, but the wall stays
   exactly representable at every one of the eleven cases, so no cell of the
   matrix tests cut-cell or staircase error either.
6. **A sibling benchmark failed at the same (M₁ = 5, θ = 20°) cell, under a
   different limiter.** `bench_prandtl_meyer` covers the same Mach–θ grid for a
   centred expansion fan, and its manifest entry records `m5_t20` going
   **non-physical** after 462 RK3 steps under HLLC + MUSCL(**monotonized-central**)
   + TVD-RK3 at CFL 0.4, withheld rather than passed; it further records that
   swapping to **minmod** removes that failure while halving the Courant number
   does not. This benchmark runs minmod, and its `m5_t20` completed its budget
   with no non-physical state — consistent with that finding, and *not*
   independent evidence for it. What the two together do say is that M₁ = 5,
   θ = 20° is the stressed corner of this Mach–θ grid for more than one
   benchmark, which is worth knowing beside the fact that it is also where B1's
   margin here is thinnest (weakness 4). Taken from
   `validation/manifest.toml`'s `prandtl_meyer` entry, not re-measured here.

7. **Inviscid, calorically perfect, two-dimensional, no leading-edge bluntness.**
   The reference relations assume all of it. Nothing here tests real-gas effects,
   viscous interaction or boundary-layer displacement.
8. **The post-shock averages depend on where the box is put.** Band B7 guards
   against a grossly misplaced box, but the box location is a choice, not a
   measurement.

---

## 7. Reproducing

```bash
# 0. (re-)derive every case's step budget and wall-clock cap from the landed
#    measurement. Writes cases.tsv; asserts the dt model reproduces the landed run.
python3 examples/bench_oblique_shock/size_cases.py

# 1. build once per host, then run. All 17 cases take ~15 min serial.
cargo build --release --bin bench_oblique_shock
examples/bench_oblique_shock/run_matrix.sh                  # everything
examples/bench_oblique_shock/run_matrix.sh matrix           # one group
examples/bench_oblique_shock/run_matrix.sh ladder detach aspect
examples/bench_oblique_shock/run_matrix.sh ladder_m3_t20_n192   # one case

# the cell-aspect-ratio arm on its own (6 rungs, one flow condition, section 5.3)
examples/bench_oblique_shock/run_matrix.sh aspect

# the one gated point on its own (M1 = 3, theta = 20 deg, n_x = 64)
examples/bench_oblique_shock/run_matrix.sh matrix_m3_t20_n64

# 2. regenerate RESULTS.md and the committed plots from the JSONs
$BENCH_PYTHON examples/bench_oblique_shock/sweep.py   # ~/.venvs/bench/bin/python on elizabeth-hpc (matplotlib)
```

On the Macs, build once and then run the groups against that one build:

```bash
mac-run --host mini-2 -- cargo build --release --bin bench_oblique_shock
for g in matrix ladder detach aspect; do
  mac-run --host mini-2 --no-sync -- "examples/bench_oblique_shock/run_matrix.sh $g" &
done; wait
mac-run --host mini-2 --no-sync --pull examples/bench_oblique_shock/results -- true
```

`main.rs` has **one** mesh rule and no flag to choose another: `ly` from the
exact wave slope with no clamp, `n_y` from the declared ≥ 32 rows crossed,
`dy = ly/n_y ≤ dx`. The clamped `dy = dx` rule that produced the pre-2026-12-05
records is **gone from the tree** (§6 weakness 4), so `cases.tsv` has no sizing
column and `run_matrix.sh` has nothing to pin. The only per-case mesh knob is
`ny_override`, which is `-` on all eleven gated/probe cases and an integer on the
six rungs of the cell-aspect-ratio arm, where it becomes `--ny N` — the one way
to vary `dx/dy` at fixed (M₁, θ, n_x). Calling the binary by hand with no
mesh argument gets exactly the gated cases' rule.

One consequence, stated rather than hidden: `results/onepoint_m3_t20_n64.json`
(the landed PR #31 record) **can no longer be reproduced by the code in this
tree**, because the rule that produced it no longer exists here. It is kept as a
historical record; `size_cases.py` reads two rule-independent numbers out of it
(the 20.5918 flow-throughs and the s/cell-step cost model) and skips it by label
in its mesh self-check, printing that it did. The same physical point is live and
gated as `matrix_m3_t20_n64`, on the current rule. `run_case.sh`, whose only job
was to reproduce that one pre-fix case bit-for-bit, is deleted for the same
reason.

Each case is **its own process** and the binary writes `results/<label>.json`
**the moment its march ends**, before any analysis — so a kill loses at most one
case, and a case that failed does not stop the ones after it. `sweep.py` reads
only those JSONs (plus the field CSVs for the density panels), applies the bands
of §5, and writes [RESULTS.md](RESULTS.md) and the plots. It asserts nothing
itself and invents no numbers; it exits non-zero if any band fails on any matrix
or ladder case (see §5.1 for why the probe is excluded from the exit code but
not from the report).

### 7.1 Re-verified three times on the main of 2026-12-05, as it moved under the branch

The branch that retired the clamped rule was cut from `main` at `6c11274`. By
the time it was ready to land, `main` had moved to `f6f0253` and three solver
crates had changed under it — `cfd_boundary/src/lib.rs` (periodic MPI unblocked),
`cfd_riemann/src/ausm.rs` (Liou 2006 Eqs. (28)/(30) interface sound speeds, behind
a flag) and `cfd_solver` (positivity, two new tests). A committed result is only
evidence if the tree still produces it, so **every case was re-run on the merged
tree** rather than the table being carried over:

| | |
|---|---|
| unit tests | `cargo test --release --bin bench_oblique_shock` → **17/17**, on mini-1 |
| repo gate | `cargo test --release --workspace` → **exit 0**, 0 failures, on mini-2: 59 test binaries ok on the `f6f0253` merge and **61** on the `961035e` one. Run without a pipe, so the status read is cargo's and not `tail`'s. |
| cases re-run | **all 17** — the 6 matrix cells and the probe on **mini-1**, the 4 ladder rungs and the 6 arm rungs on **mini-2**, one process and one JSON per case, each under its own `cases.tsv` wall-clock cap |
| wall clock | 207.5 s of solver time on mini-1 (`Elizabeths-Mac-Mini`, aarch64-apple-darwin) and 752.9 s on mini-2 (`Elizabeths-Mac-Mini-2`), both release |
| stop reason | `fixed_step_budget` on 17 of 17; no case came within its cap |
| measured agreement | **33 804 of 33 831 JSON leaf values identical** to the records the re-run replaced. The 27 that differ are 17 × `run.wall_secs` and 10 × `host` — i.e. *every* physics number, every band verdict, every residual history and every β history is unchanged. All 17 field dumps (834 226 bytes of CSV) are **byte-identical**. |
| gate | `sweep.py` → **GATE PASS, 10/10 gated cases, 8/8 bands each**, no band changed; the regenerated RESULTS.md differs from the one it replaced only in its host line, four wall-clock columns and the §2 residual-floor paragraph (reworded in `sweep.py`, below) |
| registry row | the `bench.toml` row re-rendered from the re-run JSONs is **character-identical** to the cell already in `examples/VALIDATION.md`, so nothing in the shared index needed re-stating |

`main` then moved **again**, to `961035e`, adding `cfd_eos/gasdynamics.rs`,
`cfd_riemann/{exact,rotated}.rs`, `cfd_solver/diagnostics.rs` and a new
`cfd_verify` crate. Rather than let the paragraph above go stale, the table was
re-run a **second** time on that merged tree — and this round deliberately
swapped the hosts, so **every one of the 17 cases has now been produced on both
Macs**. 24 case-runs, 45 703 leaf values compared, **zero real differences**: the
35 that moved are all `run.wall_secs` or `host`. The per-case tables are in
[RECHECK.md](RECHECK.md), generated by [`recheck.py`](recheck.py), which is the
comparison itself rather than a report of one — it exits non-zero if any leaf
outside those two machine-dependent keys moves.

The committed JSONs are the **first** round's, not the second's: a re-run that
changes only `wall_secs` and `host` is not new evidence, and replacing 34 files
to record that would bury the fact that nothing moved. What is committed instead
is the comparison and the tool that performs it, so a reader can redo it rather
than take RECHECK.md's word.

A **third** round then ran the whole table once more on the same `961035e`
merged tree, as an independent reproduction rather than a response to a moved
`main`, with the split reversed again: unit tests **17/17** on mini-2, then the
four M₁ = 2 / M₁ = 3 matrix cells, the four ladder rungs and the probe on
**mini-2** and the six arm rungs and the M₁ = 5 column on **mini-1**, two
`mac-run` jobs at once. 9/9 and 8/8 cases exit 0, 474 s and 292 s of solver
time, `fixed_step_budget` on 17 of 17, and **33 803 of 33 831 leaf values
identical** to the committed records — 0 real differences, the 28 that moved
being 17 × `run.wall_secs` and 11 × `host`. `sweep.py` re-run against the
committed JSONs on that tree regenerates RESULTS.md and `results/summary.json`
**byte-identically** and exits 0 on GATE PASS. The per-case tables are the last
two sections of [RECHECK.md](RECHECK.md); across all six re-runs the count is
**41 case-runs, 79 534 leaf values, 0 real differences**.

Ten of the seventeen cases in the second round ran on a **different Mac** from
the one that produced the records they reproduce, and eleven did in the third,
so this is a cross-host check as well as a cross-`main` one: the `1.935e-14` residual floor of §6 weakness 3, the one rung
of the arm that reaches machine level, now has that value on two machines and
under two labels. It remains unexplained — a second host makes it harder to call
a fluke, not easier to explain.

Two things were corrected rather than re-stated:

* **`results/matrix_m2_t10_n64.log` is back.** It had been deleted rather than
  left stale when the pull-back from mini-1 lost it; re-running the case
  regenerated it, and that case's JSON is byte-identical to the one the log was
  missing from, so the restored trace belongs to the record it sits beside.
* **RESULTS.md no longer calls the ladder's residual floor a trend.** The
  generated sentence read "the residual floor gets *worse* with refinement …
  a factor of 3.4" from the two end levels alone, which invites exactly the
  monotone reading §6 weakness 3 withdraws. `sweep.py` now reads the shape off
  all four levels and prints the sequence, says whether it is monotone, and
  quotes the span with the worst level named. On this table that prints *not
  monotone, 4.0× span, worst level n_x = 96*.

The last two textual traces of the retired rule in live code — a
`d.get("mesh_sizing", "legacy_clamped")` default in `sweep.py` and another in
`size_cases.py` — are gone too; both were fallbacks for the one historical
record that predates the field, and both are now written without naming the
retired rule. The name survives where it is evidence: the unit test
`the_retired_clamped_rule_starved_the_detector_at_m5`, one doc comment on the
JSON field that says what an old record's `"legacy_clamped"` meant, and the
attempt log in STATUS.md.

## 8. Files

| file | what it is |
|---|---|
| `main.rs` | the one-case driver: mesh, BCs, march, β extraction, JSON output. Still exactly one case per process; it holds no case table. The one mesh rule, the derivation of the row-crossing count, and what `--ny` is for are documented on `size_mesh`; the retired clamped rule survives only as the unit test `the_retired_clamped_rule_starved_the_detector_at_m5`. |
| `oblique.rs` | the exact relations, with the Anderson2006 equation numbers and the verification tests |
| `size_cases.py` | derives every case's step budget and wall-clock cap from the landed JSON; writes `cases.tsv`. Asserts the dt model against the landed run. |
| `cases.tsv` | generated; the declared case table (group, label, M₁, θ, n_x, steps, cap, **`ny_override`**) |
| `run_matrix.sh` | runs cases from `cases.tsv`, one process each, selectable by group or label. Chooses nothing itself. |
| `sweep.py` | JSONs → bands → `RESULTS.md` + `plots/*.png` |
| `recheck.py` | is a committed record still what this tree produces? Compares two directories of per-case JSONs **leaf by leaf** and names every key that moved; exits non-zero unless the only differences are `run.wall_secs` and `host`. No dependencies beyond the standard library. |
| `RECHECK.md` | generated; the §7.1 re-verification, per case, with the command that reproduces each table |
| `STATUS.md` | attempt scope and stage log, written before the first build |
| `RESULTS.md` | generated; the PASS/FAIL record |
| `results/*.json` | one per case, written the moment that case's march ended |
| `results/*.log` | the march's own stdout including the step trace — **all 17 cases**. The one that was missing, `matrix_m2_t10_n64.log`, came back with the 2026-12-05 re-verification (§7.1), which re-ran every case; its JSON is byte-for-byte the one it sat beside before, so the restored log is that JSON's own trace and not a different mesh's. |
| `plots/validation.png` | the gated point in detail (4 panels) |
| `plots/matrix.png` | the Mach–θ matrix: errors and density fields |
| `plots/ladder.png` | the four-level ladder at M₁ = 3, θ = 20° |
| `plots/detachment.png` | the near-detachment probe, reported as its own entry |
| `plots/aspect.png` | the cell-aspect-ratio arm: residual floor against dx/dy, and the six residual histories |
