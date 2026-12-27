# `bench_local_time_stepping` — per-cell CFL stepping for steady problems

**What is under test:** `cfd_steady::LocalTimeSteppingPlugin`, plus the
`ResidualMonitorPlugin` and `SteadyStopPlugin` that go with it.

**Evidence tier: VERIFICATION, with two validation anchors reported.**

Following [DIRT's split](https://github.com/SueHeir/dirt/blob/main/examples/VALIDATION.md),
the three gates here compare the code **to itself** — a local-`dt` march against
a global-`dt` march of the same case, and a plugin-present run against a
plugin-absent run. That is a verification, and calling it a validation would be
wrong, because the thing being checked is an *equivalence*, not a physical
answer. Each steady case nevertheless carries an independent reference, and the
measured values against those references are **printed and recorded but not
gated here** — the exact θ–β–M relation is
[`bench_oblique_shock`](../bench_oblique_shock/README.md)'s gate (it landed
separately, and evaluates Anderson 2006 by equation number at machine
precision) and the Billig correlation is
[`bench_billig_standoff`](../bench_billig_standoff/README.md)'s gate (it has
since landed too), so duplicating their bands in a third place is how bands
drift.

That the standoff is *reported* and not gated here matters more than it did when
this bench was written. `bench_billig_standoff` landed on main and returned
`WITHHELD` at M = 6: its four-rung ladder is non-monotone (`Δ/R` = 0.6369,
0.5532, 0.6067, 0.5827 at `R/Δx` = 10, 20, 40, 80 against Billig's 0.4395) and
it diagnoses a **measured carbuncle** on the staircased ghost-cell cylinder from
80 cells/D upward. The `billig` case here is M = 8 at **20 cells/D** and comes
out +41.19 % above the correlation — the same size of deviation, in the same
direction, from the same discretisation. So read this bench's Billig row as what
it is: the two marches reach the *same* answer to 5.9e-9 of `Δ/R`, and that
answer is not a validated standoff. Nothing here should be cited as one.

Note for whoever consolidates this: the θ–β–M helpers are now transcribed
*twice* in the tree — `theta_of_beta` and `beta_weak` exist both in this
bench's `main.rs` and in `bench_oblique_shock/oblique.rs`, with the same names
and different argument orders. Two independent transcriptions of the same
closed form is exactly the drift this paragraph warns about, one level down.
A `PROMOTE:` followup proposes extracting them.

## Why this exists

Every steady viscous hypersonic case on the CFD ladder — the Mach-8 25°/55°
double cone, the heated cylinder, the Billig standoff, Blasius — is bound by
*settling time*, not by accuracy. An explicit solver with one global `dt`
advances **every** cell at the stability limit of the single worst cell. In a
bow-shock flow that cell is in the hot post-shock gas (large `a`); on a
wall-clustered mesh it is the first wall-normal cell (small `dy`, viscous limit
`2ν/dy²`). Every other cell then runs far below its own limit.

Druguet, Candler & Nompelis (AIAA J **43**(3), 2005) and Wright, Candler & Bose
(AIAA J **36**(9), 1998, the DPLR paper) both reached for *implicit* line
relaxation to get converged double-cone grids at all. Local time stepping is the
cheap first rung of that ladder; implicit / line-relaxation methods are a
FOLLOWUP, not this change. The residual monitor and steadiness criterion added
with it are what an implicit driver needs anyway.

The method is classical: because the converged state is defined by `R(U) = 0`,
the path to it is irrelevant, so each cell may be advanced at its own stable
step. See `crates/cfd_steady/src/lib.rs` for the implementation note — it is
done as per-cell **RHS scaling** in `PreUpdate`, using
`U + dt_c·R == U + dt_ref·(r_c·R)`, so there is still exactly one copy of
SSP-RK3 in the tree.

**Which residual.** The monitor this bench gates on records the **RHS**,
`‖R_m(U)‖₂` per conserved equation — the thing that is zero at the steady state.
That is deliberately *not* the same quantity as
`cfd_output::DensityResidualMonitor`, which landed separately and records the
**solution change** `‖ρ(n) − ρ(n−k)‖₂` for the Kitamura orders-of-reduction
grading. The distinction matters here specifically: a solution-change norm scales
with `dt`, so under per-cell `dt` it is not comparable between the two marches
this bench compares, whereas the RHS norm is. See the module docs of
`crates/cfd_steady/src/lib.rs`.

## The four cases

| case | grid | physics | observable | independent reference (reported) |
|---|---|---|---|---|
| `wedge` | 120 × 48 × 1 uniform, `n = 60`/unit | inviscid M∞ 3, θ = 15°, HLLC 1st order | shock angle β from a linear fit of the density-gradient front, scanned **column by column** over the middle of the plate | exact θ–β–M relation, Anderson *Modern Compressible Flow* eq. (4.17) |
| `billig` | 25 × 41 × 1 uniform, `n = 20` cells/D | inviscid M∞ 8 cylinder, ghost-cell IBM, HLLC 1st order | bow-shock standoff Δ/R on the stagnation line, via `cfd_diag::mesh::blunt_body_standoff` | Billig 1967 correlation Δ/R = 0.386 exp(4.67/M²) |
| `stiff` | 48 × 24 × 1, geometric y growth 1.25 (dy_max/dy_min ≈ 169), **viscous** | M∞ 3 through a wall-clustered channel, HLLC 1st order | distance from the exact steady solution, `max \|ρ − ρ∞\| / ρ∞` | the undisturbed freestream is an *exact* steady solution of this configuration |
| `timeaccurate` | 200 × 4 × 1 | Sod tube, 300 steps, SSP-RK3 | bitwise state digest | — (identity) |

### Why there is a `stiff` case, and why the speedup gate lives on it

**Measured, and it is the central finding of this bench: on a uniform mesh with
inviscid hypersonic flow there is almost no per-cell `dt` spread to exploit.**
The two cases the goal named come out at `dt_max/dt_min` = 1.08 (wedge) and 1.43
(Billig), so they save only 7 % and 12 % of the steps and the wall-clock
speedups land at ×0.91 and ×1.08 (see the results table below) — a loss and a
near-null, both below any band worth gating. Across nine runs the wedge has
measured ×0.86, ×0.91, ×0.91, ×0.92, ×0.94, ×0.97, ×0.98, ×1.00 and ×1.02:
7 % fewer steps is simply not enough to pay for the per-step cost of computing
the ratios.

The reason is not a defect, it is arithmetic. The inviscid limit is
`(|u| + a)/Δx` summed over the axes. Across a strong bow shock the velocity
collapses and the sound speed rises *together*: at M∞ 8 the stagnation point has
`u ≈ 0` and `a₂ ≈ 3.7 a∞`, giving `λ ≈ 3 × 3.7 a∞/Δx`, while the freestream has
`λ ≈ (8 + 1) a∞/Δx + 2 a∞/Δx`. Those are within ~25 % of one another. Local time
stepping on a uniform inviscid grid is therefore almost a no-op *by
construction*.

Where it pays is where the goal's own motivation points — a **mesh** whose
spacing varies, which is every viscous wall-resolved mesh, because `λ` carries
`a/Δy` inviscidly and `2ν/Δy²` viscously. The `stiff` case is that
configuration reduced to its numerical essentials: a geometrically stretched
wall-normal mesh with the viscous terms on, and a flow whose exact steady
solution is known in closed form. G3 is gated there and reported everywhere.

The wedge case is **all boundary conditions and no immersed body**: the wedge
surface is a slip wall along `y = 0` and the freestream enters at `−θ` to it, so
the wall turns the flow by `+θ` and an attached oblique shock leaves the origin
at `σ = β − θ` to the wall. Nothing but the time stepping is under test.

Both modes of a case run **in the same process, back to back, on the same
host**, and both are stopped by the **same** steadiness criterion, so
"converged" means the same thing for both and the wall-clock comparison is
between two marches of one binary.

## Pass bands

Fixed here before the first run; the binary prints them before it marches
anything.

| gate | band | why this band |
|---|---|---|
| **G1 agreement** | `max` relative \|global − local\| over all five conserved variables ≤ **1e-3** | The fixed point is set by `R(U) = 0`; the two marches stop at the same residual, so the remaining difference should sit near that floor. 1e-3 is deliberately a *ceiling*, not a prediction: any real defect in the scaling (a stage missed, a ghost scaled, a solid cell scaled) moves the shock and shows up as an O(1) difference at the shock cells, orders above this. The measured value is reported. |
| **G2 observable** | \|global − local\| of the case observable ≤ **0.25 cells** of front position | A quarter cell is half of `cfd_diag`'s own gate on front roughness (0.5 cells) and well below its measured sub-cell noise floor (0.465 cells on one Billig case; see `crates/cfd_diag/README.md`). Tightening below the locator's noise would be gating on the instrument. |
| **G3 speedup** | wall-clock to steadiness, global/local ≥ **1.2×**, on the `stiff` case; **measured and reported, not gated**, on `wedge` and `billig` | The point of the change is speed, so a null result where there *is* `dt` spread is a FAIL, not a footnote. 1.2× is above plausible host noise for a back-to-back pair. On the two uniform-mesh cases there is no spread to exploit (see above), so gating a speedup there would be gating a quantity the physics sets to ~1; the measured value and the `dt_max/dt_min` that explains it are printed instead. This is a deliberate departure from the goal's wording, made because the measurement contradicted its premise. |
| **G5 exact** | `stiff` converges to the exact steady solution within **1e-6** relative in both modes | A pure equivalence test can be satisfied by two identically wrong answers. The `stiff` case has a closed-form steady solution, so it can rule that out, and it is the case carrying the speedup claim. |
| **G4 inert** | plugin absent vs plugin present-but-disabled: bitwise-identical state (ghosts included) **and** clock | This is what makes the plugin safe to compose into a shared setup routine. Bitwise is the only honest band for an identity claim. |

G4 is the *empirical* half of the off-by-default claim. The structural half is
cheaper to check and stronger: as of this commit the only things in the tree that
name `cfd_steady` or `LocalTimeSteppingPlugin` at all are the crate itself, its
tests, and this bench —

```sh
grep -rl "LocalTimeSteppingPlugin\|cfd_steady" --include=*.rs --include=*.toml examples/ crates/
```

— so no other example or crate even links the plugin, let alone enables it.
(The root `Cargo.toml` names it too, as a workspace member and as a dependency of
the top-level example bundle, which is how this bench gets at it; that is a
manifest edge, not a call site.) G4 exists for the day that stops being true.

The steadiness criterion both modes are stopped by is
`max_m ‖R_m‖₂ / peak_m ≤ 1e-8` for 5 consecutive steps, where `peak_m` is the
running maximum of that equation's residual norm and equations that never
carried a residual are excluded. Both parts of that are load-bearing; see
"Two defects this bench found in its own monitor" below.

A case in which both marches do not reach the criterion inside the step and
wall-clock caps is a **FAIL**, not a pass on a short run.

## Results

Run and regenerate with:

```sh
# the gate (both modes of all three cases, one process)
cargo run --release -p dev_field_efvm --bin bench_local_time_stepping -- \
    --case all --out examples/bench_local_time_stepping/data

# plots from the committed CSVs
python3 examples/bench_local_time_stepping/sweep.py
```

**Run again on 2026-12-27** on `x86_64-linux` with the solver of `82005844`; full output
in [`data/gate.log`](data/gate.log). G1, G2, G4 and G5 pass with unchanged bands. **G3, the
speedup, was not measured again:** it needs an idle machine. Its value stays ×1.73 from
2026-12-05 (`4eafe63`, [`data/gate_2026-12-05.log`](data/gate_2026-12-05.log)).
`plots/cost_to_steadiness.png` is from that day too.

| Quantity | 2026-12-05 | 2026-12-27 | Band |
|---|---|---|---|
| `wedge` agreement (G1) | 4.243e-10 | 4.243e-10 | 1e-3 |
| `billig` agreement (G1) | 9.693e-8 | 9.694e-8 | 1e-3 |
| `stiff` agreement (G1) | 1.065e-8 | 1.069e-8 | 1e-3 |
| `wedge` shock angle, difference (G2) | 2.6e-13 cells | 2.1e-13 cells | 0.25 cells |
| `billig` standoff, difference (G2) | 5.893e-8 cells | 5.894e-8 cells | 0.25 cells |
| `stiff` distance from the exact solution (G5) | 1.276e-9 / 1.193e-8 | 1.273e-9 / 1.196e-8 | 1e-6 |
| `stiff` steps, global and local | 7,433 / 4,141 | 7,436 / 4,142 | — |
| Sod digest, plugin absent and disabled (G4) | both `0xb876714e95558993` | both `0x24251888e2ab5874` | equal |
| `stiff` wall-clock speedup (G3) | ×1.73 | not measured | ×1.2 |

The converged shock angle and standoff are the same to every printed digit. Three commits
moved the rest:

- **`stiff`, three more steps:** `995ab9be` added heat conduction to the time-step limit.
- **`billig`, up to 2e-4 in the residual history:** `adcf5760` changed which cells of an
  immersed body get a mirrored state, and what a cell gets whose sample point has no gas.
- **All cases, last digits:** since `a2d56e0a` a newer FIELD adds up the faces of a cell in
  another order. The version before it still gives the old `wedge` and Sod histories byte
  for byte.

The rest of this section describes the record of 2026-12-05.

Measured 2026-12-05 on **mini-1** (`Elizabeths-Mac-Mini.local`, Apple M6),
release build, all four cases in one process, against `dev_field_efvm` **main @
4eafe63**; full output in [`data/gate_2026-12-05.log`](data/gate_2026-12-05.log). The same gate has now
been run **nine** times the same day, across **both Macs and elizabeth-hpc** and
against six successive mains; every deterministic quantity below (step counts,
field agreement, observables, `dt_max/dt_min`, digests) came out *identical* on
every run, and only the wall-clock numbers moved — see "Where this test is weak".

The strongest form of that statement: across those nine runs all nine
residual-history CSVs in [`data/`](data/) are **byte-identical** — not merely
agreeing to the printed digits, but the same bytes for all 30 000-odd recorded
residual values, on aarch64 and x86_64 alike. The equivalence being gated here is
therefore not a property of one host's floating point or of one tree.

The last two runs checked that mechanically rather than by eye: the Mac's
`data/` directory was pulled straight back over the committed one, and
`git status examples/bench_local_time_stepping/data/` then listed **only**
`summary.csv` as modified — whose diff is the wall-clock column and nothing
else. Two of the three plots came out byte-identical as well; only
`cost_to_steadiness.png`, which plots seconds, moved.

| case | G1 field agreement (band 1e-3) | G2 observable (band 0.25 cells) | steps global → local | wall-clock speedup | verdict |
|---|---|---|---|---|---|
| `wedge` | **4.24e-10** | **2.6e-13 cells** (β 32.33189° both) | 2 025 → 1 895 (×1.07) | **×0.91** (reported; ×0.86–×1.02 over nine runs) | PASS |
| `billig` | **9.69e-8** | **5.9e-8 cells** (Δ/R 0.586267 both) | 7 610 → 6 769 (×1.12) | ×1.08 (reported) | PASS |
| `stiff` | **1.07e-8** | exact-solution distance 1.3e-9 / 1.2e-8 (band 1e-6) | 7 433 → 4 141 (×1.79) | **×1.73** (gated) | PASS |
| `timeaccurate` | bitwise identical, digest `0xb876714e95558993` both | — | 300 / 300 | — | PASS |

These numbers are on top of the conservative viscous energy flux that landed in
`cfd_solver` on 2026-12-05 (shear work + Fourier flux in one face flux). That
change is also why the `stiff` case's *absolute* wall clock rose — the global-`dt`
march went from 4.28 s to 7.27 s on the same host (7.55 s here, on mini-1) —
while the local-vs-global *ratio* barely moved (×1.70 → ×1.73). A more expensive viscous operator makes the
per-cell-`dt` saving worth proportionally more, not less, which is the regime the
plugin exists for.

The wedge case has also been run at `n = 60` on **elizabeth-hpc** (Linux,
x86_64) as part of the MUSCL check below: it returned 2 025 → 1 895 steps, a
field agreement of 4.243e-10 and β = 32.33189° in both modes — the same numbers
to every digit printed above, on a different architecture. The equivalence
claim is therefore not an artefact of one machine's floating point.

Three things in that table are worth saying out loud:

* **The converged answers agree to 10 and 8 significant figures.** The wedge's
  shock angle is identical to 2.1e-13 degrees and Billig's standoff to 5.9e-9
  of `Δ/R`; the field difference is at the level of the residual the two marches
  stopped at. The fixed point really is independent of the path.
* **On the wedge, local time stepping buys nothing in wall clock** — ×0.91 here,
  and ×0.86 to ×1.02 over nine runs, i.e. break-even on average — even though it
  needs 7 % fewer steps: with `dt_max/dt_min` = 1.08 the per-step cost of computing the
  ratios and scaling the RHS eats the whole saving. That is the honest result on
  a uniform inviscid mesh and the reason G3 is not gated there.
* **On the stiff mesh the gain is real and is not an artefact of the step count**
  — ×1.79 in steps and ×1.73 in wall clock, i.e. the per-step overhead of the
  plugin is about 3 %.

[`data/summary.md`](data/summary.md) is regenerated from
[`data/summary.csv`](data/summary.csv); the residual histories are in
`data/*_residual.csv`, one per march, and the plots in [`plots/`](plots/):
`residual_history.png`, `cost_to_steadiness.png`, `agreement.png`.

## Where this test is weak

* **It is an equivalence test, not an accuracy test.** G1 and G2 would still
  pass if *both* marches converged to the same wrong answer. The anchors against
  the exact oblique-shock relation and the Billig correlation are reported here
  precisely so that a wrong-but-consistent pair is visible, but they are gated in
  their own benches.
* **The `stiff` case is a numerical case, not a physical one.** It has the
  stiffness a boundary-layer mesh carries but no boundary layer: slip walls, a
  uniform exact solution, and a perturbation that convects out. It therefore
  proves the equivalence and the speedup *on a stiff mesh*, which is what the
  plugin is for, but it is not evidence about a real viscous boundary-layer
  solution. A Blasius or cylinder-heating case with a no-slip isothermal wall is
  the next rung and is a FOLLOWUP.
* **The speedup is bounded by `max_ratio`, and by the stretching.** The `stiff`
  case's `dy_max/dy_min` is 169 but the measured `dt_max/dt_min` is only ~14,
  because the mesh is stretched in one direction only and the `x` and `z` terms
  of `λ` do not shrink with it. A real wall-resolved mesh clusters far harder
  and would see more. Nothing here measures a wall-resolved mesh.
* **MUSCL + minmod stalls the steady residual on the wedge.** Re-measured at the
  gated resolution (`n = 60`, elizabeth-hpc, 180 s cap per march): MUSCL-HLLC
  with minmod ran 19 668 steps (global) and 17 889 (local) with the residual
  plateaued at 6.7e-3 and 6.0e-3 of peak and **neither march converged**, so the
  bench reports `FAIL: both runs must reach the same steadiness criterion to be
  compared` — it refuses to compare two unconverged marches rather than quietly
  passing on a field difference. First order at the same resolution converged in
  2 025 / 1 895 steps to 8.7e-9. That stall is limiter chatter at the captured
  shock, a known phenomenon, and it is why the gated wedge run is **first
  order**. The price is accuracy, and it is the opposite of small: the gated
  first-order β is +0.0915° from the exact θ–β–M value, while the unconverged
  MUSCL field sits at +0.0017°. `--muscl` opts back in for anyone who wants to
  see the stall. Fixing it (residual smoothing, a limiter freeze near
  convergence) is a FOLLOWUP.
* **Wall-clock is measured once per mode, on a shared host — and the noise is
  now quantified.** The Macs run several fleet jobs at a time (both were
  oversubscribed, 6–9 jobs against 4 slots, while this ran). Running the same
  gate nine times across both Macs and elizabeth-hpc reproduced every
  deterministic quantity exactly — byte-identically, in the residual CSVs — and
  moved the wedge wall-clock ratio over
  ×0.86 / ×0.91 / ×0.91 / ×0.92 / ×0.94 / ×0.97 / ×0.98 / ×1.00 / ×1.02
  — about 19 % of spread on a ratio of two ~4 s marches. The gated `stiff` number
  was ×1.70, ×1.72, ×1.73 × five, and ×1.75, so it clears its ×1.2
  band by much more than that spread, but
  a wall-clock ratio measured this way should be read with a ~±15 % error bar and
  steps-to-steadiness (×1.79, identical on every run) is the host-independent
  number. The host is printed with every run.
* **The residual monitor is a necessary, not sufficient, convergence test.** A
  small residual cannot distinguish a converged steady state from a small-amplitude
  limit cycle. On a genuinely unsteady case (vortex shedding; the Type V
  double-cone interaction of Wright et al. 2000) it will stall at a floor rather
  than converge, and the stop criterion will correctly never fire — the full
  history is kept so that a stall is visible rather than inferred.
* **`max_ratio` is a tuning parameter.** It defaults to 50 and the number of
  cells it caps is reported, so a run dominated by the cap is visible. It is not
  derived from anything; an uncapped run on a strongly clustered mesh is a known
  failure mode of LTS and the cap is the standard remedy, not a principled bound.
* **Local time stepping is not time-accurate.** That is the design, not a defect.
  The `timeaccurate` case measures how much a Sod tube moves when the plugin is
  switched on — a number reported to show that the default matters.

## Two defects this bench found in its own monitor

Both were found by running it, and both are now unit-gated in `cfd_steady`:

1. **Normalising the residual on the first record is wrong twice over.** The
   wedge starts from a uniform freestream, which is almost a solution away from
   the boundaries, so `‖R⁰‖` is tiny and `‖R‖/‖R⁰‖` never falls: 30 617 steps
   reported 6.7e-3 while visibly converged. Hypersonic starts have the opposite
   problem — they spike one to two orders *above* their initial residual before
   decaying. The criterion therefore normalises on the **running peak** of each
   equation (`SteadyCriterion::normalise_on_peak`, default `true`); both
   measures are stored and written to the CSVs.
2. **A per-equation ratio explodes when an equation starts at zero.** The Billig
   case's 1-D uniform initial condition has an identically zero transverse-momentum
   residual, so the first non-zero value gave a ratio of 6.1e15 and the
   divergence detector fired on step 1 of a perfectly healthy run. Equations whose
   denominator is more than twelve orders below the largest are now excluded from
   the measure (`worst_ratio`), gated by
   `an_equation_that_never_carried_residual_is_excluded`.

## FOLLOWUPs this bench does not cover

* Implicit / line-relaxation (DPLR-style) stepping — Wright, Candler & Bose 1998
  is in `nas_txt/`; this was explicitly left out of scope.
* A viscous, wall-resolved steady case with a no-slip isothermal wall (Blasius,
  cylinder heating) where the speedup should be far larger than measured here.
* The MUSCL/minmod steady-residual stall on the wedge.
* Residual smoothing and multigrid, the next two rungs of the explicit-steady
  ladder.
