# Double Mach Reflection — strong-shock AMR stress test

![density at four resolutions](plots/density_resolution_series.png)

The Mach 10 shock striking a 30° wedge, run at four resolutions and with p4est
AMR on versus off at matched finest spacing. Structure is gated **quantitatively**
— primary and secondary triple-point coordinates measured from the density field
by a stated detection rule — with the conventional density-contour figure kept as
a secondary, by-eye check against the literature plates.

* **Evidence tier:** Cross-code / published-simulation. There is no exact
  solution for this flow, and no paper tabulates the triple-point coordinates;
  the reference numbers below were **read off published figures**.
* **Binary:** `double_mach_reflection` (`examples/bench_double_mach_reflection/`)
* **Driver:** `sweep.py` — runs the cases, applies the detection rule,
  regenerates every plot in `plots/`, and rewrites the verdict block below.

```sh
python3 examples/bench_double_mach_reflection/sweep.py --run   # run + analyse
python3 examples/bench_double_mach_reflection/sweep.py         # analyse out/
```

Uniform cases go to a Mac mini via `mac-run`; the AMR cases need p4est, which is
not installed on the Macs, so they run on elizabeth-hpc. Every reported wall time
records its host.

## The problem, taken from the primary source

Woodward & Colella, *The numerical simulation of two-dimensional fluid flow with
strong shocks*, J. Comput. Phys. **54** (1984) 115–173,
[doi:10.1016/0021-9991(84)90142-6](https://doi.org/10.1016/0021-9991\(84\)90142-6),
§IVc (p. 136):

> Our test problem involves a Mach 10 shock in air (γ = 1.4) which initially
> makes a 60° angle with a reflecting wall. The undisturbed air ahead of the
> shock has a density of 1.4 and a pressure of 1. The reflecting wall lies along
> the bottom of the problem domain, beginning at x = 1/6. […] The short region
> from x = 0 to x = 1/6 along the bottom boundary at y = 0 is always assigned
> values for the initial post-shock flow. […] The left-hand boundary is also
> assigned values for the initial post-shock flow, and at the right-hand
> boundary, at x = 4, all gradients are set to zero. The values along the top
> boundary are set to describe the exact motion of the initial Mach 10 shock.

Domain `[0,4] × [0,1]`, reported at `t = 0.2`, plotted over `0 ≤ x ≤ 3` — all as
in the source. The initial jump is placed at the cell centre, the "narrowest
possible description on the grid" WC used; they note the resulting starting error
themselves, and Kemm (2014) shows that smearing it does not remove it.

States: ahead `(ρ, u, v, p) = (1.4, 0, 0, 1)`; behind
`(8, 8.25 cos 30°, −8.25 sin 30°, 116.5)`. The incident shock line is
`x_s(y, t) = 1/6 + y/√3 + (20/√3) t`, which at `y = 1` is the familiar
`1/6 + (1 + 20t)/√3`.

### Numerics

Inviscid Euler on FIELD's finite-volume tier: HLLC, MUSCL with minmod-limited
slopes on conserved variables, TVD-RK3, CFL 0.3. Single rank. The domain is one
cell thick in z with slip walls, so the flow is exactly two-dimensional
(`w ≡ 0`, and the z flux never touches ρ, ρu, ρv or ρE).

The bottom and top boundaries cannot be expressed through
`cfd_boundary::BoundaryCondition`, whose contract is owner-only
(`ghost(interior, side, eos)`): the bottom switches rule at `x = 1/6` and the top
is a function of position **and** time. This benchmark therefore registers its
own `Boundary`-phase system, generic over `FvMesh`, which reads the face centroid
and the solver clock — so the uniform grid and the p4est forest get byte-identical
boundary treatment. See the FOLLOWUP note at the end.

**That hand-rolled system is deliberately temporary, and this benchmark does not
own its replacement.** Goal `cfd-plugin-efvm-boundary-face-time-context-and-mass-budget`
owns widening the `cfd_boundary::BoundaryCondition` trait to carry the face
centroid and the solver clock, and will rebase onto this branch once it lands and
replace `dmr.rs::dmr_boundary_system` with the widened trait. Nothing in
`crates/cfd_boundary` or any other crate `src/` is touched here, precisely so that
rebase stays clean: the trait widening is made in one place, by the goal that owns
it, rather than half-made here. Until then `dmr_boundary_system` is the gate's
boundary treatment and must be read as benchmark-local code, not as a proposed
API.

## The detection rule

Both triple points are located from the committed **density** field, sampled onto
a uniform picture grid at the run's finest spacing, by intersecting two
straight-line fits. Nothing is eyeballed and nothing is fitted to the reference.

**Primary triple point** (incident shock `i` meets Mach stem `m`):

1. `ρ_half = ½(1.4 + 8.0) = 4.7`, the midpoint of the incident shock's density
   jump.
2. For each sample row, `x_f(y)` = the largest `x` with `ρ ≥ ρ_half`, linearly
   interpolated between the bracketing samples. Above the triple point that
   locus is the incident shock; below it, the Mach stem, which stands further
   downstream.
3. Least-squares line through `x_f(y)` for `y ∈ [0.60, 0.90]` (incident shock,
   clear of the triple point and of the top ghost row).
4. Least-squares line through `x_f(y)` for `y ∈ [0.10, 0.30]` (Mach stem, clear
   of the wall jet).
5. The triple point is their intersection.

**Secondary triple point** (reflected shock `r` meets the secondary Mach stem
`m′`):

1. `ρ_sec = 9.0`, strictly above the once-shocked density 8.0 that is found
   ahead of both `r` and `m′`, and below the twice-shocked density behind them.
2. For each sample column, `y_t(x)` = the largest `y` with `ρ ≥ ρ_sec`, again
   sub-sample interpolated. This upper front kinks at the secondary triple point.
3. Least-squares lines over `x ∈ [2.35, 2.62]` (the straight part of `r`) and
   `x ∈ [1.80, 2.10]` (the locally straight part of `m′`); the triple point is
   their intersection.

Band definitions live in `config.toml` and are read, not recomputed, by
`sweep.py`.

## The published reference values, and how they were obtained

**No paper tabulates these coordinates.** Woodward & Colella describe the
structure in words ("Two Mach stems form, with two contact discontinuities") and
show it in Fig. 4; the phrase "triple point" does not appear in their text. The
coordinates below were therefore **measured off the published figures**, by
rendering the PDF page at 8–12× and calibrating the axes from the printed tick
marks:

| source | figure | scheme / grid | primary TP | secondary TP |
| --- | --- | --- | --- | --- |
| Woodward & Colella 1984, Fig. 4a | density, 30 contours 1.731–20.92 | PPMDE, Δx = Δy = 1/120 | (2.742, 0.444) | (2.239, 0.387) |
| Kemm 2014 ([arXiv:1404.6510](https://arxiv.org/abs/1404.6510)), Fig. 4 left | vertical momentum ρv | clawpack 2nd-order TVD, Δ = 1/480 | (2.748, 0.469) | (2.219, 0.406) |

Calibration check: the WC1984 y axis is linear to 703.5 px per unit over its
eleven printed ticks, and the measured incident-shock trace fits the analytic
line `x = 1/6 + 11.547 t + y/√3` at the figure's own labelled time
`t = 2.0026e-1` with a scale of 692.1 px per unit in x. Reading the primary
triple point as the intersection of the drawn Mach stem with the analytic
incident-shock line gives `y = 0.437…0.454` depending on whether the ~0.011
line-width offset of the drawn shock is removed, hence the ±0.02 reading
uncertainty quoted below. The same two sources also fix the **conventional
contour set** used in the committed figure: WC1984 Fig. 4a's own caption line
reads `30 contours: 1.731e+00 to 2.092e+01`.

**`benchmarks.csv` is wrong about Liska2003 here.** The coordinator's
`cfd_literature/benchmarks.csv` row V08 cites `WoodwardColella1984; Liska2003`.
Liska & Wendroff, *Comparison of several difference schemes on 1D and 2D test
problems for the Euler equations*, SIAM J. Sci. Comput. **25** (2003) 995–1017
([doi:10.1137/S1064827502402120](https://doi.org/10.1137/S1064827502402120)),
contains **no double Mach reflection problem**: its 2-D suite is a smooth
periodic wave, six 2-D Riemann problems (cases 3, 4, 6, 12, 15, 17), Noh,
Rayleigh–Taylor, implosion and explosion. Kemm (2014) is used as the second
independent published simulation in its place; it uses the WC setup verbatim and
is the standard modern reference on how to set this test up.

### Acceptance bands

The accepted interval for each triple point is the **hull of the two published
readings**, widened by

* the figure-reading uncertainty, ±0.020 per coordinate, and
* a resolution allowance of **8 finest cells**. A limited second-order scheme
  smears a shock over roughly four cells, and a corner located by intersecting
  two fitted fronts inherits about twice that.

So the band tightens as the grid refines: ±0.087 at 1/120, ±0.037 at 1/480. The
AMR gates compare the adaptive run against the *matched uniform run*, not against
the literature, because that comparison isolates the effect of adaptation.

## Results

<!-- BEGIN RESULTS -->
| gate | measured | band | verdict |
| --- | --- | --- | --- |
| G1 primary triple point (uniform 1/240) | (2.727, 0.427) | x in [2.689, 2.801], y in [0.391, 0.522] | PASS |
| G2 secondary triple point (uniform 1/240) | (2.240, 0.395) | x in [2.166, 2.292], y in [0.334, 0.459] | PASS |
| G3a primary triple point, AMR vs matched uniform | 0.0047 (0.6 cells) | <= 0.0333 (4 cells) | PASS |
| G3b secondary triple point, AMR vs matched uniform | 0.0219 (2.6 cells) | <= 0.0333 (4 cells) | PASS |
| G4a wall-jet peak density, AMR vs uniform | 16.260 vs 16.708 (rel 0.027) | rel <= 0.1 | PASS |
| G4b wall-jet peak location | dx = 0.0000 (0.0 cells) | <= 4 cells | PASS |
| G4c primary slip line at x = 2.6 | y = 0.333 vs 0.333 (0.0 cells) | <= 4 cells | PASS |
| G4d primary slip-line sharpness retained | 1.274 / 0.687 = 1.85 | >= 0.6 | PASS |
| G5b regrid transfer mass residual | 4.801e-14 over 454 regrids | <= 1e-12 | PASS |
| G5a discrete mass budget |M(T) - M(0) + outflow| / M(0), worst case | 3.714e-12 | <= 1e-11 | PASS |

| case | cells | steps | wall s | host | arch | primary TP | secondary TP |
| --- | --- | --- | --- | --- | --- | --- | --- |
| uniform 1/60 | 14400 | 988 | 13 | Elizabeths-Mac-Mini-2 | aarch64 | (2.731, 0.397) | (2.303, 0.403) |
| uniform 1/120 | 57600 | 2026 | 135 | Elizabeths-Mac-Mini-2 | aarch64 | (2.729, 0.421) | (2.253, 0.399) |
| uniform 1/240 | 230400 | 4160 | 949 | Elizabeths-Mac-Mini-2 | aarch64 | (2.727, 0.427) | (2.240, 0.395) |
| AMR base 1/60 + 1 level | 28575 | 4538 | 1148 | elizabeth-hpc | x86_64 | (2.726, 0.417) | (2.275, 0.396) |

Cases not present in `out/`: uniform_480.

**Overall: PASS**
<!-- END RESULTS -->

![triple point convergence](plots/triple_point_convergence.png)

Under refinement the measured triple points move *towards* the published
readings and the spacing between successive resolutions shrinks: the primary
point's y goes 0.397 → 0.421 → 0.427 against a published 0.444–0.469, and the
secondary point's x goes 2.303 → 2.253 → 2.240 against a published 2.219–2.239.
The residual offset of the primary point in y is consistent with this scheme
being more diffusive than PPM at the same spacing — WC's own Fig. 9 shows
Godunov and MUSCL placing that corner lower than PPM on identical grids.

**The 1/480 case has not been folded in, and is the one declared number this
benchmark does not have.** It is the fourth declared resolution and takes roughly
two hours of single-core wall time on a Mac mini, which did not fit the budget of
the goal that first ran this benchmark, nor of the goal that landed it.
`sweep.py` reports any declared case missing from `out/` explicitly (see the line
under the table above) rather than silently dropping it, and
`--resolutions 480` exists so it can be run as its own job without re-running the
rest of the ladder. Re-running `sweep.py` once `out/uniform_480/` exists
regenerates every plot and this block with the fourth point included, and tightens
G1/G2's resolution allowance from ±0.054 to ±0.037 — so folding it in makes the
gate strictly harder, and the two gates are being reported here against the looser
±0.054 band.

![AMR on versus off](plots/amr_on_off.png)

### Mass conservation across refinement jumps

Total mass is *not* constant here — the domain has an inflow and an outflow — so
the conservation claim is made as a budget instead. Summing the discrete flux
divergence over owned cells makes every interior face cancel identically,
including the coarse/fine faces across a refinement jump, leaving only physical
boundary faces. Composing the Shu–Osher RK3 stages gives

```
U^{n+1} = U^n + dt [ 1/6 L(U^n) + 1/6 L(U^(1)) + 2/3 L(U^(2)) ],
```

so the exact discrete mass change over a step is `dt` times that weighting of the
per-stage boundary mass flux, which the run accumulates in the same arithmetic
the flux system uses. `|M(T) − M(0) + outflow| / M(0)` is then a pure round-off
quantity, and a non-conservative coarse/fine interface would show up in it
directly. The regrid transfer is checked separately: each adaptation records the
relative mass change it caused, and the worst over the run is gated.

## The landing run (2026-12-05)

This benchmark was coded and first run on branch
`auto/cfd-efvm-double-mach-reflection-amr`, whose worker was killed before it
reported. It was landed by re-running it end to end rather than by trusting the
committed block, and the re-run is what the numbers above come from.

* **The uniform ladder ran on ONE Mac mini**, `Elizabeths-Mac-Mini-2`
  (`aarch64-apple-darwin`, release), all three rungs in one `mac-run`
  invocation. `MAC_RUN_HOST` is recorded per case in `out/<case>/summary.json`
  and reproduced in the `host` column above. Pinning matters here: the ladder is
  compared against *itself* to read convergence, so letting `mac-run --host auto`
  spread it over two machines would mix two sets of last-bit results into one
  reading. `sweep.py --mac-host` exists for that reason.
* **The AMR case ran on `elizabeth-hpc`** (`x86_64`, release), because it needs
  p4est and the Macs do not have it. Its wall time (1148 s against the 378 s
  first recorded) is not comparable: the box was running other fleet jobs.
  Never read a Mac time against an elizabeth-hpc time as if they came from one
  machine.
* **What reproduced.** All ten gate rows came back character-for-character, and
  every physics field in `results.json` to full printed precision. The AMR case
  reproduced **bit-identically**, including `mass_initial`
  `1.43383333333312463e-1`, `mass_final` `5.23582596301553904e-1`, outflow
  `-3.80199262968192953e-1`, 4538 steps, 28575 cells and 454 regrids. All three
  committed plots regenerated **byte-identically** (`md5`
  `9aece163…` density series, `f136dfad…` triple-point convergence,
  `fcfd4b89…` AMR on/off).
* **What moved, and it is not physics.** Only `wall_s` and `host`. The uniform
  1/120 rung had originally run on `Elizabeths-Mac-Mini` and ran on
  `Elizabeths-Mac-Mini-2` in the landing run, and gave *identical* triple
  points — incidental evidence that the two Macs agree bit-for-bit here, not a
  promise that they always will.
* **No band was widened**, and nothing in any crate `src/` was touched.

## Where this test is weak

* **Triple-point extraction is resolution-sensitive.** The corner is located by
  intersecting two straight-line fits to a front that the scheme smears over
  several cells; the fitted intersection moves with resolution even when the
  underlying solution has converged. The declared resolution allowance makes
  that explicit rather than hiding it.
* **The published coordinates are read from figures, not tabulated.** Both
  reference points carry a ±0.02 reading uncertainty that is larger than the
  spread between the two sources in x, and comparable to it in y. The two
  published readings also come from different quantities (density for WC, ρv for
  Kemm) at different resolutions, so the hull is a band of *published practice*,
  not a converged value.
* **There is no exact solution.** This is a cross-code comparison. Agreement
  means "this solver puts the shock structure where two published simulations put
  it", not "this solver is correct".
* **Scheme and reference schemes differ.** The references are PPM (3rd order)
  and a wave-propagation TVD scheme with CFL-Superbee/Superpower limiting; this
  is HLLC + minmod MUSCL, which is more diffusive. The jet and especially the
  secondary slip line are correspondingly less resolved, and the secondary slip
  line — the feature WC call the real challenge — is only marginally visible at
  these resolutions in ρv.
* **The initial and top-boundary shocks are under-resolved by construction.**
  Kemm (2014) shows this produces two distinct numerical artefacts in the
  standard `[0,4] × [0,1]` setup that no amount of smearing removes. The setup is
  kept as published, so those artefacts are present here too; they sit near the
  secondary slip line and are a known contaminant of any by-eye reading there.
* **G4d can only catch a *loss* of slip-line sharpness, not certify a gain.**
  Sharpness is the largest density jump between adjacent samples of the picture
  grid, which is at the finest spacing. Where the AMR run is at base level, one
  of its cells spans several picture samples, so the whole cell-to-cell jump
  lands in a single sample step and the measured "sharpness" can come out
  *larger* than the uniform run's — which is what happens here (ratio 1.85).
  Read the gate as "the slip line did not get smeared away", not as "AMR
  resolved it better".
* **The refinement tagger follows the shocks, not the jet.** The final level map
  shows the normalised-jump sensor at τ = 0.08 tracking the incident shock, the
  reflected shock, the Mach stem and the secondary Mach stem, while the interior
  of the doubly-shocked region — where the wall jet and the primary slip line
  live — stays at the base level. The jet peak and slip-line gates still pass,
  but the adaptive run is resolving that region at 1/60, not 1/120. A sensor
  tuned for contacts (a vorticity or entropy-gradient term) would be the obvious
  next step.
* **The AMR and uniform runs do not take the same time step.** `cfl_system`
  (structured) sums `(|u_i| + a)/Δx_i` over the three axes while
  `cfl_generic_system` (forest) uses `3(|V| + a)/V^(1/3)`; at the same CFL number
  the forest run ends up with a time step about 2.3x smaller here (4538 steps
  against 2026). Comparisons between the two therefore carry a temporal-accuracy
  difference as well as a spatial one, and the AMR wall time is not a like-for-
  like cost comparison.
* **p4est is a 3-D octree.** A refinement level splits z as well as x and y, so
  a level-L refined region of this nominally 2-D problem carries 2^L redundant z
  layers. Cell counts and wall times for the AMR case are reported as measured
  and should **not** be read as the cost of a 2-D block-AMR code.
* **Single rank.** No MPI decomposition is exercised; `field_p4est`'s cross-rank
  halo is covered by `examples/p4est_multirank`, not here.
* **AI assistance.** The implementation and this harness were produced with AI
  assistance. The checks available are the quantitative comparison against two
  independently published simulations, the committed figure against the
  literature plates, the round-off mass budget, and review — not a claim of broad
  solver verification.

## Reusable pieces (FOLLOWUP candidates, not moved in this PR)

* `grid.rs` — `SlotMap`, `sample_to_grid`, `transfer_cells`, `write_npy`: a
  finest-spacing lattice over any Cartesian mesh, giving O(cells + slots) point
  location, uniform-grid sampling of an adaptive field, and an exactly
  conservative regrid transfer. Nothing in it is CFD-specific.
* `dmr.rs::dmr_boundary_system` — the pattern of a position- and time-dependent
  boundary system. The owner-only `BoundaryCondition` trait cannot express it; a
  richer trait taking the face centroid and the clock would let this live in
  `cfd_boundary` instead of in every example that needs a moving boundary state.
  **Already owned, not open:** goal
  `cfd-plugin-efvm-boundary-face-time-context-and-mass-budget` is doing exactly
  this widening and will rebase onto this branch and delete the hand-rolled
  system. Do not promote it from here.
* `dmr.rs::MassBudget` — the RK3-weighted boundary mass budget, which turns
  "is the scheme conservative" into a round-off check on an open domain.
