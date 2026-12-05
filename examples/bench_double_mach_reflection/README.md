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
| G3a primary triple point, AMR vs matched uniform | 0.0048 (0.6 cells) | <= 0.0333 (4 cells) | PASS |
| G3b secondary triple point, AMR vs matched uniform | 0.0213 (2.6 cells) | <= 0.0333 (4 cells) | PASS |
| G4a wall-jet peak density, AMR vs uniform | 16.254 vs 16.708 (rel 0.027) | rel <= 0.1 | PASS |
| G4b wall-jet peak location | dx = 0.0000 (0.0 cells) | <= 4 cells | PASS |
| G4c primary slip line at x = 2.6 | y = 0.333 vs 0.333 (0.0 cells) | <= 4 cells | PASS |
| G4d primary slip-line sharpness retained | 1.279 / 0.687 = 1.86 | >= 0.6 | PASS |
| G5b regrid transfer mass residual | 4.801e-14 over 241 regrids | <= 1e-12 | PASS |
| G5a discrete mass budget |M(T) - M(0) + outflow| / M(0), worst case | 3.714e-12 | <= 1e-11 | PASS |

| case | cells | steps | wall s | host | arch | primary TP | secondary TP |
| --- | --- | --- | --- | --- | --- | --- | --- |
| uniform 1/60 | 14400 | 988 | 22 | Elizabeths-Mac-Mini-2 | aarch64 | (2.731, 0.397) | (2.303, 0.403) |
| uniform 1/120 | 57600 | 2026 | 170 | Elizabeths-Mac-Mini-2 | aarch64 | (2.729, 0.421) | (2.253, 0.399) |
| uniform 1/240 | 230400 | 4160 | 1049 | Elizabeths-Mac-Mini-2 | aarch64 | (2.727, 0.427) | (2.240, 0.395) |
| AMR base 1/60 + 1 level | 28554 | 2408 | 292 | elizabeth-hpc | x86_64 | (2.726, 0.417) | (2.274, 0.396) |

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
reported. It was landed by re-running it end to end on the tree **rebased onto
current `main`**, rather than by trusting the committed block, and the numbers
above come from that re-run.

* **The uniform ladder ran on ONE Mac mini**, `Elizabeths-Mac-Mini-2`
  (`aarch64-apple-darwin`, release). `MAC_RUN_HOST` is recorded per case in
  `out/<case>/summary.json` and reproduced in the `host` column above. Pinning
  matters here: the ladder is compared against *itself* to read convergence, so
  letting `mac-run --host auto` spread it over two machines would mix two sets of
  last-bit results into one reading. `sweep.py --mac-host` exists for that reason.
  (The 1/240 rung took two attempts — the first was interrupted at step 2000 of
  4160 by a signal to `mac-run`, not by anything in the run — and was re-run to
  completion on the same host.)
* **The AMR case ran on `elizabeth-hpc`** (`x86_64`, release), because it needs
  p4est and the Macs do not have it. Never read a Mac wall time against an
  elizabeth-hpc wall time as if they came from one machine.

### What reproduced, and the one thing that moved

**The uniform ladder reproduces exactly.** All three rungs returned every physics
field bit-identically — including both triple points to all 17 digits
`results.json` carries, `mass_initial`, `mass_final`, `mass_outflow`,
`mass_residual` and the step counts 988 / 2026 / 4160. The only fields that moved
are `wall_s` (a loaded Mac: 16 / 145 / 1127 s against 13 / 135 / 949 s), which is
not a physics number.

**The AMR case did NOT reproduce, and the cause is traceable to `main`.** While
this branch was unmerged, `main` landed `d81ac36` (*bench_cfl_consistency: one
CFL formula for the structured and forest paths*), which replaced
`cfl_generic_system`'s `3(|V| + a)/V^(1/3)` estimate with the same
`inviscid_lambda` over `directional_cell_sizes` that the structured path uses.
That commit's own message names this class of comparison as what it was fixing:
"every AMR-versus-uniform comparison this repo has published compared two
different time steps". So the forest half of this gate now runs at the corrected,
larger step, and every number downstream of the step count moved:

| AMR case | first run | this re-run | why |
| --- | --- | --- | --- |
| steps | 4538 | 2408 | the corrected forest CFL estimate |
| regrids | 454 | 241 | one regrid every 10 steps, so it follows the step count |
| cells at `t = 0.2` | 28575 | 28554 | a different regrid history, 0.07 % |
| `mass_final` | 5.23582596301553904e-1 | 5.23581469722116832e-1 | 8th significant digit |
| `mass_residual` | 3.383709e-13 | 5.125893e-13 | both ~1e-13, band 1e-11 |
| `regrid_mass_residual` | 4.800685e-14 | 4.800685e-14 | **bit-identical** |
| primary triple point | (2.726141652073109, 0.4171914755603688) | (2.7261246895530236, 0.41718345389013967) | moved 1.876e-5 = **0.0023 finest cells** |
| secondary triple point | (2.274970272039688, 0.3955130568876388) | (2.2743257831169155, 0.39562512693399776) | moved 6.542e-4 = **0.0785 finest cells** |

The worst regrid transfer residual is bit-identical across a run with 213 fewer
adaptations because the worst one is the *first* — the adaptation applied to the
initial condition, which is the same in both runs.

**No gate changed verdict and no band was touched.** The four gate rows that
moved did so in their last printed digit or two: G3a 0.0047 → 0.0048, G3b 0.0219
→ 0.0213, G4a's AMR jet peak 16.260 → 16.254 (the uniform 16.708 is unchanged),
G4d 1.85 → 1.86. The move is in the fourth decimal place and the tightest of the
four, G3b, still clears its band by 1.56x (0.0213 against 0.0333) — it was the
tightest before the re-run too, at 1.52x, so the corrected time step moved it
very slightly *further* inside. Overall: PASS, 10/10.

**All three plots changed** and are re-committed: `amr_on_off.png`
`fcfd4b89…` → `7ca42f18…`, `density_resolution_series.png` `9aece163…` →
`5148977b…`, `triple_point_convergence.png` `f136dfad…` → `507fb86c…`. Since every
uniform number is bit-identical, the only thing that can have changed any of the
three is the AMR case each of them carries.

**This re-run makes the gate stronger, not weaker.** The AMR-versus-uniform
comparison is the point of G3 and G4, and before `d81ac36` it was being made
across a 2.24x time-step difference that nobody had accounted for. It is now made
at a step ratio of 1.19 — see the time-step item under *Where this test is weak*,
which this re-run required rewriting.

**Nothing in any crate `src/` is touched here.** In particular
`crates/cfd_boundary` is untouched, so that
`cfd-plugin-efvm-boundary-face-time-context-and-mass-budget` can rebase onto this
and make the trait widening in one place. The one source change this re-run
needed was in the benchmark itself: `main` deleted the dead `SolverConfig::muscl`
flag, which this example was one of the call sites setting, so the field is
dropped. Reconstruction is selected by
`MusclPlugin::<M>::hllc().with_limiter(..)` on both paths and the flag selected
nothing — which the bit-identical uniform ladder above is the evidence for, not
merely the argument.

### The second re-run, 129 commits of `main` later (2026-12-05)

The section above landed the gate on the `main` of the day. `main` then moved
**129 commits** before this branch merged, so the whole benchmark was run a
third time, from an **empty `out/`**, on the merged tree (`main` @ `6c11274`).
Nothing was carried over: both halves were rebuilt and re-run.

**Every physics number reproduced bit-identically, in all four cases** — the
three uniform rungs *and* the AMR case, which is the half that had moved before.
All 16 physics fields of each `out/<case>/summary.json` compare equal to the
committed `results.json`: both triple points to all 17 digits, `mass_initial`,
`mass_final`, `mass_outflow`, `mass_residual`, `regrid_mass_residual`, the step
counts 988 / 2026 / 4160 / 2408, 28554 cells and 241 regrids.

**All three committed plots regenerated byte-identically**, so they do not
appear in this diff at all:

| plot | md5, before and after |
| --- | --- |
| `amr_on_off.png` | `7ca42f1852f4ee592c99859e8da4a5aa` |
| `density_resolution_series.png` | `5148977b6c82ac620d61513376158029` |
| `triple_point_convergence.png` | `507fb86c1409db532c5407c90496d7e2` |

The only numbers that moved were the four `wall_s` fields — that re-run measured
16.0 / 145.4 / 1126.6 / 320.8 s against the first run's
13.1 / 111.1 / 916.8 / 288.3 s. Those are machine-load numbers, not physics, and
the two sets are not comparable as timings. Every gate row, every band and the
`PASS`, 10/10 verdict were unchanged. **Correction, made by the third re-run
below:** that paragraph claimed `results.json` *gained* those four fields, and it
did not — the file that actually landed kept the first run's
13.1 / 111.1 / 916.8 / 288.3 s, so the committed tree and this sentence
disagreed. The third re-run commits its own measured timings and the
disagreement is gone.

Hosts, again recorded per case from `MAC_RUN_HOST`: the uniform ladder on
**ONE** Mac mini, `Elizabeths-Mac-Mini-2` (`aarch64`, release), and the AMR case
on `elizabeth-hpc` (`x86_64`, release) because it needs p4est. The ladder was
pinned with `sweep.py --mac-host mini-2 --resolutions 60,120,240`, i.e. the same
host as the run it is being compared against, so that a last-bit host difference
could not be mistaken for an effect of the 129 commits.

The fragment's fail-loud property was re-proved by mutation on this tree:
perturbing G4d's *recorded* sharpness ratio in `results.json` below its own
*recorded* band renders the row as 9/10, not 10/10, and the file was restored
byte-identically afterwards.

**One thing about the surrounding tree, which is not this benchmark's:**
`tools/registry.py index` — the generator that is supposed to emit
`examples/VALIDATION.md` — currently exits 2 on `main` itself, for a reason that
has nothing to do with this gate: `examples/bench_prandtl_meyer/` has no
`bench.toml` fragment at all (its fragment exists only on the unmerged branch
`auto/cfd-efvm-per-bench-registries`). That was reproduced against
`origin/main`'s own tree, so it is not a merge artefact of this branch, and the
committed `examples/VALIDATION.md` has visibly drifted as a result — by the third
re-run below it carried **five** `bench_sedov_blast` rows and three each of
`bench_cfl_consistency` and `bench_stokes_first`, up from four / two / two one
`main` earlier. (The second defect this paragraph used to name,
`examples/bench_sedov_blast/bench.toml` pointing at the non-existent
`sweep.py:BANDS.G5_energy_drift`, has since been fixed on `main` and is gone.) Fixing other benchmarks' fragments is out of scope here, so this
row was produced by calling the generator's own `row_text()` on *this* bench's
fragment — the same code path, so the row's numbers are still read out of the
committed `results.json` at generate time and none of them is typed in — and
appended at the end of the Validations table without touching another entry.
Two FOLLOWUPs are filed for the two defects; once either is fixed,
`registry.py index` reproduces this row.

### The third re-run, a further 52 commits of `main` later (2026-12-05)

`main` moved **52 commits** again — the per-bench registry rows under
`validation/rows/`, the AUSM entropy fix, the MMS viscous operator benchmark —
before this branch could merge, so the verdict was not trusted a fourth time
either. The whole gate was run once more from an **empty `out/`** on the merged
tree, both halves rebuilt from scratch.

**Every physics number reproduced bit-identically again, in all four cases.** A
field-by-field comparison of the 108 case fields in `results.json` against the
four fresh `out/<case>/summary.json` files returns equality on **104** of them,
the other four being the `wall_s` timings. That includes both triple points of
every case to all 17 digits, `mass_initial`, `mass_final`, `mass_outflow`,
`mass_residual`, `regrid_mass_residual`, the step counts 988 / 2026 / 4160 /
2408, 28554 AMR cells and 241 regrids. All ten gate rows — name, measured
string, band string and `pass` flag — compare equal, and the verdict is `PASS`,
10/10.

**All three committed plots regenerated byte-identically a second time**, at the
same three md5s tabulated above, so they do not appear in this diff either.

The four `wall_s` fields this re-run does commit are
**21.8 / 169.8 / 1049.0 / 291.6 s**, against the committed
13.1 / 111.1 / 916.8 / 288.3 s. The uniform rungs are 1.1–1.6x slower because
both Mac minis were running four concurrent `mac-run` jobs for other goals
throughout; these are machine-load numbers under contention, not physics, and no
two of these three sets are comparable as timings.

Hosts, recorded per case from `MAC_RUN_HOST` as before: the uniform ladder on
**ONE** Mac mini, `Elizabeths-Mac-Mini-2` (`aarch64`, release), deliberately the
same mini as the two runs it is compared against; the AMR case on
`elizabeth-hpc` (`x86_64`, release), which needs p4est with
`P4EST_PREFIX=$HOME/.local/p4est-validation` and the feature `mpi_backend`.

The fragment's fail-loud property was re-proved by mutation on this tree too:
perturbing G4d's *recorded* sharpness ratio in `results.json` below its own
*recorded* band renders the row 9/10 rather than 10/10, and the file was restored
byte-identically (md5 `c661ecf4f0cb6c55ad5c4ec010190557` before and after).

**An operational finding, not a physics one.** The 1/240 rung was interrupted at
step 3800 of 4160 on two successive attempts, the first under a backgrounded
`sweep.py` and the second under a `qsub` job — both times with `mac-run` exiting
130 from its own `on_signal` handler. `mac-run` re-arms `trap ... INT TERM HUP`,
which *overrides* the ignored-SIGHUP disposition a caller inherits from `nohup`,
so any HUP reaching the caller's process group takes down a run of this length
with it. Launching it as `setsid nohup mac-run ...`, in its own session, it
completed on the first attempt (1050 s wall). Short cases never saw this: the
1/60 and 1/120 rungs are 22 s and 170 s and finished inside the window. A
FOLLOWUP is filed; nothing in this benchmark was changed for it, and the
completed run is on the same pinned host as every other rung.

### Where this benchmark is registered

`examples/VALIDATION.md` is generated by `tools/registry.py` from one
`bench.toml` fragment per benchmark, so this example's row lives in
`bench.toml` in this directory and nowhere else. Every number in that row is read
out of the committed `results.json` at generate time, beside the band it was
gated against; eight of the ten gates have their band compliance **re-derived**
there rather than read from the gate's own `pass` flag. `validation/manifest.toml`
remains the source of truth for membership, the two references, where each band
comes from, and all nine weaknesses.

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
  *larger* than the uniform run's — which is what happens here (ratio 1.86).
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
* **The AMR and uniform runs still do not take quite the same time step, though
  the formula difference is gone.** When this benchmark was first run the two
  paths used two different estimates — `cfl_system` (structured) summed
  `(|u_i| + a)/Δx_i` over the three axes while `cfl_generic_system` (forest) used
  `3(|V| + a)/V^(1/3)` — and the forest run came out **2.24x** shorter in step
  (4538 steps against 2026). `main` has since unified them on one
  `inviscid_lambda` over `directional_cell_sizes` (`d81ac36`), and on the re-run
  the gap is down to **1.19x** (2408 steps against 2026). What remains is a mesh
  difference, not a formula one: the uniform mesh uses a deliberately *thick*
  unit-depth z slab, because `dz` only enters the CFL sum and a thin slab would
  shrink `dt` for no physical reason, while the forest's slab is exactly one base
  cell thick (1/60) and is halved again wherever a cell is refined. The sound
  speed contributes `(|u| + a)/dz` to the directional sum in both cases even
  though `w ≡ 0`, so a refined forest cell carries a `1/dz` term ~120x the
  uniform run's. That bounds the effect at 1.49x on a refined cell (a directional
  sum of 360 against 241); the measured 1.19x is smaller because `dt` is set by
  the global maximum over all cells and the largest `|u| + a` in the forest run
  does not always sit in a refined one. The residual 19 % is therefore
  *attributed* but not separately measured, and the AMR wall time is still not a
  like-for-like cost comparison.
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
