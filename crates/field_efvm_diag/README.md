# `field_efvm_diag` — where is the wave, and did it converge?

Benchmark **diagnostics** for the CFD tier, each with a measured error bar or a
stated noise floor. CFD-specific, so this crate lives in `dev_field_efvm`;
nothing in it is generic mesh-substrate machinery and none of it belongs in
FIELD.

```text
1-D:  detect_features(xs, f, &ScaleJumpRule)      -> Vec<Feature>
2-D:  locate_front(Row, &SearchWindow, &FrontRule) -> Option<FrontHit>
      scan_front(rows, &FrontRule)                 -> Front { y, x }
shape: fit_even_parabola / nose_protrusion
noise: measure_subcell_noise / measure_front_noise -> the locator's own error bar

ladder: restrict(fine, n_coarse)                   -> exact conservative block average
        l1_error / frac_error                      -> one number per level
        fitted_order(ns, errs) / log_log_slope      -> the observed exponent
        screen_rungs(diffs, &RungScreen)            -> Fit | Stall | TooFewRungs

wall:   WallFluxCache::new(mesh, u, mask, gas, visc, pr)
        cache.boundary_face(mesh, side, t0, t1)    -> WallFaceSample (heat, traction, shear)
        cache.boundary_profile(mesh, side)         -> BoundaryWallFlux (SoA + integrals)
        cache.normal_column(mesh, axis, t0, t1, ..) -> WallNormalColumn (faces + divergence)
        cache.ibm_face_flux(mesh, axis, lo, hi, ..) -> ViscousFaceFlux (Adiabatic / Isothermal)
```

## Why it exists

Four benchmarks had each written the same thing by hand, and because they wrote
it four times they answered the same three questions four different ways: what
counts as a front, where exactly is it, and when is there no front at all. The
four copies this crate replaces, and what each contributed:

| source | what was harvested | now |
|---|---|---|
| `examples/bench_blast_waves/main.rs` | `detect_features`, `median`, `struct Feature` — scale-`w` jump with absolute and relative thresholds, midpoint-crossing position | [`detect_features`], [`median`], [`Feature`], [`ScaleJumpRule`] |
| `examples/bench_billig_standoff/main.rs` | `locate_gradient_max` (row-wise density-gradient maximum, parabolic sub-cell refinement), `search_x_max` (body-shadow + shoulder exclusion), `scan_shock_front`, `stagnation_standoff`, `nearest_row`, the `rough_cells`/`asym_cells` reductions | [`FrontRule::GradientMax`], [`SearchWindow::billig_blunt_body`], [`mesh::scan_structured_front`], [`mesh::blunt_body_standoff`], [`Front::nearest_row`], [`Front::roughness_cells`], [`Front::asymmetry_cells`] |
| `examples/bench_carbuncle/cylinder_carbuncle.rs` | `front_of` (first half-jump crossing, with a solid-mask stop), `fit_parabola`, the off-nose-fit / on-nose-evaluate protrusion metric | [`FrontRule::HalfJumpCrossing`], [`fit_even_parabola`], [`nose_protrusion`] |
| `examples/sod_shock_tube/main.rs` | nothing — it had no locator, and now it has one | uses [`detect_features`] and [`locate_front`] |

## The convergence reduction, and why it is in this crate

The second block above is the other half of the crate, added 2026-12-05 by goal
`cfd-plugin-efvm-convergence-diag`. It has nothing to do with *where* a wave
is, and it is here for two reasons: it is the same kind of object — a measuring
instrument shipped with its own noise floor — and the benchmarks that call the
locators are the benchmarks that fit the ladders. If that turns out to be the
wrong call, splitting `convergence` into its own crate is a rename and a
`Cargo.toml` entry, because it depends on nothing (`&[f64]` in, `f64` out).

Five PROMOTE lines from four benchmarks named the same code under different
names. The copies this module replaces:

| source | what was harvested | now |
|---|---|---|
| `examples/bench_shu_osher/main.rs` (unlanded) + its `sweep.py` | `restrict`, `l1_error`, `fitted_order` | [`restrict`], [`l1_error`], [`fitted_order`] |
| `examples/bench_blast_waves/main.rs` + its `sweep.py` | `block_average` (the same six lines as `restrict`), `frac_error`, `fitted_order` (a **verbatim** duplicate of `bench_shu_osher`'s) | [`restrict`], [`frac_error`], [`fitted_order`] |
| `examples/bench_low_mach/main.rs` (unlanded) | `log_log_slope`, with its planted-exponent unit test | [`log_log_slope`] |
| `examples/bench_stokes_first/sweep.py` | `screen_rungs` and `BAND_TIME_NOISE_FLOOR` / `BAND_TIME_RATIO_MIN` / `BAND_TIME_MIN_RUNGS` | [`screen_rungs`], [`NOISE_FLOOR`], [`RATIO_MIN`], [`MIN_RUNGS`] |
| `examples/bench_cfl_consistency/sweep.py`, `examples/bench_riemann_suite/sweep.py` | two more `fitted_order` copies | [`fitted_order`] |

Nine copies of one reduction, and that is exactly how the last row came to
exist in only one of them. [`screen_rungs`] distinguishes **round-off
saturation** — discard the rung and every finer one, because the step count
only grows from there so a ladder cannot climb back off the floor — from a
**genuine convergence stall above the floor**, which is a real defect and must
FAIL the gate rather than be discarded. Its absence was the documented cause of
`bench_stokes_first`'s gate-2 FAIL, and every other refinement ladder in this
repository is exposed to the same defect today with no way to say so.

There is a deliberate **Python mirror**, `examples/_sweeplib/convergence.py`,
for the `sweep.py` drivers. The two are independent implementations of one
written-down rule, because that independence *is* the cross-check
`bench_shu_osher` ("independent Python recomputation agrees with the Rust
gate") and `bench_stokes_first` rely on. What holds them to the same rule is
that each ships the same three tests: a planted exponent, a saturated ladder
that must be discarded, and a stalled ladder above the floor that must FAIL.

**No benchmark is switched over yet**, and the evidence that a switch-over will
be a no-op in the numbers is
[`docs/migrations/verification-convergence-2026-12-05.md`](../../docs/migrations/verification-convergence-2026-12-05.md):
49 committed numbers from all four benchmarks, re-derived from their committed
records with the shared code, 0 moved. Re-run it with
`python3 -I docs/migrations/rederive-convergence.py`.

## The two 2-D rules, reconciled but not merged

`bench_billig_standoff` and `bench_carbuncle` disagreed about the detection rule,
and **both were right**, because they measure different things:

* A **distance** (standoff) needs sub-cell resolution, so Billig takes the
  maximum of `|∂ρ/∂x|` and refines it with the vertex of the parabola through
  the three gradient samples around the discrete argmax, clamped to `±½` cell.
  The cost is robustness: a gradient maximum exists on *any* field, so without
  the `g_min` floor this rule reports the largest wiggle on a smooth solution
  with complete confidence. (There is a test that pins exactly that, so the
  danger stays visible.)

* A **shape** (carbuncle protrusion) needs a rule a carbuncle cannot hide in, so
  Carbuncle takes the first cell, scanning from the inflow, whose pressure
  reaches the half-jump level between the freestream and the normal-shock state.
  It deliberately reports a **cell centre**; adding a parabolic refinement to it
  would add exactly the kind of sub-cell structure the protrusion metric is
  trying to detect.

So the rule is selectable, and the trade-off is written down in `front.rs`
instead of being rediscovered. **Use `GradientMax` for a distance,
`HalfJumpCrossing` for a shape.**

## The sub-cell quantisation is part of the API

A sub-cell locator is a measuring instrument, and the diagnostics built on it
are *differences* of its readings. A difference of noisy readings is noisier than
the readings: a second difference across three rows amplifies a per-row position
error by up to a factor of four. So:

```rust
let q = measure_subcell_noise(&rule, &profile, 128, 64);   // one row, 64 phases
let b = measure_front_noise(&rule, &profile, &geometry);   // the whole row grid
let band = tolerance_above_noise(b.roughness_cells, 10.0); // 10x the floor
```

`measure_subcell_noise` translates an analytic front across one cell in equal
sub-cell steps and reports the error against where it was put.
`measure_front_noise` lays an analytic *curved* front on the benchmark's own row
grid, through the benchmark's own search window, and reports what the transverse
diagnostics read on a front that is exactly smooth and exactly symmetric by
construction — i.e. their noise floor.

### Measured, 2026-12-05, x86_64 (elizabeth-hpc)

Regenerate with `cargo run --release -p field_efvm_diag --example noise_floor`; every
number below is that example's output, and the crate's tests pin it.

Single-row quantisation, `GradientMax`, 64 sub-cell phases, `n = 128`, in cells:

| front shape | worst | rms | peak-to-peak | mean bias |
|---|---|---|---|---|
| exact step | 0.50000 | 0.28875 | 0.98438 | -0.00781 |
| tanh, 1 cell | 0.03543 | 0.02539 | 0.07085 | +0.00000 |
| tanh, 2 cells | **0.02161** | 0.01549 | 0.04322 | -0.00000 |
| tanh, 3 cells | 0.01183 | 0.00848 | 0.02365 | +0.00000 |
| tanh, 4 cells | 0.00720 | 0.00517 | 0.01440 | -0.00000 |
| tanh, 8 cells | 0.00195 | 0.00140 | 0.00390 | +0.00000 |
| ramp, 2 cells | 0.08576 | 0.06238 | 0.17153 | +0.00000 |
| ramp, 4 cells | 0.50000 | 0.28875 | 0.98438 | -0.00781 |
| ramp, 8 cells | 2.50000 | 2.02845 | 0.98438 | -2.00781 |

Three things to take from that table. The refinement is worth having on a
*resolved* front — 0.022 cells on a two-cell tanh, 0.002 on an eight-cell one.
The bias is zero: the error is a quantisation, not an offset, so it does not
cancel between rows. And the rule **fails on a wide ramp**: a ramp has a
constant interior gradient, so the discrete argmax is decided by round-off and
the clamped parabola vertex lands half a cell past it rather than at the
plateau's centre. The worst-case error is `(w - 3)/2` cells, pinned at
`w = 4 … 16`. A front more than about four cells wide needs a different rule, or
the position it reports is not a position.

`HalfJumpCrossing` is cell-quantised by construction, identically for every
shape: worst case 0.98438 cells, rms 0.57058, peak-to-peak 0.98438, **mean bias
+0.49219 cells downstream**. That bias is common-mode across rows, which is why
a cell-quantised locator can still support a one-cell protrusion band — the bias
cancels in the difference, the quantisation does not.

Transverse floor at `bench_billig_standoff`'s `m6_r20_hllc_fo` geometry
(20 cells per body radius, `delta/R = 0.553`, `R_c/R = 1.129`, `x in [-4R, 0]`,
`y in [-3R, 3R]`, 120 rows), `GradientMax`, all in cells:

| probe front | position | roughness read | real `dx/R_c` | locator excess | asymmetry | 10x band |
|---|---|---|---|---|---|---|
| exact step | 0.4814 | 1.0000 | 0.0443 | 0.9557 | 0.0 | 10.00 |
| tanh, 1 cell | 0.0354 | 0.1450 | 0.0443 | 0.1007 | 1.6e-14 | 1.45 |
| tanh, 2 cells | 0.0216 | 0.1056 | 0.0443 | 0.0613 | 1.6e-14 | 1.06 |
| tanh, 3 cells | 0.0118 | 0.0778 | 0.0443 | 0.0335 | 1.8e-14 | 0.78 |
| tanh, 4 cells | 0.0072 | 0.0647 | 0.0443 | 0.0204 | 1.6e-14 | 0.65 |
| **ramp, 2 cells** | 0.0858 | **0.2936** | 0.0443 | 0.2493 | 1.6e-14 | 2.94 |
| ramp, 4 cells | 0.4814 | 1.0000 | 0.0443 | 0.9557 | 0.0 | 10.00 |

Under refinement, `tanh, 2 cells`, cells per radius 10 / 20 / 40 / 80:

| quantity | 10 | 20 | 40 | 80 |
|---|---|---|---|---|
| roughness read | 0.1608 | 0.1056 | 0.0907 | 0.0936 |
| real `dx/R_c` | 0.0886 | 0.0443 | 0.0221 | 0.0111 |
| locator excess | 0.0722 | 0.0613 | 0.0686 | 0.0825 |

## The finding

`bench_billig_standoff` gates front roughness at `carbuncle_rough_tol = 0.5`
cells and measured `rough_cells = 0.4646768` on `m6_r20_hllc_fo`
(`data/case_m6_r20_hllc_fo.csv`) — a 7 % margin on a diagnostic whose stated
purpose is to sit an order of magnitude above locator noise.

`m6_r20_hllc_fo` is `hllc+fo`: **first order, no reconstruction**. The honest
analytic stand-in for a first-order captured shock is a ramp two or three cells
wide, and at that geometry the roughness diagnostic reads **0.294 cells on a
front that is exactly smooth**. So:

* the measured 0.465 is **1.6×** the locator's own floor, not an order of
  magnitude above it;
* the 0.5-cell band is **1.7×** the floor, so the 7 % margin against the band is
  margin against a number that is itself mostly instrument;
* a band genuinely 10× above the floor would be **≈ 2.9 cells**, which is
  useless as a carbuncle detector at this resolution.

Two further results that bear on what to do about it:

* **Refinement does not help.** The geometric part of the roughness falls like
  `dx / R_c`, exactly halving per refinement (verified in the tests), but the
  locator's excess is a fixed fraction of a cell at every resolution — 0.072,
  0.061, 0.069, 0.083 cells at 10, 20, 40, 80 cells per radius, i.e. flat to
  within its own scatter and if anything rising. A roughness band written in
  cells has a floor that a finer grid does not buy you out of. "Just run it
  finer" is not an answer.

* **The asymmetry band, by contrast, is sound.** On a mirror-symmetric row grid
  the mirror rows sit at the same sub-cell phase, so the position error cancels
  completely: `measure_front_noise` reports **exactly zero** asymmetry (1.6e−14)
  on a symmetric probe, for every probe shape that the locator handles at all.
  Billig's `asym_cells = 0.0427790` against a `0.5` band is a real
  order-of-magnitude margin. (The cancellation does break down once the locator
  itself is degenerate: an eight-cell ramp at 10 cells per radius reads 3.5
  cells of asymmetry on a symmetric front. That is another reason not to run
  `GradientMax` on a front it cannot resolve.)

The recommendation, for whoever owns `bench_billig_standoff`: **report**
`rough_cells` rather than gate it at 0.5, or gate it only for second-order cases
where the floor is 0.11 cells, and keep `asym_cells` as the gated
carbuncle criterion since it has the margin the roughness one does not. Do not
widen the roughness band to 2.9 cells and call it a gate.

**Where this is weak.** The floor depends on the probe front's width and shape,
and the bracket above (0.106 for a two-cell tanh, 0.294 for a two-cell ramp) is
wide. Narrowing it needs the *actual* captured width of the shock in that case,
and `bench_billig_standoff` does not currently write a stagnation-row density
profile, only front positions. That is a one-line addition to that benchmark and
is proposed as a follow-up rather than guessed at here.

## Future consumers

These benchmarks exist or are being built and today have **no way to say where a
wave is**. Each is named here so the next author finds this crate instead of
writing a fifth copy:

* **`bench_oblique_shock`** — needs the wave angle `β` from the shock's locus,
  i.e. a straight-line fit through `scan_front` positions rather than a parabola.
  `HalfJumpCrossing` is the right rule (it is a shape question), and the one
  missing piece is a `fit_line` next to [`fit_even_parabola`].
* **`bench_prandtl_meyer`** — needs the *expansion fan's* leading and trailing
  characteristics, which are not discontinuities at all. [`detect_features`] will
  correctly find nothing; locating a fan edge needs a gradient-threshold crossing
  rather than a jump, and is the one genuinely missing rule.
* **`bench_double_mach_reflection`** — needs the triple point, i.e. the
  intersection of the incident shock, the reflected shock and the Mach stem. Two
  `scan_front` calls with different windows and a line-line intersection; the
  windowing machinery here is what makes that tractable.
* **`bench_underexpanded_jet_machdisk`** — needs the Mach-disk standoff and
  diameter. That is [`mesh::blunt_body_standoff`]'s problem with the body
  removed: `GradientMax` along the jet axis for the standoff, `scan_front` across
  it for the disk's transverse extent, and the `g_min` floor doing real work
  because much of the plume is smooth.

## Honest weaknesses

* **The probe shapes are a model.** `measure_front_noise` tells you the floor for
  the front shape you hand it. A real captured shock is neither a tanh nor a
  ramp, and nothing here measures the width of a real one. Bracket it, say you
  bracketed it, and go and measure the width if the bracket is too wide to
  decide with — which, for the Billig roughness band, it is.
* **`GradientMax` is only as good as `g_min`.** With `g_min = 0` it will report a
  front on any field whatsoever, including a smooth one. That is tested, not
  merely documented, but it is the caller's job to pass a floor from the physics.
* **The 1-D rule is matched to a Python twin.** `detect_features` is the twin of
  `examples/bench_blast_waves/reference/digitize_fig2h.py::detect`, which is what
  makes the measured and published positions comparable at all. They are a pair:
  change one and change the other in the same commit, or the comparison
  silently stops meaning anything.
* **Uniform meshes only.** `Row` takes a scalar `dx`. Nothing here works on a
  graded or AMR mesh, and it will give a confidently wrong answer rather than an
  error if you pass it one. The future consumers above are all uniform-mesh
  cases; `bench_double_mach_reflection`'s AMR variant is not.
* **`RATIO_MIN = 4.0` is `bench_stokes_first`'s number, not a constant of
  nature.** It is `2²` — a factor-2 refinement at local order 2 — chosen because
  2 is strictly outside that benchmark's `[2.70, 3.30]` band, so a rung can
  survive the screen and still fail the gate. A ladder with a different
  refinement factor, or a band reaching below order 2, **must re-derive its
  own**; inheriting 4.0 into a `[1.70, 2.30]` band would discard rungs that are
  passing. There is a test for that failure mode, but nothing can stop a caller
  taking the default without thinking, so treat an inherited default with no
  comment as a defect in review.
* **The convergence reduction is proved against committed records, not against
  a re-run.** It reproduces the digits in the repository given the inputs in the
  repository. Whether the solver still *produces* those inputs is a different
  question, and the one `examples/_sweeplib/provenance.py` exists for.
  `bench_blast_waves` is the weakest case: it gitignores `out/`, so its `ε`
  values could not be re-derived at all — only the orders fitted through them.
* **No MPI.** These are rank-local diagnostics on a rank-local row. A front that
  crosses a rank boundary is seen by neither rank in full. Every benchmark that
  uses them today runs the diagnostic single-rank on a gathered state.

[`detect_features`]: crate::detect_features
[`median`]: crate::median
[`Feature`]: crate::Feature
[`ScaleJumpRule`]: crate::ScaleJumpRule
[`locate_front`]: crate::locate_front
[`FrontRule::GradientMax`]: crate::FrontRule::GradientMax
[`FrontRule::HalfJumpCrossing`]: crate::FrontRule::HalfJumpCrossing
[`SearchWindow::billig_blunt_body`]: crate::SearchWindow::billig_blunt_body
[`Front::nearest_row`]: crate::Front::nearest_row
[`Front::roughness_cells`]: crate::Front::roughness_cells
[`Front::asymmetry_cells`]: crate::Front::asymmetry_cells
[`fit_even_parabola`]: crate::fit_even_parabola
[`nose_protrusion`]: crate::nose_protrusion
[`mesh::scan_structured_front`]: crate::mesh::scan_structured_front
[`mesh::blunt_body_standoff`]: crate::mesh::blunt_body_standoff
[`restrict`]: crate::convergence::restrict
[`l1_error`]: crate::convergence::l1_error
[`frac_error`]: crate::convergence::frac_error
[`fitted_order`]: crate::convergence::fitted_order
[`log_log_slope`]: crate::convergence::log_log_slope
[`screen_rungs`]: crate::convergence::screen_rungs
[`NOISE_FLOOR`]: crate::convergence::NOISE_FLOOR
[`RATIO_MIN`]: crate::convergence::RATIO_MIN
[`MIN_RUNGS`]: crate::convergence::MIN_RUNGS
