# `cfd_diag` — where is the wave?

Shock, contact and front **locators** for the CFD tier, with a measured error
bar. CFD-specific, so this crate lives in `dev_field_efvm`; nothing in it is
generic mesh-substrate machinery and none of it belongs in FIELD.

```text
1-D:  detect_features(xs, f, &ScaleJumpRule)      -> Vec<Feature>
2-D:  locate_front(Row, &SearchWindow, &FrontRule) -> Option<FrontHit>
      scan_front(rows, &FrontRule)                 -> Front { y, x }
shape: fit_even_parabola / nose_protrusion
waves: fit_waves(xs, f, &[k...], lo, hi, Trend)    -> WaveFit { modes, rms, .. }
noise: measure_subcell_noise / measure_front_noise -> the locator's own error bar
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
| `examples/bench_shu_osher/main.rs` | `fit_waves` / `struct WaveFit` — fixed-wavenumber multi-mode least squares, per-family amplitude and phase | [`fit_waves`], [`WaveFit`], [`Trend`], [`WaveFitError`] |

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

Regenerate with `cargo run --release -p cfd_diag --example noise_floor`; every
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

## The wave fit: amplitudes at wavenumbers you already know

[`fit_waves`] is the crate's one non-locator diagnostic, and a sibling of
[`fit_even_parabola`] rather than of the front locators: both answer *"what
shape is this, given that I already know the functional form?"*, which is the
only kind of fit a validation gate should be doing.

Harvested from `examples/bench_shu_osher/main.rs`, where it measures how much
of the Shu-Osher entropy wave a scheme kept. Two design decisions carry the
whole thing:

**The wavenumbers are inputs, never parameters.** In every case this is for,
`k` is known exactly before the solver runs — in Shu-Osher the exact jump
relations give the post-shock entropy wavenumber `k_e = k1 u1 / u2` and the
acoustic wavenumber `k_a = k1 u1 / (u2 - a2)`; in an odd-even duct the mode is
fixed by the cell count. What the benchmark wants is the amplitude *at that
wavenumber*. Fit `k` as well and the fit slides onto whatever ripple the scheme
produced — numerical dispersion, a start-up transient, a post-shock oscillation
— and reports a healthy amplitude for a wave that is not the physical one, so
the gate passes a solution that lost the entropy wave entirely. Holding `k`
fixed also makes the problem linear, so there is a closed form, no initial
guess, and no convergence failure to mis-handle.

**All families at once, or none of them.** The entropy and acoustic waves
coexist across the whole post-shock window, so a one-mode fit leaves a residual
as large as the entropy amplitude itself: it measures the sum of two things and
calls it one. Projecting onto a basis spanning both separates them, because the
normal equations account for their non-zero overlap on a finite window. The
`one_mode_fit_is_contaminated_by_the_other_family` unit test is that statement,
made falsifiable.

The model is `f ~ c0 [+ c1 (x - x_mid)] + sum_m A_m cos(k_m x) + B_m sin(k_m x)`,
reported as `amp_m = hypot(A_m, B_m)` and `phase_m = atan2(B_m, A_m)` so that
mode `m` equals `amp_m cos(k_m x - phase_m)`. The [`Trend`] term is not
book-keeping: a post-shock mean drifts, and with nowhere else to go the drift
lands in the lowest wavenumber in the list and inflates its amplitude.

Three things it refuses to guess at, each returned as a [`WaveFitError`] rather
than as a number:

* fewer than `4 x n_basis` samples in the window — too few to call a
  least-squares result a measurement;
* a non-finite or non-positive wavenumber, including zero (which would alias
  onto the trend's constant term);
* a basis the window cannot resolve: two wavenumbers too close to separate, a
  wavelength longer than the window, or one shorter than two samples. Splitting
  an amplitude arbitrarily between indistinguishable modes is exactly the silent
  error this crate exists to stop.

The one near-degeneracy that is *not* an error is the exactly-Nyquist mode
`k = pi/dx` on cell centres: there `cos(k x_i) = 0` identically, so the
checkerboard amplitude lives entirely in the sine and the cosine coefficient is
constrained to nothing. That column is pinned to zero and listed in
[`WaveFit::pinned`], so the fit is still unique and the caller can see that half
a mode was unidentifiable. This is the case `bench_carbuncle`'s odd-even duct
needs.

**Read the `rms`.** An `amp` is only a measurement if the fit's residual is
small compared with it. A large `rms` next to a confident-looking `amp` means
the wavenumbers passed in were not the ones in the field.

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
* **`bench_carbuncle`'s odd-even duct (`quirk_duct.rs`)** — needs the amplitude
  of the transverse checkerboard mode, which today it infers from a max-minus-min
  over a row. That is a single-sample statistic and it cannot tell a growing
  odd-even mode from one noisy cell. [`fit_waves`] at `k = pi/dy` over the duct
  gives the amplitude of the mode itself, with an `rms` that says whether the
  field really is a checkerboard; see [`WaveFit::pinned`] for why the Nyquist
  case is well posed.
* **`bench_shu_osher`** — the source of [`fit_waves`]; it still carries its own
  copy because a concurrent goal owns that directory. Switching it is a
  follow-up, and the switch is the proof the promoted version is equivalent.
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
* **The wave fit assumes the wavenumbers are right.** It cannot tell you that
  they are. `rms` is the only signal, and on a short window a wrong `k` can
  still fit tolerably. Nothing here checks the fitted amplitude against a
  spectrum of the same window, which is the independent cross-check it wants.
* **The wave fit is unweighted least squares on whatever samples the window
  caught.** An unequally spaced `x` weights the dense part of the window more
  heavily. That is a property of least squares, not a defect, but it means a
  graded mesh changes the answer and nothing warns you.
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
[`fit_waves`]: crate::fit_waves
[`Trend`]: crate::Trend
[`WaveFit`]: crate::WaveFit
[`WaveFit::pinned`]: crate::WaveFit::pinned
[`WaveFitError`]: crate::WaveFitError
