# bench_mms_viscous_operator — the viscous operator against the continuum, not against itself

**Evidence tier:** closed-form analytic reference (code verification by
manufactured solution). The reference is the Newtonian stress tensor and the
viscous energy flux, differentiated in closed form in
[`field.rs`](field.rs), which never calls `cfd_solver`. Not an experiment, and
not a comparison of the code against another run of itself.

**What it gates:** the order of accuracy of `cfd_solver::viscous_face_flux` +
`cfd_solver::viscous_cell_states` — the shipped viscous operator — against
`∇·τ`, `∇·(τ·u)` and `∇·(κ∇T)`, on a 5-level ladder, in four cases, two of them
on a stretched mesh and one of those with `μ(T)` from Sutherland's law.

**Pass band, declared before the first run** (see [`bands.toml`](bands.toml) and
`git log --diff-filter=A -- examples/bench_mms_viscous_operator/bands.toml`):
fitted order over the ladder ∈ [1.70, 2.30], order from the two finest levels
∈ [1.75, 2.25], error strictly monotone, every non-vacuity check passing.
Formal order 2. Nothing below was widened or re-fitted.

---

## 1. The hole this closes

`bench_mms_order` proves formal order of accuracy against a manufactured
solution, and its viscous half is **self-consistent by construction**. The
analytic source term it subtracts is differentiated from a model of the viscous
operator that lives in the benchmark's own `mms.rs`; its internal consistency
test (`navier_stokes_source_matches_divergence_minus_viscous`)
finite-differences *that same model*. Nothing in it ever looks at `cfd_solver`.

So the viscous MMS passed while `cfd_solver`'s viscous operator carried only
`u·(∇·τ) + κ∇²T` — no `τ:∇u` at all, i.e. no viscous heating, and a viscous
operator that did not conserve energy. The benchmark's assumed operator and the
shipped operator were wrong in the same direction, and the residual cancelled.
Its own worker wrote that hole up; this benchmark is the test that fills it.

Every heat-transfer number and every TPS-coupling result this repo will ever
produce rests on that operator. It needs a gate that compares it against the
**continuum**, and an error in the reference must be a *different kind of
error* from an error in the code.

### How the independence is actually arranged

Three layers, each checkable:

| layer | what it is | how it is checked |
|---|---|---|
| the analytic reference | `field.rs`: plane-wave series with closed-form 1st and 2nd derivatives (mixed included), product-rule expansion of `∂_j τ_ij`, `∇·(τ·u)` and `∇·(κ∇T)` | run unconditionally at the start of every case (and again as a `cargo test`): every closed form against a 4th-order Richardson finite difference of the level below it, at 32 points per case, worst relative mismatch printed and gated at 1e-7. `bands.toml` called this `--self-check`; it needs no flag, because it costs milliseconds and a check you can switch off is a check that gets switched off. |
| the operator under test | `cfd_solver::viscous_cell_states` + `viscous_face_flux`, called directly | the reconstructed flux divergence is **bitwise** the `rhs` that `cfd_solver::assemble_viscous` writes, checked at every cell of every level |
| the harness | mesh geometry, norms, order fits | [`sweep.py`](sweep.py) re-implements *both* sides again in NumPy, from the documented definitions, and refuses to plot if its L2 errors disagree with the Rust ones by more than 1e-9 relative |

## 2. What is measured

Every cell of a `UniformMesh` — interior **and ghost**, corner ghosts included —
is set from the analytic solution. There is no time integration, no source term,
no boundary condition and no Riemann solver anywhere in this benchmark. Then,
for every owned cell:

```text
  D_i = Σ_axis [ τ_{i,axis}|₊ − τ_{i,axis}|₋ ] / Δx_axis        →  (∇·τ)_i
  W   = Σ_axis [ (τ·ū)_axis|₊ − (τ·ū)_axis|₋ ] / Δx_axis        →  ∇·(τ·u)
  C   = Σ_axis [ −q_axis|₊    + q_axis|₋     ] / Δx_axis        →  ∇·(κ∇T)
  E   = Σ_axis [ G_axis|₊     − G_axis|₋     ] / Δx_axis        →  W + C
```

with `G = Σ_i τ_{i,axis} ū_i − q_axis` the operator's own `energy` face flux.
`(τ·ū)` is recovered from the operator's output **exactly**, as
`flux.energy + flux.heat`; `−q` as `−flux.heat`. Neither is re-derived here.

The continuum right-hand sides are

```text
  ∂_j τ_ij = (∂_j μ)(∂_j u_i + ∂_i u_j) + μ(∂_j∂_j u_i + ∂_i∂_j u_j)
             − (2/3) δ_ij [ (∂_j μ)(∇·u) + μ ∂_j(∇·u) ]
  ∇·(τ·u)  = Σ_ij [ u_i ∂_j τ_ij + τ_ij ∂_j u_i ]  ( = u·(∇·τ) + τ:∇u )
  ∇·(κ∇T)  = Σ_j [ (dκ/dT) (∂_j T)² + κ ∂²T/∂x_j² ]
```

differentiated from the analytic field with `μ = μ(T)` and `κ = κ(T)` taken
through the code's own `Viscosity::mu` and the same `Pr = 0.72` — and
`Transport::assert_matches_cfd_eos` asserts, **bitwise**, that the `κ(μ)` this
file differentiates is the one `cfd_eos::thermal_conductivity` returns, so a
future change to `Pr` fails the benchmark instead of silently invalidating it.

### Why `work` is gated separately from `energy`

At `μ = 0.25` and `T ≈ 300 K` the conduction term is about four orders of
magnitude larger than the stress-work term. A gate on the total energy flux
alone is therefore a gate on conduction with the shear work buried in the noise
— which is precisely how the historical defect survived. `work` is gated on its
own, which is what makes the C3 negative control below bite.

### The norm, and the one layer that is excluded

Volume-weighted discrete L2 (an RMS, so it does not change with cell count),
over the **inner region**: owned cells whose six axis neighbours are themselves
owned cells. The outermost owned layer is excluded, by declaration, before the
first run, for a stated reason: `viscous_cell_states` gives a centred gradient
to owned fluid cells only, so a face touching a ghost takes its *tangential*
gradient one-sided, which costs an order. The operator's own documentation says
so — it describes the effect as `O(h)` on the tangential stress, and says what
closing it needs (a 26-neighbour halo in FIELD, or a halo-exchanged gradient
field). What that does to the *RHS* of that cell is worse than `O(h)`, and §6
measures it. That is a real property of the operator at a
domain or subdomain edge, so it is not hidden: the **full-interior** norm is
computed and reported at every level as a DIAGNOSTIC with no band, and it is
visible in the plot as the faint series. Gating the interior scheme on the
interior and reporting the edge separately is the honest split; silently gating
the full interior at order 2 would have been the dishonest one.

## 3. The four cases

| case | field | mesh | μ | what it is for |
|---|---|---|---|---|
| `trig3d-uniform` | 3-D non-solenoidal plane-wave sum | uniform | 0.25 | all three components and all three directions live; `∇·u ≠ 0` so the Stokes trace term is live; cross terms so all three mixed second derivatives are live. Catches an axis swap, which a 2-D field cannot. |
| `taylor-green-uniform` | Taylor–Green vortex + cosine `T` | uniform | 0.25 | the case the goal names: live mixed derivatives, and the off-diagonal stress is the whole of `τ`. `∇·u ≡ 0` and `∂/∂z ≡ 0`, so it **cannot** see the Stokes trace term or the z axis — declared, not discovered. |
| `trig3d-stretched` | as above | y: symmetric `tanh` map; z: one-sided exponential map; x uniform | 0.25 | uniform spacing hides sign and metric errors — every `1/h` is the same number, so a term divided by the wrong axis's spacing, or a face distance confused with a cell thickness, is invisible. Here they differ by ~5× within one mesh, and the two maps have *different shapes*, so a y/z confusion also shows. |
| `trig3d-stretched-sutherland` | as above | as above | Sutherland `μ(T)` | every heat-transfer and TPS run uses Sutherland. With constant `μ` the face average `(μ_lo+μ_hi)/2` is exactly `μ` and every `∂_jμ` term of `∇·τ` is identically zero — half the operator is untested. |

The stretching maps are **held fixed** as `N` grows (`y(ξ)`, `z(ξ)` are functions
of the normalised index only), so the ladder refines one geometry rather than
drifting towards a different mesh family; a fixed per-cell growth ratio would
have made the spacing ratio grow with `N` and the order collapse for a reason
that has nothing to do with the operator.

`UniformMesh` stretches y and z only — x is a single `dx` — so there is no
stretched-x case and the x-axis metric is **not** independently exercised.

### Two variants of the operator's input

* **`stencil`** — `ViscousCellState` from `cfd_solver::viscous_cell_states`: the
  production path, centred-difference cell gradients and all.
* **`analytic-grad`** — `ViscousCellState` assembled from the analytic solution
  with the *exact* cell-centred `∂u_i/∂x_j` in `grad`. This isolates the
  stress-tensor assembly inside `viscous_face_flux` — the symmetric strain rate,
  the Stokes trace removal, the face averaging of `μ`/`κ`, the composition of
  the energy flux — from the gradient stencil that feeds it. A sign error inside
  `viscous_face_flux` has nothing to hide behind here.

Both are gated at the same band.

## 4. Result: PASS

**32 of 32 order gates PASS, plus 26 non-vacuity checks, nothing WITHHELD, no
band touched.** (26 is the count the two host runs executed between them; the
Taylor-Green plane-wave identity is checked once per run, so it appears in
both.) Run 2026-12-05 on the Mac minis, release, `aarch64-apple-darwin`:
`trig3d-uniform` + `taylor-green-uniform` on **macos-arm64-a** (177 s including a cold
dependency build), `trig3d-stretched` + `trig3d-stretched-sutherland` on
**macos-arm64-b** (8 s, warm). Both hosts ran concurrently. Raw output:
[`results/ladder.mac.csv`](results/ladder.mac.csv),
[`results/summary.mac.csv`](results/summary.mac.csv),
[`results/verdicts.mac.txt`](results/verdicts.mac.txt).

### Re-verified after rebasing onto `main` @ 3e393b6

Both halves were re-run on the rebased tree and reproduce **byte-identically**:
`trig3d-stretched` + `trig3d-stretched-sutherland` on macos-arm64-b (11 s), and
`trig3d-uniform` + `taylor-green-uniform` on macos-arm64-a with a **forced rebuild**
(56 s), committed as [`results/ladder.mac1-recheck.csv`](results/ladder.mac1-recheck.csv):
all 160 rows equal to `ladder.mac1.csv` character for character. (`main` moved
by one crate, `cfd_steady`, which is not in this binary's dependency graph.)

The forced rebuild is not decoration. `mac-run` syncs with `rsync -a`, which
**preserves the local mtime**; if the remote copy's `crates/` was edited in place
by an earlier job — which is exactly what the negative controls do — cargo's
mtime fingerprint then sees a source file *older* than the binary and skips the
rebuild, so the next run silently executes the previous job's binary. That
happened here on the first re-run attempt: it reproduced the `C4` control's
numbers from a tree whose `lib.rs` md5 matched the pristine file. It was caught
because the numbers were recognisable, the run was discarded, and the recheck
above forces the rebuild with `touch crates/cfd_solver/src/lib.rs` first. Anyone
re-running the controls should do the same. The committed `mac1` and `mac2`
numbers predate any corruption on either host, and `mac1` is now independently
confirmed by the forced-rebuild recheck.

Fitted order over the ladder / order from the two finest levels, `stencil`
variant, inner region (band [1.70, 2.30] / [1.75, 2.25]):

| case | mom | work | cond | energy |
|---|---|---|---|---|
| `trig3d-uniform` | 1.977 / 1.997 | 1.879 / 1.978 | 2.017 / 2.003 | 2.017 / 2.003 |
| `taylor-green-uniform` | 2.009 / 2.000 | 1.890 / 1.964 | 1.905 / 1.976 | 1.905 / 1.976 |
| `trig3d-stretched` | 1.930 / 1.993 | 1.879 / 1.976 | 1.956 / 1.992 | 1.956 / 1.992 |
| `trig3d-stretched-sutherland` | 1.930 / 1.992 | 1.880 / 1.975 | 1.965 / 1.995 | 1.965 / 1.995 |

The `analytic-grad` variant gives 1.872–2.017 fitted / 1.959–2.003 finest-pair
across the same 16 checks — all PASS. Every one of the 32 L2 ladders is strictly
monotone, and every one used all 5 points (none was round-off limited).

### Re-verified again on `main` @ 6c11274 — 129 commits later, not one digit moved

The branch was then rebased a second time, over **129 commits** of `main` (AUSM+-up,
`cfd_diag::convergence`, the per-bench validation registry, four landed
benchmarks), and re-run on both Macs: `trig3d-uniform` + `taylor-green-uniform`
on macos-arm64-a with a forced rebuild (10 s), `trig3d-stretched` +
`trig3d-stretched-sutherland` on macos-arm64-b (12 s), concurrently.

`ladder.mac1.csv`, `ladder.mac2.csv`, `ladder.mac.csv`, the three `summary.*.csv`
and the three `verdicts.*.txt` came back **byte-identical** to the committed
ones — neither of the two commits that carry this re-verification modifies any
of those nine files, and that absence from the diff is the proof. `main` touched `cfd_solver/src/lib.rs` only to add the AUSM+-up
constructors, so the viscous operator is the same code; the re-run is what makes
that checkable rather than asserted. `sweep.py --tag mac`'s independent NumPy
recomputation also reproduces to the digit (worst disagreement **4.515e-10**
against the 1e-9 tolerance, and both committed plots regenerate byte-identically).

Two things *were* fixed on this tree, and neither moves a number:

* **Eight clippy errors.** The repo gained a
  `cargo +1.96.1 clippy --workspace --all-targets -- -D warnings` gate while
  this branch was parked, and seven `needless_range_loop`s in this benchmark's
  own `field.rs`/`main.rs` were failing it (the eighth was in the new code
  below). They are mechanical `iter_mut().enumerate()` rewrites that preserve
  the loop order exactly, which is why the numbers above are unchanged.
  `bench_oblique_shock` still fails the same gate with two `unnecessary_cast`
  errors; that is `main`'s, is untouched here, and is reported as a follow-up.
* **A machine-readable copy of the verdict.** The binary now also writes
  `results/gate.<tag>.json`: the declared bands (with the interval restated as
  centre ± tolerance, computed in the binary rather than written down), the
  per-gate record for all 32 order gates, the non-vacuity measurements
  aggregated to their **worst** value over the cases the invocation ran, the
  tally, and `pass`. `merge_tags.py` merges the two hosts' copies with the bands
  **asserted equal** — a differing band would mean the two halves were not the
  same gate — taking the worse of the two for every aggregate and the AND for
  `pass`, so the merge cannot improve the result.

  That file exists because `main`'s per-bench validation registry
  (`tools/registry.py`) will not let a row type a number in: every number must
  be read, at generate time, out of a committed result file of the benchmark's
  own, beside the band it was gated against. This benchmark wrote CSVs and prose
  and kept no band next to any number, so there was nothing a fragment could
  honestly read. [`bench.toml`](bench.toml) is now that fragment, and it is
  fully derived — no `quote`, not one literal — with its PASS/FAIL word taken
  from the gate's own `pass` field, so the index goes red by itself if this
  operator ever drifts out of band.

  `extremes` in that file carries the worst fitted and finest-pair order **in
  both directions** over every gate (fitted **[1.872, 2.017]**, finest-pair
  **[1.959, 2.003]**, all 32 monotone), so the index quotes one pair of numbers
  that means all 32 rather than a chosen case.

**One caveat, stated plainly:** `python3 tools/registry.py index` cannot be run
on this tree, so `examples/VALIDATION.md` does **not** yet carry this row. Three
registry fragments that are not this benchmark's are broken on `main` —
`examples/bench_prandtl_meyer/` has no `bench.toml` at all (while
`VALIDATION.md` carries a `bench_prandtl_meyer` row, so that file is already
stale), and `bench_sedov_blast/bench.toml` points at a `BANDS.G5_energy_drift`
its own `sweep.py` no longer defines and quotes a `1.3e-16` its own README no
longer contains. The generator is all-or-nothing by design, so it exits 2 and
writes nothing. The fragment here was proved to resolve by driving
`registry.py`'s own readers over it alone; the rendered row is in §4.1 below. It
will appear in the index the moment those three are fixed, with no further edit
here. Reported as a follow-up rather than patched, because patching another
benchmark's row would mean inventing its numbers.

### 4.1 The row this benchmark contributes, as the generator renders it

> **PASS** — 32 of 32 order gates and 26 of 26 non-vacuity checks, nothing
> WITHHELD. Over **every** gate the fitted order lies in [1.872, 2.017] and the
> order from the two finest levels in [1.959, 2.003] (bands 0.3 and 0.25 about
> formal order 2); worst relative error at N = 128 is 1.05e-3 of the reference
> field's own L2. The shear work `div(tau.u)` is gated SEPARATELY from the total
> viscous energy flux, because at `mu = 0.25`, `T ~ 300 K` conduction is four
> orders larger: 1.890 on the Taylor-Green case (live mixed derivatives, `tau`
> entirely off-diagonal) and 1.880 on the stretched mesh with Sutherland
> `mu(T)`. The object measured is the shipped operator, not a copy: the
> reconstructed flux divergence is **bitwise** the `rhs`
> `cfd_solver::assemble_viscous` writes, at all 9586688 owned cells of the
> ladder (bitwise identical). Non-vacuity: stretched meshes really stretch
> (worst min(y,z) spacing ratio 3.739, need >= 2), the closed-form algebra
> matches a 4th-order finite difference of itself to 2.1e-11 (tol 1e-07), the
> Taylor-Green plane-wave series equals its product form to 4.4e-16 (tol
> 1e-12), and no ladder point is round-off limited — the smallest error/floor
> ratio anywhere is 1.80e6 against the declared 100x margin. Negative control
> C3 reproduces the historical defect (drop `tau.u` from the energy flux):
> `work` collapses to -0.1783 at relative error 1.0000 while the **total**
> energy flux still PASSES at 2.0303 — which is why the two are gated apart.

Every number in that paragraph was read out of `results/gate.mac.json` or
`results/verdicts.C3-no-shear-work.txt` at render time. `9586688` is the
bitwise-identity cell count summed over the four cases (2 396 672 each);
`1.80e6` is the smallest error/floor ratio anywhere on the ladder, which is a
stricter statement than §4's "1.1e7 to 2.1e8 at N = 128" because it includes the
coarse levels.

### The ladders themselves (`stencil`, inner region, L2 at N = 8/16/32/64/128, then the pairwise orders)

| case | quantity | L2 | pairwise order |
|---|---|---|---|
| `trig3d-uniform` | mom | 5.4353e-1 \| 1.4261e-1 \| 3.6174e-2 \| 9.0901e-3 \| 2.2772e-3 | 1.930 \| 1.979 \| 1.993 \| 1.997 |
| `trig3d-uniform` | work | 1.0572e0 \| 3.2704e-1 \| 8.9637e-2 \| 2.3235e-2 \| 5.8987e-3 | 1.693 \| 1.867 \| 1.948 \| 1.978 |
| `trig3d-uniform` | cond | 2.0797e4 \| 5.0383e3 \| 1.2441e3 \| 3.0948e2 \| 7.7197e1 | 2.045 \| 2.018 \| 2.007 \| 2.003 |
| `trig3d-uniform` | energy | 2.0797e4 \| 5.0384e3 \| 1.2441e3 \| 3.0948e2 \| 7.7198e1 | 2.045 \| 2.018 \| 2.007 \| 2.003 |
| `taylor-green-uniform` | mom | 3.6868e-1 \| 9.0248e-2 \| 2.2459e-2 \| 5.6079e-3 \| 1.4015e-3 | 2.030 \| 2.007 \| 2.002 \| 2.000 |
| `taylor-green-uniform` | work | 2.7037e0 \| 7.6088e-1 \| 2.1145e-1 \| 5.5748e-2 \| 1.4291e-2 | 1.829 \| 1.847 \| 1.923 \| 1.964 |
| `taylor-green-uniform` | cond | 1.3252e4 \| 3.8210e3 \| 1.0325e3 \| 2.6758e2 \| 6.8034e1 | 1.794 \| 1.888 \| 1.948 \| 1.976 |
| `taylor-green-uniform` | energy | 1.3251e4 \| 3.8209e3 \| 1.0325e3 \| 2.6758e2 \| 6.8034e1 | 1.794 \| 1.888 \| 1.948 \| 1.976 |
| `trig3d-stretched` | mom | 9.3821e-1 \| 2.7069e-1 \| 7.0945e-2 \| 1.8004e-2 \| 4.5243e-3 | 1.793 \| 1.932 \| 1.978 \| 1.993 |
| `trig3d-stretched` | work | 1.5392e0 \| 4.9582e-1 \| 1.3234e-1 \| 3.4218e-2 \| 8.7007e-3 | 1.634 \| 1.906 \| 1.951 \| 1.976 |
| `trig3d-stretched` | cond | 3.1669e4 \| 8.6002e3 \| 2.2168e3 \| 5.6102e2 \| 1.4101e2 | 1.881 \| 1.956 \| 1.982 \| 1.992 |
| `trig3d-stretched` | energy | 3.1670e4 \| 8.6003e3 \| 2.2168e3 \| 5.6103e2 \| 1.4101e2 | 1.881 \| 1.956 \| 1.982 \| 1.992 |
| `trig3d-stretched-sutherland` | mom | 7.0568e-5 \| 2.0339e-5 \| 5.3313e-6 \| 1.3533e-6 \| 3.4015e-7 | 1.795 \| 1.932 \| 1.978 \| 1.992 |
| `trig3d-stretched-sutherland` | work | 1.1610e-4 \| 3.7215e-5 \| 9.9472e-6 \| 2.5733e-6 \| 6.5440e-7 | 1.641 \| 1.904 \| 1.951 \| 1.975 |
| `trig3d-stretched-sutherland` | cond | 2.5239e0 \| 6.7755e-1 \| 1.7334e-1 \| 4.3696e-2 \| 1.0961e-2 | 1.897 \| 1.967 \| 1.988 \| 1.995 |
| `trig3d-stretched-sutherland` | energy | 2.5239e0 \| 6.7756e-1 \| 1.7334e-1 \| 4.3696e-2 \| 1.0961e-2 | 1.897 \| 1.967 \| 1.988 \| 1.995 |

The pairwise orders rise monotonically towards 2 in every row: the ladder is in
its asymptotic range at the fine end, which is the thing a single fitted number
cannot show. The fitted order is below the pairwise one for `work` because that
quantity is still 1.63–1.69 at N = 8→16, and the least-squares fit carries that
coarse point; the band was set wide enough at the bottom (1.70) to admit it,
before the run, for exactly this reason.

Absolute magnitudes are not comparable between quantities (`cond` carries
`κ ≈ 348 W/m/K` and `∂²T ~ 10⁵`, `mom` carries `μ = 0.25`), so the relative
error is the readable figure: at N = 128 it is **1.0e-4 to 1.1e-3** of the
reference field's own L2 in every case and every quantity.

![convergence](plots/convergence.png)

![order by check](plots/order_by_check.png)

### Non-vacuity, measured

| check | result |
|---|---|
| analytic algebra vs 4th-order finite differences | worst relative mismatch **6.7e-12 / 2.1e-11 / 6.7e-12 / 7.5e-12** over 1696 comparisons per case (tol 1e-7); worst single items `div (kappa grad T)`, `d2 u0/dx0dx1`, `div (kappa grad T)`, `div (tau.u)` |
| Taylor–Green plane-wave decomposition vs the product form | **4.4e-16** (tol 1e-12) |
| mixed second derivatives live | `trig3d`: max off-diagonal 1.184e1 vs max diagonal 3.145e1, **ratio 0.377–0.378**; `taylor_green`: **ratio 1.000** |
| `∇·u` live | `trig3d` L2(∇·u) = 4.386e0; `taylor_green` **0.0** exactly (declared: that case cannot see the Stokes trace term) |
| stretching real | worst min(y,z) spacing ratio over the ladder **3.739** (asymptotically 5.42 in y, 4.89 in z) |
| is the production operator | reconstructed divergence **bitwise** equal to `assemble_viscous`'s `rhs` at all 2 396 672 owned cells of the ladder (8³+16³+32³+64³+128³), in each of the four cases |
| `κ(μ)` matches `cfd_eos` | bitwise equal at T = 300 K and T = 271.3 K |
| round-off floor | error exceeds the declared floor by **1.1e7 to 2.1e8** at N = 128. The floor does not bind anywhere on this ladder; it is computed and printed so that claim is checkable rather than asserted |
| independent NumPy recomputation | worst relative disagreement **4.5e-10** against a 1e-9 tolerance, over 48 (case, N, quantity) points — see [`results/independent_check.mac.txt`](results/independent_check.mac.txt) |

The NumPy cross-check is also, incidentally, a **cross-platform** check: the Rust
numbers were produced on `aarch64-apple-darwin` and the NumPy ones on
`x86_64-unknown-linux-gnu`, so the 4.5e-10 covers FMA contraction and libm
differences as well as summation order. It is 1e-10-ish rather than 1e-15
because the volume-weighted sums run over up to 2 million terms of magnitude up
to 1e5 and the two implementations reduce them in different orders (NumPy
pairwise, Rust sequential).

## 5. Negative controls — it bites

Full table and the exact edits: [`results/negative_control.md`](results/negative_control.md).
Four corruptions of `viscous_face_flux`, one at a time, applied to the remote
copy on macos-arm64-a, measured on the N = 8/16/32 sub-ladder, reverted; the committed
tree was never modified (md5 of `crates/cfd_solver/src/lib.rs` compared local vs
remote afterwards: identical). The real operator was re-measured on the **same
sub-ladder and host** as the baseline, and passes all 57 checks there.

| control | what it does to the gate (fitted order, `stencil`/inner) |
|---|---|
| baseline (real operator) | 57/57 checks PASS |
| `C1` drop the Stokes trace term | `mom` 1.955 → **−0.135**, `work` 1.780 → **−0.212** on all three `trig3d` cases; Taylor–Green **unaffected** (1.782/1.865 PASS), exactly as declared, because `∇·u ≡ 0` there |
| `C2` strain rate → rotation rate | `mom` → **−0.033**, `work` → **−0.133**; 14 checks fail |
| `C3` drop `τ·ū` from the energy flux — **the historical defect** | `work` → **−0.178**, relative error exactly **1.000**, in all four cases — while `energy` still **PASSES at 2.030**, `mom` at 1.955, `cond` at 2.032 |
| `C4` one-sided tangential gradient | order → **0.956–1.661**; 16 checks fail |

**C3 is the result that justifies the design.** An operator that has discarded
every watt of viscous heating still passes a gate on the total viscous energy
flux at order 2.03, because conduction is four orders larger. Only the separated
`work` quantity rejects it. That is the defect `bench_mms_order`'s viscous MMS
passed with, and this gate now catches it.

Equally, the controls show the gate is *specific*: `cond` is untouched by all
four corruptions, as it must be, since none of them touches the Fourier flux.

### C3 re-run on `main` @ 6c11274 — the control still bites, to the digit

The four controls above were measured on the earlier tree, so C3 — the one the
whole design rests on — was re-applied on the rebased tree, on macos-arm64-a, by the
same method: corrupt the **remote** copy of `crates/cfd_solver/src/lib.rs`
(`let energy = stress·ū − heat` → `let energy = -heat;`), force a rebuild,
measure the N = 8/16/32 sub-ladder, restore the file, and rebuild the pristine
operator so no later job on that host can inherit the corrupted binary. The
committed tree was never touched: md5 of `crates/cfd_solver/src/lib.rs`
**`d710a7842fefc74b68fbf92f32ad6d66`** before, `da557b4f58e3dda336f56333a57aec6a`
corrupted, and **`d710a7842fefc74b68fbf92f32ad6d66`** again after — equal to the
local file's md5. (That differs from the `4ff8f096…` in
`results/negative_control.md`, because `main` added the AUSM+-up constructors to
the same file; the viscous operator itself is unchanged.)

Result, [`results/summary.C3-recheck.csv`](results/summary.C3-recheck.csv) and
[`results/verdicts.C3-recheck.txt`](results/verdicts.C3-recheck.txt): **8 of 57
checks fail, all of them `work`**, in all four cases, at a relative error of
exactly **1.0000** — and every `mom`, `cond` and `energy` check still PASSES,
`energy` at **2.0303**. Every column of `summary.C3-recheck.csv` is identical to
the committed `summary.C3-no-shear-work.csv`. The gate still rejects the
historical defect, and the total energy flux still does not.

The control's own machine-readable record is
[`results/gate.C3-recheck.json`](results/gate.C3-recheck.json): `"pass": false`,
`order_gates_pass: 24` of 32. That file is committed on purpose — it is the one
piece of evidence here produced by an operator that is **not** the shipped one,
and it is labelled as such by its tag.

## 6. What this found: the operator does not converge at a ghost-adjacent face

This is a DIAGNOSTIC, not a gate, and the exclusion that reveals it was declared
before the first run — but the size of it was not known in advance and it is the
most important thing here after the PASS.

Over the **full interior** (the inner region plus the one owned layer next to the
ghosts), with the same operator, the same mesh, the same field and the same
faces:

| case | quantity | `stencil` fitted order | `stencil` L∞ at N = 8 → 128 | `analytic-grad` fitted order | `analytic-grad` L∞ at N = 8 → 128 |
|---|---|---|---|---|---|
| `trig3d-uniform` | mom | **0.561** | 1.902 → 1.375 | 1.993 | 1.051 → 4.198e-3 |
| `trig3d-uniform` | work | **1.061** | 4.086 → 1.013 | 1.975 | 3.822 → 1.647e-2 |
| `taylor-green-uniform` | mom | **0.423** | 3.543 → **4.929** (limit) | 1.995 | 0.720 → 3.301e-3 |
| `taylor-green-uniform` | work | **0.663** | 6.871 → 4.914 | 1.970 | 4.934 → 3.428e-2 |
| `trig3d-stretched` | mom | **0.732** | 2.382 → 1.384 | 1.823 | 3.033 → 1.012e-1 |
| `trig3d-stretched` | work | **1.169** | 6.253 → 1.020 | 1.857 | 5.569 → 8.931e-2 |
| `trig3d-uniform` | cond | 1.993 | — | 1.993 | — |

Read the L∞ column: in the `stencil` variant the worst-cell error does **not
go to zero** under refinement — it converges to a non-zero constant. On
Taylor–Green it rises to it from below (3.5429, 4.5624, 4.8402, 4.9111,
**4.9289** at N = 8/16/32/64/128); on `trig3d-uniform` it falls to it from above
(1.9022, 1.4496, 1.3869, 1.3769, **1.3754**). Both are the signature of an
**O(1)** error in the ghost-adjacent layer, not an O(h) one. The volume-weighted
L2 then converges at ≈ ½ simply because that layer is an O(h) fraction of the
volume, and `sqrt(O(h)·O(1)²)` is `O(h^½)`.

The attribution is exact, and it is the `analytic-grad` column: the only
difference between the two variants is whether a ghost cell offers a
cell-centred `grad`. Supply one (exactly) and the same operator is second order
over the whole interior, worst cell included. So this is entirely
`ViscousCellState::has_grad = false` on ghosts — which `cfd_solver` documents, and
whose consequence it states as "the tangential stress there differs by `O(h)`
between rank layouts". That is right about the *flux*; the consequence for the
*RHS of that cell* is one order worse, because `(F₊ − F₋)/Δx` divides an O(h)
flux error by Δx.

Three things follow, and none of them is hidden:

1. **The Fourier term is unaffected** (1.993 in both variants). Wall heat flux
   through `−k ∂T/∂n` does not go through a tangential gradient, so conduction
   at a wall is second order. It is the viscous *stress* and *shear work* in the
   first cell off a wall that are O(1) wrong when the tangential velocity has a
   live tangential gradient along the wall.
2. **A one-dimensional validation cannot see it.** In plane Poiseuille
   `u = u(y)` and the only live derivative is the wall-*normal* one, which the
   face takes exactly from the two-point difference; the tangential columns are
   zero. That is why `poiseuille_channel_validation` passes at 7.6e-4 relative
   while this defect is present.
3. It is a finding against the substrate boundary (FIELD's axis-only halo) or
   against `cfd_solver`'s treatment of a boundary face, not something this
   benchmark should fix. It is reported as a FOLLOWUP, not patched here.

## 7. Honest weaknesses

* **The gated norm excludes the layer where the defect in §6 lives.** Declared
  before the run, with the reason, and the excluded layer is measured and
  reported — but a reader who looks only at the PASS has been told about the
  interior scheme, not about the cell next to the wall.
* **This is code verification, not validation.** It establishes that the
  operator discretises `∇·τ`, `∇·(τ·u)` and `∇·(κ∇T)` to second order. It
  cannot establish that the *continuum model* is the right physics: Stokes'
  hypothesis `λ = −⅔μ`, `Pr = 0.72` constant, a calorically perfect gas, no bulk
  viscosity, no thermal non-equilibrium. For re-entry those assumptions are the
  interesting ones and nothing here tests them.
* **The reference is the POINTWISE continuum term at the cell centre**, while a
  conservative flux difference `(F₊ − F₋)/Δx` converges to the **cell average**
  of that term. The two differ by `(Δx²/24)∂²` — itself `O(h²)`, i.e. the same
  order as the operator's own truncation error. So the quantity measured here is
  the sum of two second-order quantities and the gate cannot separate them; it
  is sound as a second-order claim (and it is the convention Roy 2004 uses for a
  finite-volume code), but a *fourth*-order claim about any of these terms would
  need the exact cell average of the reference, not its centre value.
* **No x-stretching.** `UniformMesh` stretches y and z only, so the x-axis
  metric is exercised only at uniform spacing. A metric error specific to the
  `dx` path would survive this benchmark.
* **Serial, one rank, no MPI.** The operator's known rank-dependence (the same
  one-sided tangential gradient, at a *subdomain* boundary) is outside this
  gate, which is single-rank by construction. `bench_viscous_ranks` is the
  concurrent goal that measures that.
* **No immersed boundary.** `mask = None` throughout, so
  `viscous_neighbour`'s no-slip/adiabatic solid-cell path is never entered —
  and that path is how every IBM wall gets its viscous flux.
* **No smooth-but-non-plane-wave field.** Every field here is a finite sum of
  plane waves, so all derivatives are bounded by `k^n` and the asymptotic range
  starts early. A field with a thin layer (a boundary-layer profile, a shock) is
  a different and harder test, and would be the natural follow-up.
* **The ladder stops at N = 128** (2.1 M cells). The round-off floor is 7–8
  orders below the error there, so nothing on this ladder says anything about
  the operator's behaviour near round-off.
* **`cargo test` covers a 16³ level only.** The full ladder is the binary, and
  `validation/run.sh` runs it in the `full` set, not on every push.
* **This row is not in `examples/VALIDATION.md` yet**, through no fault of this
  fragment: three other benchmarks' registry fragments are broken on `main` and
  `tools/registry.py` is all-or-nothing (§4). Until they are fixed, the index a
  sceptic reads first does not list this gate — `validation/manifest.toml`,
  `VERIFICATION.md` and this README do. The fragment was proved to resolve by
  driving `registry.py`'s own readers over it alone, which is weaker evidence
  than a green `registry.py check`.
* **`gate.<tag>.json` is the same run's own output, not a second opinion.** It
  makes the index non-drifting and the verdict self-reddening; it adds nothing
  to the *independence* of the measurement. The independent layers are still
  `field.rs`'s closed-form algebra against its own finite differences, and
  `sweep.py`'s NumPy recomputation of both sides.


## 8. Reproducing it

```bash
# the gate (exits non-zero on any failure); ~N^3 work, the N=128 levels dominate.
# `--out out --tag ci` is how validation/run.sh invokes it, so a re-run never
# overwrites the committed evidence in results/ (out/ is git-ignored).
cargo run --release --example bench_mms_viscous_operator -- \
    --out examples/bench_mms_viscous_operator/out --tag ci

# one case, a shorter ladder, into a scratch directory
cargo run --release --example bench_mms_viscous_operator -- \
    trig3d-stretched --max-n 32 --tag quick --out /tmp/x --allow-fail

# the analytic reference against finite differences of itself, and the bitwise
# identity with assemble_viscous, as ordinary unit tests
cargo test --release --example bench_mms_viscous_operator

# plots + the independent NumPy recomputation of both sides
#   $BENCH_PYTHON is ~/.venvs/bench/bin/python on linux-x86_64
$BENCH_PYTHON examples/bench_mms_viscous_operator/sweep.py --tag mac
```

Split across both Macs, as it was run:

```bash
mac-run --host macos-arm64-a --pull examples/bench_mms_viscous_operator/results -- \
  'cargo build --release --bin bench_mms_viscous_operator && \
   ./target/release/bench_mms_viscous_operator trig3d-uniform taylor-green-uniform --tag mac1'
mac-run --host macos-arm64-b --pull examples/bench_mms_viscous_operator/results -- \
  'cargo build --release --bin bench_mms_viscous_operator && \
   ./target/release/bench_mms_viscous_operator trig3d-stretched trig3d-stretched-sutherland --tag mac2'
python3 examples/bench_mms_viscous_operator/merge_tags.py mac mac1 mac2
```

The benchmark is an example target today, so to run it now, write
`--example bench_mms_viscous_operator` and
`./target/release/examples/bench_mms_viscous_operator`.

`merge_tags.py` writes `gate.mac.json` as well as the three text files, and
exits non-zero rather than merging if the two hosts were gated against different
bands or ran different ladders.

The first command above — the one `validation/run.sh` runs verbatim in its
`full` set — was executed on macos-arm64-a on the committed tree: **57 checks, 0 not
passing, exit 0, 17 s** for all four cases and both variants on one host, with
every file written into the git-ignored `out/` and nothing in `results/`
touched. (57 rather than the merged tag's 58, because the Taylor–Green
plane-wave identity is one check per *run* and the merged tag holds one copy
from each host.)

### Two traps in that recipe, both of which have already faked a result here

1. **A stale binary.** `mac-run` syncs with `rsync -a`, which preserves the
   local mtime; if the remote copy's `crates/` was edited in place by an earlier
   job — which is exactly what the negative controls do — cargo's fingerprint
   can see a source file *older* than the binary and skip the rebuild, so the
   next run silently executes the previous job's binary. That happened on the
   first re-run attempt during the original work: it reproduced the `C4`
   control's numbers from a tree whose `lib.rs` md5 matched the pristine file.
   Every command above therefore `touch`es the sources it depends on before
   `cargo build`, and the C3 re-run rebuilds the pristine operator again at the
   end so nothing is left behind on that host.
2. **Two hosts pulling the same directory.** Both commands `--pull` the *same*
   `results/` directory, and each pull copies back that host's **whole** copy of
   it — including the other host's files as they were at upload time. Run
   concurrently, the later pull therefore overwrites the earlier host's fresh
   output with a stale copy of it. That is not hypothetical: on the run recorded
   here, macos-arm64-b's pull silently replaced macos-arm64-a's brand-new `gate.mac1.json`
   with the previous run's version, and it was caught only because the merge
   then failed on a missing key. It is invisible for the three text files,
   because both hosts' copies of the other host's CSVs are byte-identical to
   begin with — which is precisely what makes it dangerous. Either run the two
   hosts **sequentially**, or re-pull each host's own files afterwards:

   ```bash
   # macos-arm64-a's own result, pulled without going through a mac-run slot
   R=compute/work/dev_field_efvm-$(basename "$PWD")
   rsync -a macos-arm64-a:$R/examples/bench_mms_viscous_operator/results/gate.mac1.json \
            examples/bench_mms_viscous_operator/results/gate.mac1.json
   ```
