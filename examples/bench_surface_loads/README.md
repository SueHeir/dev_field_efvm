# bench_surface_loads — the CFD→DIRT surface-load bridge, verified

**What this gates:** the two plugins added in this PR — `cfd_surface` (a wall
surface-load probe: `τ_w`, `p_w`, and `q_w` where the wall temperature is known)
and `cfd_erosion` (an excess-shear regolith-erosion post-processor) — against
two closed-form references that this repository did not produce.

**Evidence tier:** T1 — analytical. Both references are exact solutions, not
correlations and not another code's output.

| case | what is verified | reference | gated? |
|---|---|---|---|
| `ode` | the Hiemenz similarity ODE solve | published `f″(0) = 1.232588` | **yes** |
| `probe` | the wall-gradient fit, grid ladder in `n_y` | exact Hiemenz `τ_w(x)`, `p_w(x)` | **yes** |
| `erosion` | the excess-shear law + its surface integral | closed-form `Ṁ` on a Gaussian `τ(r)` | **yes** |
| `handoff` | the CSV hand-off round-trips | itself | **yes** (assert) |
| `cfd` | the viscous solver **and** probe end-to-end | same exact Hiemenz | **reported, not gated** — §5.1 |

```
cargo run --release --bin bench_surface_loads -- all              # the gated set
cargo run --release --bin bench_surface_loads -- cfd --ny 64      # one CFD rung
python3 examples/bench_surface_loads/sweep.py --build --run --plot
python3 examples/bench_surface_loads/sweep.py --run-cfd --mac-run # the CFD ladder
```

`all` exits non-zero when any gated number leaves its band. `cfd` always exits
0: it is a measurement, not a gate (§5.1).

---

## 1. The references

### 1.1 Hiemenz plane stagnation-point flow — exact `τ_w`

Hiemenz (1911) showed that plane stagnation-point flow — outer inviscid field
`U = a x`, `V = −a y` — is an **exact** similarity solution of the steady
incompressible Navier–Stokes equations. With `δ = √(ν/a)`, `η = y/δ`,

```
u(x, y) =  a x f′(η),      v(x, y) = −a δ f(η),
f‴ + f f″ − f′² + 1 = 0,   f(0) = f′(0) = 0,  f′(∞) = 1,
```

the momentum equations reduce *without approximation* to that one ODE, and the
pressure follows in closed form (derived in `hiemenz.rs`):

```
p(x, y) = p_stag − ½ ρ a² x² − ρ a ν [ ½ f(η)² + f′(η) ].
```

Hence the two exact wall quantities this benchmark measures:

```
τ_w(x) = μ a x f″(0) / δ = ρ f″(0) a^{3/2} ν^{1/2} x        (linear in x)
p_w(x) = p_stag − ½ ρ a² x²                                 (f = f′ = 0 at the wall)
```

Note that the boundary-layer pressure defect `−ρaν[½f²+f′]` vanishes *exactly
at* the wall but **not** half a cell above it. That is the whole difficulty of a
wall-pressure rule, and §4.2 measures it.

**The independent number is `f″(0)`.** Schlichting & Gersten, *Boundary-Layer
Theory*, 8th ed. §5.1.3, and White, *Viscous Fluid Flow*, 3rd ed. §3-8.1 both
give **1.232588**. `hiemenz.rs` solves the ODE from scratch (RK4 + a bracketed
bisection shoot) and the `ode` case checks it against that published value
*before anything else runs*. A probe verified against a mis-solved ODE would be
verified against nothing — and that is not hypothetical: see §6.

### 1.2 Excess-shear erosion on a Gaussian footprint — exact `Ṁ`

Take an axisymmetric shear footprint `τ(r) = τ_pk exp(−r²/2s²)` and the
excess-shear law `ṁ = C(τ − τ₀)^n`. With `R₀ = s√(2 ln(τ_pk/τ₀))` the radius
where `τ = τ₀`, and using

```
∫₀^{R₀} e^{−r²/2s²} r dr = s²(1 − τ₀/τ_pk),
∫₀^{R₀} e^{−r²/s²}  r dr = (s²/2)(1 − τ₀²/τ_pk²),
∫₀^{R₀}             r dr = s² ln(τ_pk/τ₀),
```

the total eroded mass rate `Ṁ = ∫ ṁ dA` is elementary:

```
n = 1:  Ṁ = 2πC s² [ (τ_pk − τ₀) − τ₀ ln(τ_pk/τ₀) ]
n = 2:  Ṁ = 2πC s² [ ½(τ_pk² − τ₀²) − 2τ₀(τ_pk − τ₀) + τ₀² ln(τ_pk/τ₀) ]
```

Both are independent of the code under test, so the only error in the comparison
is the quadrature's.

### 1.3 The erosion law itself, and its provenance

* **Roberts (1964)**, *Exhaust jet–dust layer interaction during a lunar
  landing*, Proc. XIIIth IAC (Varna 1962) — the excess-shear theory. (Often
  cited as Roberts 1963, IAS Paper 63-50.)
* **Metzger, Lane & Immer (2008)**, NTRS 20130012034, **Eq. (1)**:
  `½ α u (dm/dt) = τ − τ₀`, i.e. `ṁ = 2(τ − τ₀)/(α u)`. Read from the NTRS PDF
  text in `cfd_literature/nas_txt/ntrs_20130012034.txt`.
* **Shurtz et al. (2023)**, MSFC DIGGEM, NTRS 20230015629, **Eq. (1)**:
  `ṁ(x,y,t) = C(τ − τ_threshold)^n`, and **Eq. (2)** for the surface
  displacement `d = −[C(τ−τ₀)^n/ρ] dt`.

`cfd_erosion` implements both forms and the `erosion` case asserts the identity
between them: **Roberts' balance is the DIGGEM power law with `n = 1` and
`C = 2/(αu)`**, measured to `0.0` relative difference on the same footprint.

**No calibration constant is invented.** DIGGEM says in as many words that
`C`, `n` and `τ_threshold` "must be calibrated using available data" and
publishes no values; Metzger 2008's closure for `α` (their Eqs. 2–4) is
illegible in the only available scan. So every one of `α`, `C`, `n`, `τ₀` is a
required caller input, and the values used in this benchmark
(`τ_pk = 60 Pa, τ₀ = 4 Pa, s = 0.35 m, C = 2.5e-3, ρ_bulk = 1500 kg/m³`) are
**arbitrary placeholders chosen to exercise the quadrature**, not a lunar
calibration. They are not a prediction of anything and must not be cited as one.

---

## 2. The Hiemenz case, in SI, and why these numbers

| quantity | value | why |
|---|---|---|
| `a` | 2314.82 1/s | with `δ` below, sets `√(aν) = 2.315 m/s` |
| `ρ` | 1.0 kg/m³ | constant, as the incompressible reference requires |
| `δ = √(ν/a)` | 1.0e-3 m | fixes `μ = ρaδ² = 2.3148e-3 Pa·s` |
| `T_stag` | 300 K | `p_stag = ρRT = 86117.4 Pa`, `c = 347.2 m/s` |
| domain | `6δ × 6δ` square | `f′(6) − 1 = 1.6e-14`: the top is genuinely in the free stream, and the benchmark prints that number rather than assuming it |
| peak Mach | 0.04 | `u_max = a·6δ = 13.89 m/s` |
| exact `τ_w(x=6δ)` | 39.6281 Pa | `μ a x f″(0)/δ` |

**Why Mach 0.04.** The reference is incompressible; a compressible solver can
only approach it to `O(M²) ≈ 0.16 %`. Lower `M` would tighten that but an
explicit compressible solver pays for it directly: the step is acoustic,
`Δt ∼ Δy/c`, while the physics relaxes on `1/a`, so the step count to steady
state scales as `1/M`. 0.04 is the compromise, and `mach_max` is reported from
the final field of every CFD run so the assumption is checked, not asserted.

**Why `μ` is pinned constant** (`Viscosity::Constant`): `ν = μ/ρ` must be the
`ν` in `δ = √(ν/a)` exactly. Sutherland's `μ(T)` would make `δ` a function of
the local temperature and there would be no single exact solution to compare to.
The same choice, for the same reason, is made by
`crates/cfd_solver/tests/poiseuille_channel_validation.rs`.

---

## 3. What the probe does, and why no-slip is structure

At a station with outward normal `n̂`, let `w(n)` be the tangential slip
velocity at distance `n` along `n̂`. No-slip gives `w(0) = 0` **exactly**. The
probe fits the polynomial

```
w(n) = a₁ n + a₂ n² + … + a_k n^k
```

through `k` samples — a polynomial that *vanishes at the wall by construction* —
and reports `τ_w = μ_w a₁`. So the wall condition is imposed as structure rather
than spent as a data point: `k = 1` sample already gives a first-order `τ_w`,
`k = 2` gives second order, through the same code path, with the order selected
by how many offsets the caller passes. Offsets default to the first `k` cell
centres, where the trilinear sampler is exact.

This is the substantive improvement over `cfd_ibm::compute_marker_loadings`,
which hard-codes the `k = 1` estimate `μ u_t/h` and keeps only the integrated
force.

---

## 4. Results

Run 2026-12-05. The `ode`, `probe`, `erosion` and `handoff` cases ran on
elizabeth-hpc (`x86_64-unknown-linux-gnu`, release, via `qsub -q build`); the
`cfd` ladder ran on mini-1/mini-2 (`aarch64-apple-darwin`, release, via
`mac-run`), host recorded per case in `out/cfd_ny*.csv`.

**Re-verified after merging `origin/main` on 2026-12-05** (the merge brought in
AUSM+-up, the `cfd_diag` convergence helper, the per-bench registry, and 99
other commits). The merged tree builds (`cargo build --release --workspace`),
`cfd_surface` + `cfd_erosion` pass 23 unit tests, and every gated number in
§4.0–4.2 reproduced to **all printed digits** — the committed CSVs in `out/`
came back byte-identical, which is why this section's numbers are unchanged.
The merge's one build break was in this example and not in either crate:
`SolverConfig` lost its `muscl: bool`, which main removed because it was read
nowhere (so a `config.toml` asking for MUSCL silently got first order).
Dropping it changes nothing here — second-order reconstruction has always come
from `MusclPlugin::hllc().with_limiter(MonotonizedCentral)` in the setup above,
which registers `muscl_flux_system` unconditionally.

The `cfd` ladder was **not** re-run after the merge — it is hours of wall clock
(§5.1) and both Mac minis were occupied by other fleet jobs — so §4.3's numbers
are from the pre-merge tree. That is stated rather than papered over, but the
merge's `cfd_solver` diff was read line by line and contains nothing numerical:
the dead `muscl` field removed, two `iter_mut().enumerate()` refactors of the
gradient loops that are semantically identical to the index loops they replace,
an `#[allow(clippy::neg_cmp_op_on_partial_ord)]` plus a comment on the
positivity tripwire, a new `ausm_plus_up` constructor this benchmark does not
call, and test additions. So §4.3 is expected to be unchanged; it has not been
re-measured, and only a re-run would establish that.

### 4.0 `ode` — the ODE solve, PASS

```
f''(0) solved    = 1.232587656888
f''(0) published = 1.232588
|difference|     = 3.431e-7      band 1e-6   PASS
f'(eta_max=12) − 1 = 9.244e-9
f'(6) − 1 = 1.643e-14, f''(6) = 1.311e-8
```

The band is `1e-6` because the published value is quoted to 7 significant
figures: agreement cannot honestly be demanded tighter than its own last digit.

### 4.1 `probe` — the wall-gradient fit on the exact field, PASS

Relative `L₂` error over 32 wall stations, normalised by `max|τ_w|`:

| `n_y` over `6δ` | `τ_w` 1 sample | `τ_w` 2 samples | `τ_w` 3 samples | `p_w` nearest | `p_w` extrapolated |
|---|---|---|---|---|---|
| 16 | 4.4418e-2 | 1.9458e-3 | 1.5871e-3 | 1.3304e-5 | 2.7157e-6 |
| 32 | 2.2278e-2 | 2.6947e-4 | 2.7816e-4 | 6.9178e-6 | 7.7923e-7 |
| 64 | 1.1148e-2 | 3.5420e-5 | 4.0413e-5 | 3.5267e-6 | 2.0231e-7 |
| 128 | 5.5752e-3 | 4.5392e-6 | 5.4263e-6 | 1.7804e-6 | 5.1090e-8 |
| 256 | 2.7877e-3 | 5.7449e-7 | 7.0242e-7 | 8.9449e-7 | 1.2806e-8 |
| 512 | 1.3939e-3 | 7.2257e-8 | 8.9335e-8 | 4.4831e-7 | 3.2036e-9 |

| gate | band | measured | verdict |
|---|---|---|---|
| observed order, 1-sample `τ_w` | ≥ 0.90 | **0.999** | PASS |
| observed order, 2-sample `τ_w` | ≥ 1.80 | **2.948** | PASS |
| observed order, 3-sample `τ_w` | ≥ 2.60 | **2.839** | PASS |
| finest-grid 2-sample `τ_w` error | < 5e-7 | **7.226e-8** | PASS |
| negative control (vs `f″(0) = 1.0`) | > 0.05 | **1.364e-1** | PASS |

**The 2-sample fit measures order 2.9, not 2, and that is not an error.** The
formal truncation error of the two-point fit is `−a₃ h₁h₂` with
`a₃ = ⅙ ∂³u_t/∂n³|₀`. For this flow `∂³u/∂y³|₀ ∝ f⁗(0)`, and differentiating the
ODE gives `f⁗ = f′f″ − f f‴`, so `f⁗(0) = 0` because `f(0) = f′(0) = 0`. The
leading `h²` term's coefficient is *identically zero at a no-slip wall*, and the
error falls at the next order. The generic `h²` behaviour is covered separately,
on a generic cubic, by the crate unit test
`two_point_fit_is_exact_for_a_quadratic_and_halves_error_as_h_squared`. The
bands here stay at the **formal** orders rather than the lucky measured ones,
because the formal order is the claim the crate makes.

**The two wall-pressure rules behave exactly as the crate's doc comment
predicts:** `NearestSample` is first order (observed **0.980**) and
`LinearExtrapolate` second (observed **1.954**), because the boundary-layer
pressure defect at the first sample is `O(h)`. Both are *reported, not gated* —
there is no claim in `cfd_surface` about the order of a pressure rule, so
gating one would be inventing a contract. The absolute `p_w` errors are tiny
(`4.5e-7` relative at worst) because the pressure *signal* across the plate
(96.5 Pa) is 4 orders below `p_stag`; the normalisation is by `max|p_w| ≈ p_stag`,
which is the honest reading of "how wrong is the wall pressure" but flatters the
rule. Normalised by the 96.5 Pa signal instead, the nearest-sample error at
`n_y = 64` is ≈ 0.3 %.

![probe ladder](plots/probe_ladder.png)
![wall profile](plots/wall_profile.png)

### 4.2 `erosion` — the law and its surface integral, PASS

Relative error of `Ṁ` against the closed forms of §1.2:

| radial stations | `n = 1` | `n = 2` | `n = 1`, threshold inside the domain |
|---|---|---|---|
| 8 | 6.0981e-3 | 8.0890e-3 | 2.4829e-2 |
| 32 | 3.7907e-4 | 4.9862e-4 | 1.5179e-3 |
| 128 | 2.3684e-5 | 3.1137e-5 | 9.4743e-5 |
| 512 | 1.4802e-6 | 1.9460e-6 | 5.9209e-6 |

| gate | band | measured | verdict |
|---|---|---|---|
| observed order, `n = 1` | ≥ 1.80 | **2.001** | PASS |
| observed order, `n = 2` | ≥ 1.80 | **2.003** | PASS |
| finest integral error (both `n`) | < 1e-5 | **1.480e-6 / 1.946e-6** | PASS |
| Roberts ≡ DIGGEM(`n=1`, `C=2/αu`) | < 1e-12 | **0.000e0** | PASS |
| crater volume × `ρ_bulk` ≡ accumulated mass | < 1e-12 | **4.215e-15** | PASS |
| observed order, threshold inside the domain | — | **2.004** (reported) | — |

The third column was expected to *degrade*: the one-sided law makes `ṁ(r)`
continuous but kinked at `R₀`, and placing that kink inside a ring rather than on
the last ring's edge should cost accuracy. It did not — the observed order stays
2.00, only the constant worsens (≈ 4×, i.e. one refinement level). That is the
measurement, and it replaces what would otherwise have been a plausible guess.

![erosion ladder](plots/erosion_ladder.png)

### 4.3 `cfd` — viscous solver + probe end to end, REPORTED

Setup: HLLC + MUSCL with the monotonized-central limiter (minmod's clipping at
smooth extrema would cost the second order this case is trying to show, and the
fleet literature review's own summary of Druguet, Candler & Nompelis 2005 is that
minmod is the dissipative choice), RK3, `cfl = 0.3`, viscous terms on,
`Viscosity::Constant(μ)`. `YLo` is `NoSlipWall` — the wall under test. `XLo` is
`SlipWall`, which for this flow is **exact**: `u = a x f′` is odd in `x` while
`v, ρ, p` are even, so `x = 0` is a true symmetry plane. `XHi` and `YHi` ghost
slabs are overwritten each boundary phase with the exact solution by an
example-local system, because `cfd_boundary`'s `BoundaryCondition` trait is
owner-only (`ghost(interior, side, eos)`) and carries no coordinate, so a
position-dependent analytic far field cannot be expressed through it. The
initial condition is the exact solution; convergence is therefore demonstrated by
the **drift** metric (relative change in measured peak `τ_w` over the last 10 %
of the run) rather than by a transient, and a solver walking away from the exact
answer would show up there.

Run 2026-12-05. Four rungs reached the common end time `t = 8/a`; the fifth
(`n_y = 128`) hit its wall-clock cap and is **WITHHELD from the fits** — see
below. Host is recorded in every row because `wall` is a timing number:
`mini-1`/`mini-2` are M6 Mac minis (`aarch64-apple-darwin`), `elizabeth-hpc` is
`x86_64-unknown-linux-gnu`. All release builds.

| `n_y` | `τ_w` 1 sample | `τ_w` 2 samples | `p_w` | peak-`τ` drift | `t_final` | `M_max` | wall [s] | host |
|---|---|---|---|---|---|---|---|---|
| 32 | 4.3792e-3 | 2.7069e-2 | 1.3802e-5 | 3.625e-6 | 8.00/a | 0.0529 | 117.0 | elizabeth-hpc |
| 48 | 2.3017e-3 | 1.8586e-2 | 1.0553e-5 | 5.434e-6 | 8.00/a | 0.0531 | 193.2 | mini-2 |
| 64 | 1.4968e-3 | 1.4124e-2 | 8.7893e-6 | 6.973e-6 | 8.00/a | 0.0533 | 477.3 | mini-1 |
| 96 | 8.3569e-4 | 9.5073e-3 | 6.9105e-6 | 9.359e-6 | 8.00/a | 0.0534 | 1716.9 | mini-2 |
| 128 | *(5.7964e-4)* | *(7.1549e-3)* | *(6.1257e-6)* | *NaN* | **3.82/a** | 0.0535 | 2700.0 (capped) | mini-1 |

Observed orders over the four complete rungs (least squares on `log e` vs
`log n_y`, the same fit the gated cases use):

| quantity | observed order | formal order of the fit |
|---|---|---|
| `τ_w`, 1 sample | **1.507** | 1 |
| `τ_w`, 2 samples | **0.953** | 2 |
| `p_w` (extrapolated) | **0.630** | — (no claim) |

**The headline result is negative, and it is the most useful thing here: on this
solver's field the 2-sample fit is the *worse* estimator, and getting worse.**
It is 6.2× the 1-sample error at `n_y = 32`, 8.1× at 48, 9.4× at 64 and 11.4× at
96 — the gap widens monotonically because the 2-sample fit converges at 0.95
while the 1-sample fit converges at 1.51. That is the exact opposite of §4.1,
where the same two code paths on the *exact* field gave 2.9 and 1.0. So the
probe's higher-order option, which is real and measured on an exact field,
**does not deliver its extra order on this solver's near-wall field**, and a
caller who pays for the second sample here gets a worse answer.

Both convergence rates are also *off their formal values in opposite
directions*, which says the error being measured is not the fit's own:

* the 1-sample fit beats its formal order 1 (1.51), the signature of a partial
  cancellation between the fit's one-sided truncation error, which under-reads
  the gradient, and a solver error in the first cell of the opposite sign;
* the 2-sample fit, which has no such cancellation available, falls to 0.95 —
  first order, i.e. the order of the *solver's* near-wall velocity error rather
  than of the fit.

Together those point at the near-wall viscous-momentum discretisation as the
error source, not at `cfd_surface`. **This benchmark does not establish that**,
because it cannot separate the two: it has one solver. Confirming it needs the
probe run against a second, independent near-wall solution, and a FOLLOWUP
proposes exactly that. Until then the honest statement is that §4.1 bounds the
probe's own error and §4.3 bounds *probe + solver together*, and the difference
between them — a factor of 10² at `n_y = 96` for the 2-sample path — belongs to
the solver, the boundary condition, or their interaction.

**Why `n_y = 128` is withheld.** It reached `t = 3.82/a` of its `8/a` target
when the 2700 s cap fired, so it is not at the same point in the run as the
other four and its errors are not comparable to them. Worse, its drift metric
came back `NaN`: the reference snapshot was keyed to 90 % of the *target* time,
so a run cut short before that never took one — the one rung whose steadiness
was in doubt was the only rung with no steadiness measurement. That defect is
fixed in `main.rs` (the reference is now taken at 90 % of the target time **or**
90 % of the wall cap, whichever comes first), but the committed CSV keeps the
`NaN` it was actually measured with rather than a number from a re-run that did
not happen. Its three error values are shown in parentheses because they do
continue the trend, and are excluded from every fit.

**Steadiness of the four that count.** Drift in peak `τ_w` over the last 10 % of
each run is 3.6e-6 to 9.4e-6 — three orders below the smallest error being
measured, so these are discrete steady states and the reported errors are
discretisation error, not an unconverged transient. Drift *grows* with `n_y`
(the acoustic step shrinks, so 8/a is fewer physical relaxation times per unit
of numerical work), which is why the cap bites at 128.

**Compressibility.** `M_max` is 0.0529–0.0535 across the ladder, against the
0.04 the case was designed for (§2): the peak is in the free-stream corner, not
at the wall. The `O(M²)` floor against an incompressible reference is therefore
≈ 0.28 %, not 0.16 %. That is **above** the 1-sample `τ_w` error at `n_y ≥ 48`
(2.3e-3 = 0.23 %), so at the finer rungs this ladder is measuring against a
reference that is itself systematically wrong at the same order. A sharper test
would lower the Mach number and pay the `1/M` step-count cost, or use a
compressible reference. This is the ladder's floor and it is not far below where
the ladder sits.

**Cross-platform check (free, and worth recording).** `n_y = 32` was run on both
architectures — the first attempt on `mini-2` (whose CSV a later `mac-run`
upload deleted before it was pulled, see `sweep.py`) and the committed re-run on
`elizabeth-hpc`. Every error agreed to all printed digits: 1-sample 4.3792e-3,
2-sample 2.7069e-2, `p_w` 1.3802e-5, drift 3.625e-6, and the same 70080 steps.
Only wall time differed, 57.5 s on `mini-2` against 117.0 s on `elizabeth-hpc`.
So nothing in this section is an `aarch64`-vs-`x86_64` artefact.

![cfd ladder](plots/cfd_ladder.png)


---

## 5. Where this is weak — read this before citing a number

### 5.1 The `cfd` case is reported, not gated, and the reason is wall clock

Four rungs now reach the common end time and the convergence is clean (§4.3),
so "too thin to fit" is no longer the reason — the earlier estimate in this
section (18 min at `n_y = 64`) was a guess and the measurement is 477 s, about
2.4× cheaper. The real cost is `n_y³`: 57.5 s / 193 s / 477 s / 1717 s at
`n_y` = 32 / 48 / 64 / 96 on an M6 Mac mini, extrapolating to ≈ 64 min at 128
(which is why the 2700 s cap fired there) and ≈ 8.5 h at 256.

**It stays ungated for a different and better reason: the bands were not
declared before the run.** Every gated band in this benchmark was fixed from
the formal order of the method *before* anything executed, which is what makes
a FAIL meaningful. Picking a band for §4.3 now, having seen 1.507 and 0.953,
would be fitting the band to the measurement — the one thing a validation set
must never do. §4.3's numbers are therefore the evidence a *future* band should
be declared against, not a band.

There is also something to declare a band *about* now, which there was not
before: §4.3 found the 2-sample path converging at 0.95 and running 6–11×
worse than the 1-sample path. A gate written today would have to encode that
as acceptable, freezing in a behaviour that looks like a solver defect. Better
to diagnose it first (FOLLOWUP) and gate the fixed thing.

**The probe's own gate is §4.1**, which is grid-converged over six refinements
and is the claim this PR actually makes.

### 5.2 `probe` verifies the probe, not the solver — on purpose

§4.1 imposes the *exact* field on the mesh and asks the probe to recover `τ_w`.
Its error is the probe's and nothing else, which is what makes it a clean order
measurement — and also what makes it **not** evidence that this repo's viscous
solver produces a correct `τ_w`. That is §4.3's job, and §4.3 is not gated. The
two sections must be read together; neither alone supports "dev_field_efvm
measures wall shear correctly". §4.3 now puts a number on the gap: at
`n_y = 96` the probe's own 2-sample error on the exact field is ≈ 4e-5 (§4.1,
interpolating the ladder) while probe-plus-solver is 9.5e-3 — two orders of
magnitude, all of it outside `cfd_surface`.

### 5.3 Hiemenz is the kindest possible wall

Attached, laminar, steady, zero-pressure-gradient-free but *favourable*, with a
flat wall aligned to the grid, no separation, no shock, and `τ_w` linear in `x`.
Every one of those helps: in particular `f⁗(0) = 0` (§4.1) flatters the
two-point fit, and a grid-aligned flat wall is the one geometry where the
boundary-station builder has no normal-direction error at all. Nothing here
establishes probe accuracy on a **curved immersed** wall, where the staircase
mask, the marker normals and the trilinear sample all contribute error. That is
the single largest gap, and it is the configuration a plume-on-a-plate case
would actually use for the plate edges.

### 5.4 The immersed-wall path is wired but not gated

`stations_from_markers` turns `cfd_ibm`'s analytic surface markers into wall
stations, and it is unit-tested only for the field mapping. No benchmark here
probes an immersed body. The cylinder/sphere cases in this repo would be the
natural place, against the exact Stokes or Blasius wall shear.

### 5.5 Compressibility, and a wall that is not isothermal in the reference

The reference is incompressible; the solver is not. `mach_max` is recorded per
run so the `O(M²) ≈ 0.16 %` floor is visible. Separately, the exact solution has
`T = p/(ρR)` varying at the wall (because `∂p/∂n ≠ 0` just above it), while
`NoSlipWall` is adiabatic. That mismatch is `O(M²)` and does **not** touch the
gated `τ_w` (which depends only on momentum and a pinned constant `μ`), but it
means the CFD case says nothing about `q_w`. **The heat-flux output of
`cfd_surface` is verified only against the manufactured linear-temperature field
in the crate unit test, never against a solver solution.** A concurrent goal is
repairing a defect in `cfd_solver`'s viscous *energy* flux; that work cannot
change any number in §4.1–4.2 (no energy flux is involved) but it is one more
reason not to read a heat-flux claim into §4.3.

### 5.6 The erosion placeholders are not a calibration

`τ_pk`, `τ₀`, `s`, `C` and `ρ_bulk` in §4.2 are arbitrary. The benchmark
verifies the **arithmetic and the quadrature** of the law, not its physical
fidelity. Validating the law itself needs the Apollo-anchored erosion rates
(Lane & Metzger 2015, *Acta Geophysica* 63(2):568–599) against a CFD shear field
for the Apollo 12 LM — which is what Shurtz et al. did to obtain their constants,
and is far beyond a post-processor unit.

### 5.7 Single rank

Everything here is serial. The probe is correct per rank, but there is no
cross-rank station gather and no MPI test of one; a decomposed run would report
per-rank partial surface integrals. §5 of `docs/SURFACE_LOAD_HANDOFF.md` records
the same limit from the consumer's side.

### 5.8 The midpoint quadrature in §4.2 is not the station layout a CFD run gives

§4.2 uses exact analytic annulus areas. A real probe's station areas come from
mesh faces or marker lattices, whose own quadrature error is not measured here.

---

## 6. One failure worth recording

The first implementation of `hiemenz.rs` shot to `η_max = 12` and converged on
`f″(0) = 0.961` with `f′(12) = NaN` — a 22 % error that the `ode` gate caught
immediately, and which would otherwise have silently rescaled every exact `τ_w`
in §4.1 (and weakened the negative control to 2.3e-2, below its 0.05 band, so
the second gate caught it too). The cause: the Hiemenz shooting problem amplifies
a perturbation in `f″(0)` like `exp(η²/2)`, so at `η = 12` the residual overflows
for *every* `f64` trial and the bisection was comparing noise. The fix is to shoot
to `η = 6` (amplification `e¹⁸ ≈ 6.6e7` — still enough to pin `f″(0)` to the last
`f64` bit) and to decide the blow-up *direction* from the sign of `f′`, not its
magnitude. Both the failure and the fix are documented in `hiemenz.rs` so nobody
re-derives them.

The point generalises: the `ode` case exists because a benchmark whose reference
is computed by the same binary needs its reference checked first.

---

## 6a. How this bench is registered, and why `examples/VALIDATION.md` has no row yet

`main` replaced the hand-maintained `examples/VALIDATION.md` with a generated
index: each benchmark owns a `bench.toml` fragment in its own directory, and
`tools/registry.py index` assembles the table, **reading every number out of
that benchmark's own committed result file at generate time** rather than
letting a fragment quote one. `bench_surface_loads/bench.toml` is written that
way — it names `results.json` and a JSON path per value, beside the band path
the gate recorded next to it — and `results.json` is committed with this PR so
the fragment points at evidence the tree actually contains.

The fragment resolves and renders a **PASS** row (verified by driving
`registry.py`'s own `load_manifest` / `load_fragments` / `row_text` against it):

```
PASS — probe tau_w observed order 0.999 / 2.948 / 2.839 for the 1/2/3-sample
wall fit (bands >= 0.90 / 1.80 / 2.60, the formal orders), finest-grid 2-sample
error 7.226e-8 (band < 5e-7), negative control 1.364e-1 ... erosion Mdot order
2.001 (n=1) and 2.003 (n=2) (band >= 1.80) ... Roberts balance identical to
DIGGEM(n=1, C=2/alpha u) to 0.000e0; ode f''(0) = 1.232587656888 vs published
1.232588, |diff| 3.431e-7 (band 1e-6); handoff 32 stations round-tripped.
```

`examples/VALIDATION.md` is nevertheless **not regenerated in this PR**, because
`tools/registry.py` currently refuses to write anything on `origin/main` itself
— it is all-or-nothing by design ("Nothing was written... The index never
invents a number"), and two fragments unrelated to this benchmark are broken:

* `examples/bench_prandtl_meyer/` has **no `bench.toml` at all**, which is fatal
  (`is a benchmark with no bench.toml registry fragment`);
* `examples/bench_stokes_first/bench.toml` quotes `'70 of 71'`, a string its own
  README no longer contains.

Both reproduce on a clean `git archive origin/main` checkout with main's own
`tools/registry.py`, so they are **pre-existing on main and not caused by this
branch**. Fixing another benchmark's fragment is out of scope here; two
FOLLOWUPs propose it. This bench's row appears the moment the index can
generate again, with no further edit to this directory — which is exactly the
property the per-bench registry was built for.

## 7. Files

| file | what |
|---|---|
| `main.rs` | the five cases, their bands, and the CSV writers |
| `hiemenz.rs` | the Hiemenz similarity ODE: RK4 + bisection shoot, the exact dimensional field, and the derivation of `p(x,y)` |
| `sweep.py` | `--build / --run / --run-cfd / --plot`; regenerates every committed plot from the committed CSVs alone |
| `out/probe_ladder.csv` | §4.1 |
| `out/probe_profile_ny128.csv` | the measured-vs-exact wall profile |
| `out/erosion_ladder.csv` | §4.2 |
| `out/cfd_ny*.csv` | §4.3, one file per rung, written the moment that rung finishes. `cfd_ny128.csv` is the capped, WITHHELD rung; its `t_final_over_tau` (3.82, not 8.00) is what marks it, and `sweep.py` splits on that field rather than on a hard-coded resolution |
| `plots/*.png` | the four committed figures, all regenerated by `sweep.py --plot` from `out/` alone. That script never re-runs the solver, so a figure cannot drift from the evidence it plots |
| `out/handoff_example.csv` | a committed example of the hand-off format, spec in `docs/SURFACE_LOAD_HANDOFF.md` |
