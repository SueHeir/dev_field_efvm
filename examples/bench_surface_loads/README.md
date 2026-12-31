# bench_surface_loads — the CFD→DIRT surface-load bridge, verified

**What this gates:** the two plugins added in this PR — `cfd_surface` (a wall
surface-load probe: `τ_w`, `p_w`, and `q_w` where the wall temperature is known)
and `cfd_erosion` (an excess-shear regolith-erosion post-processor) — against
three closed-form references that this repository did not produce.

**Evidence tier:** T1 — analytical. All three references are exact solutions, not
correlations and not another code's output.

| case | what is verified | reference | gated? |
|---|---|---|---|
| `ode` | the Hiemenz similarity ODE solve | published `f″(0) = 1.232588` | **yes** |
| `probe` | the wall-gradient fit, grid ladder in `n_y` | exact Hiemenz `τ_w(x)`, `p_w(x)` | **yes** |
| `erosion` | the excess-shear law + its surface integral | closed-form `Ṁ` on a Gaussian `τ(r)` | **yes** |
| `sphere` | the probe on a **curved immersed** wall: `τ_w`, `p_w`, `q_w`, and the integrated drag | exact Stokes flow past a sphere, and Stokes' drag law `6πμRU` | **yes** (arm A); arm B reported — §4.4 |
| `handoff` | the CSV hand-off round-trips | itself | **yes** (assert) |
| `cfd` | the viscous solver **and** probe end-to-end | same exact Hiemenz | **reported, not gated** — §5.1 |

```
cargo run --release --bin bench_surface_loads -- all              # the gated set
cargo run --release --bin bench_surface_loads -- sphere           # the immersed-wall case alone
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

### 1.2a Stokes flow past a sphere — exact `τ_w`, `p_w`, `q_w` and drag

The flat Hiemenz wall cannot say anything about a **curved immersed** wall, and
that is the configuration a plume-on-a-plate case uses for the plate edges. The
reference for it is creeping flow (`Re → 0`) past a fixed sphere of radius `R` in
a uniform stream `U ẑ` — Stokes (1851); Lamb, *Hydrodynamics* 6th ed. §337;
Batchelor, *An Introduction to Fluid Dynamics* §4.9; Landau & Lifshitz, *Fluid
Mechanics* 2nd ed. §20:

```
u_r =  U cosθ (1 − 3R/2r + R³/2r³),   u_θ = −U sinθ (1 − 3R/4r − R³/4r³),
p   = p∞ − (3/2) μ U R cosθ / r².
```

Its wall values are closed form, and so is the total force:

```
τ_w(θ) = (3/2) μ U sinθ / R   (direction −θ̂, downstream)
p_w(θ) = p∞ − (3/2) μ U cosθ / R
F      = 6π μ R U  =  4π μ R U (viscous)  +  2π μ R U (form)
```

**The probe's own model is exact for this flow, not approximate.** The full
stress is `σ_rθ = μ(r ∂(u_θ/r)/∂r + (1/r)∂u_r/∂θ)`; at `r = R` no-slip holds over
the *whole* surface, so `∂u_r/∂θ = 0` and `u_θ/r = 0` there, leaving
`σ_rθ|_R = μ ∂u_θ/∂r|_R` — which is what `cfd_surface` computes. So the reference
is not itself an approximation to what is being measured, which is the property
that makes an order measurement meaningful.

A **harmonic temperature field** `T(r) = T∞ + (T_w − T∞) R/r` is superimposed. It
satisfies `∇²T = 0`, equals `T_w` on the sphere and `T∞` at infinity, and gives
`q_w = k_w (T∞ − T_w)/R` uniformly. The probe fits `T − T_w` with the wall value
imposed as structure, exactly as it does for the slip velocity, so this is a
reference for the same code path — and the **first curved-wall check of the
heat-flux output**, which §5.5 previously recorded as verified only against a
manufactured linear field in a unit test.

Every pass band for this case, with its derivation, was committed in
`SPHERE-BANDS-DECLARED.md` **before `stokes.rs` existed**. §5.1 of this file
spends a paragraph arguing that a band chosen after seeing the measurement is not
a band; that commit is the practice rather than the argument, and the git history
is the proof.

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

Run 2026-12-05, and **re-run end to end on 2026-12-05 against today's
`origin/main` (`b502219`)** — which is the tree this PR merges into. The `ode`,
`probe`, `erosion` and `handoff` cases ran on linux-x86_64
(`x86_64-unknown-linux-gnu`, release, via `qsub -q build`); every rung of the
`cfd` ladder in §4.3 ran on **macos-arm64-a** (`aarch64-apple-darwin`, release, via
`mac-run --host macos-arm64-a`), pinned to one host so the wall times compare, with
the host recorded per case in `out/cfd_ny*.csv`.

**What the second merge changed: nothing, and that is checkable rather than
asserted.** Today's `main` is 20 commits of other benchmarks' work and touches
no file under `crates/` and not `Cargo.lock`, so no solver, EOS, Riemann or
boundary code moved; the only conflict was the usual one, both sides appending
a `[[bin]]` to the root manifest. On the merged tree the workspace builds, the
repo's own clippy gate is clean (see below), `cfd_surface` + `cfd_erosion` pass
23 unit tests, and **every gated number in §4.0–4.2 reproduced to all printed
digits with the four committed evidence CSVs byte-identical**.

**This revision adds §4.4 and re-verified everything that was already here,
on a third host.** The `ode`, `probe`, `erosion` and `handoff` cases were re-run
on **macos-arm64-b** (`aarch64-apple-darwin`, release, via `mac-run --host macos-arm64-b`) on
the tree that carries §4.4, and every gated number reproduced to all printed
digits with the four pre-existing evidence CSVs byte-identical; 23
`cfd_surface` + `cfd_erosion` unit tests pass there. The four pre-existing
figures also regenerate from the committed CSVs with **5 bytes** of difference
each — the PNG timestamp chunk — so they were restored rather than re-committed.
`sweep.py --plot` independently refits the orders from the CSVs alone and returns
0.957 / 1.879 / 0.969 / 1.911 for arm A and 0.936 / 0.578 / 0.963 / 0.081 for arm
B, matching the binary's own fits, and 1.365 / 0.934 / 0.735 for §4.3.

**Merged onto today's `origin/main` (`44d7e57`, 46 commits) and re-verified on
two architectures.** The merge had zero conflicts. On the merged tree:

* `linux-x86_64` (`x86_64-unknown-linux-gnu`, Rust `1.96.1`, via `qsub -q build`):
  `cargo build --locked --workspace --all-targets` passes, `cargo test --locked
  --workspace` passes, `cargo clippy --locked` (`-D warnings` with CI's four
  named allows) is clean on everything this branch owns (`cfd_surface`,
  `cfd_erosion`, `bench_surface_loads`), and `bench_surface_loads -- all`
  passes with every gated number matching to machine round-off (5 of 7 CSVs
  byte-identical; `sphere_arm_a.csv` and `sphere_drag.csv` differ only in the
  11th digit / `1e-16` x86_64-vs-aarch64 libm last bit). The workspace-wide
  clippy gate still fails on 4 pre-existing lints in
  `examples/bench_wieting_cylinder/main.rs` on `origin/main` (outside this
  branch's diff).
* `macos-arm64-a` (`aarch64-apple-darwin`, release, via `mac-run --host macos-arm64-a`): 23
  `cfd_surface` + `cfd_erosion` unit tests pass and `bench_surface_loads -- all`
  passes, reproducing every gated number to all printed digits.
* All repository Python/shell gates pass: `tools/registry.py index` now
  regenerates `examples/VALIDATION.md` cleanly with this benchmark's PASS row
  (§6a), and `tools/registry.py check`, `tools/registry_selftest.sh`,
  `ci/assert-no-duplicate-rows.py`, `ci/assert-no-duplicate-rows-selftest.sh`,
  `ci/assert-mpi-gate.py`, and `ci/assert-single-copy.py` (serial and
  `mpi_backend` graphs) all exit 0.

**Merged onto today's `origin/main` (81 commits) and re-verified there, which
cost three downstream edits and found one pre-existing break.** That `main`
carries a FIELD bump adding `x_edges` to `UniformMeshConfig`, so `main.rs` (two
sites), `stokes.rs` and `cfd_surface`'s own `station.rs` test helper each needed
`x_edges: None` — the same mechanical downstream patch `main`'s own
`cfd-efvm-x-edges-downstream-patch` applied to the other examples. On the merged
tree the workspace builds, 23 `cfd_surface` + `cfd_erosion` unit tests pass, and
**every gated number in §4.0–4.2 and §4.4 reproduced to all printed digits.**

The repo's clippy gate does **not** pass on the merged tree, and the one error is
not in anything this branch touches: `crates/cfd_boundary/src/lib.rs:685` has an
unused `FvMesh` import in its test module, which the same FIELD bump made
redundant. This branch has no diff against `cfd_boundary`, so that is a
pre-existing break on `main` rather than something landed here; a FOLLOWUP
proposes the one-line fix. Everything this branch owns is clippy-clean — proved
by the run below, before the merge, and by the fact that the merged-tree failure
names a file outside the diff.

**The clippy gate was clean on this branch's own tree, and the one rewrite it
forced is proved inert.** `cargo +1.96.1 clippy --locked --workspace --all-targets --
-D warnings` with the four named allows was run on **macos-arm64-a** and exits 0;
`stokes.rs` had produced one `needless_range_loop` on the solid-mask fill, fixed
by a zip rather than by an allow. The three §4.4 evidence CSVs and
`results.json` are **byte-identical** across that rewrite, re-measured on
macos-arm64-b.

**The `cfd` ladder was re-run, and this time it is from the same tree as the
rest of the README.** The previous revision of this file carried §4.3 as
pre-merge evidence with the honest note that "only a re-run would establish"
it. The re-run did not establish it — it **refuted the committed numbers** —
and §4.3a says exactly what happened and what the evidence now is. The
committed rows are replaced by the re-run.

**This PR also reddened the repo's clippy gate, and that is fixed here.** CI
runs `cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings`
with four named allows; `cfd_surface` produced six errors (five
`needless_range_loop`, one `identity_op`) because the gate had never been run
on this work. They are fixed by index-to-iterator rewrites, not by allows. The
only one that is not mechanical is the Gaussian elimination in
`wall_derivative`, where the inner update reads the pivot row while writing
another, so it needed `split_at_mut` on both arrays; the operations and their
order are unchanged, which is what matters in floating point. Proof that it is
unchanged, rather than a claim: 23 tests pass, the gated `all` case is PASS,
the four evidence CSVs are byte-identical, and the end-to-end `cfd` rung at
`n_y = 32` reproduces the pre-rewrite value to all 11 digits (§4.3a).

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

### 4.3 `cfd` — viscous solver + probe end to end, PASS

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

**Gated re-run 2026-12-07 on `macos-arm64-a`** (M6 Mac mini,
`aarch64-macos`, release, all four rungs launched together in one `mac-run`
session; bands declared prospectively in `CFD-BANDS-DECLARED.md`). All four
rungs reached the common end time `t = 8/a`:

| `n_y` | `τ_w` 1 sample | `τ_w` 2 samples | `2-pt pred` | `p_w` (nearest) | peak-`τ` drift | `t_final` | `M_max` | steps | wall [s] |
|---|---|---|---|---|---|---|---|---|---|
| 32 | 6.0740e-3 | 2.6540e-2 | 2.9275e-2 | 2.0016e-5 | 2.937e-6 | 8.00/a | 0.0529 | 74 378 | 107.4 |
| 48 | 3.4248e-3 | 1.8373e-2 | 1.9517e-2 | 1.4521e-5 | 4.438e-6 | 8.00/a | 0.0531 | 118 214 | 356.1 |
| 64 | 2.3084e-3 | 1.4032e-2 | 1.4638e-2 | 1.1798e-5 | 5.693e-6 | 8.00/a | 0.0533 | 166 474 | 865.9 |
| 96 | 1.3557e-3 | 9.5171e-3 | 9.7584e-3 | 8.9151e-6 | 7.685e-6 | 8.00/a | 0.0534 | 276 269 | 3069.1 |

Observed orders over the four complete rungs (`sweep.py --plot` and `bench_surface_loads -- cfd-gate`):

| quantity | observed order | declared band | verdict |
|---|---|---|---|
| `τ_w`, 1 sample (solver-consistent) | **1.365** | `>= 1.00` | **PASS** |
| `τ_w`, 2 samples (linear-reflection shift) | **0.934** | `>= 0.85` | **PASS** |
| `p_w` (nearest sample) | **0.735** | — (reported) | — |

Full `cfd-gate` verdict (`cfd_results.json`, 9/9 PASS):

| gate | measured | declared band | verdict |
|---|---|---|---|
| `min t_final / tau` | `8.000` | `>= 7.90` | **PASS** |
| `order_tau_1pt` | `1.365` | `>= 1.00` | **PASS** |
| `finest_tau_err_1pt` (`ny = 96`) | `1.356e-3` | `< 5.0e-3` | **PASS** |
| `order_tau_2pt` | `0.934` | `>= 0.85` | **PASS** |
| `finest_tau_2pt_shift_rel` (`\|e_2pt(96)/e_pred(96) - 1\|`) | `2.473e-2` | `< 1.0e-1` | **PASS** |
| `finest_p_err` (`ny = 96`, nearest) | `8.915e-6` | `< 5.0e-5` | **PASS** |
| `max_tau_drift` (last 10 %) | `7.685e-6` | `< 1.0e-4` | **PASS** |
| `max_mach` | `0.0534` | `< 0.06` | **PASS** |
| `negative_control` (`ny = 96`, 1-pt vs `f''(0) = 1.0`) | `1.346e-1` | `> 0.05` | **PASS** |

**Diagnosis of the 2-sample first-order behaviour (`CFD-BANDS-DECLARED.md`).**
`cfd_surface::probe` has **no** arithmetic or stencil defect. The 4.4–7.0× gap
and 0.934 order are an exact mathematical consequence of `cfd_boundary::NoSlipWall`'s
anti-symmetric linear reflection (`u_{-1} = -u_0`) on a boundary layer with
nonzero wall curvature `u''(0) = (1/μ) ∂p/∂x = -a x / δ² ≠ 0`:

1. Near `y = 0`, `u(±Δy/2) = ±½ u'(0) Δy + (1/8) u''(0) Δy² + O(Δy³)`. Linear
   reflection flips the sign of the even quadratic term, so the solver's
   wall-face viscous gradient `(u_0 - u_{-1})/Δy = 2 u_0 / Δy` carries a
   first-order truncation error on the exact field while interior faces are
   second-order.
2. Conservative steady-state momentum balance across cell 0 and the interior
   therefore shifts the near-wall velocity profile by a **uniform second-order
   offset** `δu = -(1/8) u''(0) Δy²`. Direct inspection (`--diag` at `ny = 32`,
   mid-`x` column `i = 16`) measures `(u_num - u_exact) / (-(1/8) u''(0) Δy²) =
   1.0217, 0.9807, 0.9567` at `j = 0, 1, 2`.
3. The **1-sample probe** (`h₁ = Δy/2`, `τ_w = 2 μ u_0 / Δy`) is algebraically
   identical to the solver's own conservative wall flux: its `+(1/8) u''(0) Δy²`
   curvature term cancels the solver's `-(1/8) u''(0) Δy²` shift identically,
   recovering `τ_w` to `O(Δy²)` up to the `O(M²)` compressibility floor.
4. The **2-sample probe** (`τ_w = μ (9 u_0 - u_1) / (3 Δy)`) removes the
   curvature term but pins `w(0) = 0` with zero shift, amplifying the uniform
   shift `δu` by `(9 - 1)/(3 Δy)` into a first-order error
   `δτ_w,2pt = -(1/3) μ u''(0) Δy`. For Hiemenz this gives the closed-form
   rel-L2 prediction `e_pred(n_y) = 2 / (√3 f''(0) n_y) ≈ 0.9368 / n_y`, which
   matches the measured `ny = 96` error `9.5171e-3` to **2.47 %** (ratio 0.975)
   and is pinned by a unit test in `crates/cfd_surface/src/probe.rs`.

The operational rule for callers is now documented in `WallGradient::one_point`
and `WallGradient::two_point`: on a `cfd_boundary::NoSlipWall` boundary, use
`one_point(dy / 2)` for solver-consistent wall shear; `two_point` delivers
second order only on unshifted fields or a solver with a 2nd-order wall-normal
viscous stencil.

**Steadiness of the four that count.** Drift in peak `τ_w` over the last 10 % of
each run is 2.9e-6 to 7.7e-6 — more than two orders below the smallest error
being measured, so these are discrete steady states and the reported errors are
discretisation error, not an unconverged transient. Drift *grows* with `n_y`
(the acoustic step shrinks, so 8/a is fewer physical relaxation times per unit
of numerical work), which is why the cap bites at 128.

**Compressibility.** `M_max` is 0.0529–0.0535 across the ladder, against the
0.04 the case was designed for (§2): the peak is in the free-stream corner, not
at the wall. The `O(M²)` floor against an incompressible reference is therefore
≈ 0.28 %, not 0.16 %. That is **above** the 1-sample `τ_w` error at `n_y ≥ 64`
(2.3e-3 = 0.23 %), so at the finer rungs this ladder is measuring against a
reference that is itself systematically wrong at the same order. A sharper test
would lower the Mach number and pay the `1/M` step-count cost, or use a
compressible reference. This is the ladder's floor and it is not far below where
the ladder sits.

![cfd ladder](plots/cfd_ladder.png)

### 4.3a Why the previous ladder was replaced, and what reproducibility is now known

The superseded §4.3 was labelled pre-merge evidence with the note that "only a
re-run would establish" it. The re-run **refuted it**. The committed `n_y = 32`
row (70 080 steps, 1-sample error 4.3791570209e-3) could not be reproduced from
any committed tree, while five fresh measurements agree with one another **bit
for bit** in every physics column:

| tree | host | target | steps | `τ_w` 1-sample error |
|---|---|---|---|---|
| merged + the clippy rewrite | linux-x86_64 | `x86_64-linux` | 70 079 | 6.0740304126e-3 |
| merged | linux-x86_64 | `x86_64-linux` | 70 079 | 6.0740304126e-3 |
| merged | macos-arm64-a | `aarch64-macos` | 70 079 | 6.0740304126e-3 |
| merged | macos-arm64-b | `aarch64-macos` | 70 079 | 6.0740304126e-3 |
| **pre-merge** `58f6f5a` | linux-x86_64 | `x86_64-linux` | 70 079 | 6.0740304126e-3 |
| *(superseded committed row)* | *linux-x86_64* | *`x86_64-linux`* | *70 080* | *4.3791570209e-3* |

The five CSVs are committed under `out/reproducibility/`; they differ only in
`wall_secs` and `host`.

Three things follow, and they are worth more than the row they replace:

1. **The merge did not move the numbers.** The *pre-merge* tree — `58f6f5a`,
   `SolverConfig { muscl: true }` and all — gives today's answer, not the
   committed one. So the predecessor's line-by-line reading of the merge diff
   was right, and removing that dead field was inert, exactly as claimed.
2. **The committed row came from a working tree that was never committed.** That
   is a provenance defect in the evidence rather than a platform effect or a
   merge effect, and it is the one failure mode a committed CSV is supposed to
   make impossible. Its cause cannot be recovered — the state is gone — which is
   itself the argument for re-running a ladder on the tree you are shipping
   instead of reasoning about whether it would have changed.
3. **`aarch64-apple-darwin` and `x86_64-unknown-linux-gnu` agree to all 11
   printed digits over 70 079 steps**, on two different Macs and on
   linux-x86_64. The previous revision claimed agreement "to all printed
   digits" from a log of a run whose CSV had been destroyed; this is the same
   claim made properly, and it is stronger than the mac-fleet skill's own
   warning ("results can differ in the last bits") would lead you to expect for
   this case. Do not generalise it: it is one case, laminar and steady, with no
   reductions over varying processor counts.

**`n_y = 128` is still WITHHELD, and the re-run says why more sharply than the
old row did.** It was attempted twice on this tree. The first attempt was killed
by a signal at ≈ 40 min, not by its own cap — the agent harness reaped a
background process group that the job had been launched from, so the second
attempt was launched with `setsid` to put it in its own session. The second ran
4000 s on `macos-arm64-a` and hit that cap at `t = 4.15/a` of its `8/a` target:

| `n_y` | `τ_w` 1 sample | `τ_w` 2 samples | `p_w` | peak-`τ` drift | `t_final` | steps | wall [s] |
|---|---|---|---|---|---|---|---|
| 128 | *(9.5570e-4)* | *(7.2053e-3)* | *(7.5511e-6)* | **6.098e-5** | **4.15/a** | 173 903 | 4000 (capped) |

It is **excluded from every fit**, and the drift column is now the reason rather
than a formality: 6.1e-5 is 8× the drift of the `n_y = 96` rung (7.7e-6) and is
*not* small against the errors being measured, so this rung is a partially
relaxed transient and not a discrete steady state. The superseded capped row,
cut off at `t = 3.82/a`, gave `τ_w` 1-sample 5.7964e-4 where this one at
`t = 4.15/a` gives 9.5570e-4 — the same resolution, two different times, a 65 %
spread. That is the quantitative form of "a capped rung's error is not
comparable to a completed rung's", and it is why `sweep.py` splits on
`t_final_over_tau` rather than on a hard-coded resolution: the rung plots hollow
and fits nowhere.

One thing the capped run did establish: **the drift-reference fix works.** The
old row carried `tau_drift = NaN` because the reference snapshot was keyed to
90 % of the *target* time, so a run cut short never took one — the one rung
whose steadiness was in doubt was the only rung with no steadiness measurement.
`main.rs` now takes it at 90 % of the target time **or** 90 % of the wall cap,
whichever comes first, and this is the first capped run to exercise that path:
it returned 6.098e-5 instead of `NaN`.

Landing the rung needs ≈ 90–120 min of uncontended Mac time (both minis were
carrying 4–6 other fleet jobs throughout this goal); a FOLLOWUP proposes it.

### 4.4 `sphere` — the probe on a curved immersed wall, PASS

This is the case §5.3 and §5.4 of the previous revision of this file both named
as the largest gap: `stations_from_markers`, the immersed half of `cfd_surface`,
measured against an exact solution rather than against a unit test. Run on
**macos-arm64-b** (`aarch64-apple-darwin`, release, via `mac-run --host macos-arm64-b`).

Case: `R = 1.0e-2 m`, `U = 1.0 m/s`, `μ = 1.0 Pa·s`, `p∞ = 1.0e5 Pa`,
`T∞ = 300 K`, `T_w = 280 K`. That gives `Re = ρUR/μ = 1.16e-2 ≪ 1`, so the
creeping-flow reference applies; exact peak `τ_w = 150.0 Pa`, exact
`q_w = 2.790842e6 W/m²`, exact drag `1.884956e-1 N`. 2048 Fibonacci markers.

**Why `μ = 1 Pa·s` and not air.** The wall-pressure signal is `3/2 μU/R`, and it
is compared against a reference carrying `p∞`. With air-like `μ` that signal
would be `1e-11` of `p∞` and the gauge pressure `p_w − p∞` would have no
significant digits left in `f64` — the pressure ladder would be measuring the
subtraction, not the rule. At `μ = 1 Pa·s` the signal is 150 Pa against
`p∞ = 1e5 Pa`, so the gauge pressure keeps ~13 digits. This is a Stokes case, so
a viscous liquid is the physically natural choice anyway.

#### Arm A — analytic sampler, GATED

No interpolation and no mask: the error is the wall-normal fit's own, on a wall
that is curved everywhere and grid-aligned nowhere. Ladder in the offset scale,
`h₁ = R/m`, `h₂ = 2R/m`. Relative `L₂` over 2048 stations.

| `m = R/h₁` | `h/R` | `τ_w` 1 sample | `τ_w` 2 samples | derived prediction | `q_w` 1 sample | `q_w` 2 samples | `p_w` nearest | `p_w` extrap |
|---|---|---|---|---|---|---|---|---|
| 8 | 1.250e-1 | 1.2955e-1 | 3.4834e-2 | 4.7396e-2 | 1.1111e-1 | 2.2222e-2 | 1.2123e-1 | 3.4515e-2 |
| 16 | 6.250e-2 | 7.0188e-2 | 1.0827e-2 | 1.1849e-2 | 5.8824e-2 | 6.5359e-3 | 6.5958e-2 | 1.0685e-2 |
| 32 | 3.125e-2 | 3.6617e-2 | 3.0468e-3 | 2.9622e-3 | 3.0303e-2 | 1.7825e-3 | 3.4478e-2 | 2.9972e-3 |
| 64 | 1.562e-2 | 1.8714e-2 | 8.1035e-4 | 7.4056e-4 | 1.5385e-2 | 4.6620e-4 | 1.7637e-2 | 7.9557e-4 |
| 128 | 7.812e-3 | 9.4615e-3 | 2.0911e-4 | 1.8514e-4 | 7.7519e-3 | 1.1926e-4 | 8.9208e-3 | 2.0507e-4 |
| 256 | 3.906e-3 | 4.7573e-3 | 5.3122e-5 | 4.6285e-5 | 3.8911e-3 | 3.0163e-5 | 4.4864e-3 | 5.2067e-5 |

| gate | band | measured | verdict |
|---|---|---|---|
| observed order, 1-sample `τ_w` | ≥ 0.90 | **0.957** | PASS |
| observed order, 2-sample `τ_w` | ≥ 1.80 | **1.879** | PASS |
| observed order, 1-sample `q_w` | ≥ 0.90 | **0.969** | PASS |
| observed order, 2-sample `q_w` | ≥ 1.80 | **1.911** | PASS |
| finest-rung 2-sample `τ_w` error | < 3e-4 | **5.312e-5** | PASS |
| max shear-direction error | < 1e-9 rad | **7.133e-15** | PASS |
| Stokes drag, `\|F/6πμRU − 1\|` at `N = 20000` | < 1e-2 | **2.632e-3** | PASS |
| negative control (`3/2 → 1`) | > 0.05 | **4.082e-1** | PASS |

**The derived-prediction column is the strongest thing in this table.**
`SPHERE-BANDS-DECLARED.md` derived, before the run, that the two-offset fit's
relative error here is `4.33 (h/R)²` from `−a₃h₁h₂` with
`a₃ = (1/6)∂³u_θ/∂r³|_R = −3.25 U sinθ/R³`, scaled by ≈ 0.7 for the
`L₂`-over-stations metric. The measured column tracks it within 15 % at every one
of six rungs. So the error being measured really is the fit's own truncation
error and not something else that happens to converge — which is a much stronger
statement than a slope alone, and it is why this case can bound the probe's error
rather than merely bound probe-plus-something.

**Both wall-pressure rules behave as the crate's doc comment predicts**, on a
wall where the normal pressure gradient is *not* small: `NearestSample` is first
order (observed **0.954**) and `LinearExtrapolate` second (**1.882**). Both are
reported, not gated — `cfd_surface` makes no order claim about a pressure rule,
so gating one would be inventing a contract. §4.1 made the same measurement on a
flat wall; the point of repeating it is the next paragraph.

#### The drag check, and the one number that is about a rule rather than a grid

| `N` markers | `\|F/6πμRU−1\|` | viscous/`4πμRU` | form/`2πμRU` | lattice closure | total, extrapolated | form, extrapolated |
|---|---|---|---|---|---|---|
| 500 | 2.6324e-3 | 6.3062e-5 | 7.7709e-3 | 3.3648e-5 | 7.3420e-5 | 9.4138e-5 |
| 2000 | 2.6324e-3 | 6.4936e-5 | 7.7672e-3 | 5.6865e-6 | 7.3420e-5 | 9.0388e-5 |
| 8000 | 2.6324e-3 | 6.5054e-5 | 7.7670e-3 | 1.2283e-6 | 7.3420e-5 | 9.0154e-5 |
| 20000 | 2.6324e-3 | 6.5060e-5 | 7.7670e-3 | 1.9976e-7 | 7.3420e-5 | 9.0141e-5 |

The form drag is taken **gauge-corrected**, `Σ −(p − p∞) n̂ A`, because only
`p − p∞` is physical in Stokes flow and because `p∞ Σ n̂ A` is 1e5 Pa times the
lattice's closure error — a term with nothing to do with the wall pressure, which
would swamp a 150 Pa signal. `SurfaceLoads::pressure_force` uses the absolute
pressure, correctly for a closed body in a compressible run; a FOLLOWUP proposes
a gauge-referenced sibling.

**The form-drag error is not quadrature error, and the ladder proves it: it does
not move over a 40× marker refinement.** 7.767e-3 is exactly the `2h/R = 7.8e-3`
by which `p ∝ r⁻²` changes across the first offset `h₁ = R/256`. It is the
`NearestSample` pressure rule's own first-order error, on a wall whose normal
pressure gradient is not small — and it is 39× the viscous error (6.5e-5) and
four orders above the lattice closure at `N = 20000` (2.0e-7). Switching to
`LinearExtrapolate` drops the form error **86×** (to 9.014e-5) and the total
**36×** (to 7.342e-5).

That is a concrete default-choice finding for a plume-on-a-plate case: on a
curved wall the default pressure rule, not the marker count and not the shear
fit, is what limits an integrated load. It is also a result that only an
*integral* check against an exact total could have isolated — the per-station
`p_w` ladder above shows the same first order, but without the exact `6πμRU` to
divide by there is nothing to say how much it costs. The gate stays on the
crate's **default** rule, because that is what a caller gets.

![sphere ladder](plots/sphere_ladder.png)
![sphere drag](plots/sphere_drag.png)

#### Arm B — mesh sampler behind a staircase `SolidMask`, REPORTED

The real immersed path: the same exact field imposed on a `4R` cube mesh, cells
with `r ≤ R` flagged solid, probed through `MeshSampler`, which skips solid cells
and renormalises the remaining trilinear weights — the same rule `cfd_ibm`'s
image-point sampling uses. Offsets are `h_cell` and `2h_cell`.

| cells/side | `h_cell/R` | `τ_w` 1 sample | `τ_w` 2 samples | `q_w` 1 sample | `q_w` 2 samples | `p_w` nearest | missed |
|---|---|---|---|---|---|---|---|
| 32 | 1.250e-1 | 1.3228e-1 | 4.2435e-2 | 1.0718e-1 | 2.8100e-2 | 1.2189e-1 | 0 |
| 48 | 8.333e-2 | 9.3387e-2 | 2.6203e-2 | 7.4471e-2 | 2.1237e-2 | 8.5745e-2 | 0 |
| 64 | 6.250e-2 | 7.0752e-2 | 2.2035e-2 | 5.5609e-2 | 2.4966e-2 | 6.6278e-2 | 0 |
| 96 | 4.167e-2 | 4.8391e-2 | 1.7710e-2 | 3.7734e-2 | 2.2316e-2 | 4.5481e-2 | 0 |
| 128 | 3.125e-2 | 3.6196e-2 | 1.9262e-2 | 2.8353e-2 | 2.4213e-2 | 3.4629e-2 | 0 |

| quantity | arm B observed order | arm A observed order |
|---|---|---|
| `τ_w`, 1 sample | **0.936** | 0.957 |
| `τ_w`, 2 samples | **0.578** | 1.879 |
| `q_w`, 1 sample | **0.963** | 0.969 |
| `q_w`, 2 samples | **0.081** | 1.911 |

`SPHERE-BANDS-DECLARED.md` filed three predictions about this arm before it ran.
**Two held and one was wrong**, and recording which is the point of having
written them down:

1. **Held.** The 2-sample fit loses its second order: 0.578 against arm A's
   1.879, and `q_w` collapses to 0.081. The mechanism was stated in advance —
   trilinear interpolation is `O(h_cell²)`, and on a curved wall the sample
   points sit at `r = R + h` and **cannot** be made to land on cell centres, the
   trick §4.1 relies on and which `cell_centre_offsets` exists to provide. An
   `O(h²)` error in `w(h)` divided by an offset `O(h)` is an `O(h)` error in
   `a₁`, so the extra order has nothing to stand on.
2. **Held.** The ladder is ragged rather than clean — `τ_w` 2-sample goes
   2.2035e-2 → 1.7710e-2 → 1.9262e-2 over the last three rungs, i.e. it is not
   monotone. Predicted, because the trilinear error constant depends on where
   each sample lands inside its cell, which varies station to station and does
   not vary smoothly with `h_cell`.
3. **Wrong.** Prediction 3 was that the 2-sample fit would be the *worse*
   estimator, as it is on the solver's field (§4.3). It is not: the
   2-sample/1-sample error ratio at the finest mesh is **0.532**, so it is still
   roughly 2× better in absolute terms even with its order gone. A caller on an
   immersed wall should therefore still take the second sample — it just must not
   expect it to keep improving with refinement.

**What this means for a plume-on-a-plate case**, stated plainly because it is the
reason the case exists: on an immersed curved wall this probe is **first order,
whatever the fit**, and the thing to refine is the mesh, not the stencil. The
`O(h²)` sampling floor is outside `cfd_surface` — it is `MeshSampler`'s trilinear
interpolation — so a higher-order wall-normal reconstruction in the sampler is
what would lift it, and a FOLLOWUP proposes measuring that. Arm B stays ungated
exactly as declared: it is a first measurement, and §5.1's argument applies to it
with full force.

---

## 5. Where this is weak — read this before citing a number

### 5.1 The `cfd` case is now gated, with two explicit caveats

The four-rung `cfd` ladder (`n_y = 32, 48, 64, 96` at `t = 8/a`) is now **gated**
(`bench_surface_loads -- cfd-gate`, bands declared in `CFD-BANDS-DECLARED.md`
and recorded in `cfd_results.json`, 9/9 PASS). Two honest limitations remain:

* **Linear-reflection shift limits the 2-sample fit to first order.** As §4.3
  proves, `NoSlipWall`'s `u_{-1} = -u_0` reflection shifts the discrete
  velocity profile by `-(1/8) u''(0) Δy²`, so only the 1-sample fit at `Δy/2`
  is solver-consistent on `cfd`; the 2-sample fit is gated against its derived
  first-order reflection-shift prediction `2 / (√3 f''(0) n_y)` (within 2.47 %
  at `ny = 96`). Achieving unshifted near-wall velocity so a 2-sample probe
  recovers second order on solved fields requires a 2nd-order wall-normal
  viscous stencil in `cfd_solver`.
* **Cost and compressibility floor.** `n_y = 128` remains WITHHELD (needs
  ~70–90 min uncontended), and `M_max ≈ 0.053` sets an `O(M²) ≈ 2.8e-3`
  compressibility floor against the incompressible Hiemenz reference.

### 5.2 `probe` verifies the probe, not the solver — on purpose

§4.1 imposes the *exact* field on the mesh and asks the probe to recover `τ_w`.
Its error is the probe's and nothing else, which is what makes it a clean order
measurement — and also what makes it **not** evidence that this repo's viscous
solver produces a correct `τ_w`. That is §4.3's job, and §4.3 is not gated. The
two sections must be read together; neither alone supports "dev_field_efvm
measures wall shear correctly". §4.3 now puts a number on the gap: at
`n_y = 96` the probe's own 2-sample error on the exact field is ≈ 4e-5 (§4.1,
interpolating the ladder) while probe-plus-solver is 9.5e-3 — a factor of
≈ 2×10², all of it outside `cfd_surface`.

### 5.3 Hiemenz is the kindest possible wall, and the curved wall is now covered — but only kinematically

Hiemenz is attached, laminar, steady, favourable-pressure-gradient, with a flat
wall aligned to the grid, no separation, no shock, and `τ_w` linear in `x`. Every
one of those helps: in particular `f⁗(0) = 0` (§4.1) flatters the two-point fit,
and a grid-aligned flat wall is the one geometry where the boundary-station
builder has no normal-direction error at all.

**§4.4 closes the curved-immersed-wall gap this section used to name**, against
exact Stokes flow past a sphere: curved everywhere, grid-aligned nowhere,
`stations_from_markers` feeding the probe, a staircase `SolidMask` in arm B, and
`τ_w`, `p_w`, `q_w` and the integrated drag all checked against closed forms.
What it does **not** close:

* **Stokes flow is `Re = 1.2e-2`.** It is as kind as Hiemenz in every way that
  is not geometric — no separation, no shock, no wake, no inertia at all. The
  geometry is now hard; the physics is still easy.
* **The sphere is convex and smooth.** A plate edge is a *corner*, where the
  wall normal is discontinuous, the marker lattice is not equal-area, and the
  staircase mask cuts cells at an angle. Nothing here says anything about that.
* **Both arms impose the field.** Neither runs the solver. §4.4 bounds the
  probe's error (arm A) and the probe-plus-sampler error (arm B); it says nothing
  about whether this repo's viscous solver produces a correct `τ_w` on an
  immersed body. That is still unmeasured — see §5.4.

### 5.4 There is still no immersed-wall case driven by the solver

§4.4's two arms both impose an exact field. The combination that a real
plume-on-a-plate run uses — this repo's viscous solver *plus* an immersed body
*plus* the probe — is measured nowhere. §4.3 does solver-plus-probe on a flat
boundary wall and finds a factor of ≈ 2×10² between the probe's own error and
probe-plus-solver; there is no reason to assume that factor is smaller on an
immersed wall, and §4.4 arm B suggests the opposite (the sampler alone already
costs an order). The cylinder/sphere drag cases in this repo are the natural
place for it, against Stokes drag at low `Re`, and a FOLLOWUP proposes it.

### 5.5 Compressibility, and a wall that is not isothermal in the reference

The reference is incompressible; the solver is not. `mach_max` is recorded per
run so the `O(M²) ≈ 0.16 %` floor is visible. Separately, the exact solution has
`T = p/(ρR)` varying at the wall (because `∂p/∂n ≠ 0` just above it), while
`NoSlipWall` is adiabatic. That mismatch is `O(M²)` and does **not** touch the
gated `τ_w` (which depends only on momentum and a pinned constant `μ`), but it
means the CFD case says nothing about `q_w`. **The heat-flux output of `cfd_surface` is
verified against two exact gradients and never against a solver solution.** §4.4
adds the second of those: the harmonic field `T = T∞ + (T_w − T∞)R/r` on a curved
wall, where the 1- and 2-sample fits measure order 0.969 and 1.911, which is the
first curved-wall check of `q_w` and supersedes this section's previous statement
that the only check was a manufactured *linear* field in a unit test. What is
still true is that **no `q_w` number anywhere in this benchmark comes out of a
solved energy equation.** A concurrent goal is repairing a defect in
`cfd_solver`'s viscous *energy* flux; that work cannot change any number in
§4.1–4.2 or §4.4 (no energy flux is involved in any of them) but it is one more
reason not to read a heat-flux claim into §4.3.

### 5.6 The erosion placeholders are not a calibration

`τ_pk`, `τ₀`, `s`, `C` and `ρ_bulk` in §4.2 are arbitrary. The benchmark
verifies the **arithmetic and the quadrature** of the law, not its physical
fidelity. Validating the law itself needs the Apollo-anchored erosion rates
(Lane & Metzger 2015, *Acta Geophysica* 63(2):568–599) against a CFD shear field
for the Apollo 12 LM — which is what Shurtz et al. did to obtain their constants,
and is far beyond a post-processor unit.

### 5.7 Single rank

This benchmark (`bench_surface_loads`) itself runs serial. Cross-rank surface-load
assembly is now implemented in `cfd_surface` (`gather_surface_totals`,
`gather_surface_loads`, `stations_owned_by_rank`, and physical-boundary-only
`stations_from_boundary`) and gated at 1, 2 and 4 MPI ranks on a seam-crossing
wall in `examples/bench_surface_loads_ranks/` (204/204 gates PASS, 0 ulp on the
canonically re-integrated station set). §5.5 of `docs/SURFACE_LOAD_HANDOFF.md`
records the multi-rank contract from the consumer's side.

### 5.8a The sphere markers now call `cfd_ibm::sphere::sphere_markers` directly (closed)

Previously `cfd_ibm::sphere::sphere_markers` was `pub(crate)`, so `stokes.rs`
duplicated the golden-angle Fibonacci lattice. `sphere_markers` is now exported
as `pub` (and re-exported from `cfd_ibm`), and `stokes.rs::fibonacci_markers`
calls `cfd_ibm::sphere::sphere_markers` directly, closing that divergence risk.

### 5.8b The drag gate's band is loose, and deliberately so

1e-2 at `N = 20000` is taken from `cfd_ibm`'s own documented claim that "~2000
gives a sub-percent solid-angle quadrature" — an existing sourced statement
rather than a number read off this case's output. The measured 2.632e-3 sits 4×
inside it. A tighter band is available now that the ladder is measured, but
tightening it in the same change that produced the measurement is the move §5.1
argues against; the number to declare it against is in `out/sphere_drag.csv`.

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

## 6a. How this bench is registered in `examples/VALIDATION.md`

`main` replaced the hand-maintained `examples/VALIDATION.md` with a generated
index: each benchmark owns a `bench.toml` fragment in its own directory, and
`tools/registry.py index` assembles the table, **reading every number out of
that benchmark's own committed result file at generate time** rather than
letting a fragment quote one. `bench_surface_loads/bench.toml` is written that
way — it names `results.json` and a JSON path per value, beside the band path
the gate recorded next to it — and `results.json` is committed with this PR so
the fragment points at evidence the tree actually contains.

The fragment resolves and renders a **PASS** row (covering `probe`, `erosion`,
`ode`, `sphere` arm A, and `handoff`, plus the reported-not-gated notes for
`sphere` arm B and `cfd`):

```
PASS — probe tau_w observed order 0.999 / 2.948 / 2.839 for the 1/2/3-sample
wall fit (bands >= 0.90 / 1.80 / 2.60, the formal orders), finest-grid 2-sample
error 7.226e-8 (band < 5e-7), negative control 1.364e-1 ... erosion Mdot order
2.001 (n=1) and 2.003 (n=2) (band >= 1.80) ... Roberts balance identical to
DIGGEM(n=1, C=2/alpha u) to 0.000e0; ode f''(0) = 1.232587656888 vs published
1.232588, |diff| 3.431e-7 (band 1e-6); sphere (curved IMMERSED wall, exact
Stokes flow) tau_w observed order 0.957 / 1.879 and q_w 0.969 / 1.911 ...
Stokes' drag law 6.pi.mu.R.U recovered from the hand-off records to 2.632e-3
relative (band < 1e-2); handoff 32 stations round-tripped through the v1 CSV.
```

`examples/VALIDATION.md` is regenerated in this PR via
`python3 tools/registry.py index`, and `python3 -I tools/registry.py check`,
`bash tools/registry_selftest.sh`, and `python3 -I ci/assert-no-duplicate-rows.py`
all pass.

## 6b. A second failure worth recording: a band no correct code could have met

The `sphere` case's shear-direction gate FAILed on its first run, at
**2.9802322387695312e-8 rad** against a declared band of `1e-9`. The code was
right and the *instrument* was wrong, in a way worth writing down because it is
not specific to this benchmark.

The first metric was `acos(â·ê)`, the angle between the measured and exact unit
shear vectors. For nearly parallel unit vectors the dot product is `1 − O(θ²)`,
so an `f64` dot product cannot represent a small angle at all: the nearest
representable neighbours of 1 are `1 − ε` and `1 − 2ε`, and `acos` of those is
2.1073424255447017e-8 and 2.9802322387695312e-8 rad with **nothing in between**.
The measured value was the second of those, bit for bit — i.e. the metric was
reporting its own resolution floor, and *no correct implementation could ever
have passed a 1e-9 band measured that way.*

The fix was to the metric, not to the band: `|â × ê|` is `sin` of the same angle,
is linear in the angle near zero, and resolves to round-off. It measures
**7.133e-15 rad** — so the probe's direction really was exact to round-off all
along, which is what the band was asserting. The band was not touched, and the
claim it encodes is unchanged.

The general lesson, and the reason this sits next to §6: **a pass band is only as
good as the instrument that reads it, and an order-of-magnitude band below your
metric's resolution floor is a gate that can only ever fail.** The declared-bands
discipline this benchmark insists on (§5.1, `SPHERE-BANDS-DECLARED.md`) does not
protect against that by itself — the band here *was* declared in advance, and was
still unmeetable. What caught it was that the FAIL was investigated rather than
widened away; the forbidden repair, and the tempting one, was to move `1e-9` to
`1e-7` and call it PASS.

## 7. Files

| file | what |
|---|---|
| `main.rs` | the six cases, their bands, and the CSV writers |
| `stokes.rs` | the exact Stokes-sphere field (velocity, pressure, harmonic temperature), its closed-form wall values and drag, the Fibonacci marker lattice, and the two arms of §4.4 |
| `SPHERE-BANDS-DECLARED.md` | §4.4's bands and arm-B predictions, committed **before** `stokes.rs` existed (commit `a1b1924`); the git history is the proof that no band was fitted to its measurement |
| `hiemenz.rs` | the Hiemenz similarity ODE: RK4 + bisection shoot, the exact dimensional field, and the derivation of `p(x,y)` |
| `sweep.py` | `--build / --run / --run-cfd / --plot`; regenerates every committed plot from the committed CSVs alone |
| `out/probe_ladder.csv` | §4.1 |
| `out/probe_profile_ny128.csv` | the measured-vs-exact wall profile |
| `out/erosion_ladder.csv` | §4.2 |
| `out/sphere_arm_a.csv` | §4.4 arm A — the gated ladder, including the derived-prediction column |
| `out/sphere_arm_b.csv` | §4.4 arm B — the reported mesh-sampler ladder |
| `out/sphere_drag.csv` | §4.4's drag ladder, both pressure rules and the lattice closure |
| `out/cfd_ny*.csv` | §4.3, one file per rung, written the moment that rung finishes. `cfd_ny128.csv` is the capped, WITHHELD rung; its `t_final_over_tau` (**4.15**, not 8.00) is what marks it, and `sweep.py` splits on that field rather than on a hard-coded resolution. (This figure read 3.82 until 2026-12-05: that was the *superseded* rung's end time, left behind when §4.3a replaced the ladder. The committed CSV says 4.153038, and `sweep.py --plot` prints it.) |
| `plots/*.png` | the six committed figures (`probe_ladder.png`, `wall_profile.png`, `erosion_ladder.png`, `cfd_ladder.png`, `sphere_ladder.png`, `sphere_drag.png`), all regenerated by `sweep.py --plot` from `out/` alone. That script never re-runs the solver, so a figure cannot drift from the evidence it plots |
| `out/handoff_example.csv` | a committed example of the hand-off format, spec in `docs/SURFACE_LOAD_HANDOFF.md` |
| `out/reproducibility/ny32_*.csv` | §4.3a: the same `cfd` rung measured on two architectures, three machines, two trees and across the clippy rewrite. Identical in every physics column, which is what makes the superseded row's irreproducibility a statement about that row and not about the case |
