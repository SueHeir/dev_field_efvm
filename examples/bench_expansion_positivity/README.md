# bench_expansion_positivity — does the reconstruction survive a strong expansion?

**Evidence tier: Analytical.** The reference is the closed-form centred
(Prandtl–Meyer) expansion in [`exact.rs`](exact.rs); every relation in it is one
numbered equation of J. D. Anderson, Jr., *Modern Compressible Flow: With
Historical Perspective*, 3rd ed., McGraw-Hill, 2003 — §4.14 Eqs. (4.44)/(4.45)
for `ν` and `ν(M₂) = ν(M₁) + θ`, Eq. (4.1) for the Mach angle, §3.3
Eqs. (3.28)/(3.30)/(3.31) for the isentropic ratios. Nothing is fitted and
nothing is correlated. The comparison is **pointwise in the field** over a
measurement annulus, not between two uniform states.

## Why this benchmark exists

[`bench_prandtl_meyer`](../bench_prandtl_meyer/README.md) **withheld** its
strongest point. `M₁ = 5` turned through `20°` — a centred fan across which `p`
falls by 23.9× and `ρ` by 9.7× over 24.6° of turn — goes **non-physical** under
the scheme that benchmark declared in advance (HLLC + MUSCL(monotonized-central)
+ TVD-RK3, CFL 0.4) after 462 RK3 steps, on `aarch64-apple-darwin` and
`x86_64-unknown-linux-gnu` alike. It also ran the two diagnostics that localise
the cause: **halving the Courant number does not cure it** (it dies 3.3× later
in step count), and **minmod does**. So the defect is in the reconstruction, not
in the time integration.

That benchmark did the right thing with it: it recorded a WITHHELD point with a
diagnosis and refused to widen a band or substitute the surviving limiter. What
it could not do is fix it — and it is the first hard robustness defect on the
road to plume–surface interaction, where expansions this strong are the normal
case rather than the extreme one.

This benchmark is the gate for the fix. It is **not** a re-run of
`bench_prandtl_meyer`: it shares no file with it, measures a different quantity
(survival and L1, not per-ray accuracy and characteristic angles), and sweeps a
ladder that benchmark does not have.

## What is being gated

Three candidate fixes were added to `crates/cfd_solver` as **selectable
reconstruction options** (`cfd_solver::reconstruct`). They were off by default when this
record was made; the clip is now on by default:

| option | what it changes | why it should help |
|---|---|---|
| `primitive` | limit and extrapolate `(ρ, u, v, w, p, T)` instead of `(ρ, ρu, ρv, ρw, ρe)` | `p` is reconstructed *directly* and linearly, so the cancellation below cannot occur |
| `characteristic` | project the one-sided primitive differences onto the local acoustic/entropy/shear eigenvectors, limit there, project back | stops one wave's slope being clipped by another's, the classic cure for overshoot where waves overlap |
| `*_clip` | a per-cell scalar slope scale `θ ∈ [0,1]` such that **every** face state the cell reconstructs keeps ≥ 10 % of the cell's own `ρ` and `p` | a guarantee, not a heuristic; composes with any of the three variable sets |

The clip is built on the existing
[`crates/cfd_solver/src/positivity.rs`](../../crates/cfd_solver/src/positivity.rs),
next to the tripwire, deliberately: **the predicate a clip enforces and the
predicate the tripwire reports on must be the same predicate**, or a run can be
clipped and still trip.

The matrix is `{conserved, primitive, characteristic} × {clip off, clip on}` —
six options — and `conserved` with the clip off **was the default scheme then**, so
it is the baseline rather than a seventh thing to explain.

### The mechanism, stated before the sweep ran

Conserved-variable componentwise limiting constrains `ρ`, `m` and `ρe`. It does
**not** constrain

```
p = (γ−1) · (ρe − ½|m|²/ρ)
```

a difference of two independently-limited quantities divided by a third. In a
hypersonic expansion the thermal part of `ρe` is a small and shrinking fraction
of the kinetic part — at the cell this benchmark records, `M = 10.73` and only
**3.0 %** of the total energy is thermal — so a face extrapolation that moves
`ρe` and `|m|²/2ρ` by a few percent each, in opposite directions, moves `p` by
order 100 %. The prediction is therefore specific: **the failure is a negative
*pressure* at positive density**, not a negative density.

That is exactly what was measured, and it is gate G1b.

## The ladder

Seven points, swept in two directions **through** the recorded failure strength.
`p₁/p₂` is the exact expansion strength from `exact.rs`, and the ladder's claim
to bracket the failure point is itself a unit test
(`the_sweep_ladder_brackets_the_recorded_failure`).

| point | `M₁` | `θ` | exact `p₁/p₂` | exact `ρ₁/ρ₂` | exact `M₂` | relative to the withheld point |
|---|---|---|---|---|---|---|
| `w2_m5_t10` | 5 | 10° | 4.02 | 2.70 | 6.30 | weaker — `bench_prandtl_meyer` **PASSES** this |
| `w1_m3_t20` | 3 | 20° | 6.26 | 3.71 | 4.32 | weaker — `bench_prandtl_meyer` **PASSES** this |
| `w3_m5_t15` | 5 | 15° | 9.24 | 4.89 | 7.18 | weaker, but 2.3× the strongest passing point |
| **`f_m5_t20`** | **5** | **20°** | **23.94** | **9.66** | **8.33** | **the recorded failure point** |
| `p1_m5_t25` | 5 | 25° | 72.83 | 21.39 | 9.86 | past it |
| `p2_m5_t30` | 5 | 30° | 276.41 | 55.46 | 12.02 | well past it |
| `p3_m8_t20` | 8 | 20° | 372.60 | 68.64 | 19.22 | past it in the **other** direction (higher `M₁`) |

`n_x = 96`, `CFL = 0.4`, monotonized-central, 3 domain flow-throughs, 240 s
wall-clock cap per run. Resolution and budget are discussed under *where this
test is weak*; the limiter is MC and not minmod because running the fixes under
the limiter that already survives would be testing them against a case that
works.

## What is measured, per (point, option)

1. **Does the run complete** its flow-through budget — `stop_reason`. A run that
   hits the wall-clock cap is `INCOMPLETE`, which is **not** a positivity pass.
2. **If not, the first offending step, cell and state.** Two scans run every
   completed step, both from `cfd_solver`:
   * `PositivityScan` over **cell** states — the same predicate
     `bench_prandtl_meyer`'s harness used, so a failure here is the *same*
     failure;
   * `scan_face_positivity` over **reconstructed face** states — the event
     itself, one reconstruction earlier, **with the stencil attached**.
3. **The L1 error against the exact solution**, as
   `Σ|q − q_exact| / Σ|q_exact|` over the annulus `0.35 ≤ r/Lx ≤ 0.75` with the
   first two wall rows skipped, for `p`, `ρ` and `M`, plus `max|Δs/c_v|` (the
   exact fan is isentropic, so the exact value of that is zero). **This is why a
   fix cannot win by destroying the answer.** An L1 over a non-physical field is
   recorded as `null` with the reason, not as a large number.

### The face scan is the diagnostic the withheld point could not have

`bench_prandtl_meyer` checks cell `ρ` after each completed step. By then the bad
face state is three RK stages in the past and the stencil that produced it has
been overwritten — which is the same argument `positivity.rs` already makes
about end-of-run checks, one level down. Scanning the reconstruction instead
caught the measured failure at **step 399**, with the cell scan not seeing
anything until **step 462**: 63 steps, and one usable stencil, earlier.

## Bands, fixed before the matrix ran

In [`sweep.py`](sweep.py) as module-level constants, which
[`bench.toml`](bench.toml) reads by AST rather than by retyping.

| id | gate | band |
|---|---|---|
| **G0** | every (point, option) ran | 42 of 42 result files |
| **G1** | the baseline **reproduces** the withheld defect at `f_m5_t20` | `stop_reason = nonphysical` |
| **G1b** | and the mechanism is **negative pressure at positive density** | `ρ_face > 0` **and** `p_face ≤ 0` |
| **G2** | every clip-enabled option completes with **zero** positivity violations, at `f_m5_t20` and the three weaker points | `stop_reason = max_flow_through`, no cell and no face violation |
| **G3** | at the two points `bench_prandtl_meyer` already passes, **every** option completes | `stop_reason = max_flow_through` |
| **G3b** | ... and costs no more than `BAND_L1_COST_FACTOR` of the baseline's own `L1(p)` there | **1.5×** |
| **G4** | the baseline's own `L1(p)` at the weakest point, anchoring G3b absolutely | **≤ 5.0e-2** |
| **G5** | spurious entropy at those two points | `max\|Δs/c_v\| ≤ 0.25` |
| **G6** | everything else in the matrix | **recorded, not gated** |

**Why G2 stops at the recorded failure strength, stated in advance.** The clip
bounds the *reconstruction*. It does **not** make the scheme
positivity-preserving in the Zhang–Shu sense, which additionally requires a
limiter on the *updated* cell average and a CFL restriction tied to the
quadrature. Gating the three stronger points would be claiming a theorem this
code does not have. They are run and recorded.

## Unit-test half of the gate

The field sweep answers "does it survive a march". The unit tests in
`crates/cfd_solver/src/reconstruct.rs` answer "does it fix *this* state", on the
**measured** failing stencil — the cell and its six axis-neighbour means printed
by this benchmark at full `f64` precision and also committed under
`face_violation.stencil` in `results/f_m5_t20__conserved.json`:

| test | what it establishes |
|---|---|
| `the_recorded_failing_cell_is_itself_physical` | the cell and every neighbour mean are physical, so a bad face state is a reconstruction defect and not a bad input: `M = 10.73`, 3.0 % thermal energy |
| `the_unlimited_reconstruction_fails_on_the_recorded_stencil` | conserved variables without the clip give `ρ_face = 0.1469 > 0` and `p_face = −6.193 < 0`, to the digits the benchmark printed |
| `minmod_survives_the_recorded_stencil...` | the sibling's controlled two-way diagnosis, reproduced as arithmetic on one stencil instead of a 9612-step march |
| `every_option_keeps_the_recorded_stencil_positive` | the five other options keep **all six** face states positive at the same MC limiter |
| `the_clip_holds_its_stated_floors_on_the_recorded_stencil` | the clip's guarantee is quantitative, at floors from 1 % to 50 % |
| `the_clip_actually_binds_on_the_recorded_stencil` | non-vacuity: `0 < θ < 1`, so the previous test is not passing on a clip that does nothing |
| `a_linear_field_is_reconstructed_exactly_by_every_option` | **the limiter is unchanged on a smooth field**: a field exactly linear in its own reconstruction variables is reproduced to 1e-12 relative, and `θ = 1` |
| `the_limiter_does_not_clip_a_smooth_non_extremal_field` | second form: on a smooth sinusoid away from extrema, MC returns the full central difference in every basis and the clip never binds |
| `the_clip_is_bitwise_inert_when_disabled` | `enabled = false` is bit-identical to no clip |
| `conserved_mode_reproduces_the_legacy_rhs_bitwise` | **the generalised path in conserved mode IS the legacy path** — bitwise over 20 RK3 steps of a transverse-varying Sod tube that the limiter clips in |

## What the default is now

`ReconstructionConfig::default()` is conserved variables with the clip on, the `conserved_clip` column here.
`ReconstructionConfig::unlimited()` is the `conserved` column: it registers `compute_slopes_system` and
`muscl_flux_system`, which the generalised path reproduces **bitwise** (the test above). Where the clip does not
act, the two give the same bits.

The default covers `MusclPlugin` and `AxisymFluxPlugin`. It does not reach code that computes its own slopes:
`bench_underexpanded_jet`, the two duct cases of the carbuncle benchmarks, and second-order plugins that other
crates define for their own equations, such as porous flow.

`bench_prandtl_meyer`, `bench_riemann_suite` and `bench_carbuncle` were **not
edited** — they are owned by concurrent work. They were re-run *read-only* under
the new options through a single documented escape hatch,
`CFD_RECONSTRUCTION` / `CFD_POSITIVITY_CLIP`, read in exactly one place
(`add_muscl_systems`) and only when set, which prints a banner to stderr so an
overridden run identifies itself in its own log. No committed script, no CI
invocation and no result file in this repo sets either variable, and
`env_override_is_the_identity_when_unset` pins that unset is the identity.

## The same options on a bow shock

`crossrun.sh cb` runs the four second-order HLLC cylinder cases of `bench_carbuncle` under
each option, with that benchmark's free-slip wall. `crossrun.sh cb-no-slip` repeats them with
the no-slip wall it had before. Both were run on 2026-12-27. Each entry gives the
verdict of `bench_carbuncle`, `N` (limit 0.02) and `P` in cells (limit 1).

Free-slip wall:

| option | M 10, 20 cells | M 10, 40 cells | M 20, 20 cells | M 20, 40 cells |
|---|---|---|---|---|
| `conserved` | non-physical by step 500 | non-physical by step 750 | non-physical by step 50 | non-physical by step 50 |
| `primitive` | PASS, 0.0000, 0.73 | **FAIL**, 0.0670, 1.80 | PASS, 0.0000, -0.10 | **FAIL**, 0.0499, 2.95 |
| `characteristic` | PASS, 0.0000, 0.53 | PASS, 0.0066, 0.52 | **FAIL**, 0.0321, 0.75 | **FAIL**, 0.0228, 0.41 |
| `conserved_clip` | PASS, 0.0000, 0.53 | PASS, 0.0000, 0.67 | PASS, 0.0000, -0.19 | PASS, 0.0007, 0.55 |

No-slip wall:

| option | M 10, 20 cells | M 10, 40 cells | M 20, 20 cells | M 20, 40 cells |
|---|---|---|---|---|
| `conserved` | non-physical by step 50 | non-physical by step 50 | non-physical by step 50 | non-physical by step 50 |
| `primitive` | PASS, 0.0000, 0.09 | PASS, 0.0022, 0.81 | PASS, 0.0167, 0.45 | **FAIL**, 0.0020, 1.41 |
| `characteristic` | PASS, 0.0000, 0.07 | PASS, 0.0073, 0.63 | PASS, 0.0073, -0.10 | PASS, 0.0000, 0.42 |
| `conserved_clip` | PASS, 0.0000, -0.19 | **FAIL**, 0.0354, 0.73 | **FAIL**, 0.0382, 0.22 | PASS, 0.0135, 0.70 |

- **Every option but `conserved` stays physical, with either wall.** So the failure of
  `conserved` on the cylinder comes from the reconstruction, not from the wall.
- **Staying physical is not enough to pass.** With free slip `conserved_clip` passes all four
  cases, and `primitive` and `characteristic` two each. With no slip it was 2, 3 and 4 of 4.
- Adding the clip to `primitive` or `characteristic` changes nothing here.
- Most of these runs do not settle (the residual falls by only 0.7 to 7 orders), so do not
  rank the options by these verdicts.

All 48 runs are in [`cylinder_options.csv`](cylinder_options.csv).

## How to run it

```bash
cargo build --release --example bench_expansion_positivity

# the whole 42-run matrix, 6 at a time
./examples/bench_expansion_positivity/run_cases.sh -j 6

# one point, one option
target/release/examples/bench_expansion_positivity --label f_m5_t20 --option primitive \
    --mach 5 --theta-deg 20 --nx 96 --max-ft 3 --max-secs 240 \
    --out examples/bench_expansion_positivity/results

# pin the exact solution (its own tests, < 1 s), then the unit tests of the fix
cargo test --example bench_expansion_positivity
cargo test -p field_efvm_solver --lib

# judge against the bands, and regenerate the committed plots
python3 examples/bench_expansion_positivity/sweep.py --judge-only   # stdlib only
$BENCH_PYTHON examples/bench_expansion_positivity/sweep.py          # + plots
```

A single run's exit code is its own verdict (2 = went non-physical), so the
matrix is usable from a shell loop without parsing JSON. `run_cases.sh`
deliberately does **not** aggregate those codes: a non-zero exit for the
baseline at `f_m5_t20` is the *expected* result and the whole point.

## Results

See [RESULTS.md](RESULTS.md) for the full ledger, and `plots/survival.png` /
`plots/l1_error.png`.

## Where this test is weak

Stated plainly, in the DIRT house style.

0. **`n_x = 96`, where the sibling benchmark uses 192.** This is a 6 × 7 matrix
   with a wall-clock budget, and the questions it asks — does the scheme stay
   physical, and what does a fix cost — are the resolution-insensitive ones. But
   the consequence is real: the L1 numbers here are **not** comparable to
   `bench_prandtl_meyer`'s per-ray percentages, and this benchmark makes **no
   grid-convergence claim at all**. A refinement ladder under each option is the
   obvious next thing and is a proposed follow-up.
1. **Survival is not accuracy, and the gated accuracy band is weak.** G3b gates
   the *cost* of a fix at the two points that already work; it does not gate the
   accuracy of any fix at `f_m5_t20`, because there is no committed reference
   value for a point nothing passed before. So "the fix survives the failure
   point" is proved and "the fix is *accurate* at the failure point" is only
   reported. The L1 numbers at `f_m5_t20` and beyond are the evidence a reviewer
   has, and they are in RESULTS.md.
2. **The clip's guarantee is about the reconstruction, not the scheme.** Stated
   above as the reason G2 stops where it does, and worth repeating: this is not
   a positivity-preserving scheme. A run can still be driven non-physical by the
   *update* with every face state it ever saw inside the physical range.
3. **One stencil is one stencil.** The unit tests pin the fix on the state that
   was actually recorded failing, which is far better than a constructed one —
   but it is a single cell at a single step of a single case. The field sweep is
   what generalises it, and the field sweep is seven points at one resolution.
4. **The corner is a genuine singularity and the solver sits on it.** Same
   limitation as the sibling benchmark: the origin is where a Dirichlet inflow
   meets a slip wall and the exact solution has unbounded gradients. No mesh
   resolves it; refinement makes the cell smaller and the gradient inside it
   larger. Everything is measured at `r ≥ 0.35 Lx` for that reason, and nothing
   here claims the solver drives this problem to machine-zero residual.
5. **No residual/steady-state criterion.** Runs stop on flow-throughs, not on a
   converged residual, so a point that "completes" has survived 3 flow-throughs
   and nothing more is claimed about it. The sibling benchmark owns the
   steady-state question; mixing the two would have made a robustness gate
   depend on a convergence criterion that the withheld point itself fails.
6. **`exact.rs` duplicates maths that already exists in the repo.**
   `bench_prandtl_meyer/pm.rs` holds the same closed form. Depending on a file
   in a directory a concurrent goal owns would make this gate break when that
   directory is reorganised, so the duplication is deliberate — and the two
   copies are pinned *against each other*, digit for digit, through that
   benchmark's committed `m5_t20.json` exact block
   (`agrees_with_the_sibling_benchmarks_committed_exact_block`). The right home
   for it is a crate, and a `PROMOTE:` follow-up says so.
7. **Three of the seven points are not gated.** By design, and stated before the
   run — see G2's note. The honest reading of the three stronger points is
   "recorded, so a later improvement has something to beat", not "passed".
