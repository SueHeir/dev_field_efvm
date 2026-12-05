# bench_oblique_shock — STATUS

Written **before the first build of this attempt** (2026-12-05), and updated in place as
each stage lands, so that a silent death leaves the state of the attempt on disk rather
than nothing. Three previous attempts at this gate
(`cfd-efvm-oblique-shock-wedge`, `-retry`, `-retry2`) ended with no status line.

## What this attempt is

Goal `cfd-efvm-oblique-shock-one-point`: the fourth and **deliberately smallest**
decomposition. Exactly **one** gated case, one coarse grid, one fixed step budget:

| | |
|---|---|
| case | `onepoint_m3_t20_n64` |
| M₁ | 3 |
| θ (wedge half-angle) | 20° |
| grid | n_x = 64 (one coarse resolution, unrefined) |
| step budget | **fixed, 8000 RK3 steps** — no residual-target search, no bisection |
| gated quantities | β from the density gradient; p₂/p₁, ρ₂/ρ₁, M₂ behind the shock |
| reference | exact θ–β–M + post-shock relations from Anderson, *Hypersonic and High-Temperature Gas Dynamics*, **2nd ed.**, AIAA, **2006** (DOI 10.2514/4.861956), §2.2, by equation number — Eqs. (2.16), (2.1), (2.3), (2.6)/(2.8); see README §3 |
| evidence tier | Analytical |

Explicitly **out of scope** for this attempt, and deliberately deleted from the
code inherited from `-retry2`: the Mach–θ matrix, the grid ladder, the
near-detachment point, the residual-convergence stopping test, and the
wall-clock cap.

If the fixed budget does not reach a steady shock, the residual history, the
measured β drift and "not converged in N steps" **is** the deliverable.

## Stage log

Checked only once the stage has actually happened. Anything still unchecked when
this file is read is, by construction, what did not happen.

- [x] **S0** STATUS.md written, before any build of this attempt.
- [x] **S1** inherited `-retry2` code fast-forwarded onto this branch (commit `3d5769c`).
- [x] **S2** reduced to one case; matrix / ladder / residual-search machinery deleted.
- [x] **S3** bands and relations fixed in README.md §3 and §5, with Anderson2006
      equation numbers, and committed (`0808878`) **before** the run.
- [x] **S4** release build + 12 unit tests on mini-1 / mini-2 via `mac-run`.
- [x] **S5** the one case run on mini-1; per-case JSON written the moment the run ended.
- [x] **S6** `sweep.py` regenerated `plots/validation.png` and `RESULTS.md`: 8/8 bands PASS.
- [x] **S7** committed and pushed.

## Outcome

**PASS — 8/8 bands, one gated case.** M₁ = 3, θ = 20°, n_x = 64, 8000 fixed RK3
steps, 7.9 s wall on mini-1.

| | measured | exact (Anderson2006) | error |
|---|---|---|---|
| β | 37.7864° | 37.7636° (Eq. 2.16) | **+0.0228°** |
| p₂/p₁ | 3.77150 | 3.77126 (Eq. 2.1) | +0.006 % |
| ρ₂/ρ₁ | 2.41898 | 2.41807 (Eq. 2.3) | +0.038 % |
| M₂ | 1.99470 | 1.99413 (Eqs. 2.6/2.8) | +0.029 % |

**The shock did steady inside the fixed budget**, so the "not converged in N
steps" branch of the goal did not fire. β moved by 1.49e-05° over the last
quarter of the run — four orders below the 0.175° spread of the extraction
itself. The density residual separately floored at 2.633e-04 of its first-step
value at step 1836 and never reached a 1e-4 drop, which is reported and
deliberately not gated: the run had no residual target.

Two things worth carrying forward:

* **The honest bar on β is 0.175°, not 0.0228°** — the detector's own spread
  over its settings exceeds the error being quoted. Said in RESULTS.md and
  README §6.3, and it is why band B1 was sized to the detector.
* **Δβ = +0.0228° reproduces `-retry2`'s `grid_n64` to four decimals** (+0.0228°),
  and the residual floor reproduces to 2.633e-04 at step 1836, on a different
  stopping rule and a 19× shorter run. The third attempt's numbers were real;
  only its report was missing.

See [RESULTS.md](RESULTS.md) for the full table and [README.md](README.md) §6
for what this does **not** show — above all that one unrefined grid supports no
grid-convergence claim whatsoever.

## S8 — independent re-check of the landed result (2026-12-05)

The run above landed before its attempt reported. Everything in it was then
re-checked from scratch rather than taken on trust:

* **The case was re-run end to end on mini-1** (`mac-run`, release) into a
  scratch directory and compared field-by-field with the committed JSON:
  **1241 of 1242 values are bit-identical**; the only difference is
  `run.wall_secs` (7.938 s vs 7.911 s). The march is deterministic and the
  committed numbers are the ones the binary produces.
* **Unit tests: 12 passed, 0 failed** on mini-1 (`cargo test --release --bin
  bench_oblique_shock`), including the independent conservation-law solve and
  the two-route M₂ agreement — and 12 passed, 0 failed again on
  elizabeth-hpc (Linux x86_64), so none of the tolerances is aarch64-specific.
* **The six exact values were recomputed independently** (a separate
  implementation of Eq. (2.16) plus the normal-shock relations, outside this
  repo) and agree with `exact` in the JSON to all ten published digits:
  β 37.7636341484°, M_{n,1} 1.8372162474, p₂/p₁ 3.7712574631,
  ρ₂/ρ₁ 2.4180659314, T₂/T₁ 1.5596173016, M₂ 1.9941316656, θ_max 34.073440°.
* **The Eq. (2.8) cot-versus-cos reading was checked against the local text**
  of `scidb_10.2514_4.861956.pdf`: the extracted layer does render Eq. (2.8)
  with `cos b`, and the very next line, Eq. (2.9), which is Eq. (2.8)'s own
  large-M₁ reduction, renders `cot b`. Eqs. (2.1), (2.3), (2.6) and (2.16) and
  the unnumbered T₂/T₁ line in the (2.5) group all read as README §3 states.
* **`sweep.py` was re-run from the committed JSON**: it regenerated an
  identical `RESULTS.md` and a byte-identical `plots/validation.png`, and
  exited 0 with 8/8 bands.

One correction was made in the process: the reference row of the table above
named the wrong Anderson book (*Modern Compressible Flow* / *Fundamentals of
Aerodynamics*). The gate always used *Hypersonic and High-Temperature Gas
Dynamics*, 2nd ed., 2006, as README §3, the manifest and `oblique.rs` say; only
this one line was wrong, and it is now fixed.

## S9 — merged onto the main that moved under us, and re-checked there (2026-12-05)

`origin/main` advanced six commits while this attempt ran (`cfd-efvm-stokes-first-problem`
and `cfd-efvm-mpi-comm-test-thread-safety`), and `bench_stokes_first` appends to the
same two shared registry files this gate does. Rather than leave two registry
conflicts for the merge, `origin/main` was merged into this branch here and both
conflicts resolved by **keeping both entries**, the one already on main first:

* `examples/VALIDATION.md` — `bench_stokes_first` row, then `bench_oblique_shock` row.
* `validation/manifest.toml` — the `[[validation]]` header above the conflict belongs
  to `stokes_first`; `bench_oblique_shock` gets its own new header after it. The
  merged manifest parses, with 17 `[[validation]]` blocks and both ids present.

No other benchmark's text was reordered, reformatted or edited.

The whole result was then re-verified **on the merged tree**, not on the
pre-merge one:

* **The one case was re-run end to end on mini-1** (`mac-run`, release, merged
  tree) into `results_recheck/` and compared field by field with the committed
  JSON: **1241 of 1242 leaf values are identical**; the only difference is
  `run.wall_secs` (7.938 s committed vs 9.549 s on the re-run, a busy Mac). The
  physics output is unchanged by the merge.
* **`cargo build --release --workspace` succeeds on the merged tree** (mini-1),
  including main's new `cfd_test_harness` crate; the only warnings are two
  pre-existing unused-dependency warnings in `crates/test_cfd/Cargo.toml` that
  came in with main.
* **Unit tests: 12 passed, 0 failed** on mini-1 against the merged tree
  (`cargo test --release --bin bench_oblique_shock`).
* **`sweep.py` re-run from the committed JSON** regenerated a byte-identical
  `RESULTS.md` and exited 0 with **8/8 bands PASS**.

One inconsistency was found in main and deliberately **not** fixed here, because
it is another benchmark's entry: `examples/make_validation_plots.py` regenerates
the whole `examples/VALIDATION.md` index from a hard-coded row list, and
`bench_stokes_first` added its row to `VALIDATION.md` only, not to the generator.
Running the generator on today's main therefore drops that row. Reported as a
FOLLOWUP rather than edited, per the shared-file rule.

### S9a — and again, twenty minutes later

`origin/main` advanced a second time during S9 (`cfd-efvm-freestream-conservation-mpi-verification`,
eight commits) and was merged again. That merge was **clean**: the new benchmark
appends to the `[[verification]]` section of `validation/manifest.toml` and to
`examples/VERIFICATION.md`, neither of which this gate touches, so there was
nothing to resolve. The merged manifest still parses with 17 `[[validation]]`
blocks and `bench_oblique_shock` last; `sweep.py` still exits 0 at 8/8 bands.
The merge changed no crate code and no dependency — only `Cargo.toml` gained
another `[[bin]]` — so the mini-1 workspace build and the 12/12 unit tests
recorded above still cover the tree as it stands.

`main` is merged on roughly a twenty-minute cadence by the other agents in this
track, so this branch will be behind again by the time it is reviewed. That is
expected; what matters is that the two registry files it edits were reconciled
by hand once, and that both reconciliations keep every other benchmark's entry
byte-identical.

---

# Attempt 5 — `cfd-efvm-oblique-shock-mach-theta-matrix` (2026-12-05)

Written **before the first build of this attempt**, as the rule above requires,
and updated in place as each stage lands.

## What this attempt is

The next rung on the gate that `cfd-efvm-oblique-shock-one-point` landed as one
point (PR #31). It **adds no physics and changes no band**. B1–B8 are exactly
the bands of §5 of the README, applied unchanged to every new case; the solver,
the reference relations and the β extraction are the landed ones.

What it adds is *coverage*, sized in advance:

| | |
|---|---|
| Mach–θ matrix | M₁ ∈ {2, 3, 5} × θ ∈ {10, 20}°, **one** resolution (n_x = 64) — 6 cases |
| grid ladder | **four** levels, n_x ∈ {64, 96, 128, 192}, on the already-gated point (M=3, θ=20°) **only** |
| near-detachment | **exactly one** point: M = 3, θ = 33.39° = 0.98 θ_max. Reported honestly as its own entry — a FAIL, or "not converged in N steps" with the residual history published, **is** the deliverable there. No band is widened for it, and it is excluded from no total. |
| stopping rule | still a fixed RK3 step budget, plus a **hard per-case wall-clock cap** that sets `stop_reason = wall_clock_cap` (B8 then fails, by design) |
| references | Anderson2006 2nd ed. by equation number, as before — Eqs. (2.16), (2.1), (2.3), (2.6)/(2.8). Nothing from `benchmarks.csv`, nothing from memory. |

## The budget, measured before launching anything

`size_cases.py` derives every case's step count and wall-clock cap from the
landed JSON and writes `cases.tsv`. Nothing downstream picks a budget.

* Settling time: every case gets **the same 20.5918 streamwise flow-throughs**
  the landed run recorded (`run.flow_throughs`) — the budget over whose last
  quarter β moved 1.49e-05°.
* Converted to steps through the solver's own CFL rule,
  `dt = CFL·dx / (V₁(cos θ + sin θ) + 3a₁)`, which is **checked against the
  landed run and predicts its 8000 steps to better than one step** and its
  `sim_time` to 1e-4 relative. That check is an assert in `size_cases.py`.
* Cost: 5.742e-07 s per cell-step, from the landed `wall_secs` on
  Elizabeths-Mac-Mini. Predicted total for all 11 cases: **384 s serial**
  (6.4 min). Caps are 8× the prediction, floor 60 s.

| group | cases | steps | predicted |
|---|---|---|---|
| matrix (n_x = 64) | 6 | 5883 – 9754 | 61 s |
| ladder (M=3, θ=20°) | 4 | 8000 – 24000 | 308 s |
| near-detachment | 1 | 9413 | 15 s |

## Hosts

`mac-run --status` at the start of this attempt:

```text
mini-1   BAD   active=-/4 cargo -V failed/hung: timeout
mini-2   OK    active=4/4
```

**mini-1 is still wedged** — the `_dyld_start` launcher failure recorded in the
mac-fleet skill for 2026-12-04, now several sessions old. So the split across
two Macs this goal asks for is **not available**: everything runs on **mini-2**,
said here rather than quietly halving the matrix. Build once on mini-2, then
every case with `--no-sync` against that one build.

## Stage log

Checked only once the stage has actually happened. Anything still unchecked when
this file is read is, by construction, what did not happen.

- [x] **T0** STATUS written, case table sized from the landed JSON, before any build.
- [x] **T1** `--max-secs` wall-clock cap + `wall_clock_cap` stop reason added to `main.rs`.
- [x] **T2** release build + unit tests on mini-2.
- [x] **T3** matrix (6 cases) run; one JSON written the moment each case ends.
- [x] **T4** ladder (4 cases) run.
- [x] **T5** near-detachment case run.
- [x] **T6** `sweep.py` regenerated RESULTS.md + plots over all cases.
- [x] **T7** README STATUS, VALIDATION.md row updated; committed and pushed.

## Outcome — attempt 5

**GATE PASS: 10/10 gated cases, 8/8 bands each.** 6-case Mach–θ matrix at
n_x = 64 + a 4-level grid ladder (n_x = 64, 96, 128, 192) at M₁ = 3, θ = 20°.
The near-detachment probe at θ/θ_max = 0.98 **also passed 8/8** and stays a
probe, per the declaration in README §5.1 written before it ran.

All eleven cases ran on **mini-2 only** — mini-1 was `BAD` at the start and
still is (`_dyld_start` launcher wedge, several sessions old), so the two-Mac
split this goal asked for was unavailable. Said here rather than the matrix
being quietly halved. 11 cases, 0 failures, no case hit its wall-clock cap,
every `stop_reason` is `fixed_step_budget`. Predicted 384 s serial; actual
626 s across three concurrent jobs on one Mac.

### The three things the verdicts do not say

Published in RESULTS.md §1.1 and §2.1, computed from the JSONs by
`sweep.py:credibility()`, **and none of them moved a band**:

1. **At M₁ = 5 band B1 is inside the detector's own noise.** The β extraction
   spans 1.012° (θ = 10°) and 1.064° (θ = 20°) over its settings — 4× the 0.25°
   band. `matrix_m5_t20_n64` is the worst gated case and clears B1 by 8 %. The
   cause is mechanical: `main.rs` clamps the domain at a 24-row floor, and at
   M₁ = 5 the wave is shallow enough that both cases hit it. A B1 PASS there
   does not establish β to 0.25°.
2. **The ladder's β slope is not an order of accuracy.** |Δβ| falls 0.0228° →
   0.0007° over n_x 64 → 192, apparent p = 2.99 — but 0 of 4 levels have |Δβ|
   above that level's own detector spread, and the spread is itself falling at
   p = 3.88. The usable convergence result is the post-shock jumps (area
   averages, no detector sensitivity): p = 1.33 / 1.93 / 1.71, between 1 and 2,
   which is what a captured-shock-dominated error on MUSCL + TVD-RK3 should
   give. Reported, not gated.
3. **The residual floor gets 13.5× *worse* with refinement** (2.63e-04 at
   n_x = 64 against 3.56e-03 at n_x = 192). That is the leading-edge corner
   singularity measured directly — it has no length scale, so refining puts the
   same unresolved feature in smaller cells. It also vindicates the one-point
   attempt's refusal of a residual-target stopping rule: the target the coarsest
   level reaches, the finest cannot.

On the probe: it passes, but its β was still **rising monotonically** at the
budget's end, its residual minimum is on the very last step, and the wave took
56 % of the budget to first enter B1. It is called settled only because its
drift is 2.3× below its own 0.108° spread — not the sense in which the gated
cases are settled. Budget not extended.

### Continuity

`ladder_m3_t20_n064` re-ran the landed one-point case's exact parameters;
measured β differs from the committed landed value by **0.000e+00°**, so the
`--max-secs` backstop added here changed no physics. Unit tests 12/12 and
`cargo build --release --workspace` both green on mini-2 against the final tree.

### One thing this attempt could NOT do

`python3 tools/registry.py index`, which generates `examples/VALIDATION.md`,
**does not run on `main`** — it exits fatal on two *other* benchmarks:
`examples/bench_prandtl_meyer/` has no `bench.toml` fragment at all, and
`examples/bench_stokes_first/bench.toml` quotes the literal `"70 of 71"` from a
README that now says `"71 of 71"`. Neither is this benchmark's entry, so neither
was touched. This benchmark's fragment **was** rewritten and verified to
generate correctly (in a scratch copy of the tree with throwaway stubs for those
two, never committed), and the generated row was then applied to
`examples/VALIDATION.md` by hand — the only edit to that file, which also drops
a stale duplicate of this benchmark's own row. Both generator blockers are
reported as follow-ups.

### The gate was proven able to go red

A gate that has never been seen to fail is a gate on nothing, so all four
declared failure modes were forced on a scratch copy of this directory (never
committed) and `sweep.py` behaved exactly as §5 and §5.1 say it should:

| forced fault | printed | exit |
|---|---|---|
| a **gated** case's `error.beta_deg` pushed to 0.9° (band 0.25°) | that case FAIL 7/8, failed=B1 | **1** |
| the **probe's** `error.beta_deg` pushed to 0.9° | probe FAIL 7/8, failed=B1, **GATE still PASS** | **0** |
| a gated case's JSON deleted | GATE FAIL, the case listed as NOT RUN / WITHHELD | **1** |
| a gated case's `stop_reason` set to `wall_clock_cap` | that case FAIL 7/8, failed=**B8** | **1** |

The second row is the §5.1 declaration working in both directions: the probe's
verdict is printed and recorded whatever it is, and it moves no exit code. The
fourth is the `--max-secs` backstop working as designed — a capped run fails
B8 rather than passing as if it had run its budget.

### Re-verified on the merged tree, after `main` changed the solver API

`origin/main` moved eight commits under this branch while it ran, including
`SolverConfig::muscl`'s deletion — a change to an API this benchmark's driver
uses. So the merge was not taken on trust:

* `cargo build --release --bin bench_oblique_shock` and
  `cargo test --release --bin bench_oblique_shock` on the **merged** tree:
  build 0, **12 passed, 0 failed**, on mini-2.
* **All eleven cases were re-run end to end on the merged tree** into
  `results_recheck/` and compared leaf-by-leaf with the committed JSONs:
  **17 540 of 17 540 values are identical**, with only `run.wall_secs`,
  `host`, `arch` and `max_secs` excluded from the comparison. The merge moved
  no physics, and the march is deterministic across repeats.
* `sweep.py` regenerates `RESULTS.md`, `results/summary.json` and all four
  plots **byte-identically** from the committed JSONs, exit 0.

`results_recheck/` was deleted afterwards, locally and on the Mac: it is
evidence that the committed numbers reproduce, not a second set of results to
commit.

---

# Attempt 6 — `cfd-efvm-oblique-shock-m5-row-floor` (2026-12-05)

Written **before the first build of this attempt**, as the rule above requires,
and updated in place as each stage lands.

## What this attempt is

Attempt 5 landed a 10-case gate and, in the same breath, published the reason
two of those ten cases do not mean what a PASS looks like
(README §6 weakness 4). This attempt closes **that one defect** and nothing
else.

| | |
|---|---|
| the defect | `main.rs` sized the wall-normal extent as `clamp(1.30·Lx·tan(β−θ), 0.30·Lx, 1.20·Lx)` with `ny = max(round(ly/dx), 24)` and `dy = dx`. At M₁ = 5 the wave is shallow enough that **both** matrix cases land on the 24-row floor. |
| the consequence, measured | the exact shock then climbs only **6.3** and **6.8** cell rows across the β fit window, and the β extraction's own spread over its declared settings is **1.012°** and **1.064°** against band B1's **0.25°**. The instrument error is 4× the band, so the B1 verdict at M₁ = 5 carries no information. |
| the fix | `main.rs` gains a `wave_scaled` mesh rule (now the **default**): no clamp, `dy` untied from `dx`, and `ny` chosen from a **declared** minimum row crossing. Because `ly ∝ slope`, the slope cancels — `rows_crossed = (FIT_HI−FIT_LO)/LY_FACTOR · ny` — so one `ny` delivers the declared count at every (M₁, θ). **32 rows** declared, giving ny = 70 at n_x = 64. |
| scope | **only the M₁ = 5 column is re-run.** M₁ = 2, M₁ = 3, the four ladder rungs and the probe are not touched: `cases.tsv` pins `--mesh-sizing legacy-clamped` on each of them, so their committed JSONs stay reproducible by the code in the tree instead of being silently replaced by a different mesh. |
| bands | **B1 is not changed. No band is changed.** 0.25° stays 0.25°. |
| what *is* new in the judging | README **§5.2**, fixed before the run: where the detector spread exceeds B1, B1 and B5 are recorded **WITHHELD** rather than scored, no β is quoted, and the spread and the row count reached are published in their place. A WITHHELD case is not a FAIL and not a pass. |
| the deliverable | **the honest outcome either way.** If the resize drops the spread below 0.25°, the M₁ = 5 column becomes a real test of β and the numbers are reported. If it does not, M₁ = 5 is recorded WITHHELD with the measured spread and the row count reached, and no β is quoted. Both are a result. |

## Why 32 rows, decided before running anything

Not a guess, and not tuned to an answer. The twelve JSONs attempt 5 left on disk
already contain the calibration — detector spread against rows crossed, over a
4.8× range of resolutions and three Mach numbers:

| rows crossed | 6.3 | 6.8 | 12.0 | 12.3 | 18.5 | 19.4 | 21.6 | 24.6 | 25.3 | 36.9 |
|---|---|---|---|---|---|---|---|---|---|---|
| detector spread (deg) | 1.012 | 1.064 | 0.141 | 0.175 | 0.028 | 0.108 | 0.054 | 0.020 | 0.140 | 0.002 |

The observed envelope at ≥ 24 rows is 0.020°–0.140°, i.e. already inside B1 with
≥ 1.8× of margin; at ≥ 36 rows it is 0.002°. 32 rows sits in the resolved part of
that envelope and costs almost nothing (below). It also puts the shock's
wall-normal advance at **0.84 rows per column** — near one row per column, where
the per-column ridge positions give the least-squares fit a well-conditioned
baseline instead of a near-constant. The legacy M₁ = 5 mesh advanced the shock
**0.17 rows per column**, which is the defect in one number.

This is a calibration of the *instrument* against data already on record, not a
band. If the re-run's spread lands above 0.25° anyway, §5.2 withholds the value;
the row target is not moved afterwards to rescue it.

## The budget, measured before launching anything

`size_cases.py` derives it, as before, and now has two new asserts: its mirror of
**both** mesh rules must reproduce the `(ny, ly, dy)` of **every one of the
twelve committed JSONs exactly**, and its generalised dt model must still
reproduce the landed run's 8000 steps and collapse to the old `dx`-only form on a
square mesh. (The solver's CFL *sums* per-axis speeds — `cfd_solver`'s
`inviscid_lambda`, Langseth & LeVeque Eq. (60) — so once `dy < dx = dz` the old
collapsed form over-predicts `dt` by up to ~2× and would under-fund the run.)

| case | sizing | n_y | rows | steps | cells | predicted | cap |
|---|---|---|---|---|---|---|---|
| `matrix_m5_t10_n64` | `wave_scaled` | 70 | 32.3 | 11003 | 4480 | 28 s | 230 s |
| `matrix_m5_t20_n64` | `wave_scaled` | 70 | 32.3 | 13953 | 4480 | 36 s | 290 s |

Both get **the same 20.5918 streamwise flow-throughs** of settling time every
other case got; the step counts rise only because `dt` falls with `dy`. Every
other row of `cases.tsv` keeps the step count and cap it already had — checked,
not assumed.

## Hosts

`mac-run --status` at the start of this attempt:

```text
mini-1   BAD   active=-/4 cargo -V failed/hung: timeout
mini-2   OK    active=4/4
```

**mini-1 is still wedged** (`_dyld_start` launcher failure, recorded in the
mac-fleet skill for 2026-12-04 and several sessions old), and mini-2 was
saturated at 4/4 slots by other agents at launch. So the two-Mac split is
unavailable again, and the two cases queue behind other work on **mini-2**. Said
here rather than quietly moving the run to elizabeth-hpc, where the timing would
not be comparable with the committed numbers.

## Stage log

Checked only once the stage has actually happened. Anything still unchecked when
this file is read is, by construction, what did not happen.

- [x] **U0** STATUS written, row target calibrated from the committed JSONs, before any build.
- [x] **U1** `wave_scaled` / `legacy_clamped` mesh rules + `dy` threaded through the detector, the fit, the post-shock box and the field dump; `cargo check --release --bin bench_oblique_shock --tests` clean on elizabeth-hpc (job 7664).
- [x] **U2** `size_cases.py` generalised; asserts 12/12 committed meshes and the landed step count; `cases.tsv` regenerated with the per-case `sizing` column, every non-M₅ row's steps and cap unchanged.
- [x] **U3** README §5.2 (the withholding rule) and §6 weakness 4 fixed **before** the run; `sweep.py` implements §5.2 and was exercised against the committed JSONs (it withholds exactly `matrix_m5_t10_n64` and `matrix_m5_t20_n64`, and nothing else).
- [x] **U4** release build + **17 unit tests, 17 passed, 0 failed** on mini-2 — and **17 passed, 0 failed** again on elizabeth-hpc (Linux x86_64, job 7791), so none of the new mesh-rule tolerances is aarch64-specific.
- [x] **U5** `legacy-clamped` regression: `matrix_m3_t20_n64` re-run into `results_recheck/` and compared leaf-by-leaf with its committed JSON — **1239 of 1239 values identical**.
- [x] **U6** the two M₁ = 5 cases re-run under `wave_scaled` on mini-2, one JSON each, no cap hit.
- [x] **U7** `sweep.py` regenerated RESULTS.md, `results/summary.json` and all four plots; exit 0.
- [x] **U8** committed and pushed.

## Outcome — attempt 6

**The resize worked, and by a margin that is not in doubt.** The β extraction
spread at M₁ = 5 fell **below band B1**, so the column is now a test of its own
quantity and nothing is withheld.

| M₁ = 5, n_x = 64 | n_y | rows crossed | rise per column | detector spread | Δβ | fit columns (of 39 in window) |
|---|---|---|---|---|---|---|
| θ = 10°, before | 24 (floor) | 6.3 | 0.17 | 1.0115° | +0.0077° | 31, and one detector setting reported nothing |
| θ = 10°, **after** | 70 | **32.3** | 0.84 | **0.0210°** | −0.0021° | **38 of 38, at all 11 settings** |
| θ = 20°, before | 24 (floor) | 6.8 | 0.17 | 1.0645° | +0.2295° | 32, and one detector setting reported nothing |
| θ = 20°, **after** | 70 | **32.3** | 0.84 | **0.0143°** | −0.0008° | **38 of 38, at all 11 settings** |

* **Spread down 48× and 74×**, to **12× and 17× inside** the 0.25° band. The
  instrument error no longer exceeds the band, which is the single thing this
  goal was about. B1 was not touched.
* **The column-count row is the mechanism, measured.** Before the fix the
  detector rejected 8 and 7 of the 39 columns in the fit window, and its widest
  half-window found too few columns to report at all — because the ridge sat
  2.6 rows off the wall at the window's near end and the detector needs
  `jstar ≥ half_win + 1`. After, every one of the 11 settings fits all 38
  usable columns. That is why the spread collapsed.
* **|Δβ| fell too**, to 0.0021° and 0.0008° (from 0.0077° and 0.2295°), and
  `matrix_m5_t20_n64` went from the worst gated case — 92 % of the band — to the
  best. This is the *less* informative number and is reported as such: both are
  now far below their own detector spread, so the β agreement at M₁ = 5 is
  unresolved-and-excellent rather than measured. The spread is still the error
  bar, published beside the value, as §5.2 and §6 weakness 4 require.
* **GATE: PASS, 10/10 gated cases, 8/8 bands each**, 0 withheld. The probe still
  passes 8/8 and is still a probe. `sweep.py` exits 0.
* **Nothing else moved.** `matrix_m3_t20_n64` was re-run under
  `--mesh-sizing legacy-clamped` and compared leaf-by-leaf with its committed
  JSON: **1239 of 1239 values identical** (only `run.wall_secs`, `host`, `arch`
  and the four new schema-`/3` mesh fields excluded). The `dy` refactor — which
  had to be right, because feeding `dx` twice would have returned `slope·dy/dx`
  on a stretched mesh — moved no physics on a square mesh.
* **Cost.** 27.9 s and 37.0 s on mini-2 against 28 s and 36 s predicted by
  `size_cases.py`'s generalised dt model, so the anisotropic CFL prediction is
  good to ~3 %. Both ended on `fixed_step_budget`; neither came near its
  230 s / 290 s cap. Caps sized at 8× the prediction, as before.
* **One thing worth noting for later.** `matrix_m5_t20_n64` on the new mesh
  drove its density residual to **1.9e-14** of its first-step value at step
  13139 of 13953 — machine level, not the 1e-4-ish limit cycle every
  `legacy_clamped` case in the table sits on. That is a single observation and
  is not gated or explained here; the corner singularity of §6 weakness 3 is
  still there. Worth a look, and named as a follow-up.

### Independent cross-check on a second architecture

The two cases were also run on **elizabeth-hpc (Linux x86_64, job 7751)** from
the same tree, into a scratch directory that was then deleted. β agrees with the
mini-2 (aarch64) result to **3.4e-11°** on `matrix_m5_t10_n64` and **exactly**
on `matrix_m5_t20_n64` and on the `legacy_clamped` regression case; the detector
spreads agree to all six published digits. So the numbers reported here are not
an artefact of one toolchain or one architecture. The host of record for the
committed JSONs is **Elizabeths-Mac-Mini-2**, as `host`/`arch` in each file say.

`results_recheck/` and `results_hpc/` were both deleted afterwards, locally and
on the Mac: they are evidence that the committed numbers reproduce, not a second
set of results to commit.

### The new §5.2 machinery was proven to work in both directions

A withholding rule that has never been seen to fire is as empty as a gate that
has never been seen to fail, so both were forced on a scratch copy of this
directory (never committed):

| forced fault | printed | exit |
|---|---|---|
| a gated case's `error.beta_deg` pushed to 0.9° (band 0.25°) | that case **FAIL**, `failed=B1,B5` | **1** |
| a gated case's `beta_deg_extraction_spread` pushed to 0.9° | that case **WITHHELD 6/6 scored, 2 withheld**; `⊘` in the B1 and B5 cells and in its β and Δβ cells; the headline says "the gate's claim is therefore about 9 cases, not 10" | **0** |

The second row is §5.2 working as declared: no β printed, the spread and the
32.3-row mesh printed in its place, the case counted as neither a pass nor a
fail, and the exit code left as a failure detector. §5.2 also fired for real,
before the re-run: `sweep.py` run against the *pre-fix* JSONs withheld exactly
`matrix_m5_t10_n64` and `matrix_m5_t20_n64` and nothing else — which is the
honest statement of what attempt 5's M₁ = 5 column was worth.

### Hosts, again

Everything ran on **mini-2**. mini-1 was `BAD` throughout (`_dyld_start`
launcher wedge, still unfixed), and mini-2 was saturated at 4/4 slots by other
agents for ~45 minutes before a slot freed, which is most of this attempt's
wall-clock. The two-Mac split this track asks for was not available.

### Re-checked on the merged tree

`origin/main` moved **79 commits** under this attempt (the billig-standoff
second rung, ausm_plus_up, the viscous-drag revalidation and others) and was
merged here rather than left for the reviewer. One conflict, in
`examples/VALIDATION.md`, where this branch's deletion of a stale duplicate
`bench_oblique_shock` row landed at the same place main added
`bench_ausm_plus_up`: resolved by keeping **both** of main's new rows
byte-identical and applying only this branch's own deletion, so the index now
holds exactly one `bench_oblique_shock` row — the regenerated one. No other
benchmark's text was reordered, reformatted or edited. (`bench_stokes_first`
appears three times in the index on main; that is another benchmark's entry and
was deliberately left alone — reported as a follow-up.)

On the merged tree: `cargo check --release --bin bench_oblique_shock --tests`
**succeeds** (elizabeth-hpc, job 7795, exit code read directly and not through a
pipe), `size_cases.py`'s twelve mesh asserts and its landed-step assert still
hold, and `sweep.py` regenerates `RESULTS.md`, `results/summary.json` and all
four plots **byte-identically** with **exit 0**.

### U9 — the whole result re-run from scratch on today's main, by a fresh process

Attempt 6's work landed and pushed, but the process that did it was killed
before it emitted a status line, so the goal came back round. Rather than
assume the pushed branch was good, **everything above was re-derived from
scratch** on a tree merged up to `origin/main` at `b502219`
(`cfd-efvm-sedov-g5-per-step-band`), 17 commits further on than U8. That merge
was **clean** — the sedov and cfl-consistency work touches
`validation/manifest.toml` and `validation/run.sh` in sections this gate does
not, and `examples/VALIDATION.md` did not conflict — so nothing had to be
reconciled by hand this time.

What was actually re-run, not re-read:

* **The M₁ = 5 column was re-run end to end on mini-2** (`mac-run`, release,
  merged tree, `OBLIQUE_OUT=results_recheck`, one JSON per case, each under the
  `--max-secs` cap from `cases.tsv`) and compared **leaf by leaf** against the
  committed JSONs: **1648 of 1648** values identical on `matrix_m5_t10_n64` and
  **2035 of 2035** on `matrix_m5_t20_n64`, excluding only `run.wall_secs`,
  `host` and `arch`. Both ended on `fixed_step_budget`; neither came near its
  230 s / 290 s cap (39.0 s and 40.4 s wall on a mini-2 that was running three
  other agents' jobs, against 27.9 s and 37.0 s committed — the physics output
  is identical, only the wall-clock moved).
* **Release build exit 0 and 17 unit tests, 17 passed, 0 failed** on mini-2
  against the merged tree, including `legacy_rule_starves_the_detector_at_m5`,
  `wave_scaled_delivers_the_declared_row_count`,
  `legacy_rule_reproduces_the_committed_meshes` and
  `fit_recovers_the_slope_on_an_anisotropic_mesh`.
* **`size_cases.py` still reproduces all 12 committed meshes exactly** and
  regenerates a `cases.tsv` identical to the committed one.
* **`sweep.py` regenerates `RESULTS.md`, `results/summary.json` and all four
  PNGs byte-identically** (md5-checked, matplotlib 3.11.0) with **exit 0** and
  **GATE: PASS, 10/10 gated, 0 withheld**.
* **The six exact values of the M₁ = 5 column were recomputed from Eq. (2.16)
  and the normal-shock relations by a separate implementation outside this
  repo** and agree with `exact` in both JSONs to every published digit:
  β 19.3760105162° / 29.8009155292°, M_{n,1} 1.6588308986 / 2.4849391349,
  p₂/p₁ 3.043673275 / 7.037409588, ρ₂/ρ₁ 2.129891148 / 3.315417625,
  T₂/T₁ 1.429027619 / 2.122631410, M₂ 3.999161930 / 3.022151647,
  θ_max 41.117663° for both.
* **The defect itself was re-derived arithmetically**, so the diagnosis is not
  taken on trust either. At M₁ = 5, θ = 10°, `1.30·Lx·tan(β−θ) = 0.2147·Lx`,
  which is **below** the old `0.30·Lx` floor, so `ly` was clamped *up* to
  `0.30·Lx`, `ny = max(round(0.30/0.015625), 24) = 24` hit the floor, `dy = dx`,
  and the wave crossed `0.1651·0.60/0.015625 = 6.34` rows. Under `wave_scaled`,
  `dy = 1.30·0.1651/70 = 3.0665e-3` and the wave crosses
  `(0.85−0.25)/1.30·70 = 32.31` rows — slope-free, as §5.2's derivation claims.
* **Both failure paths were forced again on scratch copies** (never committed),
  because a withholding rule nobody has seen fire is worth nothing: pushing
  `error.beta_deg` to 0.9° printed that case **FAIL 7/8 failed=B1** and exited
  **1**; pushing `beta_deg_extraction_spread` to 0.9° printed
  **WITHHELD 6/6 scored, 2 withheld**, `⊘` in the B1/B5/β/Δβ cells, the
  "claim is therefore about 9 cases, not 10" headline, and exited **0**.

`results_recheck/` and both scratch copies were deleted afterwards: they are
evidence that the committed numbers reproduce, not a second set of results.

**Nothing in the attempt-6 outcome above changed as a result of this re-check.**
The M₁ = 5 detector spread is 0.0210° and 0.0143° against B1's 0.25°, from
32.3 crossed rows at ny = 70 — so the resize did what the goal asked, and the
column is a test of its own quantity. B1 was not touched.

**Hosts.** mini-1 was still `BAD` (`cargo -V` timeout, the `_dyld_start`
launcher wedge, now several days old) and mini-2 was again at 4/4 slots at
launch, so the two-Mac split this track asks for was unavailable for the third
attempt running. Everything ran on mini-2 after a queue wait.

---

# Attempt 7 — `cfd-efvm-oblique-shock-wave-scaled-matrix`, 2026-12-05

**Scope, fixed before anything ran.** Attempt 6 found and fixed a mesh-sizing
defect in its own instrument and then applied the fix to **two of its eleven
cases**, pinning the other nine (including every ladder rung) to the defective
rule via `--mesh-sizing legacy-clamped`. That left the ladder measuring an order
of accuracy on a detector README §6 weakness 2 says in writing it cannot. This
attempt:

| | |
|---|---|
| retire the defect | delete the clamped rule from `main.rs`, `sweep.py`, `cases.tsv` and `run_matrix.sh` — no flag, no sizing column, no reachable code path |
| re-run and re-report | all four M₁ = 2 / M₁ = 3 matrix cells, all four ladder rungs, the near-detachment probe, and (for continuity) both M₁ = 5 cells |
| answer the ladder question plainly | state whether the ladder now measures a real order and report it, **or record honestly that it still cannot** |
| the aspect arm | the controlled sweep `cfd-efvm-oblique-shock-residual-floor-vs-aspect` asks for: fixed (M₁ = 5, θ = 20°, n_x), `dx/dy` across ≥ 4 values, does wall-normal stretching actually suppress the ~1e-4 residual limit cycle |
| bands | **no band changed.** If a cell leaves its band, record the FAIL with the measured value. |

**Declared before the arm was judged:** README §5.3 — the arm is a diagnostic
arm, not a gate, for three stated reasons (its coarse rungs are chosen to starve
the detector; the quantity it measures is the residual, which this benchmark
never gates; and one of its six rungs is already gated under another label). Its
two residual reporting thresholds (−0.05 dex/kstep of trend, 0.05 dex of
scatter) and the 1e-10 machine-level cut are declared there too, and none of
them is a band.

## Stage log

- [x] **S1** mesh rule reduced to one; `--ny N` added as the only mesh knob;
      `MeshSizing`, `--mesh-sizing`, `LEGACY_LY_LO/HI` deleted. The defect kept
      on the record as the unit test
      `the_retired_clamped_rule_starved_the_detector_at_m5`, which writes the
      retired arithmetic out inline. `run_case.sh` deleted (its only job was
      reproducing one pre-fix case bit-for-bit).
- [x] **S2** residual-tail instrumentation added to `main.rs` (last-quarter min,
      max, geomean, peak-to-peak) and schema bumped to `/4`. The peak-to-peak
      then proved unable to distinguish "still falling three decades" from "wide
      limit cycle", so the decomposition that answers weakness 3 was put in
      `sweep.py` instead — a least-squares fit of log₁₀(resid) against step over
      the last quarter, giving a **trend** and a **scatter**. Computed from
      `residual_history`, so no case had to be re-run for it.
- [x] **S3** `size_cases.py` re-derived: one rule, the `aspect` group added, and
      the landed-run self-check fed that run's **own recorded mesh** rather than
      a rule (the rule that produced it no longer exists here). 17 cases,
      850 s predicted.
- [x] **S4** `cargo test --release --bin bench_oblique_shock` — **17/17** on
      mini-1, including the two new tests that `rows_crossed` depends on `ny`
      alone and that `--ny` moves the aspect ratio and nothing else.
- [x] **S5** all 17 cases run on mini-1 via `mac-run`, two concurrent jobs
      (matrix+probe, ladder+arm), one process and one JSON per case, every case
      under its own wall-clock cap. 7/7 and 10/10 exit 0; 206 s and 740 s.
      **mini-2 was at 4/4 slots with other fleet workers for the whole window**,
      so the two-Mac split was again unavailable — said rather than the table
      being quietly halved.
- [x] **S6** `sweep.py` → **GATE PASS, 10/10 gated cases, 8/8 bands each**, no
      band changed. RESULTS.md, `results/summary.json` and five plots (new:
      `plots/aspect.png`) regenerated from the committed JSONs alone, exit 0.
- [x] **S7** registry fragment updated and **validated by generating the row**
      in a scratch tree with throwaway stubs for the two pre-existing blockers
      (`bench_prandtl_meyer` has no `bench.toml`; `bench_sedov_blast`'s fragment
      quotes strings its README no longer contains) — `tools/registry.py index`
      exits 0 there and the row renders PASS. Only this benchmark's own row was
      applied to `examples/VALIDATION.md` by hand.

## Outcome, in the order the goal asked

1. **The ladder STILL cannot measure an order of accuracy in β.** This is the
   headline and it is a negative result. With every level at ≥ 32 rows crossed,
   3 of 4 levels have |Δβ| below the detector spread measured at that level, and
   the fourth clears it by 3 %. |Δβ| fits p = 0.68 against a detector spread
   falling at p = 3.13. Retiring the clamped rule cut the spread 6× at n_x = 64
   and cut |Δβ| 19×, so the ratio moved the **wrong** way. Of the three
   post-shock jumps, ρ₂/ρ₁ (p = 1.72) and M₂ (p = 2.30) are solver-dominated and
   sensible; p₂/p₁ is at p = −1.08, its error growing over the four levels while
   staying three orders inside band B2 — published as measured, no level dropped.
2. **The aspect arm answers its question NO.** The residual floor is not
   monotone in `dx/dy`: 7.2e-3, 1.0e-2, 9.0e-3, **1.9e-14**, 3.0e-4, 6.3e-3 at
   dx/dy 0.97 → 10.02. One rung reached machine level and it is the mesh rule's
   own choice, reproduced to the digit under two labels. Wall-normal stretching
   is not the explanation; *why that one mesh converges to machine level is now
   recorded as unexplained*, which is sharper than the claim it replaces.
3. **Two of attempt 6's numbers are withdrawn on measurement**: the clean "the
   residual floor gets 13.5× worse with refinement" (now a non-monotone 3.4×
   span) and the blanket "the residual floors on a limit cycle rather than
   converging" (true of 2 of 11 cases; 5 were still falling, 4 on a flat floor).
4. **No band was changed and nothing left its band.** The §5.2 withholding rule
   withholds nothing on the gated table (worst spread 0.0321°, 7.8× inside B1)
   and fired on exactly one case in the whole run — the dx/dy ≈ 1 arm rung at
   0.672°, which was chosen to trip it, so the rule is still non-vacuous.

### A determinism check the arm paid for by accident

The arm's `n_y = 70` rung is, by construction, the same mesh the rule chooses for
`matrix_m5_t20_n64` — one reached through the declared row count, the other
through `--ny 70`. Comparing the two committed JSONs leaf by leaf: **2039 of
2040 values identical**, the single exception being `run.wall_secs` (37.27 s
against 40.87 s on the same host). So `--ny` reproduces the rule's own mesh
exactly rather than approximately, the march is deterministic over ~14 000 RK3
steps, and the 1.935e-14 residual floor is a property of that mesh and not a
one-off.

### One artefact lost, and deleted rather than left stale

`results/matrix_m2_t10_n64.log` did not come back in the `mac-run --pull` from
mini-1 (its JSON did, and 16 of 17 logs did). An audit comparing each log's
header `ny` against its JSON's `ny` caught it — the file on disk was attempt 6's
log, at `ny = 47`, beside attempt 7's JSON at `ny = 70`. **The stale file is
deleted, not kept**: a log from a different mesh sitting under this run's label
would read as this run's trace. Re-running the case for its log alone did not
fit — both Macs were at 4/4 slots with other fleet workers when this was found,
and `mac-run` returned "no free slot within 420 s". The gated evidence for that
case is its JSON, which is complete and was judged like every other.

The same audit confirms something useful on the way: the two coarse arm rungs'
logs begin with the `--ny` under-resolution **WARNING** `main.rs` prints when a
forced `n_y` puts the shock fewer than 7 rows off the wall at the near end of
the fit window (2.7 rows at `--ny 14`, 5.6 at `--ny 29`), so that path is
exercised and visible rather than merely written.

---

# Attempt 8 — `cfd-efvm-oblique-shock-wave-scaled-matrix` (continuation), 2026-12-05

**Why there is an attempt 8 at all.** Attempt 7 did the work this goal asked for
and pushed it to `origin/auto/cfd-efvm-oblique-shock-wave-scaled-matrix`, but it
never reported, so the goal came back. The branch was therefore **not** restarted
— it was picked up where it stood, and the open ends were closed:

| | |
|---|---|
| the branch had fallen behind | `main` moved from `6c11274` to `f6f0253` while attempt 7 ran, and **three solver crates changed under it** (`cfd_boundary` periodic MPI, `cfd_riemann` AUSM interface sound speeds, `cfd_solver` positivity). Committed results are only evidence if the tree still produces them. |
| one artefact was missing | `results/matrix_m2_t10_n64.log`, deleted rather than left stale when the pull-back lost it. |
| one generated sentence over-claimed | RESULTS.md §2 printed "the residual floor gets *worse* with refinement … a factor of 3.4" from the two end levels, which reads as the monotone trend README §6 weakness 3 explicitly withdraws. |
| two textual traces of the retired rule survived in live code | `d.get("mesh_sizing", "legacy_clamped")` fallbacks in `sweep.py` and `size_cases.py`. |

**No band was changed, no case was dropped, and no conclusion of attempt 7 was
edited to fit a re-run.** The re-run was launched before its outcome was known,
with the bands and the write-up already committed, so it could only confirm them
or contradict them on the record.

## Stage log

- [x] **T1** `git merge origin/main` (→ `f6f0253`) — clean, no conflicts.
- [x] **T2** `sweep.py` re-run against the **unchanged** committed JSONs on the
      merged tree first, to separate "the judge still works" from "the solver
      still agrees": exit 0, GATE PASS, and RESULTS.md + `results/summary.json`
      regenerated **byte-identically**. Only the five PNGs differed, by
      matplotlib metadata.
- [x] **T3** `cargo test --release --bin bench_oblique_shock` on mini-1 via
      `mac-run` — **17/17**.
- [x] **T4** all 17 cases re-run: matrix + probe (7) on **mini-1**, ladder (4)
      and arm (6) on **mini-2**, two `mac-run` jobs at once so both Macs worked,
      one process and one JSON per case, each under its own `cases.tsv` cap.
      7/7, 4/4 and 6/6 exit 0; 208 s, 477 s and 276 s of job wall clock;
      `fixed_step_budget` on 17 of 17.
- [x] **T5** leaf-by-leaf comparison against the records they replaced:
      **33 804 of 33 831 values identical**, the 27 exceptions being
      17 × `run.wall_secs` and 10 × `host`. All 17 field-dump CSVs
      (834 226 bytes) byte-identical.
- [x] **T6** `sweep.py` → **GATE PASS, 10/10 gated cases, 8/8 bands each**, no
      band changed; RESULTS.md, `results/summary.json` and all five plots
      regenerated from the committed JSONs alone, exit 0.
- [x] **T7a** `cargo test --release --workspace` on the merged tree, mini-2 —
      **exit 0**, 59 test binaries ok, 0 failures. Run as
      `cargo test ... > log; rc=$?` and not through a pipe, because a
      `cargo test | tail` reports *tail's* status and has already produced one
      false success in this project.
- [x] **T7** the `bench.toml` row re-rendered from the re-run JSONs
      (`registry.py:row_text` on this fragment alone) is **character-identical**
      to the cell already in `examples/VALIDATION.md`, so no shared-surface edit
      was needed. `registry.py index` over the whole tree still fails on the
      same pre-existing blocker attempt 7 recorded — `examples/bench_prandtl_meyer/`
      has no `bench.toml` — which is another benchmark's gap, not this one's.

## Outcome — attempt 8

1. **Every physics number in this benchmark reproduces on today's `main`, on a
    second machine.** Not "within tolerance": identical, to the last digit of
    every JSON leaf and every byte of every field dump. The three changed solver
    crates do not touch this configuration (inviscid HLLC + MUSCL + TVD-RK3,
    serial, no AUSM flag), and that is now measured rather than assumed.
2. **The answers attempt 7 recorded stand, unchanged.** The ladder still cannot
    measure an order of accuracy in β (3 of 4 levels below their own detector
    spread; p = 0.68 for |Δβ| against p = 3.13 for the spread). The aspect arm
    still answers its question **no** — the residual floor is not monotone in
    `dx/dy` (7.2e-3, 1.0e-2, 9.0e-3, **1.935e-14**, 3.0e-4, 6.3e-3) — and the
    single machine-level rung now carries that value on **two hosts** under two
    labels, which makes it harder to dismiss as a fluke without making it any
    easier to explain.
3. **Two statements were sharpened and one artefact restored**, all listed in
    README §7.1: the generated residual-floor sentence now reads the shape off
    all four levels (not monotone, 4.0× span, worst level n_x = 96, against the
    3.4× end-to-end figure the registry row quotes); README §6 weakness 3 now
    distinguishes the two numbers; and `results/matrix_m2_t10_n64.log` is back,
    regenerated beside a byte-identical JSON.

### Two `mac-run` jobs died on mini-1, and that is why ten cases are mini-2's

The first ladder+arm job and its retry were both killed by a signal mid-march on
mini-1 — `mac-run` printed `interrupted; stopping remote job` while the solver
was mid-step trace, with no solver error and no non-zero case exit — during a
window when both Macs were oversubscribed by other fleet workers (`--status`
showed `active=5/4` on each). The same groups then ran 4/4 and 6/6 on mini-2
without incident. **Nothing was salvaged from the interrupted jobs**: each group
was re-run whole, into its own output directory, so no case in the committed
table came from a partially-killed run. Two details worth keeping for whoever
hits this next:

* `mac-run` rsyncs with `--delete`, so two concurrent jobs **from the same
  worktree to the same Mac** will have the second one's upload overwrite the
  first one's not-yet-pulled results with the committed copies. The two jobs here
  were pinned to different hosts and written to separate `OBLIQUE_OUT`
  directories for exactly that reason.
* A `mac-run` backgrounded with `nohup &` from a short-lived shell did not
  survive; the same command run as a tracked background job did. The host
  pinning, not the backgrounding, is what made the results safe.

## T8–T10 — `main` moved again, so the table was re-run again

- [x] **T8** `main` advanced from `f6f0253` to `961035e` while the attempt-8
      write-up was being committed: new `cfd_eos/gasdynamics.rs`,
      `cfd_riemann/{exact,rotated}.rs`, `cfd_solver/diagnostics.rs`, a new
      `cfd_verify` crate, plus edits to `cfd_boundary`, `cfd_riemann/lib.rs`,
      `cfd_solver` and `Cargo.toml`. Merged; the one conflict was
      `examples/VALIDATION.md`, which `main` had **deduplicated** (32 rows → 29)
      under another goal. Resolved by taking `main`'s deduplicated table whole
      and transplanting this benchmark's own row into it — the row `main` carried
      was the pre-attempt-7 text (1846 chars) and this branch's is the current
      one (3834 chars). `ci/assert-no-duplicate-rows.py`, which arrived in the
      same merge, passes on the result.
- [x] **T9** rather than let "re-verified on today's main" go stale by one
      commit, **the whole table was re-run a second time** on the merged tree,
      with the hosts deliberately swapped so that every one of the 17 cases has
      now been produced on **both** Macs: matrix + probe on mini-1 *and* mini-2,
      the ladder on mini-1 (it was mini-2's the first round), the arm on mini-2.
      17/17 unit tests again on mini-1. 7/7, 7/7, 4/4 and 6/6 cases exit 0.
      **24 case-runs, 45 703 leaf values, 0 real differences** — the 35 that
      moved are all `run.wall_secs` or `host`.
- [x] **T10** that comparison is committed as a *tool plus its output*, not as a
      claim: `recheck.py` (leaf-by-leaf JSON comparison, standard library only,
      non-zero exit on any leaf outside the two machine-dependent keys) and the
      generated `RECHECK.md`. The second round's JSONs are **not** committed —
      they differ from the committed set only in `wall_secs` and `host`, so
      replacing 34 files would have hidden the finding rather than recorded it.

- [x] **T10a** `cargo test --release --workspace` re-run on the second merge,
      mini-2 — **exit 0**, 61 test binaries ok (two more than on the first
      merge, which is the new crates arriving), 0 failures, status captured
      without a pipe.

**The committed evidence is therefore first-round.** Said plainly because it
matters: `results/*.json` are the records produced on `f6f0253`, and the claim
that `961035e` reproduces them is carried by RECHECK.md and reproducible with
`recheck.py`, not by a second copy of the table.

---

# Attempt 9 — `cfd-efvm-oblique-shock-wave-scaled-matrix` (second continuation), 2026-12-05

**Why there is an attempt 9.** Attempt 8 pushed its work and, like attempt 7,
never reported, so the goal came back a third time. The branch was again picked
up where it stood rather than restarted. Two things were open, one of them a
real defect in the document:

| | |
|---|---|
| the README's own front matter was attempt 6's | Lines 8–48 still said "**Only the M₁ = 5 column was re-run**; §6 weakness 4 says which cases are still on the old rule" — directly contradicted by the §6 weakness 4 it points at, which says *all of them*. It also still quoted the two numbers attempt 7 **withdrew** on measurement (the ladder's "apparent order p ≈ 3 on β" and "the residual floor gets 13.5× worse from n_x = 64 to 192"), and gave the jump orders as "p ≈ 1.3–1.9" rather than the measured 1.72 / 2.30 / −1.08. The most-read part of the benchmark was the least current part of it. |
| the goal's headline question was answered everywhere except the front page | "state plainly whether the ladder now measures a real order" was in §1, §6, RESULTS.md §2.1 and STATUS.md, but the header a citer reads first still implied an order of 3. |
| nothing had re-run the table under this session's own hands | Both earlier rounds are attempt 7/8's. A third, independent round costs 13 minutes of Mac time and converts "a predecessor says it reproduces" into a measurement. |

**No band was changed, no result was edited, and no conclusion moved.** Every
number written into the README header in this attempt was read out of
`results/summary.json` as committed; the re-run was launched before any of it
was touched, and it came back identical.

## Stage log

- [x] **V1** `cargo test --release --bin bench_oblique_shock` on **mini-2** via
      `mac-run` — **17/17**, 0 failed.
- [x] **V2** all 17 cases re-run, split reversed from attempt 8: the four
      M₁ = 2/M₁ = 3 matrix cells, the four ladder rungs and the probe on
      **mini-2**; the six arm rungs and the M₁ = 5 column on **mini-1**. Two
      concurrent `mac-run` jobs pinned to different hosts, writing to separate
      `OBLIQUE_OUT` directories (the `rsync --delete` trap attempt 8 recorded).
      9/9 and 8/8 exit 0; 474 s and 292 s; `fixed_step_budget` 17 of 17.
- [x] **V3** `recheck.py --subset` against the committed records:
      **33 803 of 33 831 leaf values identical, 0 real differences**, exit 0.
      The 28 that moved are 17 × `run.wall_secs` and 11 × `host`. The arm's
      unexplained rung came back as `1.935093036e-14` to the last digit, now on
      a third host-round. Both tables are appended to RECHECK.md, which now
      covers **41 case-runs and 79 534 leaf values** with 0 real differences.
- [x] **V4** `sweep.py` re-run against the **unchanged** committed JSONs:
      exit 0, **GATE PASS 10/10 gated cases, 8/8 bands each**, and RESULTS.md +
      `results/summary.json` regenerated **byte-identically** (`md5sum -c` on
      both, plus the five PNGs, all OK — the plots were untouched because this
      host has no matplotlib, which `sweep.py` says out loud rather than
      silently skipping).
- [x] **V5** README header rewritten from the committed summary: the retirement
      of the clamped rule, the ladder's **negative** result stated as the
      headline, the two withdrawn numbers marked withdrawn with what replaced
      them, and the aspect arm's **no**. §1's attempt count corrected from
      "sixth … third to report" to "seventh … fourth to report", which is how
      this file has numbered them since attempt 5.

## Outcome — attempt 9

1. **The answers stand, measured a third time.** The ladder still cannot
   measure an order of accuracy in β (p = 0.68 for |Δβ| against p = 3.13 for the
   detector spread; 9 of 10 gated cases have |Δβ| below their own spread). The
   aspect arm still answers **no**. Every physics leaf of all 17 cases is
   identical across three rounds and both Macs.
2. **The front page now says what the body says.** The contradiction a citer
   would have hit first is gone, and the two withdrawn numbers are no longer
   quoted anywhere as live.
3. **Nothing new is claimed.** No case was added, no band touched, no committed
   JSON replaced — the third round's JSONs are not committed, for the same
   reason the second round's are not: a re-run that moves only `wall_secs` and
   `host` is a check, not evidence, and RECHECK.md is where checks go.
