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
* **Unit tests: 12 passed, 0 failed** on mini-1 (`cargo test --release --example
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
  (`cargo test --release --example bench_oblique_shock`).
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
