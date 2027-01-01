# `bench_amr_interface_order` — does MUSCL stay 2nd order across a 2:1 AMR seam?

> **Pass bands were declared before the first production run and have not been
> widened.** The bands in [§3](#3-pass-bands-declared-in-advance) are the ones
> committed in `main.rs` (`BANDS`) by the first commit on this branch — the one
> titled `bench_amr_interface_order: declare the problem, the bands and the
> driver` — *before* any number in
> [§4](#4-results) existed. One of the three gated schemes **FAILs** — the
> `first_order` control — and that FAIL is recorded as measured, with a
> diagnosis, rather than re-baselined. See [§5](#5-the-recorded-fail).

> **This gate's result is `DECLARED FAIL, reproduced (not passed)`, and its exit
> status is 0.** Those two facts are not in tension and neither is a PASS. Since
> 2026-12-05 the exit status is the *declared-failing-set contract*
> ([§5.1](#51-the-declared-failing-set-contract-and-why-this-gate-is-now-in-runsh)):
> the set of gated checks that are out of band is **committed**, keyed per check,
> in [`expected_failures.txt`](expected_failures.txt), and the reproduced set is
> diffed against it key for key. Exit 0 means "the recorded result reproduced
> exactly"; a key that appears, disappears or changes verdict is non-zero. That is
> what put this benchmark inside `validation/run.sh`, where it had never been.
> **No band was widened, no measured order moved and no physics changed** to get
> it there — only the exit rule.

Every AMR result in this repository rests on the reconstruction keeping its
formal order across a coarse/fine refinement seam, and until this benchmark the
repo had no evidence either way.

**Answer, in one line:** on a smooth feature crossing one planar 2:1 seam normal
to the flow, MUSCL-MC converges at a fitted **L1 order 1.934** against a design
order of 2, versus **1.867** and **1.904** for the two uniform-mesh controls —
the seam costs no measurable order. The local L∞ at the seam, measured with the
feature sitting on it, tells the same story (1.556 at the interface vs 1.535 /
1.635 uniform).

---

## 1. What the followup asked for, and what was actually missing

The followup that produced this goal recorded the blocker as:

> `MusclPlugin` is bounded to `CartesianMesh`, which `field_p4est::ForestMesh`
> does not implement, so the repo has no evidence that reconstruction stays 2nd
> order across a 2:1 coarse-fine interface.

**The first half of that is stale.** At the FIELD commit this repo pins
(`8732e027`, via `Cargo.lock`), `ForestMesh` *does* implement `CartesianMesh`:

```
crates/field_p4est/src/mesh.rs:408:  impl CartesianMesh for ForestMesh {
```

and `crates/test_cfd/tests/p4est_muscl.rs` already instantiates
`compute_slopes_system::<ForestMesh>` / `muscl_flux_system::<ForestMesh>` and
passes. There was no bound to relax, and **no change to FIELD was required or
made** — so the goal's escape hatch ("if a mesh-trait addition in FIELD turns
out to be genuinely required, stop and record it as a FOLLOWUP") never fired.

**The second half was true and is what this benchmark fixes.** The one existing
order gate on a forest, `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs`,
rides the *piecewise-constant* Rusanov path, whose design order is 1 — it cannot
distinguish a reconstruction that kept its second order at a seam from one that
lost it. `p4est_muscl.rs` shows MUSCL on a forest conserves mass and is *less
dissipative* than 1st order, which is a weaker statement than an order.

---

## 2. Case

### 2.1 The exact solution

A smooth density pulse at **constant pressure and constant velocity** is an exact
entropy (contact) wave of the compressible Euler equations. With `p ≡ p0`,
`u ≡ (u0, 0, 0)` and

```
rho(x, t) = rho0 + A·exp( -½ ((x - x0 - u0 t) / sigma)² )
```

continuity reduces to `rho_t + u0 rho_x = 0` (satisfied identically), momentum to
`∇p = 0`, and energy to `∇·u = 0`. The reference for the exact contact wave is
LeVeque, *Finite Volume Methods for Hyperbolic Problems*, Cambridge 2002,
`doi:10.1017/CBO9780511791253`.

This is **deliberately the same exact solution** as the already-validated
uniform-grid gate [`examples/periodic_advected_pulse`](../periodic_advected_pulse/README.md),
so the uniform ladders here can be sanity-checked against an existing gate rather
than only against themselves. It is *smooth*, which is the point: Sod-like cases
cap every scheme at 1st order and hide reconstruction defects behind the limiter.

`examples/isentropic_vortex` is deliberately untouched (it is owned by
`cfd-efvm-vortex-order-longtime-ranks`); this benchmark has its own driver and
its own exact solution.

### 2.2 Constants

| symbol | value | note |
|---|---|---|
| `rho0`, `p0`, `gamma`, `r_gas` | 1, 1, 1.4, 1 | nondimensional; **not** `IdealGas::air()` |
| `A`, `sigma` | 0.25, 0.05 | |
| `x0`, `u0`, `t_final` | 0.25, 1.0, 0.5 | pulse centre runs 0.25 → 0.75 |
| `L` (domain in x) | 1.0 | y, z one tree thick, sized to keep cells cubic |
| `x_seam` | 0.5 | dead centre of the pulse's path |
| flux / integrator / CFL | Rusanov / RK3 / 0.4 | matches the repo's generic forest path |
| ladder (coarse-side base `n`) | 64, 128, 256, 512 | four rungs, `sigma/h_coarse` = 3.2 … 25.6 |

`x0 - 5 sigma = 0 = xmin` and `x0 + u0 t_final + 5 sigma = 1 = xmax`, so the
exact pulse tail at either x face never exceeds `A·exp(-12.5) = 9.2e-7`.

### 2.3 The three configurations

All three are quasi-1D: the pulse varies in `x` only, the mesh is one tree thick
in `y` and `z`, and the solution stays `y`/`z`-invariant exactly (reflecting slip
walls on those four sides; the two `x` faces are zero-gradient and the pulse
never reaches them).

| config | mesh | `h` |
|---|---|---|
| `uniform_fine` | `2n` trees, level 0, no refinement | `L/2n` everywhere |
| `uniform_coarse` | `n` trees, level 0, no refinement | `L/n` everywhere |
| `interface` | `n` trees, level 0, everything with `x < x_seam` refined to level 1 | `L/2n` for `x < x_seam`, `L/n` for `x > x_seam` |

`interface` therefore carries exactly **one planar 2:1 seam**, at `x = x_seam`,
**normal to the propagation direction** — the orientation that loads the x-slope
stencil hardest. It spans the full `y`–`z` cross-section, and each coarse cell on
it abuts **four** finer cells (2×2 in `y`, `z`), i.e. the real
`NeighborSet::Finer` path with `axis_neighbors` returning a 4-slice, not a
degenerate 1:1 one. The run log records `cf=4` coarse/fine faces at every rung,
which is the whole cross-section. The pulse starts at `x0 < x_seam` and ends at
`x0 + u0 t_final > x_seam`, so the smooth feature crosses the seam at
`t = t_final/2`.

The two uniform ladders bracket `interface`: they share its fine and coarse
spacings respectively, so an order loss in `interface` could not be blamed on
resolution. Running the whole matrix again with reconstruction off
(`first_order`) and with the more clipping limiter (`muscl_minmod`) is what
attributes an order to the **interface** rather than to the scheme.

### 2.4 Choices that make the measurement honest

* **Errors are against the exact cell *average*,** by 5-point Gauss–Legendre in
  `x`, not against the centroid value. The centroid value differs from the cell
  average by `h² rho''/24`, itself exactly `O(h²)` — the same order as the error
  under test. It would not destroy a 2nd-order fit but it would put a floor
  under it. The initial condition is seeded from the same cell averages, so the
  two ends are consistent. (`examples/isentropic_vortex` compares against the
  centroid value; this is a deliberate departure.)
* **`fixed_dt`, constant across the run**, equal to `t_final / ceil(t_final /
  dt_ref)` with `dt_ref = cfl·h_min / (3(|u0| + c_max))` and
  `c_max = sqrt(gamma p0 / rho0)`, rounded up to an **even** step count. Every
  rung therefore lands on *exactly* `t_final` with no final-step overshoot, and
  `dt ∝ h`. RK3 keeps the remaining time error `O(h³)`, well below the `O(h²)`
  floor. The halfway snapshot lands on a completed step, with the pulse centre
  exactly on the seam.

  `dt_ref` is deliberately **not** read back from `cfl_generic_system`: the point
  of a fixed `dt` is that the ladder does not inherit a state-dependent timestep.
  It is a *bound* on that system's choice. For the cubic cells and uniform
  `u = (u0, 0, 0)` here, `cfl_generic_system`'s `inviscid_lambda` evaluates to
  `(|u0| + 3c)/h = 4.550/h`, while `dt_ref` is sized against `3(|u0| + c)/h =
  6.550/h` — so the benchmark runs at ≈1.44× **below** the CFL limit the
  production system would allow. That costs run time and nothing else. (The two
  were equal until `main` unified the structured and forest CFL formulas in
  `bench_cfl_consistency`; this branch was rebased over that change and every
  measured L1 reproduced bit-identically, because `fixed_dt` short-circuits
  `cfl_generic_system` before any of it runs — see §4.)
* **Rusanov everywhere.** No flux-function variable is introduced; it is the
  scheme the repo's generic forest path and `p4est_isentropic_vortex_order`
  already use.

---

## 3. Pass bands, declared in advance

Declared in `main.rs` (`BANDS`) before the first production run, in the first
commit on this branch (`bench_amr_interface_order: declare the problem, the
bands and the driver`), and never widened.

| scheme | design order | band on the fitted L1 order | gated? |
|---|---|---|---|
| `first_order` (piecewise-constant Rusanov) | 1.0 | [0.80, 1.25] | **yes** |
| `muscl_mc` (MUSCL, monotonized-central limiter) | 2.0 | [1.80, 2.30] | **yes** |
| `muscl_minmod` (MUSCL, minmod limiter) | — | — | **no, reported only** |

plus, for every gated ladder, **monotone decrease of L1 over the four rungs**.

* `muscl_mc` is the claim under test. The lower edge 1.80 is the same threshold
  as the repo's existing uniform-grid MUSCL order gate
  (`crates/cfd_solver/tests/isentropic_vortex_muscl_convergence.rs`, gate
  `>= 1.8`, measured 2.064).
* `first_order` is the **control**: it must come out ≈1 in all three
  configurations. Its job is to show that an order deficit seen only under MUSCL
  is a reconstruction deficit and not a broken seam.
* `muscl_minmod` is **not gated** because it has no clean design order on smooth
  flow: `cfd_solver`'s own documentation states minmod zeroes the slope at every
  smooth extremum and so degrades the formal 2nd order to ≈1.6 in L1. It is
  carried as supporting evidence only.

### The seam-local diagnostic, also declared in advance

The gated metric is a *global* L1 order, and a 2:1 seam is a codimension-1 set,
so a global norm can in principle hide a local loss. A second metric is therefore
reported — **L∞ over a ±2-coarse-cell band about the seam, at `t = t_final/2`,
with the pulse centre exactly on the seam** — with this discrimination rule
stated *before* it was measured:

* order ≈ 2 ⇒ the reconstruction keeps its 2nd order **locally** at the seam;
* order ≈ 1 ⇒ it degrades locally, and a 2nd-order global L1 would then be a
  measure effect rather than local accuracy.

It is **reported, not gated**: it is a new L∞ diagnostic whose noise properties
are not characterised here, and inventing a band for it after seeing the numbers
would be fitting the band to the result.

---

## 4. Results

Machine: **linux-x86_64** (Linux x86_64), single rank, through the fleet queue.
Whole matrix (36 gated cases + 6 diagnostic cases): **336.9 s** wall clock in one
process on the first run, **360.0 s** on the first 2026-12-05 re-run on a loaded
box, **394.1 s / 322.6 s** on the x86_64 before/after pair recorded in §4.0
below, and **241 s / 234 s** on the aarch64 before/after pair run on **macos-arm64-a**,
also in §4.0.
Regenerate with `sweep.py --build && sweep.py --run`; re-judge the committed JSON
with no solver via `sweep.py --gate`; regenerate the tables and plots from it
alone with `sweep.py --plot`.

Earlier revisions of this section said the Macs could not run this benchmark at
all, because `~/.claude/skills/mac-fleet/SKILL.md` recorded that neither mini had
p4est, and that was checked on 2026-12-05 rather than quoted: `mac-run` on macos-arm64-b
found no `p4est.h` under `/opt/homebrew/include`, `/usr/local/include` or
`$HOME/.local`, even though its login shell exported a `P4EST_PREFIX` pointing at
a directory — so the variable being set there was not evidence of an install;
macos-arm64-a was unreachable, `cargo -V` timing out. **That has since changed: p4est
2.8.7 is installed on both minis with `P4EST_PREFIX` exported from
`~/compute/env.sh`, and the whole matrix has now been run on macos-arm64-a under both
exit rules** (§4.0, the aarch64 pair). This benchmark is no longer
linux-x86_64-only.

A revision after that said the Macs still could not *build* it. That was half
right and the diagnosis was wrong, so it is corrected here rather than quietly
dropped: the `mpi_backend` graph does not build on a mini **with the default
environment**, and the reason is that `field_p4est/build.rs` probes `pkg-config`
for `ompi` and falls back to a hard-coded
`/opt/homebrew/Cellar/open-mpi/5.0.9/{include,lib}` — but the probe does not
"miss", it cannot run at all, because **neither mini has `pkg-config` installed**
(checked on both on 2026-12-05; `PKG_CONFIG_PATH` is exported and
`.../openmpi/lib/pkgconfig/ompi.pc` is present, with no binary to read it). Two
environment variables in the `mac-run` command are enough to get past it without
patching FIELD or installing anything on the minis — see
[§7](#7-reproducing) — and that is how the aarch64 pair below was run. The
underlying fallback is still a FIELD defect and is carried as a followup.

The committed `results.json` and the committed plots remain the linux-x86_64
x86_64 measurement on purpose — every earlier reproduction of this matrix was on
that host and keeping the committed artifact on one architecture is what makes
the bit-identity claims below mean something; the Mac run is a cross-platform
check against it, not a replacement for it.

### 4.0 Before and after the exit-rule change — nothing moved

The declared-failing-set contract ([§5.1](#51-the-declared-failing-set-contract-and-why-this-gate-is-now-in-runsh))
replaced this benchmark's exit rule, so the obvious question is whether anything
else changed with it. It did not, and that was measured rather than argued.
**Both exit rules were built and run back to back in one job** on linux-x86_64
(`sim` queue, release, single rank, `P4EST_PREFIX=$HOME/.local/p4est-validation`),
from the same tree, with the same arguments `--fo-extra --max-secs 1800`. The exit
codes below are read out of the job log, not inferred:

| | exit rule | wall clock | **exit code** | what it printed |
|---|---|---|---|---|
| **before** | `exit 1 if any gated ladder left its band` | 394.1 s | **1** | `6 gated ladder(s); overall: FAIL` |
| **after** | the declared-failing-set contract | 322.6 s | **0** | `DECLARED FAIL, reproduced (not passed) — 3 of 6 gated check(s) outside their pre-declared band, exactly the 3 declared` |
| **after**, re-judged | `sweep.py --gate`, no solver, no p4est | ~0.05 s | **0** | the same phrase, re-derived from the committed JSON |

**The same pair was then run on a Mac mini**, which is what takes this benchmark
off the linux-x86_64-only list. One `mac-run` job on **macos-arm64-a**
(Darwin arm64, `rustc 1.100.1`, release, single rank,
`P4EST_PREFIX=~/compute/opt/p4est` = p4est 2.8.7 from
`~/compute/env.sh`), same tree, same arguments `--fo-extra --max-secs 1800`,
485 s of wall clock for both builds and both runs together. Exit codes read out
of the job log:

| | exit rule | wall clock | **exit code** | what it printed |
|---|---|---|---|---|
| **before**, aarch64 | `exit 1 if any gated ladder left its band` | 241 s | **1** | `6 gated ladder(s); overall: FAIL` |
| **after**, aarch64 | the declared-failing-set contract | 234 s | **0** | `declared-failing-set contract HELD: DECLARED FAIL, reproduced (not passed) — 3 of 6 gated check(s) outside their pre-declared band, exactly the 3 declared` |
| **after**, aarch64, re-judged | `sweep.py --gate` on the JSON that run just wrote | <1 s | **0** | the same phrase, with the six keys and verdicts listed |

So the exit-rule change is not an x86_64 artefact: **1 → 0 on both
architectures**, with the FAIL still reported as a FAIL in words. The whole job
log is committed —
[`runs/2026-12-05-macos-arm64-a-before-after.log`](runs/2026-12-05-macos-arm64-a-before-after.log),
336 lines, both builds and both runs — and the driver that produced it is
[`runs/before_after_mac.sh`](runs/before_after_mac.sh), so the exit codes quoted
above can be read rather than taken on trust. Neither is part of the gate: the
gate is the single `cargo run` in `validation/run.sh` plus `sweep.py --gate`, and
that script only exists to run the superseded exit rule beside the current one.

**And once more, on a base that does change solver code.** The branch was
rebased onto `origin/main` @ `f6f0253`, which lands
`cfd-efvm-ausm-entropy-sound-speed`: +782 lines in
`crates/cfd_riemann/src/ausm.rs`, a reworked `crates/cfd_riemann/src/lib.rs`, and
a new `FluxPlugin::ausm_plus_up_with` in `crates/cfd_solver/src/lib.rs`. On
inspection none of it can reach this benchmark — it instantiates Rusanov and
`MusclPlugin` and names no AUSM path, the `cfd_solver` addition is a purely
additive constructor, and the new interface sound speed is opt-in with
`ArithmeticMean` still the default. That argument is correct, and it was
**measured anyway**, because a number that moves is the finding. One `mac-run`
job on **macos-arm64-b** (Darwin arm64, `rustc 1.100.1`,
release, single rank, same `P4EST_PREFIX`), same tree, same arguments, 455 s for
both builds and both runs:

| | exit rule | wall clock | **exit code** | what it printed |
|---|---|---|---|---|
| **before**, on `f6f0253` | `exit 1 if any gated ladder left its band` | 224 s | **1** | `6 gated ladder(s); overall: FAIL` |
| **after**, on `f6f0253` | the declared-failing-set contract | 227 s | **0** | `declared-failing-set contract HELD: DECLARED FAIL, reproduced (not passed) — 3 of 6 gated check(s) outside their pre-declared band, exactly the 3 declared` |
| **after**, re-judged | `sweep.py --gate` on the JSON that run just wrote | <1 s | **0** | the same phrase, with the six keys and verdicts listed |

`EXITCODES before=1 after=0 gate=0`, read off the committed log
[`runs/2026-12-05-macos-arm64-b-before-after-rebased.log`](runs/2026-12-05-macos-arm64-b-before-after-rebased.log).
Field for field over the flattened JSONs, **995 compared fields**: before vs
after **zero** differences, and committed x86_64 vs this run exactly **one** — the
*same* single ULP in `cases[41].l1_mid` already recorded for macos-arm64-a, in the same
non-gating diagnostic field of the same non-gating `--fo-extra` case. All six
gated fitted orders are unchanged against bands that were not touched:
**0.671 / 0.532 / 0.582** FAIL against [0.80, 1.25] and
**1.867 / 1.904 / 1.942** PASS against [1.80, 2.30]. So the AUSM landing moved
nothing here.

And the physics did not move across the architecture either, to within one bit
of one non-gated diagnostic. Flattened field for field, **995 compared fields**
(excluding per-case wall clocks, the host string and the `declared_fail_contract`
block):

* aarch64 *before* vs aarch64 *after*: **0 differences**;
* committed x86_64 vs aarch64 *after*: **1 difference**, and it is
  `cases[41].l1_mid` — `8.391846186341521e-4` on x86_64 against
  `8.391846186341522e-4` on aarch64, one unit in the last place. Case 41 is the
  largest case in the matrix (`interface` / `first_order` / n = 2048, 9216 cells,
  33536 steps) and it belongs to the **non-gating** `--fo-extra` diagnostic
  extension; `l1_mid` is the **reported-not-gated** mid-time seam diagnostic
  (§4.2, "Local accuracy AT the seam"). Its gated `l1` is bit-identical, and so are all six gated fitted
  orders — `0.671 / 0.532 / 0.582` for the `first_order` control and
  `1.867 / 1.904 / 1.942` for `muscl_mc`, which is also what the bands are
  judged on.

That is reported rather than smoothed over: two architectures agreeing to the
last bit on 994 of 995 fields of a 33536-step run is not a promise of bitwise
cross-platform identity, and the one ULP is what tells you this ladder has one
too. A future cross-platform difference in the last digits is a platform
difference, not automatically a regression — the gate is the band and the
declared set, neither of which moved.

And the physics did not move. The three `results.json` files — the one committed
before this change, the *before* run and the *after* run — were flattened and
compared field for field: **995 compared fields, zero differences in all three
pairings**, excluding only the 42 per-case wall clocks and the newly added
`declared_fail_contract` block. The nine profile CSVs are byte-identical (git
reports no change to them) and all three PNGs regenerate byte-identically from
the new JSON. The FAIL is the same FAIL, the fitted orders are the same orders,
and the bands are the ones declared before the first production run.

**Reproduced on four successive rebases**, each one recorded below with what it
landed and what it moved here (nothing, every time).

*First,* over the CFL unification. `bench_cfl_consistency` landed while this
branch was being written and rewrote `cfl_generic_system` to share one formula
between the structured and forest paths. The branch was rebased over that and the
whole matrix re-run: **every field of all 42 cases reproduced bit-identically** —
compared field-by-field against the pre-rebase `results.json`, excluding only the
per-case wall-clock `secs` — and the three committed PNGs regenerated
byte-identically from it. That is the expected result and is worth recording:
this benchmark pins `fixed_dt`, which short-circuits `cfl_generic_system` before
any of the changed code runs, so a CFL change must not be able to move these
numbers, and it did not.

*Second,* over **126 further commits of `main`** — the per-bench registry that
now generates `VALIDATION.md`, the conservative viscous energy flux in
`cfd_solver`, the positivity and residual probes, `cfd_steady` and local time
stepping, and the movie recorder in `cfd_output`. Re-run again on that base,
2026-12-05 on linux-x86_64 through the `sim` queue, 360.0 s in one process:
**42 of 42 cases, 714 compared fields, zero differences**; all nine gated and
reported ladders, all nine seam-local orders and all three diagnostic ladders
bit-identical; the nine profile CSVs and all three PNGs byte-identical. None of
those commits *should* reach this benchmark — it is inviscid, pins `fixed_dt`,
and touches neither `cfd_steady` nor `cfd_output` — and that is now checked
rather than assumed. The only change to `results.json` across that re-run is the
**added** `ladders_by_key` block (§7).

*Third,* over **14 further commits**, which this time included a change that
could not be waved away: `cfd-efvm-muscl-config-flag-and-clippy-retry` **deleted
`SolverConfig::muscl`** and added `deny_unknown_fields`. This benchmark was one
of the 45 call sites setting that field, so it stopped compiling. The field was
genuinely dead here — spatial order is the `match scheme` that picks
`FluxPlugin` / `MusclPlugin`, never a config bool — so dropping it should move
nothing, and that was checked rather than argued: re-run again, **42 of 42 cases
and 714 compared fields identical**, every ladder identical, nine profile CSVs
and three PNGs byte-identical. The same commit added a **clippy gate**; see
§7.

*Fourth,* over **20 further commits of `main`**, and this time the substrate
underneath moved too: FIELD's pin went `2d9e56c` → `3f42048` (the `x_edges`
landing), so the rebase changes the mesh library this benchmark's forest comes
from and not only the crates beside it. `main` also gained `cfd_verify`,
`cfd_eos::gasdynamics`, `cfd_riemann`'s `exact`/`rotated` modules and
`cfd_solver::diagnostics` — all additive module declarations, and this benchmark
imports nothing from any of them. That argument is not the evidence; the pair was
re-run, on **macos-arm64-b** (Darwin arm64, `rustc 1.100.1`,
release, single rank, same `P4EST_PREFIX` = p4est 2.8.7 from `~/compute/env.sh`),
one `mac-run` job, both exit rules built and run back to back from the same tree
with the same `--fo-extra --max-secs 1800`, 530 s for both builds and both runs:

| | exit rule | wall clock | **exit code** | what it printed |
|---|---|---|---|---|
| **before**, on `961035e` | `exit 1 if any gated ladder left its band` | 275 s | **1** | `6 gated ladder(s); overall BAND verdict: FAIL` |
| **after**, on `961035e` | the declared-failing-set contract | 251 s | **0** | `declared-failing-set contract HELD: DECLARED FAIL, reproduced (not passed) — 3 of 6 gated check(s) outside their pre-declared band, exactly the 3 declared` |
| **after**, re-judged | `sweep.py --gate` on the JSON that run just wrote | <1 s | **0** | the same phrase, with the six keys and verdicts listed |

`EXITCODES before=1 after=0 gate=0`, read off the committed log
[`runs/2026-12-05-macos-arm64-b-before-after-rebased-961035e.log`](runs/2026-12-05-macos-arm64-b-before-after-rebased-961035e.log)
(275 lines, both builds and both runs; the build line naming
`field_p4est v0.1.0 (…#3f420480)` is in it, which is how the FIELD pin is read
rather than assumed). Field for field over the flattened JSONs, **995 compared
fields**: before vs after **zero** differences, and committed x86_64 vs this run
exactly **one** — the *same* single ULP in `cases[41].l1_mid` already recorded for
both earlier Macs, in the same non-gating diagnostic field of the same non-gating
`--fo-extra` case. All six gated fitted orders are unchanged against bands that
were not touched: **0.671 / 0.532 / 0.582** FAIL against [0.80, 1.25] and
**1.867 / 1.904 / 1.942** PASS against [1.80, 2.30]. So neither the FIELD landing
nor the four crate landings reach this gate at all.

What the same rebase *did* move is the generated index, and in the direction this
benchmark exists to prevent: `main` had regenerated `examples/VALIDATION.md` from
its own `bench.toml`, so the committed row was the **pre-contract** row again —
plain `FAIL (3 of 6 gated ladders in band)`. `tools/registry.py check` caught
exactly that and nothing else. See [§7](#how-this-benchmark-reaches-examplesvalidationmd).

### 4.0b New records: real distances beside the seam

On 2027-01-01 the slopes and face points beside a 2:1 seam changed: they now use the real
distances to the neighbours. The eight `interface` cases with MUSCL were repeated, and all others
with them. The other 34 cases are unchanged in every field. The verdicts and the declared failing
set are the same. The old record is `out/before_seam_fix/results.json`; the old solver of that day
still reproduced it (only the last digits of the fitted orders differ). The comparisons in §4.0 above
were made with the old slopes. In this flow, which changes only normal to the seam, the change
is small: up to 1.3 % of the L1 error.

<!-- seam-fix table -->
| `interface` | slopes | L1 (n=64) | L1 (n=128) | L1 (n=256) | L1 (n=512) | fitted order | verdict | seam L∞ order |
|---|---|---:|---:|---:|---:|---:|---|---:|
| `muscl_mc` | old | 3.1261e-03 | 7.2891e-04 | 1.9684e-04 | 5.4452e-05 | 1.942 | PASS in [1.80, 2.30] | 1.563 |
| `muscl_mc` | new | 3.0881e-03 | 7.1923e-04 | 1.9670e-04 | 5.4538e-05 | 1.934 | PASS in [1.80, 2.30] | 1.556 |
| `muscl_minmod` | old | 8.8884e-03 | 3.2185e-03 | 1.0322e-03 | 3.5090e-04 | 1.563 | reported | 1.225 |
| `muscl_minmod` | new | 8.8297e-03 | 3.1805e-03 | 1.0262e-03 | 3.5172e-04 | 1.558 | reported | 1.212 |
<!-- end seam-fix table -->

### 4.1 Gated ladders — mesh-average L1 of density at `t = t_final`

| scheme | config | L1 (n=64) | L1 (n=128) | L1 (n=256) | L1 (n=512) | fitted order | finest pair | design | band | verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| `first_order` | `uniform_fine` | 2.1019e-02 | 1.4511e-02 | 9.0665e-03 | 5.2224e-03 | **0.671** | 0.796 | 1 | [0.8, 1.25] | **FAIL** |
| `first_order` | `uniform_coarse` | 2.7392e-02 | 2.1019e-02 | 1.4511e-02 | 9.0665e-03 | **0.532** | 0.679 | 1 | [0.8, 1.25] | **FAIL** |
| `first_order` | `interface` | 2.4369e-02 | 1.8086e-02 | 1.2036e-02 | 7.2684e-03 | **0.582** | 0.728 | 1 | [0.8, 1.25] | **FAIL** |
| `muscl_minmod` | `uniform_fine` | 4.7406e-03 | 1.4950e-03 | 5.3539e-04 | 1.5154e-04 | **1.638** | 1.821 | — | — | reported |
| `muscl_minmod` | `uniform_coarse` | 1.1842e-02 | 4.7406e-03 | 1.4950e-03 | 5.3539e-04 | **1.507** | 1.481 | — | — | reported |
| `muscl_minmod` | `interface` | 8.8297e-03 | 3.1805e-03 | 1.0262e-03 | 3.5172e-04 | **1.558** | 1.545 | — | — | reported |
| `muscl_mc` | `uniform_fine` | 1.1375e-03 | 2.9709e-04 | 8.4679e-05 | 2.3112e-05 | **1.867** | 1.873 | 2 | [1.8, 2.3] | **PASS** |
| `muscl_mc` | `uniform_coarse` | 4.4046e-03 | 1.1375e-03 | 2.9709e-04 | 8.4679e-05 | **1.904** | 1.811 | 2 | [1.8, 2.3] | **PASS** |
| `muscl_mc` | `interface` | 3.0881e-03 | 7.1923e-04 | 1.9670e-04 | 5.4538e-05 | **1.934** | 1.851 | 2 | [1.8, 2.3] | **PASS** |

![convergence](plots/convergence.png)

**The answer to the goal's question is yes.** `muscl_mc` / `interface` fits
**1.934** against a design order of 2, inside the band declared in advance, and
is **not below** either uniform control (1.867, 1.904). Its L1 is bracketed by
the two controls at every rung (e.g. at n=512: 2.31e-5 fine < 5.45e-5 interface
< 8.47e-5 coarse), exactly as a mesh that is half fine and half coarse should be.
The same bracketing and the same ordering hold for `muscl_minmod` and for
`first_order`, so the behaviour is a property of the mesh mixture, not of one
scheme.

### 4.2 Local accuracy AT the seam (reported, not gated)

L∞ over `|x - 0.5| < 2` coarse cells at `t = t_final/2`, pulse centre on the seam:

| scheme | config | L∞ (n=64) | (n=128) | (n=256) | (n=512) | fitted order |
|---|---|---|---|---|---|---|
| `first_order` | `uniform_fine` | 9.5800e-02 | 6.4591e-02 | 3.9258e-02 | 2.2033e-02 | 0.708 |
| `first_order` | `uniform_coarse` | 1.2641e-01 | 9.5800e-02 | 6.4591e-02 | 3.9258e-02 | 0.563 |
| `first_order` | `interface` | 1.0003e-01 | 6.7736e-02 | 4.0938e-02 | 2.2711e-02 | **0.714** |
| `muscl_minmod` | `uniform_fine` | 3.0873e-02 | 1.3930e-02 | 6.0182e-03 | 2.5015e-03 | 1.209 |
| `muscl_minmod` | `uniform_coarse` | 6.2231e-02 | 3.0873e-02 | 1.3930e-02 | 6.0182e-03 | 1.126 |
| `muscl_minmod` | `interface` | 3.1103e-02 | 1.3982e-02 | 6.0295e-03 | 2.5010e-03 | **1.212** |
| `muscl_mc` | `uniform_fine` | 8.4267e-03 | 2.6416e-03 | 9.0904e-04 | 3.4662e-04 | 1.535 |
| `muscl_mc` | `uniform_coarse` | 2.6978e-02 | 8.4267e-03 | 2.6416e-03 | 9.0904e-04 | 1.635 |
| `muscl_mc` | `interface` | 8.3663e-03 | 2.5653e-03 | 8.8166e-04 | 3.2796e-04 | **1.556** |

![seam local order](plots/seam_local_order.png)

Reading this against the rule declared in §3: for `muscl_mc` the interface value
**1.556** sits *between* the two uniform controls (1.535, 1.635) and its L∞
values agree with `uniform_fine`'s to ~5 % at every rung. There is **no
seam-localised degradation**: whatever makes this number ≈1.55 instead of 2.0 is
shared by the uniform meshes, i.e. it is a property of taking an L∞ at a smooth
extremum under a TVD limiter, not a property of the seam. The honest statement
is therefore *"the seam is indistinguishable from a uniform mesh of the same
spacing"*, which is weaker than *"locally 2nd order"* and is what the data
supports.

The per-cell error profile makes the same point directly: at the finest rung the
error curve is smooth through `x = 0.5` and in fact *dips* there — there is no
spike and no wake left behind the seam.

![error profile](plots/error_profile.png)

### 4.3 Relation to the `MusclSlopes` doc comment

The comment on `MusclSlopes` once warned that the order degrades toward 1 at a
coarse/fine seam, because the slopes took every neighbour for one cell width away.

**This benchmark never showed that degradation**, neither in the global L1 order nor
in the seam-local L∞ order. Its flow changes only normal to one plane seam (§6, points 1
and 2). With a wave that crosses seams in two directions, the cells beside the seams did
converge at an order of only 1.5. The slopes there now use the real distances to the
neighbours, which raises it to 1.9, and the warning is gone.

---

## 5. The recorded FAIL

**The `first_order` control FAILs its pre-declared [0.80, 1.25] band in all three
configurations** (0.671 / 0.532 / 0.582). The overall **band** verdict of the
benchmark is therefore FAIL, and the benchmark's reported result is
**`DECLARED FAIL, reproduced (not passed)`**. The binary used to exit 1 on this;
it now exits 0 *because the FAIL reproduced exactly* — see
[§5.1](#51-the-declared-failing-set-contract-and-why-this-gate-is-now-in-runsh)
before reading that as a pass, because it is not one.

The band is **not** widened and the ladder is **not** re-chosen. The diagnosis is
carried instead, as a labelled, non-gating extension of the control ladder to
`n = 1024, 2048` (`--fo-extra`):

| config | L1 over n = 64, 128, 256, 512, 1024, 2048 | successive-pair orders |
|---|---|---|
| `uniform_fine` | 2.102e-02, 1.451e-02, 9.066e-03, 5.222e-03, 2.836e-03, 1.484e-03 | 0.535, 0.679, 0.796, 0.881, 0.934 |
| `uniform_coarse` | 2.739e-02, 2.102e-02, 1.451e-02, 9.066e-03, 5.222e-03, 2.836e-03 | 0.382, 0.535, 0.679, 0.796, 0.881 |
| `interface` | 2.437e-02, 1.809e-02, 1.204e-02, 7.268e-03, 4.078e-03, 2.177e-03 | 0.430, 0.588, 0.728, 0.834, 0.906 |

The pair-wise orders climb monotonically toward 1 (0.382 → 0.934) and have not
reached it by `n = 2048`. Rusanov on a contact wave is very diffusive and the
pulse is narrow (`sigma/h` starts at 3.2), so the declared four-rung window is
simply not asymptotic for this scheme. **The band was mis-specified for the
chosen ladder, not violated by a defect** — and that is a real, recorded failure
of this benchmark's design, not a free pass.

What matters for the benchmark's purpose is that the control still does its job:
within `first_order`, all three configurations behave alike (`interface` 0.582
sits between `uniform_coarse` 0.532 and `uniform_fine` 0.671, exactly as its
half-fine/half-coarse mixture implies), so nothing about the seam is anomalous at
1st order either. The gated `muscl_mc` conclusion does not depend on the control
hitting its band; it depends on the three configurations agreeing within each
scheme, and they do.

### 5.1 The declared-failing-set contract, and why this gate is now in `run.sh`

Until 2026-12-05 this benchmark was the only entry in `validation/manifest.toml`
flagged `run_by_run_sh = false` *for a reason that defeated its own purpose*. The
flag's stated reason was correct as far as it went: the binary exited 1 on the
recorded FAIL, `validation/run.sh` is a `set -e` gate whose contract is
"non-zero exit = a number left its band", and wiring this benchmark in would
therefore have wedged the entire validation set permanently red over a result
that is this benchmark's deliverable.

The consequence that reasoning quietly accepted is the problem. **The only gate
in this repository that proves MUSCL keeps its 2nd order across a 2:1
coarse/fine seam was also the only gate CI never ran.** So a change to the
reconstruction, to `axis_neighbors`, or to the forest geometry could have
*repaired* the `first_order` control or *worsened* the `muscl_mc` claim under
test and nothing would have noticed, in either direction. A gate nobody runs is
not a gate.

Two obvious repairs are both dishonest and neither was taken. Widening the
`first_order` band to swallow 0.532 would fit a band to a result after seeing it.
Making the binary exit 0 unconditionally — which is what the five `carbuncle`-
style entries in the manifest do — would print "ALL VALIDATIONS PASSED" over a
recorded failure and would still miss a regression.

**What changed is the exit rule, and only the exit rule.** The set of gated
checks that are out of band is now *declared*, in
[`expected_failures.txt`](expected_failures.txt), one `<key> <verdict>` line per
check, with `<key>` the `<scheme>_<config>` key `results.json` already uses:

```
first_order_uniform_fine    FAIL
first_order_uniform_coarse  FAIL
first_order_interface       FAIL
```

At the end of every run `main.rs` collects the verdict of **all six** gated
checks, keeps the ones that are not `PASS`, and diffs that reproduced set against
the declaration **key for key**:

| diff | meaning | status |
|---|---|---|
| identical sets, identical verdict words | the recorded result reproduced | **exit 0**, reports `DECLARED FAIL, reproduced (not passed)` |
| a key **appears** | a check that was in band is not any more — a regression | non-zero |
| a key **disappears** | a declared failure now passes — a repair, which must be re-declared here, in §5 and in the manifest's `measured` line in the same commit | non-zero |
| a key **changes verdict** | e.g. a declared `FAIL` came back `WITHHELD` — a run that did not finish, which is not a reproduction | non-zero |
| a declared key names no gated check | a stale declaration, which would otherwise sit in the file doing nothing | non-zero |

So **exit 0 means *reproduced*, not *passed***, and the word the run prints, the
word in this README and the word in the generated
[`VALIDATION.md`](../VALIDATION.md) row are all the same phrase —
`DECLARED FAIL, reproduced (not passed)` — precisely so that nobody downstream
can read a zero status as a PASS.

Three things worth being explicit about:

* **It is strictly stronger than the old rule on the claim under test.**
  `exit 1 if any gated ladder is out of band` was already saturated by the
  control's FAIL, so it could not have detected `muscl_mc` *also* failing. Under
  the contract, `muscl_mc_interface` turning `FAIL` is a key that appears, and
  the suite goes red.
* **It gates a repair as well as a regression**, which no exit-on-FAIL rule can.
  If a future change makes the `first_order` control hit its band, that is a
  *result* and has to be written down; the contract refuses to let it be
  absorbed silently.
* **It is not a band and it is not a tolerance.** Every band is still the one
  declared in `main.rs` before the first production run ([§3](#3-pass-bands-declared-in-advance)),
  and the numbers in [§4](#4-results) are unchanged. A number that moves is the
  finding — this is the machinery that makes a moved number impossible to miss.

Re-judging the committed result needs no solver, no p4est and no Mac:

```sh
examples/bench_amr_interface_order/sweep.py --gate
```

which re-derives the diff from `out/json/results.json` and
`expected_failures.txt` rather than trusting the `declared_fail_contract` block
the run wrote, and additionally fails if that recorded flag and the recorded
per-check verdicts disagree.

#### Negative controls on the contract

Four, each a single mutation on the otherwise-reproducing tree, each restored
afterwards, all run on linux-x86_64 on 2026-12-05 against the committed
`results.json`:

| mutation | required behaviour | observed |
|---|---|---|
| none | contract holds | exit 0, `DECLARED FAIL, reproduced (not passed)` |
| `first_order_interface` verdict forced to `PASS` (a silent repair) | non-zero, named | exit 1, `DISAPPEARED first_order_interface: declared FAIL, now PASS` |
| `muscl_mc_interface` verdict forced to `FAIL` (**the claim under test regressing**) | non-zero, named | exit 1, `APPEARED muscl_mc_interface (FAIL): not declared — a regression` |
| `first_order_uniform_fine` verdict forced to `WITHHELD` | non-zero, named | exit 1, `CHANGED first_order_uniform_fine: declared FAIL, reproduced WITHHELD` |
| one line added declaring the **ungated** `muscl_minmod_interface` | non-zero, named | exit 1, `UNKNOWN KEY muscl_minmod_interface: declared but it names no gated check` |

#### Where it is now run

`validation/run.sh` `full` mode, inside the same `have_p4est` guard as the other
p4est gates, so a developer box without p4est reports it as `SKIPPED` by name
rather than silently dropping it — and `run.sh` withholds the words "ALL
VALIDATIONS PASSED" whenever anything was skipped. Both sides of that guard were
exercised rather than assumed, by lifting the p4est-detection block and the three
gates it guards out of `run.sh` verbatim into a shim with the `cargo` lines
stubbed: with `P4EST_PREFIX` set it reaches
`cargo run … --bin bench_amr_interface_order -- --fo-extra --max-secs 1800`, and
with it unset it prints `SKIPPED verification amr_interface_order (no p4est
install; …)` and carries that name into the `SKIPPED (not run, not passed)`
summary. **Both branches were re-run on the final rebased `run.sh`**, after this
branch's merge conflicts in that file were resolved by hand, because the
resolution is exactly the kind of edit that can silently drop a block:
`have_p4est=1` reaches
`run --release -p dev_field_efvm --features mpi_backend --bin
bench_amr_interface_order -- --fo-extra --max-secs 1800` and the shim exits 0;
`have_p4est=0` prints the `SKIPPED verification amr_interface_order` line and
`ALL EXECUTED VALIDATIONS PASSED (mode=full); SKIPPED (not run, not passed):
amr_interface_order`. CI installs p4est and sets `P4EST_PREFIX=/usr`, and runs
`full` on its nightly schedule, so the gate really does execute there.

The manifest entry no longer carries `run_by_run_sh = false`, which took the
repo's flagged count **from nine to eight** — the first time that count has gone
*down*. (It was eight to seven when this change was written; `ausm_plus_up` took
the flag upstream in the meantime, which is exactly why the number is re-derived
by `tools/registry.py check` rather than asserted: both prose paragraphs and both
numerals had to come down by one on the rebase, and a wrong one is a failed CI
step rather than a stale sentence.)

---

## 6. Weaknesses — where this test is weak

1. **One seam orientation only.** The seam is a single plane normal to the flow,
   and the feature's gradient is normal to it. A seam *parallel* to a strong
   gradient, a seam at an angle, a corner where three seams meet, and a cell with
   different levels on two different axes are all untested. The `axis_neighbors`
   4-slice path is exercised; the 2-axis and 3-axis mixed-level stencils are not.
2. **Quasi-1D.** The solution is `y`/`z`-invariant by construction, so the `y`
   and `z` slopes are identically zero at every cell and only the x-axis stencil
   is loaded. A genuinely 3-D feature crossing a seam is not tested here.
3. **`uniform_coarse` is not an independent ladder.** `uniform_coarse` at `n` is
   *literally the same mesh* as `uniform_fine` at `n/2`, and the L1 values agree
   to every printed digit (e.g. 2.101864e-02 appears in both). That agreement is
   a useful determinism check on the harness, but the two uniform ladders overlap
   in three of their four rungs — there are really two distinct mesh families
   here (uniform, interface), not three.
4. **Static refinement only.** The forest is built once and never adapts. Nothing
   here says anything about the order through a dynamic regrid or about the
   solution-transfer operator (`transfer_recursive` / `locate_in`).
5. **Single rank.** A seam that straddles an MPI partition takes the
   `axis_neighbors ⇒ empty slice ⇒ 1st order on that axis` fallback, which this
   benchmark never reaches. `examples/p4est_multirank` gates cross-rank C/F
   *geometry and conservation*, not order.
6. **The ladder is close to its noise floor at `n = 512`.** The far-field
   residual (max `|rho - rho0|` more than `6 sigma` from the pulse) sits at
   `≈1.0e-6` for `muscl_mc` and does **not** fall with `h` — a fixed artefact of
   the zero-gradient x faces. The finest `uniform_fine` L1 is `2.31e-5`, only
   ~23× that floor. One more rung would start measuring the boundary treatment
   rather than the reconstruction, which is why the ladder stops where it does
   and why `--fo-extra` extends only the (much larger-error) `first_order`
   control.
7. **Rusanov only, 2nd order only.** No HLLC, and no claim about a 3rd-order or
   higher reconstruction at a seam.
8. **`muscl_mc` fits 1.87–1.94, not 2.00, even on a uniform mesh.** The shortfall
   is the same on every configuration, so it does not affect the comparison, but
   it means the ladder is not fully asymptotic for MUSCL either; the absolute
   order claim should be read as "≥1.8, consistent with 2", not as "2.00".
9. **One exact solution, one amplitude, one width.** No sensitivity study over
   `A` or `sigma`, and no case where the limiter actually engages hard (the wave
   is smooth everywhere by construction — a *discontinuity* crossing a seam is a
   different and untested question).

---

## 7. Reproducing

p4est is required. **Both Mac minis now have one** — p4est 2.8.7, with
`P4EST_PREFIX` exported from `~/compute/env.sh` — so this benchmark is no longer
linux-x86_64-only and `mac-run` is the first choice for it like every other
`dev_field_efvm` release run. **This is the invocation that was actually run**
(macos-arm64-a, 2026-12-05, both exit rules, §4.0), and the two exported variables are
load-bearing:

```sh
~/projects/fleet/bin/mac-run --host macos-arm64-a -- \
  'export CFLAGS="-I$HOME/compute/opt/openmpi/include"
   export LIBRARY_PATH="$HOME/compute/opt/openmpi/lib"
   cargo run --release -p dev_field_efvm --features mpi_backend \
       --bin bench_amr_interface_order -- --fo-extra --max-secs 1800'
```

The benchmark is an example target today, so to run it now, write
`--example bench_amr_interface_order` instead of `--bin bench_amr_interface_order`.

Without the two exported variables the build fails before any number appears, and **the reason is not
p4est**. p4est 2.8.7 is genuinely there on both minis —
`P4EST_PREFIX=~/compute/opt/p4est`, exported by `~/compute/env.sh`,
with `include/p4est.h` (25231 bytes, dated 2026-12-04) and `lib/libp4est.a` +
`lib/libsc.a` present — but the C shim does not compile with the default
environment:

```
cargo:warning=csrc/shim.c:7:10: fatal error: 'mpi.h' file not found
error occurred in cc-rs: … "-I" "~/compute/opt/p4est/include"
                           "-I" "/opt/homebrew/Cellar/open-mpi/5.0.9/include" …
=== before BUILD FAILED rc=101 ===
```

`field_p4est/build.rs` probes `pkg-config` for `ompi` and, when that fails, falls
back to a **hard-coded** `/opt/homebrew/Cellar/open-mpi/5.0.9/{include,lib}`
(build.rs lines 51–63 at the pinned FIELD commit `8732e02`), which no mini has.
An earlier revision of this section said the probe "misses" because the MPI in
use is the source build under `~/compute/opt/openmpi`. That was the wrong
diagnosis, and the real one is simpler: **`pkg-config` is not installed on either
mini at all**, so the probe cannot run. Checked on both on 2026-12-05 —
`command -v pkg-config` finds nothing, and nothing is in `/opt/homebrew/bin`,
`/usr/local/bin` or `/usr/bin` either, even though `~/compute/env.sh` exports
`PKG_CONFIG_PATH=$HOME/compute/opt/openmpi/lib/pkgconfig` and `ompi.pc` is
sitting there. `CFLAGS` feeds the real OpenMPI include directory to `cc-rs` and
`LIBRARY_PATH` feeds its `lib` to the linker for `-lmpi`, which is enough; the
prefix itself comes from `dirname $(dirname $(command -v mpicc))` in the driver
rather than being typed twice.

The hard-coded fallback is still a FIELD defect — a build script that pins one
Homebrew version of one MPI will keep doing this on every machine that builds
MPI from source — and it is reported as a **followup** rather than patched from a
consumer repo. Installing `pkg-config` on the minis would also fix it and is not
this branch's call to make.

The committed `results.json` and the committed plots are still the
**linux-x86_64, x86_64** measurement, deliberately — every earlier reproduction
of this matrix was on that host, and keeping the committed artifact on one
architecture is what makes the bit-identity claims in [§4](#4-results)
meaningful. The Mac run is a cross-platform check against it (§4.0: 995 fields,
one differing by one ULP, in a non-gated diagnostic), not a replacement.

On linux-x86_64, through the fleet queue. The *build* belongs in `-q build`; the
run is a benchmark sweep, which is what `-q sim` is for (12 slots against
`build`'s 4), and the 2026-12-05 re-runs used `sim` for both because `build` was
many jobs deep:

```sh
qsub -N amr-order -q sim -- bash -lc '
  source ~/projects/.build-env
  export P4EST_PREFIX=$HOME/.local/p4est-validation
  cd <worktree>
  examples/bench_amr_interface_order/sweep.py --build
  examples/bench_amr_interface_order/sweep.py --run --max-secs 1500
'
# then, no compute, from the committed JSON alone:
$BENCH_PYTHON -I examples/bench_amr_interface_order/sweep.py --plot
```

`sweep.py --plan` prints the matrix and the declared bands without running
anything. The `first_order` diagnostic extension to n = 1024, 2048 is **on by
default**; `--no-fo-extra` turns it off (it is ~5 of the 6 minutes). The binary
can also be driven directly:

```sh
cargo run --release -p dev_field_efvm --example bench_amr_interface_order \
    --features mpi_backend -- --max-secs 2100 --fo-extra
```

### How this benchmark reaches `examples/VALIDATION.md`

`VALIDATION.md` is **generated**, by `tools/registry.py index`, from one
`bench.toml` fragment per benchmark. This benchmark's fragment reads every number
and every band it prints out of the committed `out/json/results.json`, and
derives its verdict word from that same file instead of declaring it — so the row
cannot be turned green by editing a table. Since 2026-12-05 the verdict is
read from `declared_fail_contract.reproduced_exactly`, printing
**`DECLARED FAIL, reproduced (not passed)`** when it is `true` and
**`DECLARED FAIL, NOT reproduced`** when it is `false`; it was all
six gated orders in band ⇒ PASS before that. The change makes the row
*stricter*, not looser: the old word was plain `FAIL`, which said nothing about
whether the recorded result still held, whereas the contract flag is false if a
`muscl_mc` ladder regresses (a key appears), false if a `first_order` ladder
silently repairs (a key disappears), and false if any gated check comes back
`WITHHELD`. The six band values are still read and still printed — they are the
evidence the contract is computed from. It addresses the ladders through
`results.json`'s `ladders_by_key` object rather than the `ladders` list, because
a JSON path into a list is a positional index and would silently point at a
different ladder if `main.rs`'s loop order changed. `band_center` / `band_tol` in
that object are the same band as `band_lo` / `band_hi` in centre + half-width
form, computed in `main.rs` from lo and hi so the band is still written once.

The generated row reads, verbatim (produced by `tools/registry.py index` on
2026-12-05, cut and pasted out of the generated file):

> **DECLARED FAIL, reproduced (not passed)** — 3 of 6 gated ladders in band, and
> the ones out of band are exactly the set declared in
> [`expected_failures.txt`](expected_failures.txt), so the recorded result
> REPRODUCED. **Exit 0 from this gate means reproduced, never passed**; a declared
> failure that silently repairs, or a new one that appears, turns this row red by
> itself. **The claim under test PASSES**: `muscl_mc` fits L1 order 1.934 across
> the 2:1 seam against band [1.8, 2.3] (design order 2), versus 1.867 and 1.904
> on the two uniform-mesh controls, so the seam costs no measurable order. **The
> FAIL is the `first_order` CONTROL**, which misses [0.8, 1.25] in all three
> configurations (0.671 uniform_fine / 0.532 uniform_coarse / 0.582 interface) —
> a band mis-specified for the chosen four-rung ladder, recorded and NOT widened.

Its mode column likewise now reads *"full, **run by `validation/run.sh full`**;
needs p4est (linux-x86_64, and both Macs since p4est 2.8.7 was installed
there)"*, which is the CI-visible half of the change: before this, that column
said the gate needed p4est and the index said nothing at all about the fact that
no automated run ever executed it.

**And on today's base the index IS regenerated and committed, which it was not
when this section was first written.** That earlier text is corrected here rather
than carried, because it has stopped being true: on the base this branch started
from, `tools/registry.py index` wrote nothing at all — it writes nothing unless
*every* fragment in the tree resolves — and three fatals in three *other*
benchmarks stopped it (`bench_prandtl_meyer` and `bench_viscous_periodic_shear`
had no `bench.toml`; `bench_stokes_first`'s fragment quoted `"70 of 71"` where
its README said `71 of 71`). So the row quoted above could only be produced in a
scratch `git archive` copy with throwaway stubs, and was not committed.

All three have since been fixed on `main`, by their own benchmarks' goals and not
by this one: `bench_prandtl_meyer` now ships a fragment, `bench_stokes_first`'s
literal agrees with its README, and `bench_viscous_periodic_shear` now
*declares* that it has no row (it has no `validation/manifest.toml` entry, so
there is no manifest id for a row to claim) instead of being a fatal. On this
tree, rebased onto `origin/main` @ `961035e`:

| step | exit | what it said |
|---|---|---|
| `python3 -I tools/registry.py check`, before regenerating | **1** | one error: `examples/VALIDATION.md is stale: regenerate with python3 tools/registry.py index` |
| `python3 -I tools/registry.py index` | **0** | wrote the row above into `examples/VALIDATION.md` |
| `python3 -I tools/registry.py check`, after | **0** | no errors |

That first line is this change's discovery step doing its job on a real tree
rather than in a scratch copy, and it is worth being precise about *why* it fired:
`main` had regenerated `examples/VALIDATION.md` from its own `bench.toml`, so the
committed row for this benchmark was the **pre-contract** row again — plain
`FAIL (3 of 6 gated ladders in band)`, exactly the wording this benchmark now
exists to make unreadable as a PASS. The regenerated row carries the contract
verdict and the sentence that exit 0 means reproduced and never passed. The one
changed line of `examples/VALIDATION.md` in this branch's diff is that row.

The membership half of the same check — `check_skips()`, which re-counts
`run_by_run_sh = false` across the manifest, requires the stated numeral in
**both** `validation/manifest.toml` and `validation/run.sh` to equal it, and
requires every still-flagged id to be named in `run.sh` — now runs as part of that
exit-0 `check` rather than having to be called directly. It reports **no errors at
9 flagged entries**, down from the **10** on `origin/main`, and the one entry that
came off the list is this one. (The numeral this change decrements has moved twice
while the branch was open, as other benchmarks took the flag: 9 → 8 on the older
base, 10 → 9 here. It is re-derived by CI either way, which is the point of
quoting it from a run instead of counting by hand.)

The negative control was re-run on this tree, not carried from the old base:
setting the manifest's numeral back to `10` gives `check` exit **1** with

```
validation/manifest.toml: says 10 entries carry `run_by_run_sh = false`, but
validation/manifest.toml has 9 (riemann_suite, carbuncle, stokes_first,
bench_sedov_blast, billig_standoff_m6, ausm_plus_up,
local_time_stepping_equivalence, shu_osher_entropy_wave,
ausm_entropy_fix_sound_speed)
```

and restoring it gives exit **0** and no errors again. The earlier FOLLOWUP
recorded here — that `check` could not reach `check_skips()` at all because
`build()` was fatal first on the missing `bench_prandtl_meyer` fragment, leaving
that CI step red on `main` for an unrelated reason — is therefore **closed**, by
those upstream fixes rather than by anything here.

Four negative controls on *this* fragment, each one mutation on the otherwise
resolving tree, all run 2026-12-05 on linux-x86_64:

| mutation | required behaviour | observed |
|---|---|---|
| none | index written | exit 0 |
| `muscl_mc` / `interface` fitted order forced to 1.20 (out of band) | row tracks the gate | exit 0, row reads **`2 of 6 gated ladders in band`** — the in-band count fell from 3 to 2 by itself |
| `ladders_by_key` deleted from `results.json` | fatal, nothing written | exit 2, `no key 'ladders_by_key' on the way to …` |
| `band_tol` deleted from one gated ladder | fatal (a gated value may not be quoted without its band) | exit 2, `band in out/json/results.json: no key 'band_tol' …` |
| `center` pointed at a field that does not exist | fatal, **not** silently compared against 0 | exit 2, `center in out/json/results.json: no key 'no_such_field' …` |

Two more were added with the contract verdict, re-run on 2026-12-05:

| mutation | required behaviour | observed |
|---|---|---|
| `declared_fail_contract.reproduced_exactly` flipped to `false` | the row's word flips | exit 0, row reads **`DECLARED FAIL, NOT reproduced`** |
| the whole `declared_fail_contract` block deleted | fatal, **no** row invented | exit 2, `verdict: no key 'declared_fail_contract' on the way to 'declared_fail_contract.reproduced_exactly'` |

The middle rows are the ones that matter: the verdict word and the "N of 6"
count are both derived, so a regression in the claim under test turns this table
red without anyone editing it, and a bad fragment fails loud instead of printing
a plausible number.

One limitation, declared rather than discovered later: the row reads the
contract's recorded *flag*, so a `results.json` hand-edited to set
`reproduced_exactly = true` while its per-check verdicts say otherwise would
produce a green-looking row. Nothing writes that file but the binary, which
computes both from the same pass; and `sweep.py --gate` exists partly to close
this by re-deriving the diff from the per-check verdicts and failing if the
recorded flag disagrees with them. The index generator does not re-derive it.

### Clippy

`main` gained a pinned clippy gate (`cargo +1.96.1 clippy --locked --workspace
--all-targets -- -D warnings`, four lints allowed by name) on 2026-12-05. That
gate deliberately runs the **serial** graph only, on the stated grounds that no
host a fleet worker can reach has p4est — so this benchmark, which is
`mpi_backend`-only, is **outside** it. It was nevertheless not clean under the
gate's own rules: six errors in `main.rs`, one `literal_string_with_formatting_args`
and five `write_with_newline`.

They are fixed here rather than left for whoever widens the gate. All six are
style-only — the five `write!(… "…\n")` became `writeln!(… "…")`, and the one
`println!` header passed the literal `"verdict"` through a bare `{}` — so the
committed artefacts must not move, and that is checked rather than asserted:
after the fix the whole matrix was re-run and `results.json` came back
**identical except the 42 per-case wall clocks**, with the nine profile CSVs and
all three PNGs byte-identical. Both graphs now report clippy clean:

```
cargo +1.96.1 clippy --locked --workspace --all-targets                        -> 0
cargo +1.96.1 clippy --locked --workspace --all-targets --features mpi_backend -> 0
```

**Those two zeroes were measured on an earlier base and still do not reproduce on
this one — for two reasons that are not this branch's.** Re-measured on the
current base (`origin/main` @ `961035e`) on linux-x86_64, each invocation run
separately so the inventory is complete rather than truncated by the first
failing crate:

| command (all `+1.96.1 --locked`, CI's four named `-A`s) | exit | errors |
|---|---|---|
| `--workspace --all-targets` (the CI gate verbatim) | **101** | 2 × `unnecessary_cast`, both `examples/bench_oblique_shock/main.rs` (1173, 1192): `(theta_deg as f64).to_radians()` where `theta_deg: f64` is declared at line 243 |
| `-p cfd_boundary --all-targets` | **101** | 1 × `unused import: FvMesh`, `crates/cfd_boundary/src/lib.rs:685`, in a `#[cfg(test)]` module |
| `-p dev_field_efvm --features mpi_backend --bin bench_amr_interface_order` | **0** | none — this benchmark's own target, which is what this branch touched |

Both offending files are **byte-identical to `origin/main`** here
(`git diff --stat origin/main..HEAD -- crates/cfd_boundary/src/lib.rs
examples/bench_oblique_shock/` is empty), and this branch never touched either.
So the repo's own pinned clippy gate is **red on `main`**, for two independent
pre-existing reasons, and this branch neither caused it nor fixes it — that is a
FOLLOWUP for whoever owns those two files, not a licence for this one to edit
them. Only the `cfd_boundary` line number moved since it was last recorded here
(683 → 685), which is why it is re-quoted from a run rather than carried.

The workspace gate needs `P4EST_PREFIX` exported to reach the `mpi_backend`
graph at all; the third row above was first run without it and failed in
`field_p4est`'s build script rather than on any lint, which is a missing
environment variable and not a result. On linux-x86_64 that prefix is
`$HOME/.local/p4est-validation`.

Note for whoever picks that up: the gate's premise — "neither host a fleet worker
can reach has a p4est install, not linux-x86_64, and not the Macs" — is now out
of date on **both** halves. linux-x86_64 has one at
`$HOME/.local/p4est-validation`, and since 2026-12-04 so do **both Mac minis**, at
`~/compute/opt/p4est` (p4est 2.8.7), exported as `P4EST_PREFIX` by
`~/compute/env.sh` so every `mac-run` job picks it up without asking. Every run
recorded in this README used one of those two prefixes. So widening the clippy
gate to the `mpi_backend` graph is verifiable on three hosts today rather than
zero. It is a followup, not done here.

(The `mac-fleet` skill still says "no p4est on the Macs yet", and
`validation/run.sh`'s `have_p4est` probe is what actually decides, so a mini now
*runs* this gate rather than reporting `SKIPPED`. That stale sentence is in the
skill, outside this repo, and is left for its owner.)

It **used to exit 1** on a band violation, which — because the `first_order`
control FAILs (§5) — meant it exited 1 every time, and the entry in
[`validation/manifest.toml`](../../validation/manifest.toml) therefore carried
`run_by_run_sh = false`, for the same reason `bench_carbuncle` does: a gate script
whose contract is "non-zero exit = something left its band" cannot host a
benchmark whose recorded result *is* a FAIL. **That is no longer the case.** The
exit status is now the declared-failing-set contract
([§5.1](#51-the-declared-failing-set-contract-and-why-this-gate-is-now-in-runsh)),
the flag is gone, and `validation/run.sh full` runs this gate.

### Repo gates on this branch

Run on linux-x86_64 (x86_64-unknown-linux-gnu) through the build queue on the
final base, `origin/main` @ `961035e`, because CI's clippy step pins the
toolchain linux-x86_64 runs and `tools/registry.py` needs a python ≥ 3.11 the
minis do not have:

| CI step | exit | what it reported |
|---|---|---|
| `python3 -I tools/registry.py check` | **0** | `registry check OK` — including `check_skips()`, no errors at 9 flagged entries |
| `bash tools/registry_selftest.sh` | **0** | `SELFTEST OK: every control exits non-zero and writes nothing` |
| `python3 -I ci/assert-no-duplicate-rows.py` | **0** | no duplicate case rows or headings in `VALIDATION.md`, `VERIFICATION.md`, `README.md` |
| `cargo build --locked --workspace --all-targets` | **0** | finished (one pre-existing `unused import` warning in `cfd_boundary`) |
| `cargo test --locked --release --workspace` | **0** | **284 passed, 0 failed** over 61 `test result:` lines |
| `cargo metadata … \| ci/assert-single-copy.py` | **0** | exactly one GRASS and one FIELD in the `mpi_backend` graph, 10 crates |
| `cargo +1.96.1 clippy --locked --workspace --all-targets` | **101** | 2 pre-existing `unnecessary_cast` in `bench_oblique_shock`; see [Clippy](#clippy) above — byte-identical to `origin/main`, not this branch's |

The one red step is red on `main` for reasons in two files this branch never
touched, and is reported rather than worked around.
