# `bench_amr_interface_order` — does MUSCL stay 2nd order across a 2:1 AMR seam?

> **Pass bands were declared before the first production run and have not been
> widened.** The bands in [§3](#3-pass-bands-declared-in-advance) are the ones
> committed in `main.rs` (`BANDS`) by the first commit on this branch — the one
> titled `bench_amr_interface_order: declare the problem, the bands and the
> driver` — *before* any number in
> [§4](#4-results) existed. One of the three gated schemes **FAILs** — the
> `first_order` control — and that FAIL is recorded as measured, with a
> diagnosis, rather than re-baselined. See [§5](#5-the-recorded-fail).

Every AMR result in this repository rests on the reconstruction keeping its
formal order across a coarse/fine refinement seam, and until this benchmark the
repo had no evidence either way.

**Answer, in one line:** on a smooth feature crossing one planar 2:1 seam normal
to the flow, MUSCL-MC converges at a fitted **L1 order 1.942** against a design
order of 2, versus **1.867** and **1.904** for the two uniform-mesh controls —
the seam costs no measurable order. The local L∞ at the seam, measured with the
feature sitting on it, tells the same story (1.563 at the interface vs 1.535 /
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

Machine: **elizabeth-hpc** (Linux x86_64), single rank, through the fleet queue.
Not the Macs: `~/.claude/skills/mac-fleet/SKILL.md` records that neither Mac has
a p4est install, and this benchmark is entirely a `field_p4est` study. (Checked
again on 2026-12-05 rather than quoted: `mac-run` on mini-2 finds no `p4est.h`
under `/opt/homebrew/include`, `/usr/local/include` or `$HOME/.local`, although
its login shell does export a `P4EST_PREFIX` pointing at a directory — so the
variable being set there is not evidence of an install. mini-1 was unreachable at
the time, `cargo -V` timing out.) Whole matrix (36 gated cases + 6 diagnostic
cases): **336.9 s** wall clock in one process on the first run, **360.0 s** on
the 2026-12-05 re-run on a loaded box. Regenerate with `sweep.py --build && sweep.py --run`; regenerate the
tables and plots from the committed JSON alone with `sweep.py --plot`.

**Reproduced twice, on two successive rebases.**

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
2026-12-05 on elizabeth-hpc through the `sim` queue, 360.0 s in one process:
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

### 4.1 Gated ladders — mesh-average L1 of density at `t = t_final`

| scheme | config | L1 (n=64) | L1 (n=128) | L1 (n=256) | L1 (n=512) | fitted order | finest pair | design | band | verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| `first_order` | `uniform_fine` | 2.1019e-02 | 1.4511e-02 | 9.0665e-03 | 5.2224e-03 | **0.671** | 0.796 | 1 | [0.8, 1.25] | **FAIL** |
| `first_order` | `uniform_coarse` | 2.7392e-02 | 2.1019e-02 | 1.4511e-02 | 9.0665e-03 | **0.532** | 0.679 | 1 | [0.8, 1.25] | **FAIL** |
| `first_order` | `interface` | 2.4369e-02 | 1.8086e-02 | 1.2036e-02 | 7.2684e-03 | **0.582** | 0.728 | 1 | [0.8, 1.25] | **FAIL** |
| `muscl_minmod` | `uniform_fine` | 4.7406e-03 | 1.4950e-03 | 5.3539e-04 | 1.5154e-04 | **1.638** | 1.821 | — | — | reported |
| `muscl_minmod` | `uniform_coarse` | 1.1842e-02 | 4.7406e-03 | 1.4950e-03 | 5.3539e-04 | **1.507** | 1.481 | — | — | reported |
| `muscl_minmod` | `interface` | 8.8884e-03 | 3.2185e-03 | 1.0322e-03 | 3.5090e-04 | **1.563** | 1.557 | — | — | reported |
| `muscl_mc` | `uniform_fine` | 1.1375e-03 | 2.9709e-04 | 8.4679e-05 | 2.3112e-05 | **1.867** | 1.873 | 2 | [1.8, 2.3] | **PASS** |
| `muscl_mc` | `uniform_coarse` | 4.4046e-03 | 1.1375e-03 | 2.9709e-04 | 8.4679e-05 | **1.904** | 1.811 | 2 | [1.8, 2.3] | **PASS** |
| `muscl_mc` | `interface` | 3.1261e-03 | 7.2891e-04 | 1.9684e-04 | 5.4452e-05 | **1.942** | 1.854 | 2 | [1.8, 2.3] | **PASS** |

![convergence](plots/convergence.png)

**The answer to the goal's question is yes.** `muscl_mc` / `interface` fits
**1.942** against a design order of 2, inside the band declared in advance, and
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
| `muscl_minmod` | `interface` | 3.2251e-02 | 1.4419e-02 | 6.1407e-03 | 2.5268e-03 | **1.225** |
| `muscl_mc` | `uniform_fine` | 8.4267e-03 | 2.6416e-03 | 9.0904e-04 | 3.4662e-04 | 1.535 |
| `muscl_mc` | `uniform_coarse` | 2.6978e-02 | 8.4267e-03 | 2.6416e-03 | 9.0904e-04 | 1.635 |
| `muscl_mc` | `interface` | 8.6717e-03 | 2.6377e-03 | 9.0136e-04 | 3.3490e-04 | **1.563** |

![seam local order](plots/seam_local_order.png)

Reading this against the rule declared in §3: for `muscl_mc` the interface value
**1.563** sits *between* the two uniform controls (1.535, 1.635) and its L∞
values agree with `uniform_fine`'s to ~3 % at every rung. There is **no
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

`cfd_solver/src/lib.rs` documents, on `MusclSlopes`:

> **Accuracy caveat at refinement seams:** … at a coarse/fine seam it degrades
> toward 1st-order (still bounded by the limiter — stable, just less accurate).

**This benchmark does not reproduce that degradation** in the geometry it tests,
in either the global L1 order or the seam-local L∞ order. The caveat is not
thereby disproved in general — see the weaknesses in §6, especially that only one
seam orientation is covered — but it is unconfirmed where it has now been looked
for. The doc comment has been annotated with a pointer to this benchmark rather
than deleted.

---

## 5. The recorded FAIL

**The `first_order` control FAILs its pre-declared [0.80, 1.25] band in all three
configurations** (0.671 / 0.532 / 0.582). The binary exits 1 and the overall
verdict of the benchmark is FAIL.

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

p4est is required and the Macs do not have it, so this runs on elizabeth-hpc
through the fleet queue. The *build* belongs in `-q build`; the run is a
benchmark sweep, which is what `-q sim` is for (12 slots against `build`'s 4),
and the 2026-12-05 re-run used `sim` for both because `build` was 18 jobs deep:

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
derives its PASS/FAIL word from those bands (`verdict kind = "bands"`) instead of
declaring it — so the row cannot be turned green by editing a table, and goes red
by itself if the `muscl_mc` ladders regress. It addresses the ladders through
`results.json`'s `ladders_by_key` object rather than the `ladders` list, because
a JSON path into a list is a positional index and would silently point at a
different ladder if `main.rs`'s loop order changed. `band_center` / `band_tol` in
that object are the same band as `band_lo` / `band_hi` in centre + half-width
form, computed in `main.rs` from lo and hi so the band is still written once.

The generated row reads, verbatim:

> FAIL (3 of 6 gated ladders in band) — **the claim under test PASSES**:
> `muscl_mc` fits L1 order 1.942 across the 2:1 seam against band [1.8, 2.3]
> (design order 2), versus 1.867 and 1.904 on the two uniform-mesh controls, so
> the seam costs no measurable order. **The FAIL is the `first_order` CONTROL**,
> which misses [0.8, 1.25] in all three configurations (0.671 uniform_fine /
> 0.532 uniform_coarse / 0.582 interface) — a band mis-specified for the chosen
> four-rung ladder, recorded and NOT widened.

**`VALIDATION.md` is nevertheless not regenerated in the commit that added this
benchmark, and the row is not yet in it.** `tools/registry.py index` writes
nothing at all unless every fragment in the tree resolves, and on this base two
fragments that have nothing to do with this benchmark do not:

* `examples/bench_prandtl_meyer/` has **no** `bench.toml`, which the generator
  treats as fatal. That benchmark landed on `main` without one; a fragment for it
  exists on another worker's unmerged branch.
* `examples/bench_stokes_first/bench.toml` quotes the literal `"70 of 71"` from
  its own README, which now says `71 of 71`.

Both predate this branch, both belong to other work, and neither is patched here.
The row above was produced by supplying both missing pieces **locally and
uncommitted**, to prove this fragment resolves; the index regenerates to include
it the moment either of those two is fixed.

Both failures were confirmed **pre-existing** rather than assumed to be: a
pristine detached worktree at `origin/main`, with nothing from this branch in it,
gives `registry.py check` exit 2 and `registry_selftest.sh` exit 1 with the
identical `bench_prandtl_meyer` message.

Four negative controls on *this* fragment, each one mutation on the otherwise
resolving tree, all run 2026-12-05 on elizabeth-hpc:

| mutation | required behaviour | observed |
|---|---|---|
| none | index written | exit 0 |
| `muscl_mc` / `interface` fitted order forced to 1.20 (out of band) | row tracks the gate | exit 0, row reads **`FAIL (2 of 6 gated ladders in band)`** — the in-band count fell from 3 to 2 by itself |
| `ladders_by_key` deleted from `results.json` | fatal, nothing written | exit 2, `no key 'ladders_by_key' on the way to …` |
| `band_tol` deleted from one gated ladder | fatal (a gated value may not be quoted without its band) | exit 2, `band in out/json/results.json: no key 'band_tol' …` |
| `center` pointed at a field that does not exist | fatal, **not** silently compared against 0 | exit 2, `center in out/json/results.json: no key 'no_such_field' …` |

The second row is the one that matters: the PASS/FAIL word and the "N of 6"
count are derived, so a regression in the claim under test turns this table red
without anyone editing it, and a bad fragment fails loud instead of printing a
plausible number.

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

Note for whoever picks that up: the gate's premise is now out of date on one
point. elizabeth-hpc *does* have a p4est install, at
`$HOME/.local/p4est-validation`, which is what every run recorded here used. So
widening the gate to the `mpi_backend` graph is verifiable locally today. It is a
followup, not done here.

It exits **1** on a band violation. That is intentional and the current state:
the `first_order` control FAILs (§5). The entry in
[`validation/manifest.toml`](../../validation/manifest.toml) therefore carries
`run_by_run_sh = false`, for the same reason `bench_carbuncle` does — a gate
script whose contract is "non-zero exit = something left its band" cannot host a
benchmark whose recorded result *is* a FAIL.
