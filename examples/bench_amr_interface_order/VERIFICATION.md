<!-- MOVED HERE 2026-12-05, out of examples/VERIFICATION.md, which is now a
     GENERATED index over pages like this one. The prose below is what was
     there, with only the relative links repointed: a long-form write-up
     belongs in the directory that owns the evidence, so that two benchmarks
     adding verification evidence at once touch two different files. This page
     is declared by the `[[doc]]` block in the registry fragment beside it;
     regenerate the index with `python3 tools/registry.py index`. -->

## MUSCL order of accuracy across a 2:1 AMR seam

**Gate:** [`examples/bench_amr_interface_order`](README.md)
· manifest entry `amr_interface_order` · `run_by_run_sh = false` (see below).

**Evidence tier:** code order-of-accuracy verification against an **exact
solution of this code's own governing equations** — a smooth constant-pressure
entropy (contact) wave of the compressible Euler equations (LeVeque, *Finite
Volume Methods for Hyperbolic Problems*, CUP 2002, `doi:10.1017/CBO9780511791253`).
Not a validation: it says the discretization converges at its design rate, not
that the physics matches a measurement.

### Why this gate had to exist

Every AMR result in this repository rests on the reconstruction keeping its
formal order across a coarse/fine refinement seam, and the repo had **no evidence
either way**. The one pre-existing order gate on a forest,
`crates/test_cfd/tests/p4est_isentropic_vortex_order.rs`, rides the
*piecewise-constant* path whose design order is 1, so it cannot tell a
reconstruction that kept its 2nd order at a seam from one that lost it.
`p4est_muscl.rs` shows only that MUSCL on a forest conserves mass and is *less*
dissipative than 1st order — strictly weaker than an order.

The followup that asked for this recorded the blocker as "`MusclPlugin` is
bounded to `CartesianMesh`, which `field_p4est::ForestMesh` does not implement".
**That was stale and is corrected here:** `ForestMesh` *does* implement
`CartesianMesh` at the pinned FIELD commit (`8732e027`,
`crates/field_p4est/src/mesh.rs:408`). There was no bound to relax and **no
change to FIELD was required or made**.

### Case, and the three configurations

A smooth density pulse `rho = rho0 + A exp(-½((x - x0 - u0 t)/sigma)²)` at
constant `p` and constant `u`, run to `t_final`, on a four-rung ladder
`n = 64, 128, 256, 512`, single rank, Rusanov + SSP-RK3, fixed `h`-proportional
`dt`. Deliberately the same exact solution as the already-validated uniform-grid
gate [`periodic_advected_pulse`](../periodic_advected_pulse/README.md), so the
uniform ladders here can be checked against an existing gate rather than only
against themselves. Errors are taken against the exact cell **average** (5-point
Gauss–Legendre), not the centroid value, whose `h² rho''/24` offset is itself
`O(h²)` and would floor a 2nd-order fit.

| config | mesh | `h` |
|---|---|---|
| `uniform_fine` | `2n` trees, level 0 | `L/2n` everywhere |
| `uniform_coarse` | `n` trees, level 0 | `L/n` everywhere |
| `interface` | `n` trees, everything with `x < 0.5` refined to level 1 | `L/2n` then `L/n` |

`interface` carries exactly **one planar 2:1 seam normal to the flow** — the
orientation that loads the x-slope stencil hardest — spanning the full `y`–`z`
cross-section, with each coarse cell on it abutting **four** finer cells, i.e.
the real `NeighborSet::Finer` / 4-slice `axis_neighbors` path. The pulse starts
on the fine side and finishes on the coarse side, so the smooth feature **crosses
the seam** at `t_final/2`. The whole matrix is run again with reconstruction
**off** (`first_order`) and with a more clipping limiter (`muscl_minmod`), which
is what lets an order loss be attributed to the **interface** rather than to the
scheme.

### Pass bands, declared before the first production run

Committed in `main.rs` (`BANDS`) by the branch's first commit, *before* any
number existed, and **never widened**.

| scheme | design order | band on fitted L1 order | gated? |
|---|---|---|---|
| `first_order` | 1.0 | [0.80, 1.25] | **yes** (control) |
| `muscl_mc` | 2.0 | [1.80, 2.30] | **yes** (claim under test) |
| `muscl_minmod` | — | — | no, reported only |

plus monotone decrease of L1 over the four rungs for every gated ladder. The
1.80 lower edge is the same threshold as the repo's existing uniform-grid MUSCL
order gate (`crates/cfd_solver/tests/isentropic_vortex_muscl_convergence.rs`).
`muscl_minmod` is ungated because `cfd_solver`'s own docs state minmod zeroes the
slope at every smooth extremum and so has no clean design order on smooth flow.

### Result: PASS on the claim under test

| scheme | `uniform_fine` | `uniform_coarse` | `interface` | design | band | verdict |
|---|---|---|---|---|---|---|
| `muscl_mc` | 1.867 | 1.904 | **1.942** | 2 | [1.80, 2.30] | **PASS** |
| `muscl_minmod` | 1.638 | 1.507 | 1.563 | — | — | reported |
| `first_order` | 0.671 | 0.532 | 0.582 | 1 | [0.80, 1.25] | **FAIL** |

**The seam costs no measurable order.** `muscl_mc` / `interface` fits **1.942**
against a design order of 2, inside the pre-declared band, and is **not below**
either uniform control. Its L1 is bracketed by the two controls at every rung
(at `n = 512`: 2.31e-5 fine < 5.45e-5 interface < 8.47e-5 coarse) — exactly as a
mesh that is half fine and half coarse should be — and the same bracketing holds
for the other two schemes, so it is a property of the mesh mixture, not of one
scheme.

A **seam-local** diagnostic is also reported, with its discrimination rule
declared before it was measured: L∞ over a ±2-coarse-cell band about the seam at
`t_final/2`, **with the pulse centre sitting exactly on the seam**. For
`muscl_mc` the interface value **1.563** sits *between* the two uniform controls
(1.535, 1.635) and its L∞ agrees with `uniform_fine`'s to ≈3 % at every rung, so
whatever makes that number ≈1.55 rather than 2 is shared by the uniform meshes
and is **not** a property of the seam. It is reported, not gated: its noise
properties are not characterised here and inventing a band after seeing the
numbers would be fitting the band to the result. The honest statement is
therefore *"the seam is indistinguishable from a uniform mesh of the same
spacing"* — weaker than *"locally 2nd order"*, and what the data supports. The
per-cell error profile is smooth through `x = 0.5` and in fact *dips* there:
no spike, no wake.

This **does not reproduce** the degradation `MusclSlopes`' own doc comment
asserts ("at a coarse/fine seam it degrades toward 1st-order"). That comment has
been annotated with the measurement rather than deleted, because this benchmark
covers one seam orientation and a quasi-1D feature — exactly where the caveat
might still hold.

### The recorded FAIL, which is not re-baselined

The **`first_order` control** misses its pre-declared [0.80, 1.25] band in all
three configurations (0.671 / 0.532 / 0.582) and the binary **exits 1**. The band
is not widened and the ladder is not re-chosen. The diagnosis is carried as a
labelled, non-gating extension of the control ladder to `n = 1024, 2048`, whose
successive-pair orders climb monotonically `0.382 → 0.934` without reaching 1:
Rusanov on a contact wave is too diffusive for a four-rung window at this
`sigma/h`. **The band was mis-specified for the chosen ladder** — a real,
recorded failure of this benchmark's design, not a free pass.

The `muscl_mc` conclusion never depended on the control hitting its band. It
depends on the three configurations agreeing *within* each scheme, and at first
order they also do (`interface` 0.582 sits between `uniform_coarse` 0.532 and
`uniform_fine` 0.671, as its half-fine/half-coarse mixture implies).

Because the binary exits 1 by design, this entry carries
`run_by_run_sh = false`, for the same reason `carbuncle` does: `validation/run.sh`
is a `set -e` gate whose contract is "non-zero exit = a number left its band",
and wiring in a benchmark whose recorded result *is* a FAIL would wedge the whole
set red forever. `sweep.py --plot` regenerates the README tables and all three
plots from the committed `out/json/results.json` with no compute.

### Provenance, and two reproductions

Run on **elizabeth-hpc** (Linux x86_64, release, single rank) through the fleet
queue, 2026-12-05. 36 gated cases + 6 diagnostic cases, 336.9 s in one process on
the first run. **Not** the Macs: this is entirely a `field_p4est` study and
neither Mac has a p4est install — re-checked on the day rather than quoted, with
`mac-run` on mini-2 finding no `p4est.h` under `/opt/homebrew/include`,
`/usr/local/include` or `$HOME/.local`, even though its login shell does export a
`P4EST_PREFIX` (so that variable being set is not evidence of an install); mini-1
was unreachable, `cargo -V` timing out.

The matrix has been re-run from scratch on **two successive rebases**, and
reproduced bit-identically both times:

1. **Over the CFL unification** (`bench_cfl_consistency` landing its shared
   `cfl_generic_system` formula). Every field of all 42 cases bit-identical to the
   pre-rebase `results.json`, per-case wall clock excluded; all three PNGs
   byte-identical.
2. **Over 126 further commits of `main`** — the per-bench registry that now
   generates [`VALIDATION.md`](../VALIDATION.md), the conservative viscous energy
   flux in `cfd_solver`, the positivity and residual probes, `cfd_steady` and
   local time stepping, and `cfd_output`'s movie recorder. Re-run 2026-12-05
   through the `sim` queue, 360.0 s in one process: **42 of 42 cases, 714 compared
   fields, zero differences**; all nine ladders, all nine seam-local orders and
   all three diagnostic ladders bit-identical; the nine profile CSVs and all
   three PNGs byte-identical.
3. **Over 14 further commits**, one of which forced a code change here:
   `cfd-efvm-muscl-config-flag-and-clippy-retry` deleted `SolverConfig::muscl`
   (dead everywhere, including here — spatial order is which flux plugin is
   added) and added a pinned clippy gate. Re-run again after dropping the field
   and after fixing six clippy errors in `main.rs`: **42 of 42 cases, 714
   compared fields identical**, every ladder identical, nine profile CSVs and
   three PNGs byte-identical; `results.json` differs from the previous run only
   in the 42 per-case wall clocks. Clippy now exits 0 on **both** the serial
   graph (the CI gate) and the `mpi_backend` graph (which the CI gate does not
   cover, and where this benchmark lives).

None of the commits in (2) *should* be able to reach this benchmark — it is
inviscid, pins `fixed_dt`, and uses neither `cfd_steady` nor `cfd_output` — but
"should not" is only worth something once it has been checked. The only change to
`results.json` across (2) is the **added** `ladders_by_key` block, which exists so
the generated `VALIDATION.md` row can address a ladder by name instead of by a
positional index into a list.

`VALIDATION.md` itself is **not** regenerated here, and this benchmark's row is
not yet in it. `tools/registry.py index` writes nothing unless *every* fragment
in the tree resolves, and two fragments unrelated to this work do not on this
base: `examples/bench_prandtl_meyer/` carries no `bench.toml` at all (fatal to
the generator; a fragment for it exists on another worker's unmerged branch), and
`examples/bench_stokes_first/bench.toml` quotes the literal `"70 of 71"` from a
README that now says `71 of 71`. Both predate this branch and neither is patched
here. This benchmark's own fragment was verified to resolve by supplying those
two pieces **locally and uncommitted**; the row it generates is quoted in
[the benchmark README §7](README.md#7-reproducing).

### Where this one is weak

Nine weaknesses are listed in full in the
[benchmark README §6](README.md#6-weaknesses--where-this-test-is-weak).
The load-bearing ones:

* **One seam orientation.** A single plane normal to the flow, gradient normal to
  it. A seam *parallel* to a strong gradient, an angled seam, a corner of three
  seams, and a cell with different levels on two axes are all untested — the
  4-slice `axis_neighbors` path is exercised, the 2- and 3-axis mixed-level
  stencils are not.
* **Quasi-1D.** The solution is `y`/`z`-invariant by construction, so the `y` and
  `z` slopes are identically zero everywhere and only the x stencil is loaded.
* **Static refinement, single rank.** The forest is built once and never adapts,
  so nothing here covers a dynamic regrid or the solution-transfer operator. And
  a seam straddling an MPI partition takes the `axis_neighbors ⇒ empty slice ⇒
  1st order on that axis` fallback, which this benchmark never reaches — which is
  why the "no MUSCL under MPI" gap above still stands.
* **`uniform_coarse` is not an independent ladder.** It is literally the same
  mesh family as `uniform_fine` shifted one rung, and the L1 values agree to
  every printed digit. Useful as a determinism check, but there are really two
  distinct mesh families here, not three.
* **Close to the noise floor at `n = 512`.** The far-field residual sits at
  ≈1.0e-6 and does not fall with `h` (a fixed artefact of the zero-gradient `x`
  faces); the finest `uniform_fine` L1 is 2.31e-5, only ≈23× that. One more rung
  would start measuring the boundary treatment rather than the reconstruction.
* **`muscl_mc` fits 1.87–1.94, not 2.00, even on a uniform mesh.** The shortfall
  is the same on every configuration so it does not affect the comparison, but
  the absolute claim should be read as "≥1.8, consistent with 2", not "2.00".
* **Rusanov only, one exact solution, one amplitude and width.** No HLLC, no
  sensitivity study, and no case where the limiter engages hard — a
  *discontinuity* crossing a seam is a different, untested question.
