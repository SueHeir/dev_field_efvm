# bench_cfl_consistency — one CFL estimate for the structured and forest paths

**Status:** VALIDATION + VERIFICATION — two gates, both exit non-zero on failure
**Evidence tier:** gate 1 = self-consistency (two code paths against each other);
gate 2 = analytical (Shu isentropic vortex, exact Euler solution)
**Mode:** gate 1 is `smoke` — its own binary, no p4est, under a second, run on
every CI push. Gate 2 is `full` — needs `--features mpi_backend` and therefore a
p4est install, and takes nine to fifteen minutes depending on what else the
box is running.

| | binary | needs | wall clock | result file |
|---|---|---|---|---|
| **gate 1** — the two paths agree on `dt` | `bench_cfl_dt_agreement` | nothing beyond the default features | < 1 s | `results_dt.json` |
| **gate 2** — observed order unchanged on both meshes | `bench_cfl_consistency` | `mpi_backend` + p4est | 9–15 min | `results.json` |

The gate-1 body is `dt_agreement.rs`, included by `#[path]` from **both**
binaries, so its band and its aspect-ratio ladder have exactly one definition.
The full binary re-runs it as a cross-check and carries its own copy of the
block in `results.json`; `sweep.py` compares the two case for case and refuses
to plot if they disagree by more than 1e-15 relative.

![the two gates](plots/gates.png)

![matched AMR vs uniform step counts](plots/step_counts.png)

## The defect

`cfd_solver` carried **two different** inviscid time-step estimates:

```text
cfl_system          (StructuredMesh)  lambda = sum_i (|u_i| + a) / dx_i
cfl_generic_system  (FvMesh, forest)  lambda = 3 (|V| + a) / volume^(1/3)
```

These are not the same number, not even on a cube. With `h = volume^(1/3)` the
second exceeds the first by `(3|V| - (|u|+|v|+|w|)) / h >= 0`, because
`|u|+|v|+|w| <= sqrt(3)|V| <= 3|V|`. At the same configured CFL the forest path
therefore always took a **smaller** step than the structured path on identical
geometry — reported as a factor of 2.3 on `bench_double_mach_reflection`
(4538 forest steps against 2026 structured), and measured here at **1.41** on the
Shu vortex. Every AMR-versus-uniform agreement and every wall-time saving
measured in this repo was therefore a comparison between two runs at two
different temporal resolutions, with the AMR side quietly paying for extra
steps it did not need.

## The estimate, and why it is a sum

One estimate, used by both paths:

```text
                 |u_x| + a     |u_y| + a     |u_z| + a
  lambda(cell) = ----------- + ----------- + -----------          dt = CFL / max lambda
                     h_x           h_y           h_z                        cells
```

**The directional size `h_i`.** For a general `FvMesh` cell, built from the
cell's own faces:

```text
  h_i = V / S_i,     S_i = 1/2 * sum_{f in faces(cell)} |(A_f n_f) . e_i|
```

`S_i` is the cell's area projected normal to axis `i`. On an axis-aligned box
with edges `(dx, dy, dz)` the two faces normal to `x` each contribute `dy*dz`,
so `S_x = dy*dz` and `h_x = (dx*dy*dz)/(dy*dz) = dx` — **exactly `dx`, at any
aspect ratio**, which is what makes the generic formula reduce to the structured
one rather than merely approximate it. On an octree forest a coarse cell facing
four refined neighbours sees four sub-faces of area `A/4` that sum back to `A`,
so the identity survives hanging nodes; on a general polyhedron it degrades to
the usual volume-over-projected-area length scale. The implementation is
`cfd_solver::directional_cell_sizes`.

**Why the sum and not a min.** Langseth, J. O. & LeVeque, R. J., *A wave
propagation method for three-dimensional hyperbolic conservation laws*,
J. Comput. Phys. **165** (2000) 126–166,
doi:[10.1006/jcph.2000.6606](https://doi.org/10.1006/jcph.2000.6606).
Section 4, *Stability*:

- **Eq. (60)** defines the *directional Courant numbers* of a linear 3-D system
  `q_t + A q_x + B q_y + C q_z = 0`, with `A`, `B`, `C` having eigenvalues
  `lambda^p`, `mu^q`, `nu^l`:

  ```text
  omega_1 = (dt/dx) max_p |lambda^p|,  omega_2 = (dt/dy) max_q |mu^q|,  omega_3 = (dt/dz) max_l |nu^l|
  ```

- **Eq. (61)** states the best a method of this class can hope for,
  `max(omega_1, omega_2, omega_3) <= 1`.
- **Eq. (64)** is the von Neumann criterion
  `T(omega) = max_{xi,eta,theta} |T(xi,eta,theta,omega)| <= 1`.
- **Section 4.1** applies it to the **donor-cell upwind** method — their Method
  (1,0,0): one-dimensional Riemann problems at the cell faces with *no*
  transverse propagation and no corner coupling. Its amplification factor is
  `T^100 = 1 - omega_1(1 - e^{-i xi}) - omega_2(1 - e^{-i eta}) - omega_3(1 - e^{-i theta})`,
  and the paper states (displayed, **unnumbered**, immediately after that
  expression) that the method "can be shown to be stable only when"

  ```text
  omega_1 + omega_2 + omega_3 <= 1,
  ```

  "which is more restrictive than our desired bound (61)". Along the diagonal
  `T(omega_d) = max(1, |1 - 6 omega_d|)`, "so that the method is only stable for
  `omega_d <= 1/3`".

`cfd_solver::flux_system` **is** that method: a face-normal Riemann flux
scattered to the two adjacent cells, with no transverse or corner terms. So the
sum is the condition that governs this solver, and the per-direction `min` used
by dimensionally-unsplit CTU codes (which earn Eq. (61) by adding the transverse
terms) does not apply here. For the Euler system the largest characteristic
speed along axis `i` is `|u_i| + a`, which turns Eq. (60) into the three terms
above; with `dt = CFL / max lambda`, the configured `CFL` *is*
`omega_1 + omega_2 + omega_3`, and `CFL = 1` is exactly the stability limit.

The time integrator is `Rk3Integrator`, the Gottlieb–Shu TVD/SSP three-stage
scheme: a convex combination of forward-Euler stages with SSP coefficient 1, so
the forward-Euler bound carries over to it at the same `dt`.

*Equation numbers above were read from the authors' preprint at
`faculty.washington.edu/rjl/pubs/wp3d/3d.pdf`, which is the version consulted;
the journal version's numbering was not independently checked.*

**Re-checked against that PDF on 2026-12-05**, page by page, by a second reader
who had not written the paragraph above. The PDF's text layer does not extract
(old dvips Type-3 fonts: both `pypdf` and `pymupdf` return mojibake), so the
pages were rasterised and read. What is on them, by the preprint's own printed
page numbers:

**preprint p. 28** — heading `4 Stability`; **Eq. (60)**, the directional
Courant numbers

```text
omega_1 = (dt/dx) max_p |lambda^p|,  omega_2 = (dt/dy) max_q |mu^q|,  omega_3 = (dt/dz) max_l |nu^l|
```

and **Eq. (61)**, `max(omega_1, omega_2, omega_3) <= 1`, introduced as "the best
we can hope for with methods of the type developed here".

**preprint p. 29** — **Eq. (64)**, the von Neumann criterion

```text
T(omega) = max_{xi,eta,theta} |T(xi,eta,theta,omega)| <= 1
```

followed by the heading `4.1 Scalar advection`.

**preprint p. 30** — "consider the donor cell upwind method ... This is the
wave-propagation Method (1,0,0) from Section 2", its amplification factor

```text
T^100 = 1 - omega_1(1 - e^{-i xi}) - omega_2(1 - e^{-i eta}) - omega_3(1 - e^{-i theta})
```

and then, displayed and **unnumbered** exactly as described above: "This donor
cell method can be shown to be stable only when `omega_1 + omega_2 + omega_3
<= 1`, which is more restrictive than our desired bound (61)", followed by
`T(omega_d) = max(1, |1 - 6 omega_d|)` and "so that the method is only stable
for `omega_d <= 1/3`".

Every claim the paragraph above makes about the source holds, including that the
sum condition carries no equation number and that it sits in Section 4.1. The
journal version's numbering is still unchecked — it is paywalled and no copy is
held locally — so the preprint remains the version of record for these numbers.

## What is gated (exactly two things)

Gate 2's bands were written into `main.rs`, and gate 1's into `dt_agreement.rs`,
before the first run of each.

### Gate 1 — the two paths agree on `dt`, to round-off

On the **same** `UniformMesh`, filled with the **same** probe state, `cfl_system`
and `cfl_generic_system` must return the same `dt`.
**Band: relative difference <= 1e-13**, across five cell aspect ratios.

The extents and cell counts are deliberately **non-dyadic**. A first draft used
powers of two and the two paths agreed *bitwise*, because `V / S_i` was exact in
binary — a true result, but a vacuous test. With `0.9/12`, `1.1/15`, `0.7/13`,
`2.3/17`, `37/7` and friends, `V / S_i` genuinely rounds.

| aspect `dx:dy:dz` | `(dx, dy, dz)` | `dt` structured | `dt` generic | rel. diff | `h_i` vs `spacing()` |
|---|---|---|---|---|---|
| 1 : 1 : 1 | (7.500000000e-2, 7.500000000e-2, 7.500000000e-2) | 5.129550966526e-3 | 5.129550966526e-3 | 0.000e0 | 1.850e-16 |
| 1 : 2 : 4 | (7.333333333e-2, 1.466666667e-1, 2.933333333e-1) | 8.050374599960e-3 | 8.050374599960e-3 | 0.000e0 | 1.892e-16 |
| 1 : 1 : 16 | (5.384615385e-2, 5.384615385e-2, 8.615384615e-1) | 5.047193258047e-3 | 5.047193258047e-3 | 0.000e0 | 1.289e-16 |
| 1 : 1.76 : 0.37 | (7.692307692e-2, 1.352941176e-1, 2.818181818e-2) | 3.830899672942e-3 | 3.830899672942e-3 | 2.264e-16 | 2.051e-16 |
| 1 : 0.011 : 58 | (9.090909091e-2, 1.000000000e-3, 5.285714286e0) | 2.065542432325e-4 | 2.065542432325e-4 | 0.000e0 | 1.527e-16 |

**Worst relative difference 2.264e-16 <= 1e-13, 5 of 5 cases complete → PASS.**

The last column is a reported diagnostic, not a sixth gate: the worst relative
error of the face-geometry `h_i = V/S_i` against the mesh's own
`spacing(i, ..)`, over every interior cell — 1–2 ulp, as the box identity
predicts. It is also what makes the gated column meaningful. Three of the five
ratios give an **exactly zero** `dt` difference, because on those meshes the
maximising cell and the final division coincide bit for bit; on those rungs the
evidence that the test is not vacuous is this diagnostic being 1.3–1.9e-16
rather than 0. `V/S_i` really does round; the `dt` it feeds just happens to
round back to the same double.

On `1:2:4` and `1:1:16` the ratios are **nominal, not bit-exact**. The extents
are written as the exact rationals that put `dy/dx` at 2 and `dz/dx` at 4
(resp. 1 and 16) in the reals — `Ly = 19.8/15` over `ny = 9` against
`Lx = 1.1` over `nx = 15`, and so on — and each division then rounds
independently, so the realised ratio is 2 and 4 to within an ulp. That is the
point: the gate has to hold on geometry that rounds, and a ratio forced to be
bit-exact would have to be built from dyadic extents, which is the vacuous case
above.

`1:1.76:0.37` and `1:0.011:58` are the two irregular ratios the gate was first
written with, kept rather than replaced when `1:2:4` and `1:1:16` were added.
Matching a three-ratio specification exactly by deleting them would have
*reduced* the coverage of a gate that already passed.

**Guards.** Each case carries a hard **30 s wall-clock cap** and reports a
`stop_reason`. A case that overruns is recorded `"wall_clock_cap"`, the cases
after it `"not_run"`, and the gate is **INCOMPLETE — exit 3**, never PASS and
never FAIL (`bench_stokes_first`'s convention, so no harness can read an unrun
case as a measured pass). `results_dt.json` is rewritten the moment each case
finishes, with `"complete": false` until the last one lands, so a kill leaves
every case that did finish on disk. Observed per-case wall clock is below the
1 ms print resolution; the whole gate is 1 s including process start, so the cap
has three orders of magnitude of headroom and hitting it means something is
wrong rather than slow.

**Why it is its own binary.** This claim needs no forest, no p4est, no MPI and
no time integration — it is two scheduler passes over at most 2431 interior
cells (5355 counting the `ng = 2` ghost layers the generic path walks).
Bundled into the full binary it inherited `required-features = ["mpi_backend"]`
and the quarter-hour order ladder, so `validation/run.sh` printed

```text
SKIPPED verification cfl_consistency_dt_agreement (no p4est install; it shares a
binary with the gate above, which needs a forest mesh)
```

on any box without p4est, and the every-push `smoke` set never ran it at all.
The cheapest check in the benchmark had the most expensive one's prerequisites.
Split out (2026-12-05) it is a `smoke` gate.

**Cross-target.** Measured on Elizabeths-Mac-Mini-2 (aarch64-apple-darwin,
release) and on elizabeth-hpc (x86_64-unknown-linux-gnu, release). Every gated
and every reported value is bit-identical across the two targets; the
field-by-field comparison, and the second run's output file, are under
*The cross-target comparison* in *Reproducing* below.

### Gate 2 — the observed order is unchanged on both meshes at matched CFL

The Shu isentropic vortex (Shu, ICASE Report 97-65 (1998), §4.1 — an exact Euler
solution that advects rigidly with the mean flow) to `t = 1`, **CFL = 0.3 on
both meshes**, Rusanov flux and TVD-RK3 on both, so the *only* difference is the
mesh and the CFL code path. Four levels on each ladder.
**Bands: each fitted order in `1.0 +/- 0.2`; each L1 sequence monotonically
decreasing; `|order_uniform - order_forest| <= 0.15`.**

| uniform N (`cfl_system`) | L1(rho) | steps | pairwise order |
|---|---|---|---|
| 40 | 8.762939e-3 | 71 | — |
| 80 | 5.226953e-3 | 145 | 0.745 |
| 160 | 2.883452e-3 | 292 | 0.858 |
| 320 | 1.526171e-3 | 587 | 0.918 |

**fitted order 0.842**

| forest base N (`cfl_generic_system`, static level-1 AMR) | cells | L1(rho) | steps | pairwise order |
|---|---|---|---|---|
| 32 | 2816 | 6.260592e-3 | 115 | — |
| 64 | 11264 | 3.580629e-3 | 233 | 0.806 |
| 128 | 45056 | 1.936596e-3 | 469 | 0.887 |
| 256 | 180224 | 1.011409e-3 | 941 | 0.937 |

**fitted order 0.878**

Both monotone, both inside `0.80 .. 1.20`, gap **0.035 <= 0.15 → PASS**. Both
ladders are still climbing toward 1 at the finest pair (0.918 and 0.937), which
is the expected approach of a first-order Godunov scheme on a smooth solution.

## Reported, not gated: the matched AMR-versus-uniform step counts

The existing case, reproduced without editing it: the Shu vortex on the forest
of `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs` at base N = 64 with
its level-1 refinement box (finest spacing `DOMAIN/128`), against a uniform
`128 x 128 x 1` slab at the same finest spacing — same CFL, same flux, same
integrator, same boundary conditions. The "before" number comes from
`legacy_cfl_generic_system` in `main.rs`, a verbatim copy of the deleted
estimate kept only as this audit's control.

| run | path | steps to `t = 1` | L1(rho) |
|---|---|---|---|
| AMR forest, base 64 + level 1 (11264 cells) | `3(\|V\|+a)/V^(1/3)` (**before**) | **329** | 3.580167e-3 |
| AMR forest, base 64 + level 1 (11264 cells) | `sum_i (\|u_i\|+a)/h_i` (**after**) | **233** | 3.580629e-3 |
| uniform 128x128x1 (same finest dx) | `cfl_system` (unchanged by this work) | **233** | 3.509199e-3 |

**AMR / uniform step-count ratio: 1.4120 before, 1.0000 after.** The AMR run was
doing 41% more steps than the uniform run it was being compared against; it now
does exactly the same number. The uniform column is unchanged *by construction*:
`cfl_system`'s arithmetic was not altered, only re-expressed through the shared
`inviscid_lambda`, with the same expression and the same association order.

That the AMR "before" L1 (3.580167e-3) is digit-identical to the committed
`p4est_isentropic_vortex_order` value at base N = 64 is the check that this
reproduction of the existing case is faithful.

## Effect on existing gates

`cfl_system` is bit-identical, so every structured gate reproduced its published
number exactly (re-run 2026-12-05 on mini-1, aarch64-apple-darwin, release:
`validation/run.sh smoke`, `isentropic_vortex`, `cylinder_drag_re20`; mini-2:
`sphere_drag_re20`, `dkt_sedimentation`).

`cfl_generic_system` changed, so **one existing gate's numbers moved**:
`p4est_isentropic_vortex_order` still PASSes every one of its four checks, but
its L1 values shifted in the fourth significant figure, because it now runs at a
larger (correct) time step:

```text
before  L1 6.264213e-3 / 3.580167e-3 / 1.933310e-3  (orders 0.807, 0.889)  fitted 0.848
after   L1 6.260592e-3 / 3.580629e-3 / 1.936596e-3  (orders 0.806, 0.887)  fitted 0.846
```

Band checks after the change: fitted 0.846 in [0.8, 1.2]; finest-pair 0.887 >=
0.85; finest L1 1.936596e-3 < 4.0e-3; monotone. The manifest's `measured` line
for that gate has been updated to the post-change values. No band was touched.

Re-confirmed on 2026-12-05 when this work was landed, on elizabeth-hpc
(x86_64-unknown-linux-gnu, release, `P4EST_PREFIX=~/.local/p4est-validation`):
`cargo test --release -p test_cfd --features test_cfd/mpi_backend --test
p4est_isentropic_vortex_order -- --nocapture` printed `6.260592e-3 /
3.580629e-3 / 1.936596e-3`, orders `0.806 / 0.887`, fitted `0.846` — the digits
recorded above and in the manifest — and the full workspace test suite
(`cargo test --release --workspace --features
dev_field_efvm/mpi_backend,test_cfd/mpi_backend`) passed with every target
green. The two gates of this benchmark reprinted their verdicts and every digit
of `results.json` **byte-identically**, and `sweep.py` regenerated both PNGs
byte-identically from that re-run. `p4est_isentropic_vortex_order` is the only
existing gate whose numbers moved; no other gate's number changed.

**One pre-existing flake found while landing, NOT caused by this change and not
fixed here.** With the `mpi_backend` comm compiled in, the `cfd_solver` *lib*
unit tests abort nondeterministically inside `PMPI_Allreduce` (`free(): invalid
size`, SIGABRT/SIGSEGV) when libtest runs them on several threads: each test
builds its own `App` and `cfl_system`/`cfl_generic_system` call
`comm.all_reduce_min_f64` concurrently, which OpenMPI cannot serve at
`MPI_THREAD_SINGLE`. Measured on elizabeth-hpc, same binary identity, 60 runs
each: **7/60 aborts with the pre-change `cfd_solver/src/lib.rs`** against
**12/60 with this change's** — the same defect at a rate the two samples cannot
separate (n = 60; the all-reduce call sites are untouched by this work) — and
**0/20 with `--test-threads=1`** in both cases. It is a test-harness /
comm-thread-safety defect in code this benchmark does not own, it makes the CI
step `Test workspace (mpi_backend + p4est AMR tests)` intermittently red, and it
is recorded as a FOLLOWUP rather than patched here.

### The gate split, later the same day

The split of gate 1 into its own binary moved **no number and no band**. It
changed which binary computes gate 1 and which file records it, and it added two
aspect ratios to gate 1's ladder; `cfl_system`, `cfl_generic_system`,
`inviscid_lambda`, `directional_cell_sizes` and the whole of gate 2 and the audit
were not touched. The three aspect ratios that existed before the split
reproduce their recorded digits exactly (`5.129550966526e-3`,
`3.830899672942e-3`, `2.065542432325e-4` structured, and the same generic, with
`h`-vs-`spacing` `1.850e-16` / `2.051e-16` / `1.527e-16`), and gate 2 reproduced
its committed L1 ladder and fitted orders. The one thing that *did* change in
`results.json` is gate 1's `cases` list: five entries instead of three, each now
also carrying `n`, `dx`, `wall_secs` and `stop_reason`.

**Fixed 2026-12-05**, in the follow-up goal `cfd-efvm-mpi-comm-test-thread-safety`
and not by any change to this benchmark: the affected test binaries now take a
process-wide MPI gate (`cfd_test_harness::serialize_mpi`), re-measured at 0/120
aborts on each of two hosts against 5–8% with the gate off. The rates, the
reproducer and the guarantee the production path relies on are recorded in
[`examples/VERIFICATION.md`](../VERIFICATION.md), the generated index over
those pages.

### Independent re-run of both gates, 2026-12-05

Everything above was re-run from a clean worktree on **elizabeth-hpc**
(x86_64-unknown-linux-gnu, release, `P4EST_PREFIX=~/.local/p4est-validation`),
by a pass that had not produced any of the numbers it was checking.

* **Gate 1** (`bench_cfl_dt_agreement`, default features, no p4est): `PASS`,
  exit 0. Worst relative `dt` difference **2.264e-16** against the 1e-13 band,
  5 of 5 cases `complete`. Every `dt_structured`, `dt_generic`, `rel_diff` and
  `h_vs_spacing_rel` digit in `results_dt.json` came back **identical** to the
  committed copy; the only fields that moved were `wall_secs`, which is the
  per-case timing the cap is checked against. Build 29 s, gate itself 0.007 s
  of measured case time.
* **Gate 2 + the audit** (`bench_cfl_consistency`, `--features mpi_backend`):
  `PASS`, exit 0, 9 min 03 s. Both L1 ladders, all eight step counts, both
  fitted orders (0.842 / 0.878) and the gap (0.035) reproduced to every digit
  recorded above, as did the audit's `329 -> 233` AMR steps against the uniform
  run's `233` and the ratios `1.4120 -> 1.0000`. Again the only changed fields
  in `results.json` were `wall_secs`.
* **`sweep.py`** then regenerated `plots/gates.png` and `plots/step_counts.png`
  from those two files and both PNGs came back **byte-identical** to the
  committed images (`git status` reported no change to either), with its own
  independent recomputation of the fitted orders and of both verdicts agreeing
  with the binaries', and its 1e-15 cross-check of the two gate-1 blocks
  passing.
* **The citation** was re-checked page by page against the preprint — see the
  table under *The estimate, and why it is a sum* above.
* **Re-run again after rebasing onto today's `main`** (55 commits had landed on
  `main` since this branch forked, one of which deleted `SolverConfig::muscl`
  out from under the new gate's file). Both gates `PASS` again on the rebased
  tree, every physics digit identical for a third time, both PNGs again
  byte-identical, and only `wall_secs` moved. This run took 14 min 56 s against
  the earlier 9 min 03 s because the build queue was saturated; the step counts
  are bit-identical, so the spread is machine load, and the wall-time figures
  above were widened to the measured range rather than left at the lucky one.
* **The whole `smoke` set** (`validation/run.sh smoke`, which is what CI runs on
  every push) was then run end to end on elizabeth-hpc, twice: `ALL VALIDATIONS
  PASSED (mode=smoke)`, exit 0, in **5 min 54 s** before the rebase and **8 min
  10 s** after it onto a `main` carrying two more smoke benchmarks. That is the
  check that gate 1 is genuinely wired into the every-push set and not merely
  runnable by hand — both runs reached `bench_cfl_dt_agreement` and printed
  `PASS`, nothing else in the set regressed from having a gate inserted into
  it, and the only file the whole smoke set left modified in the worktree was
  `results_dt.json`, whose only changed fields were `wall_secs`.

Nothing in this re-run moved a band, a gate verdict or a measured physics
digit. Two documentation figures were corrected by it: the gate-2 wall time
(estimated "about 8 minutes", measured 9 min 03 s) and the per-case cell count
quoted in the cap's justification ("1755", which matched no mesh on the ladder;
the largest is 2431 interior cells).

## Honest weakness

- **Gate 1 is self-consistency, not physics.** It proves the two code paths
  compute the same number on a box; it cannot tell you the number is right. The
  *stability* claim rests on the citation above and on gate 2 not blowing up,
  not on an empirical search for the largest stable CFL. Finding that empirical
  maximum on a strong-shock case is explicitly out of scope here, and is
  FOLLOWUP 1 below.
- **Gate 1 touches no forest cell at all.** That is the price of making it cheap
  enough to run on every push: it is a `UniformMesh` gate, so it proves
  `cfl_generic_system`'s *face-geometry* evaluation reduces to the structured one
  on a box, not that it behaves on a hanging-node seam. The forest side of the
  claim is carried only by gate 2, which is `full` mode and p4est-only.
- **Gate 2 is smooth, inviscid, serial, and 2-D-in-a-slab.** It says nothing
  about shocks, about viscous CFL on a forest (the viscous spectral radius is
  still structured-only, on `cfl_system`), about dynamic regridding, or about
  more than one rank.
- **The forest ladder is statically refined.** The refinement box never moves
  and no regrid happens during the run, so the directional sizes are constant in
  time — the per-step recomputation is exercised but its *invalidation* is not.
- **`h_i = V/S_i` is only exact on axis-aligned boxes.** On a skewed or
  genuinely polyhedral cell it is a reasonable length scale, not an identity,
  and this bench contains no such cell. A cut cell (`cfd_ibm`) would be the
  first real test of that, and it is not tested here.
- **It costs a face pass per step.** `directional_cell_sizes` is recomputed
  every step on the generic path, because `FvMesh` exposes no geometry-revision
  counter to invalidate a cache against — roughly a third of one RK3 step's face
  work. That is a real (small) slowdown of the forest path, traded for not
  having a stale cache survive a regrid. See the FOLLOWUP.

## Reproducing

**Gate 1** needs nothing: default features, serial, no p4est, no `BENCH_PYTHON`,
under a second. It is in the `smoke` set, so `validation/run.sh` with no
argument runs it.

```sh
cargo run --release -p dev_field_efvm \
  --example bench_cfl_dt_agreement -- examples/bench_cfl_consistency/results_dt.json
```

Exit status **0** PASS, **1** FAIL (ran, outside the band), **3** INCOMPLETE (a
per-case cap was hit).

### The cross-target comparison

The *Cross-target* note under gate 1 above pointed here, and until 2026-12-05
there was nothing here to point at — the two runs had been made but the
digit-level comparison had never been written down. It is below, and
`results_dt_mac.json` is the second run's output, committed beside
`results_dt.json` as the evidence for it.

| | host | target | produced |
|---|---|---|---|
| `results_dt.json` | elizabeth-hpc | `x86_64-unknown-linux-gnu` | the verdict of record; what `validation/run.sh` and CI rewrite |
| `results_dt_mac.json` | Elizabeths-Mac-Mini-2 | `aarch64-apple-darwin` | a snapshot, read by nothing; regenerate with the command below |

Both are **PASS**, worst relative `dt` difference `2.264120212060268e-16` on
each. Comparing the two files field by field at full `{:.17e}` precision:

```text
aspect         dt_structured   dt_generic     rel_diff  h_vs_spacing_rel
1:1:1              IDENTICAL    IDENTICAL    IDENTICAL     IDENTICAL
1:2:4              IDENTICAL    IDENTICAL    IDENTICAL     IDENTICAL
1:1:16             IDENTICAL    IDENTICAL    IDENTICAL     IDENTICAL
1:1.76:0.37        IDENTICAL    IDENTICAL    IDENTICAL     IDENTICAL
1:0.011:58         IDENTICAL    IDENTICAL    IDENTICAL     IDENTICAL
```

Every gated and every reported value is **bit-identical across the two
targets**, including the one non-zero `rel_diff`. That is a stronger result
than the gate asks for and worth stating plainly: `V / S_i`, the one place this
gate does arithmetic the structured path does not, rounds the same way on
Apple silicon and on x86-64, so the 1e-13 band is not absorbing a
target-dependent difference. It is not, however, evidence about any other
target — two is two.

```sh
# from inside the worktree, on elizabeth-hpc
~/projects/fleet/bin/mac-run \
  --pull examples/bench_cfl_consistency/results_dt_mac.json -- \
  'cargo run --release -p dev_field_efvm --example bench_cfl_dt_agreement \
     -- examples/bench_cfl_consistency/results_dt_mac.json'

python3 -c '
import json
a=json.load(open("examples/bench_cfl_consistency/results_dt.json"))["gate1_dt_consistency"]["cases"]
b=json.load(open("examples/bench_cfl_consistency/results_dt_mac.json"))["gate1_dt_consistency"]["cases"]
F=("dt_structured","dt_generic","rel_diff","h_vs_spacing_rel")
for x,y in zip(a,b):
    print(x["aspect"], ["IDENTICAL" if repr(x[f])==repr(y[f]) else "DIFFER" for f in F])
'
```

`wall_secs` differs between the two files, as it does between any two runs; it
is timing, and nothing compares it.

**Gate 2** needs p4est (`P4EST_PREFIX`), so `full` mode only; the Macs have no
p4est, and it was run on elizabeth-hpc (x86_64-unknown-linux-gnu, release).

```sh
export P4EST_PREFIX=$HOME/.local/p4est-validation
cargo run --release -p dev_field_efvm --features mpi_backend \
  --example bench_cfl_consistency -- examples/bench_cfl_consistency/results.json
```

Wall time: **9 min 03 s to 14 min 56 s** on elizabeth-hpc
(x86_64-unknown-linux-gnu, release, `/usr/bin/time`, 292 MB peak RSS),
dominated by the forest base-N = 256 ladder point (180224 cells, 941 steps).
Both ends of that range were measured on 2026-12-05 on the same box from the
same tree: 9:02.69 with the box mostly idle (99% of one core), 14:56.25 with
all four build-queue slots busy. The run is single-threaded, so the spread is
contention for memory bandwidth and cores, not variance in the work done — the
step counts are identical. Earlier revisions of this file said "about 8
minutes", which is below even the quiet figure. It is a cost note, not a
band, and anything in this range is normal.

`sweep.py` regenerates both figures from the committed `results_dt.json` and
`results.json` and **independently recomputes** the fitted orders and both
pass/fail decisions from the raw L1 values, refusing to plot if its verdict
disagrees with a binary's, if any gate-1 case is not `"complete"`, or if the two
binaries' gate-1 blocks disagree by more than 1e-15 relative:

```sh
$BENCH_PYTHON examples/bench_cfl_consistency/sweep.py            # replot only
$BENCH_PYTHON examples/bench_cfl_consistency/sweep.py --run      # re-run both gates first
```

This case's reference, band, measured value and known weakness are declared in its own
`manifest.toml`, next to this README; the kinds, modes and membership rules for the set
are in [`validation/manifest.toml`](../../validation/manifest.toml), and
[`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.

## FOLLOWUPs

Named here because other files point at "the FOLLOWUP in
`examples/bench_cfl_consistency/README.md`". None of these is in scope for this
benchmark; each is a separate goal.

1. **The empirical maximum stable CFL is not measured.** Gate 1 shows the two
   paths agree on `dt`; the cited condition says `omega_1 + omega_2 + omega_3
   <= 1`, so `CFL = 1` *should* be the limit. Nothing here bisects for the
   largest CFL at which a strong-shock case survives, on either mesh. That
   bisection is deliberately **out of scope** of this benchmark — it needs a
   shock case, many runs and a blow-up criterion, none of which this gate has —
   and is the natural next goal.
2. **`directional_cell_sizes` is recomputed every step.** `FvMesh` exposes no
   geometry-revision counter to invalidate a cache against, so the generic path
   pays about a third of one RK3 step's face work per step. Caching it needs a
   revision counter on the FIELD side, which is a FIELD change with its own
   second consumer to name, not a CFD one.
3. **Nothing gates the viscous CFL on a forest.** The viscous spectral radius is
   still structured-only, on `cfl_system`; `cfl_generic_system` is inviscid.
   A viscous forest run today silently uses an inviscid step.
4. **`h_i = V/S_i` is untested on a cut or skewed cell.** `cfd_ibm` cut cells
   are where the identity becomes an approximation, and no such cell appears in
   either gate.

The implementation and this harness were produced with AI assistance; the
primary-source citation, the independent sweep-side recomputation, and review
are the available checks, not a claim of broad solver verification.
