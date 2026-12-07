# `bench_surface_loads_ranks` — does a decomposed run report the whole body?

**Verdict: PASS.** 204 of 204 gates on the MPI leg (1, 2 and 4 ranks, two arms,
two walls) and 64 of 64 on the serial leg, on mini-2 via `mac-run`, every exit
code 0 including `mpirun`'s. No band was moved and no existing measured number
in this repo changed.

---

## 1. The defect this gates

`cfd_surface`'s probe was correct per rank and had **no cross-rank gather**.
`SurfaceLoads::viscous_force()` from a 4-rank run therefore returned roughly a
quarter of the drag, with no warning, and with the fraction depending on how the
ranks happened to be cut. Everything downstream — plume–surface wall pressure,
re-entry drag, integrated heat load — inherited it. `followups.txt` reported it
twice (`cfd-efvm-surface-loads-mpi-gather`) and
`docs/SURFACE_LOAD_HANDOFF.md` §5.5 (originally §5.3) recorded the same limit
from the consumer's side.

Writing the gate found a **second, worse defect underneath it**.
`stations_from_boundary` indexed `mesh.dims()`, which is the *local* subdomain
extent, so every rank built a full station plane on its `fixed = 0` plane — and
on a rank whose subdomain does not reach the wall, that plane is an interior
*seam*. That is not a partial integral; it is fabricated wall in the middle of
the fluid. On four ranks cut across the wall normal, three of them invented one.
Both are fixed here: see `crates/cfd_surface/src/gather.rs`.

## 2. Evidence tier

**Exact-arithmetic / internal-consistency verification, not validation.** There
is no external reference and none is appropriate: the claim being tested is
*"the number does not depend on how many ranks computed it"*, whose reference is
the 1-rank run of the same binary. The independent part of the comparison is
that the two sides are computed by **different code paths** — one rank with the
collectives short-circuited, against `k` ranks through `MPI_Allreduce` and a
point-to-point gather — and that one of the gates is satisfied only at **0 ulp**.

What this tier cannot establish: that the wall shear is *physically* right.
`examples/bench_surface_loads` owns that question, against an exact Hiemenz
similarity solution.

## 3. The case

A `UniformMesh` box, `nx × ny × 1` with `nx = 2 ny` and `ny = 64` (so
128 × 64 × 1), `L_x = 0.4 m`, `L_y = 0.2 m`. Because `nx > ny`, FIELD's own
`factor_decomposition` spends its factors on **x** first, which the records
confirm: `[2,1,1]` at 2 ranks and `[4,1,1]` at 4. The `YLo` wall is a plane of
constant `y` spanning `x`, so **every seam cuts it** — that is the configuration
the goal asks for.

The same run also probes the `XLo` wall, which on an x-split is owned by
**rank 0 alone**. One run therefore covers both failure modes: a wall split
across ranks, and a wall absent from most of them.

Both walls are isothermal at `T_w = 300 K`, so `q_w` is a live column and
`heat_load` is a real integral rather than an absence. The probe is
`ProbeConfig::first_order` at the first cell centre out from the wall — the
configuration `docs/SURFACE_LOAD_HANDOFF.md` §5.2 tells a coupler to use on
solver output.

### Two arms, measuring two different things

| arm | fluid state the probe reads | what it can gate |
|---|---|---|
| `exact` | a closed-form analytic field, evaluated at the sample points | the **gather**, to round-off and in part **bitwise** |
| `cfd` | this repo's solver, after 300 SSP-RK3 substeps (100 steps) on the decomposed mesh at fixed `dt` | the **plugin path** end to end, but only as far as the solver's own rank-invariance allows |

The split is the honest part of this benchmark. A rank-invariance gate run
against the solver measures the sum of two things: the gather, and the viscous
operator's one-sided tangential gradient at a subdomain edge, which
`examples/bench_viscous_periodic_shear` records as **not** bitwise
rank-invariant. Only the `exact` arm can hold the gather alone, so only the
`exact` arm carries the tight bands; on the `cfd` arm the decomposed-vs-serial
deviation is **recorded as a diagnostic with no band**. Declaring a band for it
after seeing it would be fitting the band to the measurement.

## 4. Bands, declared before the ladder ran

All of them live in `sweep.py`, applied to committed records, so the verdict
re-derives with no Mac, no MPI and nothing re-run.

| band | value | where it comes from |
|---|---|---|
| `BAND_REL` | `64 ε = 1.4211e-14` | the reduction is a sum of `N` same-signed contributions regrouped across ranks; the regrouping error is bounded by `N ε Σ|term|`, and `N = 128` on the gated wall. `64 ε` is a round number above that bound, not a fitted one. |
| component floor | `BAND_REL · (|serial_d| + max_d \|serial_d\|)` | a force or moment component that is zero by the case's symmetry cannot carry a relative band of its own. Declared as a rule, not chosen per component after the fact. |
| bitwise gate | **0 ulp** | the re-integrated gathered station set must equal the serial integral exactly. This is the strong gate and it has no tolerance at all. |
| `BAND_CONTROL_MIN` | `0.25` | the negative control: the **un-gathered**, rank-local total must be wrong by at least this, relative, or the ladder has demonstrated nothing. On an even x-split rank 0 holds `1/r` of the wall, so the shortfall is `1 − 1/r`: 0.5 at two ranks and 0.75 at four, both clearing 0.25 with room. |

## 5. Results

### 5.1 The ladder, `YLo` wall (the one the seams cut)

Relative to the 1-rank run of the same binary. `fy` is the total wall-normal
force, `mz` the moment about `(0.13, −0.07, 0.011) m`, `q` the integrated heat
load. `local` is what the **un-gathered** code reported from rank 0 — the old,
wrong answer.

| arm | ranks | decomp | stations | seam stations | area rel | `fy` rel | `mz` rel | `q` rel | `local` area rel | wall s |
|---|---|---|---|---|---|---|---|---|---|---|
| `exact` | 1 | — | 128 | 0 | 0 | 0 | 0 | 0 | 0 | 0.005 |
| `exact` | 2 | `[2,1,1]` | 128 | 2 | **0** | 5.683e-16 | **0** | 2.091e-16 | 0.5000 | 0.007 |
| `exact` | 4 | `[4,1,1]` | 128 | 6 | **0** | 5.683e-16 | **0** | 2.091e-16 | 0.7500 | 0.014 |
| `cfd` | 1 | — | 128 | 0 | 0 | 0 | 0 | 0 | 0 | 0.617 |
| `cfd` | 2 | `[2,1,1]` | 128 | 2 | **0** | 1.139e-10 | 1.225e-10 | 2.202e-10 | 0.5000 | 0.356 |
| `cfd` | 4 | `[4,1,1]` | 128 | 6 | **0** | 1.570e-10 | 1.024e-09 | 3.761e-10 | 0.7500 | 0.202 |

The `exact` arm's all-reduce path agrees with serial to **2.6 ulp** on the
force (5.683e-16 relative, against a band of 1.4211e-14) and **exactly** on
area and moment. The gathered station set, re-integrated in canonical order,
agrees at **0 ulp** on area, all three force components, all three moment
components and the heat load, at both 2 and 4 ranks — 16 zero-tolerance gates
per wall per rank count.

The `cfd` arm's 1.1e-10 to 1.0e-9 is the solver's documented rank
non-invariance, not the gather: on the same arm and the same records, the two
*independent* reduction routes over the *same* flow field (`MPI_Allreduce`
versus gather-the-set-and-re-integrate) agree inside `BAND_REL` at every rank
count, which is what is gated there.

Measured numbers, for the record: at `ny = 64` the `exact` arm's gathered `YLo`
total is `area = 1.250000000000001e-3 m²`,
`F = (9.250e-06, −1.250292968750001e+02, 1.059e-22) N`,
`M = (−1.1799639892578129, −8.730e-08, −8.115367736024021) N·m`,
`Q = 1.0616536127604168 W`, over 128 stations with `n_missed = 0`.

### 5.2 Non-vacuity

A rank-invariance ladder that decomposed the domain somewhere the wall is not
would pass no matter how the gather were written. Five rows exist to stop that,
all gated:

1. **The seam is really crossed.** `seam_stations > 0` at 2 and 4 ranks:
   measured **2** and **6**. A seam station is one whose owning mesh cell also
   has a face that is not a physical-boundary face and whose other side is not
   an owned cell — FIELD's own definition of a subdomain interface. Two per
   seam (one each side), three seams at four ranks.
2. **…and is absent on one rank.** `seam_stations == 0` at 1 rank, gated in the
   other direction so the instrument is shown to be able to read zero.
3. **The wall really is split.** `rank0_local_stations < gathered.n_stations`:
   32 of 128 at four ranks.
4. **The un-gathered answer really was wrong.** The negative control above:
   0.5000 and 0.7500 relative error on the wetted area, against a floor of
   0.25. This is the defect, measured, in the same records as the fix.
5. **The decomposition is the one claimed.** `decomposition[0] == ranks`, so the
   split axis is the one the gated wall lies in; plus
   `ranks_with_wall == ranks` on `YLo` (every rank owns part of it) and
   `== 1` on `XLo` (exactly one does).

### 5.3 Both builds, both exit codes

| leg | build | host | ranks | result |
|---|---|---|---|---|
| A | no MPI feature at all (`SingleProcessComm`, collectives are the identity) | mini-2, aarch64 | 1 | `EXIT serial:exact = 0`, `EXIT serial:cfd = 0`, 64/64 gates |
| B | `--features mpi_uniform` (real MPI, no p4est) | mini-2, aarch64 | 1, 2, 4 | all six `EXIT mpi:npN:arm = 0`, 204/204 gates |
| C | `--features mpi_backend` (real MPI **with** p4est) | elizabeth-hpc, x86_64 | 1, 2, 4 | `EXIT build_mpi_backend = 0`, all six `EXIT mpi_backend:npN:arm = 0`, 204/204 gates |

Legs A and B: `LADDER_EXIT=0`, `mac-run exit=0`, host mini-2 (Apple M6). Leg C:
`MPI_BACKEND_LEG_EXIT=0`, qsub job 9505 on the `build` queue, `P4EST_PREFIX=
$HOME/.local/p4est-validation`, records in `out/linux_mpi_backend/`. Exit codes
are captured one statement at a time in `run_ladder.sh` (and in leg C's script)
and echoed, never through a pipe — `cargo build | tail` returns *tail's* status
and has produced a false success in this project before.

### 5.4 Cross-architecture, which came free

Legs B and C are the same ladder on two architectures and two MPI builds, so
the committed records diff directly:

* The **re-integrated gathered station set** is **bitwise identical** between
  aarch64/`mpi_uniform` and x86_64/`mpi_backend` at 1, 2 **and** 4 ranks, in
  area, all three force components, all three moment components and the heat
  load. So the canonical-order gather is reproducible across architecture, MPI
  implementation and feature set, not merely across rank count on one host.
* The `MPI_Allreduce` path is **not**, and differs in exactly one number:
  `force_x` at 4 ranks, `9.250000000000003e-06` against
  `9.250000000000001e-06` — 2 ulp, in the component that is `1.4e-7` of the
  dominant one and zero by the case's symmetry. Area, `force_y`, `force_z`, all
  three moments and the heat load are bit-equal on both. That is the
  allreduce's summation order being the library's business, which §1 of
  `gather.rs` says up front, measured rather than asserted.

### 5.5 Everything else that was run

| check | command | result |
|---|---|---|
| workspace tests | `cargo test --release --workspace` | exit 0, **335 passed / 0 failed / 3 ignored** over 73 suites (mini-2); 24 of them are `cfd_surface`'s, up from 14 |
| CI's build step | `cargo build --locked --workspace --all-targets` | exit 0 (elizabeth-hpc, qsub 9506) |
| clippy, this crate and the new bin | `cargo +1.96.1 clippy --locked -p cfd_surface -p cfd_erosion --all-targets` and `--bin bench_surface_loads_ranks` (serial and `--features mpi_backend`) with CI's `-D warnings -A ...` flags | exit 0 all three (qsub 9543) |
| registry | `python3 tools/registry.py check` | exit 0, this benchmark's declared absence printed |
| `ci/assert-mpi-gate.py` | — | OK, 10 MPI-touching test files, every test gated |
| `ci/assert-no-duplicate-rows.py` | — | OK |
| `ci/assert-single-copy.py` | over `cargo metadata` | OK, exactly one GRASS and one FIELD |

**The full-workspace clippy gate FAILS, on pre-existing lines this change does
not touch**: `examples/bench_wieting_cylinder/main.rs` has 4 lints under
`1.96.1` `-D warnings` (`inconsistent_digit_grouping` at lines 38, 40;
`too_many_arguments` at line 225; `manual_is_multiple_of` at line 341). That
file is byte-identical on `origin/main` (`7d4ad52`), and `git diff origin/main...HEAD -- examples/bench_wieting_cylinder` is empty, so the gate is red
independently of this work. Recorded as a follow-up rather than fixed here, per
scope.

Reproduce:

```sh
bash examples/bench_surface_loads_ranks/run_ladder.sh 64 300
python3 examples/bench_surface_loads_ranks/sweep.py --out examples/bench_surface_loads_ranks/out/mpi
```

`sweep.py` on the committed records alone reproduces the verdict and regenerates
`plots/rank_invariance.png` (the Macs have no matplotlib, so the plot is
generated from the committed JSON on elizabeth-hpc with `$BENCH_PYTHON`).

## 6. Honest weaknesses

1. **`mpi_backend` was not run on a Mac.** Leg B uses `mpi_uniform`, which
   turns on the same `grass_mpi` / `field_core` / `cfd_surface` MPI backends but
   not `field_p4est`, whose `build.rs` needs a p4est install neither mini has.
   `mpi_backend` itself was run instead on elizabeth-hpc (leg C, x86_64, with
   p4est), so both feature settings are covered — but no single host ran both,
   and the two legs therefore differ in architecture as well as in feature, so
   §5.4's cross-architecture statement and the feature comparison are not
   separable. Disentangling them needs p4est on a mini.
2. **One mesh, one resolution, one decomposition family.** `ny = 64`, and the
   splits are `[2,1,1]` and `[4,1,1]` because that is what
   `factor_decomposition` chooses for `nx = 2 ny`. A y-split (a rank with no
   wall at all) and a 2-D `[2,2,1]` grid are covered only by the unit tests in
   `crates/cfd_surface/src/gather.rs`, which call `from_config_decomposed`
   directly, not by this MPI ladder. 8 ranks is not run.
3. **Uniform spacing only.** `owning_cell`'s tie-break is argued to be
   exactly-once on a *stretched* mesh too, and the argument is written out on
   the function, but no stretched-mesh case is run here and no immersed
   (marker) wall is run under MPI at all. `stations_owned_by_rank` is covered by
   unit tests and by nothing else.
4. **The `cfd` arm's `XLo` wall is causally isolated from the seam.** Its
   decomposed-vs-serial deviation is exactly 0.0 at 2 and 4 ranks, which is a
   real measurement with a dull cause: at `dt ≈ 1.3e-6 s` and 100 steps the
   fastest signal travels ≈ 0.078 m, and the nearest seam is 0.2 m away, so no
   information from it has reached `x = 0`. So the `XLo` rows of the `cfd` arm
   test the *bookkeeping* of a single-rank wall, not rank-invariance under
   perturbation. Only `YLo` does that.
5. **The `cfd` arm is a relaxation, not a converged state.** 100 steps at
   fixed `dt`; the viscous diffusion length is ≈ 5e-5 m against `dy = 3.1e-3 m`,
   so the near-wall profile has barely moved from its analytic initial
   condition. That is deliberate — this arm asks whether the gather survives a
   solver field, not whether the field is right — but it means the solver's
   rank-dependence is measured early in its growth and the 1e-10 figure should
   not be read as a bound for a long run.
6. **The `cfd` arm's wall is a `NoSlipWall` with `Symmetry` on x and z.**
   Symmetry on x is not physically consistent with the initial field, so the
   run carries a transient. Harmless for a rank-invariance question, and chosen
   over `Periodic` precisely to avoid needing the cross-rank periodic wrap that
   `examples/bench_viscous_periodic_shear` had to fix first.
7. **`gather_surface_loads` is `O(size)` messages to rank 0** by
   `send_f64` / `recv_f64`, not a true `MPI_Gatherv`, because `CommBackend`
   exposes no vector collective. Fine at output cadence and at these station
   counts; it would not be at 10⁵ stations and 10³ ranks. Nothing here measures
   its cost at scale.
8. **The analytic field of the `exact` arm is not a solution of anything** and
   makes no claim to be. Its only load-bearing property is that the state at a
   point is a pure function of the point. A reader looking for physics should
   read `examples/bench_surface_loads`, not this.
9. **`n_ranks` is advisory, not enforced.** `SurfaceTotals` carries the rank
   count it was reduced over so a record says whether it was gathered, but
   nothing *stops* a caller reading `SurfaceLoads::viscous_force()` directly on
   a decomposed run and getting a rank-local answer. Making that impossible
   would need the type system (a `Local<SurfaceLoads>` newtype), and that is a
   larger API change than this goal.

## 7. Files

| file | what |
|---|---|
| `main.rs` | the binary: both arms, the analytic field, the JSON records |
| `sweep.py` | **the gates** — every band, applied to committed records |
| `run_ladder.sh` | the exact ladder invocation, with per-statement exit codes |
| `out/serial/` | leg A records (no MPI feature) + `summary.md`, `gates.json` |
| `out/mpi/` | leg B records (`mpi_uniform`, 1/2/4 ranks) + `summary.md`, `gates.json` |
| `out/linux_mpi_backend/` | leg C records (`mpi_backend` + p4est, x86_64) + `summary.md`, `gates.json` |
| `plots/rank_invariance.png` | gathered vs un-gathered deviation against rank count |

`examples/bench_surface_loads` is owned by concurrent goals
(`cfd-efvm-surface-loads-ny128-land`, `cfd-efvm-surface-loads-roberts-erosion`)
and is **not** touched here (zero diff against
`origin/auto/cfd-efvm-surface-loads-roberts-erosion`). Its README still says
the probe has no cross-rank gather; correcting that sentence belongs to
whichever of those goals lands last, and is recorded as a follow-up.
