<!-- MOVED HERE 2026-12-05, out of examples/VERIFICATION.md, which is now a
     GENERATED index over pages like this one. The prose below is what was
     there, with only the relative links repointed: a long-form write-up
     belongs in the directory that owns the evidence, so that two benchmarks
     adding verification evidence at once touch two different files. This page
     is declared by the `[[doc]]` block in the registry fragment beside it;
     regenerate the index with `python3 tools/registry.py index`. -->

# dev_field_efvm Numerical and Software Verification

This document records evidence that the dev_field_efvm finite-volume core is
*numerically sound and parallel-correct* — that it conserves what the
discretisation says it conserves, leaves alone what it should leave alone, and
gives the same answer however the mesh is partitioned. These are release gates.
They are **not** evidence that the CFD physics reproduces an experiment, a
theory, or another code.

Scientific validation and accuracy evidence live in
[`VALIDATION.md`](../VALIDATION.md).

**Evidence tiers** (decreasing strength):

* ***Exact-invariant*** — the discretisation satisfies an algebraic identity
  exactly, so the reference answer is known a priori to be zero change and the
  only admissible residual is floating-point round-off. The strongest kind of
  verification evidence available, because there is no modelling error to hide a
  coding error behind. It is also the narrowest: an exact invariant says nothing
  about accuracy.
* ***Self-consistency*** — the same problem solved two ways (two partitions, two
  schemes) must agree. Catches plumbing bugs; cannot catch a shared error in
  both paths.
* ***Analytical*** — a closed-form reference solution. Used here only as the
  *vehicle* for gate 3; the accuracy claim it supports lives in `VALIDATION.md`.

Every entry below states its pass band, where that band comes from, the measured
result, and plainly where the test is weak.

> **A note on how the bands were set.** Each band was derived from a round-off
> model *before* the first run and has not been moved since. The model: the
> per-step floating-point residual of a telescoping sum over `N_f` faces is
> `~ sqrt(N_f)·ε` with `ε = 2.22e-16`, accumulating as a random walk over `N_s`
> substeps to `~ sqrt(N_s · N_f)·ε`. For the largest case here (`N_f ≈ 5.3e4`,
> `N_s = 3000`) that bound is `≈ 2.8e-12`; the bands sit one decade above it.
> Every measurement below came in between one and four *orders of magnitude*
> under its band, so no band is load-bearing at the margin.

---

## Numerical verification

### Free-stream preservation on the uniform FIELD mesh

**Evidence tier: exact-invariant.** For a spatially constant state `u₀` every
numerical flux is the exact physical flux `F(u₀)·n`, so the discrete divergence
is `Σ_f F(u₀)·n_f A_f = F(u₀) · Σ_f n_f A_f = 0` — a closed cell surface has zero
vector area. This is the fixed-grid form of the geometric conservation law
(Thomas & Lombard, *Geometric conservation law and its application to flow
computations on moving grids*, AIAA J. **17**(10):1030–1037, 1979). A wrong face
area, a flipped normal, or a limiter that manufactures a slope on constant data
breaks it immediately.

[`bench_verification`](./) runs a uniform flow **oblique to the
grid** — `U = (103, 71, 37) m/s` in air at 1 atm, direction cosines all distinct
and irrationally related so nothing can cancel against a mesh axis — on a
32×32×8 cubic-cell mesh for **1000 SSP-RK3 steps** (3000 substeps), on six
scheme/boundary combinations.

**Pass band:** max relative per-component drift `≤ 1e-12`.

**Result: PASS.** All six cases drift by exactly `1.633901e-16`:

| scheme | boundaries | max relative drift |
|---|---|---|
| HLLC | triply periodic | `1.633901e-16` |
| Rusanov | triply periodic | `1.633901e-16` |
| MUSCL+HLLC, minmod | triply periodic | `1.633901e-16` |
| MUSCL+HLLC, monotonized-central | triply periodic | `1.633901e-16` |
| HLLC | transmissive | `1.633901e-16` |
| MUSCL+HLLC, minmod | transmissive | `1.633901e-16` |

That number is not approximately round-off; it **is** one unit in the last place
of `ρv = 1.225 × 71 = 86.97500000000001`, whose ulp is `1.4210854715202004e-14`,
i.e. `1.63390108826697355e-16` relative — matching the measurement to all 18
printed digits. The entire 1000-step drift of the whole field is a single ulp in
one momentum component. The six cases agreeing bit-for-bit is itself the expected
result and a check in its own right: on constant data HLLC, Rusanov and both
MUSCL limiters must all reduce to the same physical flux, and they do.

**Where this is weak.** It is a *static Cartesian* mesh — the easy half of the
geometric conservation law. The hard half (curvilinear or deforming grids, where
the metric identities close only if areas and normals are computed consistently)
is not tested anywhere in this repo. And the gate says nothing about accuracy: a
scheme that returned `u₀` for every input would pass it perfectly.

![Free-stream preservation](plots/freestream_preservation.png)

### Free-stream preservation across p4est refinement jumps

**Evidence tier: exact-invariant.** The same identity, with the sharper
requirement that at a 2:1 coarse/fine interface the four fine sub-face areas
telescope exactly to the coarse face area. A dropped sub-face, a
double-counted one, or a mis-signed coarse-side scatter cannot cancel here.

Same free stream, same 1000 SSP-RK3 steps, on a p4est forest of 8×8×2 base trees
over `[0,1]²×[0,0.25]`, in two refinement patterns × two fluxes, at `np = 1` and
`np = 2`:

* **`slab-2jump`** — level 2 for `x < 0.5`, level 1 for `0.5 ≤ x < 0.75`, level 0
  beyond: two planar 2:1 jumps normal to `x` while the flow is oblique to `x`.
  4384 cells, 320 coarse/fine faces.
* **`checkerboard`** — every other base cell refined one level, coarse/fine
  interfaces blanketing the domain. 576 cells, 896 coarse/fine faces.

**Pass band:** max relative per-component drift `≤ 1e-12`, plus preconditions
that the forest really carried coarse/fine faces and — at `np > 1` — that at
least one of them straddled the partition.

**Result: PASS.** All eight case/rank-count combinations (4 cases × 2 rank counts) drift by exactly
`1.633901e-16`, bit-identical to the uniform-mesh result: adding two refinement
jumps to the mesh does not add one ulp of error to a free stream. At `np = 2`
the checkerboard put **128 coarse/fine faces across the partition boundary** on
each of its two flux cases (256 summed over the two, which is what the
`cross_rank_cf_faces_total` row reports), so
the cross-rank coarse/fine seam is covered, not assumed.

**Where this is weak, and one thing worth recording.** The `slab-2jump` geometry
turned out to be unable to verify the *cross-rank* seam on its own: p4est's
space-filling-curve cut at `np = 2` does not cross those jump planes at all
(measured: zero cross-rank coarse/fine faces). The checkerboard pattern exists
precisely to force the issue, the same trick
[`p4est_multirank`](../p4est_multirank/) uses. A gate that had only run the slab
geometry would have looked like multi-rank AMR coverage and been vacuous. Beyond
that: first-order only — `MusclPlugin` is bounded to `CartesianMesh`, which
`field_p4est::ForestMesh` does not implement, so MUSCL across a refinement jump
is untested; and the forest is static, so no regrid or solution transfer is
exercised.

**The gate is step-size-independent, and that was tested by accident.** This
branch was rebased onto a `main` that had meanwhile replaced
`cfl_generic_system`'s signal-speed estimate — the forest CFL path this gate
runs on — changing the time step it takes. The re-run moved every `final_time`
on this gate by a factor of **1.1464187904740288** and left `max_rel_drift`
**bit-identical** at `1.633901e-16`. The factor is the closed-form ratio of the
two formulae on a cube,

```text
    3(|V| + a)  /  [(|u| + a) + (|v| + a) + (|w| + a)]
        = (391.38 + 3a) / (211 + 3a) = 1.1464187904740069,   a = 340.2940 m/s
```

matching the measurement to 13 significant figures. So the 15 % larger step is
fully accounted for by the intended change, and a free stream stays a free
stream independently of `dt` — which is what an exact invariant should do, and
is now evidence rather than an assumption. It also means this gate is insensitive
to the CFL number and would not catch a stability regression; that is
[`bench_cfl_consistency`](../bench_cfl_consistency/)'s job.

### Discrete conservation in a closed box

**Evidence tier: exact-invariant** for mass and energy; the momentum row is split
(see below). Interior faces are scattered twice with opposite sign, so
`Σ_c V_c du_c/dt` telescopes to the boundary flux alone (LeVeque, *Finite Volume
Methods for Hyperbolic Problems*, CUP 2002, §4.1). With slip walls the wall mass
and energy fluxes are identically zero.

An off-centre smooth pressure/density blob (peak 5× ambient `p`, 3× ambient
`ρ`, at rest — the taper carries `p = p₀(1 + 4s)` and `ρ = ρ₀(1 + 2s)` with
`s ∈ [0,1]`) relaxes for **1000 SSP-RK3 steps** in a 32×32×8 box, under HLLC, Rusanov
and MUSCL+HLLC/minmod, in a slip-wall box and in a triply periodic one.

**Pass band:** relative drift of each conserved total `≤ 1e-11` (mass and energy
normalised by themselves; momentum, which starts at exactly zero, by `M₀·a₀`).

**Result: PASS.**

| scheme | box | mass | momentum (worst component) | energy |
|---|---|---|---|---|
| HLLC | slip wall | `1.99e-13` | `6.02e-3` *(diagnostic)* | `6.11e-14` |
| HLLC | periodic | `2.00e-13` | `2.33e-18` | `6.37e-14` |
| Rusanov | slip wall | `1.92e-13` | `7.75e-4` *(diagnostic)* | `4.83e-14` |
| Rusanov | periodic | `2.11e-13` | `1.94e-18` | `6.30e-14` |
| MUSCL+HLLC/minmod | slip wall | `1.92e-13` | `6.68e-3` *(diagnostic)* | `5.30e-14` |
| MUSCL+HLLC/minmod | periodic | `1.99e-13` | `5.58e-17` | `5.81e-14` |

**The momentum finding.** Total momentum in a slip-wall box is **not** a
conserved quantity and must not be gated as one: the walls exert a real pressure
impulse, `dP/dt = -∮ p n dA`. The measurement says so unambiguously — `6e-3`
relative, nine orders of magnitude above round-off, and *correct*. A gate that
had demanded round-off momentum drift in a slip-wall box would either have
failed a healthy solver or, with a symmetric initial condition, have silently
degenerated into a test of the discretisation's left–right symmetry. So the
slip-wall box gates mass and energy and records momentum as a diagnostic, and
the momentum half of the conservation statement is carried by the **periodic**
box, which has no boundary at all and lands at `1e-17`–`1e-19`.

**The gate has teeth.** A negative control injects a `1e-13`-per-step mass leak
into the identical slip-wall HLLC problem; it reaches `9.97e-11`, a decade over
the band, and is correctly reported `FAIL`. The control is run by `sweep.py`
every time and the sweep fails if the band is *not* tripped.

**Where this is weak.** Both boxes are serial, so none of this is multi-rank
conservation evidence (that is [`p4est_multirank`](../p4est_multirank/)'s global
mass check, at a looser `1e-10` band over 40 steps). The periodic box is
serial-*only* by construction: FIELD carries no periodic rank-wrap exchange and
`cfd_boundary::validate_periodic_mesh` refuses a decomposed periodic mesh rather
than wrap rank-local data, so the momentum gate can never be run under MPI as
written. Inviscid only — viscous fluxes are not in this gate. And "conserved to
round-off" is not "accurate": a badly dissipative scheme conserves mass
perfectly.

![Conservation drift](plots/conservation_drift.png)

---

## Parallel correctness

### MPI rank-count invariance of the isentropic vortex

**Evidence tier: self-consistency.** Partitioning is a software decision. The
same problem at 1, 2 and 4 ranks must give the same answer to round-off, or
every MPI number in this repo is unmoored.

The Shu isentropic vortex (Shu, ICASE Report 97-65, 1998, §4.1) on a 64×64×1
uniform FIELD mesh over `[0,10]²`, HLLC + SSP-RK3, CFL 0.4, 300 steps to
`t ≈ 3.1186`, transmissive sides. FIELD's `UniformMeshPlugin` factors the rank
count into a process grid and rebuilds the local partition, so one source runs at
`[1,1,1]`, `[2,1,1]` and `[2,2,1]`. Each rank dumps its owned cells keyed by a
**partition-independent global `(gi, gj)` label** recovered from the centroid;
`sweep.py` merges them, checks no cell is owned twice and the label sets are
identical, then compares all five conserved components cell by cell against the
1-rank trajectory.

**Pass band:** relative disagreement `≤ 1e-12`, on the per-cell field, on the
globally reduced L1 density error, and on the final time.

**Result: PASS.**

| ranks | decomposition | halo cells received | L1 density error |
|---|---|---|---|
| 1 | `[1,1,1]` | 0 | `1.02512163123213811e-2` |
| 2 | `[2,1,1]` | 256 | `1.02512163123212735e-2` |
| 4 | `[2,2,1]` | 512 | `1.02512163123212510e-2` |

| comparison vs 1 rank | 2 ranks | 4 ranks |
|---|---|---|
| max relative per-cell field deviation | `3.33e-15` | `4.76e-15` |
| relative L1-error disagreement | `1.05e-14` | `1.27e-14` |
| relative final-time disagreement | `0` (exact) | `1.42e-16` |
| components bit-identical to serial | 34.6 % | 33.7 % |

The residual is summation order, not physics: the per-cell flux scatter visits a
cell's faces in a partition-dependent order, and the L1 norm is reduced per rank
before the global sum. That the timestep agrees to `0` at `np = 2` and `1` ulp at
`np = 4` is the expected behaviour of `cfl_system`, whose global `min` over local
`max`es is reduction-order-independent by construction. The halo counts are
recorded as a precondition so a multi-rank run that exchanged nothing cannot
pass vacuously.

**Where this is weak.** Four ranks on one box: this is decomposition invariance,
not scaling, and every rank shares one node's memory system. Only the uniform
mesh and only first-order HLLC — MUSCL is deliberately excluded because FIELD's
halo fills axis ghost slabs but not corner ghosts, so a reconstruction needing a
slope *at* a rank-boundary ghost cell has no transverse neighbour there; whether
MUSCL is rank-invariant is **not established by this gate and should not be
assumed**. The decompositions reachable from 1/2/4 ranks on a 64×64×1 grid are
all slab or 2×2 cuts; no 3-D rank grid and no odd rank count is covered. And
transmissive, not periodic, sides — for the reason given above.

![Rank-count invariance](plots/rank_invariance.png)

---

## Where these numbers came from

| gate | host | arch / toolchain |
|---|---|---|
| all three, full sweep | elizabeth-hpc (`build`/`sim` queues) | x86_64 Linux, rustc 1.96.1, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| free-stream (uniform mesh) | `Elizabeths-Mac-Mini` via `mac-run`, 37 s | arm64 Darwin, rustc stable |
| conservation + negative control | `Elizabeths-Mac-Mini-2` via `mac-run`, 30 s | arm64 Darwin, rustc stable |
| re-run after rebase onto `main`, 2026-12-05: all three, full sweep, 102/102, 3 min 13 s | elizabeth-hpc (`sim` queue) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| re-run after rebase onto `main`, 2026-12-05: free-stream + conservation + control, 70/70, 48 s | `mini-1` via `mac-run` | arm64 Darwin, rustc stable |
| independent re-run from a clean worktree (no `target/`), 2026-12-05: all three, full sweep, 102/102, 2 min 11 s | elizabeth-hpc (`build` queue, job 6516) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| independent re-run, 2026-12-05: free-stream + conservation + control, 70/70, 103 s | `mini-2` via `mac-run` | arm64 Darwin, rustc stable |
| re-run on the rebase onto `main` tip `315831b` (adds `crates/cfd_diag`), 2026-12-05: all three, full sweep, 102/102 | elizabeth-hpc (`build` queue, job 6585) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| re-run on the same rebase, 2026-12-05: free-stream + conservation + control, 57/57, 46 s | `mini-2` via `mac-run` | arm64 Darwin, rustc stable |
| final confirmation re-run, 2026-12-05: all three, full sweep, 102/102, 2 min 31 s — regenerated CSVs and plots came back **byte-identical** to the committed ones (`git status` clean) | elizabeth-hpc (`build` queue, job 6653) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| final confirmation re-run, 2026-12-05: free-stream 12/12 + conservation 45/45 + control, 48 s | `mini-1` via `mac-run` | arm64 Darwin, rustc stable |
| re-run after rebase onto `main` tip `9f27474` (lands the `cfl_generic_system` change above), 2026-12-05: all three, full sweep, 102/102, 2 min 25 s | elizabeth-hpc (`build` queue, job 6717) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| re-run on the same rebase, 2026-12-05: free-stream 12/12 + conservation 45/45 + control, 70/70, 52 s | `mini-2` via `mac-run` | arm64 Darwin, rustc stable |
| re-run after rebase onto `main` tip `f8f318e` (lands the conservative viscous energy flux), 2026-12-05: all three, full sweep, 102/102, 2 min 39 s — regenerated CSVs **and** plots came back **byte-identical** to the committed ones (`git status` clean), so that change provably does not touch these inviscid gates | elizabeth-hpc (`build` queue, job 6817) | x86_64 Linux, OpenMPI, p4est at `$HOME/.local/p4est-validation` |
| re-run on the same rebase, 2026-12-05: conservation 45/45 + negative control | `mini-2` via `mac-run` | arm64 Darwin, rustc stable |

The gates that need p4est or `mpirun` are **Linux-only on this fleet** — neither
Mac mini has p4est installed — so the AMR and rank-invariance results have no
second-architecture confirmation. On the `f8f318e` rebase the free-stream
gate's macOS leg was *not* re-run: both Mac minis were saturated (4/4 and 5/4
slots) by other fleet jobs and the queued `mini-1` run never got a slot, so it
was cancelled rather than left waiting. The cross-architecture free-stream
result below is therefore from the earlier rebases, not from `f8f318e`; the
Linux leg on `f8f318e` reproduced byte-identically, which is what establishes
that rebase.

The cross-architecture checks that were possible are worth stating exactly,
because the two gates behave differently and that difference is informative.

*Free-stream preservation is bit-identical across architectures*: all six cases
on arm64 Darwin returned `1.6339e-16`, the same single ulp of `ρv` as on
x86_64 Linux, 12/12 checks passed. That is what a free stream should do — the
arithmetic never accumulates anything but the representation of `u₀` itself, so
there is nothing for FMA contraction or libm to disagree about.

*Conservation drift is not bit-identical, and should not be*: the macOS run
passed 45/45 with the negative control tripping identically, but e.g.
HLLC/periodic `momentum_x` is `2.33e-18` on Linux against `9.42e-19` on macOS,
and HLLC/slipwall `momentum_z` `4.59e-18` against `1.60e-18`, while mass and
energy agree to the printed digits (`1.99e-13`, `6.11e-14`). These quantities
*are* accumulated round-off over a thousand steps of real flow, so FMA
contraction and libm differences move them — by a factor of a few, inside a band
set two decades up. It is why the bands sit where they do rather than at the
measurements.

## How to reproduce

```bash
source ~/projects/.build-env
export P4EST_PREFIX=$HOME/.local/p4est-validation   # gates 1b + 3 only
$BENCH_PYTHON examples/bench_verification/sweep.py
```

Prints `ALL CHECKS PASSED` and exits 0. Without a p4est install or `mpirun` the
AMR and rank-invariance gates report **SKIPPED** and the rest still run; a skip
is never counted as a pass. Individual gates:

```bash
cargo run --release --example bench_verification -- freestream-uniform
cargo run --release --example bench_verification -- conservation
cargo run --release --example bench_verification -- conservation-control
mpirun -np 2 target/release/examples/bench_verification freestream-amr     # mpi_backend
mpirun -np 4 target/release/examples/bench_verification vortex-ranks       # mpi_backend
```

## What is not verified here

* **No curvilinear, stretched or moving-grid free-stream check.** Everything
  above is a static Cartesian or static octree mesh with cubic cells. The
  geometric conservation law on a deforming grid — the case that matters for the
  moving-body and re-entry work — has no gate.
* **No viscous conservation check.** All three gates are inviscid Euler.
* **No MUSCL under MPI.** Blocked by a real substrate limit (axis-only halo
  ghosts), not by choice, and stated above rather than papered over. The other
  half of this bullet — *no MUSCL across a refinement jump* — **is now covered**,
  by [`bench_amr_interface_order`](../bench_amr_interface_order/VERIFICATION.md)
  below, and the `CartesianMesh`-bound reason given for it here was **stale**:
  `field_p4est::ForestMesh` does implement `CartesianMesh` at the pinned FIELD
  commit. See that section.
* **No multi-rank conservation at this tightness.** The 1e-11/1000-step
  conservation gate is serial; the multi-rank mass check in
  [`p4est_multirank`](../p4est_multirank/) runs 40 steps at `1e-10`.
* **No IBM, no coupling, no chemistry.** These gates cover the finite-volume
  core only.
* **These are not accuracy claims.** Order-of-accuracy evidence lives in
  `crates/cfd_solver/tests/isentropic_vortex_convergence.rs` and
  `isentropic_vortex_muscl_convergence.rs` and is indexed from
  [`VALIDATION.md`](../VALIDATION.md).
