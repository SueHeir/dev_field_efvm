# `bench_verification` — free-stream preservation, discrete conservation, rank-count invariance

Three **verification** gates for the dev_field_efvm finite-volume core. They do
not compare against an experiment or an outside solver; they compare against
properties the discretisation is supposed to satisfy *exactly*, where the right
answer is known a priori to be "nothing changed". That is what makes them sharp:
there is no modelling error to hide a coding error behind.

The written-up evidence — tier, pass band and weakness per entry — is
[`examples/VERIFICATION.md`](../VERIFICATION.md). This file is the operating
manual.

```bash
source ~/projects/.build-env
export P4EST_PREFIX=$HOME/.local/p4est-validation     # for gates 1b + 3
$BENCH_PYTHON examples/bench_verification/sweep.py
```

`sweep.py` builds, runs every gate, performs the cross-rank-count comparison
(which only it can see), regenerates the three committed plots, and prints
`ALL CHECKS PASSED` / `CHECKS FAILED` with an exit code to match. Without a
p4est install or `mpirun` it reports gates 1b and 3 as **SKIPPED** and still
gates the rest; a skip never counts as a pass.

## What each gate does

### Gate 1 — free-stream preservation

A spatially constant state `u₀` makes every numerical flux the exact physical
flux `F(u₀)·n`, so the discrete divergence is
`Σ_f F(u₀)·n_f A_f = F(u₀) · Σ_f n_f A_f = 0`: a closed cell surface has zero
vector area. The residual must therefore be pure round-off. This is the geometric
conservation law (Thomas & Lombard, AIAA J. **17**(10):1030–1037, 1979) in its
fixed-grid form, and it is the single sharpest test of face geometry plus flux
scatter — a wrong area, a flipped normal, a dropped coarse/fine sub-face, or a
limiter that manufactures a slope on constant data all show up at once.

The free stream is **oblique to the grid**: `U = (103, 71, 37) m/s` in air at
1 atm. All three direction cosines are distinct and irrationally related, so no
component can cancel against a mesh axis or a face diagonal by accident, and
every component has a non-zero reference for the relative-drift normalisation.

| sub-case | mesh | schemes |
|---|---|---|
| `freestream-uniform` | 32×32×8 cubic cells, `h = 1/32`, 2 ghost layers | HLLC, Rusanov, MUSCL+HLLC/minmod, MUSCL+HLLC/MC — each with triply-periodic and with transmissive sides |
| `freestream-amr` | p4est forest, 8×8×2 base trees over `[0,1]²×[0,0.25]` | HLLC, Rusanov on two refinement patterns |

The two AMR refinement patterns:

* **`slab-2jump`** — level 2 for `x < 0.5`, level 1 for `0.5 ≤ x < 0.75`, level 0
  beyond: two clean planar 2:1 jumps, normal to `x` while the flow is oblique to
  `x`. 4384 cells, 320 coarse/fine faces.
* **`checkerboard`** — every other base cell refined one level, so coarse/fine
  interfaces blanket the domain. 576 cells, 896 coarse/fine faces. This one
  exists because **p4est's space-filling-curve cut at `np = 2` does not cross the
  slab jump planes** — measured, zero cross-rank coarse/fine faces — so the slab
  geometry alone cannot verify the cross-rank coarse/fine seam. The checkerboard
  puts 128 coarse/fine faces across the partition at `np = 2` (the
  `cross_rank_cf_faces_total` row sums that over the two flux cases, hence 256).

### Gate 2 — discrete conservation

Interior faces are scattered twice with opposite sign, so `Σ_c V_c du_c/dt`
telescopes to the boundary flux alone (LeVeque, *Finite Volume Methods for
Hyperbolic Problems*, CUP 2002, §4.1). With slip walls the wall mass and energy
fluxes are identically zero, so total mass and energy are exact invariants of the
discrete system.

**Momentum in a slip-wall box is not.** The walls exert a real pressure impulse,
`dP/dt = -∮ p n dA`. The measurement confirms it: the slip-wall momentum drift is
`≈ 6e-3` relative — nine orders of magnitude above round-off, and *correct*. So
the slip-wall box gates mass and energy, momentum is recorded as a **diagnostic**
there, and a second, triply **periodic** box — which has no boundary at all —
gates all five components including momentum. Both boxes run HLLC, Rusanov and
MUSCL+HLLC/minmod.

The initial condition is an **off-centre** smooth (cosine-tapered) blob at rest,
centred at `(0.37, 0.44, 0.5)` of the domain extent with radius `0.18 Lx`,
carrying a peak 5× ambient pressure and 3× ambient density (`p = p₀(1 + 4s)`,
`ρ = ρ₀(1 + 2s)`, `s ∈ [0,1]`). Off-centre on purpose: a
centred blob would make the net wall impulse vanish by symmetry and the momentum
row would be measuring the symmetry of the discretisation rather than
conservation. Smooth rather than a top-hat so MUSCL's limiter works on real
gradients instead of sitting pinned at zero slope.

A **negative control** (`conservation-control`) injects a `1e-13`-per-step mass
leak into the same problem and requires the band to be tripped; it reaches
`9.97e-11`, a decade above the band. Its own CSV row is a deliberate `FAIL` and
is excluded from the pass tally.

### Gate 3 — MPI rank-count invariance

The Shu isentropic vortex (ICASE Report 97-65, 1998, §4.1) on a 64×64×1 uniform
FIELD mesh over `[0,10]²`, HLLC + SSP-RK3, CFL 0.4, 300 steps, run at 1, 2 and 4
ranks. FIELD's `UniformMeshPlugin` factors the rank count into a process grid and
rebuilds the local partition, so the same source runs at every decomposition:
`[1,1,1]`, `[2,1,1]`, `[2,2,1]`.

Each rank dumps its owned cells keyed by a **global** `(gi, gj)` label recovered
from the cell centroid, which is partition-independent. `sweep.py` merges the
dumps, checks the label sets are identical and no cell is owned twice, and
compares every conserved component against the 1-rank trajectory, plus the
globally reduced L1 density error and the final time.

Sides are transmissive, not periodic: FIELD carries no periodic rank-wrap
exchange, and `cfd_boundary::validate_periodic_mesh` refuses a decomposed
periodic mesh rather than silently wrapping rank-local data. The vortex stays
≳4 core radii from every wall, so zero-gradient faces inject nothing measurable.

## Pass bands

Declared in `main.rs` as constants, derived from a round-off model before any run
and never adjusted to fit a measurement. The model: the per-step floating-point
residual of a telescoping sum over `N_f` faces is `~ sqrt(N_f)·ε`
(`ε = 2.22e-16`), accumulating as a random walk over `N_s` substeps as
`~ sqrt(N_s · N_f)·ε`. For the largest case (`N_f ≈ 5.3e4`, `N_s = 3000`) that is
`≈ 2.8e-12`. Bands sit one decade above.

| band | value | applies to |
|---|---|---|
| `BAND_FREESTREAM` | `1e-12` | max relative per-component drift after 1000 steps |
| `BAND_CONSERVATION` | `1e-11` | relative drift of a conserved total after 1000 steps |
| `BAND_RANK_INVARIANCE` | `1e-12` | relative disagreement between rank counts |

Every gate also carries **preconditions** that fail the run if it was vacuous:
the full step count completed, density stayed positive, the blob was really in
the box at `t = 0` (`initial_rho_spread > 0.5`), the field was still
meaningfully non-uniform at the end (`dynamics_nonvacuous > 1e-3`), the forest
really had coarse/fine faces, a multi-rank forest run really had at least one of
them across the partition, a multi-rank vortex run really exchanged halo cells,
and the merged cell labels really covered the whole global grid.

> The `initial_rho_spread` precondition exists because the first version of this
> file centred the blob at `0.5·Lx` on *every* axis, which put it outside a
> 32×32×8 box. Everything conserved perfectly, and it meant nothing.

## Where the machinery lives

This example owns its bands, its problems and its physics. The two reusable
pieces it used to carry inline were harvested on 2026-12-05 and are now shared,
with unit tests of their own:

| was | now | tested by |
|---|---|---|
| `struct Results` — the `check` / `note` / `require` row kinds and the CSV | [`cfd_verify`](../../crates/cfd_verify/README.md) | `crates/cfd_verify/src/lib.rs` tests, including that a `require` row with no data FAILS rather than passing vacuously, and that a gate with no gated rows at all is not a PASS |
| `max_rel_drift`, `totals`, `rho_stats` | `cfd_solver::diagnostics` | `crates/cfd_solver/src/diagnostics.rs` tests, including that each reduction skips halo cells wherever they sit in the flat layout |

The bands above stayed here: the sink is generic machinery, a band is a claim
about *this* discretisation. `examples/p4est_multirank` and
`examples/restart_determinism` now use the same `cfd_solver::diagnostics`
reductions, and every gate's printed output and every result CSV was captured
before and after the move and diffed: 19 CSVs at full `{:.17e}` and 15 stdout
transcripts, all byte-identical, all exit codes unchanged. The raw evidence and
the scripts that regenerate it are in
[`harvest-proof/`](harvest-proof/README.md); the write-up is in
[`../VERIFICATION.md`](../VERIFICATION.md).

## Results

`results/*.csv` carry `gate,case,metric,value,band,status` at full `{:.17e}`
precision; `results/vortex_np*_rank*.csv` are the raw field dumps and
`results/rank_invariance.csv` is the cross-rank comparison. See
[`../VERIFICATION.md`](../VERIFICATION.md) for the numbers and their reading.

![Free-stream preservation](plots/freestream_preservation.png)

![Conservation drift](plots/conservation_drift.png)

![Rank-count invariance](plots/rank_invariance.png)

## Where these gates are weak

* **Every gate is inviscid, Cartesian and fixed-grid.** No viscous terms, no
  stretched or curvilinear mesh, no moving grid, no immersed boundary, no
  regrid. Free-stream preservation on a *static Cartesian* mesh is the easy half
  of the geometric conservation law; the hard half — a deforming or curvilinear
  grid, where the metric identities only close if the areas are computed
  consistently — is not tested here at all.
* **Gate 1 says nothing about accuracy.** A scheme that returned `u₀` for every
  input would pass it perfectly. The accuracy evidence is the isentropic-vortex
  order-of-accuracy gates in `crates/cfd_solver/tests/`.
* **Gate 2's periodic box is serial-only**, so the momentum half of the
  conservation statement has no multi-rank coverage.
* **MUSCL is only gated on the uniform mesh.** `MusclPlugin` is bounded to
  `CartesianMesh`, which `field_p4est::ForestMesh` does not implement, so the AMR
  gate runs first-order only. MUSCL is also not covered by gate 3: FIELD's halo
  fills axis ghost slabs but not corner ghosts, so a reconstruction that needs a
  slope *at* a rank-boundary ghost cell has no transverse neighbour there.
* **Gate 3 reaches 4 ranks on one box.** It is a decomposition-invariance check,
  not a scaling or large-rank-count check, and every rank shares one node's
  memory system.
* **Round-off bands are architecture-dependent.** The committed numbers are from
  x86_64/Linux. Re-run on arm64/Darwin (both Mac minis, via `mac-run`), the
  free-stream result is bit-identical and the conservation drifts move by a
  factor of a few — inside a band set two decades up. A target with different
  FMA contraction could sit elsewhere inside the band again.
