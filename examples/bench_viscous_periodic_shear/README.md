# `bench_viscous_periodic_shear` — the viscous operator's conservation, with no wall to hide behind

**Evidence tier: exact-invariant.** A triply periodic box has no boundary at
all, so total mass, **all three** momentum components and total energy are exact
invariants of the discrete finite-volume system — not approximations, not
"approximately conserved", exact up to floating-point round-off. There is no
experiment, no reference solution and no tolerance chosen by taste: the correct
answer is *no change*, and the pass band is a round-off model in cell count and
step count, written down in closed form before the first run.

| | |
|---|---|
| binary | `mpirun -np <k> target/release/examples/bench_viscous_periodic_shear --mode {shear,leaky,predicate} ...` (needs `--features mpi_uniform`) |
| driver | `$BENCH_PYTHON examples/bench_viscous_periodic_shear/sweep.py [--run]` |
| evidence | `out/json/*.json` (one record per case), `out/gates.csv` (every verdict), `plots/*.png` (committed) |
| rank ladder | 1, 2, 4, 8 MPI ranks, two mesh levels (`n = 32³`/400 steps and `n = 64³`/800 steps — the same physical time) |
| hosts | both Mac minis (`Elizabeths-Mac-Mini-1`/`-2`, `aarch64-apple-darwin`) via `~/projects/fleet/bin/mac-run`; the host is recorded in every JSON |
| result | **FAIL** — §5 |

**Status: FAIL.** 15 of 108 gated checks fail, and every one of them is the
**energy** row: `|ΔE|/E₀` reaches `1.20e-7` against a declared band of
`2.45e-11`, i.e. **4900× over**, at `n = 32³` on 8 ranks. **Mass and all three
momentum components PASS at every rank count on both mesh levels**, at `3e-14`
to `2.5e-12`. The band was declared before the first run and is not moved. §5
has the numbers, §7 the diagnosis: the drift is localised to the viscous energy
flux (the same box with the viscous term switched off conserves energy to
`8.4e-14`), the mechanism is identified, and §7.1 gives a minimal reproducer
that needs no time integration at all. One further FAIL, on `G3 initial_mass`,
is a band-derivation error of this benchmark's own and is recorded as such in
§7.2 rather than papered over.

§6 is the honest weakness section and it is not short — a periodic box is the
*easiest* conservation test there is, and nothing here says anything about a
wall.

---

## 1. Why this benchmark exists

Three things had to be true before it could be written, and the third was
missing until 2026-12-05.

**(a) A wall gives the energy row a free pass.** The conservation gate in
[`bench_verification`](../bench_verification/) and the walled box of
`bench_viscous_conservation` both sit inside slip or adiabatic walls. An
adiabatic no-slip wall has zero mass flux and zero heat flux *by construction*,
so total energy comes out invariant whether or not the viscous energy flux
`Σ_i τ_{i,d} ū_i − q_d` is assembled conservatively: the only faces where it
could fail to telescope have been zeroed. That is exactly the term that was
missing from the solver until `cfd-efvm-viscous-dissipation-term` added
`Φ = τ:∇u`, and a walled box could not have detected its absence.

**(b) A wall makes momentum un-gateable.** A wall exerts a real pressure and
shear impulse, `dP/dt = −∮(p n − τ·n) dA`, so total momentum in a walled box is
*not* an invariant. `bench_verification` says so explicitly and records its
slip-wall momentum row as a **diagnostic**, nine orders of magnitude above
round-off and correct. The momentum half of the conservation statement therefore
has to come from a boundary-free box.

**(c) FIELD could not decompose a periodic box, and `cfd_boundary` refused to
try.** `bench_verification`'s periodic arm is serial-*only*: FIELD's halo plan
joined adjacent subdomains but carried no periodic rank-wrap, and
`cfd_boundary::validate_periodic_mesh` refused a decomposed periodic mesh
outright rather than let a rank-local slab copy masquerade as a global periodic
boundary. That refusal was correct and it was also a hard blocker: *every*
periodic benchmark in the repo was pinned to one rank.

`cfd-field-periodic-rank-wrap-halo` landed `HaloPeriodicity` in `field_core` on
2026-12-05 (`UniformMesh::try_from_config_decomposed_periodic`,
`UniformMeshPlugin::with_halo_periodicity`, `HaloPlan::local_copies`,
`HaloPlan::periodicity`), with a 1..8-rank bitwise ladder of its own
(`field_core/tests/periodic_halo_ladder.rs`). This goal fixes the predicate
against that contract and then uses it. §3 is the predicate; §4 is the problem.

---

## 2. The problem

A cube `[0, L]³` with `L = 1 m`, **periodic on all three axes**, filled with air
(`γ = 1.4`, `R = 287.058 J/kg·K`) at uniform `ρ₀ = 1.225 kg/m³` and
`p₀ = 101325 Pa`, carrying a sinusoidal shear layer plus two cross modes on top
of a uniform drift. With `k = 2π/L`:

```text
  u_x(x,y,z) = U₀ + A sin(k y) · (1 + α cos(k z))
  u_y(x,y,z) = V₀ + A α sin(k x) cos(k z)
  u_z(x,y,z) = W₀ + A α sin(k x) sin(k y)

  A = 34 m/s      (M ≈ 0.1 against a₀ ≈ 340 m/s)
  α = 0.4
  (U₀, V₀, W₀) = (17, 11, 7) m/s
```

Each term is a product of sines and cosines of `k x_i`, so the field and every
derivative of it are exactly `L`-periodic on every axis.

**Why these three terms and not one.** Three separate requirements:

1. **Every off-diagonal `∂u_i/∂x_j` must be non-zero.** A bare 1-D shear
   (`u_x = A sin k y`, `v = w = 0`) has a live `∂u_x/∂y`, but that derivative is
   *invariant along x and z* — exactly the axes a rank split cuts. The tangential
   face gradients inside `assemble_viscous` are averages of the two adjacent
   cells' centred gradients, and a ghost cell has none, so a ghost-side face
   takes its tangential gradient one-sided. With a 1-D profile the one-sided
   value equals the two-sided one *by accident*, and the gate would be blind to
   the very thing it has to cover. Here every component depends on at least two
   coordinates, so no such accident is available.
2. **`∇·u ≠ 0`.** `∇·u = A α k sin(k x)(sin(k y) − sin(k z))`, so the
   `−⅔ μ (∇·u) δ_ij` term of the Newtonian stress is exercised rather than
   bypassed. Poiseuille, Couette and plane shear — the repo's other viscous
   gates — are all provably divergence-free and do not touch it.
3. **A non-zero uniform drift.** Without it the shear layer alone gives
   `p_x = p_y = p_z = 0` to round-off (the midpoint sum of a sine over a whole
   period), and a *relative* drift on those rows would be `0/0`. The drift makes
   all three momentum totals `O(ρ₀ U₀ L³)`, which is the same order as a single
   cell's momentum density, so the normalisation is not generous.

**Viscosity: `μ = 0.75 Pa·s`, far above air's `1.8 × 10⁻⁵`.** On purpose, and
this is a real limitation stated up front (§6). The gate has to show that the
*viscous* flux conserves, which means the viscous flux must be large compared
with the round-off floor it is measured against; at air's `μ` the layer would not
decay measurably in any affordable number of steps and the gate would be vacuous
— a statement about a frozen field. `Re = ρ₀ A L/μ ≈ 56`, i.e. laminar and well
resolved at every grid here. [`bench_stokes_first`](../bench_stokes_first/) makes
the same choice for the same reason (`MU = 1`). §4.4 gates non-vacuity
explicitly rather than asserting it.

**Decay.** For a single Fourier mode of an incompressible Stokes flow the
amplitude decays as `exp(−ν k² t)` and the kinetic energy as `exp(−2 ν k² t)`
(Batchelor, *An Introduction to Fluid Dynamics*, CUP 1967, §4.3 — unsteady
unidirectional flow; the sinusoidal profile is the separable solution of
`∂u/∂t = ν ∂²u/∂y²`). That curve is plotted beside the measured kinetic energy
in `plots/ke_decay.png` as a **diagnostic**, not a gate: the run is compressible,
nonlinear and at finite `α`, so exact agreement is not expected and would not be
evidence of anything. What it does show is that the operator is doing the right
order of work.

**Numerics.** HLLC inviscid flux (not Rusanov: Rusanov's tangential dissipation
on a face is `~½ρa·h`, an artificial viscosity above the physical `μ` at these
grids, which would swamp what the gate is about), SSP-RK3, `ng = 2` ghost layers,
**fixed `dt`** computed in code from the analytic initial field and the mesh
spacing at `CFL = 0.35`.

**Why fixed `dt` and not CFL-driven.** A CFL-driven `dt` is
`all_reduce_min(cfl / max_c λ_c)` and is bitwise rank-invariant *while the
solutions agree*. But the known tangential-gradient defect (§6) means the
solutions do **not** stay bitwise equal between rank layouts, so a CFL-driven
`dt` would drift apart between layouts and confound the conservation measurement
with a different step sequence. With a fixed `dt`, any difference in a conserved
total is a conservation error and nothing else.

---

## 3. The predicate that had to be fixed, and exactly what changed

`cfd_boundary::validate_periodic_mesh` was:

```rust
if any_periodic && !mesh.halo_plan().is_serial() { return Err("serial-only ...") }
```

Three things are wrong with that against FIELD's new contract:

* it refuses a decomposed mesh **whose halo plan wraps the periodic axis**, which
  is now a fully supported configuration and the whole point of the goal;
* `HaloPlan::is_serial()` is now `links.is_empty() && local_copies.is_empty()`, so
  a *single-rank* periodic mesh is **not** serial — it carries self-owned local
  copies that must run. The old predicate would have refused it too, on one rank;
* it looked at "is any side periodic" globally rather than per axis, so it could
  not say which axis was the problem.

It is now per axis, and reads: for each axis the BC registry marks periodic,
either FIELD's halo plan wraps that axis (accepted on any rank count — the plan
owns that ghost band, across a rank link where the process grid splits the axis
and as a `HaloLocalCopy` where it does not), or the plan does not wrap it and the
mesh has no halo links at all (accepted — `periodic_wrap_system`'s rank-local
slab copy is then exact). Anything else is refused, naming the axis and how to
build the mesh so the wrap exists.

The matching half: `periodic_wrap_system` now **skips** any axis the halo plan
wraps. It must, and this is the part that would be a silent data corruption if
omitted — the `Halo` phase runs before `Boundary`, so by the time the wrap system
sees a wrapped axis the ghosts already hold the correct owner's data, which under
a rank split is a *different rank's* data than the rank-local opposite slab.

Nothing else in `cfd_boundary` changed. In particular `SubsonicInflow` is owned
by `cfd-efvm-subsonic-inflow-stagnation-bc` and is untouched here.

The FIELD pin moves `8732e027 → 2d9e56c8` to pick up `HaloPeriodicity`. That
bump and this predicate change were verified together on `mini-1`:
`cargo build --release --workspace` clean, `cargo test --release --workspace`
**215 tests passed, 0 failed, across 56 test binaries** — including the 15 in
`cfd_boundary` (6 of them the new truth table). `cargo fmt --check` is red
across this repo for ~hundreds of pre-existing lines including `SubsonicInflow`
itself, so it is not a usable signal for this change and nothing here was
reformatted.

`--mode predicate` measures the resulting truth table rather than asserting it in
prose (gate **G0**), and the same six rows are unit tests in
`crates/cfd_boundary/src/lib.rs`:

| mesh | periodic BC on | accepted | why |
|---|---|---|---|
| undecomposed, no wrap | x | yes | the rank-local slab copy *is* the global wrap |
| 1 rank, `HaloPeriodicity::ALL` | x | yes | plan wraps it; **plan is not `is_serial`** |
| `[2,1,1]`, wrap on x | x | **yes — this row is the fix** | plan owns the band across a rank link |
| `[2,1,1]`, wrap on x | y | no | nothing wraps y and halo links exist |
| `[2,1,1]`, no wrap | x | no | the historical refusal, unchanged |
| `[2,2,2]`, no wrap | *(none)* | yes | no periodic BC, no constraint |

---

## 4. The pass bands, declared before the first run

Every band below is a closed form in **cell count and step count only**. None of
them is hand-picked, none was moved after a measurement, and the same closed form
is written twice — once in `main.rs`, once in `sweep.py` — with `sweep.py`
asserting the two agree to `1e-15` relative before it gates anything.

With `ε = 2.220446049250313e-16` and a headroom factor of `10` (one decade; the
convention [`bench_verification`](../bench_verification/) uses), on a triply
periodic `n³` mesh where **every** face is interior so `N_f = 3n³` and
`N_c = n³`, and `N_sub = 3 × steps` SSP-RK3 substages:

### 4.1 Drift of a conserved total

```text
  band_drift(n, steps) = 10 · ε · ( sqrt(N_sub · N_f) + sqrt(N_c) )
```

Two independent contributions:

1. **Telescoping residual.** Each substage forms, per cell, a sum of face fluxes
   whose exact cancellation *is* conservation. Over `N_f` faces one substage
   leaves `~sqrt(N_f)·ε` relative residual with random signs; accumulated as a
   random walk over `N_sub` substages that is `sqrt(N_sub·N_f)·ε`.
2. **Reduction.** The total is a naive sum of `N_c` per-cell terms followed by an
   MPI all-reduce, worth `~sqrt(N_c)·ε`.

### 4.2 Rank-count invariance of the *initial* totals

```text
  band_rank_initial(n) = 10 · ε · 2 · sqrt(N_c)
```

Nothing has been integrated. The only difference between rank counts is the order
the `N_c` cell contributions are summed in, worth `~sqrt(N_c)·ε` on each side.
This is the sharpest cheap gate in the file: it tests the initial condition, the
decomposition, and the reduction, with no time stepping involved.

### 4.3 Rank-count invariance of the *final* totals

```text
  band_rank_final(n, steps) = 2 · band_drift(n, steps) + band_rank_initial(n)
```

Triangle inequality: each rank count's final total is within `band_drift` of its
own initial total, and the two initial totals are within `band_rank_initial` of
each other. **Read §6.2 before reading this row as rank-invariance of the
solution — it is not.**

### 4.4 Non-vacuity

A conservation gate on a field that is not moving measures nothing. Four floors,
all of which must hold or the case is a FAIL:

* `ke_drop_rel ≥ 0.01` — the kinetic energy must fall by at least 1 % over the
  run, i.e. the viscous operator did real work.
* `band_drift / ke_drop_rel ≤ 1e-3` — that work must be at least a thousand times
  the round-off floor the conservation rows are measured against.
* `max_{i≠j} |∂u_i/∂x_j|` at the end of the run `≥ 0.25 ×` its analytic initial
  value `A k (1+α)` — the tangential derivative must still be live. A tangential
  derivative that had decayed to nothing would make the gate blind to exactly
  the term it exists to cover.
* `min ρ > 0` everywhere, and `steps_completed == steps_requested` with
  `stop_reason == "completed"`. A run cut short by its wall-clock cap is
  **WITHHELD**, never a PASS.

### 4.5 Independent recomputation of the initial totals

`sweep.py` recomputes `(mass, p_x, p_y, p_z, energy)` of the analytic initial
condition from §2's formulas in numpy — cell-centre sampling on the same grid,
numpy's pairwise reduction rather than the solver's naive loop — and compares
against the 1-rank record at `band_rank_initial`. Written from this README, not
from the Rust source. Gate **G5**.

### 4.6 Negative control: does the gate have teeth?

`--mode leaky` runs the identical box with **axis z made zero-gradient instead of
periodic**. A zero-gradient ghost is a bit-copy of its owner, so the z-face flux
is the exact physical flux of the interior state, and with `W₀ = 7 m/s` of drift
that carries mass, momentum and energy straight out of the domain. The control
must miss the band by at least a factor of `10³` (gate **G6**); if it does not,
a PASS in the main gate means nothing and the sweep fails.

---

## 5. Result

Every number below is from `out/gates.csv`, which `sweep.py` regenerates from
`out/json/*.json`. Verbatim run log: `out/recheck.txt`.

### 5.1 The gate: `max |ΔT| / T(0)` over the run

`n = 32³`, 400 steps, band `2.452e-11`:

| ranks | proc grid | mass | `p_x` | `p_y` | `p_z` | **energy** |
|---|---|---|---|---|---|---|
| 1 | `[1,1,1]` (local copies only) | 6.21e-13 | 3.26e-14 | 2.15e-14 | 3.50e-14 | **7.91e-08 FAIL** |
| 2 | `[2,1,1]` | 4.84e-14 | 2.37e-14 | 2.93e-14 | 4.87e-14 | **1.05e-07 FAIL** |
| 4 | `[2,2,1]` | 1.76e-13 | 1.59e-14 | 5.10e-14 | 1.51e-14 | **1.10e-07 FAIL** |
| 8 | `[2,2,2]` | 3.39e-14 | 2.52e-14 | 2.69e-14 | 3.02e-14 | **1.20e-07 FAIL** |

`n = 64³`, 800 steps (the same elapsed time), band `9.760e-11`:

| ranks | proc grid | mass | `p_x` | `p_y` | `p_z` | **energy** |
|---|---|---|---|---|---|---|
| 1 | — | 7.66e-13 | 1.66e-13 | 4.89e-13 | 8.12e-14 | **3.43e-08 FAIL** |
| 2 | `[2,1,1]` | 2.52e-12 | 3.63e-14 | 7.30e-14 | 4.97e-14 | **4.54e-08 FAIL** |
| 4 | `[2,2,1]` | 2.34e-13 | 9.37e-14 | 8.96e-14 | 9.43e-14 | **4.80e-08 FAIL** |
| 8 | `[2,2,2]` | 6.16e-13 | 5.36e-14 | 3.16e-14 | 2.98e-14 | **5.21e-08 FAIL** |

Two things to read off immediately:

* **The energy drift is monotone in rank count** (7.91e-8 → 1.05e-7 → 1.10e-7 →
  1.20e-7 at `n = 32`; 3.43e-8 → 5.21e-8 at `n = 64`) — but it is already
  3200× over the band on **one rank**. This is not an MPI bug. The rank count
  only adds more of the same kind of face.
* **It halves when `h` halves** at fixed physical time (7.91e-8 → 3.43e-8, a
  ratio of 2.3). That is `O(h)`, which is a *discretisation* signature, not a
  round-off one. §7.1.

### 5.2 Non-vacuity (G2) — all PASS

| level | KE drop | `max_{i≠j}|∂u_i/∂x_j|` / analytic | `min ρ` | band/KE-drop |
|---|---|---|---|---|
| `n = 32`, 400 steps | 11.45 % | 0.932 | 1.2222 | 2.1e-10 |
| `n = 64`, 800 steps | 10.42 % | 0.944 | 1.2219 | 9.4e-10 |

The shear layer loses a tenth of its kinetic energy, the tangential derivatives
are still at 93 % of their initial analytic value, density stays positive, and
the round-off floor is nine orders below the energy actually converted. The
measurement is not vacuous.

### 5.3 The controls — all PASS

| gate | what | result |
|---|---|---|
| **G0** | `validate_periodic_mesh` truth table, 6 rows (§3) | **6/6 PASS** |
| **G5** | 1-rank initial totals vs an independent numpy recomputation from §2's formulas | **PASS**, worst row 7.5e-13 against 2.27e-12 |
| **G6** | negative control: axis z zero-gradient instead of periodic | **PASS** — worst row `3.76e-4`, **1.5e7×** the band. The gate has teeth. |
| **G7** | inviscid control: same box, same IC, same steps, viscous term off | **PASS** — energy drift `2.74e-14` (`n=32`) and `8.42e-14` (`n=64`) |

**G7 is the load-bearing control.** It is the identical periodic box, the
identical initial condition, the identical halo, the identical reduction and the
identical number of RK3 steps, with `SolverConfig::viscous` set to `false`. Its
energy row lands six orders of magnitude *inside* the band that the viscous run
misses by 3200×. So the box, the periodic rank-wrap halo, the whole-domain
reduction and the integrator are all exonerated, and the fault is in the viscous
flux assembly.

### 5.4 Energy drift against integration time (G8), `n = 16³`, 1 rank

| steps | KE drop | viscous `|ΔE|/E₀` | inviscid `|ΔE|/E₀` | band |
|---|---|---|---|---|
| 10 | 0.68 % | 2.02e-11 | 3.21e-15 | 1.49e-12 |
| 40 | 2.70 % | 1.31e-09 | 4.58e-15 | 2.84e-12 |
| 160 | 10.01 % | 8.87e-08 | 1.08e-14 | 5.53e-12 |
| 640 | 30.84 % | 6.60e-07 | 4.06e-14 | 1.09e-11 |

The inviscid arm is inside the band at every point and is gated (**PASS**); the
viscous arm grows by four and a half orders of magnitude. The growth is
*superlinear* early (×65 and ×68 per ×4 in steps) and flattens later — §7.1
explains why: at `t = 0` the §2 initial condition's separable structure makes the
seam mismatch exactly zero, so the leak has to be built up before it saturates.

![Energy drift vs integration time](plots/energy_drift_vs_steps.png)

![Drift vs rank count](plots/drift_vs_ranks.png)

![Drift vs step, n = 32](plots/drift_vs_step_n32.png)

![Kinetic-energy decay](plots/ke_decay.png)

---

## 6. Weaknesses — where this test is weak

### 6.1 A periodic box is the easiest conservation test there is

This is the headline weakness and it is worth stating bluntly. In a triply
periodic box **every** face is an interior face, every flux is scattered twice
from the same data, and the telescoping identity is then close to
arithmetically forced. A PASS here says:

* the viscous flux assembly is a *difference of face fluxes* rather than a
  pointwise source term, and
* the periodic halo delivers the same data to both sides of every face,
  including across a rank boundary.

It says **nothing whatsoever about a wall.** Not about `NoSlipWall`'s momentum
reflection, not about the adiabatic energy condition, not about the shear stress
a wall reports, not about an isothermal wall's heat flux (which does not exist
yet). Those are the hard cases, they are where a real heat-transfer or drag
result would live, and they are not tested here. The walled half of this
question belongs to `examples/bench_viscous_conservation`, owned by
`cfd-efvm-viscous-conservation-box-retry`, which this benchmark deliberately
shares no file with.

### 6.2 Rank-count invariance of a *total* is implied by conservation

If conservation holds at round-off on each layout then every layout's total
equals the initial total to round-off, and so all layouts agree to round-off —
**even if their solution fields differ completely.** Gate G4 is therefore not an
independent measurement; it is a useful statement ("the conserved quantity you
get does not depend on how many ranks you used", which is what a downstream
result relies on) but it is *not* evidence that the solver is rank-invariant.

And the solver is known **not** to be, in the viscous operator specifically:
`cfd-efvm-viscous-tangential-halo` records that tangential face gradients are
averaged from the two adjacent cells' centred gradients, a ghost cell has none
(forming one needs corner/edge ghosts, and `field_core/src/halo.rs` moves only
the six axis-face slabs), so a ghost-side face takes its tangential gradient
one-sided. That differs by `O(h)` between rank layouts at a subdomain boundary.
This benchmark's §2 initial condition is chosen so that defect is *reachable*
(every off-diagonal gradient varies along every axis), and gate G4 would catch
it only if it also broke conservation — which it can, because the two sides of a
cross-rank face compute their tangential gradients from different one-sided
stencils and the fluxes then do not cancel. **What actually happened is worse than that**: G1's energy row fails at
*every* rank count including 1, and only grows with the rank count. The defect
is not a parallel-decomposition artefact — it is the *periodic seam itself*, which
exists on one rank too. §7.1.

### 6.3 `μ` is 4×10⁴ times air's

`μ = 0.75 Pa·s` at `Re ≈ 56`. Conservation is an algebraic identity and does not
care about the Reynolds number, so this does not weaken the conservation claim —
but it does mean nothing here is evidence about the viscous operator at a
realistic `Re`, in a boundary layer, or anywhere the viscous and inviscid terms
are separated by four orders of magnitude in size. The round-off behaviour of a
sum of terms with a 10⁴ size spread is genuinely different from one with a 10⁰
spread, and that regime is untested.

### 6.4 Conserved is not accurate

"Conserved to round-off" says nothing about accuracy. A badly dissipative scheme
conserves mass perfectly. There is no order-of-accuracy measurement anywhere in
this file; that is [`bench_stokes_first`](../bench_stokes_first/)'s and
[`bench_viscous_analytic`](../bench_viscous_analytic/)'s job.

### 6.5 Uniform cubic cells, face-only halo, no AMR

One mesh family (uniform, cubic, `n³`), `HaloTopology::FaceOnly`, no refinement
anywhere. A graded mesh is a known separate defect
(`cfd-efvm-graded-mesh-viscous-conservation`: `d2_pre` divides by the mean
cell-centre spacing rather than the cell thickness, so the operator does not
telescope to the boundary flux on a non-smooth grading) and is *not* covered
here. Neither is a 2:1 AMR seam, where the viscous flux would have to telescope
across four sub-faces.

### 6.6 The energy FAIL's `h`-scaling is two points

§5.1 reads a ratio of 2.3 between `n = 32` and `n = 64` at the same physical time
and calls it `O(h)`. Two points through a power law is the weakest possible
exponent measurement, and the two levels are not independent (same mesh family,
same IC, same `dt/h`). The `O(h)` claim should be read as "consistent with first
order", not as a measured exponent. A three- or four-rung ladder is the obvious
follow-up and is deliberately not in scope here.

### 6.7 Two mesh levels, one amplitude, one Mach number, one flux

`n ∈ {32, 64}`, one `(A, α)`, `M ≈ 0.1`, HLLC only, SSP-RK3 only. No MUSCL arm,
no Rusanov arm, no low-Mach or transonic arm, and no sensitivity study. The band
is a function of `n` and `steps`, so the two levels do test that the *model*
tracks the mesh — but two points is a weak test of a square-root law.

### 6.8 The drift term carries the momentum rows

Because the sinusoidal part integrates to zero over a full period, the momentum
totals are dominated by the uniform-drift term `ρ₀ U₀ L³`. So the momentum rows
are, to leading order, a statement that a *uniform* momentum field is conserved,
with the shear contributing only at the round-off level to the total. The shear's
contribution to the *flux* at every face is of course full-size — that is what
telescopes — but the normalisation of the drift metric is set by the drift.

### 6.9 One architecture per record

Numbers are produced on whichever host the record names (`host` field in each
JSON). Floating-point results can differ in the last bits between
`aarch64-apple-darwin` and `x86_64-unknown-linux-gnu` (FMA contraction, libm),
and at the `10⁻¹³` level that matters. There is no cross-architecture comparison
arm here.

---

## 7. Diagnosis of the FAIL

### 7.1 The mechanism, and a minimal reproducer

`assemble_viscous` builds both faces of every cell from the canonical
`(low-side, high-side)` pair, so an **interior** face is bit-identical from each
of the two cells that own it and the flux difference telescopes exactly. A
**seam** face — the one between the last interior cell on an axis and the ghost
beyond it — is different. It appears twice in the cell loop:

```text
  copy A:  viscous_face_flux(axis, cells[last interior], cells[high ghost], h)
  copy B:  viscous_face_flux(axis, cells[low  ghost],    cells[first interior], h)
```

and a ghost carries `has_grad == false`, because forming a ghost's centred
gradient would need its *tangential* neighbours, which are corner/edge ghosts
that FIELD's face-only halo never writes. So `viscous_face_flux` takes its
`(true, false)` branch on copy A and its `(false, true)` branch on copy B,
pulling the tangential gradient from the **last** interior cell in one and the
**first** in the other. Those two cells are `(n−1)h` apart in the periodic
direction, so the two fluxes assigned to one physical face differ at `O(h)` —
and the domain's energy budget is short by the mismatch.

`--mode seam` measures exactly that, with **no time integration inside the
measurement**: it takes 160 steps to get the field off the analytic IC's special
structure, then evaluates both copies of every seam face directly.
`n = 16³`, `mini-1`:

| axis | seam faces | `max|ΔF_energy|` | relative | `max|Δτ|` |
|---|---|---|---|---|
| x | 256 | 1.776e2 W/m² | 7.24e-2 | 7.17 Pa |
| y | 256 | 1.084e2 W/m² | 3.52e-2 | 7.39 Pa |
| z | 256 | 3.487e2 W/m² | 1.17e-1 | 10.17 Pa |

**Up to 12 % of a seam face's viscous energy flux depends on which side you ask
from.** An interior face's does not — it is exactly zero by construction.

**Why momentum survives and energy does not.** For a face on axis `n` the only
tangential entries that reach `stress[i] = μ(g[i][n] + g[n][i])` are
`g[n][j] = ∂u_n/∂x_j`, `j ≠ n`. The seam mismatch in those sums to zero over the
seam plane by periodicity in `x_j`, so the momentum budget closes even though
individual faces are mismatched by ~10 Pa — which the measurement confirms
(`Δτ ≈ 10 Pa` per face, total momentum drift `3e-14`). The energy flux is
`Σ_i τ_{i,n} ū_i`, a *product* of the mismatched stress with the local velocity,
and a product of two varying fields does not sum to zero over the plane. Hence
exactly one of the five rows fails, and it is the one the walled boxes could
never have tested.

**Reproducer, three commands:**

```bash
cargo build --release -p dev_field_efvm \
    --example bench_viscous_periodic_shear --features mpi_uniform
./target/release/examples/bench_viscous_periodic_shear --mode seam  --n 16 --steps 160
./target/release/examples/bench_viscous_periodic_shear --mode shear --n 16 --steps 160
./target/release/examples/bench_viscous_periodic_shear --mode shear --n 16 --steps 160 --inviscid
```

The second prints `8.87e-08` on the energy row against a band of `5.53e-12`; the
third prints `1.08e-14` on the same row. No MPI launcher is needed for any of
them — **this is a serial defect**, and the rank ladder only makes it larger.

**Relation to the recorded followup.** `cfd-efvm-viscous-tangential-halo`
already records the one-sided tangential gradient, and `assemble_viscous`'s own
rustdoc says so. But it describes the consequence as *"the tangential stress
there differs by `O(h)` between rank layouts"* and states that *"the normal
derivative, the conduction term and **the conservation property** are
unaffected"*. **That last clause is wrong, and this benchmark is the
measurement.** The conservation property *is* affected, on the energy row, at
`O(h)`, on one rank, at any periodic or ghost-side seam. The fix is the same fix
(a halo-exchanged cell-gradient field, or a 26-neighbour halo in FIELD) but its
priority is different: it is not a parallel-reproducibility nicety, it is a
conservation defect.

### 7.2 The second FAIL is this benchmark's own band, not the solver's

`G3 initial_mass` at `n = 64³`, 1 rank versus 2 ranks: `3.223e-12` against a
declared band of `2.274e-12`. **FAIL, and it is recorded as a FAIL.**

The band is wrong, and the reason is specific. `band_rank_initial` uses
`sqrt(N_c)·ε`, a random-walk model for the summation-order difference. That is
right for a sum with mixed-sign roundings — the momentum and energy rows, which
land at `3e-14`–`5e-13`, well inside it. It is **wrong for the mass row**, which
is `N_c` copies of exactly `ρ₀h³`: every rounding in a naive sum of identical
positive terms biases the same way, so the correct bound is deterministic and
`O(N_c)`, not `O(sqrt(N_c))` — `2(N_c−1)ε = 1.164e-10` at `n = 64`
(Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002,
Thm 4.1). `sweep.py` prints that bound as a diagnostic beside the gate, and the
measurement is **36× inside it**.

So the solver is fine on this row and the band is 51× too tight. The band was
declared before the first run and **is not being moved now**; moving a band after
seeing the measurement is how a gate stops meaning anything, even when the
reason is good. It is written down here, and
`cfd-efvm-periodic-shear-mass-band-rederive` is proposed to re-derive it.

### 7.3 What the FAIL does *not* say

The absolute size matters. `|ΔE|/E₀ ≈ 1e-7` is `1e-7 × 253975 J ≈ 0.025 J` lost
out of **76 J** of kinetic energy actually dissipated over the run — so the
viscous energy flux accounts for the dissipation to about 3 parts in 10⁴. That
is a real defect in a *conservation* statement, which is supposed to be exact,
and it would matter for any long-time energy budget or any coupled thermal
result. It is not a claim that the viscous heating is 3 % wrong.

---

## 8. Reproducing

```bash
# On a Mac mini, through mac-run (the rank ladder's home):
$BENCH_PYTHON examples/bench_viscous_periodic_shear/sweep.py --run

# Anywhere with MPI, by hand:
cargo build --release -p dev_field_efvm \
    --example bench_viscous_periodic_shear --features mpi_uniform
./target/release/examples/bench_viscous_periodic_shear --mode predicate
for k in 1 2 4 8; do
  mpirun -np $k ./target/release/examples/bench_viscous_periodic_shear \
      --mode shear --n 32 --steps 400 --probe-every 8
done
mpirun -np 1 ./target/release/examples/bench_viscous_periodic_shear \
    --mode leaky --n 32 --steps 400

# Re-derive every verdict and every plot from the committed records, no MPI:
$BENCH_PYTHON examples/bench_viscous_periodic_shear/sweep.py
```

`--features mpi_uniform` and not `mpi_backend`: the latter pulls `field_p4est`,
whose `build.rs` needs a p4est install, and neither Mac mini has one. A
structured periodic box needs real MPI but no p4est, so `mpi_uniform` turns on
`grass_mpi/mpi_backend` + `field_core/mpi_backend` + `cfd_solver/mpi_backend` and
nothing else. Enabling both features together is harmless.

---

## 9. Files

| file | what |
|---|---|
| `main.rs` | the four modes; writes raw numbers and the declared bands, **and no verdict** |
| `sweep.py` | dispatch to both Macs, every PASS/FAIL, the independent numpy IC recomputation, the plots |
| `out/json/*.json` | one record per case, with its host |
| `out/gates.csv` | `gate,case,metric,value,band,status` for every check |
| `plots/drift_vs_step_n*.png` | drift of each conserved row against step, one panel per rank count |
| `plots/drift_vs_ranks.png` | worst drift per row against rank count, with the declared band |
| `plots/ke_decay.png` | the shear layer really decays (diagnostic) |
| `plots/energy_drift_vs_steps.png` | the figure that localises the FAIL: viscous vs inviscid energy drift against integration time |
| `out/recheck.txt` | the verbatim verdict table |
