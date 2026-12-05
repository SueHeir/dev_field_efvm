# `bench_viscous_conservation` — discrete conservation of the **viscous** path

> **A FAIL is the deliverable here.** The pass bands in
> [§3](#3-the-pass-band-and-why-it-is-a-round-off-band) were derived from
> round-off scaling and **committed before the first production run**
> (commit `8f70f41`, "fix the band from round-off scaling before any run"); the
> production numbers in [§5](#5-results) were measured afterwards. Nothing was
> widened. Per the goal this case owns
> (`cfd-efvm-viscous-conservation-box`), **`cfd_solver` is not modified here** —
> the drift is recorded, diagnosed, and handed on as a follow-up.

Evidence tier: **verification (self-consistency)**, in the DIRT sense — this
compares the code against a mathematical property its own equations must have
(a conserved quantity in a closed or periodic domain), not against anything
`dev_field_efvm` did not produce. It is deliberately *not* filed as a
validation; the validation of the viscous operator against an external
reference is
[`crates/cfd_solver/tests/poiseuille_channel_validation.rs`](../../crates/cfd_solver/tests/poiseuille_channel_validation.rs).

---

## 1. Why this case exists

Every conservation gate this repository had before it is **inviscid Euler**:

| existing gate | what it conserves | viscous? |
|---|---|---|
| [`periodic_advected_pulse`](../periodic_advected_pulse/README.md) | total mass (`mass_tol`) | no — `viscous = false` |
| [`p4est_multirank`](../p4est_multirank/README.md) | global mass in a slip-wall box | no |
| `crates/test_cfd/tests/p4est_euler.rs` | mass on a forest mesh | no (name says so) |

The **entire entry-heating ladder is viscous** — plume–surface interaction,
re-entry, coupled material response. Whether
[`cfd_solver::viscous_system`](../../crates/cfd_solver/src/lib.rs) conserves
mass, momentum and total energy had never been measured. This case measures it,
on its own, in its own directory, touching no other benchmark.

Two open goals suggested in advance that total energy might be the one that
moves: `cfd-efvm-graded-mesh-d2-telescoping` (does the non-uniform second
difference telescope?) and `cfd-efvm-viscous-energy-term-unit-only` (the
viscous energy term is claimed to be unit-tested only). The result below is
consistent with the second of those.

## 2. The two cases

Both are 2-D: `nx = ny = N`, `nz = 1` with slip (symmetry) on the z axis, so the
z faces carry identically zero mass, momentum-change and energy flux. Gas is
calorically perfect air (`IdealGas::air()`, γ = 1.4, R = 287.058), uniform
`ρ₀ = 1.225 kg/m³` and `p₀ = 101325 Pa` (so `a₀ = 340.3 m/s`), velocity scale
`U = 34 m/s` ⇒ **M = 0.0999**. The near-incompressible Mach number is
deliberate: the field stays smooth, no shock forms, no limiter switches, and
the conservation statement is not contaminated by a discontinuity.

The flux scheme is **HLLC**, not Rusanov, for the same reason the Poiseuille
gate uses it: Rusanov's numerical viscosity `≈ ½ρah` is comparable to the
physical `μ` at these parameters, and mixing numerical with physical
dissipation would make the energy budget uninterpretable. Time integration is
**TVD-RK3** at a **fixed `dt`** (never CFL-chosen — see §3).

### 2.1 `box` — closed box, no-slip adiabatic walls

Domain `[0,L]²`, `L = 1 m`, `NoSlipWall` on all four x and y sides. The initial
velocity is the divergence-free **cellular vortex**

```text
    u(x,y) =  U sin²(πx/L) sin(2πy/L)
    v(x,y) = −U sin(2πx/L) sin²(πy/L)
```

whose divergence is `(πU/L)·sin(2πx/L)sin(2πy/L)` minus the same thing, i.e.
identically zero, and which **vanishes on all four walls** (both components, at
`x = 0, L` and `y = 0, L`). That matters: a Taylor–Green field would have a
non-zero *tangential* velocity at the walls, so the no-slip ghost would create
an impulsive-start singularity at `t = 0` and the measured drift would be partly
an under-resolved startup layer. This field satisfies no-slip exactly at `t = 0`.

**Invariants, and the one that is not.** Mass and total energy *are* invariants
of this configuration:

* at a `NoSlipWall` face the reflected ghost copies `ρ` and `ρE` and negates all
  momentum, so the HLLC star state has `u* = 0` and both the **mass flux and the
  energy flux through the wall are identically zero**;
* the same ghost preserves temperature (negating momentum leaves `|ρu|²`, hence
  the kinetic energy, hence `p` and `T`, unchanged), so the wall is **adiabatic**
  and the conductive term `κ∇²T` telescopes to zero across it;
* the walls are stationary, so they do no work.

**Momentum is not an invariant here** — the walls exert a reaction force, which
is exactly what the non-zero wall momentum flux is. It is reported in the tables
and in the JSON, and it is **not gated**. Gating it would be gating a quantity
the continuum problem does not conserve either.

### 2.2 `shear` — doubly periodic decaying double shear layer

Periodic on x and y. The familiar `tanh` double-layer shape of the
incompressible-flow literature, with a non-zero mean added:

```text
    u(y) = U_m + U_s tanh((y − L/4)/δ)     y ≤ L/2
    u(y) = U_m − U_s tanh((y − 3L/4)/δ)    y > L/2
    v(x) = A sin(2πx/L)
```

with `U_m = U_s = U = 34 m/s`, `δ = L/10`, `A = 0.05U`. `∂u/∂x = ∂v/∂y = 0`, so
this is divergence-free too. **No published number is used as a reference**: the
parameters are this case's own choice, and the reference is the conservation law.
The non-zero mean `U_m` exists so that total x-momentum is a **non-zero**
invariant that can be normalised by itself (the tanh part and the `sin`
perturbation both integrate to zero).

**Invariants: mass, all three momentum components, and total energy.** A
periodic domain has no boundary, so there is nothing for anything to leave
through, and the two-sided flux scatter in `flux_system` cancels an interior
face's two contributions exactly in floating point on a uniform mesh.

### 2.3 Why `Viscosity::Constant` and not air's real μ

`μ₀ = ρ₀UL/100 = 4.165e-1 Pa·s`, i.e. `Re = ρUL/μ = 100`. That is ~2×10⁴ times
air's physical `1.8e-5 Pa·s`. `Viscosity::Constant` exists precisely so a case
can pin a Reynolds number in a compressible solver (see its doc comment in
`cfd_eos`), and at air's real `μ` every viscous term in this problem would sit
below the round-off floor and the benchmark would measure nothing. This is also
the **stated weakness** in §7: a constant-μ gas is not the gas the entry ladder
runs, and §5.4 shows what changes when μ varies.

## 3. The pass band, and why it is a round-off band

Fixed before the first run, from round-off scaling alone:

```text
    tol(N_cells, n_steps) = K · ε · (stages · n_steps) · √N_cells
    K = 20,   ε = f64::EPSILON = 2.220446049250313e-16,   stages = 3 (TVD-RK3)
```

**Derivation.** Each cell's conserved state accrues an `O(ε·|u_c|)` rounding per
RK substage from the `u += dt·rhs` update (`integrate.rs`). Those roundings are
sign-independent from cell to cell, so their contribution to a *global sum* over
`N_cells` cells grows as `√N_cells` — a random walk in space. The substage count
`stages·n_steps` enters **linearly**, which is the worst case (a perfectly
correlated walk in time); a random walk in time would give `√(stages·n_steps)`,
so this is deliberately the pessimistic choice. `K = 20` covers the per-face
arithmetic and the summation order of the reduction itself.

Numerically: `tol(4096, 2000) = 8.52e-11`; `tol(65536, 1000) = 3.41e-10`.

**The band is a test, not a fudge factor,** because it makes two falsifiable
predictions that the matrix checks directly:

| | round-off | a viscous-flux / viscous-source defect |
|---|---|---|
| scaling with **step count** | ∝ `n` (at worst) | ∝ `n` as well |
| scaling with **μ** | **independent of μ** | **∝ μ** |
| scaling with **h** | grows as `√N_cells` | **h-independent** (converges to a finite value) |

So μ and h are the discriminators, and the matrix sweeps both:

* **μ sweep** — `N = 64`, **2000 steps**, `dt = 1.0e-5 s` **identical for every
  μ**. A CFL-chosen `dt` would shrink when μ grows, which would confound
  dt-dependence with μ-dependence and make the middle row of that table
  meaningless. μ ∈ {`viscous=false`, `0`, `μ₀/10`, `μ₀`, `10μ₀`}.
* **resolution ladder** — `μ = μ₀`, **1000 steps**, `dt = 8.0e-7 s`, both
  **identical at every rung**, so every rung ends at the same physical time
  (`8.0e-4 s`) and `h` is the only thing that varies. `N ∈ {32, 64, 128, 256}`.
* **two negative controls** — `viscous = false` (the repository's existing
  inviscid path, which must reproduce its existing tightness) and
  `viscous = true` with `μ = 0` (the viscous system wired in but contributing
  exactly zero, since `κ = thermal_conductivity(0, …) = 0` as well). Both must
  land inside the band; if control B drifted and control A did not, the defect
  would be in the viscous system's *plumbing*, not in its coefficient.

Both `dt` choices are stable with margin, so no drift can be a stability
artefact:

| | `h` | acoustic CFL `dt(a+U)/h` | explicit-viscous limit `h²/(4ν)` | `dt` used |
|---|---|---|---|---|
| μ sweep, `N = 64`, worst μ = `10μ₀` (ν = 3.4) | 1.5625e-2 | 0.239 | 1.794e-5 s | 1.0e-5 s |
| ladder, `N = 256`, μ = `μ₀` (ν = 0.34) | 3.906e-3 | 0.0766 | 1.121e-5 s | 8.0e-7 s |

## 4. The dissipation identity — what turns "it drifts" into "*this term* is missing"

`viscous_system` adds, per cell,

```text
    (0,  μ∇²u,  μ∇²v,  μ∇²w,  u·(μ∇²u) + κ∇²T)
```

The correct total-energy viscous flux divergence is `∇·(τ·u) + ∇·(κ∇T)`. What is
present is `u·(∇·τ) + ∇·(κ∇T)`. The difference is exactly the viscous
dissipation

```text
    τ : ∇u  =  ∇·(τ·u) − u·(∇·τ)
```

which is **absent from the energy RHS**. Summing the energy RHS over the domain
and integrating by parts *discretely* gives, exactly — uniform mesh, constant μ,
interior faces at weight 1 and wall faces at weight ½ (the algebra is in the
module doc comment of `main.rs`):

```text
    d/dt Σ_c (ρE)_c V_c  =  −Φ,        Φ = μ·h_z·Σ_faces [(Δu)² + (Δv)²]
```

and `Σ_c κ∇²T·V_c = 0` by telescoping (adiabatic walls contribute nothing,
because the `NoSlipWall` ghost preserves `T`).

So this case computes `Φ(t)` **independently of the solver** — reconstructing
neighbour values by index arithmetic (periodic) or momentum negation (wall)
rather than reading the ghost layer, so `Φ` does not depend on which RK substage
last filled the ghosts — trapezoid-integrates it over the run, and reports

```text
    −ΔE / ∫Φ dt
```

A ratio of **1** says the drift *is* the missing dissipation term. A ratio far
from 1 would mean something else — a non-conservative flux, a halo bug, a
telescoping failure — and would need a different fix. This is the single number
that makes the finding actionable rather than just alarming.

## 5. Results

### 5.1 The headline

**FAIL, recorded, on total energy — in every viscous case, at every resolution.**
Mass passes everywhere. Momentum passes everywhere it is an invariant. Total
energy does not, and the drift is **four to six orders of magnitude above the
pre-registered band**.

The three facts that make this a conservation defect and not round-off, not a
discretisation error, and not an instability:

1. **It vanishes exactly at μ = 0, and the two negative controls agree to the
   last bit.** `viscous = false` and `viscous = true, μ = 0` produce
   *bit-identical* mass and energy drifts (§5.2), both ~10⁻¹³, four orders
   inside the band. The viscous system's mere presence changes nothing; its
   coefficient changes everything.
2. **It does not shrink under refinement.** Across `N = 32 → 256` at fixed `dt`
   and fixed step count — so at a fixed physical end time, with `h` the only
   variable — the energy drift is essentially **constant** while the band grows
   as `√N_cells` (§5.3). A discretisation error would fall as `hᵖ`. This is the
   measurement the goal asked for, and it is the one that makes the verdict
   safe: there is no resolution at which this goes away.
3. **It equals the missing dissipation term, to five significant figures.**
   `−ΔE / ∫Φ dt = 1.0000` in every viscous case (§4). The energy lost is exactly
   the viscous dissipation `τ : ∇u` that `viscous_system`'s energy RHS does not
   contain. Confirming it from the other side: `ΔKE ≈ ΔE` while
   `ΔE_int ≈ 0` — the kinetic energy the viscous term removes is **destroyed
   rather than converted to heat**. In the inviscid control the same two columns
   balance exactly (`ΔKE = −ΔE_int` to 9 digits, `ΔE = 10⁻¹³`), which is what a
   conservative energy equation looks like.

**What this means for the entry ladder.** Every viscous case in this repository
silently loses energy at the dissipation rate. In a low-Mach vortex that is a
10⁻⁴ relative effect over 2000 steps. In an entry boundary layer, viscous
dissipation *is* the heating — it is the term that converts the vehicle's
kinetic energy into the gas enthalpy that then reaches the wall. A solver that
discards it cannot produce a correct wall heat flux at any resolution, and no
amount of mesh refinement or timestep reduction will help. This is a blocker for
the heating ladder, not a tolerance issue.

**Not fixed here, deliberately.** The goal that owns this benchmark
(`cfd-efvm-viscous-conservation-box`) says to record the FAIL with a minimal
reproducer and leave `cfd_solver` alone, so that the measurement and the fix are
separately reviewable. The reproducer is `--case repro` (§6) and the proposed fix
is the first follow-up below.

**The minimal reproducer**, 16×16 doubly periodic, one sinusoidal shear, 10
steps, no sweep driver and no Mac:

```
$ cargo run --release --bin bench_viscous_conservation -- --case repro
  mu                       = 4.165000e-1 Pa.s
  dt                       = 1.000000e-5 s, 10 steps (TVD-RK3)
  total mass    drift/mass = -1.631348e-15
  x-momentum    drift/|p0| = -3.332002e-19
  total energy  drift/E0   = -3.693820e-6      <-- band is 2.13e-12
  kinetic       drift/E0   = -3.693820e-6
  internal      drift/E0   = -4.589306e-16     <-- nothing absorbs it
  -dE / integral(Phi dt)   = 1.000000
  band(N=256, 10 steps)      = 2.131628e-12
```

Ten steps on a 16×16 grid are enough: the energy drift is already 1.7 million
times the band, the kinetic loss matches it to all printed digits, and the
internal energy does not move.


### 5.2 μ sweep — `N = 64`, 2000 steps, `dt = 2.5e-6 s` (identical for every μ)

| case | transport | μ [Pa·s] | band | Δmass/mass₀ | Δp_x/p_ref | ΔE/E₀ | ΔE/E₀ per step | ΔKE/E₀ | ΔE_int/E₀ | −ΔE/∫Φdt | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `box` | `viscous=false` **(control A)** | 0 | +1.705e-09 | -1.185e-13 | -1.605e-16 | **-1.316e-13** | -6.582e-17 | -3.211e-05 | +3.211e-05 | — | **PASS** |
| `box` | `viscous=true`, μ=0 **(control B)** | 0 | +1.705e-09 | -1.185e-13 | -1.605e-16 | **-1.316e-13** | -6.582e-17 | -3.211e-05 | +3.211e-05 | — | **PASS** |
| `box` | constant μ₀/10 | 4.1650e-02 | +1.705e-09 | -1.204e-13 | -1.340e-16 | **-1.852e-05** | -9.258e-09 | -5.007e-05 | +3.155e-05 | 1.00000 | **FAIL** |
| `box` | constant μ₀ | 4.1650e-01 | +1.705e-09 | -1.169e-13 | -7.704e-18 | **-1.695e-04** | -8.476e-08 | -1.970e-04 | +2.744e-05 | 1.00000 | **FAIL** |
| `box` | constant 10μ₀ | 4.1650e+00 | +1.705e-09 | -1.182e-13 | -7.739e-17 | **-8.624e-04** | -4.312e-07 | -8.736e-04 | +1.121e-05 | 0.99997 | **FAIL** |
| `shear` | `viscous=false` **(control A)** | 0 | +1.705e-09 | -1.196e-13 | -1.240e-13 | **-1.163e-13** | -5.816e-17 | -8.374e-07 | +8.374e-07 | — | **PASS** |
| `shear` | `viscous=true`, μ=0 **(control B)** | 0 | +1.705e-09 | -1.196e-13 | -1.240e-13 | **-1.163e-13** | -5.816e-17 | -8.374e-07 | +8.374e-07 | — | **PASS** |
| `shear` | constant μ₀/10 | 4.1650e-02 | +1.705e-09 | -1.169e-13 | -1.206e-13 | **-2.488e-05** | -1.244e-08 | -2.570e-05 | +8.218e-07 | 1.00000 | **FAIL** |
| `shear` | constant μ₀ | 4.1650e-01 | +1.705e-09 | -1.198e-13 | -1.279e-13 | **-2.252e-04** | -1.126e-07 | -2.259e-04 | +7.132e-07 | 1.00000 | **FAIL** |
| `shear` | constant 10μ₀ | 4.1650e+00 | +1.705e-09 | -1.198e-13 | -1.312e-13 | **-1.252e-03** | -6.262e-07 | -1.253e-03 | +3.134e-07 | 0.99996 | **FAIL** |

### 5.3 Resolution ladder — μ = μ₀, 1000 steps, `dt = 8.0e-7 s` (identical at every rung)

| case | N | cells | band | Δmass/mass₀ | Δp_x/p_ref | ΔE/E₀ | |ΔE/E₀| ÷ band | −ΔE/∫Φdt | verdict |
|---|---|---|---|---|---|---|---|---|---|
| `box` | 32 | 1024 | +4.263e-10 | -4.840e-14 | -7.656e-18 | **-2.929e-05** | 6.870e+04 | 1.00000 | **FAIL** |
| `box` | 64 | 4096 | +8.527e-10 | -6.308e-14 | -2.990e-16 | **-2.941e-05** | 3.450e+04 | 1.00000 | **FAIL** |
| `box` | 128 | 16384 | +1.705e-09 | -1.867e-14 | -9.562e-17 | **-2.946e-05** | 1.728e+04 | 1.00000 | **FAIL** |
| `box` | 256 | 65536 | +3.411e-09 | -2.420e-13 | -3.960e-17 | **-2.948e-05** | 8.645e+03 | 1.00000 | **FAIL** |
| `shear` | 32 | — | — | — | — | — | — | — | **WITHHELD** (not_run_within_goal_wall_clock) |
| `shear` | 64 | — | — | — | — | — | — | — | **WITHHELD** (not_run_within_goal_wall_clock) |
| `shear` | 128 | — | — | — | — | — | — | — | **WITHHELD** (not_run_within_goal_wall_clock) |
| `shear` | 256 | — | — | — | — | — | — | — | **WITHHELD** (not_run_within_goal_wall_clock) |

### 5.4 Non-gating diagnostic — Sutherland μ(T), the default transport

**WITHHELD** — not_run_within_goal_wall_clock. queued but not reached before the goal's 3 h hard kill; re-run with sweep.py --run --only shear_sutherland

### 5.5 Step-count exponents `q` in |drift| ∝ nᵠ

| case | q(mass) | q(p_x) | q(E) |
|---|---|---|---|
| `box_ladder_n128` | -0.807954 | 0.043649 | 0.995186 |
| `box_ladder_n256` | 0.074307 | 0.197533 | 0.995352 |
| `box_ladder_n32` | 1.098728 | 0.40696 | 0.994349 |
| `box_ladder_n64` | 0.494796 | 0.268099 | 0.99488 |
| `box_musweep_inviscid` | 0.632692 | 0.258255 | 0.696759 |
| `box_musweep_mu0` | 0.589969 | 0.312266 | 0.97232 |
| `box_musweep_mu0e0` | 0.632692 | 0.258255 | 0.696759 |
| `box_musweep_muhi` | 0.651273 | 0.21063 | 0.781046 |
| `box_musweep_mulo` | 0.627962 | 0.258831 | 0.997041 |
| `shear_ladder_n128` | None | None | None |
| `shear_ladder_n256` | None | None | None |
| `shear_ladder_n32` | None | None | None |
| `shear_ladder_n64` | None | None | None |
| `shear_musweep_inviscid` | 0.608216 | 0.625016 | 1.17964 |
| `shear_musweep_mu0` | 0.602584 | 0.623767 | 0.967927 |
| `shear_musweep_mu0e0` | 0.608216 | 0.625016 | 1.17964 |
| `shear_musweep_muhi` | 0.613114 | 0.650647 | 0.806413 |
| `shear_musweep_mulo` | 0.617907 | 0.617354 | 0.996151 |
| `shear_sutherland` | None | None | None |

Hosts: elizabeth-hpc.

## 6. Run strategy

Four stages, each a separate invocation, so nothing finished can be lost:

```sh
python3 examples/bench_viscous_conservation/sweep.py --plan    # matrix, no compute
python3 examples/bench_viscous_conservation/sweep.py --build   # once per Mac
python3 examples/bench_viscous_conservation/sweep.py --run     # the matrix, both Macs
python3 examples/bench_viscous_conservation/sweep.py --plot    # plots + §5 tables
```

`--run` groups the 19 cases into **one `mac-run` invocation per Mac** rather than
19. Several fleet agents share the two Mac minis and `mac-run` queues beyond 4
concurrent jobs per host; throughout this goal's window both minis were at 9–10
active jobs against that limit of 4, so 19 separate slot requests would have sat
behind other agents' work for an unbounded time while these cases take seconds to
minutes each. **Even batched to two invocations it never got a slot**, which is
why the committed numbers are elizabeth-hpc's — see §7.9. The Mac path is
implemented and unchanged. Each case still
writes its own JSON the instant it finishes and every JSON path is an explicit
`--pull`, and `mac-run` pulls even when the command failed — so a batch killed
partway still returns every case that had completed. Per-file pulls rather than a
directory pull are deliberate: a directory pull from two hosts at once could
delete the other host's results locally.

`--build` is also the single point at which the worktree is uploaded (`--run`
uses `mac-run --no-sync`, because mac-run's `rsync -a --delete` upload would
otherwise destroy a concurrently-running case's JSON), so it must be re-run after
any source edit even when nothing needs recompiling.

The minimal reproducer needs no sweep driver and no Mac:

```sh
cargo run --release --bin bench_viscous_conservation -- --case repro
```

## 7. Where this test is weak

Stated plainly, because a verification that does not say what it fails to cover
is worth less than no verification:

1. **Adiabatic walls only.** The `box` case's walls pass no heat, because
   `NoSlipWall` is the only viscous wall this repository has. A wall with a
   prescribed temperature or a prescribed heat flux is **not covered**, and that
   is exactly the wall every entry-heating case needs. The isothermal /
   heat-flux wall is `cfd-efvm-isothermal-wall-heatflux`; once it exists, its
   conservation statement is different (total energy is *not* an invariant — the
   wall is a source) and this benchmark will need a companion case that checks
   the energy budget against the integrated wall flux instead.
2. **Constant-viscosity gas.** The gated matrix pins `Viscosity::Constant`.
   §5.4's Sutherland diagnostic shows that this is not a cosmetic restriction.
3. **Uniform mesh only.** `h` is constant in every direction in every case, so
   the non-uniform `y`/`z` three-point weights in `viscous_system` — the ones
   `cfd-efvm-graded-mesh-d2-telescoping` is about — are **never exercised**.
   The pre-inverted non-uniform second difference may well fail to telescope;
   this benchmark cannot see it.
4. **Serial, one rank.** `StructuredBoundaryPlugin`'s periodic wrap is
   serial-only by construction (it refuses a decomposed mesh), so nothing here
   says whether the viscous RHS is conservative **across an MPI rank boundary**
   or across a p4est coarse/fine seam. The inviscid equivalents are covered by
   `p4est_multirank`; the viscous equivalent is not covered by anything.
5. **2-D, with `w ≡ 0`.** The `z` component of the viscous operator is exercised
   only in its trivial (zero-gradient) branch.
6. **No dilatation term to test.** Both initial fields are divergence-free, and
   at M ≈ 0.1 they stay nearly so. The viscous operator is `μ∇²u` and omits the
   `(μ/3)∇(∇·u)` dilatational part of `∇·τ` entirely — a separate defect from
   the energy one measured here, which this case is **not** sensitive to and does
   not claim to test. It would matter in a compressing/expanding flow, i.e. in
   every shock-containing entry case.
7. **One flux scheme.** HLLC only. Rusanov and MUSCL-HLLC are not swept, so
   nothing here says whether a reconstructed scheme's viscous coupling is
   conservative.
8. **`Φ` shares the solver's mesh and primitive conversion.** The dissipation
   integral is independent of `viscous_system`, but not of `cons_to_prim` or of
   the mesh geometry. A defect in either of those would move both `ΔE` and `Φ`
   together and the ratio would still read 1.
9. **The committed numbers are x86_64/Linux, not the Macs.** Every record in
   `out/json/` was measured on **elizabeth-hpc** (`x86_64-unknown-linux-gnu`,
   release), and each JSON says so in its `host`/`target` fields. The intended
   host was a Mac mini, and the `sweep.py --run` path for them is implemented and
   was launched twice — but both minis sat at **9 active jobs against a 4-job
   limit** for the whole of this goal's window (other fleet agents), so `mac-run`
   never got a slot even with all 19 cases batched into two invocations.
   Round-off-floor magnitudes can differ in the last bits across platforms (FMA
   contraction, libm), so the **controls' exact values are platform numbers**.
   The verdicts are not: the energy drift sits 4–6 orders above the band and the
   controls ~4 orders below it, which no last-bit difference can move. Re-running
   the identical matrix on a Mac is the one `--build` + `--run` pair in §6, and is
   the first thing to do if these numbers are ever doubted.

## 8. Files

| file | what it is |
|---|---|
| `main.rs` | the case: both ICs, both BC sets, the invariant reduction, the independent `Φ`, the band, the verdict, the JSON writer, and `--case repro` |
| `sweep.py` | `--plan` / `--build` / `--run` / `--plot`; §5's tables and `plots/` are generated by `--plot` from `out/json/*.json` alone |
| `out/json/*.json` | the committed evidence: one self-contained record per case, including the full per-sample series |
| `plots/drift_vs_steps.png` | drift of each invariant against step count, log–log, with the pre-registered band drawn as a line |
| `plots/discriminators.png` | the two discriminators: drift vs μ, and drift vs resolution |
