# `bench_stokes_first` — Stokes' first problem against `U erfc(η)`

**Evidence tier: analytical.** An impulsively started no-slip wall beneath
initially quiescent gas, compared against the closed-form solution of the
unsteady one-dimensional momentum equation. Three gates, all momentum-only:
a wall-normal grid ladder, a time-step ladder, and momentum-thickness growth
over a decade in time.

**Status:** see §7 (*Result*), which is written from the committed
`out/json/*.json` and re-derived by `sweep.py`.

| | |
|---|---|
| binary | `cargo run --release --bin bench_stokes_first -- --mode {profile,thickness} ...` |
| driver | `python3 examples/bench_stokes_first/sweep.py [--run]` |
| evidence | `out/json/*.json` (committed), `plots/*.png` (committed) |
| hosts | both Mac minis via `~/projects/fleet/bin/mac-run`; host recorded in every JSON |

---

## 1. Why this benchmark exists, and why it is in its own directory

The shipped viscous gates in this repo are **steady**: plane Poiseuille
(`crates/cfd_solver/tests/poiseuille_channel_validation.rs`) compares a
converged parabola. Nothing gated the *unsteady* viscous operator — the
combination of `viscous_system`'s central Laplacian with the RK3 integrator in
a regime where the time derivative is the whole physics. Stokes' first problem
is the smallest closed-form problem that does exercise it: a pure diffusion
front with an exact profile, an exact similarity variable, and exact integral
thicknesses, at every instant.

This is **Case A** of the goal `cfd-efvm-stokes-couette-viscous-analytic`, which
ran out of wall clock before it produced a ladder. Its Stokes setup code (the
`erfc` implementation, `MovingNoSlipWall`, the CLI/JSON helpers) is preserved on
`origin/auto/cfd-efvm-stokes-couette-viscous-analytic` at commit `93d60a3` and is
carried over here with attribution in `common.rs`. That goal's **retry**,
`cfd-efvm-couette-wall-shear-only`, is still working inside
`examples/bench_viscous_analytic/` and covers steady Couette plus wall shear, so
this benchmark deliberately lives in `examples/bench_stokes_first/` and shares no
file with it. Nothing outside this directory changed except one `[[bin]]` stanza
in `Cargo.toml` and one row in `examples/VALIDATION.md`.

Per the goal: **no crate was modified.** In particular `cfd_solver` is untouched.
The moving-wall boundary condition this case needs is example-local (§3).

---

## 2. The reference solution, and where its constants come from

### 2.1 The problem

An infinite flat plate occupying `y = 0` lies beneath a semi-infinite body of
incompressible viscous fluid at rest. At `t = 0` the plate is impulsively set in
motion in its own plane at constant speed `U`. With `∂/∂x = ∂/∂z = 0` and
`v = w = 0`, the Navier–Stokes momentum equation reduces exactly to the
one-dimensional diffusion equation

```
    ∂u/∂t = ν ∂²u/∂y² ,          ν = μ/ρ
    u(0, t) = U   (t > 0),       u(y → ∞, t) = 0,      u(y, 0) = 0 .
```

### 2.2 The solution

In terms of the similarity variable `η = y / (2 √(ν t))`,

```
    u(y, t) / U = erfc(η) = 1 - erf(η) .
```

SOURCE_BLOCK_PLACEHOLDER

### 2.3 The two derived integral constants

The gate in §4.3 needs the integral thicknesses of this profile. They are not
quoted from a textbook; they are **derived here** from the profile above and then
**verified numerically** inside the binary (`common.rs::erfc_self_check`), so no
remembered digit is load-bearing:

| quantity | definition | closed form | constant |
|---|---|---|---|
| velocity-integral (displacement) thickness | `δ₁ = ∫₀^∞ (u/U) dy` | `(2/√π) √(νt)` | `C_DELTA1 = 1.1283791670955126` |
| momentum thickness | `θ = ∫₀^∞ (u/U)(1 - u/U) dy` | `2(√2 − 1)/√π · √(νt)` | `C_THETA = 0.4673899554606649` |

with `dy = 2√(νt) dη`, from the two standard integrals

```
    ∫₀^∞ erfc(η) dη  = 1/√π ,
    ∫₀^∞ erfc²(η) dη = (2 − √2)/√π .
```

`erfc_self_check()` evaluates both by midpoint quadrature to `η = 10`
(`erfc(10) ≈ 2e-45`) and **panics** if either disagrees with the closed form by
more than `1e-9` relative, and separately checks this file's `erfc` against five
exact anchor values to `1e-14` relative and against the reflection identity
`erfc(−x) + erfc(x) = 2`. The residuals are written into every JSON under
`reference_self_check` and are themselves gated by `sweep.py`. A wrong `erfc`
would silently *become* the analytic reference, so this is not optional.

### 2.4 `erfc` is not borrowed from the solver

`common.rs` carries its own `erfc`, built from the incomplete-gamma identity
`erfc(x) = Q(1/2, x²)` with the series and continued-fraction branches of
Press et al., *Numerical Recipes* 3rd ed. §6.2 (`gser` / `gcf`). Rust's standard
library has no `erfc`, and the point of §2.3 is that the reference is independent
of the code under test.

---

## 3. The numerical case

Fixed before any run, and written into every JSON under `constants`:

| symbol | value | why |
|---|---|---|
| `L` | 1 m | wall-normal domain height |
| `ρ₀` | 1 kg/m³ | |
| `T₀` | 300 K | ⇒ `p₀ = ρRT₀`, `a₀ = √(γRT₀) ≈ 347.2 m/s` (ideal air, `cfd_eos::IdealGas::air()`) |
| `μ` | 1 Pa·s, **constant** (`Viscosity::Constant`) | ⇒ `ν = 1 m²/s`, so the diffusion layer `2√(νt)` is O(10⁻¹ m) at O(10⁻² s) — resolvable on a 64–512-cell ladder without a microscopic time step. Sutherland `μ(T)` is deliberately **not** used: it would make `μ` a function of the temperature field, and temperature is explicitly out of scope (§6) |
| `U` | 10⁻³ m/s | wall speed. `M = U/a₀ ≈ 2.9 × 10⁻⁶` — deep in the incompressible limit, so the incompressible closed form applies. §5 weakness 1 states the cost |
| `nx × nz` | 3 × 1 | `∂/∂x = ∂/∂z = 0`; see below |
| `n_ghost` | 2 | |
| `CFL` | 0.3 | used to pick `dt` when a run is not given an explicit step count |
| sample times | 5×10⁻³, 10⁻², 2×10⁻² s | factor-2 spaced, so one fixed `dt` lands on all three exactly |
| thickness decade | 2×10⁻³ … 2×10⁻² s | exactly one decade |

**Boundary conditions.**

* `y`-lo — `MovingNoSlipWall::new(U, 0, 0)`, example-local in `common.rs`. The
  ghost velocity is reflected *about the wall velocity*, `u_g = 2U − u_i`, so the
  face-interpolated velocity is exactly `U`; density and pressure are copied from
  the interior (adiabatic). With `u_wall = 0` this reduces to the shipped
  `cfd_boundary::NoSlipWall`, and `assert_reduces_to_noslip()` **asserts** that at
  run time on a state with all three velocity components non-zero, to `1e-13`
  relative on every conserved component. The residual is in every JSON as
  `movingwall_vs_shipped_noslip_rel` and is gated. The wall BC is therefore a
  strict generalisation of the shipped one, not a parallel implementation of it.
* `y`-hi — `SlipWall` (zero shear). The domain must be tall enough that the
  diffusion front never reaches it. At the latest sample time the exact profile
  gives `erfc(L / (2√(νT₃))) = erfc(3.5355) = 5.6 × 10⁻⁷`; every run reports the
  measured `u_top/U` and `sweep.py` gates it below `10⁻⁵`.
* `x` — repo default `SupersonicOutflow`, i.e. zero-gradient copy. Since
  `∂/∂x = 0` holds exactly here (uniform initial state, nothing varies in `x`),
  this is not an approximation: the `x` Laplacian of every primitive is exactly
  zero and the two `x` fluxes cancel exactly.
* `z` — `SlipWall` on both sides of a single spanwise cell. `SlipWall` reflects
  only the wall-normal (`w`) component, so the ghost `u` equals the interior `u`
  and the `z` Laplacian of `u` is exactly zero.

**Flux: HLLC, not Rusanov.** This matters more than anything else in the setup.
On a `y` face, Rusanov applies a dissipation `½ max|S| Δ(ρu)` to the *tangential*
momentum, with `max|S| ≈ a₀`. That is an artificial viscosity
`μ_num ≈ ½ ρ a₀ Δy ≈ 174 Δy` Pa·s, which at `ny = 512` (`Δy = 2 × 10⁻³ m`) is
`0.34` against a physical `μ = 1` — a 34 % error in the viscosity being measured,
and worse on every coarser grid. HLLC advects the tangential component with the
contact speed `S*`, which vanishes with the normal velocity `v`; here `v` is a
pure compressibility artefact of order `M·U`, so HLLC's tangential dissipation is
many orders below `μ`. The shipped Poiseuille gate makes the same choice for the
same reason. **This benchmark says nothing about Rusanov's unsteady viscous
accuracy** — see §5 weakness 3 and the FOLLOWUP.

**Integrator / reconstruction.** `IntegratorPlugin::rk3()` (SSP-RK3,
Gottlieb–Shu), `muscl: false`. MUSCL is off deliberately: the quantity under test
is the viscous Laplacian plus the time integration, and a limiter on the inviscid
reconstruction would add a second, grid-dependent error to the spatial ladder.

**Why `fixed_dt`.** Every run sets `SolverConfig::fixed_dt`, so the three sample
times land on whole steps and the closed form can be evaluated at the clock the
solver actually reached (`t_actual_s` in the JSON) rather than at the nominal
target. `dt_cfl()` in `main.rs` replicates `cfd_solver::cfl_system`'s estimate —
`inviscid_lambda` over the per-axis spacings plus the viscous spectral radius
`2ν Σ 1/h_i²` — to pick that step. It is kept in sync with `cfl_system` as of
`main @ 9f27474`, i.e. **after** the 2026-12-05 CFL correction recorded in
`examples/bench_cfl_consistency/README.md`. Each JSON reports both `dt_s` and
`dt_cfl_s` so the effective CFL is auditable.

---

## 4. The three gates, and the bands

The bands below were fixed **before** the first ladder was run. They live in one
place, the top of `sweep.py`, which re-derives every verdict from the raw numbers;
the Rust binary writes **no verdict at all**, so a bug in the Rust reduction
cannot pass a gate by also writing its own pass.

Guards applied to *every* run, all gated: `stop_reason == "complete"` (a run that
hits its wall-clock cap exits 3 and is INCOMPLETE, never a PASS); the `erfc`
self-check residuals below `1e-9`; `movingwall_vs_shipped_noslip_rel` below
`1e-13`; `u_top/U` below `10⁻⁵` (far field unreached); `max Mach` below `10⁻⁵`
(incompressible limit held).

### 4.1 Gate 1 — spatial order on a 4-level wall-normal ladder

`ny ∈ {64, 128, 256, 512}`, `dt` from `dt_cfl(ny)` at CFL 0.3 at each level.
At each of the three sample times, the relative `L2` error of the velocity
profile against `U erfc(η)` (RMS over owned cells, normalised by `U`; a
consistent discrete `L2` at every level) is recorded, and a least-squares order
is fitted across the four levels.

* **band: fitted order in [1.70, 2.30] at each of the three sample times.**
  Expected value 2: the only `y` discretisation acting on `u` here is
  `viscous_system`'s 2nd-order central Laplacian (the inviscid `y` flux of
  `x` momentum is `O(v) ≈ 0`), and the cell-centre-versus-cell-average sampling
  error is also `O(Δy²)`.
* band: the `L2` ladder is monotone decreasing at each sample time.
* band: finest-grid (`ny = 512`) relative `L2` ≤ `10⁻²` at each sample time.

### 4.2 Gate 2 — temporal order on a time-step ladder at fixed grid

`ny = 32` fixed; six time steps spanning a factor of 32, `dt = T₁/k` for
`k ∈ {120, 240, 480, 960, 1920, 3840}` (so the three sample times land on whole
steps at every level, and the coarsest level runs at an effective CFL of ≈ 0.6).

The closed form **cannot** measure this. At fixed grid the `O(Δy²)` spatial error
is independent of `dt` and dominates, so the error against `erfc` is flat down the
ladder. `sweep.py` prints that flat column for the record and measures the
temporal order by **self-convergence** instead: the norm of the difference between
consecutive ladder levels, `‖u_k − u_{k+1}‖₂ / U`, fitted against `dt_k`.

* **band: fitted order in [2.70, 3.30] at each of the three sample times.**
  Expected value 3 (SSP-RK3).
* Richardson orders from consecutive triples, `log₂(d_k/d_{k+1})`, are printed
  alongside as a reference-free cross-check.
* **WITHHELD condition, declared in advance:** if the largest consecutive
  difference falls below `10⁻¹²` the ladder is in the f64 noise floor and no
  temporal order is measurable; `sweep.py` then records WITHHELD with the number
  rather than fitting a slope through round-off.

### 4.3 Gate 3 — momentum-thickness growth over a decade in `t`

`ny = 512`, nine log-spaced samples over `t ∈ [2 × 10⁻³, 2 × 10⁻²] s` — exactly
one decade — from a single run with one fixed `dt`. `θ` is the midpoint-rule
integral of `(u/U)(1 − u/U)` over the owned column.

* band: the sampled span in `t` is at least 9.5× (i.e. a decade).
* **band: fitted exponent of `θ(t)` in [0.48, 0.52]** (exact `1/2`).
* **band: `|θ/θ_exact − 1| ≤ 0.02` at every one of the nine samples**, against
  `θ_exact = C_THETA √(νt)`.
* `δ₁` and its exponent are reported but **not** gated: the goal gates momentum
  thickness.

---

## 5. Where this test is weak

Stated plainly, because a validation that hides its weaknesses is a demo.

1. **An incompressible-limit solution compared against a compressible solver at
   finite Mach.** `u = U erfc(η)` solves the *incompressible* momentum equation.
   `cfd_solver` integrates compressible Navier–Stokes, so the comparison is only
   valid in the limit `M → 0`, and `M` here is `2.9 × 10⁻⁶`, not zero. The gas
   does compress slightly, viscous dissipation does heat it, and an acoustic
   transient does leave the impulsively started wall and reflect off the far-field
   slip wall. Every run therefore reports `mach_max`, `dT_max_K` and
   `drho_rel_max`, and `mach_max` is gated below `10⁻⁵` — but that is evidence
   that the finite-Mach contamination is *small*, not that it is absent. The
   choice also costs accuracy at the other end: at `U = 10⁻³ m/s` the velocity
   field is 10⁻³ of the sound speed, so the profile is carried in the low bits of
   `ρu` relative to `ρe`. A sweep in `M` would separate the two effects and is
   not done here.
2. **A 1-D flow exercising one direction of the viscous operator only.** Nothing
   varies in `x` or `z`: the `x` and `z` Laplacians are *identically* zero by
   construction (zero-gradient `x` ghosts, `SlipWall` `z` ghosts), and `v = w ≈ 0`.
   So this gate exercises `viscous_system`'s `y` stencil on `u` and nothing else.
   It says nothing about the cross-derivative structure of the real stress tensor,
   nothing about the `x` or `z` stencils, nothing about non-uniform `y` spacing
   (`y_edges: None` everywhere here), and nothing about the viscous operator on a
   refined forest or across an MPI seam. A genuine 2-D or 3-D viscous gate is a
   separate goal.
3. **One flux function only.** HLLC. The case is unusable with Rusanov at these
   grids, for the reason computed in §3, so no Rusanov number is reported. That is
   a real and unflattering property of the shipped Rusanov flux in unsteady
   viscous flow, and it is a FOLLOWUP, not a finding of this gate.
4. **The viscous operator is non-conservative, and this gate cannot see that.**
   `viscous_system` forms `μ(T_cell) ∇²u` with cell-centred `μ`, not a
   face-flux divergence `∇·(μ ∇u)`. With `Viscosity::Constant` the two coincide
   exactly, so this benchmark — which uses constant `μ` for the reason in §3 —
   is blind to the difference. Under Sutherland `μ(T)` it would not be. Recorded
   as a FOLLOWUP.
5. **Only the first 2×10⁻² s.** The front reaches `η = 3.54` at the domain top at
   `T₃`; the gate does not and cannot run to a steady state, because Stokes' first
   problem has none.
6. **Self-convergence, not a reference solution, for the temporal order.** Gate 2
   measures the *consistency* of the time integration with its own `dt → 0` limit,
   not its agreement with the exact solution. A time integrator that converged at
   3rd order to the wrong answer would pass gate 2 and fail gate 1; the two gates
   are only meaningful together.

---

## 6. Deliberately out of scope: temperature and wall heat flux

There is **no temperature gate and no wall-heat-flux gate anywhere in this
benchmark**, by design.

The physical viscous-heating profile of Stokes' first problem requires an
**isothermal** wall — a prescribed wall temperature against which a wall heat flux
can be measured. The wall used here is adiabatic (the `MovingNoSlipWall` ghost
copies interior pressure and density, so `∂T/∂n = 0`). The isothermal wall
boundary condition is owned by the goal
**`cfd-efvm-isothermal-wall-heatflux`**, and the viscous-heating profile gate
belongs there, on top of it. `dT_max_K` is reported in the JSON purely as a
diagnostic of how far the run strayed from isothermal, and is not gated.

A second reason to keep temperature out: `viscous_system` computes the viscous
work term as `u·(μ∇²u)` rather than `∇·(τ·u)`. Those differ by
`μ|∇u|²`-type terms, which is exactly the viscous-heating physics. Gating a
temperature profile here would be gating that discrepancy by accident. Also a
FOLLOWUP.

---

## 7. Result

RESULT_PLACEHOLDER

---

## 8. Reproducing

```bash
# On elizabeth-hpc. Dispatches one mac-run job per Mac mini, each running its
# bucket of cases concurrently on that Mac, then pulls out/json/ back and
# re-checks every gate.
python3 examples/bench_stokes_first/sweep.py --run

# Anywhere, from the committed JSON: re-derive every verdict and rebuild the plots.
python3 examples/bench_stokes_first/sweep.py
```

One case by hand:

```bash
cargo run --release --bin bench_stokes_first -- \
    --mode profile --ny 128 --max-secs 900 \
    --out examples/bench_stokes_first/out/json/profile_ny128.json

cargo run --release --bin bench_stokes_first -- \
    --mode thickness --ny 512 --samples 9 --max-secs 2400 \
    --out examples/bench_stokes_first/out/json/thickness_ny512.json
```

`--max-secs` is a hard wall-clock cap. A run that hits it writes nothing useful,
prints `INCOMPLETE`, and **exits 3**; `sweep.py` refuses to score a level whose
`stop_reason` is not `"complete"`.
