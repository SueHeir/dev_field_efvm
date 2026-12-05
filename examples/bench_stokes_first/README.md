# `bench_stokes_first` — Stokes' first problem against `U erfc(η)`

**Evidence tier: analytical.** An impulsively started no-slip wall beneath
initially quiescent gas, compared against the closed-form solution of the
unsteady one-dimensional momentum equation. Three gates, all momentum-only:
a wall-normal grid ladder, a time-step ladder, and momentum-thickness growth
over a decade in time.

**Status: FAIL recorded, by design.** 70 of 71 gated checks pass. Gate 1
(spatial order 2.0026 / 2.0013 / 2.0004) and gate 3 (momentum-thickness exponent
0.499969, worst ratio error 8.4e-5) PASS. Gate 2 PASSes at two of three sample
times (3.0107, 3.0424) and FAILs at the third with a fitted order of 2.4580
against a band of [2.70, 3.30], because the two finest rungs of that ladder sit
on the f64 round-off floor and the declared floor test did not catch it. Full
numbers, diagnosis and a minimal reproducer in §7.

| | |
|---|---|
| binary | `cargo run --release --example bench_stokes_first -- --mode {profile,thickness} ...` |
| driver | `python3 examples/bench_stokes_first/sweep.py [--run]` |
| evidence | `out/json/*.json` (11 committed records, one per ladder level), `out/recheck.txt` (the verbatim verdict table), `plots/*.png` (committed) |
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

**Primary source, with equation numbers.** Two independent textbook statements,
both verified against page-level scans of the editions named (not recalled, and
not taken from the repo's bibliography, which contains no viscous-exact-solution
entry):

| source | section | equation | what it states |
|---|---|---|---|
| **White, F. M., *Viscous Fluid Flow*, 2nd ed., McGraw-Hill, 1991** | **§3-5, "Unsteady Flows with Moving Boundaries"**, p. 137 | **Eq. (3-107)** | `u/U₀ = 1 − erf(y/(2√(νt))) = erfc(y/(2√(νt)))` |
| **Schlichting, H., *Boundary-Layer Theory*, 7th ed., McGraw-Hill, 1979** | **Chap. V, "Exact solutions of the Navier-Stokes equations"**, §V.a.4, *"The flow near a suddenly accelerated plane wall; Stokes's first problem"*, p. 90 | **Eq. (5.22)**, with `η` from **Eq. (5.19)** | `u = U₀ erfc η`, `η = y/(2√(νt))` |

White's §3-5 states the reduced problem as his Eq. (3-105)
(`∂u/∂t = ν ∂²u/∂y²`), the general moving-plate statement as (3-106), and the
*suddenly stopped* plate (the `erf` complement) as (3-108). Schlichting's chain on
p. 90 is (5.19) `η = y/(2√(νt))` → (5.20) `u = U₀ f(η)` → (5.21) `f'' + 2ηf' = 0`
→ (5.22) `u = U₀ erfc η`.

Schlichting's footnote on the same page is worth repeating, since this case is
often called the Rayleigh problem: *"Some authors refer to this problem as the
'Rayleigh problem'; there is no justification for this designation because the
problem can be found fully discussed"* in Stokes' 1851 paper. This README uses
Stokes' name throughout.

The modern Schlichting & Gersten editions (8th, Springer 2000; 9th, Springer
2016) move the case to **Chap. 5, §5.3.1, "Flow at a Wall Suddenly Set into
Motion (First Stokes Problem)"**, p. 126, with `η` as **Eq. (5.95)** and the
solution as **Eq. (5.97)**, p. 127. The section number, title and page and
Eq. (5.95) are verified directly; **(5.97)** is one step of inference — the
right-margin numbers (5.96)–(5.98) could not be read off against their own
equation lines, and the identification rests on p. 128's *"From Eq. (5.97) we
find the wall shear stress to be τ_w = μ(∂u/∂y)_w = −ρU₀√(ν/(πt))"*. It is
flagged here rather than asserted. The 7th-edition number (5.22) and White's
(3-107) are the two citations this benchmark relies on.

**What the books do *not* give, and this README therefore does not claim.**

* **No equation number for White's 3rd (2006) or 4th (2022) edition.** No
  digitised text of either chapter 3 is reachable, and chapter 3 lost a section
  between the 2nd and 3rd editions, so the pre-§3-5 numbering may have shifted.
  Cite (3-107) as **2nd ed.** only.
* Neither book gives a section *titled* "flow due to a suddenly accelerated
  plate" — in White that is an index entry (p. 610), and the suddenly
  accelerated plate is "Case 1" inside the body of §3-5 with no heading of its
  own.
* **Neither book quotes a displacement or momentum thickness for this profile.**
  §2.3 therefore presents `δ₁` and `θ` as *derived*, and verifies them
  numerically, rather than quoting them.
* The books' own layer-thickness conventions, for completeness and **not**
  gated here: White 2nd ed. **Eq. (3-109)**, p. 138, `δ ≈ 3.64 √(νt)`, the point
  where `u/U = 0.01` (`erfc(β) = 0.01`, `β ≈ 1.82`); Schlichting 7th ed.
  **Eq. (5.23)**, p. 91, `δ = 2η₀√(νt) ≈ 4 √(νt)` with the looser statement that
  (5.22) *"has a value of about 0.01 at η = 2.0"*; and Schlichting & Gersten
  8th/9th ed. **Eq. (5.99)**, p. 128, `δ = 3.6 √(νt)`. Note that Schlichting's
  constant **changed between editions** (4 → 3.6) and that the modern editions
  agree with White. The frequently repeated value `u/U = 0.0047` at the 7th
  edition's `η₀ = 2.0` is simply `erfc(2) = 0.0046777`; it is **not** a criterion
  either book states, so it is not used here.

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

Those two integrals are standard and citable independently of this repo: Wolfram
MathWorld, *"Erfc"* (<https://mathworld.wolfram.com/Erfc.html>), gives them as
its Eqs. (10) and (11); the first also follows from NIST DLMF §7.18,
Eq. 7.18.2 (<https://dlmf.nist.gov/7.18>) at `n = 1`, `z = 0`. Neither White nor
Schlichting states `δ₁` or `θ` for this profile, which is why they are derived
and numerically re-verified here instead of quoted.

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

**RESULT: FAIL — 70 of 71 gated checks pass; gate 2 fails at the last sample time
only, at `2.4580` against the band `[2.70, 3.30]`.** Recorded as a FAIL, with the
number, because the band was declared in advance and is not being moved now. The
cause is identified below and it is a defect in *this benchmark's measurement*,
not a defect found in `cfd_solver`. No crate was touched.

All 11 runs completed (`stop_reason == "complete"`), on
`Elizabeths-Mac-Mini` (mini-1) and `Elizabeths-Mac-Mini-2` (mini-2),
`aarch64-apple-darwin`, release, via `mac-run`. Wall clock per case: 0.1 s
(`ny = 32`, coarsest `dt`) to 61.4 s (`ny = 512`); the whole set is under two
minutes of compute on each Mac, so the wall-clock caps were never approached.

### Gate 1 — spatial order: **PASS**

| `ny` | `dy` [m] | `dt` [s] | CFL | rel. `L2` @ `t = 5e-3` | @ `1e-2` | @ `2e-2` |
|---|---|---|---|---|---|---|
| 64 | 1.5625e-2 | 9.4162e-6 | 0.2997 | 4.7837e-4 | 2.8362e-4 | 1.6840e-4 |
| 128 | 7.8125e-3 | 3.8139e-6 | 0.2999 | 1.1908e-4 | 7.0754e-5 | 4.2056e-5 |
| 256 | 3.9063e-3 | 1.3550e-6 | 0.3000 | 2.9738e-5 | 1.7679e-5 | 1.0511e-5 |
| 512 | 1.9531e-3 | 4.2644e-7 | 0.3000 | 7.4325e-6 | 4.4192e-6 | 2.6288e-6 |
| **fitted order** | | | | **2.0026** | **2.0013** | **2.0004** |

Textbook second order, to four digits, at all three sample times, with every
ladder monotone and the finest-grid error `2.6e-6`–`7.4e-6` of `U` against a band
of `1e-2`. Max-norm errors behave the same way (`1.58e-3 → 6.19e-6` at `T₃`). See
`plots/spatial_ladder.png`, whose right panel is the `η`-collapse of the
`ny = 512` profiles onto `erfc(η)` at all three times.

### Gate 2 — temporal order: **FAIL at `t = 2e-2 s`**, PASS at the other two

`ny = 32`; `dt` from `4.1667e-5 s` (effective CFL 0.6070) down to `1.3021e-6 s`
(CFL 0.0190). The error against `erfc` is flat to 6–7 significant figures down
the whole ladder (`1.9479e-3`, `1.1444e-3`, `6.7651e-4` at the three times), which
is the predicted behaviour from §4.2 and confirms that the closed form cannot
measure this gate. The self-convergence ladder:

| `t` [s] | `‖u_k − u_{k+1}‖₂ / U` for the 5 consecutive pairs | fitted order | Richardson per triple | verdict |
|---|---|---|---|---|
| 5e-3 | 1.1016e-8, 1.3583e-9, 1.6863e-10, 2.1005e-11, 2.6053e-12 | **3.0107** | 3.020, 3.010, 3.005, 3.011 | PASS |
| 1e-2 | 1.5711e-9, 1.9506e-10, 2.4295e-11, 3.0051e-12, 3.3349e-13 | **3.0424** | 3.010, 3.005, 3.015, 3.172 | PASS |
| 2e-2 | 2.2908e-10, 2.8529e-11, 3.5236e-12, 4.0035e-13, **3.8619e-13** | **2.4580** | 3.005, 3.017, 3.138, **0.052** | **FAIL** |

**Diagnosis.** At `T₃` the last two consecutive differences are `4.0035e-13` and
`3.8619e-13` — equal to within 3.5 %, giving a Richardson order of `0.052`. The
ladder has run into a floor, and the floor is round-off: the profile values are
`O(10⁻³)`, the difference being normalised by `U = 10⁻³`, so `3.9e-13` is an
absolute velocity difference of `3.9e-16 m/s`, which is a few ulp of `10⁻³`
accumulated over the 15 360 steps (× 3 RK stages) the finest level takes to reach
`T₃`. The three *resolved* triples at that same time give `3.005`, `3.017`,
`3.138` — third order, exactly as at the earlier times. So what fails is the
five-point least-squares fit, which happily averages one saturated rung in with
four good ones.

**The declared WITHHELD rule did not catch it, and that is the real finding.**
§4.2 declared a floor test on the *largest* consecutive difference
(`2.2908e-10` here, far above `1e-12`), not a per-rung test. The correct rule is
per-difference — drop any rung whose difference is within a few percent of the
next one, or require `d_k / d_{k+1} > 4` before including the pair — and it would
have made this a 3-rung PASS at `T₃` rather than a 5-rung FAIL. **That change is
not being made in this PR**, because changing the gate after seeing the number is
band-fitting, which is an automatic rejection in this repo. It is written up as a
FOLLOWUP, where the corrected rule can be declared before it is applied.

**Minimal reproducer** (two runs plus six lines of Python; ~3 s total):

```bash
cargo build --release --example bench_stokes_first
for k in 960 1920 3840; do
  ./target/release/examples/bench_stokes_first --mode profile --ny 32 --steps-t1 $k \
      --out /tmp/stokes_k$k.json
done
python3 -c '
import json, math
def u(k): return json.load(open(f"/tmp/stokes_k{k}.json"))["profiles"][2]["u"]  # [2] = T3
def d(a, b): return math.sqrt(sum((x-y)**2 for x, y in zip(u(a), u(b))))/len(u(a))**0.5/1e-3
print("d(960,1920) =", d(960, 1920))     # 4.0035e-13
print("d(1920,3840) =", d(1920, 3840))   # 3.8619e-13  <- same number: round-off floor
print("ratio =", d(960,1920)/d(1920,3840), "(third order would give 8)")'
```

### Gate 3 — momentum-thickness growth: **PASS**

Nine samples over `t ∈ [2.0000e-3, 2.0000e-2] s`, span exactly `10.000×`,
`ny = 512`, one fixed `dt = 4.2644e-7 s`.

* **Fitted exponent of `θ(t)`: `0.499969`** against the exact `1/2` and a band of
  `[0.48, 0.52]`. Recomputed independently in `sweep.py` from the raw `(t, θ)`
  samples and agreeing with the binary's own reduction to `< 1e-12`.
* **Worst `|θ/θ_exact − 1|` over the nine samples: `8.4325e-5`** against a band of
  `0.02`, i.e. 237× inside it. The ratio is monotone in `t`
  (`1.000084 → 1.000008`), consistent with a shrinking `Δy/δ`.
* Reported, not gated: `δ₁` exponent `0.500044`, worst
  `|δ₁/δ₁,exact − 1| = 1.1923e-4`.

The diffusion rate is therefore **not** wrong: `θ` tracks
`2(√2−1)/√π · √(νt)` to better than one part in 10⁴ across a full decade in `t`.
See `plots/thickness.png`.

### Compressibility, for the record (not gated beyond the Mach guard)

Across every run: `max Mach ≤ 2.869e-6`, `max |ΔT| ≤ 1.443e-10 K`,
`max |Δρ|/ρ₀ ≤ 5.52e-14`. The far-field slip boundary is reached only in the
sense that `u_top/U` rises to `1.149e-6`–`1.984e-6` at `T₃`, against the exact
`erfc(L/(2√(νT₃))) = 5.6e-7` — same order, and three to four decades below the
errors being measured. The acoustic transient from the impulsive start is thus
measurable but immaterial here, which is the evidence behind §5 weakness 1 and
not a substitute for the Mach sweep that weakness asks for.

---

## 8. Reproducing

```bash
# On elizabeth-hpc. Dispatches one mac-run job per Mac mini, each running its
# bucket of cases concurrently on that Mac, then pulls out/json/ back and
# re-checks every gate. This is how the committed numbers were produced.
python3 examples/bench_stokes_first/sweep.py --run

# Anywhere that can build the workspace: run all 11 cases here, sequentially,
# with plain cargo. No Mac, no mac-run. This is the form validation/manifest.toml
# quotes. About two minutes of compute.
python3 examples/bench_stokes_first/sweep.py --run-local

# Anywhere, from the committed JSON: re-derive every verdict and rebuild the plots.
python3 examples/bench_stokes_first/sweep.py
```

One case by hand:

```bash
cargo run --release --example bench_stokes_first -- \
    --mode profile --ny 128 --max-secs 900 \
    --out examples/bench_stokes_first/out/json/profile_ny128.json

cargo run --release --example bench_stokes_first -- \
    --mode thickness --ny 512 --samples 9 --max-secs 2400 \
    --out examples/bench_stokes_first/out/json/thickness_ny512.json
```

`--max-secs` is a hard wall-clock cap. A run that hits it writes nothing useful,
prints `INCOMPLETE`, and **exits 3**; `sweep.py` refuses to score a level whose
`stop_reason` is not `"complete"`.

`--steps-t1` lets you pick `dt` directly, including values the scheme is not
stable at. That is deliberate and it fails loudly: a smoke run at `--ny 16
--steps-t1 20` (`dt = 2.5e-4 s`, effective CFL ≈ 1.9, i.e. past the
`ω₁ + ω₂ + ω₃ ≤ 1` bound `cfd_solver::inviscid_lambda` is documented against)
panics at `main.rs` with `state went non-physical` on
`x86_64-unknown-linux-gnu` rather than returning a plausible-looking profile.
The six levels of the committed temporal ladder run at effective CFL 0.6070 down
to 0.0190 and all complete. Checked 2026-12-05 on elizabeth-hpc.
