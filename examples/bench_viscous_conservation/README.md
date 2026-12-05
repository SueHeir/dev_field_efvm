# `bench_viscous_conservation` — discrete conservation of the **viscous** path

> **The band came first.** The pass band in
> [§3](#3-the-pass-band-and-why-it-is-a-round-off-band) is the one committed in
> `8f70f41` ("fix the band from round-off scaling before any run") on the
> predecessor branch, *before* that branch's first production run and before this
> one's. It is unchanged here — not widened, not re-derived, not re-fitted. The
> two `dt` values it is evaluated at *were* tightened (§3.2), which makes every
> case stricter, never looser. The **power guard** in
> [§4](#4-the-power-guard--why-a-pass-here-is-not-vacuous) is new to this run and
> was likewise fixed before it.

Evidence tier: **verification (self-consistency)**, in the DIRT sense — this
compares the code against a mathematical property its own equations must have (a
conserved quantity in a closed domain), not against anything `dev_field_efvm` did
not produce. It is deliberately *not* filed as a validation; the validation of
the viscous operator against an external reference is
[`crates/cfd_solver/tests/poiseuille_channel_validation.rs`](../../crates/cfd_solver/tests/poiseuille_channel_validation.rs).

---

## 1. Why this case exists, and why it is only now meaningful

Every conservation gate this repository had before it is **inviscid Euler**:

| existing gate | what it conserves | viscous? |
|---|---|---|
| [`periodic_advected_pulse`](../periodic_advected_pulse/README.md) | total mass (`mass_tol`) | no — `viscous = false` |
| [`p4est_multirank`](../p4est_multirank/README.md) | global mass in a slip-wall box | no |
| [`bench_verification`](../bench_verification/README.md) | free-stream preservation, mass/energy, rank invariance | no |
| `crates/test_cfd/tests/p4est_euler.rs` | mass on a forest mesh | no (the name says so) |

The **entire entry-heating ladder is viscous** — plume–surface interaction,
re-entry, coupled material response — and nothing measured whether the viscous
RHS conserves what it must.

**Before 2026-12 there was nothing worth gating.** `viscous_system` added, per
cell,

```text
    (0,  mu lap(u),  mu lap(v),  mu lap(w),  u . (mu lap(u)) + kappa lap(T))
```

The correct total-energy viscous flux divergence is `div(tau.u) + div(kappa grad T)`,
and `div(tau.u) = u.(div tau) + tau:grad(u)`. Only the first half was present. The
shear-work term `tau:grad(u)` — **every watt of viscous heating** — was simply
discarded, so total energy *could not* be conserved, and a conservation gate
would only have re-measured a hole that was already known from the operator's
algebra. The predecessor run of this benchmark did exactly that and recorded the
FAIL honestly: branch `auto/cfd-efvm-viscous-conservation-box`, commit `977d6a1`,
energy drift 4–6 orders above the band, h-independent across `N = 32..256`, and
equal to the missing dissipation to five significant figures.

**`cfd_solver::assemble_viscous` is now a conservative face-flux difference.**
One `ViscousFaceFlux` per face, read with opposite sign by the two cells that
share it, carrying

```text
    RHS_i = sum_d [ tau_{i,d}|+ - tau_{i,d}|- ] / w_d
    RHS_E = sum_d [ G_d|+       - G_d|-       ] / w_d ,
    G_d   = sum_i tau_{i,d} ubar_i - q_d ,      q_d = -k dT/dx_d
    tau_ij = mu (du_i/dx_j + du_j/dx_i) - (2/3) mu (div u) delta_ij
```

Writing the energy flux as the divergence of `tau.u - q` is what makes it carry
**both** halves of `div(tau.u)`. Because each face has exactly one flux value,
`sum_c V_c RHS_c` telescopes to the domain-boundary flux. For a **stationary
adiabatic wall that boundary flux is identically zero**, so total energy in a
closed box is an *exact* discrete invariant — not an approximate one. That is
what makes a round-off band the right band, and what makes this a test the code
can fail for a real reason rather than a known one.

### 1.1 Why the walls really are exact

Three properties are load-bearing. They are checked by the controls rather than
assumed, but the algebra is worth stating because it is why the band is round-off
and not `O(h^p)`:

* **`NoSlipWall` copies `rho` and `rho_e` and negates all three momenta**
  (`crates/cfd_boundary/src/lib.rs`). So:
  * the HLLC star state has `u* = 0`, hence the **inviscid** mass and energy
    fluxes through the wall are identically zero;
  * the face velocity `0.5*(u_ghost + u_cell)` is identically zero in **all
    three** components, so the viscous shear-work flux
    `sum_i tau_{i,n} * 0.5*(u_lo + u_hi)_i` is identically zero *whatever `tau`
    is* — this does not depend on getting the stress right;
  * copying `rho` and `rho_e` leaves `|rho u|^2`, hence the kinetic energy, hence
    `p` and `T`, unchanged. So `T_ghost = T_cell`, the Fourier flux
    `-k (T_hi - T_lo)/h` is identically zero, and the wall is **adiabatic
    exactly** — not to `O(h)`.
* **The walls are stationary**, so they do no work.
* **On the z axis `w == 0`** and the slip ghost copies `u` and `v`, so the z-face
  velocity has zero normal component and the z-face shear-work flux vanishes too.
  The two z faces of the single z cell carry **bit-identical** stress (both take
  their tangential gradient one-sided from the same fluid cell, and `div u` is the
  same for both), so their difference is zero in floating point, not just in
  exact arithmetic.

### 1.2 Momentum is measured, and is deliberately **not** gated

All three momentum components are summed, reported in every table and written to
every JSON record. None is gated, because **momentum is not an invariant of a
walled box**: the walls exert a reaction force, and a non-zero wall momentum flux
*is* that force. Gating it would be gating a quantity the continuum problem does
not conserve either.

The cellular vortex happens to be symmetric enough that the net reaction nearly
cancels, and the measured momentum drift is consequently tiny. That is a symmetry
of this one initial condition, **not** a conservation law, and this benchmark does
not dress it up as one. Closing a momentum budget against the *integrated wall
impulse* is the honest version of that test; it is a separate piece of machinery
and it is in §8.

## 2. The two cases

Both are the same closed box: 2-D with `nx = ny = N`, `nz = 1` and slip
(symmetry) on the z axis, `NoSlipWall` on all four x and y sides. Gas is
calorically perfect air (`IdealGas::air()`, γ = 1.4, R = 287.058 J/(kg·K)),
uniform pressure `p₀ = 101325 Pa`. Flux scheme is **HLLC**; time integration is
**TVD-RK3** at a **fixed `dt`**, never CFL-chosen (§3.1).

HLLC and not Rusanov, for the same reason the Poiseuille gate uses it: Rusanov's
numerical viscosity `≈ ½ρah` is comparable to the physical `μ` at these
parameters, and mixing numerical with physical dissipation would make the energy
budget uninterpretable.

The initial velocity in **both** cases is the divergence-free **cellular vortex**

```text
    u(x,y) =  U sin²(πx/L) sin(2πy/L)
    v(x,y) = −U sin(2πx/L) sin²(πy/L)
```

with `U = 34 m/s`. Its divergence is `(πU/L)·sin(2πx/L)sin(2πy/L)` minus the same
thing, i.e. identically zero, and it **vanishes on all four walls** (both
components, at `x = 0, L` and `y = 0, L`). That matters: a Taylor–Green field has
a non-zero *tangential* velocity at the walls, so the no-slip ghost would create
an impulsive-start singularity at `t = 0` and the measured drift would be partly
an under-resolved startup layer. This field satisfies no-slip exactly at `t = 0`.

### 2.1 `box` — constant `μ`, uniform `T`, `L = 1 m`

Uniform `ρ₀ = 1.225 kg/m³` and `p₀`, so `T₀ = 288.14 K` and `a₀ = 340.3 m/s`,
giving **M = 0.0999**. The near-incompressible Mach number is deliberate: the
field stays smooth, no shock forms, no limiter switches, and the conservation
statement is not contaminated by a discontinuity.

`μ₀ = ρ₀UL/100 = 4.1650e-1 Pa·s`, i.e. `Re = ρUL/μ = 100`. That is ~2×10⁴ times
air's physical `1.8e-5 Pa·s`. `Viscosity::Constant` exists precisely so a case can
pin a Reynolds number in a compressible solver (see its doc comment in
`cfd_eos`), and at air's real `μ` on a 1 m box every viscous term here would sit
at the round-off floor and the benchmark would measure nothing. §2.2 is what that
restriction costs, and `sut_macro` is the run that demonstrates the floor.

### 2.2 `sutherland` — the shipped default `μ(T)`, across a temperature gradient

The same closed adiabatic box, but with **`Viscosity::Sutherland`** — air's own
`μ(T)`, which is `IdealGasPlugin`'s default and therefore what every
entry-heating case would actually use — and with an **initial temperature
gradient** so that `μ` is not uniform:

```text
    T(x) = T_m + T_a cos(pi x / L),    T_m = 450 K,  T_a = 250 K
    p    = p0  (uniform),              rho(x) = p0 / (R T(x))
```

`cos(πx/L)` has **zero normal derivative on both x walls**, so the adiabatic wall
is consistent with the initial condition and with the interior — there is no
startup kink in `T` to confound the measurement — and it is y-independent, so the
y walls are trivially adiabatic. `T` spans 200 K … 700 K, over which air's
Sutherland `μ` spans **1.3365e-5 … 3.4150e-5 Pa·s, a factor of 2.5553** (the
measured per-cell range is in Table 3).

**Why this is a different test, and not just a prettier one.** `viscous_face_flux`
forms the face viscosity as `μ_f = ½(μ_lo + μ_hi)` — one value, shared by the two
cells. A cell-centred operator of the `μ(T_c)·lap(u)` form instead evaluates `μ`
at each cell's own temperature, so the *same face* enters the two cells' RHS with
two different coefficients and the contributions no longer cancel. **With `μ`
uniform those two operators are indistinguishable**; only with `μ` varying is the
distinction live. Since every conservation-relevant gate in this repository pins
`Viscosity::Constant`, **nothing here exercises `Viscosity::Sutherland` with a
non-uniform `T` at all** — which is exactly the gap the predecessor's follow-up
named, and exactly the configuration the heating ladder runs in.

Conduction is live too, and has to telescope: `k = μ c_p / Pr` varies with `T` as
well, the Fourier flux across every interior face is non-zero and redistributes
heat, and the adiabatic walls must still pass exactly none of it.

#### Why the box is 50 µm, and the honest cost of that

`Viscosity::Sutherland` has **no amplitude knob** — it *is* air, `μ ≈ 1.8e-5 Pa·s`.
The ratio of the viscous energy transfer to the round-off band scales (derivation
in `main.rs`, `L_SUT`) as

```text
    power  ~  mu U^2 / ( L N^2 (a + U) E0 )
```

— **inversely with `L`**, and **independently of `dt` and of the step count**
(both the transfer and the band are linear in the number of substages, so they
cancel). So no amount of running longer or stepping smaller can lift air's own
`μ(T)` clear of the floor: only the geometry can. At `L = 1 m` the transfer is a
few bands and nothing can be concluded; `L = 5e-5 m` puts it 10³–10⁵ bands clear.
The `sut_macro` row of Table 3 is the `L = 1 m` run, kept in the matrix precisely
to show the floor and to show the power guard refusing to call it a PASS.

**The cost, stated plainly:** at 1 atm and 450 K the mean free path is
`λ ≈ 1.6e-7 m`, so a 50 µm box is at `Kn ≈ 3e-3` and a cell at `N = 128` is only
about two mean free paths across. **This configuration is not physically
realistic** and is not offered as such. It is legitimate here because discrete
conservation is a property of the **algebra** of the flux difference — one value
per face, equal and opposite — and not of whether the continuum assumption holds
for the geometry that produced the numbers. The claim this case supports is
"`assemble_viscous` conserves total energy to round-off when `μ` and `k` vary
across the mesh", not "air behaves like this in a 50 µm cavity". §7.2 repeats this
as a stated weakness, and the `sut_const_mu` control is what rules out the
geometry (rather than the transport model) being the thing under test.

### 2.3 The three controls and the one diagnostic

| id | what it isolates |
|---|---|
| `box_musweep_inviscid` | **control A**: `viscous = false`, the repository's existing inviscid path. Measures the round-off floor with the viscous system absent. |
| `box_musweep_mu0e0` | **control B**: `viscous = true` with `μ = 0`, so the viscous system is wired in and assembling fluxes but contributing exactly zero (`k = thermal_conductivity(0, …) = 0` too). If B drifted and A did not, the defect would be in the viscous system's *plumbing*, not its coefficient. |
| `sut_uniform_t` | the same micro box, same `dt`, but `T = 450 K` everywhere ⇒ Sutherland `μ` **uniform**. If the `sut_ladder` rungs passed and this failed, the problem would be the geometry, not `μ(T)`. |
| `sut_const_mu` | the same micro box **with** the temperature gradient, but `Viscosity::Constant(μ(450 K))`. This is the configuration the repository's existing constant-`μ` gates could already reach; `sut_ladder` minus this is exactly what `Viscosity::Constant` hides. |
| `sut_macro` | **non-gating diagnostic**: the sutherland case at `L = 1 m`. Expected INCONCLUSIVE, by design (above). |

Neither control A nor control B can dissipate anything, so the power guard does
**not** apply to them — they exist to *measure* the floor, not to clear it. The
JSON records that distinction explicitly in `power_required`.

## 3. The pass band, and why it is a round-off band

Fixed before any production run, from round-off scaling alone:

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

Numerically: `tol(4096, 2000) = 1.705e-9`; `tol(16384, 1000) = 1.705e-9`;
`tol(65536, 1000) = 3.411e-9`.

**The band is a test, not a fudge factor,** because it makes falsifiable
predictions that the matrix checks directly:

| | round-off | a non-conservative viscous flux |
|---|---|---|
| scaling with **step count** | ∝ `n` (at worst) | ∝ `n` as well |
| scaling with **μ** | **independent of μ** | **∝ μ** |
| scaling with **h** | grows as `√N_cells` | **h-independent** (converges to a finite value) |

So μ and h are the discriminators, and the matrix sweeps both. The predecessor's
pre-fix measurement is the right-hand column measured: `|ΔE|/E₀` was `1.852e-5`,
`1.695e-4`, `8.624e-4` at `μ₀/10`, `μ₀`, `10μ₀` — a clean slope 1 in μ — and flat
at `≈2.94e-5` across `N = 32…256`. `plots/discriminators.png` draws those three
points as the "before" line so the two regimes can be compared on one axis. They
are used **nowhere** in any verdict here.

### 3.1 Why `dt` is fixed and identical within each sweep

A CFL-chosen `dt` would shrink when `μ` grows, which would confound
dt-dependence with μ-dependence and make the μ column of the discriminator
meaningless. Every case therefore runs at `SolverConfig::fixed_dt`, and within a
sweep every case runs at the **same** `dt` and the **same** step count — so in
the resolution ladder, every rung ends at the same physical time and `h` is the
only thing that varies.

### 3.2 Stability: why no drift here can be a stability artefact

The two limits **add**, which is what `cfl_solver::cfl_system` itself does, over
all three axes:

```text
    lambda = (|u| + a)(1/dx + 1/dy + 1/dz) + 2 D (1/dx² + 1/dy² + 1/dz²)
```

Every declared `dt` here is held to `dt·λ ≤ 0.25`. That is stricter than the
solver's own default (`SolverConfig::cfl = 0.4`) and, per `cfl_system`'s own doc
comment, 0.4 already carries ~1.9× of margin against the explicit diffusion
limit — so 0.25 is ~3× inside it.

Two deliberate departures from what `cfl_system` computes, both making the
estimate **tighter**, never looser:

* `D` is the **thermal** diffusivity `α = μ/(ρ·Pr)`, not the kinematic `ν` that
  `cfl_system` uses. At `Pr = 0.72`, `α = 1.389 ν`, which also exceeds the `4/3 ν`
  at which the full Newtonian stress diffuses the normal velocity component. So
  `α` is the largest diffusivity in the problem, and since the viscous operator
  now carries the Fourier term, conduction is a real stability constraint that
  `cfl_system` **does not account for**. That is a finding about `cfl_system`, not
  about this benchmark; it is in §8.
* `D` and `a` are evaluated at the **hottest** cell, where both are largest.

**Both of the predecessor's `dt` values were re-derived under this criterion
rather than inherited**, because its own arithmetic used `ν` over two axes
instead of `α` over three: its μ sweep at `dt = 2.5e-6` comes out at `dt·λ = 0.470`
and its ladder at `dt = 8.0e-7` at `0.379`. Both are halved here. (Its *first*
attempt, `dt = 1.0e-5`, was far worse and duly drove a case non-physical, which
the verdict logic recorded as INCOMPLETE and never as PASS.) **No band was touched
in either revision.**

`sweep.py --plan` regenerates this table from the same constants the cases are
built from, so it cannot drift from what is actually run:

```
  case                                    L [m]     N      dt [s]  dt*lambda
  (a) mu sweep N=64, 10*mu0           1.000e+00    64   1.250e-06     0.2349
  (a) mu sweep N=64, mu0              1.000e+00    64   1.250e-06     0.1043
  (b) ladder N=32, mu0                1.000e+00    32   5.000e-07     0.0194
  (b) ladder N=64, mu0                1.000e+00    64   5.000e-07     0.0417
  (b) ladder N=128, mu0               1.000e+00   128   5.000e-07     0.0951
  (b) ladder N=256, mu0               1.000e+00   256   5.000e-07     0.2366
  (c) sutherland N=32                 5.000e-05    32   3.000e-11     0.0394
  (c) sutherland N=64                 5.000e-05    64   3.000e-11     0.0928
  (c) sutherland N=128                5.000e-05   128   3.000e-11     0.2410
  (d) sut_uniform_t N=64              5.000e-05    64   3.000e-11     0.0661
  (e) sut_const_mu N=64               5.000e-05    64   3.000e-11     0.0856
  (f) sut_macro N=64                  1.000e+00    64   2.000e-06     0.2167
  worst dt*lambda = 0.2410  -> OK
```

## 4. The power guard — why a PASS here is not vacuous

**A conservation test passes trivially if nothing happens.** This is the single
biggest way a gate like this can be worthless, and the band alone cannot see it.
So a second threshold, pre-registered alongside the band, is required of every
case whose transport *can* dissipate:

```text
    power = |ΔKE_visc / E₀| / tol              must be >= SNR_MIN = 1e3
    ΔKE_visc = ΔKE(this run) − ΔKE(the same run with viscous = false)
```

Clearing it means: **the viscous terms moved at least a thousand bands' worth of
energy out of kinetic, and total energy still did not move by one band.** A case
that satisfies the band but not the guard is reported **INCONCLUSIVE**, never
PASS.

### 4.1 The subtraction is load-bearing, and the first attempt at this guard was wrong

The first version of this guard used the **raw** `ΔKE`, and that is not the
viscous dissipation. A closed box at `M ≈ 0.1` exchanges kinetic and internal
energy *reversibly* through pressure work as the vortex drives acoustic motion in
the cavity, and that exchange is there with the viscous terms switched off. The
first full matrix run measured it directly:

| `box`, N = 64, 2000 steps | ΔKE/E₀ raw | raw ÷ band |
|---|---|---|
| `viscous = false` (control A) | −1.548e-05 | 9.1e+03 |
| `viscous = true`, μ = 0 (control B) | −1.548e-05 | 9.1e+03 |
| constant μ₀/10 | −2.467e-05 | 1.4e+04 |
| constant μ₀ | −1.034e-04 | 6.1e+04 |
| constant 10μ₀ | −6.219e-04 | 3.6e+05 |

A raw-`ΔKE` guard would have credited `μ₀/10` with 1.4e4 bands of "viscous"
signal when **two thirds of it is not viscous at all**, and would have scored the
**inviscid control itself** at 9.1e3 — well past a 1e3 threshold. That is a guard
that cannot fail, i.e. not a guard. It is recorded here rather than quietly
corrected because the failure mode is instructive: a sanity threshold needs its
own null test as much as the gate does.

So every dissipating case now runs its own **inviscid twin in-process** — the
identical case, resolution, `dt`, step count and initial condition with
`viscous = false` — and subtracts its `ΔKE`. Both numbers are in every table and
every JSON record (`d_kinetic`, `d_kinetic_inviscid_twin`,
`d_kinetic_viscous_only`), so the subtraction is auditable rather than asserted.
The twin is run in-process, not as a separate matrix row, so a record is always
self-contained and the two trajectories can never be mismatched; its own
`stop_reason` is recorded and a capped twin makes the case INCOMPLETE.

**What the subtraction is, and is not.** It is a difference of two separate
trajectories, so it is exact only to the extent the two runs' *acoustic*
behaviour matches; the viscous run damps the acoustics slightly, so `ΔKE_visc`
carries an `O(viscous effect)` error on an `O(viscous effect)` quantity. It is an
**estimate, not an identity**. What recommends it is that it scales with `μ` the
way real dissipation must: across `μ₀/10 : μ₀ : 10μ₀` the corrected numbers from
the table above go `1 : 9.56 : 66.0` — linear at small `μ`, saturating once the
vortex has decayed appreciably inside the run — whereas raw `ΔKE` goes
`1 : 4.2 : 25`, which is neither.

An exact alternative exists and is not done here: call `assemble_viscous` on a
scratch state and reduce `Σ_c V_c u_c · (ρu)̇_visc` directly, which would also give
a *pointwise* check that `Σ_c V_c RHS_E = 0` rather than only a time-integrated
one. That is a sharper test than this benchmark performs and it is in §9's
follow-ups.

### 4.2 The complementary check, which needs no threshold

Reported next to the guard: in every viscous case `ΔE_int ≈ −ΔKE` to all printed
digits, i.e. the energy leaving the kinetic reservoir **appears as heat** instead
of vanishing. In the predecessor's pre-fix measurement the same two columns did
*not* balance — `ΔKE ≈ ΔE` while `ΔE_int ≈ 0`, energy destroyed rather than
converted. That contrast is the positive statement of what the face-flux rewrite
bought.

### 4.3 What `Φ` is now, and why it is not gated

The predecessor computed an independent discrete dissipation
`Φ = μ·h_z·Σ_faces[(Δu)² + (Δv)²]` and used `−ΔE/∫Φdt = 1` to *diagnose* the old
defect: the energy lost was exactly the missing dissipation. That identity was
derived for the old `μ·lap(u)` operator. `viscous_face_flux` assembles the real
`tau:grad(u)`, including the tangential and dilatational parts that `Φ` omits, so
**the ratio is no longer expected to be 1** and gating it would be gating the
wrong thing. Measured, it now comes out at `O(1e-9)` — i.e. the drift is nine
orders *below* the dissipation `Φ` estimates, which is the point.

`Φ` is still computed for constant-`μ` cases and still reported, as an
**explicitly non-gated** magnitude cross-check. The gated statement is that total
energy did not move; the powered statement is `ΔKE_visc`.

## 5. Results

**PASS — every gated case, on both invariants, with the viscous terms demonstrably
working.** Total energy and total mass hold at `O(1e-14)` relative drift against
bands of `4e-10 … 3e-9`, i.e. **four to five orders of magnitude inside** the
pre-registered band, while the viscous operator moves `5e3 … 3.6e5` bands' worth
of energy from kinetic to internal. Momentum is reported and not gated (§1.2).
The one non-gating diagnostic, `sut_macro`, reads **INCONCLUSIVE** as designed.

Every number below was measured on **both** Mac minis (`mini-1` and `mini-2`,
`aarch64-apple-darwin`, release) on this branch's landing base, main @ `16c9302`,
and every one of them was then reproduced on `x86_64-unknown-linux-gnu` on the
same base with all fifteen verdicts agreeing (§5.6). The per-case host is in the
provenance block at the end of this section and in each JSON record.

### 5.1 The headline, in four facts

1. **The energy drift does not scale with `μ`.** Across `μ₀/10 → 10μ₀` — a factor
   of 100 — `|ΔE|/E₀` moves between `1.25e-13` and `1.31e-13`, i.e. it does not
   move at all, while the *viscous* kinetic transfer over the same range grows by
   a factor **66**. The predecessor's pre-fix measurement of the same column grew
   `1.852e-5 → 8.624e-4`, a clean slope 1 in `μ`. That contrast is panel 1 of
   `plots/discriminators.png`, and it is the single clearest statement that the
   face-flux rewrite did what it was supposed to.
2. **It does not grow with refinement — it tracks the band.** Across `N = 32→256`
   at fixed `dt` and fixed step count, `|ΔE|/E₀` goes `6.09e-14 → 3.11e-14` while
   the band grows `4.26e-10 → 3.41e-9`. Relative to the band the drift *improves*
   by a factor 16. A non-conservative flux would have been h-independent in
   absolute terms (which is exactly what the predecessor measured: flat at
   `2.94e-5`).
3. **The dissipated energy becomes heat.** `ΔE_int = −ΔKE` to every printed
   digit in every viscous case. Pre-fix, `ΔKE ≈ ΔE` with `ΔE_int ≈ 0` — the
   kinetic energy was destroyed, not converted.
4. **`μ(T)` varying across the mesh changes nothing.** The Sutherland ladder runs
   with `μ` spanning a factor **2.555** across the box, so the face value
   `½(μ_lo + μ_hi)` and the cell value `μ(T_c)` genuinely differ, and conduction
   is redistributing heat the whole time. `|ΔE|/E₀` is `6.08e-14`, `5.76e-14`,
   `6.37e-14` at `N = 32, 64, 128` — indistinguishable from the uniform-`μ`
   control (`5.39e-14`) and from the `Viscosity::Constant` control at the same
   temperature gradient (`5.64e-14`). This is the gap the predecessor's follow-up
   named, and it is now closed.

### 5.2 The two negative controls

`viscous = false` and `viscous = true, μ = 0` produce **bit-identical** mass,
momentum and energy drifts (`-1.1911e-13`, `-6.0348e-16`, `-1.2453e-13`), so the
viscous system's mere presence changes nothing; only its coefficient does. Both
land ~4 orders inside the band. Neither is subject to the power guard — they
cannot dissipate, and they exist to measure the floor rather than clear it.

### 5.3 Tables

#### Table 1 — μ sweep (`box`, N = 64, 2000 steps, dt = 1.25e-06 s, identical for every μ)

| case | transport | mu [Pa·s] | steps | band | Δmass/mass₀ | Δp_x/p_ref (not gated) | ΔE/E₀ (gated) | |ΔE|÷band | ΔKE/E₀ raw | ΔKE/E₀ inviscid twin | ΔKE/E₀ viscous only | power ÷band | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `box` | `viscous=false` **(control A)** | 0.0000e+00 | 2000 | +1.705e-09 | -1.191e-13 | -6.035e-16 | **-1.245e-13** | 7.302e-05 | -1.548e-05 | +0.000e+00 | -1.548e-05 | 9.078e+03 (n/a) | **PASS** |
| `box` | `viscous=true`, μ=0 **(control B)** | 0.0000e+00 | 2000 | +1.705e-09 | -1.191e-13 | -6.035e-16 | **-1.245e-13** | 7.302e-05 | -1.548e-05 | +0.000e+00 | -1.548e-05 | 9.078e+03 (n/a) | **PASS** |
| `box` | constant μ₀/10 | 4.1650e-02 | 2000 | +1.705e-09 | -1.180e-13 | -2.587e-16 | **-1.311e-13** | 7.686e-05 | -2.467e-05 | -1.548e-05 | -9.188e-06 | 5.388e+03 | **PASS** |
| `box` | constant μ₀ | 4.1650e-01 | 2000 | +1.705e-09 | -1.222e-13 | +6.363e-17 | **-1.251e-13** | 7.336e-05 | -1.034e-04 | -1.548e-05 | -8.789e-05 | 5.154e+04 | **PASS** |
| `box` | constant 10μ₀ | 4.1650e+00 | 2000 | +1.705e-09 | -1.175e-13 | +2.249e-16 | **-1.277e-13** | 7.491e-05 | -6.219e-04 | -1.548e-05 | -6.065e-04 | 3.556e+05 | **PASS** |

#### Table 2 — resolution ladder (`box`, μ₀, 1000 steps, dt = 5e-07 s, identical at every rung)

| case | N | cells | band | Δmass/mass₀ | Δp_x/p_ref (not gated) | ΔE/E₀ (gated) | |ΔE|÷band | ΔKE/E₀ viscous only | power ÷band | verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| `box` | 32 | 1024 | +4.263e-10 | -5.112e-14 | -4.660e-19 | **-6.094e-14** | 1.430e-04 | -1.836e-05 | 4.308e+04 | **PASS** |
| `box` | 64 | 4096 | +8.527e-10 | -6.797e-14 | -5.188e-17 | **-6.485e-14** | 7.605e-05 | -1.846e-05 | 2.164e+04 | **PASS** |
| `box` | 128 | 16384 | +1.705e-09 | -4.894e-15 | -4.341e-17 | **-5.716e-14** | 3.352e-05 | -1.850e-05 | 1.085e+04 | **PASS** |
| `box` | 256 | 65536 | +3.411e-09 | -2.298e-13 | +1.792e-17 | **-3.110e-14** | 9.120e-06 | -1.851e-05 | 5.429e+03 | **PASS** |

#### Table 3 — Sutherland μ(T) across a temperature gradient (T = 450 ± 250 K, 1000 steps, dt = 3e-11 s)

| id | what it is | L [m] | N | μ range at t=0 [Pa·s] | μ_hi/μ_lo | band | Δmass/mass₀ | Δp_x/p_ref (not gated) | ΔE/E₀ (gated) | |ΔE|÷band | ΔKE/E₀ viscous only | power ÷band | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `sut_ladder_n32` | Sutherland μ(T), T gradient, N=32 | 5.000e-05 | 32 | 1.3382e-05 .. 3.4141e-05 | 2.5512 | +4.263e-10 | -6.272e-14 | -6.206e-03 | **-6.077e-14** | 1.425e-04 | -2.524e-05 | 5.921e+04 | **PASS** |
| `sut_ladder_n64` | Sutherland μ(T), T gradient, N=64 | 5.000e-05 | 64 | 1.3369e-05 .. 3.4148e-05 | 2.5543 | +8.527e-10 | -6.272e-14 | -6.139e-03 | **-5.764e-14** | 6.760e-05 | -2.537e-05 | 2.976e+04 | **PASS** |
| `sut_ladder_n128` | Sutherland μ(T), T gradient, N=128 | 5.000e-05 | 128 | 1.3366e-05 .. 3.4150e-05 | 2.5550 | +1.705e-09 | -3.404e-14 | -6.114e-03 | **-6.369e-14** | 3.735e-05 | -2.543e-05 | 1.491e+04 | **PASS** |
| `sut_uniform_t` | control: Sutherland μ(T), **uniform T** ⇒ μ uniform | 5.000e-05 | 64 | 2.5323e-05 .. 2.5323e-05 | 1.0000 | +8.527e-10 | -2.858e-14 | -9.869e-17 | **-5.388e-14** | 6.319e-05 | -2.657e-05 | 3.117e+04 | **PASS** |
| `sut_const_mu` | control: **`Viscosity::Constant`**, same T gradient | 5.000e-05 | 64 | 2.5323e-05 .. 2.5323e-05 | 1.0000 | +8.527e-10 | -6.122e-14 | -6.869e-03 | **-5.638e-14** | 6.613e-05 | -2.650e-05 | 3.108e+04 | **PASS** |
| `sut_macro` | diagnostic (not gated): same case at **L = 1 m** | 1.000e+00 | 64 | 1.3369e-05 .. 3.4148e-05 | 2.5543 | +1.705e-09 | -1.272e-13 | -4.590e-02 | **-1.214e-13** | 7.116e-05 | -8.637e-09 | 5.065e+00 **<guard** | **INCONCLUSIVE** |

### 5.4 `sut_macro` — the diagnostic that is *supposed* to fail the guard

The same Sutherland case at `L = 1 m` instead of 50 µm. Its energy drift is
`-1.214e-13`, comfortably inside the band — but net of its inviscid twin the
viscous terms moved only `-8.64e-9` of `E₀`, i.e. **5.07 bands**, against a guard
of 1000. It is reported **INCONCLUSIVE**, not PASS.

This row is the justification for §2.2's 50 µm geometry, and it is also the
null test for the guard itself: a threshold that nothing in the matrix can fail
is not a threshold. Note that the *first* version of this guard, on raw `ΔKE`,
scored this same case at `1.047e4` and passed it — see §4.1.

### 5.5 `Φ`, the non-gated diagnostic

`−ΔE / ∫Φ dt` for the constant-`μ` cases:

```
box_ladder_n128        3.083e-09
  box_ladder_n256        1.677e-09
  box_ladder_n32         3.304e-09
  box_ladder_n64         3.503e-09
  box_musweep_mu0        1.407e-09
  box_musweep_muhi       2.085e-10
  box_musweep_mulo       1.409e-08
  sut_const_mu           2.112e-09
```

Pre-fix this ratio was `1.0000` — the drift *was* the missing dissipation. It is
now `O(1e-9)`: the drift is nine orders below the energy the viscous terms are
moving. That is the same statement as the power column, from the other side.

### 5.6 Provenance, and the cross-platform leg

**Both legs are now from the same base, and the Mac leg is now both minis.**
The committed `out/json/` batch is a **two-Mac** run (`mini-1` + `mini-2`,
`aarch64-apple-darwin`, release) on **main @ `16c9302`** — this branch's landing
base — dealt across the two hosts by `sweep.py --run`, 8 cases on mini-1 and 7
on mini-2. All fifteen `stop_reason`s are `completed`; no case came near the
900 s per-case cap (longest 46.5 s), so **no number in this document is from a
capped run.** The same fifteen cases were then re-run on **elizabeth-hpc**
(`x86_64-unknown-linux-gnu`, release, `sweep.py --local --jobs 4`, local `sim`
queue job 8500) on the **same base**: 15 of 15 `completed`, 14 of 14 gated cases
PASS, `sut_macro` INCONCLUSIVE as designed, longest case 232.6 s.

That closes the two provenance gaps the previous version of this section had to
record as gaps rather than silences:

* **The earlier batch was `mini-2` alone**, because `mini-1` had been in the
  wedged-launcher state since 2026-12-04 (`mac-run --status` → `BAD`, every
  non-system binary hanging at `_dyld_start`). It is no longer: `mac-run
  --status` reported `mini-1 OK active=1/4` and `mini-2 OK active=1/4`, both
  release builds returned rc 0 (`out/log/build_mini-1.log`,
  `build_mini-2.log`), and 8 of the 15 cases ran on mini-1.
* **The two legs were previously from different commits** (`9d2bc18` for the
  Macs, `7925717` for Linux), which is why `reference/xplat_mac_vs_hpc.json`
  carries a commit *per leg*. Both are now `16c9302`, and that file's
  `mac_commit` and `hpc_commit` are equal for the first time.

**The whole matrix was re-measured on this base, and every field a verdict rests
on is bit-identical to the batch taken four fleet merges earlier.** Comparing the
fifteen new records field by field against the fifteen committed at `9d2bc18`
over 20 fields each — `verdict`, `stop_reason`, `band`, `steps_done`,
`n_cells`, `dt`, `power_required`, `twin_stop_reason`, `d_mass`, `d_energy`,
`d_kinetic`, `d_internal`, `d_kinetic_inviscid_twin`, `d_kinetic_viscous_only`,
`power`, `snr_min`, `d_mom_x`, `d_mom_y`, `d_mom_z`,
`minus_dE_over_phi_integral`:

```
compared fields: identical=248  nan-pairs=7  differing=0
```

The 7 `nan` pairs are `minus_dE_over_phi_integral` in the cases where `Φ` is not
computed (§4.3), which compares unequal to itself; `wall_seconds` and `host` are
excluded, being the things that are *supposed* to move. **Seven of the fifteen
cases changed host** in that comparison (`box_ladder_n256`, `box_ladder_n64`,
`box_musweep_mu0`, `box_musweep_mu0e0`, `sut_ladder_n128`, `sut_ladder_n32`,
`sut_macro`, `sut_uniform_t` moved from mini-2 to mini-1), so the same 248
fields are simultaneously a **cross-host determinism check within aarch64** and
a **no-op check across the four fleet merges**. Both committed plots regenerate
**byte-identically** from the new records (`md5sum -c`, both `OK`), and all 15
generated result rows in §5.3 appear verbatim in this file.

**Why that bit-identity is the predicted outcome, checked rather than assumed.**
`git diff 961035e 16c9302 -- crates/` is **empty** — the two most recent merges
are `bench_ausm_plus_up`'s own evidence and documents. The four merges before
that *do* touch `crates/`, including **230 lines of
`crates/cfd_boundary/src/lib.rs`**, which is where §1.1's exactness argument
lives, so that one was read rather than waved past: those lines are the periodic
rank-wrap halo rework (`validate_periodic_mesh`, `periodic_wrap_system`,
`HaloPeriodicity`) and **neither `NoSlipWall` nor `SlipWall` appears in the
diff at all**; `cfd_solver`'s changes are a new additive `diagnostics` module,
one additive `FluxPlugin::ausm_plus_up_with` constructor, and
`cfd_test_harness::serialize_mpi()` guards in `positivity.rs`'s tests;
`assemble_viscous`, `viscous_face_flux`, `integrate.rs` and the EOS transport
models are **untouched**. The one change this rebase did force on *this*
benchmark is in its own `main.rs`: FIELD's `UniformMeshConfig` gained an
`x_edges` field (main @ `60df1b8`) and FIELD is pinned to `branch = "main"`, so
the mesh literal needed `x_edges: None` — the uniform spacing this case already
had on the other two axes, and the graded path §7.4 records as deliberately not
exercised.

```
box_ladder_n128        host=mini-2 target=aarch64-apple-darwin stop_reason=completed wall=10.66s
  box_ladder_n256        host=mini-1 target=aarch64-apple-darwin stop_reason=completed wall=46.475s
  box_ladder_n32         host=mini-2 target=aarch64-apple-darwin stop_reason=completed wall=0.666s
  box_ladder_n64         host=mini-1 target=aarch64-apple-darwin stop_reason=completed wall=2.677s
  box_musweep_inviscid   host=mini-2 target=aarch64-apple-darwin stop_reason=completed wall=3.474s
  box_musweep_mu0        host=mini-1 target=aarch64-apple-darwin stop_reason=completed wall=5.372s
  box_musweep_mu0e0      host=mini-1 target=aarch64-apple-darwin stop_reason=completed wall=5.38s
  box_musweep_muhi       host=mini-2 target=aarch64-apple-darwin stop_reason=completed wall=5.297s
  box_musweep_mulo       host=mini-2 target=aarch64-apple-darwin stop_reason=completed wall=5.301s
  sut_const_mu           host=mini-2 target=aarch64-apple-darwin stop_reason=completed wall=2.65s
  sut_ladder_n128        host=mini-1 target=aarch64-apple-darwin stop_reason=completed wall=11.673s
  sut_ladder_n32         host=mini-1 target=aarch64-apple-darwin stop_reason=completed wall=0.741s
  sut_ladder_n64         host=mini-2 target=aarch64-apple-darwin stop_reason=completed wall=2.867s
  sut_macro              host=mini-1 target=aarch64-apple-darwin stop_reason=completed wall=5.806s
  sut_uniform_t          host=mini-1 target=aarch64-apple-darwin stop_reason=completed wall=3.06s
```

**The matrix has two platform legs and they agree on every verdict.**
`reference/xplat_mac_vs_hpc.json` compares them case by case, both legs read
from their own full-precision JSON:

* **15 of 15 verdicts identical** — fourteen PASS and `sut_macro` INCONCLUSIVE
  on both platforms.
* **15 of 15 cases inside the same band on both.** The band is a pure function
  of `N_cells` and `n_steps`, so it is bit-identical across platforms by
  construction, and both legs' drifts sit `9.1e-6 … 1.4e-4` of it.
* `ΔE/E₀` agrees to a relative **5.618e-3** worst case (`box_ladder_n32`, the
  smallest mesh and so the smallest absolute drift), and `power` to a relative
  **1.255e-11** worst case. `band_rel_diff` is exactly `0.0` in all fifteen.

**That comparison file is itself unchanged by the rebase, which is a result.**
Regenerated from the two new legs and diffed against the version taken at
`9d2bc18`/`7925717`, **every one of the fifteen per-case records and every
number in the summary came back identical**; the only differences are the three
commit strings, the provenance sentence, and the two fields added below. So four
fleet merges and a host reshuffle moved nothing here, and the file says so from
its own numbers rather than from an argument.

**One defect fixed in the generator while doing this.** `stage_xplat` labelled
each leg with the **first case's** host, which was harmless while the Mac leg
was one machine and wrong the moment it was two — it would have credited mini-2
with mini-1's eight cases. It now records `mac_hosts` / `hpc_hosts` (the full
host set of each leg) and `host_by_case` (the per-case host on both platforms),
and the `what` line names `mini-1+mini-2`.

That is the honest shape of the result: these are round-off magnitudes, so the
last two or three digits are *expected* to differ between x86_64 and aarch64
(FMA contraction, libm), and they do. What does not differ is anything a verdict
depends on — the drifts are four to five orders inside the band and the powers
one to three orders above the guard on both platforms, and no last-bit
difference can move that. This substantially discharges §7.10.

#### What was verified on this base

Everything below is on **main @ `16c9302`**, this branch's landing base.

| stage | where | result |
|---|---|---|
| `cargo build --release --bin bench_viscous_conservation` | mini-1 and mini-2, via `sweep.py --build` | rc 0 on both (`out/log/build_mini-1.log`, `build_mini-2.log`) |
| the 15-case matrix on aarch64 | mini-1 + mini-2, `sweep.py --run` | rc 0, 15/15 `completed`, **14 of 14 gated cases PASS**, `sut_macro` INCONCLUSIVE; `every gated case PASS` |
| the 15-case matrix on x86_64 Linux | elizabeth-hpc, `sweep.py --local --jobs 4` (queue job 8500) | rc 0, 15/15 `completed`, **14 of 14 gated cases PASS**, `sut_macro` INCONCLUSIVE |
| `sweep.py --plot`, which re-judges the committed JSONs and exits non-zero on any gated non-PASS | elizabeth-hpc | rc 0, `gated cases not PASS: none`, and **both committed PNGs regenerated byte-identically** |
| `sweep.py --xplat-*`, the cross-platform comparison | elizabeth-hpc | rc 0, `15/15 verdicts agree; 15/15 on the same side of their band` |
| the `validation/run.sh` smoke path, `--case quick` | elizabeth-hpc | rc 0, `quick gate = PASS` on both cases (0.3 s each) |
| `tools/registry.py index` | elizabeth-hpc | rc 0, and it now **writes** this benchmark's row — see §6.1, where the two blockers that previously stopped it have both been fixed on main |
| CI's clippy, verbatim | elizabeth-hpc, queue | **red, and red on pristine main too** — see §6.2 |

The `--case quick` output on that base, for the record:

```
box  constant mu0   (L = 1.000e0 m, dt = 1.000e-5 s)
    band (pre-registered)= 8.526513e-11
    d_energy / E0        = -1.078863e-14   <-- gated
    d_kinetic/ E0        = -9.678220e-5   (raw)
    d_internal/E0        = +9.678220e-5   <-- absorbs the kinetic loss
    d_KE viscous only    = -6.959030e-5
    power |d_KE_visc|/bnd= 8.162e5  (need >= 1e3)
    verdict              = PASS  (0.3 s, completed)

sut  sutherland     (L = 5.000e-5 m, dt = 3.000e-11 s)
    mu range over cells  = 1.338229e-5 .. 3.414099e-5 Pa.s
    T  range over cells  = 200.30 .. 699.70 K
    d_energy / E0        = -1.273871e-14   <-- gated
    d_kinetic/ E0        = -6.200054e-6   (raw)
    d_internal/E0        = +6.200054e-6   <-- absorbs the kinetic loss
    d_KE viscous only    = -5.251455e-6
    power |d_KE_visc|/bnd= 6.159e4  (need >= 1e3)
    verdict              = PASS  (0.3 s, completed)

  quick gate = PASS
```

## 6. Run strategy

Four stages, each a separate invocation, so nothing finished can be lost, plus one
reporting stage that touches no compute:

```sh
python3 examples/bench_viscous_conservation/sweep.py --plan    # matrix + stability, no compute
python3 examples/bench_viscous_conservation/sweep.py --build   # once per Mac
python3 examples/bench_viscous_conservation/sweep.py --run     # the matrix, both Macs
python3 examples/bench_viscous_conservation/sweep.py --plot    # plots + §5 tables
python3 examples/bench_viscous_conservation/sweep.py --local   # the same matrix on this host
# the cross-platform leg of §5.6, from two kept copies of out/json/:
python3 examples/bench_viscous_conservation/sweep.py \
    --xplat-mac <dir> --xplat-hpc <dir> --xplat-commit $(git rev-parse --short HEAD)
```

`--xplat` exists because `--run` and `--local` write into the *same* `out/json/`
(see §9 and the `bench.toml` case count), so comparing two platforms means keeping
a copy of each leg outside it. It is **reported, not gated**, and exits non-zero
only if the legs disagree on a verdict or on which side of its band a case fell —
not on a last-digit difference, which is the thing it exists to quantify.

`--run` groups the cases into **one `mac-run` invocation per Mac** rather than one
per case. Several fleet agents share the two Mac minis and `mac-run` queues beyond
4 concurrent jobs per host; 15 separate slot requests would sit behind other
agents' work for an unbounded time while these cases take seconds each. Each case
still writes its own JSON the instant it finishes and every JSON path is an
explicit `--pull`, and `mac-run` pulls even when the command failed — so a batch
killed partway still returns every case that had completed. Per-file pulls rather
than a directory pull are deliberate: a directory pull from two hosts at once
could delete the other host's results locally.

`--build` is also the single point at which the worktree is uploaded (`--run` uses
`mac-run --no-sync`, because mac-run's `rsync -a --delete` upload would otherwise
destroy a concurrently-running case's JSON), so it must be re-run after any source
edit even when nothing needs recompiling.

**Wall clock.** Every case carries `--max-seconds 900`; the binary stops itself,
writes `stop_reason` into its JSON, and the verdict logic maps any
`stop_reason != "completed"` or short step count to **INCOMPLETE**. A shell
`timeout` at `cap + 120 s` is a backstop, and if *that* fires `sweep.py` writes a
stub record with `stop_reason = "killed_by_harness_timeout"` and verdict
`NO_RESULT` rather than leaving a silent hole. **A capped case is never quoted as
a PASS** — there is no code path that can produce one.

The quick self-check needs no sweep driver and no Mac:

```sh
cargo run --release --bin bench_viscous_conservation -- --case quick
```

### 6.1 How this bench reaches `examples/VALIDATION.md`

`examples/VALIDATION.md` is no longer hand-edited: since `cfd-*-per-bench-registries`
it is generated by `tools/registry.py index` from one `bench.toml` per example, and
its own header says adding a benchmark "means adding `examples/<case>/bench.toml`
and nothing else: no row in this file". So this benchmark adds `bench.toml` and
leaves the generated index alone. Its row's numbers are all derived — nine energy
and mass drifts against the `band` in their own records, four powers against the
`snr_min` in theirs, and each of the fourteen gated cases' own recorded `verdict`,
plus `sut_macro`'s required `INCONCLUSIVE`: **28 gated checks, 28 in band.**

Four negative controls were run against the fragment itself, by mutating a copy of
the committed evidence, to check that the row is fail-loud rather than decorative:

| mutation | row becomes |
|---|---|
| `box_musweep_mu0.d_energy` → `1e-6` (outside its own band) | **FAIL**, 27 of 28 |
| `box_musweep_mu0.power` → `12` (under the guard) | **FAIL**, 27 of 28 |
| `box_musweep_mu0` marked `stop_reason = wall_clock_cap`, `verdict = INCOMPLETE` | **FAIL**, 27 of 28 |
| `sut_macro.verdict` → `PASS` (the guard stops biting) | **FAIL**, 27 of 28 |
| any one `out/json/*.json` removed | generator exits 2, writes nothing |

The third of those is why the per-case `verdict` checks are in the fragment at all.
With only the numeric gates, marking a case capped moved the row's *tallies* to
"13 of 14 gated cases PASS, 14 of 15 completed" but left its *word* at **PASS**,
because that case's drift was still inside its band. The goal this benchmark was
written for says a capped case is never quoted as a PASS; with the verdict checks
in, it cannot be.

**That blocker is gone, and the row now lands.** The previous version of this
section had to record that `tools/registry.py index` could not be run on `main`
at all — it exited 2 on a pristine checkout, for two reasons that belonged to
other work: `examples/bench_prandtl_meyer/` had no `bench.toml`, and
`examples/bench_stokes_first/bench.toml` quoted the literal `70 of 71` where
that README had moved on to `71 of 71`. **Both have since been fixed on main.**
Measured on this branch's landing base:

* `tools/registry.py index` on a **pristine clone of main @ `16c9302`** exits 0
  and regenerates `examples/VALIDATION.md` **byte-identically** to the committed
  file — so the index is self-consistent on main again.
* `tools/registry.py index` on **this tree** exits 0 and the diff against main's
  committed index is **one line added and nothing removed**: this benchmark's
  own row. So the row is in the committed `examples/VALIDATION.md` on this
  branch, generated rather than typed, and no other benchmark's row moves.

That ordering matters and was checked in that order, because the first version of
this rebase regenerated the index while the local `origin/main` ref was four
commits stale, and the output then *appeared* to revert two other benchmarks'
rows (`bench_ausm_plus_up`, `bench_amr_interface_order`). It was not a defect in
the generator and not a conflict with this bench — it was this branch being
behind. The check that distinguishes the two is "does a pristine clone of today's
main regenerate its own index unchanged?", and that is now part of what this
section records rather than something inferred from a diff.

The five controls above are consequently re-run through `index` itself — the
production path — rather than through `tools/registry.py`'s resolvers
(`load_fragments`, `row_text`) as before. The numbers in that table are that
run's output on this base.

### 6.2 CI's clippy gate is red on main, for a reason this branch does not touch

Recorded rather than quietly skipped, because this benchmark's own example code
*is* in `--all-targets` and so a red gate here could hide a real finding against
it. CI's command, verbatim:

```sh
cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings \
  -A clippy::excessive_precision -A clippy::approx_constant \
  -A clippy::neg_cmp_op_on_partial_ord -A clippy::doc_overindented_list_items
```

returns **rc 101 on this branch and rc 101 on a pristine clone of main @
`16c9302`**, with the *same single error* in both:

```
error: unused import: `FvMesh`
   --> crates/cfd_boundary/src/lib.rs:685:26
error: could not compile `cfd_boundary` (lib test) due to 1 previous error
```

That is a `#[cfg(test)]` import in the periodic-halo rework, in a crate this
branch does not touch (`git diff origin/main -- crates/` is empty here). To
show it is not masking anything of this benchmark's own, the same command
scoped to the crate that owns the example — `cargo +1.96.1 clippy --locked -p
dev_field_efvm --all-targets`, same four `-A`s — was run separately; its result
is in the table in §5.6. There is a `FOLLOWUP` for the one-line fix, which
belongs to whoever owns `cfd_boundary`, not here.

## 7. Where this test is weak

Stated plainly, because a verification that does not say what it fails to cover is
worth less than no verification:

1. **Adiabatic walls only.** The box's walls pass no heat, because `NoSlipWall` is
   the only viscous wall this repository has. A wall with a prescribed temperature
   or a prescribed heat flux is **not covered**, and that is exactly the wall every
   entry-heating case needs. The isothermal / heat-flux wall is
   `cfd-efvm-isothermal-wall-heatflux`; once it exists its conservation statement is
   *different* (total energy is no longer an invariant — the wall is a source) and
   this benchmark will need a companion case that checks the energy budget against
   the integrated wall flux instead.
2. **The `sutherland` case is not physically realistic.** At `L = 50 µm` and 1 atm
   the Knudsen number is `≈3e-3` and an `N = 128` cell is about two mean free paths
   across, i.e. the slip/transitional regime where continuum Navier–Stokes is not
   the right model. The geometry was chosen because `Viscosity::Sutherland` has no
   amplitude knob and `power ∝ 1/L` (§2.2), and it is defensible **only** because
   discrete conservation is a property of the flux difference's algebra rather than
   of the physics that produced the state. It supports "the operator conserves with
   `μ(T)` varying", not "air does this in a 50 µm cavity". Making the `μ(T)` test
   run at a realistic scale needs a scalable Sutherland (§8).
3. **Momentum is not gated** (§1.2), and the small measured drift is a symmetry of
   the cellular vortex, not a conservation statement. A wall-impulse momentum
   budget is a follow-up.
4. **Uniform mesh only.** `h` is constant in every direction in every case, so the
   non-uniform axis spacings `assemble_viscous` reads off `axis_centre_coords` are
   **never exercised**. Whether the operator still telescopes on a graded mesh is
   `cfd-efvm-graded-mesh-d2-telescoping`'s question, and this benchmark cannot see
   it. (The face-flux form makes telescoping much more likely than the old
   pre-inverted second difference did — each face still has one value — but "more
   likely" is not measured.)
5. **Serial, one rank, and the operator is known not to be rank-invariant.**
   `assemble_viscous`'s own doc comment says it: the *tangential* columns of `grad u`
   at a face are averaged from the two cells' centred gradients, a ghost has no
   centred gradient to offer (FIELD's halo moves only the six axis-face slabs, not
   the corner/edge diagonals), so a face with a ghost on one side takes its
   tangential gradient one-sided. At a **physical** boundary that is
   decomposition-independent; at a **subdomain** boundary under MPI it is not, and
   the tangential stress there differs by `O(h)` between rank layouts. Conservation
   itself should survive (the two cells sharing a face still read one value) but
   **nothing here measures that**, because this case is serial. The viscous
   cross-rank conservation statement is not covered by anything in the repository.
6. **2-D, with `w ≡ 0`.** The `z` component of the viscous operator is exercised
   only in its trivial branch, and the z faces contribute identically zero by the
   symmetry argument of §1.1 rather than by a non-trivial cancellation.
7. **Nearly divergence-free, so the dilatational stress is barely exercised.** Both
   initial fields are exactly divergence-free and at M ≲ 0.12 they stay nearly so,
   so the `-(2/3)μ(div u)` term in `tau` is small. It is *present* and is included in
   the conserved flux (unlike the pre-2026-12 operator, which omitted it entirely),
   and conservation does not depend on its size — but this case is not a sensitive
   test of it. A compressing/expanding flow, i.e. every shock-containing entry case,
   would be.
8. **One flux scheme, no reconstruction.** HLLC only, and no `MusclPlugin` — since
   main's `cfd-efvm-muscl-config-flag-and-clippy-retry` removed `SolverConfig`'s
   `muscl: bool`, reconstruction is a plugin choice and "first order" is expressed
   by not adding that plugin. Nothing here
   says whether a reconstructed scheme's viscous coupling is conservative.
9. **`Φ` shares the solver's mesh and primitive conversion**, so a defect in
   `cons_to_prim` or in the mesh geometry would move `ΔE` and `Φ` together. This
   matters much less than it did pre-fix, because `Φ` is no longer gated and the
   powered statement rests on `ΔKE`, which is read straight off the conserved state.
10. **Round-off magnitudes are platform numbers — now measured on two platforms,
    not one.** The committed records carry `host` and `target`. The same fifteen
    cases were run on `aarch64-apple-darwin` and on `x86_64-unknown-linux-gnu`
    (§5.6): all fifteen verdicts agree, all fifteen sit inside the same band on
    both, and `ΔE/E₀` differs by at most a relative `5.6e-3` between them. So the
    *verdicts* are demonstrably platform-independent, and both legs are now from
    the **same base commit**, which the earlier version of this measurement could
    not say. *Within* aarch64 the numbers are bit-identical across hosts and
    across four fleet merges of main: 248 of 248 compared fields, with seven of
    the fifteen cases changing mini (§5.6). What is still platform-specific is
    the last two or three digits *between* architectures — a difference of a few
    parts in a thousand of a 1e-13 quantity is what f64 round-off under a
    different FMA/libm looks like, and the controls' printed digits should not be
    treated as reproducible across architectures beyond that. Neither leg is a
    bitwise claim across platforms, and a future cross-architecture last-digit
    change would be a platform difference, not automatically a regression. What
    remains entirely untested is the **compiler** axis: every run here used the
    same rustc and the same `--release` profile.

## 8. What this benchmark says should happen next

Each of these is a proposed goal, not work done here. They are the gaps §7 names,
turned into the smallest thing that would close each one.

1. **Pointwise telescoping, not just time-integrated.** Call `assemble_viscous`
   on a scratch state and assert `Σ_c V_c RHS_E = 0` to round-off *at a single
   instant*, and reduce `Σ_c V_c u_c · (ρu)̇_visc` for an exact viscous
   dissipation that needs no inviscid twin (§4.1). Sharper than this benchmark,
   and much cheaper to run.
2. **Viscous conservation across an MPI rank boundary and a p4est seam.**
   `assemble_viscous`'s own doc comment says its tangential stress is not
   rank-count invariant; whether *conservation* survives decomposition is
   untested (§7.5). The inviscid equivalents are covered by `p4est_multirank`.
3. **The doubly periodic decaying shear layer**, this benchmark's dropped half.
   Blocked under MPI until FIELD has a periodic rank-wrap halo; worth running
   serially in the meantime, since a periodic domain makes **all three momentum
   components** exact invariants and so covers the one thing a walled box cannot
   gate (§1.2).
4. **A momentum budget closed against the integrated wall impulse**, which is the
   honest version of gating momentum in a walled box (§1.2).
5. **`cfl_system` does not account for conduction.** It uses `ν = μ/ρ`, but the
   operator now carries the Fourier term and `α = μ/(ρ·Pr) = 1.389 ν` at
   `Pr = 0.72` is the faster diffusion (§3.2). At the default `cfl = 0.4` the
   margin absorbs it, but the estimate is wrong in a direction that matters as
   soon as a case runs near the limit or `Pr` drops.
6. **A scalable Sutherland transport model.** `Viscosity::Sutherland` has no
   amplitude knob, which is the only reason the `μ(T)` case here runs in a 50 µm
   box at `Kn ≈ 3e-3` (§2.2, §7.2). A `Sutherland { mu_ref, t_ref, s }` variant —
   or a `ScaledSutherland { factor }` — would let the same `μ(T)` *shape* be
   tested at a physically sensible scale, and is what a non-air gas would need
   anyway.
7. **Graded-mesh telescoping.** `assemble_viscous` reads per-axis centre
   coordinates off `axis_centre_coords`; no case here has non-uniform spacing
   (§7.4).
8. **Conservation with the dilatational stress actually exercised**, i.e. a
   compressing flow rather than a near-divergence-free one (§7.7).

## 9. Files

| file | what it is |
|---|---|
| `bench.toml` | the registry fragment: the one place this benchmark appears in a shared surface. `examples/VALIDATION.md` is **generated** from it by `tools/registry.py index`, and every number its row quotes is read out of `out/json/` at generate time beside the threshold in the same record (`band`, or `snr_min` for the power guard) — so no threshold is retyped and nothing here is a `quote`. See §6.1 |
| `main.rs` | the case: both ICs, the BC set, the invariant reduction, the independent `Φ`, the band, the power guard, the verdict, the JSON writer, and `--case quick` |
| `sweep.py` | `--plan` / `--build` / `--run` / `--local` / `--plot` / `--xplat-*`; §3.2's stability table, §5's result tables, `plots/` and `reference/xplat_mac_vs_hpc.json` are all generated by it from constants and from result JSON alone |
| `reference/xplat_mac_vs_hpc.json` | the cross-platform comparison of §5.6: the same 15 cases on aarch64 and x86_64, per case, with the verdicts, the band ratios and the relative differences, both legs read from full-precision JSON. Regenerated by `sweep.py --xplat-mac/--xplat-hpc/--xplat-commit`. Reported, not gated |
| `out/json/*.json` | the committed evidence: one self-contained record per case, including the full per-sample series, `host`, `target`, `stop_reason` and `power_required` |
| `plots/drift_vs_steps.png` | drift of each invariant against step count, log–log, with the pre-registered band drawn as a line |
| `plots/discriminators.png` | the three discriminators: drift vs μ (with the predecessor's pre-fix line for contrast), drift vs resolution, and the power of every case against the guard |
