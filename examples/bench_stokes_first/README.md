# `bench_stokes_first` — Stokes' first problem against `U erfc(η)`

**Evidence tier: analytical.** An impulsively started no-slip wall beneath
initially quiescent gas, compared against the closed-form solution of the
unsteady one-dimensional momentum equation. Three gates, all momentum-only:
a wall-normal grid ladder, a time-step ladder, and momentum-thickness growth
over a decade in time.

**Status: PASS, 71 of 71 gated checks.** Spatial order 2.0026 / 2.0013 / 2.0004,
temporal order 3.0176 / 3.0099 / 3.0070, momentum-thickness exponent 0.499969
with worst ratio error 8.4e-5. This supersedes a **FAIL** in which gate 2 gave
2.4580 at the last sample time. **No band was moved** — the earlier gate declared
a `10⁻¹²` f64 noise floor but tested only the *largest* consecutive difference, so
a rung already saturated at round-off entered a five-point fit. That floor is now
tested per rung, the ladder was shifted upward in `dt` so its truncation error
stays clear of round-off, and both changes were committed before the re-run. §7.1
has the superseded record and the diagnosis, §7.2 the new result, §7.4 a
second-target cross-check — which found that every number here is bit-identical on
both Macs and on Linux/x86-64, and that the superseded records were not wrong but
**stale**, produced against a `cfd_solver` that `main` replaced before their branch
merged.

**Re-run and re-scored on 2026-12-05 after the repository-wide record audit
reported this benchmark STALE.** All 11 gated cases were re-run on **one** Mac
mini at `14d8927`, and **every one of 10 457 compared values is bit-identical** to
the committed set — same fitted orders, same verdict table, byte-identical plots,
`PASS 71 of 71` again. The audit's `685 of 2238` was measured on
`out/superseded_ny32/`, the §7.1 evidence directory that §7.4 already publishes as
not reproducing, and not on the gated `out/json/`. §7.5 has the old-against-new
census, the attribution, and why that distinction is the whole finding.

| | |
|---|---|
| binary | `cargo run --release --bin bench_stokes_first -- --mode {profile,thickness} ...` |
| driver | `python3 examples/bench_stokes_first/sweep.py [--run]` |
| evidence | `out/json/*.json` (11 committed records, one per gated ladder level), `out/recheck.txt` (the verbatim verdict table), `plots/*.png` (committed) |
| hosts | one Mac mini via `~/projects/fleet/bin/mac-run` (`--run --host <mini>`); host, arch **and target triple** recorded in every JSON row |
| second target | `out/x86/*.json` + `out/x86/compare.txt` — the same 17 levels re-run on `x86_64-unknown-linux-gnu` and compared digit for digit; `out/hostcmp/` — the superseded ladder re-run on each Mac and on a binary built at the predecessor's own commit (§7.4). Not gated |
| superseded | `out/superseded_ny32/` — the `ny = 32` temporal ladder and verdict table whose gate-2 FAIL this change diagnoses and fixes (§7.1). Kept as the record, not scored, and deliberately **never re-run** (§7.5) |
| old-against-new | `out/prev_824bd57/` — the gated record set exactly as it stood at `824bd57`, and `compare_rerun.py`, which censuses every numeric leaf of two record sets and scores both with today's `sweep.py` (§7.5). Not gated |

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
file with it. Nothing outside this directory has ever changed for it except one
`[[bin]]` stanza in `Cargo.toml`, one row in `examples/VALIDATION.md` and one
block in `validation/manifest.toml`.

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

A guard on the *record* rather than on a run, added here and **not** gated:
`sweep.py --run` / `--run-local` writes `out/json/provenance.json`, and every
re-check prints it. It holds the commit the records were produced at, whether the
tree was dirty, and — the part that is actually compared — a **fingerprint**: the
git object ids of `crates/`, `Cargo.lock`, `Cargo.toml`,
`bench_stokes_first/main.rs` and `common.rs`. Each record *also* carries its own
`host`, `arch`, **`target`** (the full target triple, e.g.
`aarch64-apple-darwin`) and `os`, written by the binary that produced it, because
an audit that wants to rebuild a record has to rebuild it on the target the
record declares — and `arch: "aarch64"` alone does not say which one that was. The comparison is deliberately *not*
on the commit id: merging a documentation change must not look like drift, and a
change to `crates/` must, even when nothing in this directory was touched. When a
fingerprinted path has moved the re-check names it and says to re-run.

This exists because §7.4 caught the predecessor's records having been produced at
one commit and merged at another, after `crates/cfd_solver` had been reworked
underneath them, with nothing noticing. A stamp cannot stop that; it makes it
visible. It is a note and not a gated check on purpose: re-checking an old record
from a newer tree is a normal thing to do and must not be a failure.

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

`ny = 16` fixed; six time steps spanning a factor of 32, `dt = T₁/k` for
`k ∈ {60, 120, 240, 480, 960, 1920}` (so the three sample times land on whole
steps at every level, and the coarsest level runs at an effective CFL of ≈ 0.62).

The closed form **cannot** measure this. At fixed grid the `O(Δy²)` spatial error
is independent of `dt` and dominates, so the error against `erfc` is flat down the
ladder. `sweep.py` prints that flat column for the record and measures the
temporal order by **self-convergence** instead: the norm of the difference between
consecutive ladder levels, `d_k = ‖u_k − u_{k+1}‖₂ / U`, fitted against `dt_k`,
with the levels ordered coarsest-`dt`-first so a converging ladder has `d_k`
falling by about `2^p` per rung.

* **band: fitted order in [2.70, 3.30] at each of the three sample times.**
  Expected value 3 (SSP-RK3).
* Richardson orders from consecutive retained triples, `log₂(d_k/d_{k+1})`, are
  printed alongside as a reference-free cross-check.

#### The per-rung noise-floor rule

A self-convergence ladder has a bottom. Once two consecutive levels agree to a
few ulp of the profile, `d_k` stops shrinking, and that rung measures f64
arithmetic rather than SSP-RK3. **The rule below replaced an earlier one that
tested only the largest `d_k`; it is declared here, and committed, before the
ladder it scores was run** (commit "declare the per-rung noise-floor rule, before
re-running"; §7.1 records what went wrong with the earlier rule and what the new
one does to the superseded data). The threshold `10⁻¹²` is unchanged — what
changed is that it is applied to every rung.

Walking the ladder from the coarsest `dt`:

1. **Round-off saturation → discard.** The first rung with `d_k < 10⁻¹²`
   truncates the ladder: it and every finer rung are dropped, with the number
   printed. Dropping the finer rungs too is not an extrapolation — the step count
   only grows as `dt` falls, so a ladder cannot climb back off the floor.
2. **A stall *above* the floor → FAIL, never a discard.** If `d_k ≥ 10⁻¹²` but
   the decay ratio `r_k = d_{k−1}/d_k` is below **4**, the scheme has stopped
   converging while still above the declared floor. That is a real defect,
   not arithmetic, and the gate **fails** with `r_k` and `log₂ r_k`. This is the
   clause that stops the rule from being a way to make a bad ladder pass.
3. **At least 3 rungs must survive**, otherwise the gate is **WITHHELD** at that
   sample time with the count — the signal that the ladder needs a wider `dt`
   span or a coarser grid, not a different band.

`r_min = 4` is a factor-2 refinement decaying at **local order 2**, which is
strictly *outside* the pass band, whose lower edge is 2.70. A rung can therefore
survive the screen and still fail the gate: the screen can only remove rungs that
have stopped converging, it cannot pull a surviving slope toward 3. The looser
"within a few percent of the next one" test is subsumed — two differences within
a few percent have `r_k ≈ 1`, far below 4. The rule is also deliberately
one-sided: a rung slightly below `10⁻¹²` that happens to still be converging
cleanly is thrown away anyway. That costs a point of the fit and can never hide a
failure.

#### Why `ny` moved from 32 to 16, in the same change

Correcting the rule alone is not enough. Applied to the already-committed
`ny = 32` ladder, it retains only **3 of 5** rungs at `t = 2 × 10⁻² s` — the bare
minimum the rule allows — because at that grid the truncation error at the latest
sample time is simply too close to round-off. A gate whose measurement sits one
rung away from being undecidable is not a gate. So the ladder was given headroom:

`dt_cfl` on this case is **acoustic-dominated**, not viscous-dominated —
`main.rs::dt_cfl` gives `λ = (U + a₀)/Δx + a₀/Δy + a₀/Δz + 2ν Σ 1/h_i²`, which at
`Δx = 1/3`, `Δz = 1`, `ν = 1` is `λ(ny) = 1406.4 + 347.1·ny + 2·ny²` s⁻¹. Halving
`ny` therefore nearly halves `λ` and nearly doubles the stable `dt`. Doubling
every `dt` multiplies a third-order truncation error by **8** at every rung, while
the finest rung now takes half as many steps to `T₃` (7 680 rather than 15 360)
and so accumulates less round-off. Both ends of the dynamic range move the right
way. The coarsest rung stays at effective CFL 0.62 — where the old coarsest rung
sat, 0.607 — and the span stays a factor of 32, so this is the *same ladder shifted
upward*, not a shorter one.

What `ny = 16` costs: the error of this ladder against `erfc` is four times the
`ny = 32` figure (reported, never gated here — gate 1 is what measures spatial
accuracy, on its own 64–512 ladder). The guards still apply at full strength, and
the one with the least margin is `u_top/U < 10⁻⁵`, since the top cell centre moves
from `y = 0.984` to `y = 0.969`; the measured value is in §7.2.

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
7. **Gate 2 has a bottom, and the rule that finds it is a judgement call.** The
   per-rung floor in §4.2 is a declared threshold, not a derivation: `10⁻¹²` of
   `U` and a decay ratio of 4 were chosen to be comfortably clear of the observed
   round-off level and comfortably outside the pass band respectively, and a
   different pair of numbers would retain a different number of rungs. What the
   rule *cannot* do is turn a non-converging ladder into a pass (§4.2, clause 2),
   and it is one-sided in the conservative direction. But a reader who wants the
   raw ladder should read the full `d_k` list in §7.2, which is printed whether a
   rung is retained or not.
8. **Committed evidence can go stale without anything looking wrong, and this
   benchmark cannot detect it** (§7.4). The predecessor's `out/json/` records were
   produced against a `cfd_solver` that `main` had already replaced by the time its
   branch merged — proved by rebuilding at its own commit and reproducing them
   bit-for-bit. Nothing in the benchmark noticed: the drift was in the last bits,
   `L2` against `erfc` agreed to 7 significant figures, and every fitted order was
   unchanged. It showed up only because a quantity on the round-off floor moved by
   53 %. All 11 cases are re-run against current `main` here and a provenance stamp
   now records and prints the commit they were made at (§4), but that is a visible
   warning, not a gate: nothing re-runs them or fails when the stamp and the tree
   disagree. Adding that is a FOLLOWUP. **This weakness was exercised on
   2026-12-05** (§7.5): the stamp said `crates/` had moved, the re-run it asked for
   was done, and every digit came back identical — so the warning's false-positive
   rate is not zero, and a *gate* built on it would have failed this benchmark red
   for a change that moved nothing. A gate has to re-run, not just compare.
9. **`ny = 16` for gate 2 only.** The temporal ladder runs on a grid whose error
   against `erfc` is `2.8 × 10⁻³`–`8.5 × 10⁻³` of `U`, four times the `ny = 32`
   figure. That is irrelevant to a self-convergence measurement (the spatial error
   is `dt`-independent and cancels in `u_k − u_{k+1}`) but it does mean gate 2's
   grid is *not* a grid anyone would use for accuracy, and the two gates are
   measured on different meshes.
10. **One Mac for the gated set.** Every committed record comes from a single
    Apple-silicon host — mini-2 as of §7.5, mini-1 before it. That is deliberate
    (§7.5: it is what makes the set rebuildable from its own `target` field) but it
    means the gated numbers have no concurrent second-machine witness. What covers
    it is a *separate*, ungated run: `out/x86/` on `x86_64-unknown-linux-gnu` and
    `out/hostcmp/` on the other Mac, compared digit for digit in §7.4 and found
    bit-identical. If those two ever disagree, the gate would not notice.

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

**RESULT: PASS — 71 of 71 gated checks pass.** Gate 1 (spatial order 2.0026 /
2.0013 / 2.0004), gate 2 (temporal order 3.0176 / 3.0099 / 3.0070) and gate 3
(momentum-thickness exponent 0.499969, worst ratio error 8.4e-5) all pass at
every sample time.

The previous record for this benchmark was **FAIL** — gate 2 gave `2.4580` at
`t = 2 × 10⁻² s` against `[2.70, 3.30]`. **No band moved.** What changed is the
measurement: the `10⁻¹²` f64 floor that gate 2 had always declared is now applied
to every rung of the self-convergence ladder instead of only to the largest one
(§4.2), and the ladder itself was shifted upward in `dt` so that its truncation
error stays clear of round-off at the latest sample time. Both changes were
committed *before* the ladder was re-run. §7.1 is the superseded record and the
diagnosis; §7.2 is the new result; §7.4 is a second-target cross-check.
`cfd_solver` is untouched, now as then — the defect was always in this
benchmark's own reduction.

All 11 runs completed (`stop_reason == "complete"`) on `Elizabeths-Mac-Mini-2`
(mini-2), `aarch64-apple-darwin`, release, via `mac-run`, on 2026-12-05, at commit
`14d8927` — recorded in `out/json/provenance.json` and re-checked on every run
(§4). Wall clock per case: 0.062 s (`ny = 16`) to 70.5 s (`ny = 512`), 156 s of
compute, 79 s of wall clock with the 11 cases running concurrently on the one Mac,
so the 900 s / 2400 s caps were never approached.

**One Mac for the whole ladder, on purpose this time.** The set these numbers
replace was also produced on a single Mac, but by accident: mini-2 was saturated
and `mac-run --host auto` put both buckets on mini-1. `sweep.py` now has
`--run --host <mini>`, so every row of a record set carries one host, one
toolchain and one target triple by construction rather than by luck — which is
what makes the set rebuildable by an auditor who reads the `target` field. The
previous records came off mini-1 and these off mini-2, and **they are identical to
the last bit** (§7.5), which is the same conclusion §7.4 reached by a different
route.

**All 11 cases were re-run, not only gate 2's six.** Gates 1 and 3 did not change
and did not need to, but their committed records had gone stale against `main`
(§7.4), so they were regenerated too. Their reported figures are unchanged to
every digit this README quotes — and they are unchanged again after the 2026-12-05
re-run of §7.5.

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

### 7.1 Gate 2 on the superseded `ny = 32` ladder — the FAIL this change fixes

Kept because it is the evidence, not because it is the result. The records are in
`out/superseded_ny32/` and the verbatim verdict table of the failing run is
`out/superseded_ny32/recheck_ny32.txt`.

`ny = 32`; `dt` from `4.1667e-5 s` (effective CFL 0.6070) down to `1.3021e-6 s`
(CFL 0.0190). The error against `erfc` was flat to 6–7 significant figures down
the whole ladder (`1.9479e-3`, `1.1444e-3`, `6.7651e-4` at the three times),
which is the predicted behaviour from §4.2. The self-convergence ladder, with the
verdict the **superseded** rule gave it:

| `t` [s] | `d_k = ‖u_k − u_{k+1}‖₂ / U` for the 5 consecutive pairs | 5-rung fit | Richardson per triple | old verdict |
|---|---|---|---|---|
| 5e-3 | 1.1016e-8, 1.3583e-9, 1.6863e-10, 2.1005e-11, 2.6053e-12 | 3.0107 | 3.020, 3.010, 3.005, 3.011 | PASS |
| 1e-2 | 1.5711e-9, 1.9506e-10, 2.4295e-11, 3.0051e-12, 3.3349e-13 | 3.0424 | 3.010, 3.005, 3.015, 3.172 | PASS |
| 2e-2 | 2.2908e-10, 2.8529e-11, 3.5236e-12, 4.0035e-13, **3.8619e-13** | **2.4580** | 3.005, 3.017, 3.138, **0.052** | **FAIL** |

**What went wrong.** At `T₃` the last two differences were `4.0035e-13` and
`3.8619e-13` — equal to within 3.5 %, a Richardson order of `0.052` for that
pair. `3.9e-13` of `U` is an absolute velocity difference of `3.9e-16 m/s`, a few
ulp of the `O(10⁻³)` profile accumulated over the 15 360 steps × 3 RK stages the
finest level takes to reach `T₃`. The three *resolved* triples at that same time
gave `3.005`, `3.017`, `3.138` — third order, as at the earlier times. What failed
was the five-point least-squares fit, which averaged one rung of f64 arithmetic in
with four rungs of SSP-RK3.

**And the declared floor test said nothing**, because it tested only the *largest*
difference — `2.2908e-10` at `T₃`, three decades above the `10⁻¹²` floor. A rule
that looks only at the top of a ladder cannot see the bottom of it. That is the
defect this change repairs, in the benchmark's own measurement; no crate was
touched then and none is touched now.

**Minimal reproducer of the floor itself** (three runs plus six lines of Python;
~3 s total; `ny = 32`, i.e. the superseded grid). On current `main` it prints
`3.85285e-13` and `5.90195e-13`, not the committed `4.0035e-13` and `3.8619e-13`
— those came from the binary at `8bce9f5` (§7.4). Different numbers, same floor;
and on current `main` the finer pair is the *larger* of the two, which is as
plainly non-convergent as a ladder gets:

```bash
cargo build --release --bin bench_stokes_first
for k in 960 1920 3840; do
  ./target/release/bench_stokes_first --mode profile --ny 32 --steps-t1 $k \
      --out "$TMPDIR/stokes_k$k.json"
done
python3 -c '
import json, math, os
T = os.environ["TMPDIR"]
def u(k): return json.load(open(f"{T}/stokes_k{k}.json"))["profiles"][2]["u"]  # [2] = T3
def d(a, b): return math.sqrt(sum((x-y)**2 for x, y in zip(u(a), u(b))))/len(u(a))**0.5/1e-3
print("d(960,1920) =", d(960, 1920))     # 3.85285e-13 on current main
print("d(1920,3840) =", d(1920, 3840))   # 5.90195e-13 on current main, i.e. LARGER
print("ratio =", d(960,1920)/d(1920,3840), "(third order would give 8)")'
```

**What the corrected rule of §4.2 does to this same data**, as a check that the
rule is a measurement fix and not a band move. Re-scoring the committed
`out/superseded_ny32/` records, unchanged, with the new per-rung screen:

| `t` [s] | rungs retained | discarded because | corrected fit | verdict |
|---|---|---|---|---|
| 5e-3 | 5 of 5 | — | **3.0107** | PASS |
| 1e-2 | 4 of 5 | rung 5 = 3.3349e-13 < 1e-12 | **3.0096** | PASS |
| 2e-2 | 3 of 5 | rung 4 = 4.0035e-13 < 1e-12 | **3.0113** | PASS |

Three third-order numbers inside `[2.70, 3.30]` with nothing else altered, which
is the point: the ladder was always third order, the reduction was reading its
floor. But note the last row — **3 of 5 rungs is the bare minimum §4.2 allows**,
and one more sample time or one more decade of `t` would have pushed it to
WITHHELD. That is why the ladder was also re-shaped (`ny = 32 → 16`, `k` shifted
down by a factor of 2), and the gated result below is from the re-shaped ladder,
not from this re-scoring.

### 7.2 Gate 2 on the re-shaped `ny = 16` ladder: **PASS at all three sample times**

`ny = 16`; `dt` from `8.3333e-5 s` (effective CFL 0.6230) down to `2.6042e-6 s`
(CFL 0.0195). The error against `erfc` is again flat to 5–6 significant figures
down the whole ladder (`8.5135e-3`, `4.7539e-3`, `2.7548e-3` at the three times),
confirming for this grid too that the closed form cannot measure this gate.

| `t` [s] | `d_k = ‖u_k − u_{k+1}‖₂ / U` for the 5 consecutive pairs | rungs kept | fitted order | Richardson, retained triples | verdict |
|---|---|---|---|---|---|
| 5e-3 | 1.1678e-7, 1.4206e-8, 1.7517e-9, 2.1749e-10, 2.7096e-11 | 5 of 5 | **3.0176** | 3.039, 3.020, 3.010, 3.005 | **PASS** |
| 1e-2 | 1.4116e-8, 1.7397e-9, 2.1593e-10, 2.6894e-11, 3.3474e-12 | 5 of 5 | **3.0099** | 3.020, 3.010, 3.005, 3.006 | **PASS** |
| 2e-2 | 1.9209e-9, 2.3848e-10, 2.9706e-11, 3.6962e-12, *4.2088e-13* | 4 of 5 | **3.0070** | 3.010, 3.005, 3.007 | **PASS** |

Band `[2.70, 3.30]`, expected 3 (SSP-RK3). The italicised rung at `T₃` is the one
the §4.2 screen discards: `4.2088e-13 < 10⁻¹²`. Every retained rung is above the
floor, and the shallowest retained margin is `3.6962e-12`, **3.7×** the floor, at
the finest retained rung of the worst sample time. Richardson orders on the
retained triples run from 3.005 to 3.039, so the fits are not averaging anything
ragged: the ladder is third order wherever it is above round-off.

**The headroom, not just the rule, is what fixed this.** At `T₃` the coarsest
`d_k` is `1.9209e-9` against the superseded ladder's `2.2908e-10` — a factor of
**8.4**, which is the predicted 8× from doubling `dt` at third order plus a little
from the coarser grid. The dynamic range between the coarsest rung and the floor
has gone from 229 to 1921, and 4 rungs survive at `T₃` rather than 3. Note that on
*this* ladder even the superseded 5-rung rule would have given `3.0324` at `T₃`
and passed — because a ladder with headroom does not need protecting from its own
bottom. That is the point of re-shaping it, and §7.1 is the demonstration that the
rule is still needed, since the moment a gate is run at a later time, a finer
grid or a wider span it will meet its floor again.

Plot: `plots/temporal_ladder.png`. The discarded rung is drawn as an open marker
on a dotted segment, below a dash-dotted line at `10⁻¹²`, so the figure shows what
was excluded and why rather than quietly omitting it.

Guards on the six `ny = 16` levels: `stop_reason == "complete"` everywhere, wall
clock 0.043 s to 0.460 s against a 900 s cap; worst `erfc` self-check residual
`1.780e-10` (band `1e-9`); `MovingNoSlipWall` vs the shipped
`cfd_boundary::NoSlipWall` exactly `0.0` on every conserved component;
`max u_top/U = 5.8822e-6` against the `10⁻⁵` band — the tightest guard in the
benchmark, at 1.7× margin, and the price of the coarser grid; `max Mach
2.5163e-6`.

### 7.3 Gate 3 — momentum-thickness growth: **PASS**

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

Across every run: `max Mach ≤ 2.8688e-6`, `max |ΔT| ≤ 4.775e-10 K`,
`max |Δρ|/ρ₀ ≤ 1.478e-12`. The far-field slip boundary is reached only in the
sense that `u_top/U` rises to `1.149e-6` (`ny = 512`) – `5.882e-6` (`ny = 16`) at
`T₃`, against the exact `erfc(L/(2√(νT₃))) = 5.6e-7` — same order, and three to
four decades below the errors being measured. The acoustic transient from the impulsive start is thus
measurable but immaterial here, which is the evidence behind §5 weakness 1 and
not a substitute for the Mach sweep that weakness asks for.

---

### 7.4 Second target — and the stale record it turned up

Every committed number of this benchmark's predecessor came from
`aarch64-apple-darwin`, and the number that made it FAIL (`3.8619e-13` of `U`) sat
on the f64 round-off floor — exactly the kind of value a target with different FMA
contraction or a different libm reproduces differently. So all 17 ladder levels
(gate 1, *both* temporal ladders, thickness) were re-run on elizabeth-hpc,
`x86_64-unknown-linux-gnu`, release, by `x86_crosscheck.sh`, and compared digit
for digit by `x86_compare.py`. Records in `out/x86/`, table in
`out/x86/compare.txt`. **None of it is gated** — `sweep.py` scores `out/json/`
only.

**The gated result is bit-identical across every machine tried.** All 11 gated
records from `Elizabeths-Mac-Mini` match their `x86_64-unknown-linux-gnu`
counterparts *exactly*: all 512 cells of the `ny = 512` profile, all 16 of every
`ny = 16` profile, every `θ` and `δ₁` sample to the last bit, hence identical
fitted orders 2.0026 / 2.0013 / 2.0004, 3.0176 / 3.0099 / 3.0070 and 0.499969,
and identical non-gated diagnostics down to `max |Δρ|/ρ₀ = 1.374e-12`. Running
the superseded `ny = 32` ladder on `Elizabeths-Mac-Mini-2` as well gives the same
bits again, and running the Linux ladder under `RAYON_NUM_THREADS = 2` rather
than the default changes nothing. So in this case `f64` is reproducible across
both Macs, Linux/x86-64 and thread count — which is what one should expect, since
`rustc` does not contract `f64` multiply-add by default.

**The predecessor's committed digits are the one thing that does not reproduce,
and the cause is not the machine.** On the superseded `ny = 32` ladder at `T₃`:

| rung | 1 | 2 | 3 | 4 | 5 | 5-rung fit | per-rung fit |
|---|---|---|---|---|---|---|---|
| committed (`out/superseded_ny32/`) | 2.290825e-10 | 2.852929e-11 | 3.523606e-12 | 4.003542e-13 | 3.861944e-13 | **2.4580** | 3.0113 |
| mini-1, mini-2 and `x86_64` today | 2.290839e-10 | 2.853785e-11 | 3.538008e-12 | 3.852851e-13 | 5.901954e-13 | **2.3412** | 3.0084 |
| relative difference | 6e-6 | 3e-4 | 4e-3 | 3.8 % | **53 %** | | |

The `examples/bench_stokes_first/` directory is byte-identical between the
predecessor's branch tip `8bce9f5` and the `main` commit `43b1469` that merged it,
so the example did not change. `crates/` did: `git diff 8bce9f5 43b1469 --
crates/` is **+1201 / −95 lines**, `crates/cfd_solver/src/lib.rs` alone +443/−95,
which is the rework that *"put the shear work and the Fourier flux in one
conservative viscous energy flux"* (`eabf27d`, merged as `f8f318e`). It landed on
`main` **after** the predecessor ran its sweep and **before** its branch was
merged, and the records were never regenerated.

That is a hypothesis until it is run, so it was run. A binary built from the
predecessor's own commit `8bce9f5` — on `x86_64-unknown-linux-gnu`, with
`rustc 1.96.1`, i.e. a different target *and* a different toolchain from the
`aarch64` / `rustc 1.100.1` that produced them — reproduces the committed records
**bit-for-bit: 0 of 192 profile cells differ, at every one of the three sample
times**, while differing from today's build in **192 of 192**. Records in
`out/hostcmp/x86_64-linux_at-8bce9f5/`.

**So the finding is not a portability problem, it is a staleness problem.**
`out/json/` had drifted out of date with the crate it measures, silently, because
a benchmark branch was merged after `main` moved underneath it. The drift is
confined to the last bits — the `L2` errors against `erfc` agree to 7 significant
figures, gate 1's fitted orders are unchanged to four decimals and gate 3's
exponent is unchanged to six, which is what one wants from a change to the *energy*
flux in a momentum-only gate — but it is exactly large enough to move a quantity
sitting on the round-off floor by 53 %, and with it a five-point fit from 2.4580 to
2.3412. Both are outside `[2.70, 3.30]`; neither was ever a number worth quoting.

This PR re-ran **all 11** gated cases against current `main`, so `out/json/` is now
current, and added the provenance stamp of §4: a fingerprint of the source that can
change these digits is written next to the records and compared on every re-check. That makes the next drift visible rather than silent. It does not
*prevent* it — a proper fix would re-run or fail CI when the stamp and the tree
disagree, which is a FOLLOWUP — and §5 weakness 8 says so.

Which also leaves the rule of §4.2 standing on a better argument than the one it
was written with: a quantity below `10⁻¹²` of `U` in this benchmark can move by
half its own size under a change that moves every gated number by less than one
part in `10⁶`. It must not be allowed into a fit.

---

### 7.5 The record audit called this STALE. On the gated records, it is not.

On 2026-12-05 a repository-wide record-provenance audit
(`docs/RECORD-PROVENANCE-AUDIT-2026-12-05.md`, branch
`auto/cfd-efvm-record-provenance-gate-and-stale-audit`) measured ten
record-bearing benchmarks by rebuilding and re-running them, and reported exactly
one as non-reproducing:

> `bench_stokes_first` — leg B differs in **685 of 2238** values, worst relative
> difference **9.998e-01** … **STALE, O(1)**

That number is real, it is reproduced below, and **it is not about the gated
record set.** Both claims matter, so they are kept apart.

#### What the audit actually compared

Its own method section says so: for this benchmark it did not run anything. It
re-derived the verdict from three directories this benchmark had already
committed for §7.4 — `out/superseded_ny32/` as the committed side,
`out/hostcmp/x86_64-linux_at-8bce9f5/` as leg A, `out/x86/` as leg B. Those are
the **superseded `ny = 32` ladder** of §7.1 and its second-target witness. They
are kept precisely *because* they do not reproduce: they are the evidence of the
staleness defect §7.4 diagnosed, produced by the predecessor's binary at
`8bce9f5`. `out/json/`, the set that carries all three gates, was not in the
comparison.

Reproduced here independently, with this benchmark's own comparator rather than
the audit's:

```bash
python3 examples/bench_stokes_first/compare_rerun.py \
    --old examples/bench_stokes_first/out/superseded_ny32 \
    --new examples/bench_stokes_first/out/x86
```

| | audit | `compare_rerun.py` |
|---|---|---|
| values differing | 685 | **685** |
| worst relative difference | `9.998e-01` | **`9.998e-01`** |
| at | `time_ny32_k01920.json / samples[0] / drho_rel_max` | **the same path** |
| values compared | 2238 | 2208 numeric + 30 non-physics reported separately |

Two independent tools, two independent implementations of the `1e-12` round-off
split, the same count and the same worst offender. The audit's measurement of
those directories is correct.

#### Which digits moved there, and what they are

`compare_rerun.py` groups the 685 by leaf path. This is the "which is the viscous
rework and which is round-off" question, answered per quantity rather than in
aggregate:

| leaf path | values differing | above `1e-12` relative | worst relative | worst **absolute** move |
|---|---:|---:|---:|---|
| `samples[*].drho_rel_max` | 18 | 18 | **`9.998e-01`** | `2.22e-16 → 1.38e-12` of `ρ₀` |
| `samples[*].dT_max_K` | 18 | 18 | `9.982e-01` | `7.96e-13 → 4.49e-10` K |
| `samples[*].l2_rel` | 18 | 18 | `1.656e-10` | 7 significant figures agree |
| `samples[*].max_rel` | 18 | 18 | `1.467e-10` | — |
| `profiles[*].u[*]` | 576 of 576 | 362 | `6.197e-12` | 12th significant figure of `u` |
| `samples[*].theta_m` | 18 | **0** | `5.776e-13` | below the round-off threshold |
| `samples[*].delta1_m` | 18 | **0** | `4.330e-13` | below the round-off threshold |
| `profiles[*].u_exact[*]` | 1 | **0** | `2.821e-16` | one ulp of `erfc` |

**None of it is round-off between machines.** The audit's leg A, built from
`8bce9f5` on a *different architecture* than the records came from, reproduces
them to `2.82e-16`; §7.4 found all three machines tried agree bit-for-bit. So the
whole of this move is attributable to `crates/` between `8bce9f5` and the `main`
the `out/x86/` witness was built from — `+1201 / −95` lines, of which
`crates/cfd_solver/src/lib.rs` is `+443 / −95`: the `eabf27d` / `f8f318e` rework
that put the shear work and the Fourier flux into one conservative viscous energy
flux. That span contains more than one commit and **was not bisected**, so the
honest attribution is *to the span, dominated by the viscous-energy rework*, not
to that commit alone.

**And `O(1)` is true of the ratio and misleading about the size.** The two
quantities carrying it, `drho_rel_max` and `dT_max_K`, are the compressibility
diagnostics — explicitly reported-not-gated here and in
`validation/manifest.toml`, and the subject of §5 weakness 1. `drho_rel_max` went
from `2.2e-16` (one ulp: the old operator gave the gas essentially no
thermodynamic response at all) to `1.4e-12` of `ρ₀`. A relative difference of
0.9998 between `2e-16` and `1e-12` is arithmetically correct and physically says
"both are zero to twelve decimal places". The largest **absolute** change anywhere
in that record set is `4.5e-10` K of temperature and `6.2e-12` of relative
velocity — which is exactly §7.4's published conclusion, that the drift is
confined to the last bits and matters only because gate 2's failing rung sat on
the round-off floor.

**`out/superseded_ny32/` is not re-run and must not be.** It is an archival record
of what the predecessor's binary produced, and §7.1's diagnosis and §7.4's
bit-for-bit rebuild both rest on it staying exactly as committed. Re-running it
would destroy the evidence and leave the staleness finding unsupported. Its
`out/x86/` counterpart is also left alone for the same reason.

#### The gated set, re-run on one Mac: every digit identical

The ladder the three gates are scored on — gate 1's `ny = 64…512` wall-normal
ladder, gate 2's six `ny = 16` `dt` rungs, gate 3's thickness case, **all 11
cases, every rung** — was re-run on **one** Mac mini at `14d8927`, through
`mac-run`:

```bash
python3 examples/bench_stokes_first/sweep.py --run --host auto   # one bucket, one Mac
python3 examples/bench_stokes_first/compare_rerun.py             # old against new
```

Result, from `out/compare_rerun.txt`:

| | old record set | new record set |
|---|---|---|
| produced at | `824bd57` | `14d8927` |
| `crates/` git object id | `88a29c8238…` | `8d5a8e13eb…` (**moved**) |
| host | `Elizabeths-Mac-Mini` (mini-1) | `Elizabeths-Mac-Mini-2` (mini-2) |
| target | not recorded by that binary | `aarch64-apple-darwin` |
| numeric values compared | 10 457 | 10 457 |
| **differing** | | **0** |
| differing above `1e-12` | | **0** |
| worst relative difference | | **`0.0`** |

Every digit of every one of the 11 records is identical, across a changed
`crates/` fingerprint *and* a changed Mac. **And then again after the rebase.**
`origin/main` moved under this branch while it was being written — the
verification-sink harvest changed `crates/`, `Cargo.toml` and `Cargo.lock`, which
is the §7.4 failure mode exactly — so the whole ladder was re-run a *second* time,
on one Mac again (mini-2, 86 s), at the rebased tip `14d8927` whose `crates/`
object id is `origin/main`'s own `4a05c60de6`. Same answer: **0 of 10 457**. The
committed stamp is the rebased one, so the records and the tree they will merge
into agree, rather than the records being stamped at a revision the merge then
replaces. The only fields that moved are `host`,
`wall_seconds` and the newly added `target`, which `compare_rerun.py` reports
separately and never counts as a moved digit.

Three further checks of the same thing, so the claim does not rest on one
comparator:

* `out/recheck.txt`, regenerated from the new records, differs from the committed
  one in exactly **two** lines — the host/target header and the provenance stamp.
  **Every `[PASS]` line is byte-identical.**
* All three committed plots regenerate **byte-identical** (`md5sum` unchanged on
  `spatial_ladder.png`, `temporal_ladder.png`, `thickness.png`), which is a
  property of the figures' input, not of matplotlib.
* `compare_rerun.py` run against two copies of the *same* directory returns
  `0 of 10 457` — the self-comparison control that says the tool can find nothing
  when there is nothing, before it is believed about finding nothing here.

And one on a second architecture, which separates "this Mac reproduces itself"
from "today's `crates/` produces the old numbers". `x86_crosscheck.sh` was re-run
at this branch's tip on `x86_64-unknown-linux-gnu` (elizabeth-hpc, through the
build queue, `OUT=out/x86_rerun`) over **all 17 levels** — the gate-1 ladder, both
temporal ladders including the superseded `ny = 32` one, and the thickness case:

| | `out/x86/` (committed witness) | `out/x86_rerun/` (this tip) |
|---|---|---|
| target | `x86_64-unknown-linux-gnu` | same |
| levels | 17 | 17 |
| numeric values compared | 12 665 | 12 665 |
| **differing** | | **0** |

Committed as `out/x86_rerun_compare.txt`; the records themselves are not
committed, since the script regenerates them from one command. Two consequences.
First, `crates/` between `824bd57` and this tip is numerically inert for this case
on **both** targets, not just on a Mac. Second — and this is what pins the
audit's finding to the right object — the directory the audit used as its leg B,
`out/x86/`, *still reproduces exactly today*. Its leg B was never a measurement of
today's build against the gated records; it was a comparison of two committed
directories, one made at `8bce9f5` and one after the viscous-energy rework, which
is §7.4's own experiment. The disagreement it found is real and was already
published. The word "stale" attached to the wrong noun.

#### Gate 2 re-scored by the rule as §4.2 states it

The per-rung noise-floor rule was **not touched** — `screen_rungs` in `sweep.py`
is unchanged in this work, and the bands are the same `BAND_*` constants. Scoring
the new numbers with it:

| `t` [s] | `d_k` old | `d_k` new | rungs kept old → new | fitted order old → new | verdict |
|---|---|---|---|---|---|
| 5e-3 | 1.1678e-7 … 2.7096e-11 | *identical* | 5 of 5 → **5 of 5** | 3.0176 → **3.0176** | PASS |
| 1e-2 | 1.4116e-8 … 3.3474e-12 | *identical* | 5 of 5 → **5 of 5** | 3.0099 → **3.0099** | PASS |
| 2e-2 | 1.9209e-9 … 4.2088e-13 | *identical* | 4 of 5 → **4 of 5** | 3.0070 → **3.0070** | PASS |

The discarded rung at `T₃` is still `4.2088e-13 < 10⁻¹²`, the shallowest retained
rung is still `3.6962e-12` (3.7× the floor), and clause 2 — the stall-above-the-
floor FAIL that stops the rule being a way to pass a bad ladder — is still not
triggered at any sample time. Gate 1 gives `2.0026 / 2.0013 / 2.0004` and gate 3
`0.499969` with worst ratio error `8.4325e-05`, all unchanged.

**No band was widened, nothing was re-derived to fit the outcome, and there is no
new FAIL to record.** The full old-against-new table for every gated quantity,
and the new set's own verdict table, are committed verbatim as
`out/compare_rerun.txt`.

#### What this leaves standing, and what it does not

* The audit's **method** is vindicated here, not undermined: it is the only thing
  in the repository that measures rather than assumes, and its own report says
  eight of nine benchmarks reproduce and that the source fingerprint over-reports.
* The audit's **verdict line for this benchmark is wrong as it reads**, because it
  names the benchmark and not the directory. `bench_stokes_first` is not stale;
  `out/superseded_ny32/` is, by construction and on the record since §7.4. A
  record set a benchmark commits as evidence-of-a-defect needs to be distinguished
  from a record set it commits as a result, and nothing in the audit's input
  declares which is which. That is a tooling gap, and it is a FOLLOWUP.
* `crates/` moved between `824bd57` and `14d8927` (`+9315 / −304` across 41 files)
  and **no digit here moved**. In `crates/cfd_solver/src/lib.rs` the only change
  touching arithmetic is a clippy index-to-iterator rewrite of two `3×3` gradient
  loops in `viscous_face_flux` and `viscous_cell_states`, which evaluates the same
  operands in the same order; everything else in the span is additive (`cfd_steady`,
  `time_target`, AUSM⁺-up, the movie recorder) and unreachable from this binary's
  configuration. That is the argument one would make in advance. The bit-identity
  is the evidence, and §5 weakness 8 is why the argument alone is not enough.
* §5 weakness 8 still stands in full. The stamp is still a printed note, not a
  gate, and this re-run is still a thing a person had to decide to do.

---

## 8. Reproducing

```bash
# On elizabeth-hpc. ONE mac-run job, every case in it, running concurrently on a
# single Mac, then pulls out/json/ back and re-checks every gate. This produced
# the committed numbers (mini-2, aarch64-apple-darwin, 79 s wall, at 14d8927).
# `--host auto` lets mac-run choose WHICH Mac and still uses only one; name a
# Mac (`--host mini-1`) to pin it. One host for the whole ladder is the point:
# every row then declares one host, one toolchain and one target triple.
python3 examples/bench_stokes_first/sweep.py --run --host auto

# Without --host, --run splits the 11 cases across both Macs. Faster, and §7.4
# and §7.5 both show the host makes no difference to the bits — but it costs the
# record set the single-target property an auditor needs to rebuild it.
python3 examples/bench_stokes_first/sweep.py --run

# Old against new: a census of every numeric leaf of two record sets, split at
# the 1e-12 round-off threshold, plus BOTH sets scored by today's sweep.py gate
# functions so a change of verdict can only come from the numbers. Committed
# output: out/compare_rerun.txt. Defaults to out/prev_824bd57 against out/json.
python3 examples/bench_stokes_first/compare_rerun.py
python3 examples/bench_stokes_first/compare_rerun.py \
    --old examples/bench_stokes_first/out/superseded_ny32 \
    --new examples/bench_stokes_first/out/x86      # reproduces the audit's 685

# The second-target cross-check of §7.4: re-runs the gate-1 ladder, BOTH
# temporal ladders (the gated ny = 16 one and the superseded ny = 32 one) and
# the thickness case on this host, into out/x86/, then prints the comparison.
# `OUT=<dir>` sends the records elsewhere, which is how the same 17 levels are
# re-run at a later revision without overwriting the committed witness — which
# out/x86/ is, and which §7.5 is the reason not to overwrite.
# Nothing it writes is gated. On elizabeth-hpc put the first line on the queue
# (`qsub -N stokes-x86 -q build -- ...`) rather than in the foreground.
./examples/bench_stokes_first/x86_crosscheck.sh
python3 examples/bench_stokes_first/x86_compare.py

# The host/commit comparison of §7.4, for reference. `out/hostcmp/<host>/` is the
# superseded ny = 32 ladder re-run on that machine; `x86_64-linux_at-8bce9f5` is
# the same ladder from a binary built out of a plain `git archive 8bce9f5` export
# with its own CARGO_TARGET_DIR, which is what reproduces the committed records
# bit-for-bit. x86_compare.py picks up any subdirectory holding a full ladder.

# Anywhere that can build the workspace: run all 11 cases here, sequentially,
# with plain cargo. No Mac, no mac-run. This is the form validation/manifest.toml
# quotes. About two minutes of compute.
python3 examples/bench_stokes_first/sweep.py --run-local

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

`--steps-t1` lets you pick `dt` directly, including values the scheme is not
stable at. That is deliberate and it fails loudly: a smoke run at `--ny 16
--steps-t1 20` (`dt = 2.5e-4 s`, effective CFL ≈ 1.9, i.e. past the
`ω₁ + ω₂ + ω₃ ≤ 1` bound `cfd_solver::inviscid_lambda` is documented against)
panics at `main.rs` with `state went non-physical` on
`x86_64-unknown-linux-gnu` rather than returning a plausible-looking profile.
The six levels of the committed temporal ladder run at effective CFL 0.6070 down
to 0.0190 and all complete. Checked 2026-12-05 on elizabeth-hpc.
