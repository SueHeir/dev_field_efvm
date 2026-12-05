# bench_riemann_suite — the standard 1-D Riemann battery, gated against exact solutions

**Evidence tier: Analytical.** Every reference value in this benchmark is a closed-form
solution of the 1-D ideal-gas Euler equations, computed by an exact Riemann solver that
shares no flux, EOS-evaluation or time-integration code with the solver under test.

**Overall result: FAIL — 52 PASS / 8 FAIL over 60 (case × scheme × resolution) rows.**
The 8 FAILs are all the same finding: **MUSCL with the monotonized-central limiter goes
non-physical within 2–3 steps on Toro tests 2 and 3**, at every resolution, at every
timestep tried, with either flux. First-order HLLC and MUSCL+minmod pass everything.
See [The finding](#the-finding-muscl--monotonized-central-is-not-positivity-safe).

![verdict](plots/validation.png)

---

## Why this benchmark exists

`crates/cfd_solver/tests/sod_exact_convergence.rs` already gates **Sod** against an exact
Riemann solution, and it is a good gate — it even carries a wrong-γ negative control. But
Sod is the easy member of the family: a pressure ratio of 10, no strong shock, no
near-vacuum state, both data states at rest. A solver can pass Sod and still be wrong in
the regimes this codebase is actually aimed at — a plume expanding toward vacuum, a
re-entry bow shock, two shocks interacting in a shock layer.

This benchmark extends that one gate to the standard battery (Toro, *Riemann Solvers and
Numerical Methods for Fluid Dynamics*, 3rd ed., Springer 2009, Table 4.1), keeping Sod as
an anchor:

| case | left (ρ, u, p) | right (ρ, u, p) | t | what it asks of the solver |
|---|---|---|---|---|
| `sod` | (1, 0, 1) | (0.125, 0, 0.1) | 0.20 | anchor — already gated elsewhere |
| `lax` | (0.445, 0.698, 3.528) | (0.5, 0, 0.571) | 0.14 | upstream state in motion, strong contact |
| `toro2_123` | (1, −2, 0.4) | (1, 2, 0.4) | 0.15 | **positivity** — double rarefaction to ρ\* = 2.19e−2 |
| `toro3` | (1, 0, 1000) | (1, 0, 0.01) | 0.012 | **strong shock** — pressure ratio 10⁵ |
| `toro4` | (5.99924, 19.5975, 460.894) | (5.99242, −6.19633, 46.0950) | 0.035 | **two shocks colliding** |

All cases: γ = 1.4, domain `x ∈ [0, 1]`, diaphragm at `x₀ = 0.5`, transmissive ends.

The 123 problem is the one that is really a *positivity* question rather than an accuracy
question. Its exact star density is 2.19 % of the data density, and the exact solver
proves analytically — before any simulation runs — that this datum does **not** generate
vacuum (Toro eq. 4.40: `2(a_L + a_R)/(γ−1) = 7.483 > u_R − u_L = 4`). So there is no
excuse for a negative density there, and this benchmark treats one as a FAIL with the
offending state printed, never as a reason to widen a band.

## References

| ref | used for |
|---|---|
| Toro, E. F. (2009), *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed., Springer. [doi:10.1007/b79761](https://doi.org/10.1007/b79761) | Ch. 4: the exact solver (eqs. 4.6–4.7, §4.3, §4.5), the vacuum condition (eq. 4.40), Table 4.1 data, Table 4.3 star states |
| Sod, G. A. (1978), *J. Comput. Phys.* **27**:1–31. [doi:10.1016/0021-9991(78)90023-2](https://doi.org/10.1016/0021-9991(78)90023-2) | the Sod anchor datum |
| Lax, P. D. (1954), *Comm. Pure Appl. Math.* **7**:159–193. [doi:10.1002/cpa.3160070112](https://doi.org/10.1002/cpa.3160070112) | the Lax datum |
| Liska, R. & Wendroff, B. (2003), *SIAM J. Sci. Comput.* **25**(3):995–1017. [doi:10.1137/S1064827502402120](https://doi.org/10.1137/S1064827502402120) | the comparison-suite literature in which the (ρ, u, p) restatement of the Lax datum is standard |
| Einfeldt, B., Munz, C.-D., Roe, P. L. & Sjögreen, B. (1991), *J. Comput. Phys.* **92**:273–295. [doi:10.1016/0021-9991(91)90211-3](https://doi.org/10.1016/0021-9991(91)90211-3) | why positivity near low density is the question the 123 problem asks |
| Woodward, P. & Colella, P. (1984), *J. Comput. Phys.* **54**(1):115–173. [doi:10.1016/0021-9991(84)90142-6](https://doi.org/10.1016/0021-9991(84)90142-6) | Toro test 3 is the left half of their interacting-blast-wave problem |

**On the Lax datum.** Lax (1954) poses the problem in conserved variables,
`(ρ, m, E) = (0.445, 0.311, 8.928) | (0.5, 0, 1.4275)`. The `(ρ, u, p)` form used here is
the standard restatement of exactly those numbers: `u = m/ρ` gives 0.69888 and 0.0, and
`p = (γ−1)(E − m²/2ρ)` gives 3.52773 and 0.5710 — the conventional 0.698 / 3.528 / 0.571,
rounded. The final time 0.14 is **this benchmark's choice**, taken from the fleet's
benchmark ledger entry for Lax1954/Liska2003; it is not read off a primary source and
nothing rests on it, because the exact solution is evaluated at each run's *achieved* time
and wave containment is verified there (see Weaknesses).

## The exact solver — copied, not re-derived

`exact_riemann.rs` is a **copy** of the already-reviewed exact solver in
`crates/cfd_solver/tests/sod_exact_convergence.rs` — the same `f_K(p)`/`f_K'(p)` pressure
functions, the same Newton iteration on `f_L + f_R + Δu = 0`, the same self-similar
density sampling, with the provenance written at the top of the file. Three things are
added, each needed to get past Sod:

1. **Parameterisation.** The original hard-codes Sod's data as module constants; here the
   data are a `State` pair.
2. **Toro's adaptive initial guess** (§4.3.2 `guessp`: PVRS → two-rarefaction →
   two-shock). The original's arithmetic-mean guess converges for Sod's pressure ratio of
   10; it is not a safe start for Toro test 3's ratio of 10⁵, nor for the 123 problem,
   whose star pressure is 1.9e−3 from data at 0.4 (a Newton step from there can overshoot
   through zero, which the original handles only by clamping to a hard-coded `1e-9`).
3. **The analytic vacuum check and sampling of `u` and `p`**, not just `ρ`.

### How the copy is verified

Three independent layers, printed at the start of every run; the suite refuses to report
a gate at all if any of them fails.

**(A) Exact jump-relation residuals, needing no table.** For every case, the computed star
state is checked against the relations that *define* it: Rankine–Hugoniot continuity of
mass flux, momentum flux and total enthalpy in each shock's frame; constancy of `p/ρ^γ`
and of the matching Riemann invariant `u ± 2a/(γ−1)` across each rarefaction; and, inside
each rarefaction fan, that the sampled state satisfies `u ∓ a = s` as well as those two
relations. Measured: **max residual 3.0e−16** over all six problems. An algebra or
branch-selection error would show up here as `O(1)`.

**(B) Symmetries.** Galilean invariance and mirror symmetry of the star state, measured
max relative deviation **3.6e−16**.

**(C) Published star states, Toro Table 4.3**, each with an absolute tolerance of half a
unit in its last printed decimal place:

| problem | p\* | u\* | ρ\*L | ρ\*R |
|---|---|---|---|---|
| Sod / Table 4.3 test 1 | 0.30313018 (book 0.30313) | 0.92745262 (0.92745) | 0.42631943 (0.42632) | 0.26557371 (0.26557) |
| Table 4.3 test 2 (123) | 0.00189387 (0.00189) | 0.00000000 (0) | 0.02185212 (0.02185) | 0.02185212 (0.02185) |
| Table 4.3 test 3 | 460.89378749 (460.894) | 19.59745139 (19.5975) | 0.57506230 (0.57506) | 5.99924070 (5.99924) |
| Table 4.3 test 4 | 1691.64695540 (not asserted) | 8.68977441 (not asserted) | 14.28234995 (14.2823) | 31.04260164 (31.0426) |

Test 4's `p*` and `u*` are **not** asserted against the book: the digits available to this
benchmark are uncertain in the last printed place, and asserting a number this benchmark
cannot pin would be worse than not asserting it. They are covered by layer (A) and by two
*structural* properties of Toro's table that are asserted:

- Toro's **test 4 data are test 3's star state** rounded to six significant figures, so
  `(ρ*R, u*, p*)` of test 3 must equal test 4's left data: measured
  5.99924070 / 19.59745139 / 460.89378749 versus 5.99924 / 19.5975 / 460.894. ✓
- Toro's **test 5 data are test 3's data boosted by −19.59745** in velocity, so `p*` must
  be identical and `u*₅ = u*₃ − 19.59745`: measured `Δp*/p* = 0`, `Δu* = 0`. ✓

## What is gated

Gated quantity: the volume-weighted **L1 density error against the exact solution** at the
achieved final time, on `N = 100, 200, 400, 800`, for three shipped spatial paths:

| key | path |
|---|---|
| `hllc1` | 1st-order piecewise-constant Godunov, HLLC flux (`FluxPlugin::hllc`) |
| `muscl_minmod` | MUSCL + HLLC, minmod limiter (`MusclPlugin::hllc`, the default limiter) |
| `muscl_mc` | MUSCL + HLLC, monotonized-central limiter (`.with_limiter(MonotonizedCentral)`) |

Time integration is TVD-RK3 throughout; requested CFL 0.5.

Six checks run on every (case, scheme):

1. **Positivity / NaN screen** on every interior cell after every completed RK3 step. Any
   non-finite value, `ρ ≤ 0` or `p ≤ 0` is a FAIL, recorded with the offending state, the
   cell, the time and the same cell's state at the previous screening.
2. **L1 band**: `L1_ρ(N) ≤ C / √N` (see below).
3. **Rate floor**: the finest-pair L1 convergence rate must be ≥ 0.50, and the four-point
   error sequence must decrease strictly.
4. **MUSCL-vs-first-order separation**: the measured *first-order* L1 must exceed the
   *MUSCL* band at every resolution, so a regression that silently dropped the
   reconstruction back to piecewise-constant breaks the MUSCL bands.
5. **Wrong-γ negative control**: the same solver run with γ = 1.67 (monatomic) must fail
   the band at the finest grid.
6. **Wave containment**: both outermost waves must sit strictly inside `(0.02, 0.98)` at
   the comparison time, so the transmissive ends never influence the scored interior and
   the infinite-domain exact solution is the right reference.

### Where the pass band comes from

`L1_ρ(N) ≤ C / N^0.5`, with the exponent fixed by theory and `C` measured.

**The exponent is not fitted.** For a monotone scheme applied to data containing a
discontinuity the sharp L1 rate is `h^{1/2}` — the error is dominated by the
linearly-degenerate contact, which a monotone scheme smears over `O(√N)` cells
(Kuznetsov's `O(√h)` bound for monotone difference schemes on BV data). This is the same
justification already written into the in-repo Sod gate, and the exponent 0.5 is used for
all three paths. The measured rates come out **0.53–0.99**, above the bound everywhere, as
they must be.

**The constant is measured**, exactly as the Sod gate documents: the suite was run once
with `--calibrate`, which prints `C_obs = L1·√N` on every grid; the band constant is
`1.3 × max(C_obs)` rounded up to two significant figures — **at least 30 % headroom on
every grid**. Calibrated 2026-12-05 on `mini-1` (Apple M6, 12 cores, macOS, Rust stable,
release profile), via `mac-run`. The bands are not re-tuned when a run fails.

| case | scheme | max C_obs | band C | headroom | finest-pair rate |
|---|---|---|---|---|---|
| `sod` | `hllc1` | 0.1751 | 0.23 | 1.31× | 0.667 |
| `sod` | `muscl_minmod` | 0.0734 | 0.096 | 1.31× | 0.791 |
| `sod` | `muscl_mc` | 0.0537 | 0.070 | 1.30× | 0.819 |
| `lax` | `hllc1` | 0.5212 | 0.68 | 1.30× | 0.589 |
| `lax` | `muscl_minmod` | 0.2572 | 0.34 | 1.32× | 0.712 |
| `lax` | `muscl_mc` | 0.1828 | 0.24 | 1.31× | 0.733 |
| `toro2_123` | `hllc1` | 0.4118 | 0.54 | 1.31× | 0.562 |
| `toro2_123` | `muscl_minmod` | 0.2539 | 0.34 | 1.34× | 0.987 |
| `toro2_123` | `muscl_mc` | — (NaN) | 0.34 (inherited) | — | — |
| `toro3` | `hllc1` | 2.8697 | 3.8 | 1.32× | 0.583 |
| `toro3` | `muscl_minmod` | 1.7068 | 2.3 | 1.35× | 0.760 |
| `toro3` | `muscl_mc` | — (NaN) | 2.3 (inherited) | — | — |
| `toro4` | `hllc1` | 10.694 | 14.0 | 1.31× | 0.527 |
| `toro4` | `muscl_minmod` | 5.7694 | 7.6 | 1.32× | 0.612 |
| `toro4` | `muscl_mc` | 4.4680 | 5.9 | 1.32× | 0.555 |

The two *inherited* constants could not be measured — those runs go NaN before reaching
the comparison time — so they carry the minmod constant, on the ground that a
second-order reconstruction must not be *worse* in L1 than the strictly more diffusive
minmod limiter on the same data. Those rows FAIL on positivity before any L1 is computed;
the band is there so they become real L1 gates the day the positivity defect is fixed.

The rate floor is **0.50 for all paths**, not something higher for MUSCL. The heuristic
`p/(p+1) = 2/3` rate for a 2nd-order TVD scheme at a contact is reached on Sod, Lax and
the 123 problem but **not** on the two-shock collision (`toro4`: 0.612 for minmod, 0.555
for MC at the finest pair), so a 2/3 floor would assert something that is not true at
these resolutions.

![convergence](plots/convergence.png)

![profiles](plots/profiles.png)

---

## The finding: MUSCL + monotonized-central is not positivity-safe

On **Toro test 2 (123)** and **Toro test 3 (strong shock)**, `muscl_mc` produces a
non-physical state within 2–3 completed RK3 steps and never reaches the comparison time.
That is 8 of the 60 rows, and it is the whole of this suite's FAIL.

```
toro2_123 muscl_mc N=100..800: NaN/Inf at step 3, x ≈ 0.475…0.497
    the same cell one screening earlier: (ρ=1.006582, u=-2.008100, p=3.927641e-1)
toro3     muscl_mc N=100..800: NaN/Inf at step 2, x ≈ 0.5006…0.505
    the same cell one screening earlier: (ρ=1.037917, u=+2.748252, p=5.068861e+1)
```

Full records, including the previous state at the offending cell, are in
`data/positivity_findings.csv`.

### What it is not

The suite re-runs each failing combination with the timestep cut and with a different flux
function. The failure survives all of it:

| probe (N = 200) | `toro2_123` | `toro3` |
|---|---|---|
| CFL 0.5, HLLC, screened per step | NaN, step 3 | NaN, step 2 |
| CFL 0.5, HLLC, screened per substep | NaN, step 2 substep 1 | **p ≤ 0**, step 1 substep 1 |
| CFL 0.125 (¼), HLLC | NaN, step 8 (t = 1.14e−3) | **p ≤ 0**, step 6 (t = 3.32e−5) |
| CFL 0.03125 (1/16), HLLC | NaN, step 34 (t = 1.20e−3) | **p ≤ 0**, step 24 (t = 3.32e−5) |
| CFL 0.0078 (1/64), HLLC | NaN, step 137 (t = 1.21e−3) | NaN, step 96 (t = 3.32e−5) |
| CFL 0.5, **Rusanov** | NaN, step 2 substep 1 | **p ≤ 0**, step 2 substep 0 |

So it is **not a timestep problem** — the failure *time* converges to a fixed value
(≈1.21e−3 for the 123 problem, ≈3.32e−5 for test 3) as the timestep is cut by 64×, rather
than being pushed out — and it is **not a property of the HLLC flux**, since Rusanov fails
at the same place. It is also not resolution-dependent: the same failure occurs at
N = 100, 200, 400 and 800. Minmod, on identical data and identical timesteps, survives
every case.

### What it most likely is (stated as an inference, not a measurement)

With per-substep screening the `toro3` failure is recorded as a **non-positive pressure**,
in a cell whose previous state was `(ρ = 1.0187, u = 0.0362, p = 9.59e−4)` — already deep
in the low-pressure region (the right data pressure is 0.01). `cfd_solver` limits in
**conserved** variables and component-wise (`limited_slope_cons`), which is TVD for each
component separately but does **not** guarantee that the reconstructed face state has a
positive pressure: `p = (γ−1)(ρE − (ρu)²/2ρ)` is a nonlinear function of three
independently limited components, and MC's slope can be twice minmod's. That is the
textbook reason MC-on-conserved-variables fails on extreme Riemann data while minmod
survives. This benchmark **measures** the failure and its independence from dt, N and the
flux; it does not instrument the reconstruction, so the mechanism above is an inference
and is recorded as a FOLLOWUP rather than asserted.

### Why this is reported rather than worked around

The goal that produced this benchmark says it plainly: a positivity failure or NaN is
recorded as a FAIL with the state that produced it, never as a reason to widen a band.
Nothing was widened, no case was dropped, and the two affected rows still carry L1 bands
so they become real gates when the defect is fixed. `MonotonizedCentral` is a shipped,
public option (`MusclPlugin::with_limiter`) and it is what
`crates/cfd_solver/tests/isentropic_vortex_muscl_convergence.rs` uses, so this is a
defect in a path the repository exercises — not an off-label misuse.

---

## Honest statement of where this test is weak

- **The reference is point-sampled, not cell-averaged.** The exact solution is evaluated at
  the cell centroid, the same convention as the in-repo Sod gate. At a discontinuity that
  adds an `O(1)` error in at most one cell, i.e. `O(1/N)` in L1 — below the `O(N^{-1/2})`
  signal, but not negligibly so at N = 800 on the cases whose measured rate approaches 1
  (`toro2_123`/`muscl_minmod`, rate 0.987). A cell-averaged reference would tighten that
  case.
- **The band is tight where it is calibrated and loose where it is not.** Because the
  measured rates exceed 0.5, `C_obs = L1·√N` falls with N, so the band binds on the
  coarsest grid (30 % headroom by construction) and is loose on the finest: measured
  band/L1 at N = 800 ranges from **1.41×** (`toro2_123`/`hllc1`) to **3.20×**
  (`toro2_123`/`muscl_minmod`). The rate floor, the strict-decrease
  check, the MUSCL-vs-first-order separation check and the negative control are what carry
  the fine grids; the L1 band alone does not.
- **The negative control is not discriminating on every row.** The γ = 1.67 control is
  *gated* only at N = 800. At coarser grids the correct-γ discretization error is itself
  comparable to the physical difference between the two gases on the near-vacuum and
  strong-shock cases, and on five rows the control sits *inside* the band: measured
  margins are −22.5 %, −12.9 %, −0.1 % for `toro2_123`/`hllc1` at N = 100/200/400 and
  −21.0 %, −0.7 % for `toro3`/`hllc1` at N = 100/200. At N = 800 every control fails its
  band, but the thinnest margin is only **+14.2 %** (`toro2_123`/`hllc1`). That row is the
  weakest link in the whole suite: for the 123 problem at first order, a wrong ratio of
  specific heats is only just distinguishable from a coarse mesh. All four resolutions are
  printed every run so this cannot be read off wrongly.
- **`toro4`/`hllc1` clears the 0.50 rate floor by only 5 %** (measured 0.527). It is the
  row most likely to flag on a future flux change. That is arguably the gate working, but
  it is a thin margin and should be read as one.
- **The 123 problem's near-vacuum undershoot is reported but not gated.** First-order HLLC
  undershoots the exact star density of 2.185e−2, and the undershoot *deepens* under
  refinement: min ρ = 1.97e−2 → 1.71e−2 → 1.51e−2 → 1.32e−2 for N = 100 → 800.
  `muscl_minmod` undershoots further, to 5.94e−3 — a factor 3.7 below the exact minimum,
  and within a factor ~6 of zero. Everything stays positive, so nothing fails, but the
  margin to vacuum is thin and no check is placed on it. Gating `min ρ` against the exact
  minimum would need a defensible band that this benchmark does not have.
- **It is 1-D, inviscid and on a uniform Cartesian grid.** Nothing here exercises
  multi-dimensional wave interaction, the AMR seam (where MUSCL is only formally
  1st-order — see the `MusclSlopes` doc comment), MPI halos, or the viscous terms. A
  scheme can pass this battery and still be wrong on a 2-D shock–shock interaction.
- **The transverse direction is one cell wide with slip walls.** With `v = w = 0` the
  transverse fluxes are equal and opposite pressure terms, so the problem is exactly 1-D —
  but the solver's CFL sums the three axis contributions, so the *effective* 1-D CFL is
  below the requested 0.5. The tube's transverse extent is pinned to `Δy = Δz = Δx` at
  every N so that inflation factor is resolution-independent and does not contaminate the
  measured rates. (The in-repo Sod gate uses a fixed 0.01 transverse extent, so its
  effective CFL does drift slightly with N.)
- **Lax's final time is a choice.** 0.14 is the value in the fleet's benchmark ledger for
  Lax1954/Liska2003, and the literature uses 0.13–0.16 on this domain. It is not load
  bearing: the exact solution is evaluated at the *achieved* time of each run, and wave
  containment is verified at that time, so the comparison is self-consistent whatever the
  time is.
- **The time is reached by overshoot, not by landing on it.** Each run stops at the first
  step with `t ≥ t_final` and the exact solution is evaluated at that achieved `t`. The
  overshoot is at most one timestep and
  introduces no error in the comparison, but it means the four grids are compared at
  slightly different times. Largest measured overshoot: 0.53 % of `t_final`
  (`toro2_123`/`hllc1` at N = 100).

---

## Running

```bash
source ~/projects/.build-env

# Everything: build + run on a Mac mini via mac-run, then replot.
"$BENCH_PYTHON" examples/bench_riemann_suite/sweep.py

# Just the gate (exit 0 = all bands met and no positivity failure):
cargo run --release --bin bench_riemann_suite

# Only the paths that currently pass, for CI:
cargo run --release --bin bench_riemann_suite -- --schemes=hllc1,muscl_minmod

# Re-measure the band constants (prints C_obs, enforces nothing):
cargo run --release --bin bench_riemann_suite -- --calibrate

# Replot from committed CSVs without re-running:
"$BENCH_PYTHON" examples/bench_riemann_suite/sweep.py graph
```

`--schemes=` narrows what CI *blocks on*; it does not narrow what is reported. The full
60-row result including the `muscl_mc` FAIL is in `data/` and in this README either way.

Cost: the whole 60-row suite plus the negative control and the positivity diagnostics
takes **44.6 s** on `mini-2` (Apple M6, 12 cores, macOS, release profile, single-threaded
— the solver loop here is serial). It is 1-D and cheap by design.

## Files

| file | tracked | contents |
|---|---|---|
| `main.rs` | yes | the gate: cases, bands, checks, diagnostics, CSV output |
| `exact_riemann.rs` | yes | the parameterised exact Riemann solver + its three verification layers |
| `sweep.py` | yes | build/run driver and plot regeneration |
| `data/riemann_suite_summary.csv` | yes | one row per (case, scheme, N): L1, band, C_obs, min ρ, min p, verdict |
| `data/negative_control.csv` | yes | wrong-γ L1 and band at every resolution |
| `data/positivity_findings.csv` | yes | every non-physical state found, with the prior state |
| `data/profiles/*.csv` | no (gitignored) | finest-grid ρ/u/p profiles vs exact, regenerated by a run |
| `data/restricted/` | no (gitignored) | output of a `--schemes=`-restricted (CI) run, kept apart so a partial run can never overwrite the committed full-suite evidence |
| `plots/*.png` | yes | regenerated by `sweep.py graph` |
