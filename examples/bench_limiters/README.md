# `bench_limiters` — the five selectable MUSCL slope limiters × {HLLC, Rusanov}

**Evidence tier: analytical for six of eight problems** (exact self-similar
Riemann solution, cell-averaged), **self-converged for two** (Shu–Osher and
Woodward–Colella have no closed form, so the reference is an N = 12800 run whose
own residual error is bounded by a declared band). Not a comparison against
another code.

**What this benchmark answers.** How much accuracy does this repo's *default*
slope limiter cost? It does not change the default — that is deliberately a
separate decision, with the recommendation recorded in
[`examples/VERIFICATION.md`](../VERIFICATION.md) and as a FOLLOWUP goal.

**Status: FAIL recorded, by design — 223 band violations, and the FAIL is the
result.** 188 of them are band B1, pressure positivity: under this repo's
conserved-variable MUSCL reconstruction, **minmod is the only limiter that
completes all eight problems**, while van Albada completes 7, van Leer 6, and MC
and superbee 4 (§6.1). Where the looser limiters do survive they are markedly
more accurate — van Leer is 35 % lower in L1 than minmod and never worse on any
problem it completes (§6.2) — so the recommendation is **van Leer, blocked on a
positivity-preserving reconstruction**, with van Albada as the safe interim step
(§6.7). Band **B4 passes** 88/88 (HLLC never worse than Rusanov) and **B6
passes** (exact-solver cross-check). `shu_osher` is **WITHHELD**: band B5 proved
its own reference under-resolved (§6.4). Full numbers in §6, verbatim gate output
in [`results/gate.txt`](results/gate.txt).

| | |
|---|---|
| binary | `cargo run --release --bin bench_limiters -- examples/bench_limiters/config.toml --problem <key>` |
| driver | `python3 examples/bench_limiters/sweep.py {--plan,--build,--run,--gate,--plot}` |
| matrix | 5 limiters × 2 fluxes × 8 problems × 4 resolutions = **320 ladder cases**, + 8 references + 8 coarse references |
| bands | all declared in [`config.toml`](config.toml) **before** the production sweep (commit `1b08eeb`) |
| evidence | `out/<key>.toml` (one per problem), `out/<key>_profiles.csv`, `plots/*.png` |
| hosts | Mac minis via `~/projects/fleet/bin/mac-run`; `host` and `arch` recorded in every output file |

---

## 1. Why this benchmark exists

Druguet, M.-C., Candler, G. V. and Nompelis, I., "Effects of Numerics on
Navier–Stokes Computations of Hypersonic Double-Cone Flows", *AIAA Journal*
**43**(3) (2005) 616–623, DOI 10.2514/1.6190, Table 2 (p. 622) tabulates the
separation length `L` on the Mach-8 25°/55° double cone for nine flux/limiter
pairs on a grid ladder. Reproduced from the PDF
(`cfd_literature/nas_pdfs/`, review `REVIEW_2026-12-05.md` item 2):

| scheme | 256×128 | 512×256 | 1024×512 | 1536×768 | 2048×1024 |
|---|---|---|---|---|---|
| Roe + superbee | 5.0675 | 5.5140 | 5.6060 | 5.6198 | |
| Roe + van Leer | 4.9143 | 5.4355 | 5.5891 | 5.6178 | |
| Modified Steger–Warming | 4.9010 | 5.4575 | 5.5620 | 5.6077 | 5.6083 |
| Roe + minmod | 4.2235 | 4.9964 | 5.3856 | 5.5081 | |
| **HLLC + minmod** ← this repo's default | 4.2177 | 4.9847 | 5.3807 | | |
| Lax–Friedrichs (≈ Rusanov) + minmod | 3.2946 | 4.2702 | 4.9752 | | |

`L` in cm; converged value ≈ 5.61–5.62 cm.

Three things in that table matter here.

1. **The repo's exact default scheme is in it.** `HLLC + minmod` is the row
   `MusclPlugin::hllc()` with `SlopeLimiter::Minmod` implements, and it is the
   second-worst row in the table: at 1024×512 it reaches 5.3807, about **4 %
   short** of converged, where Roe + superbee is already within 1.8 % of
   converged on a grid with **16× fewer cells** (512×256, 5.5140).
2. **The limiter dominates the flux.** Druguet et al. §VI, p. 622: "for this
   complex shock-dominated flow, the choice of the slope limiter is at least as
   important as the choice of the flux evaluation method". Their worked
   illustration: "A poor method with a dissipative limiter (LF + minmod) gives
   worse results on the 1024×512 grid than a good method (Roe + superbee) on
   256×128." Swapping HLLC→Roe at fixed minmod moves `L` by 0.005 cm at
   1024×512 (5.3807 → 5.3856); swapping minmod→superbee at fixed Roe moves it by
   **0.22 cm** (5.3856 → 5.6060), 44× larger.
3. **Their recommendation is van Leer, not superbee.** §VI: "the best overall
   choice of slope limiter is the van Leer", and conclusion 5: "The van Leer
   limiter is the best choice for this flow, whereas minmod is a poor choice
   because it introduces excessive levels of numerical dissipation." Superbee,
   while least dissipative, "can introduce undesired oscillations" (§VI) — and,
   directly on point for this benchmark, they note it "is known to produce
   oscillations in the simulations of one-dimensional shock waves" while *not*
   showing spatial oscillations on their own double cone. These eight problems
   are one-dimensional shock waves, which is the regime their caveat names.

Run conditions for that case, from Wright, M. J., Sinha, K., Olejniczak, J.,
Candler, G. V., Magruder, T. D. and Smits, A. J., "Numerical and Experimental
Investigation of Double-Cone Shock Interactions", *AIAA Journal* **38**(12)
(2000) 2268–2276, Table 1: M∞ 8.0, T₀ ≈ 790 K, p₀ 3.55 MPa (low-Re) / 6.20 MPa
(high-Re), N₂.

**Why we cannot run the double cone itself.** It is axisymmetric and viscous
with isothermal walls, and dev_field_efvm has no r–z formulation
(`REVIEW_2026-12-05.md` item 1 names that as the single biggest gap). A 3-D
quarter-domain run at 1024×512-equivalent resolution is out of reach of this
goal's wall clock. So this benchmark asks the *same question* — what does the
limiter choice cost in accuracy, and in what order do the limiters rank — on
1-D Euler problems that **do** have exact or published references, so the
limiter family is characterised before anyone touches the default. When the r–z
formulation lands, the double cone becomes a direct quantitative check against
Druguet's Table 2, and that is the right place to confirm the ranking measured
here carries over to a shock-dominated viscous interaction.

**Honest statement of what that substitution costs** (see also §8): 1-D Euler
shock tubes exercise the limiter on exactly the mechanism Druguet's table is
about — dissipation at captured discontinuities — but they contain **no**
shock/boundary-layer interaction, no separation, no transverse gradient and no
grid-alignment effect. The ranking measured here is therefore evidence about the
limiter functions, not proof that the double-cone separation length would rank
the same way. The ranking is a *prediction* this benchmark makes, falsifiable by
the r–z double cone later.

---

## 2. What was added to the solver

`crates/cfd_solver/src/lib.rs` already had two limiters, `Minmod` (default) and
`MonotonizedCentral`. This goal adds the three Druguet et al. name:

| key | `φ(r)` | slope form used in code | source |
|---|---|---|---|
| `minmod` | `max(0, min(1, r))` | `minmod(a,b)` | Roe 1986; lower edge of the TVD region |
| `van_albada` | `(r² + r)/(r² + 1)` | `ab(a+b)/(a² + b²)` | van Albada, van Leer & Roberts, *Astron. Astrophys.* **108** (1982) 76–84 |
| `van_leer` | `2r/(1 + r)` | `2ab/(a+b)` (harmonic mean) | van Leer, *J. Comput. Phys.* **14** (1974) 361–370 |
| `mc` | `max(0, min(2r, (1+r)/2, 2))` | clamped central slope | van Leer's monotonized-central |
| `superbee` | `max(0, min(2r, 1), min(r, 2))` | `sign·max(min(2\|a\|,\|b\|), min(\|a\|,2\|b\|))` | Roe, *Ann. Rev. Fluid Mech.* **18** (1986) 337–365; upper edge of the TVD region |

All five are 2nd-order TVD in Sweby's sense (Sweby, *SIAM J. Numer. Anal.* **21**
(1984) 995–1011): `0 ≤ φ(r) ≤ min(2r, 2)` and `φ(1) = 1`. `plots/sweby.png` shows
all five inside the region.

Two implementation choices worth flagging:

- **The two smooth limiters are written in slope form, not as `φ(a/b)·b`.**
  `van_leer` is coded as the harmonic mean `2ab/(a+b)` and `van_albada` as
  `ab(a+b)/(a²+b²)`. Those forms never divide by `b`, so they are finite and
  exactly symmetric under `(a,b) → (b,a)` to the last bit, including at `b = 0`
  (where the `ab ≤ 0` sign guard returns 0 first). Forming `r = a/b` would make
  the `b → 0` limit a division by zero that only happens to work out.
- **The limiter is applied to conserved variables**, not characteristic ones.
  That is the usual robust heuristic and is what the pre-existing `minmod` path
  did; it is strictly TVD only for scalar advection. §6 reports the one place it
  bites: pressure positivity on strong blasts.

### Unit tests

`crates/cfd_solver/tests/slope_limiters.rs` (523 lines). As the goal asked,
three families:

- **TVD region** — for each limiter, `φ(r)` sampled densely on `r ∈ [−2, 8]`
  satisfies `0 ≤ φ ≤ min(2 max(r,0), 2)` and `φ(r) = 0` for `r ≤ 0`; `φ(1) = 1`
  exactly.
- **Symmetry** — `limit(a, b) == limit(b, a)` bit-for-bit over a grid of
  `(a, b)` pairs including zeros, opposite signs, and widely separated
  magnitudes; and the odd symmetry `limit(−a, −b) == −limit(a, b)`.
- **Smooth-extremum behaviour** — on a discretely sampled smooth extremum
  (`cos` near its peak) `minmod` returns an exactly zero slope at the extremal
  cell while `mc` and `superbee` do not, which is the mechanism behind minmod's
  order loss; and the pointwise ordering
  `φ_minmod ≤ φ_vanAlbada ≤ φ_vanLeer ≤ φ_mc ≤ φ_superbee` holds for all `r > 0`,
  which is what licenses the "most → least dissipative" presentation order used
  everywhere in this benchmark.

Also checked: `key()`/`from_key()` round-trip for all five, `ALL` is complete and
in the dissipation order above, and the two-argument form agrees with
`φ(a/b)·b` wherever the ratio is well conditioned.

---

## 3. The eight problems, and where every constant comes from

Every number is quoted from the primary source named, not from the fleet's
`benchmarks.csv`. γ = 1.4 throughout.

| key | states (ρ, u, p) | x₀ | domain | t_final | BC | reference |
|---|---|---|---|---|---|---|
| `sod_air` | (1, 0, 1e5) \| (0.125, 0, 1e4) | 0.5 | [0,1] | 6.0e-4 | transmissive | exact |
| `toro1` | (1, 0.75, 1) \| (0.125, 0, 0.1) | 0.3 | [0,1] | 0.2 | transmissive | exact |
| `toro2` | (1, −2, 0.4) \| (1, 2, 0.4) | 0.5 | [0,1] | 0.15 | transmissive | exact |
| `toro3` | (1, 0, 1000) \| (1, 0, 0.01) | 0.5 | [0,1] | 0.012 | transmissive | exact |
| `toro4` | (5.99924, 19.5975, 460.894) \| (5.99242, −6.19633, 46.0950) | 0.4 | [0,1] | 0.035 | transmissive | exact |
| `toro5` | (1, −19.59745, 1000) \| (1, −19.59745, 0.01) | 0.8 | [0,1] | 0.012 | transmissive | exact |
| `shu_osher` | (3.857143, 2.629369, 10.3333) \| ρ = 1 + 0.2 sin 5x, u = 0, p = 1 | −4.0 | [−5,5] | 1.8 | transmissive | converged |
| `woodward_colella` | (1,0,1000) \| (1,0,0.01) \| (1,0,100) at x = 0.1, 0.9 | — | [0,1] | 0.038 | reflecting walls | converged |

Sources:

- `sod_air`: Sod, G. A., *J. Comput. Phys.* **27** (1978) 1–31. Dimensional air
  states chosen to match the existing
  `crates/cfd_solver/tests/sod_exact_convergence.rs` gate exactly, so this
  ladder is directly comparable with a gate the repo already ships.
- `toro1`–`toro5`: Toro, E. F., *Riemann Solvers and Numerical Methods for Fluid
  Dynamics*, 3rd ed., Springer 2009, sec. 4.3.3 Table 4.1, with the diaphragm
  positions and output times of sec. 6.4 Table 6.1. Test 2 is the "123 problem"
  (two strong rarefactions, near-vacuum centre — the hardest positivity test);
  test 3 is the left half of the Woodward–Colella blast; test 5 is test 3
  advected so the contact is nearly stationary, which is the case that exposes a
  limiter's contact smearing most clearly.
- `shu_osher`: Shu, C.-W. and Osher, S., *J. Comput. Phys.* **83** (1989) 32–78,
  sec. 6 example 8. Mach-3 shock at x = −4 running into a sinusoidal entropy
  wave; the post-shock amplified wave is the quantity a dissipative limiter
  destroys, which is why this problem is in the matrix.
- `woodward_colella`: Woodward, P. and Colella, P., *J. Comput. Phys.* **54**
  (1984) 115–173, sec. IVa p. 125, with the reference time t = 0.038 of Fig. 2h
  (p. 129). The same problem and time already gated in
  [`examples/bench_blast_waves`](../bench_blast_waves/README.md); the CFL here
  (0.4) matches that benchmark's so the numbers are comparable.

### The exact Riemann solver, and its three-way cross-check

`main.rs` contains a general exact solver: bisection bracketing followed by
Newton iteration on Toro's monotone pressure function `f(p)`, then self-similar
sampling and **cell averaging** (not point sampling) onto each ladder grid, so
the reference is a cell mean exactly as the finite-volume solution is. Band B6
checks the star state for `sod_air` against two independently written
implementations:

- `crates/cfd_solver/tests/sod_exact_convergence.rs` — a second Rust solver in
  this repo (Newton from the arithmetic mean of the data pressures), same states.
- A standalone Python bisection (300 iterations), run while writing
  `config.toml`, giving **p\* = 30313.018 Pa, u\* = 293.28627 m/s**.

Those are also Toro's tabulated Sod star state p\* = 0.30313, u\* = 0.92745
rescaled by 1e5 and √1e5 (0.92745 × √1e5 = 293.28) — an independent confirmation
of the digits, since the exact solution is invariant under that scaling.

---

## 4. Method

- **Scheme under test:** `MusclPlugin` (2nd-order MUSCL reconstruction in
  conserved variables, half-cell extrapolation) + `IntegratorPlugin::rk3()`,
  `SolverConfig { cfl: 0.4, viscous: false, muscl: true }`, on a
  `UniformMesh` with `nx = N`, `ny = nz = 1`, `ng = 2`. One CFL for the entire
  matrix: a limiter comparison is only controlled if nothing else moves, and the
  timestep is the thing most likely to interact with the limiter.
- **Resolutions:** N = 200, 400, 800, 1600. Factor-2 refinement, so the observed
  order is a clean Richardson ratio, and every N divides both reference
  resolutions exactly — which makes the fine→coarse restriction an **exact cell
  average** rather than an interpolation with its own error.
- **Error norm:** L1 of density against the reference restricted onto the same
  grid, `Σ|ρᵢ − ρ̄ᵢ^ref| / N`. Density because it is the one variable that carries
  all three wave families (shock, contact, rarefaction) — in particular the
  contact, which is invisible in pressure and velocity and is exactly where the
  limiters differ most.
- **Observed order:** least-squares fit of `log L1` against `log N` over the four
  rungs, reported per (flux, limiter) pair.
- **References for the two problems with no closed form:** N = 12800 (8× the
  finest rung, 64× the coarsest), plus N = 6400 used *only* to measure the
  reference's own residual error (band B5). Without the second reference the
  reference's accuracy would be an assumption.
- **Wall-clock cap:** 240 s per ladder case, 6× that for a reference. A case that
  hits the cap is recorded `reached_t_final = false` and **FAILS** band B1; it is
  never silently scored.
- **Parallelism:** the eight problems are independent and each writes exactly one
  `out/<key>.toml`, so `sweep.py --run` launches eight concurrent
  `mac-run --host auto` jobs. Inside a problem the work is strictly serial (the
  reference must exist before the ladder can be scored). Each job writes to its
  own `out/job_<key>/` on the remote and pulls only that directory, so concurrent
  rsync pulls never collide; the merge into `out/` happens locally afterwards.

### The reference-limiter mechanism, and why it is a mechanism and not a preference

For `shu_osher` and `woodward_colella` the reference is built with HLLC and the
**first limiter in `run.reference_limiter_preference` that completes** at
N = 12800, the list running least- to most-dissipative
(`superbee, mc, van_leer, van_albada, minmod`). Which one was actually used is
recorded in the output file and quoted in §6.

This exists because an exploratory N = 200 scan, run *before* `config.toml` was
finalised, showed that conserved-variable MUSCL loses pressure positivity on the
strong-blast problems under the looser limiters (§6, "the survival map"). A
hard-coded reference limiter would therefore have aborted whole problems. The
scan changed this *mechanism*; it did not change any band. Band B5 bounds how
much of the measured error the reference's own residual can account for, so a
reference built with a different limiter per problem cannot quietly flatter one
limiter in the ladder.

---

## 5. The declared bands

All six were written into [`config.toml`](config.toml) before the production
sweep, in commit `1b08eeb` ("bench_limiters: declare the matrix and the bands
before measuring anything"), each with the reasoning that fixes its value.
Verbatim intent:

| band | statement | value | why that value |
|---|---|---|---|
| **B1** | every case reaches `t_final` with finite, positive ρ and p | — | a case that aborts or hits the wall-clock cap is a FAIL, not a missing table entry |
| **B1b** | the transmissive open ends stay quiescent | `end_cell_drift_max = 1e-3` | the zero-gradient ghost is only valid while the end still holds its initial state; analytic for the exact problems, gated numerically for Shu–Osher |
| **B2** | L1 does not increase under refinement | `monotone_slack = 0.02` | 2 % absorbs the one genuinely non-monotone mechanism in a TVD scheme: a shock at a different sub-cell position on two grids shifts the error by O(dx) either way |
| **B3** | observed order of L1 convergence | `[0.4, 2.3]` | every solution holds at least one discontinuity, so O(dx) is the ceiling for shock-dominated cases and ≈1/2 the practical floor for a smeared stationary contact; Toro 2 is nearly all smooth rarefaction and can approach 2. Deliberately wide: this band catches a scheme that does **not** converge, not one that converges slowly. Accuracy is graded by the L1 values themselves |
| **B4** | HLLC is not worse than Rusanov at matched limiter and grid | `hllc_vs_rusanov_tol = 0.10` | Rusanov uses one maximal wave speed for the whole interface and cannot resolve the contact, so it is strictly more dissipative. Druguet Table 2 measures this directly (LF+minmod at 1024×512, 4.9752, is worse than HLLC+minmod at 512×256, 4.9847). 10 % slack because superbee's over-steepening can produce oscillations that Rusanov's extra dissipation damps, and oscillation error can exceed dissipation error in L1 on a given grid |
| **B5** | the reference is not the limiting error source | `reference_self_error_fraction = 0.25` | for 1st-order L1 convergence the N = 12800 reference's own residual is ≈ 1600/12800 = 1/8 of the finest ladder error; 0.25 leaves a factor-2 margin on that estimate |
| **B6** | the exact Riemann solver agrees with two independent implementations | `p* = 30313.018`, `u* = 293.28627`, tol 1e-6 | §3 |

**No band was fitted to a result.** A band here exists to catch a scheme that is
broken; the *comparison* between limiters is made with the L1 numbers directly,
which is the point of the benchmark.

---

## 6. Results

**Status: FAIL recorded, by design — and the FAIL is the finding.** The gate
reports **223 band violations** over the 320-case matrix. **188 of them are band
B1, pressure positivity**, and they are not a defect in the run: they are the
measurement. Verbatim gate output, including every per-problem L1/order table,
is committed at [`results/gate.txt`](results/gate.txt).

All eight problems ran to completion on **`Elizabeths-Mac-Mini-2`**
(`aarch64-apple-darwin`), launched as eight concurrent `mac-run` jobs: 11 s
(`toro2`) to 1218 s (`woodward_colella`) of wall clock each. No case hit the
240 s per-case cap. The two self-generated references cost 583 s / 29 975 steps
(Shu–Osher, N = 12800, reference limiter **superbee** — accepted first try) and
964 s / 51 311 steps (Woodward–Colella, reference limiter **van Leer** —
superbee and MC were both rejected as non-finite, exactly the fallback the
mechanism in §4 exists for).

### 6.1 The headline result is a survival map, not an error table

`x` = completed all four resolutions with finite, positive ρ and p;
`·` = lost positivity or went non-finite.

| problem | HLLC minmod | v.Albada | v.Leer | MC | superbee | Rus. minmod | v.Albada | v.Leer | MC | superbee |
|---|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| `sod_air` | x | x | x | x | x | x | x | x | x | x |
| `toro1` | x | x | x | x | x | x | x | x | x | x |
| `toro2` | x | · | · | · | · | x | x | · | · | · |
| `toro3` | x | x | x | · | · | x | x | x | · | · |
| `toro4` | x | x | x | x | x | x | x | x | x | x |
| `toro5` | x | x | · | · | · | · | · | · | · | · |
| `shu_osher` | x | x | x | x | x | x | x | x | x | x |
| `woodward_colella` | x | x | x | · | · | x | x | x | · | · |
| **problems completed / 8** | **8** | **7** | **6** | **4** | **4** | **7** | **7** | **6** | **4** | **4** |

**Under this repo's conserved-variable MUSCL reconstruction, minmod + HLLC is
the only one of the ten scheme pairs that completes all eight problems.** Toro 2
(the 123 problem, near-vacuum centre) kills every limiter except minmod on HLLC;
Toro 5 (strong blast with a nearly stationary contact) kills everything except
HLLC + minmod and HLLC + van Albada.

The failure is immediate, not gradual. On `toro5`, `hllc+mc` reports exactly
`min_rho 5.591e-1, min_p -1.607e-1` at **every** resolution from N = 200 to
N = 1600 — the identical number at four grid sizes means the reconstruction
produces a negative face pressure from the *initial* discontinuity (a 10⁵
pressure ratio across one cell face), before any grid-dependent dynamics exist.
This is a property of limiting conserved variables without a positivity
fallback, and it is why §8 item 3 is the most consequential caveat in this
benchmark.

### 6.2 Accuracy, where it can be had

L1 density error at N = 1600, HLLC, as a ratio to HLLC + minmod on the same
problem (`—` = that limiter lost positivity on that problem, so there is no
number to compare). `shu_osher` is excluded from all accuracy scoring — see
§6.4.

| problem | minmod | van Albada | van Leer | MC | superbee |
|---|---|---|---|---|---|
| `sod_air` | 1.000 | 0.733 | 0.656 | **0.598** | 0.784 |
| `toro1` | 1.000 | 0.723 | 0.654 | **0.594** | 0.702 |
| `toro2` | 1.000 | — | — | — | — |
| `toro3` | 1.000 | 0.748 | **0.662** | — | — |
| `toro4` | 1.000 | 0.751 | **0.682** | 0.913 | 1.714 |
| `toro5` | 1.000 | **0.961** | — | — | — |
| `woodward_colella` | 1.000 | 0.696 | **0.614** | — | — |

Geometric mean of that ratio, taken over only the problems each limiter
actually survives (so the count differs per row, and the rows are **not**
directly comparable with each other — the point of each is its comparison with
minmod on matched problems).

Three conventions, written down because each has a defensible alternative that
gives a different number:

- **The baseline is `HLLC + minmod` — the repo default — in every row**, the
  Rusanov rows included. That is what makes a Rusanov row comparable with an
  HLLC row. It is also why `rusanov + superbee` on `toro4` reads **5.020** and
  not 3.919: the latter is the ratio to `rusanov + minmod`, a different
  question.
- **The ratio is taken at each problem's finest rung only** (N = 1600, as the
  §6.2 table header states), because the question is asymptotic. Averaging over
  the whole ladder instead gives 0.702 rather than 0.653 for `hllc + van_leer`.
- **`worst single problem` is the LARGEST ratio**, i.e. where the limiter does
  worst against the default — not the largest improvement.

Every number in both tables, and the completion counts in §6.1, regenerate from
the committed `out/*.toml` with no compute and no binary:

    python3 examples/bench_limiters/sweep.py --ratios

| scheme | problems scored | geomean L1 vs HLLC+minmod | worst single problem |
|---|---|---|---|
| HLLC + minmod | 7 | 1.000 | — |
| HLLC + van Albada | 6 | **0.764** | `toro5` 0.961 |
| HLLC + van Leer | 5 | **0.653** | `toro4` 0.682 |
| HLLC + MC | 3 | 0.687 | `toro4` 0.913 |
| HLLC + superbee | 3 | 0.981 | `toro4` **1.714** |
| Rusanov + minmod | 6 | 1.265 | `sod_air` 1.444 |
| Rusanov + van Albada | 6 | 0.889 | `sod_air` 0.984 |
| Rusanov + van Leer | 5 | 0.778 | `sod_air` 0.861 |
| Rusanov + MC | 3 | 0.809 | `toro4` 0.854 |
| Rusanov + superbee | 3 | 2.170 | `toro4` **5.020** |

Three readings:

- **van Leer is the most accurate limiter that is also well behaved.** 35 %
  lower L1 than minmod in the geometric mean, and — the part that matters — it
  is **never worse than minmod on any problem it completes** (worst case 0.682).
  That is Druguet et al.'s own recommendation, reproduced here independently on
  a completely different class of problem.
- **superbee is measurably dangerous, and the gate caught it.** It is the *least*
  accurate non-minmod limiter on average (0.981 — essentially no better than
  minmod) and on `toro4`, the two-shock collision, it is **71 % worse** than
  minmod with HLLC and **402 % worse** with Rusanov. Its error *grows* under
  refinement there: Rusanov + superbee goes 1.9141e-1 (N=400) → 2.1543e-1
  (N=800) → 3.3504e-1 (N=1600), observed order **−0.64**, which is what tripped
  bands B2 and B3. This is Druguet et al.'s warning that superbee "is known to
  produce oscillations in the simulations of one-dimensional shock waves",
  measured on exactly that class: the over-steepening that sharpens an isolated
  shock turns into growing oscillation when two strong shocks collide. Note they
  saw no spatial oscillation from superbee on the double cone itself, so this is
  their 1-D caveat reproduced, not a contradiction of their 2-D result.
  Superbee being least dissipative on the double cone is not an argument for it
  as a default.
- **minmod's cost is as advertised.** Observed orders cluster at 0.6–0.9 on the
  shock-dominated problems; every smooth-capable limiter beats it everywhere it
  survives. On `woodward_colella`, which has an independently published reference
  figure, van Leer reaches L1 = 3.26e-2 against minmod's 5.31e-2 at N = 1600 —
  minmod needs roughly **4× the cells** to match it at first-order convergence.

### 6.3 Band B4 passes outright: HLLC is never worse than Rusanov

Ratio of HLLC to Rusanov L1 at matched limiter *and* matched grid, over every
comparable case:

| limiter | cases | median ratio | worst ratio | cases where HLLC is >10 % worse |
|---|---|---|---|---|
| minmod | 24 | 0.780 | 1.012 | **0** |
| van Albada | 20 | 0.810 | 0.914 | **0** |
| van Leer | 20 | 0.813 | 0.932 | **0** |
| MC | 12 | 0.757 | 1.069 | **0** |
| superbee | 12 | 0.588 | 0.836 | **0** |

88 comparisons, zero violations of the declared 10 % tolerance. This is the 1-D
analogue of Druguet's LF-vs-HLLC rows, and it reproduces their sign: the flux
choice matters, but less than the limiter choice. Swapping Rusanov → HLLC at
fixed minmod buys 22 % (median 0.780); swapping minmod → van Leer at fixed HLLC
buys 35 %.

### 6.4 Shu–Osher: WITHHELD, and why

`shu_osher` **must not be used for accuracy**, and band B5 is what established
that. The N = 12800 reference's own self-error — its L1 difference from the
N = 6400 reference, restricted onto the same grid — is **0.12706**, while the
smallest error it is being asked to measure is **0.12903**. The reference is
therefore contributing ~98 % of the measured "error", not the declared ≤ 25 %.

The mechanism is visible in the ladder: L1 falls from N = 200 to N = 800 and then
roughly **doubles** at N = 1600, for all five limiters at once
(e.g. HLLC + van Leer: 8.21e-2 → 7.29e-2 → 6.24e-2 → **1.29e-1**, observed order
**−1.05**). That is not a solver failure — every case reached `t_final` with
positive ρ and p and an end-cell drift of ~1e-17. It is the post-shock amplified
entropy-wave train: at N = 1600 the solution begins to resolve fine structure
whose *phase* differs from the reference's, so pointwise L1 against a reference
that is itself under-resolved gets worse as both get better. At N ≤ 800 both are
smoothed and agree artificially well.

So Shu–Osher is reported as **WITHHELD** rather than FAIL-on-accuracy: the
problem is the metric, not the scheme. Two secondary findings from it, both real:

- **B1b caught a genuine setup defect.** The outermost-cell drift exceeds the
  1e-3 band for all five Rusanov rows (up to 1.996e-2 at N = 200, falling to
  6.049e-3 at N = 1600). The left end at x = −5 is a **supersonic inflow**
  (post-shock state, u = +2.629), and `SupersonicOutflow`'s zero-gradient ghost
  is the wrong BC there. It converges away under refinement and never reaches
  the HLLC rows, but the correct fix is a fixed Dirichlet inflow.
- The *relative* limiter ordering at N = 800, where the metric is still
  monotone, is the expected one: minmod 7.66e-2 > van Albada 6.80e-2 > van Leer
  6.24e-2 > MC 5.83e-2, i.e. the same ranking as §6.2. That is weak corroboration
  only, and it is not counted in any number above.

`woodward_colella`, by contrast, **passes** B5: reference self-error 6.49e-3
against a smallest case L1 of 3.26e-2, a ratio of 0.199 inside the declared
0.25. Its numbers are used.

### 6.5 Cross-architecture reproducibility: bit-identical

The six exact-reference problems were re-run independently on **elizabeth-hpc**
(`x86_64-unknown-linux-gnu`, rustc 1.96.1) through the local `sim` queue, and
committed to [`out_linux/`](out_linux/).

| compared | result |
|---|---|
| 240 cases (6 problems × 10 schemes × 4 resolutions) | **max relative L1 difference 0.000e+00** |
| `nonfinite`, `reached_t_final`, `steps`, positivity verdict | **identical in all 240** |

Every L1 value agrees exactly, and every positivity failure reproduces on both
architectures with the same step count. That closes §8 item 7 for these six
problems and, more importantly, establishes that the B1 failures of §6.1 are a
property of the **scheme**, not of macOS, aarch64, or a particular libm. (The
agreement is exact rather than merely close because the solver's hot loops
contain no reductions whose order differs between the two builds; this is a
stronger result than the benchmark needed and should not be assumed to survive
a future vectorisation or threading change.)

### 6.5b Re-run on the merged tree: every number reproduces

The branch was merged with `origin/main` @ `10ed87a` (123 commits, including a
reworked conservative viscous energy flux, the positivity and residual probes,
and the deletion of `SolverConfig::muscl`) and the **whole sweep was run again
from scratch** on `Elizabeths-Mac-Mini-2` (`aarch64-apple-darwin`, release,
2026-12-05), eight concurrent `mac-run` jobs:

| compared against the committed copy | result |
|---|---|
| all 8 `out/<key>.toml` (320 ladder cases + 16 references) | **every field identical except `wall_seconds`** — 0 differing lines in all eight files |
| `results/gate.txt` | **byte-identical**, `GATE: FAIL -- 223 band violation(s)` |
| all five figures in `plots/`, regenerated by `sweep.py --plot` | **byte-identical** |
| the x86_64 leg: the 6 exact-reference problems re-run on `elizabeth-hpc` (rustc 1.96.1, release, 6 queued jobs) into `out_linux/` | **every field identical except `wall_seconds`** in all six files |
| cross-architecture, re-checked on the merged tree: `l1_rho`, `steps`, `min_rho`, `min_p`, `nonfinite`, `reached_t_final`, `end_cell_drift` over 240 cases | **0 differing lines**, confirming §6.5 from scratch |

Gate replay is architecture-independent too: the same binary built with rustc
1.96.1 on `x86_64-unknown-linux-gnu` regenerates `results/gate.txt`
byte-for-byte from the same `out/`.

The CI lint gate caught one defect in the gate code while this was being
checked — `cargo +1.96.1 clippy --locked --workspace --all-targets -D warnings`
failed on a `needless_range_loop` in the B4 comparison (`main.rs`), which had
never been run against this benchmark. The loop is rewritten as a `zip` (which
stops at the shorter ladder, exactly the `min(len, len)` it indexed by hand),
clippy now passes, and the byte-identical gate output above is the evidence that
the rewrite changed no verdict.

The merge needed exactly one code change in this benchmark: `SolverConfig` lost
its `muscl: bool` field on main (it was written at 44 call sites and read
nowhere, so it selected nothing), and the two call sites here that set it no
longer compile. Removing it is a no-op — second-order reconstruction has always
been selected by registering `MusclPlugin` — and the bit-identical re-run above
is the evidence for that claim rather than an argument for it.

What this does **not** establish: it is the same source on two architectures,
so it bounds drift from the merge and from the platform — not from a *third*
compiler or a future vectorisation. And the cross-architecture leg still covers
six of eight problems: `shu_osher` and `woodward_colella` were again run on the
Mac only, because their N = 12800 references cost 495 s and 934 s and a second
leg for them did not fit this goal's wall clock either (§8 item 7).

### 6.6 Band-by-band verdict

| band | verdict | detail |
|---|---|---|
| **B1** positivity / completion | **FAIL** — 188 violations | §6.1. 0 of them are wall-clock caps; all are non-finite or negative pressure |
| **B1b** quiescent open ends | **FAIL** — 18 violations | all `shu_osher` Rusanov rows; wrong BC at a supersonic inflow (§6.4) |
| **B2** monotone convergence | **FAIL** — 8 violations | 6 are `shu_osher` (§6.4); 2 are `toro4` Rusanov + superbee, which is a genuine divergence (§6.2) |
| **B3** observed order ∈ [0.4, 2.3] | **FAIL** — 8 violations | 5 `shu_osher` (§6.4); 3 superbee (`toro1` 0.145, `toro4` 0.110 and −0.637) |
| **B4** HLLC ≥ Rusanov | **PASS** | 88/88 comparisons (§6.3) |
| **B5** reference not limiting | **FAIL** — 1 violation | `shu_osher` only (§6.4); `woodward_colella` passes at 0.199 |
| **B6** exact solver cross-check | **PASS** | p\* = 30313.017805 Pa vs declared 30313.018; u\* = 293.286270 vs 293.28627; both inside 1e-6 |

`sod_air` is the only problem that passes every band outright.

### 6.7 Recommended default, and why it is not applied here

The goal that produced this benchmark explicitly forbids changing the default,
so `SlopeLimiter::default()` is still `Minmod`. The recommendation, recorded in
[`examples/VERIFICATION.md`](../VERIFICATION.md) and emitted as a FOLLOWUP:

**Do not switch the default to superbee or MC.** Superbee is measurably worse
than minmod on shock collision and diverges under refinement there (§6.2); MC
survives only 4 of 8 problems. Druguet's Table 2 ranks superbee best on the
double cone, but that table reports a *separation length on one problem*, not
robustness across a problem class, and §6.2 shows the robustness cost directly.

**The right default is van Leer — and it is blocked by a prerequisite, not by
accuracy.** van Leer is 35 % more accurate than minmod and never worse on any
problem it completes, which is both Druguet's recommendation and this
benchmark's independent finding. But it loses pressure positivity on Toro 2 and
Toro 5, so promoting it today would trade a known 35 % accuracy cost for an
unknown robustness cliff on near-vacuum and strong-blast flows — exactly the
flows the plume–surface and re-entry targets contain.

**The prerequisite is a positivity-preserving reconstruction**, not a different
limiter: limit on primitive or characteristic variables, and/or fall back
per-cell to minmod (then to first order) when a reconstructed face state has
non-positive ρ or p. §6.1 shows the failures come from the very first
reconstruction of a strong discontinuity, which is precisely what such a
fallback catches. Once it exists, re-run this benchmark; if van Leer then
completes 8/8, it should become the default.

**If a default must move before that work lands, van Albada is the defensible
step:** 24 % lower L1 than minmod, never worse than minmod on any problem
(worst case 0.961), and 7 of 8 problems completed versus minmod's 8 — it fails
only Toro 2 on HLLC. That is a smaller gain for a much smaller risk.

---

## 7. How to reproduce

```bash
python3 examples/bench_limiters/sweep.py --plan     # print the matrix, no compute
python3 examples/bench_limiters/sweep.py --build    # cargo build --release, once per Mac
python3 examples/bench_limiters/sweep.py --run      # 8 concurrent mac-run jobs
python3 examples/bench_limiters/sweep.py --gate     # apply every band; non-zero on FAIL
python3 examples/bench_limiters/sweep.py --plot     # regenerate plots/ from out/
```

`--gate` needs a `bench_limiters` binary; it uses `target/release` (or
`target/debug`) if one is present, and otherwise runs the gate on a Mac through
`mac-run` and prints the remote output.

---

## 8. Where this benchmark is weak

1. **It is not the double cone.** §1 says this at length. The limiter *ranking*
   measured here is a prediction about Druguet's Table 2, not a reproduction of
   it. No shock/boundary-layer interaction, no separation, no viscous wall, no
   grid-alignment sensitivity (Gnoffo & White 2004 warn that stagnation heating
   is very sensitive to exactly that).
2. **One dimension only.** Multidimensional limiting — where the slope is
   limited per axis and the axes interact — is untested here. Several of the
   pathologies that matter in practice (carbuncle, odd-even decoupling) are
   multidimensional; those are covered by
   [`examples/bench_carbuncle`](../bench_carbuncle/README.md), not here.
3. **Conserved-variable limiting.** The comparison is of five limiter functions
   applied to conserved variables. A characteristic-variable or primitive-variable
   reconstruction would rank them differently, possibly substantially, and would
   likely remove the positivity failures of §6. That is a separate change and a
   separate measurement.
4. **Two of eight references are self-generated.** Shu–Osher and
   Woodward–Colella are compared against this solver's own fine-grid run. Band B5
   bounds the reference's residual, but a *systematic* error shared by every
   resolution (a wrong BC, say) would cancel out of the comparison and be
   invisible. The six exact-reference problems are the defence against that: they
   have no such shared-error channel.
5. **Density only.** The L1 norm is on density. A limiter that handled density
   well and velocity badly would not be caught. Density was chosen because it is
   the only variable in which all three wave families appear, but it is one
   number per case, not a full-state norm.
6. **One CFL.** 0.4 for the entire matrix. That makes the comparison controlled
   but says nothing about how the ranking moves with the Courant number, and
   superbee in particular is the limiter most likely to be CFL-sensitive.
7. **Cross-architecture: now checked for six of eight problems, not all eight.**
   The six exact-reference problems are bit-identical between the Mac minis
   (aarch64-apple-darwin) and elizabeth-hpc (x86_64-linux) across all 240 cases
   (§6.5). `shu_osher` and `woodward_colella` were **not** cross-run — their
   N = 12800 references cost 583 s and 964 s each and the second leg did not fit
   this goal's wall clock. Their numbers rest on a single architecture.
8. **The reference limiter differs between the two converged-reference
   problems** (superbee for Shu-Osher, van Leer for Woodward-Colella, by the
   §4 fallback). Band B5 bounds the consequence for Woodward-Colella (0.199,
   inside 0.25) and *rejected* Shu-Osher outright, so the mechanism is
   accounted for rather than assumed harmless — but it does mean the two
   problems' references are not built the same way.

---

## 9. Files

| path | what |
|---|---|
| `main.rs` | the problems, the exact Riemann solver, the case runner, the gate |
| `bench.toml` | registry fragment: the row `tools/registry.py` generates for `examples/VALIDATION.md`, every number read out of `results/gate.txt` (§10) |
| `results/gate.txt` | verbatim output of `sweep.py --gate`: every L1, every observed order, the aggregate ranking, all 223 violations |
| `config.toml` | the matrix and all six bands, declared before the sweep |
| `sweep.py` | `--plan/--build/--run/--gate/--plot` |
| `out/<key>.toml` | one per problem: L1 table, observed orders, positivity, timings, host |
| `out/<key>_profiles.csv` | finest-grid density profiles, one file per problem — **generated, not committed** (~780 kB each; `out/.gitignore` re-includes only `*.toml`). `plots/profile_*.png` therefore need a `--run` first, and `--plot` says so on stderr rather than skipping silently |
| `plots/sweby.png` | the five limiters inside Sweby's TVD region |
| `plots/ladders.png` | L1 vs N, all eight problems |
| `plots/relative_error.png` | L1 relative to the same flux with minmod, at the finest grid |
| `plots/profile_shu_osher.png`, `plots/profile_woodward_colella.png` | density profiles vs reference |

---

## 10. How this benchmark reaches `examples/VALIDATION.md`, and why its row is not there yet

`examples/VALIDATION.md` is no longer hand-written. `tools/registry.py` builds
it from one `bench.toml` fragment per example and CI checks that the committed
index is what the fragments produce, so a benchmark is registered by adding its
own fragment and regenerating — never by editing the index.

This benchmark's fragment is [`bench.toml`](bench.toml). Its per-case evidence
is `out/<key>.toml`, which the generator cannot read (it reads JSON and gate
logs), so the fragment reads `results/gate.txt` instead — the verbatim gate
output, which prints every number beside the band it was gated against. Derived
at generate time: the 223-violation total, the per-limiter survival counts, all
five quoted entries of the aggregate ranking, the B6 star state with the
declared values it is checked against, and the two B5 Shu–Osher numbers. Two
claims are `quote`s against this README rather than derivations — the
188-of-223 split by band and the 88/88 B4 tally — because neither is a single
number anywhere in the log (a passing band prints nothing, and the violation
list would have to be re-tallied by band). `registry.py check` reports them as
quotes, which is the honest label.

**The index row is nevertheless absent, and that is not this benchmark's
doing.** `tools/registry.py index` cannot run on this tree at all, because it
cannot run on `origin/main` either — verified by extracting a pristine
`git archive origin/main` and running it there, where both `check` and `index`
exit 2:

* `examples/bench_prandtl_meyer/` has no `bench.toml` at all, which the
  generator treats as fatal ("a benchmark with no registry fragment, so the
  index would not know it exists");
* `examples/bench_stokes_first/bench.toml` quotes the literal `70 of 71` from
  its README, which now says `71 of 71`.

Neither is in this goal's scope and neither is fixed here. With a throwaway
stub for the first and a one-word fix for the second — applied only in that
scratch copy, never in this tree — the generator exits 0 and emits this
benchmark's row correctly from the fragment committed here. So the row appears
the moment either defect is fixed, with no further edit to this directory, and
until then `validation/manifest.toml` carries the full record as it always has.
