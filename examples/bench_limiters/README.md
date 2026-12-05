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
   choice of slope limiter is the van Leer", because superbee, while least
   dissipative, "may introduce undesired spatial oscillations".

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

See §6.1 onwards. Numbers, host provenance and the gate verdict are filled in
from the committed `out/*.toml` files.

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
7. **macOS/aarch64.** All numbers come from the Mac minis. Last-bit differences
   against x86_64 Linux are expected; the L1 values here are far above that
   floor, but the benchmark has not been cross-run on both architectures.

---

## 9. Files

| path | what |
|---|---|
| `main.rs` | the problems, the exact Riemann solver, the case runner, the gate |
| `config.toml` | the matrix and all six bands, declared before the sweep |
| `sweep.py` | `--plan/--build/--run/--gate/--plot` |
| `out/<key>.toml` | one per problem: L1 table, observed orders, positivity, timings, host |
| `out/<key>_profiles.csv` | finest-grid density profiles for the two converged-reference problems |
| `plots/sweby.png` | the five limiters inside Sweby's TVD region |
| `plots/ladders.png` | L1 vs N, all eight problems |
| `plots/relative_error.png` | L1 relative to the same flux with minmod, at the finest grid |
| `plots/profile_shu_osher.png`, `plots/profile_woodward_colella.png` | density profiles vs reference |
