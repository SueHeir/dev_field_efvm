# bench_sedov_blast — 2-D cylindrical Sedov–Taylor point explosion

**Evidence tier: Analytical.** Exact self-similar solution of the compressible
Euler equations for a strong shock, compared point-by-point against a 2-D
Cartesian finite-volume solution.

This is the gate this repo did not have. `bench_blast_waves` compares against
figure-digitized output of someone else's *simulation* (Woodward & Colella 1984);
`sod_shock_tube`, `sod_exact_convergence` and the Riemann suite are exact but
**1-D planar**. Nothing here measured a *multi-dimensional* strong shock against
an *exact* solution. A Cartesian grid solving a cylindrically symmetric blast is
also the configuration that exposes grid imprint and carbuncle behaviour, which
`bench_carbuncle` found this solver has at Mach 10–20 on a blunt body.

---

## 1. The problem, and where every number comes from

Taken whole from the primary source:

> J. R. Kamm & F. X. Timmes, *On Efficient Generation of Numerically Robust
> Sedov Solutions*, LA-UR-07-2849, Los Alamos National Laboratory (2007).
> <https://cococubed.com/papers/la-ur-07-2849.pdf>

which restates Sedov (1959, *Similarity and Dimensional Methods in Mechanics*,
Academic Press) with all constants explicit and with the typographical errors of
the original corrected. Their §4.1 "uniform density test cases" defines a
cylindrical verification problem; the cylindrical row of their Tables 4 and 5 is
what this benchmark uses:

| quantity | value | source |
|---|---|---|
| geometry index `j` | 2 (cylindrical) | §2 |
| density exponent `omega` | 0 (uniform ambient) | §4.1 |
| `gamma` | 1.4 | §4.1 |
| `rho0` | 1 | §4.1 |
| `Eblast` (per unit length) | 0.311357 | Table 4 |
| `alpha` | 0.984041 | Table 4 |
| `J1`, `J2` | 0.0654053, 0.0495650 | Table 4 |
| `r2` at `t = 1` | 0.750000 | Table 5 |
| `rho2`, `u2`, `P2`, `E2` | 6.00000, 0.312500, 0.117188, 0.0488281 | Table 5 |

Shock radius (their eq. 12) and shock speed (eq. 13):

```
r2(t) = ( Eblast t^2 / (alpha rho0) )^(1/(j+2-omega))        -> r2 = 0.75 sqrt(t)
us(t) = 2 r2 / ((j+2-omega) t)
```

**Nothing in this benchmark is taken from `benchmarks.csv`**, and no constant is
taken from a secondary restatement.

### The exact solution is generated here, and it checks itself

`sedov_exact.py` implements the paper's eqs. 12–18 (post-shock state), 30–38
(the four Sedov functions `lambda`, `f`, `g`, `h`) and 54–57 (the energy
integrals that fix `alpha`). It writes three committed files under
`reference/`, and it refuses to write them unless all of these pass:

| check | what it proves | measured |
|---|---|---|
| 0 | internal consistency of the published Table 4 — feeding its `J1`,`J2` into its own eq. 57 reproduces its `alpha` only to 1.0e-6 relative | bounds how tightly anything can match |
| 1 | `alpha`, `J1`, `J2` vs Table 4 | 3.4e-5, 1.8e-7, 4.1e-5 relative |
| 2 | `r2`, `rho2`, `u2`, `E2`, `P2` vs Table 5 | 8.2e-6, 1.5e-16, 8.2e-6, 1.6e-5, 2.1e-5 relative |
| 3 | `f`, `g`, `h` at the 23 rows of Table 2 ("Exact" columns) | max abs 5.0e-5, 4.9e-5, 4.2e-5 (table is printed to 4 dp) |
| 4 | `alpha` by two independent formulae: eq. 54 (single integral, in `lambda`) vs eq. 57 (two integrals, in `V`) | 6.0e-12 relative |
| 5 | physical closure: `2 pi int_0^r2 (rho u^2/2 + p/(gamma-1)) r dr` must return `Eblast` | 6.0e-12 relative |
| 6 | post-shock limits `lambda -> 1` give `f = g = h = 1` | <= 2.7e-15 |

Two corrections to the *typeset* equations were needed, both resolved in favour
of the Fortran listing in the paper's own Appendix B, and both verified by the
checks above:

- **eq. 38** as typeset has `h = x1^(alpha0 omega) ...`; Appendix B's
  `sedov_funcs` has `x1**(a0*xgeom)`. For `omega = 0` these differ, and only
  the Fortran form reproduces Tables 2 and 4.
- **eq. 56** as typeset has `lambda^(j+1)` in the `J2` integrand; Appendix B's
  `efun02` has `lambda^(j-1)`. Only `lambda^(j-1)` is consistent with eq. 54
  (`h` carries no factor of `lambda^2`, unlike `g f^2`) and only it reproduces
  Table 4.

**Disagreement with the published `alpha`.** Our converged value is
`alpha = 0.98407402` (stable to 12 digits under 16x quadrature refinement, and
confirmed to 6e-12 by two independent formulae and by the physical energy
closure). The paper's Table 4 gives `0.984041`, a 3.4e-5 relative difference,
traceable to its `J2` (4.1e-5 low). The paper's own three Table 4 numbers do not
satisfy its own eq. 57 to better than 1.0e-6, so some of that is its own
quadrature. **We use the paper's problem definition (`Eblast = 0.311357`) and our
own converged `alpha`**, which puts `r2(1) = 0.7499939` instead of `0.750000` —
8.2e-6 relative, three orders of magnitude below every band below and 0.3% of one
cell at the finest level. Nothing in this benchmark turns on which value is used.

**No extended precision is needed**, despite the paper's §4 recommendation of
binary128. The implementation never parametrises by `V`; it uses
`s = c V - 1`, so `x2 = b s` is exact and `lambda` (which vanishes as
`s^0.142857` here) stays fully resolved down to `lambda ~ 1e-4`, where `V - V0`
is far below the last bit of `V ~ 0.357`. This is a reparametrisation, not an
approximation.

### Committed reference files

| file | contents |
|---|---|
| `reference/sedov_constants.json` | `alpha`, `J1`, `J2`, the six exponents, the five combinations, the post-shock state at each gate time, the contour `lambda`s |
| `reference/sedov_cylindrical_gamma1.4_profile.csv` | dense dimensionless profile: 801 rows of `(lambda, V, f, g, h)`, geometric in `lambda` from 1e-4 to 1 |
| `reference/sedov_cylindrical_gamma1.4_bins.csv` | exact `rho`, `u`, `p` at the 120 radial-bin centres, at each of the four gate times, plus the exact iso-density contour radii |

Regenerate and verify with

```
python3 examples/bench_sedov_blast/sedov_exact.py            # regenerate
python3 examples/bench_sedov_blast/sedov_exact.py --check    # must report "unchanged"
```

No dependencies beyond the standard library (its own Gauss–Legendre nodes).

---

## 2. The simulation set-up

- Domain `[-1.2, 1.2]^2`, one cell thick in `z`, cells cubic at the finest level.
  Kamm & Timmes tabulate this case on `[0, 1.2]`; this is the smallest
  reflecting box that holds their whole window and keeps the shock
  (`r <= 0.75`) off the walls for the entire run.
- **Reflecting (slip) walls on all six sides.** A closed box, so total energy is
  conserved exactly by the flux-differencing update — which is what the
  conservation gate measures.
- Origin at a **cell corner** (`n` even), so the initial condition is invariant
  under the grid's full 8-fold symmetry group. This is the most favourable
  possible starting point for the azimuthal-symmetry gate; any asymmetry it
  reports is produced by the scheme, not by the initial condition.
- Ambient `p = 1e-6`. The exact solution assumes `P0 -> 0` (eqs. 69–73); a
  finite floor is needed for a positive sound speed. It puts the shock at
  Mach ~320 and contributes 4.6e-5 of `Eblast` as ambient internal energy.
- Flux: HLLC, first order in space, explicit Euler in time, CFL 0.40 on the 2-D
  sum form. A MUSCL–minmod + RK3 variant is reported but not gated.
- `dt` is clamped so each gate time is landed on exactly.

### The deposition radius is a documented convergence parameter

Energy is deposited as a uniform pressure in the cells whose centroid lies
inside `r_dep`. The deposited volume is measured cell by cell and `p_dep` is set
so the internal energy above ambient is **exactly** `Eblast * Lz`, whatever the
cell pattern — so the source term is exact by construction and only its *shape*
is approximate.

The ladder uses `r_dep = 4 h`, i.e. it shrinks with the mesh, so the source
converges to a point source as `n` grows. A separate study at `n = 200` reports
`r_dep = 2h`, `4h`, `8h` and a *fixed physical* `r_dep = 0.05` at two
resolutions, which is the case where the finite-source error does **not** vanish
under refinement. Kamm & Timmes discuss exactly this choice in their Appendix A
("spirited debate ... divided between depositing all the energy into a single
central zone or depositing the energy in a small fixed size region") and find the
two give the same convergence rates to two significant figures in 1-D.

### The shock locator

The density spike behind a Sedov shock is extremely narrow: from Table 2, `g`
falls from 1 to 0.5 between `lambda = 1` and `lambda = 0.945`, i.e. 5.5% of the
radius — about **one cell at `n = 100`**. A threshold near `rho2 = 6` is
therefore unreachable on a coarse grid and makes a useless gate (verified: the
peak binned density at `n = 100` is 2.71, not 6).

So the locator measures the radius of a **fixed iso-density contour** and
compares it against the exact solution's radius for the **same** contour,
`lambda_thr * r2(t)`:

| contour | exact `lambda_thr` | exact radius at `t = 1` | role |
|---|---|---|---|
| `rho = 2` | 0.9061178 | 0.679583 | **gated** |
| `rho = 4` | 0.9692869 | 0.726959 | reported where resolved |

This still tests the self-similar growth law `R ~ sqrt(t)` and its amplitude, and
it is resolution-robust. It is **not** the radius of the discontinuity itself,
which no finite-volume solution has — see "Weaknesses".

Mechanics: 64 angular sectors over `2 pi`; within each sector, cells are
volume-averaged into radial shells one finest-cell wide; the sector's radius is
the **outermost** linear interpolation of the contour crossing between adjacent
populated shells. The locator's own resolution floor is therefore `h_fine`.

---

## 3. Gates and bands — stated before the production sweep

All bands below were fixed, committed and pushed before any production case ran
(see the commit immediately preceding the results commit in this directory's
history). Two preliminary smoke runs at `n = 100` and an AMR `n = 200` preceded
them, and changed exactly one thing: they showed a `rho = 3.5` locator threshold
is unreachable on a coarse grid, which is why the locator is the iso-density
contour described above. The band *values* are derived from cell-count
arithmetic and from the published 1-D convergence rates, not fitted to those
runs.

`h = h_fine = 2.4 / n` throughout. Resolution ladder: `n = 100, 200, 400, 800`.

| # | gate | band | why this band |
|---|---|---|---|
| **G1** | shock-contour radius vs time: `\|R_num(t) - lambda_thr r2(t)\|` at `t = 0.25, 0.50, 0.75, 1.00`, `rho = 2` contour | `<= 6 h` at every gate time, and all 64 sectors must find a crossing | A first-order scheme smears a strong shock over ~3–5 cells and pushes a density precursor ahead of it, so the outermost contour crossing carries an `O(h)` bias of a few cells. 6 cells is that, with margin. |
| **G1b** | convergence of G1: fitted order of `\|Delta R\|` at `t = 1.0` against `h` over the 4-level ladder | `>= 0.5` | If the bias is `O(h)` the order is 1; 0.5 is a real requirement that a non-converging locator fails. |
| **G2** | `L1` error of the radial-binned `rho` and `p` against the exact solution, 120 bins on `[0, 1.2]` (the paper's own zoning for this case), area-weighted in the form of their eq. 79, over the window `0.10 <= r <= 1.00` | fitted order `>= 0.5` for **both** `rho` and `p` over the 4-level ladder | Kamm & Timmes Table 10 measures `q = 0.61 -> 0.96` for density and pressure with their own code in 1-D spherical. 0.5 is below their coarsest pair and above zero. |
| **G2b** | finest level (`n = 800`) normalised `L1` | `L1_rho / rho2 <= 0.010` **and** `L1_p / P2 <= 0.010` | 3.9% and 4.8% at `n = 100`; order-0.65 convergence over 8x gives 1.0%. |
| **G3** | azimuthal symmetry: `(max_theta R - min_theta R) / mean_theta R` for the `rho = 2` contour at `t = 1.0`, 64 sectors | `<= max(0.03, 3 h / R_exact)`, all 64 sectors found | The locator quantises the radius to one shell (`h`), so three shells is its floor: 10.6% at `n = 100`, 2.6% at `n = 400`. The 3% asymptote is a genuine symmetry requirement; carbuncle-grade imprint (tens of percent) fails at every level. |
| **G4** | positivity, checked on **every owned cell after every completed step** | zero cells with `rho <= 0` or `p <= 0`, at every level | A positivity failure on this problem is a hard defect, not a tolerance. |
| **G5** | total energy on the reflecting-wall box: `\|E(t) - E(0)\| / E(0)` at every gate time | `<= 1e-11` | Flux differencing on a closed domain is conservative by construction; the only error is float64 rounding, `~1e-16` per step over `O(10^4)` steps plus the reduction. |
| **G6** | AMR-on vs AMR-off at matched finest resolution `h = 2.4/400` | AMR `L1_rho` at `t = 1` within 2x of the uniform control's, **and** G4 and G5 still satisfied; cell counts reported either way | The question AMR has to answer is whether the coarse/fine interface costs accuracy or conservation. A 2x accuracy band is loose; G4/G5 are not. |

G1, G2, G3, G4, G5 are gated on the uniform ladder. G6 compares
`--mesh amr --n 400` (base `200^2`, one static level inside `r < 0.85`) against
`--mesh uniform-generic --n 400`, which runs the *same* generic `FvMesh` flux
path on a uniform mesh, so the only difference is the mesh.

**Reported, not gated:** the `rho = 4` contour; MUSCL–minmod + RK3 at `n = 400`;
the deposition-radius study; the `L1` over the full `[0, 1.2]` window.

---

## 4. Weaknesses — where this test is weak

Stated plainly, in the spirit of DIRT's `VALIDATION.md`.

1. **Finite-radius energy deposition is not a point source.** The exact solution
   releases `Eblast` at a mathematical point at `t = 0`. We release it uniformly
   in a disc of radius `r_dep`, which is 1.6% of the final shock radius at
   `n = 800` and 12.8% at `n = 100`. The early evolution is therefore *not* the
   self-similar solution at all; the solution only relaxes onto the similarity
   solution once `r2(t) >> r_dep`. This is why the ladder shrinks `r_dep` with
   `h`, and why the fixed-`r_dep` variant is reported separately: with
   `r_dep` fixed the finite-source error does not converge away, and any
   convergence rate measured that way is a rate for a *different* problem.
2. **The exact solution has an infinite-density singularity at the origin that
   no finite-volume scheme resolves.** As `lambda -> 0`, `g -> 0` and `h -> h(0)
   = 0.3729`, so the *density* vanishes and the specific internal energy
   `p/((gamma-1) rho)` diverges. A finite-volume cell average can never
   represent that, and Kamm & Timmes measure a convergence rate of
   **approximately zero** for specific internal energy because of it (their
   Table 10 and Fig. 12). This is why the gated `L1` window starts at
   `r = 0.10` — a deliberate exclusion, not a free parameter: inside it sit both
   the singularity and the deposition region. The `L1` over the full `[0, 1.2]`
   is reported so the excluded error is visible rather than hidden.
3. **Radial binning of a Cartesian solution mixes grid directions.** A bin at
   radius `r` averages cells that lie along the mesh axes with cells that lie
   along the diagonals. Those two families have genuinely different truncation
   error on a Cartesian grid, so the binned profile is an angular average of
   several different numerical solutions, and the `L1` it produces is smaller
   than the worst-direction error. G3 exists precisely because G2 hides this;
   G3 is the only gate here that can see a carbuncle or an odd–even imprint.
4. **The shock-radius gate measures a contour, not the shock.** `R_num` is where
   the binned density crosses 2, which in the exact solution sits at
   `lambda = 0.906`, 9.4% inside the front. The gate therefore tests the
   similarity scaling and the amplitude of the profile, not the position of the
   discontinuity. There is no way to do better from cell averages: the exact
   density rises from 2 to 6 across 1.3 cells at `n = 100`.
5. **Single rank, no MPI.** Every case here is one process. The rank-invariance
   of this problem is not tested (`restart_determinism` and `p4est_multirank`
   cover that ground for other configurations).
6. **`field_amr` refinement is static and isotropic.** It has no dynamic
   regridding, so the refined region must contain the shock for the whole run
   (hence `r < 0.85`, covering the entire swept disc) and the saving is only the
   corners of the square. It also splits `2x2x2`, so in this quasi-2-D set-up a
   refined base cell becomes **two** `z` layers of four in-plane cells; the
   in-plane and total cell counts are both reported, and only the in-plane one
   reflects what a 2-D forest would cost.
7. **`gamma = 1.4` ideal gas, inviscid, no real-gas effects.** The long-run
   targets (plume–surface, re-entry) need none of those assumptions to hold.

---

## 5. Running it

```
# the exact solution (regenerates reference/, self-checking)
python3 examples/bench_sedov_blast/sedov_exact.py

# one case = one process = one JSON written as it finishes
cargo run --release --bin bench_sedov_blast -- \
    --label hllc_n400 --n 400 --mesh uniform --flux hllc1 --rdep-cells 4 \
    --max-secs 900 --out examples/bench_sedov_blast/out/hllc_n400.json

# the whole matrix on the Macs, several concurrent mac-run jobs
python3 examples/bench_sedov_blast/sweep.py --print-commands

# gate and plot, from committed JSON only
$BENCH_PYTHON examples/bench_sedov_blast/sweep.py
```

`sweep.py` **never runs a simulation**. It reads the committed JSON under `out/`
and the committed exact solution under `reference/`, recomputes every metric in
Python with its own implementation (it does not trust the Rust arithmetic),
applies the bands above, and regenerates `plots/`. Any disagreement with the
JSON's own numbers is a hard error.

---

## 6. Results — 2026-12-05

**OVERALL: FAIL, with 6 of 13 cases WITHHELD.** 14 PASS, 5 FAIL, 12 WITHHELD of
31 reported points. **No band was widened.** Full output: `sweep.py` regenerates
everything below from the committed JSON under `out/`.

### 6.1 What ran, and what did not

The sweep was launched on both Mac minis with `mac-run` as the goal required.
Both Macs were at `active=4/4` and `5/4` for the whole window (other fleet
agents), so no slot ever became free and the jobs were killed before finishing.
The sweep was then run on elizabeth-hpc through `qsub -q sim`, 13 cases
concurrent on a 32-core box that was itself heavily loaded. Six cases hit their
`--max-secs 600` cap and are recorded **WITHHELD**, not FAIL and not PASS:

| case | reached | of | steps | reason |
|---|---|---|---|---|
| `hllc_n400` | t = 0.3878 | 1.0 | 1499 | wall-clock cap |
| `hllc_n800` | t = 0.0182 | 1.0 | 373 | wall-clock cap |
| `muscl_n400` | t = 0.0533 | 1.0 | 398 | wall-clock cap |
| `ugen_n400` | t = 0.4250 | 1.0 | 1619 | wall-clock cap |
| `amr_n400` | t = 0.7448 | 1.0 | 2657 | wall-clock cap |
| `rdepfix_n400` | t = 0.6531 | 1.0 | 1467 | wall-clock cap |

`sweep.py` excludes every incomplete case from every ladder fit: a fitted order
over a partial time integration is an order for a different problem. So the
**4-level ladder the goal asked for is NOT measured** — what is measured is a
**2-level ladder (100, 200)**, and the orders below are from two points.

### 6.2 Measured, gate by gate

| gate | verdict | measured | band |
|---|---|---|---|
| **G1** shock-contour radius, `n = 100` | **1 FAIL / 3 PASS** | `\|dR\|` = 0.0450 / 0.0734 / 0.0881 / 0.1000 at t = 0.25/0.50/0.75/1.00; the t = 0.25 point found only **56 of 64** sectors | `<= 6h = 0.144`, 64/64 |
| **G1** shock-contour radius, `n = 200` | **2 FAIL / 2 PASS** | 0.0500 / 0.0674 / 0.0805 / 0.0907 | `<= 6h = 0.072`, 64/64 |
| **G1b** convergence of that error | **FAIL** | fitted order **0.140** | `>= 0.5` |
| **G2** fitted order of `L1(rho)`, `L1(p)` at t = 1 | PASS (2 points only) | **0.577**, **0.721** | `>= 0.5` |
| **G2b** finest-level normalised `L1` | not reached | `n = 800` WITHHELD | — |
| **G3** azimuthal asymmetry at t = 1 | PASS | **5.08%** at `n = 100`, **1.77%** at `n = 200`, all 64 sectors | `<= 10.60%` / `<= 5.30%` |
| **G4** per-step positivity | PASS | clean at `n = 100`, `n = 200`; clean over the shortened runs at 400 and 800 (WITHHELD) | zero violations |
| **G5** energy conservation | PASS | **4.2e-14** at `n = 100`, **1.4e-13** at `n = 200` | `<= 1e-11` |
| **G6** AMR accuracy + cell count | WITHHELD | both halves incomplete; cell counts **150320** (126080 fine + 24240 coarse) vs **160000** uniform | — |
| **G6** AMR positivity | PASS | clean | zero violations |
| **G6** AMR energy conservation | **FAIL** | **3.24e-02** | `<= 1e-11` |

### 6.3 The three findings worth keeping

**1. `field_amr`'s coarse/fine interface is not conservative here — it loses
3.2% of the total energy.** This is the sharpest result in the set, and it is
localised, because the matrix contains the control that localises it:

| case | mesh | coarse/fine faces | worst energy drift |
|---|---|---|---|
| `hllc_n200` | `UniformMesh`, structured fast flux | none | **-1.4e-13** |
| `ugen_n200` | `UniformMesh`, generic `FvMesh` flux | none | **-1.4e-13** |
| `amr_n400_noref` | `ForestMesh`, `--amr-radius 0` (nothing refined) | none | **-1.4e-13** |
| `amr_n400` | `ForestMesh`, one level inside `r < 0.85` | yes | **+3.2e-02** |

So it is neither the generic flux path nor the forest mesh per se: a forest with
no refinement conserves to the same 1e-13 as the uniform mesh. It is the
coarse/fine interface. `field_amr`'s own module docs claim conservation "by
construction" via one-face-per-fine-sub-interface emission, and its own test
`amr_closed_box_conserves_mass_across_refinement` passes — but that test runs 5
steps on a 1.1x pressure pulse and checks **mass**, not energy, and notes a
"mild coarse/fine interface instability" under longer evolution. A Mach-320
blast run for 2657 steps is the harder question, and it answers it differently.
The drift grows monotonically with time (1.60e-2 at t = 0.25, 2.19e-2 at 0.50,
2.51e-2 at 0.75 in the `n = 200`-base smoke run; 3.24e-2 here), which is a
systematic flux imbalance, not round-off. **Reported as a finding against FIELD,
not fixed here** — the substrate rule puts `field_amr/src` out of bounds for this
goal.

**2. The shock-contour radius does not converge, and the gate as declared is
only partly measuring the solver.** `|dR|` at t = 1 is 0.0999 at `n = 100` and
0.0907 at `n = 200` — a 9% reduction for a 2x refinement, fitted order 0.14, and
the *relative* error is flat at +13 to +15% across every resolution and every
time. The declared 6h band passes at `n = 100` only because 6h is large there,
and fails at `n = 200`; G1b fails outright.

Diagnosis, honestly: the locator takes the **outermost** `rho = 2` crossing, and
a first-order scheme spreads the Sedov density spike — which is 1.3 cells wide
at `n = 100` — over 10 or more cells, so the outer edge of the smear sits far
outside the exact contour. The inner profile is much better: at `n = 100` the
binned density at r = 0.68 is 1.87 against an exact 2.00. So the +13% is
dominated by the *outer* edge of the captured shock, and the gate as declared
conflates "where is the shock" with "how wide is the capture". It is a real
FAIL against the stated band and it is recorded as one; the remedy is a better
locator (the `rho = 4` contour, which is far closer to the front, was never
resolved at these two levels — reported as `n/r`), not a wider band.

**3. The deposition radius matters much less than the mesh.** At `n = 200`,
`r_dep = 2h`, `4h`, `8h` give `L1(rho)` = 1.597e-1, 1.568e-1, 1.434e-1 and
`dR/R` = +13.42%, +13.35%, +13.01%. The fixed-physical `r_dep = 0.05` case is
*bit-identical* to `4h` at `n = 200`, because at h = 0.012 the discs 0.048 and
0.050 contain the same cell centroids — the comparison only becomes meaningful
at `n = 400`, which is WITHHELD. So the deposition radius is documented as a
convergence parameter but its sensitivity is measured over a 4x range at one
resolution only, and spans 11% in `L1(rho)`: small next to the 13% radius bias.

One incidental cross-check fell out of the matrix: `amr_n400_noref` (an
unrefined `ForestMesh` with `r_dep = 0.024`) and `rdep2_n200` (a `UniformMesh`
with the same h and the same `r_dep`) agree to every printed digit on `L1(rho)`,
`L1(p)`, `min_rho` and the step count, which is independent evidence that the
generic `FvMesh` path and the structured fast path compute the same solution.

### 6.4 Provenance of these numbers

`qsub -q sim` job 6577 on elizabeth-hpc, x86_64/Linux, release build, 13
concurrent single-threaded cases on a loaded 32-core box, 2026-12-05. Wall times
in the matrix are therefore **not** comparable with any Mac timing and are not
performance data. Every case's `host` and `arch` are recorded in its own JSON.
`sedov_exact.py --check` reports all three reference files unchanged.
`sweep.py` confirms its own Python recomputation agrees with all 13 case JSONs
to 1e-9 relative on `L1`, contour means and asymmetries, and to 2e-12 absolute
on the energy drift (the limit of the JSON's 12-digit printed precision).

### 6.5 Plots

| file | contents |
|---|---|
| `plots/profile.png` | radial-binned `rho` and `p` at t = 1 against the exact solution |
| `plots/ladder.png` | `L1` and `\|dR\|` against h, with fitted orders and the 6h band |
| `plots/radius_and_symmetry.png` | contour radius error and azimuthal asymmetry vs time |
| `plots/deposition_and_amr.png` | the deposition-radius study, and AMR on vs off |
