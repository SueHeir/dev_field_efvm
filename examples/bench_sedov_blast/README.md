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
- **The time step is this example's own.** `cfl_dt` in `main.rs` computes the
  2-D sum-form estimate `dt = CFL / max_c((|u|+a)/h + (|v|+a)/h)` directly, with
  `h = cell_volume^(1/3)`, rather than calling `cfd_solver::cfl_system` /
  `cfl_generic_system`. That is deliberate here — the same expression has to
  serve a `UniformMesh` and a `ForestMesh` with no `StructuredMesh` impl — but it
  does mean this benchmark is a *third* copy of the CFL estimate alongside the two
  that [bench_cfl_consistency](../bench_cfl_consistency/README.md) unified, and
  that it does not exercise either of them. Recorded as a followup, not fixed
  here. One consequence is useful: nothing in this gate depends on the solver's
  `dt`, which is why the rebase in 6.4 left every number bit-identical.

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

**Two estimators, one gated.** The gated one is a mass-weighted front position.
The iso-density contour this benchmark originally gated on is kept as a reported
diagnostic, because the benchmark measured it to be defective and that
measurement is part of the record (see 6.3 finding 2 and "The defect this
benchmark recorded against itself" below).

Both are built from the same (sector, shell) field: 64 angular sectors over
`2 pi`; within each sector, cells are volume-averaged into radial shells one
finest-cell wide. The locators' own resolution floor is therefore `h_fine`.

**GATED: the mass-weighted front radius.** Per sector,

    R_front = sum_s (rho_s - rho0) r_s^2 / sum_s (rho_s - rho0) r_s

over the shells whose volume-averaged density exceeds a floor of
`1.1 rho0`, i.e. the first moment in `r` of the swept-up mass in the post-shock
shell (`(rho - rho0) r` is the 2-D area weight for a sector, `dA = dtheta r dr`).
The gate compares the 64-sector mean against the **same functional of the exact
solution**, `lambda_front * r2(t)` with

| quantity | value | where from |
|---|---|---|
| `lambda_front` | **0.9564396028** | `sedov_exact.py`, first moment of `rho2 g(lambda) - rho0` over the shell |
| `lambda(rho = rho0)` (shell's inner edge) | 0.8292201991 | bisection on the paper's `g(lambda)` |
| `lambda(rho = 1.1 rho0)` (floor) | 0.8405046185 | bisection on the paper's `g(lambda)` |
| `R_front_exact` at `t = 1` | **0.717325** | `lambda_front * r2(1) = 0.9564396 * 0.7499939` |

all computed from Kamm & Timmes' own `g(lambda)` (eqs. 30–38), not from
`benchmarks.csv` or any other secondary table.

**Why this estimator is robust to capture width.** The scheme is conservative,
so the *total* excess mass in the shell is pinned by the initial condition no
matter what the flux function does to the front's shape. A first-order capture
redistributes that mass over an `O(h)` neighbourhood of `r2`, which can displace
its first moment by at most `O(h)`. Picking a level set out of the same smeared
profile has no such protection: the level sits wherever the smearing puts it.

The construction rests on an identity the paper never prints and which
`sedov_exact.py` CHECK 7 verifies independently: all the mass missing from the
evacuated cavity is in the shell,

    int_0^{lambda_c} (rho0 - rho) lambda dlambda == int_{lambda_c}^1 (rho - rho0) lambda dlambda

which it reproduces to `1.5e-15` relative. That is a second, independent check on
the tabulated `g(lambda)` as well as the foundation of the locator.

The `1.1 rho0` floor exists to exclude the weak numerical precursor that the
finite ambient pressure leaves all the way out to the domain edge. **The gate is
not sensitive to it**: raising the floor from `rho0` to `1.1 rho0` excludes 0.18%
of the exact shell mass and moves `lambda_front` by `2.2e-4` (0.02%), and to
`1.2 rho0` by `5.5e-4`. There is no data-dependent window: every shell above the
floor contributes, and the exact counterpart integrates the identical functional
over the identical floor.

It is still **not** the radius of the discontinuity itself, which no
finite-volume solution has; it is a well-defined functional of the solution whose
exact value is known. See "Weaknesses".

**REPORTED (superseded): fixed iso-density contours.** The radius of a fixed
iso-density contour, taken as the **outermost** linear interpolation of the
crossing between adjacent populated shells, compared against the exact
solution's radius for the same contour, `lambda_thr * r2(t)`:

| contour | exact `lambda_thr` | exact radius at `t = 1` | role |
|---|---|---|---|
| `rho = 2` | 0.9061178 | 0.679583 | **was gated; now reported** |
| `rho = 4` | 0.9692869 | 0.726959 | reported where resolved |

The `rho = 2` contour still gates **G3** (azimuthal symmetry), unchanged, because
a radius bias that is nearly the same in every sector barely affects
`(max - min)/mean`, and G3's band was declared and passed against that contour.

### The defect this benchmark recorded against itself

The first production sweep (section 6, 2026-12-05) gated G1 on the outermost
`rho = 2` crossing and recorded **13 FAILs**, and the four-level ladder diagnosed
why: the outermost crossing of a fixed contour sits at the *outer* edge of the
numerical capture, just ahead of `r2`, while the exact `rho = 2` contour sits at
`0.9061 r2`, 9.4% *inside* the front. The two estimators are measuring different
geometric objects, so their difference cannot converge to zero — it converges to
`1/0.9061178 - 1 = +10.361%`. Measured, at `t = 1`: `+14.708%`, `+13.348%`,
`+12.110%`, `+11.327%` at `n = 100/200/400/800`, with the excess over `+10.361%`
halving with `h`. The `rho = 4` contour, whose limit is `1/0.9692869 - 1 =
+3.169%`, read `+2.581%` and `+3.094%` at the two levels that resolve it.

**That FAIL stays on the record.** It is not deleted, and the band it failed is
not widened. `sweep.py` still computes it, prints it as `G1*`/`G1b*` with the
verdict it would have carried, and marks it `RECORDED` so it does not enter the
PASS/FAIL count. The correction is to the **measurement**, which was wrong, and
not to the band, which was not. The new G1 band below is **tighter** than the one
the contour locator failed (`3h` against `6h`) and the new G1b order requirement
is **higher** (`0.7` against `0.5`), so no reading of this change makes it a
weakening.

---

## 3. Gates and bands — stated before the production sweep

**G1 and G1b were re-declared on 2026-12-05 against the new estimator, and the
re-declaration was committed and pushed before any case was rerun** (commit
"bench_sedov_blast: re-declare G1 against a mass-weighted front locator"). Their
superseded forms, the bands they carried, and the FAILs they recorded are all
still here — see "The defect this benchmark recorded against itself" above and
the `G1*`/`G1b*` rows `sweep.py` prints. **Every other band is byte-identical to
its original declaration.**

All bands below were fixed, committed and pushed before any production case ran
(see the commit immediately preceding the results commit in this directory's
history). Two preliminary smoke runs at `n = 100` and an AMR `n = 200` preceded
them, and changed exactly one thing: they showed a `rho = 3.5` locator threshold
is unreachable on a coarse grid, which is why the *original* locator was the
iso-density contour (now superseded; see above). The band *values* are derived
from cell-count arithmetic and from the published 1-D convergence rates, not
fitted to those runs.

`h = h_fine = 2.4 / n` throughout. Resolution ladder: `n = 100, 200, 400, 800`.

| # | gate | band | why this band |
|---|---|---|---|
| **G1** | **mass-weighted front radius** vs time: `\|R_front(t) - lambda_front r2(t)\|` at `t = 0.25, 0.50, 0.75, 1.00`, 64-sector mean, `lambda_front = 0.9564396028` | `<= 3 h` at every gate time, and all 64 sectors must find a shell above the floor | Three independent `O(h)` contributions, summed: the locator quantises `r` to shells of width `h` (`<= h/2`, and less after the weighted sum over many shells); a first-order capture spreads the front over 3–5 cells with an upwind-biased, i.e. asymmetric, profile, and in the worst case displaces the outermost shell of excess mass inward by about `2h` — the shell itself is `0.171 r2` wide (`lambda_c = 0.829` to 1), so the displaced fraction of the shell mass is `1/5` at `n = 100` falling to `1/40` at `n = 800`, and the moment shift is bounded by that displacement; and the per-sector staircase of a circle on a Cartesian grid adds `~h/2` of scatter per sector, which the sector mean averages down. `3h` is that sum. It is **half** the `6h` the superseded locator carried. |
| **G1b** | convergence of G1: fitted order of `\|Delta R_front\|` at `t = 1.0` against `h` over the 4-level ladder | `>= 0.7` | The error is a mass displacement over an `O(h)` capture region, so the order is 1. `0.7` leaves 30% of margin against that and is a far sharper test than the `0.5` the superseded locator carried, which was sized for a locator that could not converge at all. |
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

**Reported, not gated:** the superseded `rho = 2` contour radius (printed as
`G1*`/`G1b*` with the verdict it would have carried, `RECORDED`, outside the
PASS/FAIL count); the `rho = 4` contour; MUSCL–minmod + RK3 at `n = 400`; the
deposition-radius study; the `L1` over the full `[0, 1.2]` window; the azimuthal
asymmetry of the new front locator.

**What informed the G1 band, and what did not.** The band above is arithmetic on
cell counts and the exact shell width, as written. Before declaring it, the new
estimator was evaluated offline on the **committed 120-bin azimuthal averages**
of the existing case JSONs — a *different* discretisation from the gated
per-sector shells (bin width 0.01, i.e. 3.3 `h` at `n = 800`) — purely to confirm
the estimator has no `O(1)` bias of the kind the contour locator has. It does
not: that check gave `+0.6 h` at every level, with `|dR|` of 0.01417, 0.00755,
0.00336, 0.00148 at `n = 100/200/400/800` and a fitted order of 1.09. The band
value `3h` was **not** taken from those numbers; had it been, it would have been
set near `1h`. The declaration is deliberately looser than that check, because
the gated locator runs on per-sector shells, which are noisier than an azimuthal
average, and the band has to hold for every sector-mean at every gate time.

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
4. **The gated locator is a functional of the solution, not the position of the
   discontinuity.** `R_front` is the first moment in `r` of the swept-up shell
   mass, so it is sensitive to the *whole* shell profile between `lambda_c` and
   the front, not only to where the front sits. A scheme that put the front in
   exactly the right place but got the shell's interior density profile wrong
   would move `R_front`; conversely a compensating pair of errors could leave it
   right. What makes it a usable front estimator is the conservation argument in
   section 2 — the shell's total mass is pinned, so the moment cannot drift by
   more than the capture width — and what makes it a *gate* is that the exact
   value of the same functional is known in closed form. It is not, and does not
   claim to be, the radius of the discontinuity, which no finite-volume solution
   has. G2 (the `L1` of the profile itself) is what sees a wrong shell interior.
5. **The superseded locator is still the one that gates G3, and it carries the
   `+10%` bias that cost it G1.** The azimuthal-symmetry gate is computed on the
   `rho = 2` contour, whose radius is biased `+10.4%` in the limit. That is
   deliberate and harmless for *that* gate, because the bias is nearly the same
   in every sector and G3 is a ratio of sector spread to sector mean, so it
   divides out to first order — and because G3's band was declared and passed
   against that estimator, moving it would be a redeclaration G3 does not need.
   But it does mean the two radius gates are computed on two different
   estimators, and the asymmetry of the gated front locator is reported rather
   than gated. See 6.3.
6. **Single rank, no MPI.** Every case here is one process. The rank-invariance
   of this problem is not tested (`restart_determinism` and `p4est_multirank`
   cover that ground for other configurations).
7. **`field_amr` refinement is static and isotropic.** It has no dynamic
   regridding, so the refined region must contain the shock for the whole run
   (hence `r < 0.85`, covering the entire swept disc) and the saving is only the
   corners of the square. It also splits `2x2x2`, so in this quasi-2-D set-up a
   refined base cell becomes **two** `z` layers of four in-plane cells; the
   in-plane and total cell counts are both reported, and only the in-plane one
   reflects what a 2-D forest would cost.
8. **G5's energy band is absolute, so it is resolution-dependent.** The drift
   *per step* is 1.3e-16 to 5.0e-16 at every level — machine epsilon, which is
   the result the gate wants — but the step count grows 3.2x per refinement, so
   the total grows 4.2e-14 / 1.4e-13 / 1.6e-12 / 5.5e-12 and an `n = 1600` case
   would reach ~1.8e-11 and fail a fixed 1e-11 band on round-off alone. The band
   is **not** widened here; redeclaring it per step is a followup.
9. **`gamma = 1.4` ideal gas, inviscid, no real-gas effects.** The long-run
   targets (plume–surface, re-entry) need none of those assumptions to hold.
10. **This example computes its own `dt`** rather than calling
   `cfd_solver::cfl_system` / `cfl_generic_system` (section 2), so whatever it
   validates, it does not validate either of those.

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

**Sizing the cap.** Steps grow superlinearly with `n` — 332, 1039, 3340, 10875
at `n = 100, 200, 400, 800`, i.e. **3.2x per refinement, not 2x** — because
`r_dep = 4h` concentrates the deposition as the mesh refines, so `p_dep` rises 4x
per level and `dt` falls faster than `h`. Measured single-core cost on an idle M6
(see 6.4): `n = 400` needs ~160 s, `muscl_n400` ~710 s, and `n = 800`
**2300.7 s at 0.212 s/step**. The `--max-secs 900` above is enough through
`n = 400`; `n = 800` needs **`--max-secs 3600`**, and two earlier attempts at
this sweep lost that case to caps of 600 s and 2400 s (6.1).

`sweep.py` **never runs a simulation**. It reads the committed JSON under `out/`
and the committed exact solution under `reference/`, recomputes every metric in
Python with its own implementation (it does not trust the Rust arithmetic),
applies the bands above, and regenerates `plots/`. Any disagreement with the
JSON's own numbers is a hard error.

---

## 6. Results — 2026-12-05

**OVERALL: FAIL. All 13 cases complete, nothing WITHHELD.** 23 PASS, 13 FAIL,
0 WITHHELD of 36 reported points. **No band was widened**; the bands in section 3
are byte-identical to the ones committed before any production case ran. Full
output: `sweep.py` regenerates everything below from the committed JSON under
`out/`.

The FAILs are 13 of 36 points and they are two things, not thirteen: **G1/G1b**
(17 of the 36 points, 13 of them failing) is a gate whose *reference value* is
wrong — the solver finds the shock radius to first order and the gate subtracts
the contour radius instead of the front radius, which `n = 800` establishes
quantitatively (6.3, finding 2) — and **`field_amr`'s coarse/fine interface**
loses 3.6e-2 of total energy where every unrefined mesh in the matrix loses
1e-13 to 1e-12 (6.3, finding 1). The first is a defect in this benchmark, fixed
by a followup that declares the corrected gate before running it. The second is
a defect in FIELD, reported rather than fixed, because `field_amr/src` is out of
bounds for this goal.

### 6.1 What ran, and what did not

**Every case declared in section 3 reached t = 1.0. Nothing is WITHHELD.** The
4-level ladder the goal asked for is measured.

That took three attempts, and the history is the point, because all of it was
wall-clock caps and none of it was the solver:

| attempt | how it ran | outcome |
|---|---|---|
| 1 | 600 s cap, `qsub` fallback on a loaded 32-core box — both Macs were saturated by other fleet agents | **6 of 13** cases capped short |
| 2 | Macs, three concurrent single-threaded cases per `mac-run` slot, 600–2400 s caps | **5 of the 6** reclaimed; `hllc_n800` capped at t = 0.9086 against 2400 s |
| 3 | `--max-secs 3600`, `hllc_n800` alone on a full M6 core | `hllc_n800` reached **t = 1.0** in **10875 steps / 2300.7 s** |

What the first cap had actually been measuring was contention, not cost. The
solver is single-threaded, so one `mac-run` slot can host three concurrent cases
and give each a full core; on an idle M6 core `hllc_n400` ran **3340 steps in
157.5 s**, against 1499 steps in 600 s on the contended x86 box — about 4x
faster per step.

The ladder as finally measured:

| case | cells | steps | wall s | s/step | host |
|---|---|---|---|---|---|
| `hllc_n100` | 10 000 | 332 | 4.7 | 0.014 | elizabeth-hpc (x86_64) |
| `hllc_n200` | 40 000 | 1 039 | 120.0 | 0.115 | elizabeth-hpc (x86_64, contended) |
| `hllc_n400` | 160 000 | 3 340 | 157.5 | 0.047 | mini-1 |
| `hllc_n800` | 640 000 | 10 875 | 2 300.7 | 0.212 | mini-1 |

**Why the cap was mis-sized twice.** Steps grow *superlinearly* with `n` — 332,
1039, 3340, 10875, i.e. **3.13x, 3.21x, 3.26x** per refinement, not 2x — because
`r_dep = 4h` shrinks with the mesh and concentrates the deposition, so `p_dep`
rises 4x per level and `dt` falls faster than `h`. Sizing a cap from the 2x
scaling a 2-D explicit scheme would normally obey under-provisions it by about
60% per level. (The 2650 s estimate attempt 2 left behind was itself 13% high:
it used 0.2395 s/step, measured while sharing a box, against the 0.212 s/step
this run saw on a free core.)

### 6.2 Measured, gate by gate

| gate | verdict | measured | band |
|---|---|---|---|
| **G1** shock-contour radius, `n = 100` | **1 FAIL / 3 PASS** | `\|dR\|` = 0.0450 / 0.0734 / 0.0881 / 0.1000 at t = 0.25/0.50/0.75/1.00; the t = 0.25 point found only **56 of 64** sectors | `<= 6h = 0.144`, 64/64 |
| **G1** shock-contour radius, `n = 200` | **2 FAIL / 2 PASS** | 0.0500 / 0.0674 / 0.0805 / 0.0907 | `<= 6h = 0.072`, 64/64 |
| **G1** shock-contour radius, `n = 400` | **4 FAIL** | 0.0454 / 0.0611 / 0.0726 / 0.0823 | `<= 6h = 0.036`, 64/64 |
| **G1** shock-contour radius, `n = 800` | **4 FAIL** | 0.0412 / 0.0561 / 0.0674 / 0.0770 | `<= 6h = 0.018`, 64/64 |
| **G1b** convergence of that error | **FAIL** | fitted order **0.127** over 4 levels | `>= 0.5` |
| **G2** fitted order of `L1(rho)`, `L1(p)` at t = 1 | PASS (4 points) | **0.710**, **0.788** | `>= 0.5` |
| **G2b** finest-level normalised `L1` | **PASS** | `L1_rho/rho2` = **0.00896**, `L1_p/P2` = **0.00928** at `n = 800` | `<= 0.010` both |
| **G3** azimuthal asymmetry at t = 1 | PASS | **5.08%** / **1.77%** / **0.137%** / **0.200%** at `n = 100/200/400/800`, all 64 sectors | `<= 10.60%` / `<= 5.30%` / `<= 3.00%` / `<= 3.00%` |
| **G4** per-step positivity | PASS | clean at all four levels; `min_rho` 3.6e-2 / 1.4e-2 / 5.2e-3 / 2.0e-3 | zero violations |
| **G5** energy conservation | PASS | **4.2e-14** / **1.4e-13** / **1.6e-12** / **5.5e-12** at 100/200/400/800 | `<= 1e-11` |
| **G6** AMR accuracy at matched finest `h` | **PASS, by 0.1%** | `L1(rho)` ratio **1.998**; cells **150320** (126080 fine + 24240 coarse) vs **160000** uniform | `<= 2.0` |
| **G6** AMR positivity | PASS | clean | zero violations |
| **G6** AMR energy conservation | **FAIL** | **3.62e-02** | `<= 1e-11` |

**23 PASS, 13 FAIL, 0 WITHHELD of 36 reported points. No band was widened**:
section 3 is byte-identical to the commit that declared it, which is checkable
with `git show <declaration>:examples/bench_sedov_blast/README.md`.

Four of these deserve to be read carefully rather than as a verdict.

**G2b passed, and the declaration predicted it almost exactly.** Section 3
justified the 0.010 band by extrapolating `n = 100`'s 3.9% and 4.8% forward at
the order-0.65 convergence then in hand, giving "1.0%". Measured at `n = 800`:
**0.90%** and **0.93%**. That is the one point in this set where a band was
predicted from a coarse run and the finest run landed inside it — which is the
only reason a pre-declared band is worth anything.

**G1's failure is now diagnosed exactly, and it is a defect in the gate, not in
the solver** — see finding 2. Adding `n = 800` is what settled it: `|dR|`
converges, first-order, to a *non-zero* limit, so G1b's fitted order must go to
0 and did (0.140 over three levels, **0.127** over four).

**G3 is not monotone in `h`.** 0.137% at `n = 400` rises to 0.200% at `n = 800`.
It still passes with 15x of margin, and both are far below the `n = 100` value
of 5.08%, but the sequence is 5.08 / 1.77 / 0.137 / 0.200 and should not be read
as a clean convergence. The gate asks whether a grid-aligned imprint is present
at the percent level, and the answer is no at `n >= 400`; it does not support a
claim about the asymptotic rate of the asymmetry.

**G5 passes, but its band is absolute and the drift is round-off that
accumulates with step count.** Per step the drift is 1.3e-16, 1.3e-16, 4.8e-16,
5.0e-16 at `n = 100/200/400/800` — machine epsilon at every level, which is the
result the gate is for. The *total* grows because the step count grows 3.2x per
level, so an `n = 1600` case would accumulate roughly 1.8e-11 and fail a fixed
1e-11 band on round-off alone. The band as declared is therefore resolution-
dependent in a way section 3 did not notice. It is **not** widened here; it is
recorded as a followup to redeclare it per step.

**G6 passes by a hair and should not be read as a pass for AMR.** 1.998 against
a band of 2.0 is 0.1% of margin on a band section 3 itself calls "loose", and
the same configuration fails G6's conservation half outright and degrades
azimuthal symmetry from 0.137% (uniform) to 7.70%. The accuracy half is inside
the declared band and is recorded as PASS; the configuration as a whole is not
one to use.

### 6.3 The findings worth keeping

**1. `field_amr`'s coarse/fine interface is not conservative here — it loses
3.6% of the total energy.** This is the sharpest result in the set, it is now
measured over the *full* integration, and it is localised, because the matrix
contains the controls that localise it:

| case | mesh | coarse/fine faces | worst energy drift |
|---|---|---|---|
| `hllc_n200` | `UniformMesh`, structured fast flux | none | **-1.4e-13** |
| `ugen_n200` | `UniformMesh`, generic `FvMesh` flux | none | **-1.4e-13** |
| `amr_n400_noref` | `ForestMesh`, `--amr-radius 0` (nothing refined) | none | **-1.4e-13** |
| `hllc_n400` | `UniformMesh` | none | **+1.6e-12** |
| `hllc_n800` | `UniformMesh` | none | **-5.5e-12** |
| `amr_n400` | `ForestMesh`, one level inside `r < 0.85` | yes | **+3.6e-02** |

So it is neither the generic flux path nor the forest mesh per se: a forest with
no refinement conserves to the same 1e-13 as the uniform mesh. It is the
coarse/fine interface. The drift grows monotonically with time — **2.74e-2** at
t = 0.25, **3.24e-2** at 0.50, **3.48e-2** at 0.75, **3.62e-2** at 1.00 — which
is a systematic flux imbalance, not round-off.

`field_amr`'s own module docs claim conservation "by construction" via
one-face-per-fine-sub-interface emission, and its own test
`amr_closed_box_conserves_mass_across_refinement` passes — but that test runs 5
steps on a 1.1x pressure pulse and checks **mass**, not energy, and notes a
"mild coarse/fine interface instability" under longer evolution. A Mach-320
blast run for 3406 steps is the harder question, and it answers it differently.
**Reported as a finding against FIELD, not fixed here** — the substrate rule
puts `field_amr/src` out of bounds for this goal.

**2. The shock-contour radius does not converge — and `n = 800` shows the cause
is the gate's reference value, not the solver.** This is the result the fourth
level bought, and it changes what finding 2 says rather than just adding a point
to it.

G1 compares the **outermost** `rho = 2` crossing against `lambda_thr * r2(t)`
with `lambda_thr = 0.9061178`, the exact solution's own `rho = 2` radius. The
measured relative error at t = 1 is:

| `n` | `h` | `dR/R` (`rho = 2`) | excess over +10.361% | ratio | `dR/R` (`rho = 4`) |
|---|---|---|---|---|---|
| 100 | 0.0240 | +14.708% | 4.347 | — | not resolved |
| 200 | 0.0120 | +13.348% | 2.987 | 1.46 | not resolved |
| 400 | 0.0060 | +12.110% | 1.749 | 1.71 | +2.581% |
| 800 | 0.0030 | +11.327% | 0.966 | 1.81 | +3.094% |

`1/lambda_thr - 1 = +10.361%` is the error you get if the locator converges to
the **shock front** `r2(t)` while being compared against the contour radius
`0.9061 r2(t)`. The measured sequence approaches that number, and the excess
over it halves with `h` — ratios 1.46, 1.71, 1.81, heading to 2, i.e. **first
order**. The same test on the `rho = 4` contour gives `1/0.9692869 - 1 =
+3.169%`, and the two resolved points are +2.581% and +3.094%, approaching it
from below.

The binned profile says the same thing directly. At `n = 800`, `rho` across the
front reads 3.737, 4.298, **4.470**, 2.505, 1.038 at r = 0.725 … 0.765: the peak
sits at **r = 0.745** against an exact `r2 = 0.74999`, within one 0.01-wide bin,
and the post-shock fall is two bins wide. **The front position is right to O(h).**
The reason the `rho = 2` crossing is 11% out is that the outermost-crossing rule
picks the crossing on the *far* side of the peak, which lives at the front, not
at the contour 9.4% inside it.

So the correct reading is: *the solver finds the Sedov shock radius to first
order; G1 as declared subtracts the wrong exact value from it.* The earlier
explanation — "the outer edge of a smeared first-order capture" — was
directionally right at `n = 100`, where the peak is 2.709 and nothing resembling
a front exists, but it is wrong at `n = 800`, where the capture is two cells
wide and the +11.3% is almost entirely the `1/lambda_thr` factor. That earlier
wording is corrected here rather than left standing.

**It is still recorded as a FAIL.** The band and the gate definition were
committed before any production case ran, and redefining G1's reference from
`lambda_thr r2` to `r2` would turn 13 FAILs into PASSes — which is precisely the
move a pre-declared band exists to forbid. The fix belongs in a followup that
declares the corrected gate *before* running it: either locate the front (the
binned-density maximum, or the half-jump crossing on the outer side) and compare
against `r2(t)`, or keep the contour locator and take the **innermost** crossing
that bounds the contour, and in either case keep `rho = 4` as the control. A
corrected G1 should also recover a non-zero G1b order, which this one cannot by
construction.

**3. The deposition radius matters much less than the mesh, and the fixed-radius
comparison is now meaningful.** At `n = 200`, `r_dep = 2h`, `4h`, `8h` give
`L1(rho)` = 1.597e-1, 1.568e-1, 1.434e-1 and `dR/R` = +13.42%, +13.35%,
+13.01%: 11% of spread in `L1(rho)` over a 4x range of `r_dep`, against a 13%
radius bias. The fixed-physical `r_dep = 0.05` case is *bit-identical* to `4h`
at `n = 200`, because at h = 0.012 the discs 0.048 and 0.050 contain the same
cell centroids — so that comparison only starts at `n = 400`, which this run
reclaimed: there `r_dep = 0.05` (fixed) gives `L1(rho)` = **8.979e-2** against
**9.393e-2** for `r_dep = 4h = 0.024`, i.e. the fixed, *larger* source is 4.4%
*better* in `L1` at this resolution while its `dR/R` is essentially unchanged
(+12.02% vs +12.11%). The deposition radius is therefore documented as a
convergence parameter whose sensitivity, measured over a 4x range at `n = 200`
and at two radii at `n = 400`, is small next to the mesh error — but note that
the fixed-radius variant is the one whose finite-source error does **not**
converge away, so its apparent advantage here is not a convergence statement.

**4. Two incidental cross-checks fell out of the matrix.**
`amr_n400_noref` (an unrefined `ForestMesh`, `r_dep = 0.024`) and `rdep2_n200`
(a `UniformMesh` at the same h and the same `r_dep`) agree to every printed digit
on `L1(rho)`, `L1(p)`, `min_rho` and the step count. And `hllc_n400` (structured
fast path, run on **mini-1**) and `ugen_n400` (generic `FvMesh` path, run on
**mini-2**) agree to every printed digit on `L1(rho)` = 9.3928e-02, asymmetry
0.137%, `dR/R` +12.11% and energy drift +1.55e-12. That is independent evidence
both that the generic and structured paths compute the same solution and that the
two Macs reproduce each other.

### 6.4 Provenance of these numbers

Mixed-host, and deliberately recorded as such: **no wall time in the matrix is
comparable across rows, and none of them are performance data.**

- `hllc_n400`, `rdepfix_n400` — `mac-run --host mini-1`
  (`Elizabeths-Mac-Mini`), aarch64-apple-darwin, 2026-12-05, three concurrent
  single-threaded cases in one slot on an otherwise idle 12-core M6.
- `ugen_n400`, `amr_n400`, `muscl_n400` — `mac-run --host mini-2`
  (`Elizabeths-Mac-Mini-2`), aarch64-apple-darwin, same day, same arrangement.
- `hllc_n800` — mini-1 (`Elizabeths-Mac-Mini`), aarch64, 2026-12-05, a single
  case alone on a full M6 core with `--max-secs 3600`: 10875 steps, t = 1.0,
  2300.7 s, `timed_out: false`. `mac-run` tears a remote job down when its local
  stdin closes, which killed this case twice on the previous attempt, so it was
  launched with a detached `nohup` over `ssh` into the same
  `mac-run`-provisioned workdir and build — `mac-run` had done the sync and the
  `cargo build --release` immediately before, and the remote source tree was
  checked file-by-file against the local one. That path does not set
  `MAC_RUN_HOST`, which is why the previous attempt's JSON recorded
  `host: "unknown"`; here it is exported explicitly from the remote `hostname -s`
  so the recorded host is the real one rather than a blank.
- `hllc_n100`, `hllc_n200`, `ugen_n200`, `amr_n400_noref`, `rdep2_n200`,
  `rdep8_n200`, `rdepfix_n200` — unchanged from the earlier run: `qsub -q sim`
  job 6577 on elizabeth-hpc, x86_64/Linux, 13 concurrent cases on a loaded
  32-core box. These completed inside the old cap and were not rerun.

**Rebase, and the reproducibility check that licenses reusing the earlier JSON.**
This branch was rebased onto a `main` that had since gained `crates/cfd_diag`
and a 617-line change to `crates/cfd_solver/src/lib.rs` (the CFL-consistency and
viscous-energy-flux work). The `n = 200` and smaller rows were produced against
the *older* solver, so reusing them had to be justified rather than assumed.
`hllc_n100` was therefore rerun from scratch on the rebased tree: the new JSON is
**byte-identical to the committed one in every field except `wall_seconds` and
`arch`** — same 332 steps, same `L1`, same contour radii, same energy drift to all
12 printed digits. That is a two-way check, because the rerun was on aarch64 and
the committed row on x86_64. `hllc_n800` is itself a second instance of the same
check: it was built and run on the rebased tree, and it lands on the same
`L1(rho)` convergence line as the `n = 100`/`200` rows that were produced on the
older solver — fitted order 0.710 over all four, against 0.658 over the three
pre-rebase levels. The reason is 2's note on `cfl_dt`: this example sets
`fixed_dt` from its own estimate every step, so the solver's CFL change cannot
reach it. The rerun is not committed (`out/` holds one JSON per gated case only).

`sedov_exact.py --check` reports all three reference files unchanged.
`sweep.py` confirms its own Python recomputation agrees with all 13 case JSONs
to 1e-9 relative on `L1`, contour means and asymmetries, and to 2e-12 absolute
on the energy drift (the limit of the JSON's 12-digit printed precision).
Cross-platform note: the `n = 200` x86_64 rows and the `n = 400` aarch64 rows
sit on the same convergence line, and the two Macs agree digit-for-digit with
each other (6.3, finding 4), so no FMA/libm difference is visible at the
printed precision of these metrics.

### 6.5 Plots

| file | contents |
|---|---|
| `plots/profile.png` | radial-binned `rho` and `p` at t = 1 against the exact solution |
| `plots/ladder.png` | `L1` and `\|dR\|` against h, with fitted orders and the 6h band |
| `plots/radius_and_symmetry.png` | contour radius error and azimuthal asymmetry vs time |
| `plots/deposition_and_amr.png` | the deposition-radius study, and AMR on vs off |
