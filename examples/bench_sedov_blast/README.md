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
  `dt`, which is why rebasing this branch onto a `main` carrying a 617-line
  `cfd_solver` change left every number identical to 12 printed digits (6.3,
  finding 5).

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

**The binning uses no `atan2`, on purpose.** 64 is a multiple of 8, so the axes
and the diagonals are sector boundaries, and cells sit exactly on them — 104 of
the 40 000 at `n = 200`, which each record now reports as
`binning.sector_exact_ties`. `atan2` is not required to be correctly rounded,
glibc and Apple libm disagree on its last bit at `atan2(v, v)`, and until
2026-12-05 that last bit decided those cells' sector. An exact `x == y` test
would not have been enough either: `UniformMesh` builds `x` from a scalar
spacing and `y` out of an edge array, so the two coordinates of a nominally
diagonal cell need not be bitwise equal, yet `atan2` rounds onto the boundary
anyway.
Measured: seven cells of `hllc_n200` were binned into sector 8 on x86_64 and
sector 7 on arm64, with the field bit-identical, which moved a reported contour
ray by `4.0e-05` and a front ray by `4.5e-05`. The sector is now found by
folding to an octant with sign tests and one magnitude comparison and then
comparing `min(|x|,|y|)/max(|x|,|y|)` against seven `f64` tangent literals — one
exactly-rounded division and some comparisons, bit-identical on any IEEE-754
target — with the declared convention that a direction exactly on a boundary
takes the sector counter-clockwise of it. Every record states the rule and the
tie counts it was binned under, under `binning`. Full measurement, including why
an exact test on the coordinates is *not* sufficient, in
[`arch_audit/CONTOUR-ARCH-SENSITIVITY-2026-12-05.md`](arch_audit/CONTOUR-ARCH-SENSITIVITY-2026-12-05.md).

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

The first production sweep (2026-12-05) gated G1 on the outermost `rho = 2`
crossing, and G1/G1b recorded **12 FAILs of their 17 points** — the sweep's
13th FAIL was `field_amr`'s conservation, an unrelated defect that is still
failing. The four-level ladder diagnosed why: the outermost crossing of a fixed contour sits at the *outer* edge of the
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
| **G5** | total energy on the reflecting-wall box: `\|E(t) - E(0)\| / E(0)` at every gate time, `E` the naive sequential sum of `rho_e * vol` over owned cells | `<= eps * (0.10 * N_cells + 1.0 * stages * steps(t))`, `eps = 2.220446049250313e-16` | **Re-declared 2026-12-05; the superseded band was an absolute `1e-11`, which a long rung fails on round-off alone (weakness 8, and the derivation in "G5's band is per step and per cell now" below).** Flux differencing on a closed domain is conservative by construction, so the whole residual is float64 round-off, in two channels: the per-step solver update (`stages * steps` state updates, `<= 1 eps` each) and the per-snapshot global reduction (a sequential sum of `N_cells` terms, worst case `(N_cells - 1) eps`). `0.10` is fit from the committed per-level numbers, `1.0` is the textbook per-update bound. |
| **G6** | AMR-on vs AMR-off at matched finest resolution `h = 2.4/400` | AMR `L1_rho` at `t = 1` within 2x of the uniform control's, **and** G4 and G5 still satisfied; cell counts reported either way | The question AMR has to answer is whether the coarse/fine interface costs accuracy or conservation. A 2x accuracy band is loose; G4/G5 are not. |

G1, G2, G3, G4, G5 are gated on the uniform ladder. G6 compares
`--mesh amr --n 400` (base `200^2`, one static level inside `r < 0.85`) against
`--mesh uniform-generic --n 400`, which runs the *same* generic `FvMesh` flux
path on a uniform mesh, so the only difference is the mesh.

**Reported, not gated:** the superseded `rho = 2` contour radius (printed as
`G1*`/`G1b*` with the verdict it would have carried, `RECORDED`, outside the
PASS/FAIL count); the superseded absolute `1e-11` energy band (printed as
`G5*`/`G6*` the same way); the compensated-reduction energy drift (printed as
`G5*`/`G6*` `RECORDED(info)`); the `rho = 4` contour; MUSCL–minmod + RK3 at
`n = 400`; the deposition-radius study; the `L1` over the full `[0, 1.2]`
window; the azimuthal asymmetry of the new front locator.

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

### G5's band is per step and per cell now, and what the committed numbers said

**Declared 2026-12-05, in the commit that precedes the rerun, and not moved
afterwards.** The superseded band was an absolute `1e-11` on `|E(t)-E(0)|/E(0)`
at every gate time. It is recorded in full in weakness 8 together with why it
was wrong; in one line, it is resolution-dependent in a way section 3 did not
notice, so a rung long enough would fail it on round-off alone and the gate
would stop measuring conservation. The first sweep already showed that: at
`n = 1600` the drift reaches `~2e-11` while the per-step round-off is still
machine epsilon.

**The form.**

```
|E(t) - E(0)| / E(0)  <=  eps * ( K_N * N_cells  +  K_s * stages * steps(t) )

eps     = 2.220446049250313e-16   (f64 DBL_EPSILON)
stages  = 1 (forward Euler, --flux hllc1) or 3 (RK3, --flux muscl_hllc_rk3)
steps(t)= completed time steps at the gate time, from the case JSON
K_N     = 0.10        fit, below
K_s     = 1.0         bound, below
```

Two round-off channels, added rather than one chosen, because both are
physically present:

* **the update channel**, `K_s * stages * steps(t)`. Each state update rounds
  the conserved energy of each cell at a relative `eps`; the worst case over a
  run is that those roundings add coherently, giving one `eps` of relative drift
  per state update, and there is one state update per RK stage. `K_s = 1.0` is
  that worst case. It is **not** fit, because the committed numbers cannot
  identify it (see below) — they bound it as consistent with zero.
* **the reduction channel**, `K_N * N_cells`. `E(t)` is a naive sequential sum
  over owned cells (`main.rs`, `scan`). The error of such a sum is
  `sum_k |S_k| eps` over the running partial sums, i.e. worst case
  `(N_cells - 1) eps` relative and random-sign RMS `~ sqrt(N_cells/3) eps`.
  This channel does not depend on `dt` at all.

**What the committed per-level numbers actually say, and why the followup's
suggested `K*eps*stages*steps*sqrt(N_cells)` was not used.** The followup
(`followups.txt`, "cfd-efvm-sedov-g5-band-per-step") described the measured
drift as "round-off accumulating with step count". The committed JSONs do not
support that, and the controls that show it were already in the matrix:

| cases at the same `N_cells` | steps | `\|drift\|` at `t = 1` |
|---|---|---|
| `rdep8_n200` | 681 | 1.5617e-13 |
| `hllc_n200` / `ugen_n200` / `rdepfix_n200` | 1039 | 1.3995e-13 / 1.4013e-13 / 1.3995e-13 |
| `rdep2_n200` / `amr_n400_noref` | 1701 | 1.4013e-13 / 1.4013e-13 |
| `rdepfix_n400` | 2088 | 1.5386e-12 |
| `hllc_n400` / `ugen_n400` | 3340 | 1.5528e-12 / 1.5526e-12 |

At `N_cells = 40000` the step count varies **2.5x** (681 to 1701) and the drift
varies **11%**. At `N_cells = 160000` it varies 1.6x (2088 to 3340) and the
drift varies **0.9%**. **At fixed mesh the drift is step-count independent.**
What it does scale with is cell count — `4.225e-14 / 1.3995e-13 / 1.5528e-12 /
5.4546e-12` for `N_cells = 1e4 / 4e4 / 1.6e5 / 6.4e5` — and the fits over the
four-level ladder separate cleanly:

| candidate | `n = 100` | `n = 200` | `n = 400` | `n = 800` | verdict |
|---|---|---|---|---|---|
| `drift / (eps * N_cells)` | 0.01903 | 0.01576 | 0.04371 | 0.03838 | **2.8x scatter, no trend — this is the law** |
| `drift / (eps * sqrt(N_cells))` | 1.903 | 3.151 | 17.48 | 30.71 | 16x, monotone rising — `sqrt(N)` is excluded |
| `drift / (eps * stages * steps)` | 0.5732 | 0.6066 | 2.0938 | 2.2589 | 3.9x, rising; and falsified by the fixed-`N` controls above |
| `drift / (eps * stages * steps * sqrt(N_cells))` | 5.73e-3 | 3.03e-3 | 5.23e-3 | 2.82e-3 | 2.0x scatter, but it is the product of two wrong factors |

So the dominant channel here is the **reduction**, not the update, which is also
consistent with the drift being smooth and monotone in `t` within every run and
independent of `dt` across runs. `K_N` is fit as an envelope over the four
committed levels: the worst is `0.04371` (`n = 400`), and the band takes
**`K_N = 0.10`**, a factor **2.3** above it — the same order as the 2.8x scatter
the four levels themselves show, and no more.

**What this band is worth, stated before the run.** Against the *committed*
numbers it would give these margins (band / measured at `t = 1`), and this is
the prediction the rerun tests:

| case | `N_cells` | steps | band | committed measured | margin |
|---|---|---|---|---|---|
| `hllc_n100` | 10000 | 332 | 2.958e-13 | 4.225e-14 | **7.00x** |
| `hllc_n200` | 40000 | 1039 | 1.119e-12 | 1.3995e-13 | **7.99x** |
| `hllc_n400` | 160000 | 3340 | 4.294e-12 | 1.5528e-12 | **2.77x** |
| `hllc_n800` | 640000 | 10875 | 1.663e-11 | 5.4546e-12 | **3.05x** |
| `amr_n400` | 150320 | 3406 | 4.094e-12 | 3.6152e-02 | **8.8e-9x — FAILs by 10 orders** |

The margin **falls** from 8.0x on the coarse pair to 2.8x on the fine pair.
Be precise about why: it is not that the model predicts a shrinking margin —
with `K_N` held at a constant the band is exactly proportional to the law, so a
constant coefficient would give a constant margin. It shrinks because the
*measured* coefficient is not constant: it rises 2.8x between `n = 200` and
`n = 400` and the band does not follow it. That is the gate keeping teeth where
the run is longest, and it is also the honest statement of the fit's weakness
(weakness 8). At `n = 1600` the band would be `6.46e-11` against a projected
`2.2e-11` at the `n = 800` coefficient — a 3x margin, where the superseded
`1e-11` band FAILs — but if the coefficient keeps rising at the rate the
`n = 200 -> 400` step shows, `n = 1600` would **fail this band too**, and that
failure would be informative rather than an artefact.

**One control added to the binary for this re-declaration, reported not gated.**
`scan` now accumulates the same energy terms, in the same order, a second time
with **Neumaier compensated summation**, and each case JSON carries
`energy_2d_comp` and `energy_drift_comp` beside the naive pair. The naive
accumulator is untouched, so the gated quantity is defined exactly as before.
If the diagnosis above is right, `|energy_drift_comp|` must be far smaller than
`|energy_drift|` and must *not* scale with `N_cells`; if it is wrong, the two
will agree and the reduction channel will have to be dropped from the band.
This is the control that tells the two channels apart, and it is declared here
before the run rather than invoked afterwards to explain a result. Each JSON
also now carries `steps` per snapshot (the band is per step, so it needs the
step count at every gate time) and `rk_stages`.

**The same control on the other conserved total, added for the fourth sweep.**
`scan`'s **mass** reduction now runs a Neumaier accumulator beside its naive one
as well, and each JSON carries `mass_2d_comp` / `mass_drift_comp` beside the
naive pair, with the mass totals printed to 17 digits so they round-trip and
`sweep.py` can cross-check them bit-for-bit. **No band is declared on mass and
none is moved by this**: mass has never been gated here, so this is a pure
addition to what is reported. **G5's gated quantity is still the naive
sequential sum of `rho_e * vol`**, byte for byte as declared above, and
re-declaring it on the compensated total is the named follow-on
(`cfd-efvm-sedov-g5-on-compensated-reduction`, estimated in 6.0) rather than
something this change does — changing the gated quantity needs its own
declare-then-run pair, exactly as changing a band does.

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
   Measured corroboration that its residual is the *diagnostic* and not the
   capture: MUSCL + RK3 cuts `L1(rho)` by 34% and leaves the front error at
   `0.568 h` against first order's `0.550 h` (6.3, finding 3). Second order
   would have halved a capture-width error.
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
7. **`field_amr` refinement is static and isotropic, and the configuration
   that exposed the ghost-band defect is still the one gated.** The one FAIL in
   this matrix is fixed on an unmerged FIELD branch, measured in 6.0; until that
   lands on FIELD `main`, every `amr_n400` number here has a known expiry date
   and `cfd-efvm-sedov-amr-n400-restale` stays open.
   Separately, the refinement itself has no dynamic
   regridding, so the refined region must contain the shock for the whole run
   (hence `r < 0.85`, covering the entire swept disc) and the saving is only the
   corners of the square. It also splits `2x2x2`, so in this quasi-2-D set-up a
   refined base cell becomes **two** `z` layers of four in-plane cells; the
   in-plane and total cell counts are both reported, and only the in-plane one
   reflects what a 2-D forest would cost.
8. **G5's band was absolute and resolution-dependent; it has been re-declared,
   and the new band has its own weaknesses.** This entry keeps both.

   **The superseded band: `|E(t)-E(0)|/E(0) <= 1e-11`, one constant for every
   case, declared 2026-12-05 before the first sweep.** Its stated justification
   was "float64 rounding, `~1e-16` per step over `O(10^4)` steps plus the
   reduction". **Why it was wrong:** it put a *resolution-independent* number on
   a quantity that grows with resolution. The measured totals are
   4.2e-14 / 1.4e-13 / 1.6e-12 / 5.5e-12 at `n = 100/200/400/800` — a 129x rise
   over the ladder while the band stayed fixed — so the margin fell from 240x to
   1.8x in four levels, and the first sweep's own numbers showed an `n = 1600`
   case reaching `~2e-11` and **failing on round-off alone**, with nothing wrong
   with the solver. A gate that a longer run fails for being longer is not
   measuring conservation. It passed at all four levels on both sweeps
   (4 PASS per sweep) and it FAILed `amr_n400` (3.6e-2); none of those verdicts
   is withdrawn, and `sweep.py` still prints the superseded band's verdict for
   every case G5 and G6 gate — the four ladder rungs and `amr_n400` — as
   `G5*`/`G6*`, RECORDED and outside the PASS/FAIL count. It is not printed for
   the eight cases G5 never gated (`ugen_*`, `muscl_n400`, `rdep*`,
   `amr_n400_noref`), which is unchanged: those are reported, not gated.

   **The replacement**, `eps * (0.10 * N_cells + 1.0 * stages * steps(t))`, is
   derived in section 3 and was committed and pushed before any case was rerun.
   Its own weaknesses:

   a. **The fitted coefficient is not constant, and four levels cannot say what
      it is.** `drift / (eps * N_cells)` measures 0.019 / 0.016 / 0.044 / 0.038
      — a 2.8x scatter with a step between `n = 200` and `n = 400` that is not
      explained. `K_N = 0.10` is an envelope 2.3x above the worst of the four,
      not a converged constant. If the coefficient keeps rising, `n = 1600`
      fails this band too.
   b. **The band is dominated by the channel the gate is *least* interested
      in.** At every level 75–85% of the band comes from the reduction term,
      because the measured drift is reduction round-off (section 3). So G5 as
      re-declared is mostly a bound on the *diagnostic's* summation error, and
      only secondarily on the solver's conservation. The solver's own
      conservation is bounded only to the extent that it sits underneath the
      reduction noise — which is exactly what `energy_drift_comp` is now
      reported to show. **Making the reduction compensated and re-declaring G5
      on that would let the gate measure the solver directly; that is a
      followup, not done here**, because it changes the gated quantity rather
      than its band.

      **Measured for the fourth sweep, and it is worse than this entry said.**
      Both reductions are now compensated as controls, and the instrument's own
      error at `t = 0` corresponds to `K_N` = 0.0526 / 0.0527 / **0.1170** /
      **0.1009** over the ladder (6.0, finding 2) — i.e. at `n = 400` and
      `n = 800` the reduction channel alone *exceeds* the `K_N = 0.10` the band
      grants for it, while the solver's own contribution is 0 to 1 `ulp`. The
      band still passes, because it was fitted to the drift and gates the drift;
      but the statement "75-85% of the band is the reduction" understates it.
      The follow-on is named in section 3 and estimated in 6.0.
   c. **`K_s = 1.0` is a bound, not a measurement.** The committed numbers
      cannot identify the update channel at all: at fixed `N_cells` a 2.5x
      change in step count moves the drift by 11%, so the data is consistent
      with `K_s = 0`. Writing `K_s = 1.0` means the band grants one `eps` per
      state update whether or not the solver uses it. That term is 15–25% of
      the band, so it does not dominate, but it is unverified and a scheme that
      really did leak one `eps` per update would pass.
   d. **It is still a single-rank, single-platform fit.** Every number is from
      `Elizabeths-Mac-Mini-2`, aarch64. Summation round-off depends on
      accumulation order, so the coefficient is specific to this cell ordering
      and would have to be refit under MPI (weakness 6) or on x86_64.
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
    --max-secs 3600 --out examples/bench_sedov_blast/out/hllc_n400.json

# the whole matrix on the Macs, several concurrent mac-run jobs
python3 examples/bench_sedov_blast/sweep.py --print-commands

# gate and plot, from committed JSON only
$BENCH_PYTHON examples/bench_sedov_blast/sweep.py
```

**Sizing the cap.** `sweep.py --print-commands` emits `--max-secs 3600` for
every case, from one constant. That is sized on `hllc_n800`, which needs
**10875 steps**: steps grow **3.2x per refinement, not 2x** (332, 1039, 3340,
10875 at `n = 100, 200, 400, 800`), because `r_dep = 4h` concentrates the
deposition as the mesh refines, so `p_dep` rises 4x per level and `dt` falls
faster than `h`. Two earlier attempts at this sweep lost cases to caps of 600 s
and 2400 s sized on the 2x a 2-D explicit scheme would normally obey; see 6.1.
A cap that is generous for the short cases costs nothing, because a case that
finishes early simply exits, and every JSON records its own `timed_out`.

`sweep.py` **never runs a simulation**. It reads the committed JSON under `out/`
and the committed exact solution under `reference/`, recomputes every metric in
Python with its own implementation (it does not trust the Rust arithmetic),
applies the bands above, and regenerates `plots/`. Any disagreement with the
JSON's own numbers is a hard error.

---

## 6. Results — 2026-12-05, fourth production sweep

**OVERALL: FAIL. All 13 cases of the declared matrix complete, nothing WITHHELD
from it; the `n = 1600` rung the re-derivation motivates is WITHHELD for wall
clock and is a followup (see below).** 35 PASS, 1 FAIL,
0 WITHHELD of 36 gated points, plus 32 further points RECORDED (17 from the
superseded contour locator, 15 from the superseded absolute energy band and the
compensated-reduction control on both conserved totals) and excluded from the
count.

**The fourth sweep changed no band and no verdict.** It reran all 13 cases to
answer the two stale-number findings raised against this benchmark — 6.0 below —
and every gated number came back bit-identical to the third sweep's. The ledger
above is the third sweep's ledger, re-measured.

**No band was widened; two were tightened and one was re-derived.** G1 and G1b
moved before the *second* sweep: `3h` in place of `6h`, and a minimum fitted
order of `0.7` in place of `0.5`, both *stricter*. **G5 is re-derived for this
third sweep** — from an absolute `1e-11` to
`eps * (0.10 * N_cells + 1.0 * stages * steps(t))` (section 3). Calling that a
widening or a tightening would both be wrong: at `n = 100` the new band is
**34x tighter** (2.96e-13 against 1e-11) and at `n = 800` it is 1.7x looser, and
the point of the change is that the old band could not be either, because it did
not depend on the run. Every one of those re-declarations was committed and
pushed **before any case was rerun**, and every superseded band — with the FAILs
it recorded — is still computed and printed by `sweep.py` as `G1*`/`G1b*`/`G5*`.

**The G5 re-declaration predicted its own result and was not moved afterwards.**
Section 3 wrote down, before the run, the margins this band would give against
the *committed* numbers: 7.00x / 7.99x / 2.77x / 3.05x at `n = 100/200/400/800`.
Measured on the rerun: **7.00x / 7.99x / 2.77x / 3.05x**. The drift reproduced
to all printed digits, so the instrumentation added for the re-declaration did
not perturb the gated quantity.

**The one FAIL left is neither this benchmark's nor this solver's.**
`field_amr`'s coarse/fine interface loses 3.6e-2 of the total energy, where
every unrefined mesh in the matrix — structured, generic, and an unrefined
forest — loses 1e-13 to 1e-12 (6.3, finding 1). It is reported as a finding
against FIELD, not fixed, because `field_amr/src` is out of bounds for this goal.

### 6.0 Fourth sweep, 2026-12-05: the two stale-number findings this benchmark's own workers left against it

Two findings were raised against this benchmark by goals that could see the
problem but were not allowed to touch this directory. Both are answered here,
with the measurement each one asked for, and **neither answer re-baselines
anything silently**: every digit that moved is listed below.

**What changed in the binary, and what did not.** `scan`'s **mass** reduction
now runs a Neumaier compensated accumulator beside its naive one, exactly as the
energy reduction has since the third sweep, and the mass totals are printed to
17 significant digits instead of 13 so the drift round-trips and `sweep.py` can
cross-check it bit-for-bit. The two naive accumulators — the ones G5 reads and
the ones every band in section 3 was declared against — are **untouched**, and
the two compensated sums are now one shared `Neumaier` type instead of a
hand-inlined copy, which is bit-identical arithmetic in the same order.
**G5 is not re-declared on the compensated total in this change**: that changes
the gated quantity rather than its band, so it needs its own declare-then-run
commit pair, and it is recorded below as the named follow-on.

**The reproduction, and the complete list of moved digits.** All 13 cases were
rerun on today's base (`dev_field_efvm` `b502219`, FIELD pinned at `8732e02` and
GRASS at `becbc61` by `Cargo.lock`), one build, one host. Across all 13 JSONs the
fields that moved are **exactly these, and nothing else**:

| what moved | how many fields | worst relative move | why |
|---|---|---|---|
| `mass_2d_initial`, `snapshots.N.mass_2d`, `snapshots.N.mass_drift` | 13 + 52 + 52 | **4.1e-13** | printed to 17 digits now, not 13 — the *value* did not change, the print did |
| `wall_seconds` | 13 | — | not performance data (6.4) |

That list is checkable without trusting this paragraph: the superseded JSONs are
the parent of the commit that carries these, so
`git show <this-commit>^:examples/bench_sedov_blast/out/<case>.json` against the
working copy reproduces it case by case.

Everything else is **bit-identical to the committed JSON**: every `energy_drift`,
every `energy_drift_comp`, every `steps`, every `L1`, every front and contour
radius, every asymmetry, every `min_rho`. So the gated ledger is unchanged at
**35 PASS, 1 FAIL, 0 WITHHELD of 36**, and the five new `RECORDED(info)`
mass-control rows — the four gated ladder rungs and `amr_n400`, which are
exactly the cases `G5*`/`G6*` is printed for — are the only additions to the
printed output, taking the RECORDED count from 27 to 32.

#### Finding 2, `cfd-efvm-sedov-compensated-reductions`: CONFIRMED, on both conserved totals

The finding's hypothesis was that the gate is gating its own summation, because
the naive reduction's error at `n = 400` was measured at `-4.2e-12` relative
while the drift G5 reports there is `1.4e-12`. **Confirmed, and now measured on
the other conserved total as well.** The naive reduction's own error is taken at
`t = 0`, before the solver has taken a single step, as the difference between
the naive and compensated sums of the *same* terms in the *same* order:

| case | cells | steps | naive energy sum error at `t = 0` | naive mass sum error at `t = 0` | `dE` at `t = 1`, naive | `dE` compensated | `dM` at `t = 1`, naive | `dM` compensated |
|---|---|---|---|---|---|---|---|---|
| `hllc_n100` | 10000 | 332 | -1.17e-13 | -1.38e-13 | +4.225e-14 | **0** | +5.829e-14 | **0** |
| `hllc_n200` | 40000 | 1039 | +4.68e-13 | +1.13e-13 | -1.399e-13 | **0** | +1.156e-13 | **0** |
| `hllc_n400` | 160000 | 3340 | **-4.156e-12** | +1.264e-12 | +1.553e-12 | **0** | -1.184e-12 | **0** |
| `hllc_n800` | 640000 | 10875 | **+1.434e-11** | **-8.957e-12** | -5.455e-12 | **0** | +3.714e-12 | **0** (1 ulp at `t = 0.75/1.00`) |
| `ugen_n200` | 40000 | 1039 | +4.68e-13 | +1.13e-13 | -1.401e-13 | **0** | +1.158e-13 | **0** |
| `ugen_n400` | 160000 | 3340 | -4.156e-12 | +1.264e-12 | +1.553e-12 | **0** (1 ulp at `t = 0.25`) | -1.184e-12 | **0** |
| `rdep2_n200` | 40000 | 1701 | +4.66e-13 | +1.13e-13 | -1.401e-13 | **0** | +1.326e-13 | **0** |
| `rdep8_n200` | 40000 | 681 | +4.79e-13 | +1.13e-13 | -1.562e-13 | **0** | +1.110e-13 | **0** |
| `rdepfix_n200` | 40000 | 1039 | +4.68e-13 | +1.13e-13 | -1.399e-13 | **0** | +1.156e-13 | **0** |
| `rdepfix_n400` | 160000 | 2088 | -4.151e-12 | +1.264e-12 | +1.539e-12 | **0** (1 ulp at 3 of 4 times) | -1.159e-12 | **0** |
| `amr_n400_noref` | 40000 | 1701 | +4.66e-13 | +1.13e-13 | -1.401e-13 | **0** | +1.317e-13 | **0** |
| `muscl_n400` (RK3) | 160000 | 4525 | -4.156e-12 | +1.264e-12 | +1.247e-12 | **-2.681e-13** | -1.191e-12 | **-4.410e-14** |
| `amr_n400` (refined) | 150320 | 3406 | -1.372e-12 | -2.015e-12 | +3.6152e-02 | **+3.6152e-02** | +7.0815e-03 | **+7.0815e-03** |

Three statements come out of that table, and the first is the finding's own:

1. **At `n = 400` and `n = 800` the instrument's error is larger than the
   residual it reports.** The naive energy sum is wrong by `-4.156e-12` at
   `t = 0` at 160000 cells, where the drift G5 scores is `+1.553e-12`; the naive
   mass sum is wrong by `+1.264e-12` against a reported mass drift of
   `-1.184e-12`. G5 still passes at a 2.77x margin, and that verdict stands,
   but what it is bounding there is mostly the reduction, not the solver. The
   finding was right. **And it can now be stated as a coefficient rather than
   as an anecdote**, because the band's cell term has one: dividing the `t = 0`
   reduction error by `eps * N_cells` gives the `K_N` the reduction channel
   actually needs, against the `K_N = 0.10` the band grants —

   | | `n = 100` | `n = 200` | `n = 400` | `n = 800` |
   |---|---|---|---|---|
   | `K_N` from the energy reduction's own `t = 0` error | 0.0526 | 0.0527 | **0.1170** | **0.1009** |
   | `K_N` from the mass reduction's own `t = 0` error | 0.0619 | 0.0127 | 0.0356 | 0.0630 |
   | `K_N` fitted from the drift at `t = 1` (what section 3 used) | 0.0190 | 0.0158 | 0.0437 | 0.0384 |

   The energy reduction's own coefficient **exceeds the band's `K_N = 0.10` at
   both of the top two levels**. The band is not wrong — it was fitted to the
   *drift*, which is what it gates, and it still passes there with 2.77x and
   3.05x of margin — but it is no longer arguable what the cell term is bounding: it is
   bounding the instrument, with the solver's own contribution (0 to 1 `ulp`,
   point 2) nowhere in it.
2. **On the compensated reduction, every first-order case conserves *both*
   totals to within one `ulp` of the total, and most of them bit-exactly.** All
   eleven first-order cases — the structured flux path, the generic `FvMesh`
   flux path, an unrefined forest, three deposition variants, 332 to 10875 steps
   — return compensated energy and compensated mass totals that are
   **bit-identical to their initial value** at every gate time, with exactly six
   exceptions in 88 values, each of which is **one `ulp`**: energy at
   `ugen_n400` `t = 0.25` and `rdepfix_n400` `t = 0.25/0.50/0.75`
   (`-1.783e-16` relative, one `ulp` of `E(0) = 0.3114`), and mass at
   `hllc_n800` `t = 0.75/1.00` (`-1.542e-16` relative, one `ulp` of
   `M(0) = 5.76`). Eight of the eleven cases are bit-exact in both totals at all
   four times. So first-order flux differencing on this closed box conserves
   mass and energy to at or below half an `ulp` of the total over the whole
   integration, and the `4.2e-14` to `5.5e-12` that G5 reports is round-off in
   the diagnostic's own sum.
3. **The one second-order case has a real residual, and the two channels behave
   differently.** `muscl_n400`'s compensated energy drift is -8.379e-14 /
   -1.494e-13 / -2.098e-13 / -2.681e-13 over 1409 / 2518 / 3546 / 4525 steps —
   **0.0893 / 0.0891 / 0.0888 / 0.0890 `eps` per RK stage**, constant to 0.6%,
   which is the per-update channel `K_s` bounds and the measurement the follow-on
   band needs. Its compensated *mass* drift is -3.855e-15 / -1.295e-14 /
   -2.652e-14 / -4.410e-14 over the same steps, i.e. **0.0041 / 0.0077 / 0.0112
   / 0.0146 `eps` per RK stage — not constant**: it grows roughly as `steps^2`,
   so the mass channel is *not* a fixed leak per update and a per-step band
   fitted on the energy channel would not transfer to it. Both are far below one
   `eps` per update.

**Not confirmed, and worth saying:** the hypothesis does **not** explain
`amr_n400`. Its drift is identical to 10 digits on the compensated reduction, in
energy *and* in mass, which is the cleanest statement available that it is a
real flux imbalance (finding 1).

**The named follow-on, estimated but deliberately not declared here.**
`cfd-efvm-sedov-g5-on-compensated-reduction`: re-declare G5 on the compensated
total so the gate measures the solver instead of the diagnostic. From the
numbers above, such a band would be about `1 ulp` of `E(0)` (`1.8e-16` relative,
to cover the four single-`ulp` values) plus `0.089 eps * stages * steps(t)` from
the measured per-stage channel — roughly `1e4` times tighter than the band this
sweep gates on, and it would still have caught `amr_n400` by ten orders. It
changes the gated quantity, so it needs its own declare-then-run pair; this
change does not touch G5.

#### Finding 1, `cfd-efvm-sedov-amr-n400-restale`: the premise is about an unmerged FIELD branch, and the fix moves every `amr_n400` number

The finding says the committed `amr_n400` numbers "predate the ghost-aliasing
fix", that the pre-fix run "took wave speeds partly from aliased ghosts", and
that the step count moves **3406 → 3340**. Two separate things are true:

**On today's base the committed numbers are not stale.** `amr_n400` and
`amr_n400_noref` were rerun on the tree described above and came back with
`steps = 3406` and `energy_drift = +3.615167916e-02`, **bit-identical to the
committed JSON in every field except the mass print**. The fix is FIELD commit
`fdbfbe7` ("field_amr: mirror refinement into the ghost band, and gate it") on
the branch `auto/cfd-field-amr-coarse-fine-energy-conservation`, which is **not
in FIELD's `main`** (`2d9e56c` at the time of writing) and therefore not in any
tree this repo can build from its own `Cargo.lock`. So nothing committed here is
wrong *for the base it was measured on*; what the finding really says is that
these numbers have a known expiry date.

**The fix's effect was measured in isolation, one FIELD commit apart.** Because
"the step count moves to 3340" is a prediction about a number this benchmark
owns, it was measured rather than taken on trust: the same binary was built
twice against a read-only clone of FIELD at `fdbfbe7^` (`73bb9ab`) and at
`fdbfbe7`, with nothing else changed, and the two AMR cases run on
`Elizabeths-Mac-Mini` (mini-1). The pre-fix arm reproduces the committed numbers
exactly, which is what licenses the comparison:

| `amr_n400` at `t = 1` | pre-fix (`73bb9ab`) | post-fix (`fdbfbe7`) | |
|---|---|---|---|
| completed steps | **3406** | **3340** | the finding's prediction, confirmed; and 3340 is exactly the uniform `n = 400` step count |
| energy drift, naive | +3.615168e-02 | **+1.358e-12** | 10 orders; now inside the G5 band at a **3.00x** margin |
| energy drift, compensated | +3.615168e-02 | **0 exactly** | the leak is gone, not merely smaller |
| mass drift, naive | +7.081506e-03 | **+1.945e-12** | the mass half of the same wall leak |
| mass drift, compensated | +7.081506e-03 | **0 exactly** | |
| `L1(rho)` | 1.876757031447e-01 | **9.392776209308e-02** | bit-identical, all 13 digits, to `hllc_n400` and `ugen_n400` |
| `L1(p)` | 3.710809641296e-03 | 1.965080797782e-03 | also bit-identical to the uniform control |
| `R_front` (gated locator) | 0.7263365604235 | 0.7206252710904 | +1.256% → **+0.460%**, i.e. 1.502 h → **0.550 h**, which is the uniform control's own 0.550 h to 7 digits |
| front asymmetry | 5.223% | **0.243%** | |
| `rho = 2` contour mean | 0.76782561 | 0.76188260 | |
| contour asymmetry | 7.704% | **0.137%** | 0.1372903672043 against the uniform control's 0.1372903672043 — bit-identical |
| `min_rho` | 5.223501e-03 | 5.197552e-03 | positivity clean either way |
| `amr_n400_noref` | — | **bit-identical across the fix** | the control: with nothing refined there is no refinement to mirror, so the fix cannot touch it |

So **every committed `amr_n400` number moves when that FIELD commit lands** —
the twelve tabulated above, and with them every per-sector ray, every radial bin
and every earlier gate time behind them — and the direction is that each one
becomes the uniform control's answer. The G6 verdict changes shape entirely: its accuracy half stops
passing "by 0.1%" against a 2.0 band (ratio 1.998) and instead returns an `L1`
ratio of **1.000**, its conservation half stops failing, and the symmetry and
front-position degradations recorded in 6.3 finding 1 disappear. These numbers
are **reported, not published**: the committed JSONs under `out/` are the
today's-base run, because they have to be reproducible from this repo's own
pinned FIELD. The four raw arm JSONs are kept, segregated, in
`out_field_amr_ghost_fix/` with a README saying what they are; `sweep.py` globs
`out/*.json` and never reads them. `cfd-efvm-sedov-amr-n400-restale` therefore stays **open**, and
the re-run plus the G6 re-gate are a followup for whoever lands that FIELD
commit on `main`.


### 6.1 What was rerun, and why all of it was

**Every sweep since the second has rerun all 13 cases, for one reason: each
changed the binary.** The fourth sweep's reason and its result are in 6.0 — the
mass reduction gained a compensated control and 17-digit totals, and every gated
number came back bit-identical. The third sweep's reason, below, was the same in
kind.

**The third sweep reran all 13 cases, for the same reason the second one
did: the re-declaration changed the binary.** G5's band is per step, so it needs
the step count at *every* gate time, and no committed JSON carried one; the
compensated-reduction control and `rk_stages` are new fields too, and the
conserved totals are now printed to 17 digits instead of 13. None of those
touch the naive accumulator the gate reads, and the rerun confirms it: **every
case returned the same `energy_drift` as its committed JSON**, and the same
`steps`, `L1`, front radii and asymmetries. Only `wall_seconds` moved.

| attempt | what it was | outcome |
|---|---|---|
| 5 | all 13 cases on the re-derived G5 band, two concurrent drivers on mini-2 | all 13 at `t = 1.0`, `timed_out: false`; every pre-declared margin reproduced |
| **6, this run** | **all 13 cases with the mass reduction compensated too**, four concurrent streams on mini-2 | **all 13 at `t = 1.0`, `timed_out: false`**; every gated number bit-identical to attempt 5 (6.0) |

The second sweep's history, below, is unchanged.

Twelve of the first sweep's 13 FAILs were **one defect in the measurement**,
which the fourth level of the ladder diagnosed (the 13th was `field_amr`'s
conservation, an unrelated defect that is still failing): the gated locator was the outermost
`rho = 2` crossing, which converges to the shock front, compared against the
exact `rho = 2` contour radius `9.4%` inside it, so its error converged to
`1/0.9061178 - 1 = +10.361%` and not to zero. Correcting a measurement means
changing the binary, so **every one of the 13 cases was rerun**, not only the
ladder: `front_mw` is a new per-sector block in each case JSON and no committed
JSON had it.

| attempt | what it was | outcome |
|---|---|---|
| 1 | 600 s cap, `qsub` fallback on a loaded 32-core box (both Macs saturated) | 6 of 13 cases capped short |
| 2 | Macs, 600–2400 s caps, three cases per `mac-run` slot | 5 of the 6 reclaimed; `hllc_n800` capped at `t = 0.9086` |
| 3 | `hllc_n800` alone on an idle M6 core, `--max-secs 3600` | 4-level ladder complete; **this is what diagnosed G1** |
| **4, this run** | **all 13 cases on the corrected locator**, 6 concurrent on mini-2, `--max-secs 3600` each | **all 13 at `t = 1.0`, `timed_out: false`** |

**`hllc_n800` was not a missing rung by the time this run started.** The goal
this run was given expected to add it; attempt 3 had already landed it
(10875 steps, `t = 1.0`, 2300.7 s) and G2b — which is defined only at
`n = 800` — already had its first number from that attempt. What this run adds
at `n = 800` is the same case measured with the corrected locator, and it is
the fourth point of G1b's fit, which attempt 3 could not supply because the old
locator's error does not converge.

**Sizing the cap.** Steps grow superlinearly with `n` — 332, 1039, 3340, 10875
at `n = 100, 200, 400, 800`, i.e. **3.2x per refinement, not 2x** — because
`r_dep = 4h` concentrates the deposition as the mesh refines, so `p_dep` rises
4x per level and `dt` falls faster than `h`. Sizing a cap from the 2x a 2-D
explicit scheme would normally obey under-provisions it by about 60% per level,
which is how attempts 1 and 2 lost cases. The 3600 s cap this run used for every
case left 1284 s (36%) of margin on the longest one, and `sweep.py
--print-commands` now emits that cap rather than the 900 s it used to.

### 6.2 Measured, gate by gate

| gate | verdict | measured | band |
|---|---|---|---|
| **G1** mass-weighted front radius, `n = 100` | **4 PASS** | `\|dR_front\|` = 0.01323 / 0.01528 / 0.01460 / 0.01406 = **0.55 / 0.64 / 0.61 / 0.59 h** at t = 0.25/0.50/0.75/1.00; 64/64 sectors at every time | `<= 3h = 0.0720`, 64/64 |
| **G1** `n = 200` | **4 PASS** | 0.00703 / 0.00717 / 0.00721 / 0.00705 = **0.59 / 0.60 / 0.60 / 0.59 h** | `<= 3h = 0.0360`, 64/64 |
| **G1** `n = 400` | **4 PASS** | 0.00352 / 0.00352 / 0.00342 / 0.00330 = **0.59 / 0.59 / 0.57 / 0.55 h** | `<= 3h = 0.0180`, 64/64 |
| **G1** `n = 800` | **4 PASS** | 0.00165 / 0.00160 / 0.00156 / 0.00152 = **0.55 / 0.53 / 0.52 / 0.51 h** | `<= 3h = 0.0090`, 64/64 |
| **G1b** convergence of that error | **PASS** | fitted order **1.071** over four levels | `>= 0.7` |
| **G2** fitted order of `L1(rho)`, `L1(p)` at t = 1 | PASS (4 points) | **0.710**, **0.788** | `>= 0.5` |
| **G2b** finest-level normalised `L1` | PASS | `L1_rho/rho2` = **0.00896**, `L1_p/P2` = **0.00928** at `n = 800` | `<= 0.010` both |
| **G3** azimuthal asymmetry at t = 1 | PASS | **5.082%** / **1.766%** / **0.137%** / **0.200%** at `n = 100/200/400/800`, all 64 sectors | `<= 10.595%` / `<= 5.297%` / `<= 3.000%` / `<= 3.000%` |
| **G4** per-step positivity | PASS | clean at all four levels; `min_rho` 3.60e-2 / 1.38e-2 / 5.20e-3 / 1.95e-03 | zero violations |
| **G5** energy conservation, re-derived band | **4 PASS** | **4.225e-14 / 1.399e-13 / 1.553e-12 / 5.455e-12** at `n = 100/200/400/800`, i.e. **0.143 / 0.125 / 0.362 / 0.328** of the band — margins **7.00x / 7.99x / 2.77x / 3.05x** | `<= eps*(0.10*N + stages*steps)` = 2.958e-13 / 1.119e-12 / 4.294e-12 / 1.663e-11 |
| `G5*` the same drift vs the SUPERSEDED absolute band | RECORDED: 4 would-pass | same four numbers | `<= 1e-11` |
| `G5*` the same total, COMPENSATED reduction (control) | RECORDED (info) | **0 exactly at every gate time and every level** | reported, not gated |
| `G5*` **MASS**, naive vs COMPENSATED reduction (control) | RECORDED (info) | **0 exactly** at `n = 100/200/400`; **1 ulp** at `n = 800` (`t = 0.75/1.00`), against naive 5.8e-14 / 1.2e-13 / 1.2e-12 / 3.7e-12 | reported, not gated |
| **G6** AMR accuracy at matched finest `h` | **PASS, by 0.1%** | `L1(rho)` ratio **1.998**; cells **150320** (126080 fine + 24240 coarse) vs **160000** uniform | `<= 2.0` |
| **G6** AMR positivity | PASS | clean | zero violations |
| **G6** AMR energy conservation | **FAIL** | **3.476e-02** at `t = 0.75` is the worst *ratio* (8.84e9 x band); 3.615e-02 at `t = 1` | `<= eps*(0.10*150320 + 2673)` = 3.931e-12 |
| `G6*` AMR drift vs the SUPERSEDED absolute band | RECORDED: FAIL | 3.615e-02 | `<= 1e-11` |
| `G6*` AMR drift, COMPENSATED reduction (control) | RECORDED (info) | **3.615e-02** — unchanged | reported, not gated |
| `G6*` AMR **MASS** drift, naive vs COMPENSATED (control) | RECORDED (info) | **7.082e-03** — also unchanged | reported, not gated |
| `G1*` superseded `rho = 2` contour | RECORDED: 5 would-pass, 11 would-FAIL | `\|dR\|` 1.9–4.2 h at `n = 100`, rising to 25.7 h at `n = 800` — it does not converge | `<= 6h`, 64/64 |
| `G1b*` its fitted order | RECORDED: FAIL | **0.127** | `>= 0.5` |

**35 PASS, 1 FAIL, 0 WITHHELD of 36 gated points**, with 32 `G1*`/`G1b*`/`G5*`/`G6*`
points RECORDED outside the count. **No band was widened**: the only two that moved,
G1 and G1b, were made stricter, and the move is reproducible from the commit
that declared it with
`git show <declaration>:examples/bench_sedov_blast/README.md`.

Six of these should be read carefully rather than as a verdict.

**G1's error is a pure function of `h / r2(t)`, which is more than the band
asked for.** The band only requires `<= 3h`. What is measured is **0.51 to 0.64 h**
at every level and every gate time, and the agreement is exact enough to be a
check in its own right: at matched `h / r2 = 0.032` — `n = 100` at `t = 1` and
`n = 200` at `t = 0.25` — the relative errors are **+1.960182%** and
**+1.960039%**, and at `h / r2 = 0.016` — `n = 200` at `t = 1` and `n = 400` at
`t = 0.25` — they are **+0.982824%** and **+0.982818%**, and at `h / r2 = 0.008`
— `n = 400` at `t = 1` and `n = 800` at `t = 0.25` — **+0.460242%** and
**+0.460204%**. Five to six figures of
agreement between *different meshes at different times* says the numerical
solution carries the exact solution's similarity scaling, and that the locator's
error is `O(h)` with a coefficient that does not drift with time. Neither was
required by the declaration and neither is something the superseded locator
could show, because its error is dominated by a constant.

**G2b passed, and the declaration predicted it almost exactly.** Section 3
justified the 0.010 band by extrapolating `n = 100`'s 3.9% and 4.8% forward at
the order then in hand, giving "1.0%". Measured at `n = 800`: **0.90%** and
**0.93%**. That is the one point in this set where a band was predicted from
a coarse run and the finest run landed inside it — which is the only reason a
pre-declared band is worth anything.

**G3, read carefully.** 0.137% at `n = 400` rises to 0.200% at `n = 800`, so the sequence 5.082 / 1.766 / 0.137 / 0.200 is **not monotone** and should not be read as a clean convergence. It passes with 15x of margin at the finest level. The gate asks whether a grid-aligned imprint is present at the percent level, and the answer is no at `n >= 400`; it does not support a claim about the asymptotic rate of the asymmetry. It is also still computed on the **superseded** contour, by design (section 4, weakness 5).

**G5 passes on the re-derived band, and the control says the solver's own
conservation is exact.** The four margins are the ones section 3 wrote down
before the run (7.00x / 7.99x / 2.77x / 3.05x), and three things are worth
reading carefully:

*The margin shrinks with step count inside every case, which is what the band is
for.* The band's dominant term does not depend on `t`, while the drift grows
with `t`, so the margin falls monotonically across the four gate times:

| case | steps at t = 0.25 / 0.50 / 0.75 / 1.00 | margin at those times |
|---|---|---|
| `hllc_n100` | 110 / 190 / 263 / 332 | **27.1x / 14.4x / 7.8x / 7.00x** |
| `hllc_n200` | 331 / 584 / 817 / 1039 | **45.0x / 19.1x / 11.5x / 7.99x** |
| `hllc_n400` | 1037 / 1857 / 2617 / 3340 | **7.9x / 4.7x / 3.4x / 2.77x** |
| `hllc_n800` | 3339 / 6021 / 8507 / 10875 | **7.6x / 4.8x / 3.7x / 3.05x** |

Divided through by the step count, the four gated drifts are
**1.3e-16 / 1.3e-16 / 4.6e-16 / 5.0e-16 per step** at `n = 100/200/400/800` —
one to two machine epsilons per step at every level, which is the sanity check
the per-step framing is good for and *not* the law the band is built on (the
drift does not scale with steps; see section 3's fixed-`N_cells` controls).

The gated verdict is the **worst** of the four, and for every case that is
`t = 1.00`. The gate is therefore tightest exactly where the superseded absolute
band was loosest, and the `n = 1600` rung the old band would fail on round-off
alone would sit at a 3x margin here (section 3).

*The drift the gate measures is, on every first-order case, entirely the
diagnostic's own round-off.* The compensated-reduction control declared in
section 3 is unambiguous: accumulating the same energy terms in the same order
with Neumaier compensation gives a total that is **bit-identical** to its
initial value at every gate time, at `n = 100`, 200, 400 and 800, on the
structured flux path, the generic flux path and an unrefined forest — 332 to
10875 steps, and 11 of the 13 cases. Four energy values are **1 ulp** off
rather than exactly zero: `ugen_n400` at `t = 0.25` and `rdepfix_n400` at
`t = 0.25/0.50/0.75`. (The third sweep's write-up said "one value", naming only
`ugen_n400`; that was wrong about `rdepfix_n400`, whose committed JSON carries
the same `-1.783e-16` at three gate times. Corrected here, from the same
committed numbers — no value moved.) For scale, the naive sum's own error at `t = 0` is already
**-4.2e-12 relative** at `n = 400`, larger than the 1.55e-12 drift G5 reports
there. So first-order flux differencing on this closed domain conserves total
energy to at or below half an ulp of the total (1.8e-16 relative) over the whole
integration, and what G5 gates is the reduction, not the solver. Section 3
predicted this before the run and weakness 8b records it as the band's main
limitation.

*The one uniform case with a real solver residual is the second-order one, and
it is per step.* `muscl_n400` (MUSCL–minmod + RK3) has a compensated drift of
-8.379e-14 / -1.494e-13 / -2.098e-13 / -2.681e-13 at the four gate times, over
1409 / 2518 / 3546 / 4525 steps — **5.95 / 5.93 / 5.92 / 5.93 e-17 per step**,
constant to 0.5%. That is **0.267 eps per time step, 0.089 eps per RK stage**,
comfortably under the `K_s = 1.0` per state update the band grants and the first
direct measurement of that channel this benchmark has. The committed numbers
could not identify it (section 3) because on the naive reduction it is buried
under round-off five times larger.

*`amr_n400` fails either way.* Its 3.6e-2 drift is **identical** on the
compensated reduction, which is the cleanest possible statement that it is a
flux imbalance and not a summation artefact (6.3, finding 1).

**The `n = 1600` rung is WITHHELD, and that is the one thing this goal asked for
that is not here.** The whole reason G5's band was re-derived is that the
superseded `1e-11` would fail a long enough rung on round-off alone, and
`n = 1600` is that rung. It was **not run**: `hllc_n800` is 10875 steps and
1881 s on this host, steps grow 3.2x per refinement and cells 4x, so `n = 1600`
is **~34800 steps and ~6.7 h** of single-core wall time — past this goal's whole
time budget, let alone what was left after the 13-case matrix. What the
re-declaration predicts for it, from section 3, is on the record and untested:
band `6.46e-11` against a drift of `~2.2e-11` at the `n = 800` coefficient, a
~3x margin, where the superseded `1e-11` band FAILs. **That prediction is a
prediction, not a result**, and if the per-cell coefficient keeps rising at the
rate the `n = 200 -> 400` step shows, `n = 1600` fails this band too. Running it
is a followup.

**G6 passes by a hair and should not be read as a pass for AMR.** 1.998 against
a band of 2.0 is 0.1% of margin on a band section 3 itself calls "loose", and
the same configuration fails G6's conservation half outright, degrades azimuthal
symmetry from 0.137% (uniform) to 7.704%, and — new this run, because the gated
locator can see it — puts the front at **1.502 h** instead of **0.550 h** (6.3,
finding 3). The accuracy half is inside the declared band and is recorded as
PASS; the configuration as a whole is not one to use.

**The pre-declaration offline check predicted this, which is the point of making
it before the run.** Section 3 records that the new estimator was evaluated, before
its band was declared, on the committed **120-bin azimuthal averages** of the
first sweep's JSONs — a different discretisation from the gated per-sector shells
— purely to confirm it has no `O(1)` bias. That check gave `|dR|` of 0.01417,
0.00755, 0.00336, 0.00148 at `n = 100/200/400/800` and `+0.6 h` at every level,
fitted order 1.09. The gated per-sector measurement here gives **0.01406,
0.00705, 0.00330, 0.00152** and 0.51 to 0.64 h, fitted order
**1.071**. The band was declared at `3h`, deliberately looser than the
`~1h` those numbers would have supported, and it was not moved afterwards in
either direction.

### 6.3 The findings worth keeping

**1. `field_amr`'s coarse/fine interface is not conservative here — it loses
3.6% of the total energy.** This is the sharpest result in the set, it is
measured over the full integration, and the matrix localises it, because the
matrix contains the controls that localise it:

| case | mesh | coarse/fine faces | `energy_drift` at t = 1 | the same, on the **compensated** reduction |
|---|---|---|---|---|
| `hllc_n200` | `UniformMesh`, structured fast flux | none | **-1.399e-13** | **0 exactly** |
| `ugen_n200` | `UniformMesh`, generic `FvMesh` flux | none | **-1.401e-13** | **0 exactly** |
| `amr_n400_noref` | `ForestMesh`, `--amr-radius 0` (nothing refined) | none | **-1.401e-13** | **0 exactly** |
| `hllc_n400` | `UniformMesh` | none | **+1.553e-12** | **0 exactly** |
| `hllc_n800` | `UniformMesh` | none | **-5.455e-12** | **0 exactly** |
| `muscl_n400` | `UniformMesh`, MUSCL + RK3 | none | **+1.247e-12** | **-2.681e-13** (0.089 eps/stage) |
| `amr_n400` | `ForestMesh`, one level inside `r < 0.85` | yes | **+3.615e-02** | **+3.615e-02**, unchanged |

The **mass** reduction, compensated for the first time this sweep, says the same
thing twice over: every unrefined case above conserves mass bit-exactly too
(`hllc_n800` is 1 `ulp` at the last two gate times), while `amr_n400` gains
**+7.0815e-03** of mass, unchanged to 10 digits on the compensated sum. A
coarse/fine interface that loses energy *and* gains mass is not a round-off
story in either total.

**The compensated column, new this sweep, removes the last alternative
explanation.** Before it, a sceptic could say the 1e-13 to 1e-12 "drift" of the
unrefined controls was itself round-off in the diagnostic and that the real
comparison was therefore unmeasured. It is: the controls conserve *exactly*,
`amr_n400` is unmoved at 3.6e-2, and the gap between them is 14 orders of
magnitude rather than 10.

So it is neither the generic flux path nor the forest mesh per se: a forest with
no refinement conserves to the same 1e-13 as the uniform mesh, and so does a
second-order time integrator. It is the coarse/fine interface. The drift grows
monotonically with time — **+2.740e-2** at t = 0.25, **+3.241e-2** at 0.50,
**+3.476e-2** at 0.75, **+3.615e-2** at 1.00 — which is a systematic flux
imbalance, not round-off.

`field_amr`'s own module docs claim conservation "by construction" via
one-face-per-fine-sub-interface emission, and its own test
`amr_closed_box_conserves_mass_across_refinement` passes — but that test runs 5
steps on a 1.1x pressure pulse and checks **mass**, not energy, and notes a
"mild coarse/fine interface instability" under longer evolution. A Mach-320
blast run for 3406 steps is the harder question, and it answers it differently.
**Reported as a finding against FIELD, not fixed here** — the substrate rule
puts `field_amr/src` out of bounds for this goal.

**That finding has since been diagnosed and fixed upstream, and this benchmark
has now measured the fix.** FIELD commit `fdbfbe7` ("field_amr: mirror
refinement into the ghost band, and gate it", on the unmerged branch
`auto/cfd-field-amr-coarse-fine-energy-conservation`) attributes the whole drift
to the **ghost band**, which did not mirror refinement: a refined cell at a
domain boundary presented four fine sub-faces against a single coarse ghost, so
four owners wrote one ghost slot and three of them then read a neighbour state
belonging to a different cell, and the slip wall passed a nonzero mass and
energy flux. In this quasi-2-D set-up *every* refined cell is a `z`-boundary
cell, which is why the effect here is percent-level rather than marginal. Built
against that commit and its parent with nothing else changed (6.0, finding 1),
`amr_n400`'s energy drift goes **+3.615e-02 → +1.358e-12** (and **exactly 0** on
the compensated reduction), its mass drift **+7.082e-03 → +1.945e-12**, and its
step count **3406 → 3340**. The mechanism in that commit message and the
measurement here agree. It is **not** in FIELD's `main`, so the committed
numbers above remain the ones this repo reproduces.

**2. The two locators, measured side by side on the same four solutions.** This
is the evidence the gate change rests on, which is why it is kept rather than
deleted.

| `n` | `h` | **GATED** `dR_front` | **GATED** `dR_front / h` | superseded `dR/R` (`rho = 2`) | its excess over `+10.361%` | `dR/R` (`rho = 4`) |
|---|---|---|---|---|---|---|
| 100 | 0.0240 | +0.01406 | **+0.586** | +14.708% | 4.347 | not resolved |
| 200 | 0.0120 | +0.00705 | **+0.588** | +13.348% | 2.987 | not resolved |
| 400 | 0.0060 | +0.00330 | **+0.550** | +12.110% | 1.749 | +2.581% |
| 800 | 0.0030 | +0.00152 | **+0.508** | +11.327% | 0.966 | +3.094% | | | | |
| fitted order vs `h` | | **1.071** | | **0.127** | | |

The superseded estimator converges — first order — to `+10.361%`, which is
`1/0.9061178 - 1`: the error you get if the locator finds the *front* `r2(t)`
while being compared against the *contour* radius `0.9061 r2(t)`. The `rho = 4`
contour does the same thing against its own `1/0.9692869 - 1 = +3.169%`. The
gated estimator converges to **zero**, at order 1.071, and stays at
0.51 to 0.64 h at every level and every gate time.

The binned profile says the same thing directly. At `n = 800`, `rho` across the
front reads 3.737, 4.298, 4.470, 2.505, 1.038 at r = 0.725 … 0.765: the peak sits at **r = 0.745** against an exact
`r2 = 0.74999`, within one 0.01-wide bin, and the post-shock fall is two bins
wide. **The front position is right to `O(h)`, and both estimators see that;
only one of them is compared against the right number.**

**The FAIL stays recorded and the band it failed is not widened.** `sweep.py`
prints 17 `G1*`/`G1b*` points with the verdict they would have carried, marked
`RECORDED` and excluded from the PASS/FAIL count. The new bands are *tighter*
than the ones the contour locator failed (`3h` against `6h`, order `0.7`
against `0.5`), so no reading of this change makes it a weakening.

**3. What the new locator can see that the old one could not: AMR moves the
front, and second order does not.** Two readings only the gated estimator
supports, because the contour locator's `O(1)` bias swamped both.

| case | `dR_front / h` at t = 0.25 → 1.00 | `L1(rho)` at t = 1 |
|---|---|---|
| `hllc_n400` (uniform, 1st order) | +0.587 → **+0.550 h** | 9.3928e-02 |
| `muscl_n400` (uniform, MUSCL + RK3) | +0.397 → **+0.568 h** | **6.1725e-02** |
| `amr_n400` (one refined level) | +0.939 → **+1.502 h** | 1.8768e-01 |

- **AMR degrades the front and the degradation grows with time**: 0.939 h at
  t = 0.25 rising monotonically to 1.502 h at t = 1.00, against a uniform mesh
  that holds 0.55–0.59 h flat. The front spends the whole run inside the refined
  region, so this is not the interface being crossed; it is the same
  non-conservation that costs 3.6% of the energy showing up in where the swept
  mass ends up. Still inside the 3h band, and G1 is gated on the uniform ladder,
  so this is reported, not gated.
- **Second order cuts the profile error by 34% and leaves the front-locator
  error alone** (0.568 h against 0.550 h at t = 1). That is informative about the
  *locator*, not about MUSCL: the residual `~0.6 h` is not capture smearing,
  which second order would have halved, but the discretisation of the moment
  itself — shells one `h_fine` wide and the Cartesian staircase of a sector
  boundary. It is also why the `3h` band has the margin it has.

**4. The deposition radius matters much less than the mesh, and now that can be
said about the front position too.** At `n = 200`, `r_dep = 2h`, `4h`, `8h` give
`L1(rho)` = 1.5974e-1, 1.5681e-1, 1.4340e-1 and a gated front error of
`+0.627`, `+0.588`, `+0.451 h`: 11% of spread in `L1(rho)` and `0.18 h` of
spread in the front position over a 4x range of `r_dep`. The fixed-physical
`r_dep = 0.05` case is *bit-identical* to `4h` at `n = 200`, because at
h = 0.012 the discs 0.048 and 0.050 contain the same cell centroids — so that
comparison only starts at `n = 400`: there `r_dep = 0.05` (fixed) gives
`L1(rho)` = **8.9794e-2** and `+0.503 h` against **9.3928e-2** and `+0.550 h`
for `r_dep = 4h = 0.024`, i.e. the fixed, *larger* source is 4.4% better in `L1`
and 0.05 h closer in front position at this resolution. But it is the variant
whose finite-source error does **not** converge away, so that is not a
convergence statement.

**5. Three cross-checks fell out of the matrix, and one of them is
cross-platform.**

- **Generic vs structured flux path.** `hllc_n400` (structured fast path) and
  `ugen_n400` (generic `FvMesh` path) are **bit-identical** on `L1(rho)` =
  9.392776209308e-02, `L1(p)`, the full-window `L1`, `min_rho`, the step count,
  the gated front radius and the contour radius. They differ only in the last
  three digits of the energy and mass drift (+1.552814828935e-12 against
  +1.552636549391e-12), which is the summation order of the two flux paths and
  not a different solution. Same at `n = 200`.
- **Unrefined forest vs uniform mesh.** `amr_n400_noref` and `rdep2_n200` are
  the same physical problem on the same cell size (`ForestMesh` base `200^2`
  with nothing refined, against `UniformMesh` `200^2` at the same `r_dep`), and
  they are **bit-identical** on `L1(rho)` = 1.597421210803e-01, `L1(p)`,
  `min_rho`, the step count and the energy drift. Both their *radius* numbers
  differ, by about 5e-4, and the reason is worth recording: the locators bin
  into shells one `h_fine` wide, and the unrefined forest declares
  `h_fine = 2.4/400` while its cells are twice that, so half its shells are
  empty and both moments are taken over a coarser effective sampling. That is a
  property of the diagnostic's `h_fine` input on an unrefined forest, not a
  difference in the solution.
- **x86_64 against aarch64, and across a solver rebase, for free.** This rerun
  reproduced all 13 cases that were already committed, and **every one of them came back identical** in all 12
  printed digits — `L1(rho)`, `L1(p)`, the
  full-window `L1`, the energy drift, the mass drift, the `rho = 2` contour's
  mean radius and asymmetry, the step count and `min_rho`. That is a three-way
  check, because the committed rows were not produced the way these were:

  | what differs | committed rows | this rerun |
  |---|---|---|
  | architecture | x86_64/Linux for 7 of the 13 (`arch` in their JSON), aarch64 for 6 | aarch64/macOS for all 13 |
  | toolchain | mixed; elizabeth-hpc runs Rust 1.96.1 | Rust stable 1.100.1 |
  | solver | the 7 x86_64 rows were produced before a `main` that has since gained a 617-line `cfd_solver` change, `crates/cfd_diag`, `crates/cfd_steady`, the movie recorder and the time-target harness | all 13 on the current tree, rebased onto `origin/main` `10ed87a` |

  So no FMA, libm, toolchain or `cfd_solver` difference is visible in any gated
  metric of this benchmark at 12 digits. The reason the solver rebase cannot
  reach it is section 2's note on `cfl_dt`: this example computes its own
  `dt` and passes it as `SolverConfig::fixed_dt` every step. That is also the
  benchmark's weakness 10 — it exercises neither `cfl_system` nor
  `cfl_generic_system` — so the same fact is what makes this check cheap and
  what makes it narrow.

### 6.4 Provenance of these numbers

**This sweep (attempt 6, the compensated mass reduction and the two stale-number
findings).** All 13 cases on `Elizabeths-Mac-Mini-2` (`aarch64-apple-darwin`,
Apple M6, 12 cores), from one `cargo build --release --bin bench_sedov_blast`
on that host through `mac-run` (exit 0, 8.99 s against the shared `sccache`),
on this branch's tree, which is `origin/main` `b502219` plus the mass-reduction
commit. The cases ran as four concurrent streams from a detached `nohup bash`
over `ssh` in the `mac-run`-shaped workdir — avoiding by construction, not by
re-measuring, the stdin-close kill attempt 5 recorded below — holding
`~/compute/slots/slot-3` and `slot-5` on mini-2 by hand so other agents'
`mac-run` jobs saw the load. `--max-secs 3600` for every case; **no case reached
its cap**, and the longest (`hllc_n800`, 10 875 steps, 2011.8 s) left 1588 s
(44%) of margin.

| case | steps | wall s | | case | steps | wall s |
|---|---|---|---|---|---|---|
| `hllc_n100` | 332 | 0.6 | | `ugen_n200` | 1 039 | 9.9 |
| `hllc_n200` | 1 039 | 10.5 | | `ugen_n400` | 3 340 | 106.0 |
| `hllc_n400` | 3 340 | 144.6 | | `amr_n400` | 3 406 | 118.2 |
| `hllc_n800` | 10 875 | 2011.8 | | `amr_n400_noref` | 1 701 | 42.2 |
| `muscl_n400` | 4 525 | 720.3 | | `rdep2_n200` | 1 701 | 16.8 |
| `rdepfix_n200` | 1 039 | 10.6 | | `rdep8_n200` | 681 | 6.9 |
| `rdepfix_n400` | 2 088 | 107.0 | | | | |

**No wall time in that table is performance data.** mini-2 carried two to three
other fleet agents' `mac-run` jobs throughout (and mini-1 was saturated at 4/4
by a single other agent when this sweep's build was first dispatched there, so
the build was moved to mini-2), and four of these cases ran
concurrently with each other; every `wall_seconds` is an upper bound under
contention. They are *higher* than attempt 5's for the same reason attempt 5's
were lower than attempt 4's — a different number of concurrent jobs, not a
different speed.

**The repo's own gates, on this branch.** Both Macs were oversubscribed (6/4
and 7/4 claimed slots) when the test gate was due, so it ran on elizabeth-hpc
through `qsub` — the documented fallback — on `x86_64` under the toolchain CI
pins, Rust 1.96.1. `cargo build --locked --release --workspace --all-targets` is
clean; `cargo test --locked --release --workspace` reports **210 passed, 0
failed, 3 ignored over 55 test-result lines**; and CI's clippy gate verbatim
(`cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings` with
its four named `-A`s) exits 0. The `Neumaier` type this change adds is the only
new code in the workspace.

**The pre-fix/post-fix AMR arms (6.0, finding 1) are a separate provenance.**
They ran on `Elizabeths-Mac-Mini` (mini-1, same hardware), from two builds of
*this same worktree* against a read-only clone of FIELD checked out at
`fdbfbe7^` and then at `fdbfbe7`, patched in through a `.cargo/config.toml`
written on the Mac so that nothing in this repo points at an unmerged branch.
`--max-secs 1200`; `amr_n400` took 102 s and 100 s, `amr_n400_noref` 36 s and
35 s, both arms exit 0. Those four JSONs are **not** committed: `out/` holds the
today's-base run, and the arms are reported in 6.0 only.

**Attempt 5 (the G5 re-declaration), retained.** All 13 cases on
`Elizabeths-Mac-Mini-2` (`aarch64-apple-darwin`, Apple M6, 12 cores), from one
`cargo build --release --bin bench_sedov_blast` on that host (Rust stable,
9.75 s against the shared `sccache`), on the tree of the commit
"bench_sedov_blast: re-declare G5 before rerunning it, not after" — **the commit
that declares the band, which is the parent of the commit that carries these
JSONs.** Two concurrent drivers: one running `hllc_n800` alone, one running the
other twelve in sequence. Caps `--max-secs 2700` (`hllc_n800`), 1500
(`muscl_n400`), 600 or 300 for the rest; **no case reached its cap**, and the
longest left 819 s (30%) of margin.

| case | steps | wall s | s/step | | case | steps | wall s | s/step |
|---|---|---|---|---|---|---|---|---|
| `hllc_n100` | 332 | 0.5 | 0.0014 | | `ugen_n200` | 1 039 | 7.7 | 0.0074 |
| `hllc_n200` | 1 039 | 6.5 | 0.0063 | | `ugen_n400` | 3 340 | 101.0 | 0.0302 |
| `hllc_n400` | 3 340 | 117.6 | 0.0352 | | `amr_n400` | 3 406 | 101.3 | 0.0297 |
| `hllc_n800` | 10 875 | 1881.1 | 0.1730 | | `amr_n400_noref` | 1 701 | 36.7 | 0.0216 |
| `muscl_n400` | 4 525 | 677.9 | 0.1498 | | `rdep2_n200` | 1 701 | 10.6 | 0.0063 |
| `rdepfix_n200` | 1 039 | 6.6 | 0.0064 | | `rdep8_n200` | 681 | 4.3 | 0.0063 |
| `rdepfix_n400` | 2 088 | 74.0 | 0.0354 | | | | | |

**None of those are performance data either.** mini-2 carried four other fleet
agents' jobs throughout, including another agent running its own copy of
`hllc_n800`, so every `wall_seconds` is an upper bound under contention. They
are lower than the second sweep's (1881 s against 2316 s for `hllc_n800`) only
because this sweep used two concurrent jobs rather than six; that is a
scheduling difference, not a speed-up.

**Every case reproduced its committed result.** All 13 returned the same
`steps`, the same `energy_drift` to all printed digits, and the same `L1`, front
radii and asymmetries as the second sweep's committed JSONs, across the
instrumentation change. `hllc_n400`'s `energy_drift` reads `+1.553e-12` here
against the `1.606e-12` the second sweep's G5 row quoted. The JSON value was
`1.552815e-12` then and is `1.552815e-12` now; the `1.606e-12` was **`sweep.py`'s
own recomputation from the 13-digit printed energies**, which the old gate took
the maximum of. Recomputing it from the superseded JSON reproduces exactly that:
6.423e-13 / 9.634e-13 / 1.285e-12 / **1.606e-12** against the JSON's
4.799e-13 / 8.500e-13 / 1.201e-12 / 1.553e-12. So the verifier was reporting a
number inflated by **34% at `t = 0.25`** and 3.4% at `t = 1`, purely from
decimal printing, and the gate was passing on the larger of the two. That is the second reason the totals
are now printed to 17 digits, and it is why the numbers in this sweep's G5 row
differ slightly from the last one's even though the runs are identical.

**Not launched through `mac-run`, for the reason already recorded below.**
`mac-run` was used for the build (slot 3 of 6 on mini-2, exit 0) and its remote
runner killed the simulation jobs three times when the local caller's stdin
closed — once under `nohup`, twice under a held-open pipe. The sweep then ran as
a detached `nohup bash` over `ssh` in the `mac-run`-shaped workdir, claiming and
releasing `~/compute/slots/slot-3` and `slot-4` by hand so the other agents'
`mac-run` jobs still saw the load. Both slots were released on exit; nothing of
this goal's was left running on either Mac.

**mini-1 was again unusable**, with the same wedged-launcher fault recorded
below: `mac-run --status` reports `BAD cargo -V failed/hung: timeout`. It has
now failed this way on 2026-12-04 and 2026-12-05.

**The tree these numbers came from still builds and tests clean.** On the same
host, on the tree carrying this re-declaration, `cargo build --release
--workspace` exits 0 and `cargo test --release --workspace` reports **170
passed, 0 failed, 3 ignored over 50 test-result lines** — the same tally the
second sweep recorded, so the instrumentation added here breaks nothing.

---

**The second sweep's provenance, unchanged.**

**One host, one build, one sweep — which is new.** The first sweep was
mixed-host (x86_64/Linux for seven cases, both Macs for the rest) and its wall
times were not comparable row to row. This rerun put **all 13 cases on
`Elizabeths-Mac-Mini-2`** (`aarch64-apple-darwin`, Apple M6, 12 cores), from one
`cargo build --release` of one tree, so the matrix is internally consistent for
the first time.

- **Tree.** Rebased onto `origin/main` `10ed87a` *before* the sweep, so nothing
  here predates the current solver, and onto `9d2bc18` after it. On both of
  those trees, on this host, `cargo build --release --workspace` is clean and
  `cargo test --release --workspace` reports **170 passed, 0 failed, 3 ignored
  over 49 test binaries**. The second rebase was checked rather than assumed:
  `hllc_n100` and `hllc_n200` were rerun from scratch on the `9d2bc18` tree and
  came back **byte-identical to the committed JSON in every field except
  `wall_seconds`** (0.74 s → 0.42 s and 11.96 s → 6.13 s, the Mac being less
  loaded by then). Nothing in `9d2bc18` moves this benchmark; the only
  `cfd_solver` change in it is a doc comment.
- **Build.** `cargo build --release --bin bench_sedov_blast` on mini-2,
  2026-12-05, Rust stable 1.100.1, 7.87 s against the shared `sccache`.
- **Runs.** All 13 cases, `--max-secs 3600` each, **6 concurrent** on mini-2's
  12 cores, from one driver script.

| case | steps | wall s | s/step | | case | steps | wall s | s/step |
|---|---|---|---|---|---|---|---|---|
| `hllc_n100` | 332 | 0.7 | 0.0021 | | `ugen_n200` | 1 039 | 11.2 | 0.0108 |
| `hllc_n200` | 1 039 | 12.0 | 0.0115 | | `ugen_n400` | 3 340 | 141.3 | 0.0423 |
| `hllc_n400` | 3 340 | 194.2 | 0.0581 | | `amr_n400` | 3 406 | 138.0 | 0.0405 |
| `hllc_n800` | 10 875 | 2316.3 | 0.2130 | | `amr_n400_noref` | 1 701 | 50.9 | 0.0299 |
| `muscl_n400` | 4 525 | 740.0 | 0.1636 | | `rdep2_n200` | 1 701 | 19.9 | 0.0117 |
| `rdepfix_n200` | 1 039 | 11.7 | 0.0113 | | `rdep8_n200` | 681 | 7.5 | 0.0110 |
| `rdepfix_n400` | 2 088 | 121.8 | 0.0583 | | | | | |

**None of those are performance data.** Six of this benchmark's own
single-threaded cases shared 12 cores with four other fleet agents' jobs for the
whole run, and the box's load average reached 16 on 12 cores, so every
`wall_seconds` is an upper bound measured under contention. `hllc_n800` held a
full core throughout (98.7–100% CPU, checked during the run) but the smaller
cases did not, which is why `hllc_n400` reads 194.2 s here against 157.5 s on an
idle mini-1 in the first sweep. The 3600 s cap left 1284 s (36%) of margin on
the longest case.

**Not launched through `mac-run`.** `mac-run`'s remote runner kills the job tree
when the local caller's stdin closes, which killed `hllc_n800` twice on an
earlier attempt, so the sweep ran under a detached `nohup` over `ssh` in the
`mac-run`-shaped workdir (`~/compute/work/dev_field_efvm-<worktree>/`) after an
`rsync` of this worktree. The driver exports `MAC_RUN_HOST` from the remote
`hostname -s` itself, because `main.rs` reads the recorded `host` from that
variable and macOS leaves `HOSTNAME` unset in a non-interactive shell. The first
launch of this sweep recorded `host: "unknown"` for exactly that reason; it was
**discarded and relaunched**, not patched, which is why every row above says
`Elizabeths-Mac-Mini-2` rather than `unknown`.

**mini-1 was unusable, and it is a machine fault, not a build fault.** It
answers `ssh` and is idle (load average 1.77), and `/usr/bin/true` runs, but
every non-system binary hangs: `cargo -V` times out at 20 s. That is the wedged
`amfid`/`syspolicyd` failure mode the `mac-fleet` skill records for this host.
It needs a local login or reboot, so this sweep used mini-2 only, and that is
recorded here as a finding rather than worked around.

**Reproduction of the committed rows.** Every one of the 13 cases already had a
committed JSON from an earlier attempt, and all 13 came back identical in all 12 printed digits across a change of architecture, toolchain and solver revision — 6.3, finding 5.

`sedov_exact.py --check` reports all three reference files **unchanged**, with
all 8 self-checks passing including CHECK 7, the swept-mass identity the gated
locator rests on, at 1.5e-15 relative.

**`lambda_front` was re-derived independently before this sweep was gated on
it.** `sedov_exact.py` computes it by Gauss–Legendre on 400 panels. Recomputing
the same two integrals with a composite **Simpson** rule, refined 16x
(n = 200 → 3200), gives **0.956439602811** at every refinement from n = 800 up,
against the committed `0.9564396028114536` — agreement to 3e-13, and converged.
A third, deliberately cruder check that uses *only* the committed
`reference/..._profile.csv` and a trapezoid rule over its 801 rows gives
0.956825, 4.0e-4 away; that gap is the trapezoid's own discretisation error on a
geometric grid that puts few points in `0.84 <= lambda <= 1`, not a
disagreement, and it is recorded here so the weaker check is not mistaken for a
tighter one than it is. `sweep.py` confirms that its own
independent Python recomputation agrees with all 13 case JSONs to 1e-9 relative
on `L1`, the contour and front means and the asymmetries, and — since the
conserved totals are printed to 17 digits and so round-trip exactly — to
**1e-11 relative** on the energy drift, where it used to be 2e-12 *absolute*,
the limit of the old 13-digit printing. That tightening was necessary, not
cosmetic: the new G5 band at `n = 100` is 2.96e-13, finer than the old
cross-check could resolve, so the gate would have been checking a number its own
verifier could not see. `sweep.py` regenerates all five PNGs from the committed
JSON alone.

### 6.5 Plots

| file | contents |
|---|---|
| `plots/profile.png` | radial-binned `rho` and `p` at t = 1 against the exact solution |
| `plots/ladder.png` | `L1` against `h`, and the **gated** front-radius error against `h` with its `3h` band, drawn over the superseded contour error and the non-zero limit that one converges to |
| `plots/radius_and_symmetry.png` | radius error vs time — solid for the gated front locator, dotted for the superseded contour — and the azimuthal asymmetry of the contour |
| `plots/deposition_and_amr.png` | the deposition-radius study, and AMR on vs off |
| `plots/conservation.png` | **new**: the G5 re-declaration in three panels — drift against cell count with the new band, the superseded `1e-11` line and the compensated control; the fixed-mesh step-count control that excluded a per-step law; and the margin falling with step count inside every ladder case |
