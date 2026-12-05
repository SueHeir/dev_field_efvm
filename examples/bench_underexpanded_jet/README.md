# `bench_underexpanded_jet` — sonic underexpanded free jet, Mach-disk standoff

**Evidence tier: Empirical-correlation.** The reference is an experimental
correlation fitted to specific nozzle geometries, not an analytic solution and
not a mesh-converged reference computation. A PASS here means the solver
reproduces a measured engineering correlation inside a stated band; it does not
mean the solution is converged to the true axisymmetric answer.

This is the first plume–surface-interaction rung (literature README rung 1.2,
top-10 item #6). A sonic (M = 1) orifice of diameter `D*` discharges into still
ambient gas. The inviscid Euler solution develops the barrel shock and the
normal Mach disk; the standoff `x_M` is read off the centreline Mach-number
collapse and gated against the classic square-root pressure-ratio correlation.

---

## 1. What is measured

| quantity | how it is obtained |
|---|---|
| `x_M/D` | axial location of the steepest negative `dM/dx` on the centreline, downstream of the centreline Mach peak, refined to sub-cell accuracy by a parabolic fit to three slope samples |
| `C = x_M/(D √(p0/pa))` | the correlation constant, which removes the square root so every pressure ratio is comparable on one axis |
| centreline `M(x/D)` | compared with Ashkenas & Sherman Eq. (1) over the window where that paper says Eq. (1) is valid |
| cell counts | p4est leaf count vs. the uniform-mesh cell count at the same finest spacing |

The **shock-centre** convention is the experimental one, deliberately.
Crist et al. (1966) state "All of the measurements were made using the middle
of the shock", and Ashkenas & Sherman (1966) describe "an attempt … to identify
the center of a broad impact pressure 'dip' attributed to the structure of the
shock". The code also records the first downward `M = 1` crossing
(`xm_over_deff_sonic`) as a second, slightly downstream estimate; it is reported
but not gated.

### Effective orifice diameter

Lengths are normalised by `D_eff`, the diameter of the circle whose area equals
the **discrete, staircased** orifice actually cut out of the Cartesian mesh, not
by the nominal `D*`. This is the length the jet physically issues from on a
Cartesian grid, and it converges to `D*` under refinement; `D_eff/D*` is
reported for every run. Without it the coarsest grids carry a systematic
geometric error that has nothing to do with the shock physics.

This has an exact counterpart in the reference: Ashkenas & Sherman found the
same need, assigning an "effective diameter" `D*` to the orifice with
`D*/D = 0.935` for a thin-plate orifice and `0.975` for their nozzle (their
page 5) — there for viscous/vena-contracta reasons rather than grid reasons.

---

## 2. Physics and numerics

* Inviscid compressible Euler, perfect gas, `γ = 1.4`, `R = 287.058 J/kg/K`.
* HLLC approximate Riemann solver, MUSCL reconstruction with the minmod
  limiter, TVD-RK3 in time, CFL 0.6.
* Quarter domain: symmetry (slip) planes at `y = 0` and `z = 0`, zero-gradient
  outflow on the other four sides.
* The nozzle is a **clamped block** for `x < 0`: inside the orifice radius the
  state is held at the sonic throat condition (`p* = p0 (2/(γ+1))^(γ/(γ-1))`,
  `T* = 2T0/(γ+1)`, `u* = a*`), outside it at quiescent ambient. That models a
  flush, 180° nozzle face backed by an infinite ambient reservoir.
* `p0 = 1 MPa`, `T0 = 300 K`, `D* = 1 mm`; the ambient is `p0/PR` at `T0`.

Clamping the face to ambient rather than resolving a lip is licensed by the
reference itself: Crist et al. used two external geometries (a flush 180° face
and a 60° cone) and report "Two different nozzle lip geometries were used with
no resultant change in Mach disk location."

### Steady state

Each run marches until the located `x_M` changes by less than 0.3 % over five
consecutive probes (50 full RK3 steps apart) **and** at least 1.5 box-crossing
times have elapsed, or until a cap (3.0 crossings, a step cap, or a wall-clock
cap) is hit. `converged`, `crossings` and `hit_wall_cap` are recorded in every
JSON record and shown in the results table; a capped run is reported as such.

---

## 3. The reference, and exactly where each number comes from

Two primary sources, both read directly for this benchmark.

### Ashkenas & Sherman (1966) — NASA/JPL, NTRS 19660017917

*"The structure and utilization of supersonic free jets in low density wind
tunnels"*, Proc. 4th Int. Symp. on Rarefied Gas Dynamics, Vol. 2, pp. 84–105.

Read verbatim off the scanned report (the NTRS PDF is a 1-bit CCITT scan with
no text layer; pages were rendered to images and read).

**Page 7, Eq. (5):**

> `x_M/D = 0.67 (p0/p1)^(1/2)`
>
> "independent of the value of γ, for 15 ≤ p0/p1 ≤ 17,000. Our data are shown
> in Fig. 5. The scatter which is evident arises in determinations of the
> 'location' of rather thick shocks, in which an attempt was made to identify
> the center of a broad impact pressure 'dip' attributed to the structure of
> the shock."

So from this source: **constant 0.67, exponent exactly 1/2, fitted range
15 ≤ p0/p1 ≤ 17,000, explicitly γ-independent.** That range is why the sweep
starts at `p0/pa = 15` — it is the bottom of the authors' own fitted range.

**Page 3, Eq. (1)** — the centreline Mach-number fit:

> `M = A((x−x0)/D)^(γ−1) − ½((γ+1)/(γ−1))[A((x−x0)/D)^(γ−1)]^(−1)`

**Page 20, Table 1** ("Constants for centerline property distributions"), the
`γ = 1.40` row, read off the scan:

| γ | x0/D | x0′/D | A | C | x_min,2T | x_min,3T | Φ |
|---|---|---|---|---|---|---|---|
| 1.67 | 0.075 | 0.04 | 3.26 | 0.31 | 2.5D | 1.0D | 1.365 |
| **1.40** | **0.40** | 0.13 | **3.65** | 0.20 | **6D** | 1.0D | 1.662 |
| 1.2857 | 0.85 | — | 3.96 | — | 4D | — | 1.888 |

with the table's own footnote:

> "For values of x > x_min, the two-term or three-term fitting formulas give
> accuracy within the random scatter of the computer data."

So the decay comparison window starts at **x/D = 6**, which is the paper's own
stated validity threshold for the two-term form at `γ = 1.4` — not a threshold
we picked. Page 4 states the accuracy of the reference itself: "the maximum
deviations being about 1/2 % of M."

### Crist, Sherman & Glass (1966) — AIAA J. 4(1):68–71, DOI 10.2514/3.3386

*"Study of the highly underexpanded sonic jet"*.

From the paper's own text:

> (Abstract) "For over-all pressure ratios to about 300,000 Mach disk location
> was found to vary as the square root of the over-all pressure ratio."
>
> (Conclusion 1) "Mach disk location is insensitive to a) γ, b) condensation,
> c) nozzle lip geometry, and d) absolute pressure level."
>
> (Conclusion 2) "Mach disk location is given by Eq. (3) for pressure ratios to
> 300,000 and probably higher."

**Eq. (3), journal page 70, left column**, read off the publisher scan (the
scan was rendered to images at 400 dpi; the PDF's own text layer drops
displayed equations, which is what made an earlier pass believe this numeral
was unreadable):

> `P0/P∞ ≈ 2.4 (X_m/D_j)²`     (3)

i.e. `x_M/D_j = (1/√2.4)(p0/p∞)^(1/2) = 0.645497 …`. The constant **2.4 is
therefore first-hand from Crist**, not transcribed through a review. (Franquet,
Perrier, Gibout & Bruel (2015), *Free underexpanded jets in a quiescent
medium: a review*, Prog. Aerospace Sci. **77**, Eqs. (5)/(7), print the same
relation as `L_MD/D_e = √(η0/2.4) = 0.645497 √η0` and attribute it to Crist;
that agreement is a cross-check, not the source.)

The neighbouring Eq. (4), also read off the scan, is the derived form

> `X_m/D_j ≃ M^(1/(γ−1)) [ ((γ−1)/2)^(γ/(γ−1)) (γ+1)/(4.8γ) ]^(1/2)`     (4)

which is recorded here only because its `4.8 = 2 × 2.4` is a second, internal
appearance of the same fitted constant.

So from this source: **constant 1/√2.4 = 0.645497, exponent exactly 1/2,
fitted range up to p0/p∞ ≈ 300,000, γ-insensitive, lip-geometry-insensitive.**

### The band, and the scatter the papers actually report

**Neither primary source prints a ± figure or draws an error bar.** But Crist
et al. do make their accuracy statement *measurable*, and that is what the
band is built from.

* Crist et al., page 69: "The over-all accuracy is roughly given by the size
  of the 'points' presented in Fig. 3."
* Ashkenas & Sherman say only the sentence quoted above, and their Fig. 5
  ("Mach Disc Location") carries **no error bars, no ± band and no
  percentage** — the fitted line is drawn but not even labelled with the 0.67
  formula.

Crist's Fig. 3 is log–log, `P0/P∞` against `X_m/D_j`. So "the size of the
points" converts directly into an accuracy in `x_M/D_j`: measure the marker
diameter in pixels and divide by the length of one decade of the `X_m/D_j`
axis. `reference/measure_crist_fig3_scatter.py` does that on the scan and
`reference/crist1966_fig3_scatter.txt` is its output:

| quantity | value |
|---|---|
| one decade of the `X_m/D_j` axis | 344.2 px at 400 dpi |
| marker width, median of 10 separable markers | 28.0 px = **0.0813 decades** |
| → accuracy about the marker centre | **± 9.8 % in `x_M/D_j`** |
| same, lower/upper quartile of marker width | ± 8.1 % / ± 11.9 % |

So **± 10 % is Crist's own stated accuracy, measured**, not a number we chose.
The caveat on the measurement is in the script's docstring and is real: most of
Fig. 3's markers overlap the fitted curve or each other and merge under the
erosion that separates them from the ~3 px gridlines, so only ten are
separable. Read it as "about ± 10 %", not as three significant figures.

The declared band is therefore **the closed interval spanned by the two
primary constants, widened by Crist's ± 10 %**:

    C = x_M / (D_eff √(p0/pa))  ∈  [0.645497 × 0.90, 0.67 × 1.10]
                                =  [0.5809, 0.7370]

The two constants themselves disagree by `0.67 / 0.645497 − 1 = 3.8 %`, which
is well inside that ± 10 % — the two experiments are consistent with each
other at their own stated accuracy, which is the reason it is legitimate to
gate against the interval they span rather than against either one alone.

---

## 4. Gates

All four gates are evaluated in `sweep.py` from the committed JSON. The Rust
binary writes **raw measurements only and no verdict anywhere**, so a bug in
the Rust reduction cannot pass a gate by also writing its own pass.

| # | gate | band |
|---|---|---|
| 1 | **standoff** — measured `C` at every resolution | `C ∈ [0.5809, 0.7370]` — the two primary constants widened by Crist's measured ±10 % |
| 2 | **self-convergence** — the ladder has settled | `|ΔC|/C` between the two finest grids ≤ 8 % |
| 3 | **centreline Mach decay** vs. A&S Eq. (1) | rms relative error ≤ 15 % over `6D ≤ x ≤ 0.75 x_M`; **N/A** where that window holds fewer than 8 samples |
| 4 | **AMR vs. uniform** at matched finest spacing | `|C_amr − C_uniform|/C_uniform` ≤ 5 %, plus the cell-count saving reported |

Gate 3 is genuinely **N/A**, not a quiet pass, at the low pressure ratios: at
`p0/pa = 15` the standoff is only ≈ 2.6 D and at `p0/pa = 100` only ≈ 6.6 D, so
the window `[6D, 0.75 x_M]` is empty or nearly so. Ashkenas & Sherman's Eq. (1)
simply does not apply there, and the honest verdict is to say so rather than to
widen the window until it passes.

---

## 5. Results

See `out/report.md` for the machine-generated table and every gate verdict, and
`out/json/*.json` for the raw records (each carries its own host and arch).

Plots, all regenerated by `python3 sweep.py`:

* `plots/standoff.png` — `x_M/D_eff` vs `p0/pa` against both correlations and
  the declared band; and the same data as the constant `C`, which is where the
  spread is actually visible.
* `plots/ladder_and_amr.png` — the three-resolution ladder at each pressure
  ratio, and the AMR cell-count saving.
* `plots/centreline_mach.png` — centreline Mach number for every run, with
  A&S Eq. (1) drawn solid over its claimed window (`x > 6D`) and dotted where
  it is being extrapolated below it.

---

## 6. Where this test is weak

Stated honestly, and none of these are fixed by passing the gate.

1. **Axisymmetric physics on a Cartesian grid.** The real flow is
   axisymmetric. This runs it as a 3-D quarter domain on a Cartesian mesh, so
   the orifice is a staircase, the azimuthal symmetry is only approximate, and
   the mesh imposes a four-fold symmetry the physics does not have. `D_eff`
   absorbs the leading geometric error but not the azimuthal one. A proper
   axisymmetric r–z formulation would be both cheaper and more faithful; the
   repo has none today, which is why this is a weakness and not a choice.
2. **Perfect gas, constant γ.** No vibrational excitation, no condensation, no
   real-gas effects. Crist et al. explicitly measured condensation effects (and
   found Mach-disk *location* insensitive to them), so this is defensible for
   the gated quantity — but it is an assumption, and it will not survive into
   hot plume work.
3. **No vacuum-limit rarefaction check.** The sweep stops at `p0/pa = 5000`.
   Nothing here tests the continuum breakdown that sets in as the jet expands
   towards vacuum, where the Navier–Stokes/Euler description fails and the real
   flow needs DSMC. There is no Knudsen or `Kn_GLL` breakdown diagnostic in
   this benchmark at all. For flight pressure ratios that check is mandatory,
   and its absence here is the single biggest gap.
4. **The correlation is fitted to specific nozzle geometries.** Ashkenas &
   Sherman's data come from particular UCB and JPL orifices and nozzles at
   particular Reynolds numbers (their Fig. 5 legend records `Re_D < 47600` and
   `Re_D* < 5350`); Crist's from converging nozzles of 0.026–0.119 in diameter.
   Both report the location to be geometry-insensitive, which is what makes the
   comparison meaningful, but "insensitive" is their experimental finding over
   their range, not a law.
5. **Inviscid.** The jet shear layer is not resolved and the Mach disk is
   captured, not resolved; its thickness is a numerical artefact. Only its
   *location* is gated, which is the one quantity the references say is robust.
6. **Per-pressure-ratio resolution ladders.** The domain must grow as
   `√(p0/pa)`, so a single `D*/h` ladder across `p0/pa = 15 … 5000` would span
   ~10⁴ in cost. Each pressure ratio therefore has its own three-level ladder
   spanning a factor of 2 in `h` (15: 8/12/16, 100: 6/8/12, 1000: 3/4/6,
   5000: 2/3/4). The self-convergence gate is meaningful within a ladder; the
   absolute cell size is **not** matched across pressure ratios, so the high
   pressure ratios are run on relatively coarser orifices. `D_eff/D*` in the
   results table shows exactly how coarse.
7. **Two different machines.** The uniform arm runs on a Mac mini (Apple M6,
   aarch64) and the AMR arm on elizabeth-hpc (x86_64), because **p4est is not
   installed on the Macs**. Gate 4 therefore compares across architectures;
   the agreement band of 5 % is far wider than any plausible floating-point
   difference, but the split is recorded rather than hidden. Every JSON carries
   its own `host` and `arch`.

---

## 7. Reproducing

```sh
# one case
cargo run --release --bin underexpanded_jet -- \
    --pr 1000 --cells-per-d 4 --mesh uniform --out out/json/pr1000_n4_uniform.json

# the AMR arm needs p4est
P4EST_PREFIX=$HOME/.local/p4est-validation \
cargo run --release --features mpi_backend --bin underexpanded_jet -- \
    --pr 1000 --cells-per-d 6 --mesh amr --amr-levels 3 \
    --out out/json/pr1000_n6_amr.json

# the whole ladder (uniform -> Mac mini, AMR -> local sim queue)
python3 examples/bench_underexpanded_jet/sweep.py --run

# re-derive every verdict and every plot from the committed JSON, anywhere
python3 examples/bench_underexpanded_jet/sweep.py
```

`sweep.py` exits non-zero if any gate is FAIL.
