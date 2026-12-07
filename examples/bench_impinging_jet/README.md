# `bench_impinging_jet` — axisymmetric sonic underexpanded jet impinging on a normal flat plate

**Evidence tier: Empirical-experimental.** The primary references are published
experimental pressure measurements and shadowgraph shock-location correlations
digitised from the original journal figures (not tabulated data, not an analytic
solution, and not a mesh-converged RANS/LES reference). A PASS here means the
inviscid axisymmetric Euler solver reproduces the measured near-field shock and
wall-pressure observables inside the pre-run declared bands; a FAIL in the
mixing-dominated far field is an honest reflection of the inviscid model's
physical limits.

This is the second plume–surface-interaction (PSI) validation rung (literature
README rung 1.3, top-10 #7). It turns the validated sonic (`M = 1`) underexpanded
free jet from `bench_underexpanded_jet` onto a normal flat plate placed via
`cfd_ibm::Plane` with inviscid slip-wall reflection on the axisymmetric (`r–z`)
formulation (`cfd_axisym::AxisymmetricMesh`).

---

## 1. What is measured

| quantity | how it is obtained |
|---|---|
| `C_F = F_P / (p_0 A_N)` | integrated gauge pressure load on the plate, `F_P = ∫_0^{R_plate} (p(r) - p_a) 2π r dr`, normalised by plenum pressure `p_0` and discrete orifice area `A_N = π D_eff²/4` |
| `z_TS / z_TM`, `Δ / z_TM` | axial location `z_TS` of the central plate shock (steepest negative `dM/dz` upstream of the plate, parabolic sub-cell refinement) normalised by the free-jet Mach-disk standoff `z_TM` measured on the same r–z solver; standoff height `Δ = z_plate - z_TS` |
| `p_stag / p_0` | centreline stagnation pressure on the plate (`r → 0`, first fluid cell upstream of `z_plate`) normalised by plenum pressure `p_0` |
| radial wall pressure | `(p(r) - p_a)/(p_stag - p_a)` (Donaldson & Snedeker Fig. 14a) and `p(r)/p_stag` (Fig. 13) along the plate face |
| stagnation bubble | **recorded only, never gated:** `p_max / p_stag`, radius `r(p_max)/D`, presence of inward radial velocity `u_r < -1 m/s` for `r/D < 1.5`, and boolean `stagnation_bubble_detected = (p_max/p_stag > 1.02 && r(p_max)/D > 0.15)` |

---

## 2. Physics and numerics

* **Equations:** Inviscid compressible axisymmetric Euler (`r–z`) via
  `cfd_axisym::AxisymmetricMesh` (`shear = 0`), `AxisymmetricSolverPlugin`
  (cylindrical cell volumes `2π r̄ Δz Δr`, cylindrical face areas `2π r̄ L`,
  hoop-pressure source `+p/r`), `AxisSymmetry` on `r = 0`.
* **Gas model:** Perfect gas (air), `γ = 1.4`, `R = 287.058 J/(kg·K)`.
* **Scheme:** HLLC approximate Riemann solver (`RotatedFlux(Hllc)`), 2nd-order
  MUSCL reconstruction with minmod limiter, TVD-RK3 time integration, CFL 0.45.
  Includes the positivity-admissible slope guard from `bench_underexpanded_jet`
  (constraining reconstruction only, never clipping cell averages; every run
  records `min_rho`, `min_p`, and `worst_bad_cells`). Slopes inside solid IBM
  cells are zeroed so buried stagnant cells cannot contaminate the wall stencil.
* **Nozzle inflow:** Clamped plenum block for `z < 0` matching
  `bench_underexpanded_jet`: sonic throat state (`M = 1`, `p* = 0.528282 p_0`,
  `T* = 2 T_0 / (γ + 1)`, `u_z = a*`) for `r < D*/2`, quiescent ambient
  (`p_a = p* / PR_exit`, `T_a = T_0`) for `r ≥ D*/2`, with `p_0 = 1 MPa`,
  `T_0 = 300 K`, `D* = 1 mm`. Because `cells_per_d` is even (`8, 16, 24`),
  `D_eff / D* = 1.0000` identically.
* **Immersed flat plate:** `cfd_ibm::Plane::new([z_plate, 0, 0], [-1, 0, 0])`
  with `GhostCellIbmPluginFor::<AxisymmetricMesh>::new().with_slip()` and
  `PlaneIbmPlugin::<AxisymmetricMesh>` (generic planar/box SDFs added in
  `crates/cfd_ibm/src/plane_box.rs`).
* **Domain:** `z ∈ [-2 D*, z_plate + 4 h]`, `r ∈ [0, 6 D*]` (`z/D ≤ 5.5`) or
  `r ∈ [0, 8 D*]` (`z/D > 5.5`).
* **Sweep matrix:** Two Donaldson & Snedeker (1971) underexpanded pressure
  ratios (`p_e/p_a = 1.42` [`p_a/p_0 = 0.372`] and `p_e/p_a = 3.57`
  [`p_a/p_0 = 0.148`]) × four plate spacings (`z/D ∈ {1.96, 5.00, 7.32, 10.00}`)
  at `16 cells/D`, plus a 3-level grid ladder (`8, 16, 24 cells/D`) at
  `z/D = 1.96` and a free-jet reference run (`16 cells/D`) at each PR.

---

## 3. Primary references and digitised provenance

All reference points were digitised directly from 300-dpi crops of the primary
journal PDFs by `reference/digitise_papers.py` (never from `benchmarks.csv`),
with calibrated pixel axes and visual overlay verification.

### Donaldson & Snedeker (1971) — J. Fluid Mech. 45(2):281–319

*"A study of free jet impingement. Part 1. Mean properties of free and impinging
jets."* Circular convergent sonic nozzle (`d_N = 0.511 in.`, flat plate wetted
diameter `d_w = 9.42 in.`, so `r_w / d_N = 9.2172`), air (`γ = 1.4`):

* **Fig. 15 (p. 300)** → `reference/donaldson_snedeker_1971_fig15.csv`:
  flat-plate centreline stagnation pressure `p_P^0 / p^0` vs `z/d_N` for
  `p_1/p_∞ = 1.42` (`p_∞/p^0 = 0.372`) and `p_1/p_∞ = 3.57` (`p_∞/p^0 = 0.148`).
  Digitisation error: `±0.072` in `z/d_N`, `±0.0034` in `p_P^0/p^0` (axis fit
  max residual `0.025` in `z/d_N`, `0.0010` in `p/p_0`).
* **Fig. 14(a) (p. 299)** → `reference/donaldson_snedeker_1971_fig14a.csv`:
  flat-plate radial pressure `(p - p_∞)/(p_P^0 - p_∞)` vs `r/r_w` (converted via
  `r/d_N = 9.2172 r/r_w`) at `p_1/p_∞ = 1.42`, `z/d_N = 1.96` (solid) and
  `7.32` (dashed). Digitisation error: `±0.086` in `r/d_N`, `±0.0088` in
  normalised pressure.
* **Fig. 13 (p. 298)** → `reference/donaldson_snedeker_1971_fig13.csv`:
  flat-plate radial pressure `p / p_P^0` vs `r/r_N` (`r/d_N = 0.5 r/r_N`) at
  `p_1/p_∞ = 3.57`, `z/d_N = 7.32`. Digitisation error: `±0.0069` in `r/d_N`,
  `±0.0062` in `p/p_P^0`.

### Lamont & Hunt (1980) — J. Fluid Mech. 100(3):471–511

*"The impingement of underexpanded, axisymmetric jets on perpendicular and
inclined flat plates."*

* **Section 8, Eqs. (1)–(2) (pp. 509–510):** Momentum-balance normal-force
  coefficient for a perpendicular plate (`θ = 90°`) and uniform sonic exit
  (`M_N = 1`, `γ = 1.4`):
  ```
  C_F = F_P / (p_0 A_N) = (p_N / p_0) (1 - p_a / p_N + γ M_N^2)
  ```
  giving `C_F = 0.8959` at `p_e/p_a = 1.42` and `C_F = 1.1199` at `p_e/p_a = 3.57`.
* **Fig. 8 (p. 484)** → `reference/lamont_hunt_1980_fig8.csv`: central
  plate-shock location `z_TS / z_TM` vs `z_TP / z_TM` within the first shock
  cell (`0.3 ≤ z_TP/z_TM ≤ 2.4`), including the Semiletenko & Uskov (1972)
  correlation curve and the sonic-orifice points of Snedeker & Donaldson (1965)
  and Gummer & Hunt (1971). Digitisation error: `±0.0078` in `z_TP/z_TM`,
  `±0.0039` in `z_TS/z_TM`.
* **Stagnation-bubble onset (§6.2 & Kalghatgi & Hunt 1976, Aero. Q. 27(3)):**
  Kalghatgi & Hunt (1976) demonstrated that stagnation bubbles are triggered by
  weak shocks originating from nozzle-contour imperfections and are highly
  sensitive to plate position. Per Chief of Staff review (`REVIEW_2026-12-05.md`),
  a uniform-inflow inviscid model is not expected to reproduce bubble occurrence;
  it is **recorded only and never gated**.

---

## 4. Gates (declared before running)

All verdicts are computed by `sweep.py` from the committed JSON records; the
Rust binary writes raw measurements only. Any run with `worst_bad_cells > 0` or
non-positive/non-finite `min_rho`/`min_p` is marked `!dead` and WITHHELD.

| # | Gate | Reference | Pre-run pass band |
|---|---|---|---|
| G1 | **Normal-force coefficient `C_F`** (integral gate) | Lamont & Hunt (1980) Eq. (2) | `\|C_F - C_F,theory\| / C_F,theory ≤ 10 %` at every plate station |
| G2 | **Plate-shock standoff `z_TS/z_TM`** | Lamont & Hunt (1980) Fig. 8 (Semiletenko & Uskov 1972) | `\|z_TS/z_TM - ref\| ≤ 0.12` for first-shock-cell stations (`0.3 ≤ z_TP/z_TM ≤ 2.4`); **N/A** beyond the first shock cell |
| G3 | **Centreline stagnation pressure `p_stag/p_0`** | Donaldson & Snedeker (1971) Fig. 15 | `\|p_stag/p_0 - ref\| ≤ 0.12` at every plate station |
| G4 | **Radial wall-pressure profile** | Donaldson & Snedeker (1971) Fig. 14(a) & Fig. 13 | RMS normalised profile error `≤ 0.15` over the digitised radial range |
| G5 | **Grid self-convergence** (`16` vs `24 cells/D` at `z/D = 1.96`) | Self-convergence | `\|Δp_stag\|/p_stag ≤ 5 %` and `\|ΔC_F\|/C_F ≤ 5 %` |

---

## 5. Results

The full 14-case sweep ran on the Mac mini fleet (`Elizabeths-Mac-Mini` and
`Elizabeths-Mac-Mini-2`, `aarch64`, 7 cases per host, ~18 min wall clock each).
All 14 runs maintained strict positivity (`worst_bad_cells = 0`, finite positive
`min_rho` and `min_p` at every substage). See `out/report.md` for the complete
machine-generated table and every gate verdict, and `out/json/*.json` for raw
records (each carrying `host`, `arch`, and positivity stats).

**Headline verdicts (8 PASS, 15 FAIL, 6 N/A, 0 WITHHELD):**

* **G3 Centreline stagnation pressure (Donaldson & Snedeker Fig. 15): 7/8 PASS.**
  * `p_e/p_a = 1.42`: PASS at all four stations (`z/D = 1.96`: `0.949` vs `0.913`; `5.00`: `0.911` vs `0.935`; `7.32`: `0.873` vs `0.855`; `10.00`: `0.801` vs `0.695`).
  * `p_e/p_a = 3.57`: PASS at `z/D = 1.96` (`0.400` vs `0.342`), `5.00` (`0.302` vs `0.261`), and `7.32` (`0.309` vs `0.412`); honest **FAIL** at `z/D = 10.00` (`0.265` vs `0.499`), where Donaldson & Snedeker (p. 298) attribute the experimental recovery to turbulent inward momentum diffusion that an inviscid Euler solver lacks.
* **G4 Radial wall-pressure profile (DS71 Fig. 14a & Fig. 13): 1/3 PASS.**
  * `p_e/p_a = 1.42, z/D = 1.96`: **PASS** (`RMS = 0.0645 ≤ 0.15`), matching Fig. 14(a) across `r/D ∈ [0, 2.5]` including the secondary wave near `r/D ≈ 1.1`.
  * `p_e/p_a = 1.42, z/D = 7.32`: honest **FAIL** (`RMS = 0.1603 > 0.15`); the inviscid jet remains narrower than the turbulent experimental jet.
  * `p_e/p_a = 3.57, z/D = 7.32`: honest **FAIL** (`RMS = 0.3053 > 0.15`); the experimental profile exhibits a stagnation bubble (`p/p_stag = 1.07` at `r/D = 0.6`), which uniform-inflow inviscid Euler does not reproduce.
* **G1 Integral normal-force coefficient `C_F` (Lamont & Hunt Eq. 2): 0/8 PASS on the full-plate integral.**
  Full-plate `C_F` (`r ≤ 6–8 D`) sits 19–54 % above Eq. (2) at `z/D ≤ 7.32` (and hits the 300 s wall cap at `z/D = 10.0` with `< 0.5` crossings of averaging). Diagnostic decomposition of the cumulative integral `C_F(R)` at `z/D = 1.96` shows the **impingement core** (`r/D ≤ 2.0`) matches Eq. (2) closely (`0.845` vs `0.896` [−5.7 %] at `PR = 1.42`, `1.127` vs `1.120` [+0.6 %] at `PR = 3.57`), while a tiny `+0.002 p_0` acoustic/wall-jet overpressure integrated over the large outer annulus `r/D ∈ [2, 6]` (area `128 A_N`, with `c_f_std = 0.27–1.62`) produces the excess — directly reproducing the area-amplification effect noted by Lamont & Hunt (1980, p. 510). The full-plate gate is kept unchanged as a truthful FAIL.
* **G2 Plate-shock standoff (Lamont & Hunt Fig. 8): 2 FAIL (first cell), 6 N/A (past first cell).**
  At `p_e/p_a = 3.57, z/D = 1.96`, the plate shock sits at `z_TS = 1.165 D` (`Δ = 0.795 D`). Normalised by the `PressureOutlet` free-jet run (`z_TM = 2.271 D`), `(z_TP/z_TM, z_TS/z_TM) = (0.86, 0.513)` vs Semiletenko & Uskov `0.647` (`|Δ| = 0.134`, just outside the `0.12` band → FAIL). (For context, normalising by the empirical Ashkenas–Sherman `z_TM = 1.74 D` gives `(1.13, 0.670)`, matching Snedeker & Donaldson 1965's `(1.19, 0.675)`.)
* **G5 Grid self-convergence (`16` vs `24 cells/D` at `z/D = 1.96`): 0/2 PASS (combined).**
  Centreline stagnation pressure is tightly grid-converged (`Δp_stag = 0.75 %` at `PR = 1.42`, `0.23 %` at `PR = 3.57`, both well inside 5 %), while full-plate `C_F` shifts by `19.3 %` / `14.2 %` due to the outer-annulus acoustic sloshing above.
* **Stagnation bubble (recorded only, never gated):** Not detected (`p_max/p_stag = 1.000`) on any `n = 16` or `n = 24` run (weak off-axis `p_max/p_stag = 1.047` only on coarse `pr3.57_z1.96_n8`), while inward radial flow `u_r < -1 m/s` is recorded on all `PR = 3.57` runs.

Plots regenerated by `sweep.py`:
* `plots/stagnation_pressure.png` — `p_stag/p_0` vs `z/D` against Donaldson & Snedeker (1971) Fig. 15.
* `plots/radial_wall_pressure.png` — normalised radial wall-pressure profiles against Donaldson & Snedeker (1971) Fig. 14(a) and Fig. 13.
* `plots/normal_force_and_standoff.png` — `C_F` vs Lamont & Hunt (1980) Eq. (2), and first-shock-cell plate-shock location `z_TS/z_TM` vs Lamont & Hunt (1980) Fig. 8.

---

## 6. Where this test is weak

Stated honestly:

1. **Digitised rather than tabulated experimental data.** Neither Donaldson &
   Snedeker (1971) nor Lamont & Hunt (1980) tabulates the pressure profiles;
   all reference points were digitised from scanned journal figures (provenance
   and pixel-to-data uncertainty committed in `reference/`).
2. **Cartesian staircase / IBM plate representation.** The plate is represented
   by a sharp-interface ghost-cell immersed boundary (`cfd_ibm::Plane`) on a
   uniform Cartesian r–z grid. Although the normal plate aligns with the axial
   grid lines, arbitrary `z/D` stations (`1.96`, `7.32`) sit at sub-cell offsets
   between cell centres, and the ghost-cell reflection is first-order at the
   solid-fluid interface.
3. **Inviscid wall and inviscid jet (no wall-jet boundary layer, no turbulent
   shear-layer mixing).** `cfd_axisym` solves inviscid Euler equations only.
   There is no wall-jet boundary layer (so wall shear `τ_w` is absent) and no
   turbulent mixing of the free-jet shear layer. At large plate spacings
   (`z/D = 5, 7.32, 10`), turbulent mixing controls centreline total-pressure
   decay and radial jet spreading in the experiments; an inviscid Euler model
   cannot reproduce that decay and is expected to diverge from experiment in the
   far field.
4. **Stagnation bubble not gated and not expected.** Stagnation bubbles on
   perpendicular plates arise from weak nozzle-contour shocks and boundary-layer
   separation (Kalghatgi & Hunt 1976). An inviscid uniform-inflow simulation
   lacks both mechanisms; bubble metrics are recorded for transparency only.
5. **Perfect gas, constant `γ = 1.4`, flush sonic orifice.** No real-gas
   effects, no nozzle interior boundary layer or exit-plane radial non-uniformity.
6. **Minmod dissipation.** The default MUSCL minmod limiter is dissipative across
   multiple shock cells, smearing shocks over 2–4 cells.

---

## 7. Reproducing

```sh
# Build and run the full 14-case sweep split across two Mac minis:
mac-run --host auto --pull examples/bench_impinging_jet/out/json -- \
    'bash examples/bench_impinging_jet/run_sweep_mac.sh a'
mac-run --host auto --pull examples/bench_impinging_jet/out/json -- \
    'bash examples/bench_impinging_jet/run_sweep_mac.sh b'

# Re-derive verdicts, out/report.md, and plots from committed JSON:
~/.venvs/bench/bin/python examples/bench_impinging_jet/sweep.py
```
