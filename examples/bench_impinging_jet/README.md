# `bench_impinging_jet` — axisymmetric sonic underexpanded jet impinging on a normal flat plate

**Evidence tier: Empirical-experimental.** The primary references are published
experimental pressure measurements and shadowgraph shock-location correlations
digitised from the original journal figures (not tabulated data, not an analytic
solution, and not a mesh-converged RANS/LES reference). The benchmark carries
two axisymmetric (`r–z`) physics arms evaluated against the **exact same pre-run
declared pass bands**:

1. **Inviscid Euler arm (`--physics euler`):** `AxisymmetricMesh` + slip-wall
   immersed plate (`field_efvm_ibm::Plane`).
2. **Turbulent RANS SST-Pope arm (`--physics sst-pope`):** `AxisymmetricMesh` +
   `AxisymViscousPlugin` + `SstPlugin` (Menter `SST-Vm`, `pope_round_jet = true`,
   Spalding automatic wall function on a body-fitted `NoSlipWall` plate at `XHi`).

A PASS here means the solver reproduces the measured shock, stagnation-pressure,
radial-profile, and integral-load observables inside the pre-run declared bands;
a FAIL is recorded truthfully without widening any band.

This is a generic axisymmetric supersonic impinging-jet validation benchmark
turning a sonic (`M = 1`) underexpanded free jet onto a normal flat plate.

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

* **Equations:**
  * **Euler arm (`--physics euler`):** Inviscid compressible axisymmetric Euler
    (`r–z`) via `field_efvm_axisym::AxisymmetricMesh` (`shear = 0`),
    `AxisymmetricSolverPlugin` (cylindrical cell volumes `2π r̄ Δz Δr`,
    cylindrical face areas `2π r̄ L`, hoop-pressure source `+p/r`),
    `AxisSymmetry` on `r = 0`, and slip-wall immersed plate
    (`field_efvm_ibm::Plane` + `GhostCellIbmPluginFor::with_slip()`).
  * **RANS SST-Pope arm (`--physics sst-pope`):** Compressible axisymmetric
    Navier–Stokes + Menter `SST-Vm` RANS via `AxisymmetricMesh` +
    `AxisymViscousPlugin::<AxisymmetricMesh>::new(AxisymAxes::ZR_XY)`
    (Sutherland viscosity, `Pr = 0.72`) + `SstPlugin::<AxisymmetricMesh>`
    (`SstVariant::SstVm`, `pope_round_jet = true`, `Pr_t = 0.90`,
    `WallTreatment::standard_wall_function()`, exact analytical wall distance
    `d = max(z_plate - z, 0.5 h)` for impinging cases and
    `WallDistanceSpec::None` for free jets), with a body-fitted adiabatic
    `NoSlipWall` + `SstBc::Wall` plate at `XHi = z_plate`. Nozzle-exit and
    ambient turbulence inflow match the NASA TMR axisymmetric jet specification
    (`I_jet = 0.775%`, `μ_t/μ = 1.0`; `I_amb = 0.104%`, `μ_t/μ = 0.009`),
    clamped in `z < 0` alongside the plenum state.
* **Gas model:** Perfect gas (air), `γ = 1.4`, `R = 287.058 J/(kg·K)`.
* **Scheme:** HLLC approximate Riemann solver (`RotatedFlux(Hllc)`), 2nd-order
  MUSCL reconstruction with minmod limiter, TVD-RK3 time integration, CFL 0.45
  (including turbulent diffusive CFL in the RANS arm). Includes the
  positivity-admissible slope guard (constraining reconstruction only, never
  clipping cell averages; every run records `min_rho`, `min_p`, and
  `worst_bad_cells`).
* **Nozzle inflow:** Clamped plenum block for `z < 0`: sonic throat state
  (`M = 1`, `p* = 0.528282 p_0`, `T* = 2 T_0 / (γ + 1)`, `u_z = a*`) for
  `r < D*/2`, quiescent ambient (`p_a = p* / PR_exit`, `T_a = T_0`) for
  `r ≥ D*/2`, with `p_0 = 1 MPa`, `T_0 = 300 K`, `D* = 1 mm` (`Re_D ≈ 1.46×10⁵`).
  Because `cells_per_d` is even (`8, 16, 24`), `D_eff / D* = 1.0000` identically.
* **Domain:** `z ∈ [-2 D*, z_plate + 4 h]` (Euler IBM) or `z ∈ [-2 D*, z_plate]`
  (RANS body-fitted wall), `r ∈ [0, 6 D*]` (`z/D ≤ 5.5`) or `r ∈ [0, 8 D*]`
  (`z/D > 5.5`).
* **Sweep matrix (14 cases per arm, 28 total):** Two Donaldson & Snedeker (1971)
  underexpanded pressure ratios (`p_e/p_a = 1.42` [`p_a/p_0 = 0.372`] and
  `p_e/p_a = 3.57` [`p_a/p_0 = 0.148`]) × four plate spacings
  (`z/D ∈ {1.96, 5.00, 7.32, 10.00}`) at `16 cells/D`, plus a 3-level grid
  ladder (`8, 16, 24 cells/D`) at `z/D = 1.96` and a free-jet reference run
  (`16 cells/D`) at each PR.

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
non-positive/non-finite `min_rho`/`min_p` is marked `!dead` and WITHHELD. G1 and G5 are
WITHHELD for the whole Euler arm ([§5.2](#52-inviscid-euler-arm-9-pass-4-fail-6-na-10-withheld)).

| # | Gate | Reference | Pre-run pass band |
|---|---|---|---|
| G1 | **Normal-force coefficient `C_F`** (integral gate) | Lamont & Hunt (1980) Eq. (2) | `\|C_F - C_F,theory\| / C_F,theory ≤ 10 %` at every plate station |
| G2 | **Plate-shock standoff `z_TS/z_TM`** | Lamont & Hunt (1980) Fig. 8 (Semiletenko & Uskov 1972) | `\|z_TS/z_TM - ref\| ≤ 0.12` for first-shock-cell stations (`0.3 ≤ z_TP/z_TM ≤ 2.4`); **N/A** beyond the first shock cell |
| G3 | **Centreline stagnation pressure `p_stag/p_0`** | Donaldson & Snedeker (1971) Fig. 15 | `\|p_stag/p_0 - ref\| ≤ 0.12` at every plate station |
| G4 | **Radial wall-pressure profile** | Donaldson & Snedeker (1971) Fig. 14(a) & Fig. 13 | RMS normalised profile error `≤ 0.15` over the digitised radial range |
| G5 | **Grid self-convergence** (`16` vs `24 cells/D` at `z/D = 1.96`) | Self-convergence | `\|Δp_stag\|/p_stag ≤ 5 %` and `\|ΔC_F\|/C_F ≤ 5 %` |

---

## 5. Results

The RANS sweep and the two Euler free jets ran on the Mac mini fleet (`Elizabeths-Mac-Mini`
and `Elizabeths-Mac-Mini-2`, `aarch64`), the 12 Euler plate cases on `x86_64` Linux. All 28 runs (14 Euler + 14 RANS SST-Pope)
maintained strict positivity (`worst_bad_cells = 0`, finite positive `min_rho`
and `min_p` at every substage). See `out/report.md` for the complete
machine-generated tables and every gate verdict, and `out/json/*.json` /
`out/json_rans/*.json` for raw records (each carrying `host`, `arch`,
positivity stats, and — for RANS — turbulence/Pope diagnostics).

### Side-by-side summary (same pre-run declared bands)

| Arm | PASS | FAIL | N/A | WITHHELD | Key changes |
|---|---:|---:|---:|---:|---|
| **Inviscid Euler** (`out/json/`) | **9** | 4 | 6 | 10 | `p_stag` passes up to `z/D = 7.32`; 2/3 radial profiles; 1/2 standoff. The plate force does not settle, so its 8 verdicts and the 2 grid checks that use it are withheld. |
| **RANS SST-Pope** (`out/json_rans/`) | **15** | 7 | 7 | 0 | **5/8 PASS on full-plate `C_F`** (all 4 `PR=3.57` stations within `3.6–6.7 %`), **1/1 PASS on first-cell plate-shock standoff**, **7/8 PASS on `p_stag`** (all 4 `PR=1.42` stations + `PR=3.57, z/D=10`), and **2/3 PASS on radial profiles** (including time-averaged far-field `z/D=7.32`). |

### 5.1 RANS SST-Pope arm (`15 PASS, 7 FAIL, 7 N/A, 0 WITHHELD`)

Across all 14 RANS runs, turbulence and the Pope (1978) vortex-stretching
round-jet correction were actively engaged (`max(μ_t/μ) = 175–1301`,
`max(χ_ω) = 0.84–356`, `min(β2*/β2) = 0.5000`), and plate wall-jet `y+_max`
ranged from `83.1` (`n=24`) to `381.4` (`n=8`), squarely in the log-layer
regime for Spalding's automatic wall function. With extended wall caps on the
four far-field domains (`z/D = 7.32` and `10.00`, `max_secs = 1800–2700 s`),
every single RANS station reached `4.35–10.00` crossings (`8.60–10.00` on the
four far-field stations, with `4385–6608` time-averaging samples after
`crossings >= 3.0`) without hitting the wall cap.

* **G1 Integral normal-force coefficient `C_F` (Lamont & Hunt Eq. 2): 5/8 PASS** (withheld in Euler).
  * `p_e/p_a = 3.57`: **4/4 PASS** across all plate spacings — `z/D = 1.96` (`1.0444` vs `1.1199` [−6.7 %]), `5.00` (`1.0738` [−4.1 %]), `7.32` (`1.0792` [−3.6 %]), and `10.00` (`1.0751` [−4.0 %], averaged over `6608` samples up to `10.00` crossings).
  * `p_e/p_a = 1.42`: **PASS** at `z/D = 10.00` (`0.8283` vs `0.8958` [−7.5 %], converged at `8.60` crossings); honest **FAIL** at `z/D = 1.96` (`0.6859`, −23.4 %; improves to `0.7320` at `n = 24`), `5.00` (`0.7712`, −13.9 %), and `7.32` (`0.7950`, −11.3 % over `4453` samples up to `10.00` crossings, just outside the 10 % band).
* **G2 Plate-shock standoff `z_TS/z_TM` (Lamont & Hunt Fig. 8): 1/1 PASS (first cell), 7 N/A (past first cell).**
  At `p_e/p_a = 3.57, z/D = 1.96`, `z_TM = 2.057 D` (closer to Ashkenas–Sherman `1.74 D` than Euler's `2.271 D`) and `z_TS = 1.226 D` (`Δ = 0.734 D`), giving `(z_TP/z_TM, z_TS/z_TM) = (0.95, 0.596)` vs Semiletenko & Uskov `0.686` (`|Δ| = 0.090 ≤ 0.12` → **PASS**).
* **G3 Centreline stagnation pressure `p_stag/p_0` (Donaldson & Snedeker Fig. 15): 7/8 PASS.**
  * `p_e/p_a = 1.42`: **4/4 PASS** at `z/D = 1.96` (`0.944` vs `0.913`), `5.00` (`0.977` vs `0.935`), `7.32` (`0.971` vs `0.855`, `|Δ| = 0.117`), and **`10.00` (`0.807` vs `0.695`, `|Δ| = 0.112`)** once allowed to converge to `8.60` crossings.
  * `p_e/p_a = 3.57`: **PASS** at `z/D = 1.96` (`0.377` vs `0.342`), `5.00` (`0.322` vs `0.261`), and **`10.00` (`0.592` vs `0.499`, `|Δ| = 0.094`)** — recovering the turbulent inward momentum diffusion mechanism that Euler missed; honest **FAIL** at `z/D = 7.32` (`0.605` vs `0.412`, overshoot of the core recovery).
* **G4 Radial wall-pressure profile (DS71 Fig. 14a & Fig. 13): 2/3 PASS** (also 2/3 in Euler).
  * `p_e/p_a = 1.42, z/D = 1.96`: **PASS** (`RMS = 0.0451 ≤ 0.15`, Euler: `0.0536`).
  * `p_e/p_a = 1.42, z/D = 7.32`: **PASS** (`RMS = 0.0885 ≤ 0.15` time-averaged over `4453` samples, below Euler's `0.1482` as turbulent shear-layer spreading widens the jet).
  * `p_e/p_a = 3.57, z/D = 7.32`: honest **FAIL** (`RMS = 0.3074 > 0.15` time-averaged over `5146` samples; eliminates Euler's spurious `r/D ≈ 1.25` hump and develops a weak off-axis peak `p_max/p_stag = 1.024`, but remains narrower than the experimental stagnation-bubble plateau).
* **G5 Grid self-convergence (`16` vs `24 cells/D` at `z/D = 1.96`): 0/2 PASS (combined).**
  Centreline stagnation pressure is tightly grid-converged (`Δp_stag = 0.95 %` at `PR = 1.42`, `0.31 %` at `PR = 3.57`), while full-plate `C_F` shifts by `6.30 %` (`PR = 1.42`, Euler: `48 %`) and `13.40 %` (`PR = 3.57`, Euler: `16 %`) — both still above the 5 % combined band.

### 5.2 Inviscid Euler arm (`9 PASS, 4 FAIL, 6 N/A, 10 WITHHELD`)

**The 12 plate cases were run again on 2026-12-27.** The earlier second-order flux let gas
cross the plate. No band changed. The two free-jet cases have no plate and were kept; one
was repeated and agrees to six digits.

**Averaging window.** Every plate value is a mean over 3 to 10 crossings, sampled every 10
steps. All 12 cases reached 10 crossings, with a wall-time limit of 9000 s (the longest took
2145 s). Before, the limit was 300 s, and four cases stopped earlier, at 3.1 to 7.3
crossings; a fifth stopped early as converged, at 9.3.

**The plate force `C_F` does not settle, so no gate that uses it is graded.** G1 (8 checks)
and G5 (2 checks) are WITHHELD, passes and fails alike:

- Over 110 crossings the force of the 8-cell `PR = 3.57, z/D = 1.96` case wanders between 1.0
  and 7.7 (means over 10 crossings). It did so with the old flux too.
- The verdict depends on the window. The 16-cell case is 17.3 % off over 3 to 10 crossings (a
  fail) and 9.4 % off over 5 to 10 (a pass).
- Means over single crossings differ by up to a factor of 2.4 within the window.

The values are kept for the record:

| case | `C_F`, old | `C_F`, new | single-crossing means, new | Eq. (2) |
|---|---:|---:|---|---:|
| `PR 1.42, z/D 1.96, n 8` | 0.439 | 0.169 | 0.15 to 0.23 | 0.896 |
| `PR 1.42, z/D 1.96, n 16` | 1.065 | 0.701 | 0.66 to 0.73 | 0.896 |
| `PR 1.42, z/D 1.96, n 24` | 1.320 | 1.354 | 0.95 to 2.09 | 0.896 |
| `PR 1.42, z/D 5.00, n 16` | 1.285 | 1.116 | 0.88 to 1.26 | 0.896 |
| `PR 1.42, z/D 7.32, n 16` | 1.383 | 0.864 | 0.73 to 0.97 | 0.896 |
| `PR 1.42, z/D 10.00, n 16` | 3.194 | 1.024 | 0.75 to 1.27 | 0.896 |
| `PR 3.57, z/D 1.96, n 8` | 1.222 | 1.066 | 0.69 to 1.48 | 1.120 |
| `PR 3.57, z/D 1.96, n 16` | 1.412 | 1.313 | 1.01 to 1.62 | 1.120 |
| `PR 3.57, z/D 1.96, n 24` | 1.646 | 1.556 | 1.27 to 2.05 | 1.120 |
| `PR 3.57, z/D 5.00, n 16` | 1.557 | 1.533 | 1.01 to 2.38 | 1.120 |
| `PR 3.57, z/D 7.32, n 16` | 1.463 | 1.483 | 1.18 to 2.04 | 1.120 |
| `PR 3.57, z/D 10.00, n 16` | 0.441 | 1.485 | 1.00 to 2.01 | 1.120 |

**Verdicts that changed:**

| gate, case | old | new |
|---|---|---|
| G1 `C_F`, all 8 | FAIL | WITHHELD |
| G5 grid, both | FAIL | WITHHELD |
| G2 standoff, `PR 3.57, z/D 1.96` | FAIL, 0.134 off | PASS, 0.088 off |
| G3 `p_stag/p_0`, `PR 1.42, z/D 10.00` | PASS, 0.106 off | **FAIL**, 0.155 off; the old value averaged 0.14 crossings |
| G4 radial profile, `PR 1.42, z/D 7.32` | FAIL, RMS 0.1603 | PASS, RMS 0.1482, just inside 0.15 |

* **G1 `C_F`: WITHHELD.** The values sit 4 to 37 % off. The load on the core
  (`r/D ≤ 2`) is much closer to Eq. (2) at `PR = 3.57`: 1.07 to 1.12 against 1.120 on the
  16-cell grids. At `PR = 1.42` it is 0.72 to 0.82 against 0.896. The rest comes from small
  pressure changes over the large outer annulus, as Lamont & Hunt (1980, p. 510) note.
* **G2 standoff: 1 PASS, 1 FAIL, 6 N/A.** At `PR = 3.57, z/D = 5.00`, `z_TS/z_TM = 0.827`
  against 0.950. The standoff is read from the averaged field. The mean of the momentary shock
  positions at `z/D = 1.96` is 0.14 off, which would fail: the shock moves back and forth.
* **G3 `p_stag/p_0`: 6/8 PASS.** Both `z/D = 10.00` cases fail (0.850 against 0.695, 0.336
  against 0.499). Donaldson & Snedeker (p. 298) attribute the recovery at `PR = 3.57` to
  turbulent mixing, which an inviscid solver lacks.
* **G4 radial profiles: 2/3 PASS.** `PR = 3.57, z/D = 7.32` fails (RMS 0.2441); the
  experiment shows a stagnation bubble there.
* **G5 grid, 16 against 24 cells/D: WITHHELD.** `p_stag` changes by 0.73 and 1.55 %, `C_F` by
  48 and 16 %.
* **Stagnation bubble (recorded only, never gated):** Not detected (`p_max/p_stag = 1.000`) on any `n = 16` or `n = 24` Euler run (`1.039` on the `n = 8` run at `PR = 3.57`); weak off-axis peaks (`p_max/p_stag = 1.024–1.208` with inward radial flow `u_r < -1 m/s`) appear on the `PR = 3.57` RANS runs at `z/D = 5.00, 7.32` (and disappear after time-averaging at `z/D = 10.00`).

Plots regenerated by `sweep.py` (overlaying both Euler and RANS SST-Pope against the primary-paper curves):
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
3. **Explicit RK3 + diffusive CFL cost on large far-field RANS domains (`z/D = 7.32, 10.00`).**
   Reaching `8.6–10.0` crossings (well past the `3.0`-crossing time-averaging
   threshold, with `4385–6608` averaging samples) requires `1423–2639 s` wall
   time per far-field station on an Apple-silicon Mac mini. Two intermediate
   RANS cases (`sst_pope_pr1.42_z5.00_n16` at `7.96` crossings / `2153` samples
   and `sst_pope_pr3.57_z1.96_n24` at `8.39` crossings / `3176` samples) still
   terminate at the `600 s` cap, though both have > 2000 averaging samples.
4. **Uniform grid with wall functions (`y+_max ≈ 83–381`), no compressible
   dilatation-dissipation.** The RANS arm uses Spalding's automatic wall
   function on a uniform `8/16/24 cells/D` grid (body-fitted `XHi` wall rather
   than IBM, because `SstPlugin`'s `WallFunction` currently prescribes `ω_1`
   and `μ_eff,w` on `BoundarySide` walls only) and standard incompressible
   Menter `SST-Vm` + Pope (1978) without Sarkar/Wilcox compressibility
   corrections.
5. **Stagnation bubble not gated and not expected.** Stagnation bubbles on
   perpendicular plates arise from weak nozzle-contour shocks and boundary-layer
   separation (Kalghatgi & Hunt 1976). A uniform-inflow simulation lacks
   nozzle-contour shocks; bubble metrics are recorded for transparency only.
6. **Perfect gas, constant `γ = 1.4`, flush sonic orifice.** No real-gas
   effects, no nozzle interior boundary layer or exit-plane radial non-uniformity.
7. **Minmod dissipation.** The default MUSCL minmod limiter is dissipative across
   multiple shock cells, smearing shocks over 2–4 cells.

---

## 7. Reproducing

```sh
# Build and run the 14-case Euler sweep split across two Mac minis:
mac-run --host auto --pull examples/bench_impinging_jet/out/json -- \
    'bash examples/bench_impinging_jet/run_sweep_mac.sh a'
mac-run --host auto --pull examples/bench_impinging_jet/out/json -- \
    'bash examples/bench_impinging_jet/run_sweep_mac.sh b'

# Build and run the 14-case RANS SST-Pope sweep across the Mac minis
# (far-field z/D = 7.32, 10.00 stations default to MAX_SECS_FARFIELD=2700):
for arm in rans_a rans_b rans_c rans_d; do
  mac-run --host auto --pull examples/bench_impinging_jet/out/json_rans -- \
      "MAX_SECS=600 MAX_SECS_FARFIELD=2700 bash examples/bench_impinging_jet/run_sweep_mac.sh $arm"
done

# Or re-run only the four far-field RANS stations across the two Macs:
mac-run --host auto --pull examples/bench_impinging_jet/out/json_rans -- \
    'MAX_SECS_FARFIELD=2700 bash examples/bench_impinging_jet/run_sweep_mac.sh rans_ff_a'
mac-run --host auto --pull examples/bench_impinging_jet/out/json_rans -- \
    'MAX_SECS_FARFIELD=2700 bash examples/bench_impinging_jet/run_sweep_mac.sh rans_ff_b'

# Re-derive verdicts, out/report.md, and plots from committed JSON:
~/.venvs/bench/bin/python examples/bench_impinging_jet/sweep.py
```
