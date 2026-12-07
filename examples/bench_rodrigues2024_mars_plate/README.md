# `bench_rodrigues2024_mars_plate` — Axisymmetric Mars-Pressure Supersonic Impinging Jet (Rodrigues et al. 2024)

**Evidence tier: Empirical-experimental.** The primary reference is a NASA
Plume–Surface Interaction (PSI) ground test conducted in the 20-ft vacuum
chamber at NASA Marshall Space Flight Center under Martian-relevant ambient
pressure (`P_a ≈ 600–640 Pa`), published in Rodrigues et al. (2024), NASA NTRS
20240007236. Plate pressures at `x'/D_e = 1.4` vs dimensionless altitude `h/D_e`
were digitised directly from the native embedded raster of Fig. 5 in the NTRS
PDF with full pixel-calibration provenance and uncertainty budget. A PASS here
means the inviscid axisymmetric (`r–z`) Euler solver with uniform supersonic
nozzle-exit inflow reproduces the measured impingement-pressure trends and
shock-structure transition inside the pre-run declared bands; a FAIL reflects
honest physical limitations of the inviscid uniform-inflow model (no nozzle
boundary layer, no turbulent shear-layer mixing, no wall-jet viscosity).

---

## 1. Test Case and Scope

### In-scope: Underexpanded jet (`ṁ = 8.1 g/s`, Table 1)

From Rodrigues et al. (2024), Section II and Table 1 (p. 3):

* **Nozzle:** Supersonic converging–diverging nozzle with area ratio
  `A/A* = 31.7` and exit diameter `D_e = 1.38 cm` (`0.0138 m`).
* **Test gas:** Heated nitrogen (`N₂`, premixed with trace `NO` for PLIF;
  modelled as calorically perfect `N₂`, `γ = 1.4`, `R = 296.803 J/(kg·K)`).
  At `T_0 = 501–505 K` and `T_e ≈ 76 K`, `N₂` vibrational excitation is
  negligible (`Θ_v = 3395 K`).
* **Exact isentropic nozzle exit state** (for `A/A* = 31.7`, `γ = 1.4`):
  `M_e = 5.3021` (paper reports `≈ 5.3`), `T_e/T_0 = 0.15100`,
  `P_e/P_0 = 1.3380 × 10⁻³`, giving `P_e ≈ 1290–1295 Pa`, `T_e ≈ 75.7–76.3 K`,
  `u_e ≈ 940–944 m/s`, and `ṁ = 8.04–8.10 g/s` (matching Table 1's `8.1 g/s`).
* **Ambient environment:** Quiescent chamber gas at `T_a = 300 K` and Table 1
  midpoint ambient pressure `P_a = 616–623 Pa` (`P_e/P_a ≈ 2.08–2.10`, mildly
  underexpanded).
* **Altitudes:** Six dimensionless nozzle-to-plate spacings
  `h/D_e ∈ {10, 8, 5, 4, 3, 2}`:

| `h/D_e` | `P_0` [Pa] | `T_0` [K] | `P_a` range [Pa] | `P_a` mid [Pa] | `P_e/P_a` | Fig. 5 `P(x'/D_e=1.4)` [Pa] |
|---:|---:|---:|---|---:|---:|---:|
| 10 | `9.68e5` | 504 | 605 – 641 | 623.0 | 2.079 | `4788.8 ± 20.2` |
| 8 | `9.67e5` | 504 | 599 – 635 | 617.0 | 2.097 | `1060.1 ± 20.2` |
| 5 | `9.64e5` | 505 | 598 – 640 | 619.0 | 2.084 | `1738.9 ± 20.2` |
| 4 | `9.64e5` | 503 | 602 – 638 | 620.0 | 2.080 | `2319.4 ± 20.2` |
| 3 | `9.67e5` | 501 | 597 – 635 | 616.0 | 2.100 | `3932.9 ± 20.2` |
| 2 | `9.65e5` | 503 | 601 – 639 | 620.0 | 2.082 | `6746.7 ± 20.2` |

### Explicitly out of scope: Overexpanded jet (`ṁ = 0.32 g/s`)

Table 1 also lists an overexpanded condition (`ṁ = 0.32 g/s`,
`P_0 ≈ 3.80–3.83 × 10⁴ Pa`, `P_a ≈ 586–604 Pa`, `h/D_e = 10` and `3`).
Rodrigues et al. (Section III.B, Figs. 6–7) show that this condition suffers
significant **flow separation upstream of the nozzle exit**, producing a
highly collimated laminar unsteady jet with a normal shock inside the nozzle.
Because our boundary condition models the nozzle exit as a **uniform supersonic
inflow** without simulating the internal nozzle boundary layer and separation
shock, the `0.32 g/s` overexpanded case is explicitly **out of scope**.

---

## 2. Physics and Numerics

* **Formulation:** Inviscid compressible axisymmetric Euler (`r–z`) via
  `cfd_axisym::AxisymmetricMesh` (`shear = 0`), `AxisymmetricSolverPlugin`
  (cylindrical cell volumes `2π r̄ Δz Δr`, cylindrical face areas `2π r̄ L`,
  hoop-pressure source `+p/r`), `AxisSymmetry` on `r = 0`.
* **Nozzle-exit boundary condition:** **Uniform supersonic inflow** at
  `z = 0, r < D_e/2` (`M_e = 5.3021`, `u_r = 0`), imposed by overwriting the
  `XLo` ghost cells for `r < D_e/2` immediately after `BoundaryPlugin` fills
  `PressureOutlet { p: P_a }` for the surrounding ambient plane `r ≥ D_e/2`.
* **Impingement plate:** Exact domain-aligned `SlipWall` at `BoundarySide::XHi`
  (`z = h`). Because every `h/D_e` is an integer and `cells_per_de` is even
  (`8, 16, 24`), both the plate face (`z = h`) and the nozzle exit diameter
  (`D_eff / D_e = 1.0000`) align exactly with grid lines.
* **Domain:** `z ∈ [0, h]`, `r ∈ [0, 6 D_e]` (`h/D_e ≤ 5`) or
  `r ∈ [0, 7 D_e]` (`h/D_e ≥ 8`), with `PressureOutlet { p: P_a }` at
  `r = R_max`.
* **Scheme:** HLLC approximate Riemann solver (`RotatedFlux(Hllc)`), 2nd-order
  MUSCL reconstruction with minmod limiter, positivity-admissible slope guard
  (constraining reconstruction only, never clipping cell averages), TVD-RK3
  time integration, CFL `0.45`.
* **Time averaging:** Plate pressure, radial velocity, centreline profiles, and
  (on `n = 24`) 2-D flowfields are time-averaged every 10 steps for
  `crossings ≥ 3.0` (`t_cross = (h + R_max) / u_e`), up to `10.0` crossings
  or steady-state convergence (`< 0.2%` drift over 600 steps after 5 crossings).
* **Sweep matrix:** All 6 altitudes × 3 grid resolutions
  (`cells_per_de ∈ {8, 16, 24}`) = **18 runs**, split across 4 arms on the Mac
  mini fleet (`mini-1` and `mini-2`).

---

## 3. Digitisation Provenance (Fig. 5)

All Fig. 5 data points in `reference/rodrigues2024_fig5.csv` and
`reference/digitised_reference.json` were extracted directly from the native
embedded raster image (`xref=35`, `1377 × 462 px`, zero resampling) of page 7
in `ntrs_20240007236.pdf` by `reference/digitise_rodrigues2024.py`:

* **Axis calibration:** All 13 major x-ticks (`h/D_e = 0..12`) and 8 major
  y-ticks (`P = 0..7000 Pa`) detected from the printed axis lines (`y = 372.5`,
  `x = 115.0`).
  * Horizontal scale: `103.7995 px / (h/D_e)`, max tick residual `0.217 px`
    (`0.00209` in `h/D_e`).
  * Vertical scale: `-0.050821 px / Pa` (`19.677 Pa/px`), max tick residual
    `0.232 px` (`4.57 Pa`).
* **Marker localisation:** Hollow-square centroids detected at all six
  altitudes; every digitised x-coordinate falls within `0.008` of its integer
  `h/D_e` (`1.9982, 3.0001, 3.9924, 4.9944, 8.0002, 10.0040`).
* **Uncertainty budget:** Combining a conservative `±1.0 px` marker centroid
  uncertainty with the axis linear-fit max residual in quadrature yields
  **`±20.2 Pa`** in pressure and **`±0.0099`** in `h/D_e`.

---

## 4. Pre-Run Declared Gates

All verdicts are computed by `sweep.py` from committed JSON records; the Rust
binary emits raw measurements only.

| Gate | Observable | Reference / Criterion | Pass band |
|---|---|---|---|
| **G0** | Positivity & completeness | All 18 runs (`6 altitudes × 3 grids`) | `18/18` alive, `worst_bad_cells = 0`, finite `min_rho > 0`, `min_p > 0` |
| **G1** | Non-monotonic jump at `h/D_e = 10` vs `8` (`x'/D_e = 1.4`, `n = 24`) | Rodrigues et al. Fig. 5 (`4789` vs `1060 Pa`, `4.52×`) | `P_sim(10) / P_sim(8) > 1.20` |
| **G2** | Monotonic rise `h/D_e = 8 → 5 → 4 → 3 → 2` (`x'/D_e = 1.4`, `n = 24`) | Rodrigues et al. Fig. 5 (`1060 < 1739 < 2319 < 3933 < 6747 Pa`) | Strictly increasing sequence |
| **G3-h\*** | Quantitative `P(x'/D_e = 1.4)` at each altitude (`n = 24`) | Digitised Fig. 5 (`±20.2 Pa`) | `\|P_sim - P_exp\| / P_exp ≤ 30%` |
| **G4-h\*** | Grid self-convergence (`n = 16` vs `n = 24`) at each altitude | Self-convergence | `\|P(24) - P(16)\| / P(24) ≤ 10%` |
| **G5** | Low-pressure suction region (`p_min < 0.95 P_a`, `r/D_e ≤ 5`, `n = 24`) | Rodrigues et al. Fig. 4 (present at all 6 altitudes) | `6/6` altitudes |

---

## 5. Results

The full 18-case sweep (`6 altitudes × 3 grids: 8, 16, 24 cells/D_e`) ran on
the Mac mini fleet (`Elizabeths-Mac-Mini` and `Elizabeths-Mac-Mini-2`,
`aarch64`, 4 concurrent arms, ~27 min total wall clock; heaviest single case
`h10_n24` took `817.9 s` for `48,807` steps and `10.00` crossings). All 18 runs
reached `10.00` crossings with strict positivity (`worst_bad_cells = 0`, finite
positive `min_rho` and `min_p` at every substage). See `out/report.md` for the
complete machine-generated table and `out/json/*.json` for raw records.

**Headline verdicts (`6 PASS`, `10 FAIL`, `0 WITHHELD`):**

* **G0 Positivity & completeness: PASS (`18/18` alive, `worst_bad_cells = 0`).**
  Global plate momentum balance on the finest grid (`n = 24`) matches Lamont &
  Hunt (1980) Eq. (2) (`C_F,theory = 0.0534`) within `1.2–10.1%` across all six
  altitudes (`C_F / C_F,theory = 1.012–1.101`).
* **G5 Low-pressure suction region: PASS (`6/6` altitudes).**
  Every altitude reproduces the lifted wall-jet and sub-ambient suction trough
  (`p_min = 26–129 Pa < P_a ≈ 620 Pa`) at `r/D_e = 2.98–3.44`, matching the
  suction-region location (`|x'/D_e| ≈ 3–4`) observed at all six altitudes in
  Rodrigues et al. Fig. 4.
* **G4 Grid self-convergence (`n = 16` vs `n = 24`): `4/6 PASS`, `2/6 FAIL`.**
  Tight convergence at `h/D_e = 8` (`1.4%`), `5` (`8.5%`), `4` (`1.4%`), and
  `3` (`8.1%`); marginally outside the `10%` band at `h/D_e = 10` (`11.4%`,
  unsteady shock oscillation) and `h/D_e = 2` (`11.0%`, steep radial pressure
  gradient at `r/D_e = 1.4`).
* **G1 Non-monotonic jump at `h/D_e = 10` vs `8` (`x'/D_e = 1.4`): honest FAIL.**
  Measured `1023.9 Pa` (`h/D_e = 10`) vs `1832.8 Pa` (`h/D_e = 8`), ratio
  `0.56×` (experiment: `4788.8` vs `1060.1 Pa`, `4.52×`).
* **G2 Monotonic rise `h/D_e = 8 → 5 → 4 → 3 → 2` & G3 quantitative `P(x'/D_e = 1.4)`: honest FAIL (`0/6` within `±30%`).**
  Simulated `P(x'/D_e = 1.4)` on `n = 24` is `1024, 1833, 2458, 1400, 981, 725 Pa`
  for `h/D_e = 10, 8, 5, 4, 3, 2` vs experimental `4789, 1060, 1739, 2319, 3933, 6747 Pa`.

**Physical diagnosis from numerical Schlieren (`plots/shock_structure_vs_plif.png`) vs PLIF (Fig. 3):**

The 2-D numerical Schlieren maps (`log(1 + |∇ρ|)` with `M = 1` sonic contour)
directly expose why the **uniform parallel supersonic inflow (`u_r = 0`)**
misses `P(x'/D_e = 1.4)` and the `h/D_e = 10` Mach-disk jump despite conserving
global momentum (`C_F/C_F,th = 1.01–1.10`) and capturing the lifted wall-jet
and suction region:

1. **Plume width is ~2× narrower without nozzle exit divergence.** In Rodrigues
   et al. Fig. 3, the real NASA MSFC diverging nozzle flares outward, expanding
   the plume barrel to `r/D_e ≈ 2.0–2.5` so that `x'/D_e = 1.4` sits *inside*
   the high-pressure jet core (with double-peak ridges at `|x'/D_e| ≈ 2.1`).
   Under parallel uniform inflow (`u_r = 0`, `M_e = 5.302`, `P_e/P_a = 2.09`),
   the Prandtl–Meyer exit turning angle is only `~4.5°`, keeping the barrel
   collimated to `r/D_e ≈ 0.9–1.0` (producing a double-peaked plate profile at
   `r/D_e = 0.77–0.85` for `h/D_e = 4, 5`). Consequently `x'/D_e = 1.4` lies
   *outside* the jet boundary in the steep wall-jet expansion tail (explaining
   both why `P(1.4)` drops toward `P_a` as `h/D_e → 2` and why centreline
   stagnation pressures reach `11.8–44.7 kPa`, consistent with the over-ranged
   `> 2.7 kPa` centre transducers in the paper).
2. **Regular shock reflection rather than a free Mach disk at `h/D_e = 10`.**
   With parallel `M_e = 5.302` at `P_e/P_a = 2.09`, the intercepting barrel
   shock undergoes regular reflection near `z/D_e ≈ 5.5` and enters a second
   shock cell without forming a free Mach disk before `h/D_e = 10`, whereas
   conical divergence in the experimental nozzle increases the oblique-shock
   deflection and triggers a Mach disk at `h/D_e = 10`.

Plots regenerated by `sweep.py`:
* `plots/plate_pressure_vs_altitude.png` — `P(x'/D_e = 1.4)` vs `h/D_e` across
  all 3 grids (`8, 16, 24 cells/D_e`) against digitised Rodrigues et al. Fig. 5.
* `plots/radial_plate_pressure.png` — 6-panel radial plate pressure profiles
  `P(r/D_e)` showing centreline stagnation, double-peaked structure (`h/D_e = 4, 5`),
  suction trough (`r/D_e ≈ 3.0–3.4`), and the `x'/D_e = 1.4` Fig. 5 marker.
* `plots/shock_structure_vs_plif.png` — 6-panel axisymmetric numerical
  Schlieren (`log|∇ρ|`) + `M = 1` sonic contour on `n = 24` laid out to match
  Rodrigues et al. Fig. 3(a)–(f).

---

## 6. Where This Test Is Weak

Stated honestly:

1. **Uniform supersonic nozzle-exit inflow.** The real NASA nozzle has an
   internal laminar/turbulent boundary layer, slight radial exit divergence
   (conical/contoured wall), and weak internal shock waves ("nozzle reflection
   point" visible in Rodrigues et al. Fig. 2). A uniform top-hat `M_e = 5.302`
   inflow omits these exit-plane non-uniformities, which can shift shock-cell
   wavelength and the exact `h/D_e` transition between an oblique stagnation
   shock and a free Mach disk.
2. **Inviscid axisymmetric Euler (`cfd_axisym` has no viscous stress terms).**
   There is no shear-layer turbulent mixing, no wall-jet boundary layer, and
   no viscous separation (lifted wall-jet detachment in Fig. 3 is driven by
   adverse pressure gradient + boundary-layer interaction).
3. **Single-species `N₂` into `N₂` rather than `N₂` (+NO) into ambient air.**
   The experiment exhausted heated `N₂` into a room-temperature air vacuum
   chamber (`R_air = 287.06` vs `R_N2 = 296.80 J/(kg·K)`, a `3.4%` gas-constant
   difference in the ambient gas).
4. **Chamber pressure drift during each run.** Table 1 reports `P_a` drifting
   by `~36–42 Pa` (`~6%`) over each run as jet mass entered the vacuum chamber;
   we simulate at the Table 1 midpoint `P_a`.
5. **MUSCL minmod dissipation.** Default minmod smears oblique and normal
   shocks over 2–4 cells, especially on the coarsest `n = 8` grid.
6. **Overexpanded `0.32 g/s` regime excluded.** Nozzle-exit separation requires
   internal-nozzle viscous simulation and is outside the scope of a uniform
   supersonic-inflow benchmark.

---

## 7. Reproducing

```sh
# Run the 18-case sweep split across 4 arms on the Mac mini fleet:
for arm in a b c d; do
    mac-run --host auto --pull examples/bench_rodrigues2024_mars_plate/out -- \
        "bash examples/bench_rodrigues2024_mars_plate/run_sweep_mac.sh $arm" &
done
wait

# Re-derive verdicts, out/report.md, and plots from committed JSON + field dumps:
~/.venvs/bench/bin/python examples/bench_rodrigues2024_mars_plate/sweep.py
```
