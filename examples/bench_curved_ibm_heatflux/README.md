# `bench_curved_ibm_heatflux` — Curved-Body Isothermal Ghost-Cell IBM Wall Heat-Flux Validation (Mach 6–8 Cylinder)

**Notice, 2026-12-26:** The one second-order value quoted under the limitations (`p0` = 90.3 Pa, warm arm, `R/dx = 20`) was made with gas crossing the cylinder faces, a fault of the second-order flux; all 12 recorded cases are first order and not affected by it.

**Status:** VALIDATION — **FAIL recorded, by design (6 PASS, 5 FAIL of 11 pre-declared gates; no pass bands changed)**
**Evidence tier:** Published simulation + analytical (Kitamura et al. 2010 AIAA J 48(4):763–776 Sec. IV; Klopfer & Yee 1988 AIAA 88-0233 $\text{Re}_{\text{cell}} \le 3$; Fay & Riddell 1958 JAS 25(2):73–85 Eq. 63; Kemp, Rose & Detra 1959 JAS 26(7):421–430 / Lees 1956; Billig 1967 JSR 4(6):822–823)
**Platform:** `x86_64` Linux, release build, one core per case · **Date:** 2026-12-26 · **All 12 cases ran until steady** by the test of `sweep.py`; the warm-arm heat flux still falls about 2% per flow-through at that point.

---

## Headline Verdict

Across a 12-case sweep (two 4-level Cartesian grid ladders $R/\Delta x \in \{10, 20, 40, 80\}$ plus L3 flux-scheme cross-checks with `AUSM+-up`, `Rusanov`, and `HLLC`, all using stock `cfd_ibm::IsothermalGhostCellIbmPlugin`):

- **Arm A (Kitamura et al. 2010 cold-wall cylinder: $M_\infty = 8.1, r = 20\text{ mm}, P_\infty = 370.7\text{ Pa}, T_\infty = 63.73\text{ K}, T_w = 300\text{ K}, \text{Re}_r = 1.255\times 10^5$): 2 PASS, 3 FAIL of 5.**
  **The heat flux of this arm is not a prediction.** The finest grid has `Re_cell = 1568` where about 3 is needed, and $\Delta x$ is 4.4 times the stagnation boundary layer. `q0` doubles with every grid doubling (`8.2, 16.4, 32.5, 64.1 kW/m²`): it measures the cell size. That `64.1 kW/m²` is 65% below Fay–Riddell (`180.70 kW/m²`) means only that the grid is too coarse, and the same holds for the integrated heat. Steadiness and symmetry (`A1`) and stagnation pressure (`A2`, 3.8% below Rayleigh–Pitot) pass.
- **Arm B (warm-wall cylinder resolved to Klopfer–Yee: $M_\infty = 6.0, r = 20\text{ mm}, T_\infty = 100\text{ K}, T_0 = 820\text{ K}, T_w = 550\text{ K}, \text{Re}_r = 240$): 4 PASS, 2 FAIL of 6.**
  At `R/dx = 80` (`Re_cell = 3.0`), `p0` is 0.9% below Rayleigh–Pitot and `q0 = 4.16 kW/m²` is 2.7% below 2-D Fay–Riddell (`4.28 kW/m²`), 3.6% above the next coarser grid. `q0` was still falling about 2% per flow-through when the run stopped, about 5.5% below when extrapolated. The heat flux through single staircase faces scatters too much (`B4`), and the pressure on the shoulder is above modified Newtonian theory (`B5`), which is the wrong reference at this Reynolds number.

### What changed from the sweep of 2026-12-07

That sweep used older code, and four of its cases stopped on a run-time cap after 0.16 to 1.46 flow-throughs instead of the 8 asked for. The bands are the same.

| Gate | Old | New | Reason |
|---|---|---|---|
| `A1` steadiness, symmetry | PASS, `sym_q` 0.0458 | PASS, 0.0361 | Steady in both |
| `A2` stagnation pressure | PASS, 4.2% | PASS, 3.8% | Steady in both; small effect of the new wall treatment |
| `A3` stagnation heat flux | FAIL, 64.8% | FAIL, 64.5% | Grid too coarse in both |
| `A4` cell Reynolds number | FAIL, 1568 | FAIL, 1568 | Follows from the grid |
| `A5` shoulder heat flux | FAIL, 0.2245 | FAIL, 0.2222 | Grid too coarse in both |
| `B1` steadiness, symmetry | FAIL, 0.16 flow-throughs | **PASS**, steady at 8.06 | The run was given enough time |
| `B2` stagnation pressure | FAIL, 6.1%, grid change 3.6% | **PASS**, 0.9%, 2.2% | The old `R/dx` 40 and 80 flows were still starting up |
| `B3` cell Reynolds number | PASS, 3.0 | PASS, 3.0 | Follows from the grid |
| `B4` face ripple | PASS, 0.1423 | **FAIL**, 0.2166 | The wall flux changed, see below |
| `B5` shoulder pressure | FAIL, 0.0815 | FAIL, 0.1004 | The old value was that of a flow still starting up, see below |
| `B6` stagnation heat flux | FAIL, +341%, grid change 64% | **PASS**, -2.7%, 3.6% | Start-up heating: `q0` was 18.9 and is 4.16 kW/m², still falling about 2% per flow-through (about -5.5% when extrapolated) |

- **`B1`, `B2`, `B6` pass because the runs are long enough, not because of the code.** The present code stopped at 0.15 flow-throughs also gives 19.0 kW/m². The two warm cases that were steady in both sweeps (`R/dx` 10 and 20) changed `q0` by about 1%.
- **`B4` fails because of the code, not the run time.** Since `fccd87d9` the flux through a cold-wall face takes the wall to lie at the cell face, half a cell from the fluid centre, wherever the true surface is. The older flux used the mirrored solid cell, which partly cancelled the staircase error. The ripple is 0.203 at 0.15 flow-throughs, 0.214 at 0.39 and 0.217 when steady. It does not fall with resolution (0.307, 0.214, 0.204, 0.217).
- **`B5` was better by accident.** At 0.16 flow-throughs the pressure on the shoulder had not built up. The steady grid ladder falls smoothly (0.154, 0.129, 0.111, 0.100), and its two coarse values are those of the old sweep, which were steady too. What remains is pressure above modified Newtonian theory: by 0.16 `p0` at 60° and 0.18 at 75°.
- **`B5` compares with a theory that does not hold at this Reynolds number.** A separate body-fitted Navier–Stokes solution (wall-aligned grid, second order, not part of this repository) shows the same excess, as a fraction of `p0`:

  | Flow | 60° | 75° |
  |---|---:|---:|
  | Body-fitted, no viscosity | 0.063 | 0.085 |
  | Body-fitted, $\text{Re}_r = 2400$ | 0.096 | 0.125 |
  | Body-fitted, $\text{Re}_r = 240$ | 0.144 | 0.173 |
  | This benchmark, $\text{Re}_r = 240$, `R/dx = 80` | 0.160 | 0.183 |

  About half of it is there without viscosity, and the rest grows as the Reynolds number falls. At the same probe distance the benchmark agrees with that solution to 0.013 `p0` at every angle checked from 15° to 75°. The body-fitted solution itself has an RMS of 0.0955, above the band of 0.08: **a correct solver fails `B5` here.** The band and the FAIL are kept, as they were fixed before the runs.

---

## Quantified Staircase Ripple & Shoulder-Expansion Findings (Before Fay–Riddell)

1. **Staircase geometry and face-flux sawtooth:** Over the forebody $|\theta| \le 75^\circ$, the solid–fluid staircase perimeter is `1.299–1.318×` the analytic cylinder arc length (the limit is $4/\pi = 1.2732$). The conductive flux through the faces splits into distinct branches, with an RMS ripple of `20%` to `44%` of `q0` on Arm B and `115%` to `213%` on the unresolved Arm A. Sampling at markers `1.5 dx` off the wall is much smoother (`0.74%` and `2.07%` at `R/dx = 80`), but on Arm B its ripple doubles with every refinement (`0.26%, 0.50%, 0.93%, 2.07%`). Use the markers for local heat flux.
2. **Shoulder heating ($q(\theta)/q_0$ against Lees 1956 / Kemp–Rose–Detra 1959):** On Arm B, `shoulder_q_rms = 0.0466–0.0773` in all six cases, inside the `<= 0.12` band, with no mean bias at `R/dx = 80` (`-0.001`). On the unresolved Arm A it is `0.2222` at best.
3. **Flux schemes on Arm A at `R/dx = 40`:** `AUSM+-up`, `Rusanov` and `HLLC` give `q0 = 32.5, 34.0, 28.8 kW/m²`. `HLLC` has a carbuncle: `p0` falls to `22.7 kPa` and the flow is not symmetric (`sym_p = 0.33`). The very low `Rusanov` value of the old sweep (`1.9 kW/m²`) came from the old cold ghost states and is gone.
4. **Cost of the explicit time step:** `Re_cell = 3` at $\text{Re}_r = 240$ takes about 11,867 steps per flow-through, 95,600 steps and 6.5 hours on one core. At Kitamura's $\text{Re}_r = 1.25\times 10^5$ a uniform grid would need $R/\Delta x \gtrsim 42{,}000$, which is out of reach. Arm A needs implicit or local time stepping and near-wall stretched, body-fitted or anisotropic grids.

---

## How to Run

```bash
python3 examples/bench_curved_ibm_heatflux/reference_table.py          # regenerate primary-source analytical tables
python3 examples/bench_curved_ibm_heatflux/sweep.py --plan             # print 12-case matrix & pre-declared bands
python3 examples/bench_curved_ibm_heatflux/sweep.py --build            # release build on the runners
python3 examples/bench_curved_ibm_heatflux/sweep.py --run --host auto --workers 2
uv run --with matplotlib --with numpy python3 examples/bench_curved_ibm_heatflux/sweep.py --plot
```

The run-time caps (`max_secs`) in `sweep.py` were raised on 2026-12-26 so that every case can reach a steady state: from 120–1800 s to 600–72,000 s, at least three times the run times below. They limit the run time and are not gates; nothing else in `sweep.py` changed. The recorded runs used caps of 18,000 s, and 40,000 s for `warm_ausm_r80`.

---

## 1. Pre-Declared Gate Ledger

All pass bands were fixed in [`sweep.py`](sweep.py) before running the solver and were not widened.

### Arm A — Kitamura et al. (2010) Exact Cold-Wall Mach 8.1 Cylinder (`kit_ausm_r80`)

| Gate | Verdict | Measured | Pre-declared Pass Band |
|---|---|---|---|
| `A1_steadiness_and_symmetry` | **PASS** | `stop=steady`, `sym_p=0.00627`, `sym_q=0.0361` | `steady`, `sym_p <= 0.02`, `sym_q <= 0.05` |
| `A2_stagnation_pressure` | **PASS** | `p0=30.29 kPa` (`-3.80%` vs RP `31.49 kPa`) | `|err vs RP| <= 5%` |
| `A3_stagnation_heatflux_fr` | **FAIL** | `q0=64.11 kW/m²` (`-64.5%` vs FR, `inc=49.3%`) | `|err vs FR| <= 15%`, `|q80-q40|/q80 <= 10%` |
| `A4_klopfer_yee_re_cell` | **FAIL** | `Re_cell = 1568.4` | `Re_cell <= 3.0` (Klopfer & Yee 1988) |
| `A5_shoulder_expansion_and_ripple` | **FAIL** | `shQ=0.2222`, `mRip=0.0074` | `shQ <= 0.12`, `mRip <= 0.05` |

### Arm B — Warm-Wall Klopfer–Yee-Resolved Mach 6.0 Cylinder (`warm_ausm_r80`)

| Gate | Verdict | Measured | Pre-declared Pass Band |
|---|---|---|---|
| `B1_steadiness_and_symmetry` | **PASS** | `stop=steady (8.06 FT)`, `sym_p=2.3e-15`, `clamped=0` | `steady`, `sym_p <= 0.02`, `sym_q <= 0.05`, `clamped=0` |
| `B2_stagnation_pressure` | **PASS** | `p0=91.35 Pa` (`-0.86%` vs RP `92.15 Pa`, `inc=2.23%`) | `|err vs RP| <= 8%`, `|p80-p40|/p80 <= 3%` |
| `B3_klopfer_yee_re_cell` | **PASS** | `Re_cell = 3.00` | `Re_cell <= 3.0` (Klopfer & Yee 1988) |
| `B4_staircase_ripple` | **FAIL** | `mRip=0.0207`, `sRip=0.2166` | `mRip <= 0.05`, `sRip <= 0.15` |
| `B5_shoulder_expansion_profile` | **FAIL** | `shP=0.1004`, `shQ=0.0552` (`bias=-0.0010`) | `shP <= 0.08`, `shQ <= 0.12` |
| `B6_stagnation_heatflux_and_grid_conv` | **PASS** | `q0=4.163 kW/m²` (`-2.7%` vs FR, `inc=3.6%`); still falling about 2% per flow-through, about `-5.5%` when extrapolated | `|err vs FR| <= 25%`, `|q80-q40|/q80 <= 10%` |

---

## 2. Full 12-Case Run Table (`x86_64` Linux)

| Tag | Arm | Scheme | $R/\Delta x$ | Stop | Steps | FT | Wall [s] | $p_0$ [Pa] | $q_0$ [W/m²] | $\text{Re}_{\text{cell}}$ | Clamped Ghosts | Max $\rho_g/\rho_i$ | `mRip` | `sRip` | `shP` | `shQ` | Area Ratio |
|---|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `kit_ausm_r10` | kitamura | `ausm_fo` | 10 | `steady` | 2,000 | 17.2 | 3.8 | 28,164.8 | 8,182.8 | 12547.2 | 0/34 | 1.00 | 0.0014 | 1.9914 | 0.1435 | 0.3221 | 1.299 |
| `kit_ausm_r20` | kitamura | `ausm_fo` | 20 | `steady` | 3,200 | 13.7 | 29.2 | 29,515.4 | 16,424.9 | 6273.6 | 0/68 | 1.00 | 0.0012 | 1.8643 | 0.1111 | 0.3286 | 1.299 |
| `kit_ausm_r40` | kitamura | `ausm_fo` | 40 | `steady` | 5,600 | 11.9 | 424.2 | 29,713.2 | 32,507.1 | 3136.8 | 0/136 | 1.00 | 0.0031 | 1.5957 | 0.0998 | 0.3094 | 1.318 |
| `kit_ausm_r80` | kitamura | `ausm_fo` | 80 | `steady` | 8,200 | 8.6 | 2,302.0 | 30,289.5 | 64,107.5 | 1568.4 | 0/274 | 1.00 | 0.0074 | 1.1548 | 0.0813 | 0.2222 | 1.299 |
| `kit_rusanov_r40` | kitamura | `rusanov_fo` | 40 | `steady` | 4,400 | 9.3 | 335.3 | 30,946.8 | 34,013.5 | 3136.8 | 0/136 | 1.00 | 0.0011 | 1.9214 | 0.0952 | 0.3404 | 1.318 |
| `kit_hllc_r40` | kitamura | `hllc_fo` | 40 | `steady` | 19,800 | 42.8 | 1,430.9 | 22,706.4 | 28,789.0 | 3136.8 | 0/136 | 1.00 | 0.0105 | 2.1252 | 0.3618 | 0.3621 | 1.318 |
| `warm_ausm_r10` | warm | `ausm_fo` | 10 | `steady` | 3,200 | 16.5 | 6.3 | 82.0 | 2,814.5 | 24.0 | 0/34 | 1.00 | 0.0026 | 0.3074 | 0.1536 | 0.0646 | 1.299 |
| `warm_ausm_r20` | warm | `ausm_fo` | 20 | `steady` | 7,200 | 8.7 | 73.3 | 85.8 | 3,659.1 | 12.0 | 0/68 | 1.00 | 0.0050 | 0.2141 | 0.1289 | 0.0773 | 1.299 |
| `warm_ausm_r40` | warm | `ausm_fo` | 40 | `steady` | 24,400 | 8.2 | 1,587.7 | 89.3 | 4,012.1 | 6.0 | 0/136 | 1.00 | 0.0093 | 0.2037 | 0.1106 | 0.0512 | 1.318 |
| `warm_ausm_r80` | warm | `ausm_fo` | 80 | `steady` | 95,600 | 8.1 | 23,575.1 | 91.4 | 4,162.5 | 3.0 | 0/274 | 1.00 | 0.0207 | 0.2166 | 0.1004 | 0.0552 | 1.299 |
| `warm_rusanov_r40` | warm | `rusanov_fo` | 40 | `steady` | 21,400 | 8.2 | 1,262.3 | 90.5 | 3,793.7 | 6.0 | 0/136 | 1.00 | 0.0062 | 0.4352 | 0.1108 | 0.0466 | 1.318 |
| `warm_hllc_r40` | warm | `hllc_fo` | 40 | `steady` | 23,200 | 8.2 | 1,566.3 | 91.1 | 4,243.0 | 6.0 | 0/136 | 1.00 | 0.0094 | 0.1999 | 0.1098 | 0.0557 | 1.318 |

**Total wall heat** over the whole cylinder, for a slice one cell thick. "Faces" is the sum over the staircase faces, whose area is about 1.3 times the true one; "markers" the integral over the true surface.

| Case | Faces [W] | Markers [W] | Faces / markers |
|---|---:|---:|---:|
| `kit_ausm_r10` | 3.877 | 0.9667 | 4.01 |
| `kit_ausm_r20` | 3.896 | 0.9783 | 3.98 |
| `kit_ausm_r40` | 3.384 | 0.9447 | 3.58 |
| `kit_ausm_r80` | 2.497 | 0.8168 | 3.06 |
| `kit_rusanov_r40` | 4.314 | 1.118 | 3.86 |
| `kit_hllc_r40` | 3.807 | 0.8989 | 4.24 |
| `warm_ausm_r10` | 0.3848 | 0.2086 | 1.85 |
| `warm_ausm_r20` | 0.1946 | 0.1302 | 1.49 |
| `warm_ausm_r40` | 0.09402 | 0.07516 | 1.25 |
| `warm_ausm_r80` | 0.04552 | 0.03953 | 1.15 |
| `warm_rusanov_r40` | 0.1494 | 0.07655 | 1.95 |
| `warm_hllc_r40` | 0.1027 | 0.07574 | 1.36 |

On Arm B with `AUSM+-up` the two approach each other with resolution (1.85, 1.49, 1.25, 1.15). On Arm A neither is a prediction of the heat load.

---

## 3. Figures

![Staircase face sawtooth ripple vs marker profile across 4-level grid ladder](plots/staircase_ripple.png)

![Forebody and shoulder-expansion pressure and heat-flux profiles vs analytical references](plots/shoulder_expansion.png)

![Grid-ladder convergence across Klopfer-Yee Re_cell and Arm A vs Arm B regime comparison](plots/grid_ladder_and_re_cell.png)

---

## 4. Primary-Source Provenance

All constants and reference curves in [`reference_table.json`](reference_table.json) and [`reference_table.csv`](reference_table.csv) were read directly from primary papers in `cfd_literature/nas_txt/`, **not** from `benchmarks.csv`:

1. **Kitamura, Shima, Nakamura & Roe (2010), *AIAA Journal* 48(4):763–776 (DOI `10.2514/1.41605`), Sec. IV (pp. 770–773):** Circular cylinder $r = 20\text{ mm}$, $M_\infty = 8.1$, $P_\infty = 370.7\text{ Pa}$, $T_\infty = 63.73\text{ K}$, $\text{Re}_r \approx 1.3\times 10^5$ ($1.255\times 10^5$ with `cfd_eos::sutherland_viscosity`, $\mu_{\text{ref}} = 1.827\times 10^{-5}\text{ Pa}\cdot\text{s}$, $T_{\text{ref}} = 291.15\text{ K}$, $S = 120.0\text{ K}$), $\gamma = 1.4$, $\text{Pr} = 0.72$, isothermal wall $T_w = 300\text{ K}$ ($T_0 = 900.0\text{ K}$), Pitot ratio $P_{10}/P_\infty = 84.9$ (exact Rayleigh–Pitot $84.938$), Fay–Riddell stagnation heating $q_{\text{FR}} = 17.5\text{ W/cm}^2$ ($180.7\text{ kW/m}^2$ with 2-D $C = 0.57$), baseline grid $\text{Re}_{\text{cell}} = 1.3$ (4 cells within $1\,\mu\text{m}$ of wall, Fig. 10g).
2. **Klopfer & Yee (1988), AIAA Paper 88-0233 (cited in Kitamura et al. 2010 p. 772 [41]):** Wall cell Reynolds number criterion $\text{Re}_{\text{cell}} \lesssim 3$ for accurate hypersonic laminar heating.
3. **Fay & Riddell (1958), *J. Aeronautical Sciences* 25(2):73–85, Eq. (63) & footnote:** Perfect-gas stagnation heat flux with $\text{Pr}^{-0.6} (\rho_e \mu_e)^{0.4} (\rho_w \mu_w)^{0.1}$ scaling and 2-D cylinder factor $C_{\text{2D}} = 0.57$.
4. **Kemp, Rose & Detra (1959), *J. Aeronautical Sciences* 26(7):421–430 / Lees (1956):** Laminar blunt-body circumferential heat-flux distribution $q(\theta)/q_0$ integrated from exact isentropic edge properties over modified Newtonian $p(\theta)/p_0$.
5. **Billig (1967), *J. Spacecraft and Rockets* 4(6):822–823:** Cylinder bow-shock standoff $\Delta/R = 0.386\exp(4.67/M_\infty^2)$.

---

## 5. Honest Weaknesses

1. **"Steady" still drifts by about 2%:** the sweep stops a case when `p0` and `q0` change by less than 0.5% over 200 steps, three times in a row, after 8 flow-throughs. At that point `q0` still falls by 1.6% to 2.4% per flow-through in the warm cases at `R/dx` 20 to 80. By a rough extrapolation `warm_ausm_r80` ends near 4.04 kW/m² (5.5% below Fay–Riddell) and `warm_ausm_r40` near 3.89 kW/m². No gate would change.
2. **First-order inviscid spatial discretization (`ausm_fo`):** all 12 cases use first-order inviscid and second-order central viscous fluxes. MUSCL went non-finite on other hypersonic staircase bodies in this repository (`bench_carbuncle`, `bench_billig_standoff`, `bench_wieting_cylinder`). On the warm arm at `R/dx = 20` it ran until steady and raised `p0` from 85.8 to 90.3 Pa (Rayleigh–Pitot: 92.15 Pa). The other cases were not run to the end with it.
3. **Calorically perfect gas ($\gamma = 1.4, \text{Pr} = 0.72$, Sutherland $\mu(T)$):** Appropriate for Kitamura's low-enthalpy $T_0 = 900\text{ K}$ shock-tunnel cylinder, but does not exercise vibrational excitation or dissociation.
4. **One machine, one run per case.** Two of the twelve cases were repeated with a later build and gave identical profiles.
5. **The face ripple does not converge** (`B4`). It is a property of the wall-flux model on a staircase, not of the diagnostic: the faces sum to the heat that the solver takes from the fluid.
