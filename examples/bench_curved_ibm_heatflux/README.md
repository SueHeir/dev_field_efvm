# `bench_curved_ibm_heatflux` — Curved-Body Isothermal Ghost-Cell IBM Wall Heat-Flux Validation (Mach 6–8 Cylinder)

**Status:** VALIDATION — **FAIL recorded, by design (3 PASS, 8 FAIL of 11 pre-declared gates; no pass bands relaxed)**
**Age of the values:** measured on 2026-12-07, before the wall heat flux changed (`fccd87d9`). Only gate `B4` has been measured with the present code, and it fails.
**Evidence tier:** Published simulation + analytical (Kitamura et al. 2010 AIAA J 48(4):763–776 Sec. IV; Klopfer & Yee 1988 AIAA 88-0233 $\text{Re}_{\text{cell}} \le 3$; Fay & Riddell 1958 JAS 25(2):73–85 Eq. 63; Kemp, Rose & Detra 1959 JAS 26(7):421–430 / Lees 1956; Billig 1967 JSR 4(6):822–823)
**Host:** `Elizabeths-Mac-Mini` (`mini-1`, `aarch64-macos`; `mini-2` was out of disk space during build)

---

## Headline Verdict

Across a 12-case sweep (two 4-level Cartesian grid ladders $R/\Delta x \in \{10, 20, 40, 80\}$ plus L3 flux-scheme cross-checks with `AUSM+-up`, `Rusanov`, and `HLLC`, all using stock `cfd_ibm::IsothermalGhostCellIbmPlugin`):

- **Arm A (Kitamura et al. 2010 Exact Cold-Wall Cylinder: $M_\infty = 8.1, r = 20\text{ mm}, P_\infty = 370.7\text{ Pa}, T_\infty = 63.73\text{ K}, T_w = 300\text{ K}, \text{Re}_r = 1.255\times 10^5$):** **2 PASS, 3 FAIL of 5 pre-declared gates.**
  All 6 Arm A cases converge cleanly to `steady` on `mini-1`. On `kit_ausm_r80`, steadiness/symmetry (`A1`: `sym_p_max = 0.00585 <= 0.02`, `sym_q_max = 0.0458 <= 0.05`) and stagnation pressure (`A2`: `p0 = 30.15 kPa`, `-4.23%` vs Rayleigh–Pitot `31.49 kPa`) **PASS**. However, stagnation heat flux (`A3`) **FAILs** (`q0 = 63.62 kW/m²`, `-64.8%` vs 2-D Fay–Riddell `180.70 kW/m²` / Kitamura `175.0 kW/m²`, doubling $1.93\text{–}2.02\times$ per grid doubling because $\Delta x / \delta_{\text{stag}} = 4.4$ at `R/dx = 80`), Klopfer–Yee cell Reynolds (`A4`) **FAILs** (`Re_cell = 1568.4 >> 3.0`), and shoulder-expansion heating (`A5`) **FAILs** (`shoulder_q_rms = 0.2245 > 0.12`, though `marker_ripple_rms = 0.0202 <= 0.05` passes its sub-check). `58.3%` of ghost cells (`8071/13836`) clamp at $T_g = 0.1 T_w = 30\text{ K}$ with `max_ghost_rho_ratio = 30.81`.
- **Arm B (Warm-Wall Klopfer–Yee-Resolved Mach 6.0 Cylinder: $M_\infty = 6.0, r = 20\text{ mm}, T_\infty = 100\text{ K}, T_0 = 820\text{ K}, T_w = 550\text{ K}, \text{Re}_r = 240$):** **1 PASS, 5 FAIL of 6 pre-declared gates.**
  Zero ghost clamping across all 4 grids (`clamped_ghosts = 0`, `max_ghost_rho_ratio = 2.79–4.37`) and machine-zero symmetry (`sym_p_max = 5.3e-15`, `sym_q_max = 1.2e-14`). `warm_ausm_r80` **PASSes** Klopfer–Yee (`B3`: `Re_cell = 3.00 <= 3.0`). Staircase ripple (`B4`) **FAILs** with the present code (`staircase_face_ripple_rms = 0.214 > 0.15`, though `marker_ripple_rms = 0.0216 <= 0.05` passes its sub-check); the older code gave `0.1423`. Also, `warm_ausm_r40` (`1.4 FT` in `602 s`) and `warm_ausm_r80` (`0.2 FT` in `1814 s`, `92,000 steps/FT`) hit the **explicit diffusive CFL stiffness wall** ($\Delta t \propto \Delta x^2 / \nu_{\text{hot}}$), failing `B1` (`stop = wall_cap`), `B2` (`grid_inc = 3.64% > 3%`), `B5` (`shoulder_p_rms = 0.0815 > 0.08`, though `shoulder_q_rms = 0.0886 <= 0.12` passes), and `B6` (`q0 = 18.85 kW/m²` still in impulsive startup transient vs `q_FR = 4.28 kW/m²`). On the converged coarse rungs (`R/dx = 10, 20`), `q0` approaches Fay–Riddell cleanly (`2851 -> 3699 W/m²` vs `4277 W/m²`) with `shoulder_q_rms = 0.0774–0.0952 <= 0.12`.

---

## Quantified Staircase Ripple & Shoulder-Expansion Findings (Before Fay–Riddell)

1. **Cartesian staircase geometry & face-flux sawtooth:** Over the forebody $|\theta| \le 75^\circ$, the solid–fluid staircase perimeter is **`1.299–1.318×`** the analytic cylinder arc length (converging toward the exact $4/\pi = 1.2732$ Manhattan-perimeter limit). Raw conservative conductive face flux (`cfd_ibm::compute_wall_heat_flux`) splits into distinct $x$-face and $y$-face branches with **`13.7%–23.6%`** RMS sawtooth ripple on Arm B (`29.8%–44.4%` on Arm A). Normal-offset trilinear marker sampling (`1.5 dx`) suppresses high-frequency angular ripple to **`1.57%–2.02%`** RMS at `R/dx = 80`.
2. **Shoulder-expansion heating profile ($q(\theta)/q_0$ vs Lees 1956 / Kemp–Rose–Detra 1959):** When ghost clamping is absent (Arm B), `shoulder_q_rms = 0.0774–0.0952` across all 4 levels (inside the `<= 0.12` band, mean bias `-0.043` over $|\theta| \in [30^\circ, 75^\circ]$). Under cold-wall ghost clamping + unresolved BL (Arm A), `shoulder_q_rms` degrades to `0.2245`.
3. **Flux-scheme sensitivity (Kitamura 2010 Group 4 vs Group 1/2 reproduced on Arm A L3):** At `R/dx = 40`, `AUSM+-up` (`33.02 kW/m²`, symmetric) outperforms both `HLLC` (`11.88 kW/m²`, severe carbuncle with `p0` collapsing to `22.06 kPa` and `shoulder_p_rms = 0.3985`) and `Rusanov` (`1.93 kW/m²`, $17\times$ underprediction from diffusive cold-ghost leakage).
4. **Explicit diffusive-CFL stiffness barrier at Klopfer–Yee $\text{Re}_{\text{cell}} \le 3$:** Reaching $\text{Re}_{\text{cell}} \le 3$ on `UniformMesh` is spatially infeasible at Kitamura's $\text{Re}_r = 1.25\times 10^5$ ($R/\Delta x \gtrsim 42{,}000$) and temporally infeasible with explicit global-`dt` SSP-RK3 even at $\text{Re}_r = 240$ (`92,000 steps/FT` $\implies$ ~20 hours for `8 FT` at `R/dx = 80`). Reaching Fay–Riddell stagnation heating therefore requires (i) decoupling inviscid reflection from isothermal viscous face flux in `cfd_ibm`, (ii) implicit time stepping (e.g. LU-SGS as in Kitamura 2010 at `CFL = 200–400`) or local time stepping + grid sequencing, and (iii) near-wall stretched/body-fitted or anisotropic-AMR grids.

---

## How to Run

```bash
python3 examples/bench_curved_ibm_heatflux/reference_table.py          # regenerate primary-source analytical tables
python3 examples/bench_curved_ibm_heatflux/sweep.py --plan             # print 12-case matrix & pre-declared bands
python3 examples/bench_curved_ibm_heatflux/sweep.py --build            # release build on mini-1 / mini-2
python3 examples/bench_curved_ibm_heatflux/sweep.py --run --host mini-1 --workers 2
uv run --with matplotlib --with numpy python3 examples/bench_curved_ibm_heatflux/sweep.py --plot
```

---

## 1. Pre-Declared Gate Ledger

All pass bands were fixed in [`sweep.py`](sweep.py) before running the solver and were not widened.

### Arm A — Kitamura et al. (2010) Exact Cold-Wall Mach 8.1 Cylinder (`kit_ausm_r80`)

| Gate | Verdict | Measured | Pre-declared Pass Band |
|---|---|---|---|
| `A1_steadiness_and_symmetry` | **PASS** | `stop=steady`, `sym_p=0.00585`, `sym_q=0.0458` | `steady`, `sym_p <= 0.02`, `sym_q <= 0.05` |
| `A2_stagnation_pressure` | **PASS** | `p0=30.15 kPa` (`-4.23%` vs RP `31.49 kPa`) | `|err vs RP| <= 5%` |
| `A3_stagnation_heatflux_fr` | **FAIL** | `q0=63.62 kW/m²` (`-64.8%` vs FR, `inc=48.1%`) | `|err vs FR| <= 15%`, `|q80-q40|/q80 <= 10%` |
| `A4_klopfer_yee_re_cell` | **FAIL** | `Re_cell = 1568.4` | `Re_cell <= 3.0` (Klopfer & Yee 1988) |
| `A5_shoulder_expansion_and_ripple` | **FAIL** | `shQ=0.2245`, `mRip=0.0202` | `shQ <= 0.12`, `mRip <= 0.05` |

### Arm B — Warm-Wall Klopfer–Yee-Resolved Mach 6.0 Cylinder (`warm_ausm_r80`)

| Gate | Verdict | Measured | Pre-declared Pass Band |
|---|---|---|---|
| `B1_steadiness_and_symmetry` | **FAIL** | `stop=wall_cap (0.2 FT)`, `sym_p=5.3e-15`, `clamped=0` | `steady`, `sym_p <= 0.02`, `sym_q <= 0.05`, `clamped=0` |
| `B2_stagnation_pressure` | **FAIL** | `p0=97.75 Pa` (`+6.08%` vs RP `92.15 Pa`, `inc=3.64%`) | `|err vs RP| <= 8%`, `|p80-p40|/p80 <= 3%` |
| `B3_klopfer_yee_re_cell` | **PASS** | `Re_cell = 3.00` | `Re_cell <= 3.0` (Klopfer & Yee 1988) |
| `B4_staircase_ripple` | **FAIL** | `mRip=0.0216`, `sRip=0.214` with the present code (older code: `0.0157`, `0.1423`, PASS) | `mRip <= 0.05`, `sRip <= 0.15` |
| `B5_shoulder_expansion_profile` | **FAIL** | `shP=0.0815`, `shQ=0.0886` (`bias=-0.0434`) | `shP <= 0.08`, `shQ <= 0.12` |
| `B6_stagnation_heatflux_and_grid_conv` | **FAIL** | `q0=18.85 kW/m²` (`+340.8%` vs FR, `inc=64.1%`) | `|err vs FR| <= 25%`, `|q80-q40|/q80 <= 10%` |

---

## 2. Full 12-Case Run Table (`Elizabeths-Mac-Mini`, `aarch64-macos`)

| Tag | Arm | Scheme | $R/\Delta x$ | Stop | Steps | FT | Wall [s] | $p_0$ [Pa] | $q_0$ [W/m²] | $\text{Re}_{\text{cell}}$ | Clamped Ghosts | Max $\rho_g/\rho_i$ | `mRip` | `sRip` | `shP` | `shQ` | Area Ratio |
|---|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `kit_ausm_r10` | kitamura | `ausm_fo` | 10 | `steady` | 2,000 | 17.1 | 1.8 | 28,095.8 | 8,194.3 | 12547.2 | 118/218 | 29.98 | 0.0074 | 0.4441 | 0.1502 | 0.0993 | 1.299 |
| `kit_ausm_r20` | kitamura | `ausm_fo` | 20 | `steady` | 3,400 | 13.0 | 12.0 | 30,641.8 | 16,361.8 | 6273.6 | 508/868 | 29.97 | 0.0125 | 0.3963 | 0.1052 | 0.0899 | 1.299 |
| `kit_ausm_r40` | kitamura | `ausm_fo` | 40 | `steady` | 5,800 | 10.5 | 97.4 | 29,547.5 | 33,019.7 | 3136.8 | 2023/3458 | 30.12 | 0.0278 | 0.3831 | 0.1062 | 0.2239 | 1.318 |
| `kit_ausm_r80` | kitamura | `ausm_fo` | 80 | `steady` | 11,000 | 9.4 | 1219.4 | 30,153.9 | 63,619.4 | 1568.4 | 8071/13836 | 30.81 | 0.0202 | 0.2980 | 0.0880 | 0.2245 | 1.299 |
| `kit_rusanov_r40` | kitamura | `rusanov_fo` | 40 | `steady` | 4,800 | 9.1 | 73.1 | 30,892.8 | 1,931.7 | 3136.8 | 1228/3458 | 29.73 | 0.0064 | 0.2156 | 0.1007 | 0.1725 | 1.318 |
| `kit_hllc_r40` | kitamura | `hllc_fo` | 40 | `steady` | 27,400 | 51.7 | 463.3 | 22,060.1 | 11,884.6 | 3136.8 | 1644/3458 | 30.91 | 0.0850 | 0.4645 | 0.3985 | 0.2780 | 1.318 |
| `warm_ausm_r10` | warm | `ausm_fo` | 10 | `steady` | 8,800 | 13.0 | 8.1 | 82.1 | 2,851.3 | 24.0 | 0/218 | 2.79 | 0.0026 | 0.2362 | 0.1539 | 0.0774 | 1.299 |
| `warm_ausm_r20` | warm | `ausm_fo` | 20 | `steady` | 58,000 | 8.1 | 217.8 | 85.8 | 3,699.0 | 12.0 | 0/868 | 2.89 | 0.0041 | 0.1648 | 0.1291 | 0.0952 | 1.299 |
| `warm_ausm_r40` | warm | `ausm_fo` | 40 | `wall_cap` | 39,000 | 1.4 | 602.2 | 94.2 | 6,762.4 | 6.0 | 0/3458 | 4.37 | 0.0065 | 0.1373 | 0.0797 | 0.0797 | 1.318 |
| `warm_ausm_r80` | warm | `ausm_fo` | 80 | `wall_cap` | 18,400 | 0.2 | 1814.4 | 97.8 | 18,852.9 | 3.0 | 0/13836 | 3.30 | 0.0157 | 0.1423 | 0.0815 | 0.0886 | 1.299 |
| `warm_rusanov_r40` | warm | `rusanov_fo` | 40 | `wall_cap` | 41,400 | 1.5 | 601.5 | 95.6 | 3,103.7 | 6.0 | 0/3458 | 3.80 | 0.0061 | 0.1676 | 0.0805 | 0.0783 | 1.318 |
| `warm_hllc_r40` | warm | `hllc_fo` | 40 | `wall_cap` | 39,800 | 1.4 | 601.3 | 95.5 | 6,727.5 | 6.0 | 0/3458 | 4.08 | 0.0066 | 0.1431 | 0.0803 | 0.0927 | 1.318 |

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

1. **Arm B fine levels (`R/dx = 40, 80`) had not reached steady state:** `warm_ausm_r40`, `warm_hllc_r40`, `warm_rusanov_r40` and `warm_ausm_r80` stopped on the run-time cap (`stop_reason = wall_cap`) after 1.38, 1.40, 1.46 and 0.16 flow-throughs, against the 8 that `sweep.py` asks for. Their values are those of a developing flow. Explicit global-`dt` SSP-RK3 cannot reach steady state (`8 FT`) at $\text{Re}_{\text{cell}} = 3.0$ within a 30-minute cap (`92,000 steps/FT`). Their `B1/B2/B5/B6` failures are recorded truthfully rather than relaxing caps or bands.
2. **First-order inviscid spatial discretization (`ausm_fo`):** MUSCL on staircased hypersonic IBM is known to go non-finite (recorded in `bench_carbuncle`, `bench_billig_standoff`, `bench_wieting_cylinder`), so all 12 cases run first-order inviscid + second-order central viscous fluxes.
3. **Calorically perfect gas ($\gamma = 1.4, \text{Pr} = 0.72$, Sutherland $\mu(T)$):** Appropriate for Kitamura's low-enthalpy $T_0 = 900\text{ K}$ shock-tunnel cylinder, but does not exercise vibrational excitation or dissociation.
4. **Single Mac host (`mini-1`):** `mini-2` hit 100% disk usage during `--build`, so all 12 cases ran on `Elizabeths-Mac-Mini` (`mini-1`, `aarch64-macos`).
5. **Total wall heat withdrawn on 2026-12-25:** `q_total_staircase_w` and `area_staircase_m2` also counted faces on the domain boundary, which made the areas 11 to 75 times too large. The areas are corrected; the totals are `null`. They cannot be repeated: the ghost states of cold walls changed on 2026-12-07 (`fccd87d9`), after this sweep, and the present code gives another flow, so all other values here are those of the older code. No gate, figure or conclusion uses the two fields; the forebody integrals over `|theta| <= 75 deg` do not reach the domain boundary.
6. **Gate `B4` fails with the present code; all other values here are from older code.** Since `fccd87d9` (2026-12-07) the flux through a cold-wall face takes the wall to lie at the cell face, half a cell from the fluid centre, wherever the true surface is. The older flux used the mirrored solid cell, which partly cancelled the staircase error. `warm_ausm_r80` run with the present code gives a face ripple of 0.214 at the 1800 s cap of `sweep.py` (0.39 flow-throughs) and 0.203 near the recorded flow time (0.15), against 0.1423 recorded and a band of 0.15. `warm_ausm_r10` and `warm_ausm_r20` rise from 0.236 and 0.165 to 0.307 and 0.214. The result is in [`out/b4_current_code.json`](out/b4_current_code.json). `out/json/summary.json` and the figures still show the old `B4`, because `sweep.py` derives them from the recorded sweep. The count of 3 of 11 assumes that the other gates keep their results.
7. **Marker areas are 5.3% too large on the coarse grids:** at `R/dx` 10 and 20, `q_total_marker_w` and `area_marker_m2` count 40 of the 64 marker angles, two of them past the outflow boundary. How much that adds to the heat was not measured, as the flow cannot be repeated. The recorded values are unchanged, and no gate or figure uses them. The benchmark now counts only markers inside the domain.
