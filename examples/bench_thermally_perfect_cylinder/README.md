# `bench_thermally_perfect_cylinder` — Thermally-Perfect NASA-9 Dry Air vs. Calorically-Perfect Air on a 2-D Hypersonic Cold-Wall Cylinder

**Status:** VALIDATION — **5 PASS, 2 honest FAIL of 7 pre-declared gates (no pass bands relaxed)**
**Evidence tier:** Analytic thermally-perfect Rankine–Hugoniot / 2-D Fay–Riddell (Tier 1) + Experimental cross-check (Wieting 1987, NASA TM-100484 Run 37, $M_\infty = 6.47$, $T_w = 294.44\text{ K}$) + Calorically-perfect control (`IdealGas::air()`)
**Hosts:** `Elizabeths-Mac-Mini` (`mini-1`) and `Elizabeths-Mac-Mini-2` (`mini-2`), `aarch64-macos` (recorded per run below)

---

## Headline Verdict

Across a 10-case Mac mini sweep (paired 4-level Cartesian grid ladders $R/\Delta x \in \{10, 20, 40, 80\}$ with `AUSM+-up` 1st-order plus `Rusanov` 1st-order scheme cross-checks at $R/\Delta x = 40$, all on top of the fixed `cfd_ibm::IsothermalGhostCellIbmPlugin` at $T_w = 530^\circ\text{R} = 294.44\text{ K}$):

- **Zero cold-wall ghost clamping across all 10 cases** (`0/218` to `0/13,836`), confirming that the decoupled inviscid-reflection / viscous-conduction fix in `cfd_ibm::IsothermalGhostCellIbmPlugin` works seamlessly with `ThermallyPerfectGasPlugin::air()` (NASA/TP-2002-211556) as well as `IdealGasPlugin`.
- **All 5 physics-coupling gates PASS (`G2`, `G3`, `G4`, `G5`, `G7`):**
  - **Stagnation temperature (`G2` PASS):** Vibrational excitation of $\text{N}_2/\text{O}_2$ lowers the stagnation-line peak temperature from `2261.8 K` (CP, `-0.07%` vs exact `2263.4 K`) to `2031.0 K` (TP, `+0.67%` vs exact `NormalShockTp::t0 = 2017.6 K`), giving $T_{\text{TP}}/T_{\text{CP}} = 0.8980$ at `R/dx = 80` (`0.8909` at `R/dx = 40`, vs exact `0.8914`).
  - **Bow-shock standoff compression (`G3` PASS):** Higher post-shock density ratio ($\rho_2/\rho_\infty = 6.125$ TP vs $5.360$ CP, `+14.28%`) compresses the shock layer from $\Delta_{\text{mid}\rho}/R = 0.5327$ (CP) to $0.4676$ (TP) at `R/dx = 80` — a **`-12.22%` standoff reduction** ($\Delta_{\text{TP}}/\Delta_{\text{CP}} = 0.8778$ vs density-ratio scaling $0.8751$).
  - **Stagnation pressure & forebody profile (`G4` PASS):** `tp_ausm_r80` reaches $p_0 = 34.51\text{ kPa}$ (`-3.26%` vs exact `NormalShockTp::p02 = 35.67 kPa`), properly exceeding CP `34.18 kPa` (`+0.95%` vs exact `+1.25%`), with clean Wieting Run 37 $p/p_0$ RMS = `0.0625 <= 0.08` and fine-grid increment `|p80 - p40|/p80 = 0.65% <= 3%`.
  - **Enthalpy-driven stagnation heat-flux invariance (`G5` PASS):** Despite the `-10.2%` to `-10.9%` drop in stagnation temperature, cold-wall stagnation heat flux stays nearly invariant ($q_{0,\text{TP}}/q_{0,\text{CP}} = 0.9857$ at `R/dx = 80` and `0.9948` at `R/dx = 40`), reproducing 2-D Fay–Riddell enthalpy-driven invariance (`q0_FR,TP / q0_FR,CP = 0.9988`) through `k(T) = mu(T) * eos.cp(T) / Pr`.
  - **Flux-scheme cross-check (`G7` PASS):** `Rusanov` at `R/dx = 40` reproduces all three TP-vs-CP shifts cleanly (`T_ratio = 0.8902`, `Delta_ratio = 0.8781`, `q0_ratio = 0.9904`, `0/3458` clamped ghosts).
- **Two honest FAILs recorded (`G1`, `G6`; no pass bands widened):**
  - **`G1` FAIL (`wall_cap` on `tp_ausm_r80`):** 9 of 10 cases reach `stop=steady` (including `cp_ausm_r80` in `1504.9 s`), while `tp_ausm_r80` hits its `4200 s` wall cap at `11,400` steps (`ft = 12.20`, `sym_p_max = 2.89e-3 <= 0.02`, `0/13,836` clamped ghosts, `ptp_p = 1.32e-2`) due to the ~3.6× per-step cost of `ThermallyPerfectGas::cons_to_prim` Newton inversion.
  - **`G6` FAIL (Blocker 2 — uniform-grid thermal-BL under-resolution):** At Wieting Run 37 ($\text{Re}_D = 1.0\times 10^5$), `R/dx = 80` still has $\Delta x / \delta_{\text{stag}} = 2.67$ and $\text{Re}_{\text{cell}} = 487 \gg 3$, so absolute `tp_ausm_r80` $q_0 = 154.49\text{ kW/m}^2$ sits `-68.2%` below 2-D Fay–Riddell (`486.33 kW/m²`) and `-76.9%` below Wieting TM-100484 (`670.04 kW/m²`) with `|q80 - q40|/q80 = 46.7%` and `q/q0 RMS = 0.1889`. Thermally-perfect air accurately fixes shock-layer thermodynamics, while resolving absolute hypersonic wall heating requires stretched body-fitted or near-wall anisotropic AMR grids.

---

## Primary Sources

- **McBride, B. J., Zehe, M. J., & Gordon, S. (2002).** *NASA Glenn Coefficients for Calculating Thermodynamic Properties of Individual Species*, **NASA/TP-2002-211556** (NTRS `20020085330`), Appendix D p. 284 (`Air`, 200–6000 K, `M = 28.9651159 g/mol`).
- **Wieting, A. R. (1987).** *Experimental Study of Shock Wave Interference Heating on a Cylindrical Leading Edge*, **NASA TM-100484** (NTRS `19870017721`), Table 10 (p. 204, Run 37 freestream: $M_\infty = 6.47$, $P_\infty = 648.11\text{ Pa}$, $T_\infty = 241.50\text{ K}$, $D = 0.0762\text{ m}$), Appendix C Eq. C1 (p. 202, 2-D Fay–Riddell), and Appendix E (p. 207, cold-wall $T_w = 294.44\text{ K}$).
- **Fay, J. A., & Riddell, F. R. (1958).** *Theory of Stagnation Point Heat Transfer in Dissociated Air*, *J. Aeronaut. Sci.* 25(2):73–85.
- **Billig, F. S. (1967).** *Shock-Wave Shapes Around Spherical- and Cylindrical-Nosed Bodies*, *J. Spacecraft Rockets* 4(6):822–823.

---

## 1. Pre-Declared Gate Ledger

All pass bands were fixed in [`sweep.py`](sweep.py) before running the solver and were not widened.

| Gate | Verdict | Measured (`aarch64-macos`) | Pre-declared Pass Band |
|---|---|---|---|
| `G1_steadiness_symmetry_and_hygiene` | **FAIL** | `tp_ausm_r80`: `wall_cap` (`11400` steps, `ft=12.20`, `sym_p=2.89e-3`, `clamped=0`); `cp_ausm_r80`: `steady` (`14600` steps, `sym_p=5.44e-3`, `clamped=0`) | Both `steady`, `sym_p <= 0.02`, `clamped == 0` |
| `G2_stagnation_temperature_tp_and_shift` | **PASS** | `T_TP = 2031.0 K` (`+0.67%` vs `2017.6 K`); `T_CP = 2261.8 K` (`-0.07%` vs `2263.4 K`); `T_TP/T_CP = 0.8980` (exact `0.8914`) | `|err_TP| <= 3%`, `|err_CP| <= 3%`, `T_TP/T_CP in [0.86, 0.92]` |
| `G3_bow_shock_standoff_compression` | **PASS** | `Delta_TP/R = 0.4676` vs `Delta_CP/R = 0.5327` (`ratio = 0.8778` at `r80`, `0.8843` at `r40`; density-ratio scaling `0.8751`) | `Delta_TP < Delta_CP` at `r40, r80`, `ratio_r80 in [0.80, 0.95]` |
| `G4_stagnation_pressure_and_profile` | **PASS** | `p0_TP = 34.51 kPa` (`-3.26%` vs `35.67 kPa`, `> p0_CP = 34.18 kPa`); clean `p/p0 RMS = 0.0625`; `|p80-p40|/p80 = 0.65%` | `|err| <= 5%`, `p0_TP > p0_CP`, `RMS <= 0.08`, `inc <= 3%` |
| `G5_enthalpy_driven_heatflux_ratio` | **PASS** | `q0_TP/q0_CP = 0.9857` at `r80` (`154.49` vs `156.74 kW/m²`), `0.9948` at `r40` (exact FR ratio `0.9988`) | `q0 > 0`, `q0_TP/q0_CP in [0.88, 1.12]` at `r40, r80` |
| `G6_absolute_heatflux_fay_riddell_wieting` | **FAIL** | `q0_TP = 154.49 kW/m²` (`-68.2%` vs FR `486.33`, `-76.9%` vs TM `670.04`, `|q80-q40|/q80 = 46.7%`, `q/q0 RMS = 0.1889`) | `|vs FR| <= 15%`, `|vs TM| <= 30%`, `inc <= 10%`, `RMS <= 0.12` |
| `G7_flux_scheme_crosscheck_r40` | **PASS** | `tp_rusanov_r40` & `cp_rusanov_r40` both `steady`, `0/3458` clamped, `T_ratio = 0.8902`, `Delta_ratio = 0.8781`, `q0_ratio = 0.9904` | Both `steady`, `clamped == 0`, `T_ratio in [0.86, 0.92]`, `Delta_TP < Delta_CP` |

---

## 2. Full 10-Case Mac Mini Sweep Table (`aarch64-macos`)

| Tag | EOS | Scheme | $R/\Delta x$ | Mesh | Host | Stop | Steps | FT | Wall [s] | $T_{\text{stag,peak}}$ [K] | $\Delta_{\text{mid}\rho}/R$ | $p_0$ [kPa] | $q_0$ [kW/m²] | $p/p_0$ RMS (clean) | `sym_p` | Clamped Ghosts |
|---|---|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `tp_ausm_r10` | TP | `ausm_fo` | 10 | 23×50 | `Elizabeths-Mac-Mini-2` | `steady` | 2900 | 25.51 | 22.1 | 2015.5 | 0.7064 | 31.62 | 20.64 | 0.1033 | 1.23e-06 | 0/218 |
| `tp_ausm_r20` | TP | `ausm_fo` | 20 | 46×100 | `Elizabeths-Mac-Mini-2` | `steady` | 6750 | 29.52 | 157.5 | 2016.4 | 0.6040 | 32.33 | 41.26 | 0.0966 | 1.43e-02 | 0/868 |
| `tp_ausm_r40` | TP | `ausm_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini-2` | `steady` | 7600 | 16.43 | 699.8 | 2017.5 | 0.5175 | 34.28 | 82.35 | 0.0669 | 5.53e-04 | 0/3458 |
| `tp_ausm_r80` | TP | `ausm_fo` | 80 | 184×400 | `Elizabeths-Mac-Mini-2` | `wall_cap` | 11400 | 12.20 | 4241.2 | 2031.0 | 0.4676 | 34.51 | 154.49 | 0.0625 | 2.89e-03 | 0/13836 |
| `tp_rusanov_r40` | TP | `rusanov_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini` | `steady` | 6800 | 14.73 | 610.0 | 2037.3 | 0.5229 | 34.92 | 83.28 | 0.0718 | 1.28e-15 | 0/3458 |
| `cp_ausm_r10` | CP | `ausm_fo` | 10 | 23×50 | `Elizabeths-Mac-Mini-2` | `steady` | 3200 | 27.23 | 4.6 | 2255.9 | 0.7818 | 32.84 | 20.74 | 0.0783 | 1.91e-08 | 0/218 |
| `cp_ausm_r20` | CP | `ausm_fo` | 20 | 46×100 | `Elizabeths-Mac-Mini-2` | `steady` | 4650 | 19.63 | 20.0 | 2261.0 | 0.6681 | 32.73 | 41.63 | 0.0802 | 8.92e-04 | 0/868 |
| `cp_ausm_r40` | CP | `ausm_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini` | `steady` | 8600 | 18.07 | 156.0 | 2264.7 | 0.5852 | 33.53 | 82.78 | 0.0709 | 4.72e-03 | 0/3458 |
| `cp_ausm_r80` | CP | `ausm_fo` | 80 | 184×400 | `Elizabeths-Mac-Mini` | `steady` | 14600 | 15.23 | 1504.9 | 2261.8 | 0.5327 | 34.18 | 156.74 | 0.0588 | 5.44e-03 | 0/13836 |
| `cp_rusanov_r40` | CP | `rusanov_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini` | `steady` | 7200 | 15.09 | 125.1 | 2288.8 | 0.5954 | 34.63 | 84.09 | 0.0708 | 1.21e-15 | 0/3458 |

---

## 3. Figures

![Stagnation-line temperature and density: TP NASA-9 vs CP air](plots/stagnation_line_tp_vs_cp.png)

![Forebody surface pressure and cold-wall heat flux vs Wieting (1987)](plots/surface_profiles_wieting.png)

![Multi-resolution grid convergence across R/dx = 10..80](plots/grid_convergence_and_gates.png)

---

## 4. Reproducing

```bash
python3 examples/bench_thermally_perfect_cylinder/sweep.py --plan
python3 examples/bench_thermally_perfect_cylinder/sweep.py --build
python3 examples/bench_thermally_perfect_cylinder/sweep.py --run --workers 4 --host auto
python3 examples/bench_thermally_perfect_cylinder/sweep.py --grade
uv run --with matplotlib --with numpy python3 examples/bench_thermally_perfect_cylinder/sweep.py --plot
```

---

## 5. Honest Limitations

1. **Uniform Cartesian IBM thermal-BL under-resolution (`G6` FAIL):** At $\text{Re}_D = 1.0\times 10^5$, $\delta_{\text{stag}} \approx 0.178\text{ mm}$, so `R/dx = 80` has $\Delta x / \delta_{\text{stag}} = 2.67$ and $\text{Re}_{\text{cell}} = 487 \gg 3$. Absolute $q_0$ doubles linearly with resolution (`20.6 -> 41.3 -> 82.4 -> 154.5 kW/m²`), confirming that stretched body-fitted or near-wall anisotropic AMR meshes are required to match Fay–Riddell / Wieting absolute heating.
2. **Per-step cost of `ThermallyPerfectGas::cons_to_prim` (`G1` FAIL on `tp_ausm_r80`):** Newton inversion of $e(T)$ makes `tp_ausm_r80` ~3.6× slower per step than `cp_ausm_r80` (`4241 s` for `11,400` steps vs `1505 s` for `14,600` steps), causing `tp_ausm_r80` to hit its `4200 s` wall cap at `ft = 12.20` (`ptp_p = 1.32e-2`). A tabulated or cached `T(e)` lookup (or implicit/LTS marching) would bring `tp_ausm_r80` to `steady` well inside the same budget.
3. **Frozen dry air vs. 8-ft HTT methane–air combustion products:** NASA-9 dry air lowers $T_0$ from `2263 K` to `2018 K` (halfway to the 8-ft HTT's `1856 K`), but does not model $\text{CO}_2/\text{H}_2\text{O}$ combustion products or high-temperature chemical dissociation.
4. **Total wall heat and area corrected on 2026-12-25:** `q_total_wall_w`, `area_wall_m2` and the `q_wall_ratio` made from them also counted faces on the domain boundary, which made the areas 11 to 75 times too large. The areas now follow from the mesh, and the totals from repeat runs that give the recorded `p0` and `q0` to `6.4e-5`, and to `4e-4` in `cp_ausm_r80`. `tp_ausm_r80` was not repeated, so its total and the ratio at `R/dx = 80` are `null` with the reason beside the total. No gate, figure or conclusion uses these fields.
5. **Marker totals are slightly too high on the coarse grids:** at `R/dx` 10 and 20, `q_total_marker_w` and `area_marker_m2` count 40 of the 64 marker angles, two of them past the outflow boundary. The heat is 1.8% too high at 10 and 0.5% at 20, for both gases, and the area 5.3%. The recorded values are unchanged, and no gate or figure uses them. The benchmark now counts only markers inside the domain.
