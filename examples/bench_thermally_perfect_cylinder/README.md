# `bench_thermally_perfect_cylinder` — Thermally-Perfect NASA-9 Dry Air vs. Calorically-Perfect Air on a 2-D Hypersonic Cold-Wall Cylinder

**Status:** VALIDATION — **6 PASS, 1 honest FAIL of 7 pre-declared gates (no pass bands relaxed)**
**Evidence tier:** Analytic thermally-perfect Rankine–Hugoniot / 2-D Fay–Riddell (Tier 1) + Experimental cross-check (Wieting 1987, NASA TM-100484 Run 37, $M_\infty = 6.47$, $T_w = 294.44\text{ K}$) + Calorically-perfect control (`IdealGas::air()`)
**Platform:** `linux-x86_64`

**Record of 2026-12-31:** all ten cases were run again with solver `43f9dd18` on `linux-x86_64`, because the benchmark has a new
steadiness test. **No verdict changed.** Every case now ends within 0.13% in `p0` and 0.14% in `q0` of the settled flow; before,
`cp_ausm_r10` was 6.7% off. See [old and new](#old-and-new-results).

**The steadiness test.** A run is steady when `p0` and `q0` each vary by at most 0.5% over the last 5 flow-throughs and the
top-to-bottom asymmetry is not growing towards 0.5% (`field_efvm_steady::SettledTest`). A run that has not settled after
100 flow-throughs stops as `not_settled`, which fails every gate that reads it, like any run that did not end as steady. Until
2026-12-31 the test was ten samples in a row, which stopped some runs too early. The clock is only a safety net of 340000 s
against a run that hangs. No band or `max_steps` changed.

---

## Headline Verdict

Across a 10-case sweep (paired 4-level Cartesian grid ladders $R/\Delta x \in \{10, 20, 40, 80\}$ with `AUSM+-up` 1st-order plus `Rusanov` 1st-order scheme cross-checks at $R/\Delta x = 40$, all on top of the fixed `cfd_ibm::IsothermalGhostCellIbmPlugin` at $T_w = 530^\circ\text{R} = 294.44\text{ K}$):

- **Zero cold-wall ghost clamping across all 10 cases** (`0/34` to `0/274`), confirming that the decoupled inviscid-reflection / viscous-conduction fix in `cfd_ibm::IsothermalGhostCellIbmPlugin` works seamlessly with `ThermallyPerfectGasPlugin::air()` (NASA/TP-2002-211556) as well as `IdealGasPlugin`. Earlier versions of this file gave ghost-cell counts of 218 to 13,836; that was wrong here only, the recorded results always held 34, 68, 136 and 274.
- **All 5 physics-coupling gates PASS (`G2`, `G3`, `G4`, `G5`, `G7`):**
  - **Stagnation temperature (`G2` PASS):** Vibrational excitation of $\text{N}_2/\text{O}_2$ lowers the stagnation-line peak temperature from `2262.6 K` (CP, `-0.03%` vs exact `2263.4 K`) to `2017.4 K` (TP, `-0.01%` vs exact `NormalShockTp::t0 = 2017.6 K`), giving $T_{\text{TP}}/T_{\text{CP}} = 0.8916$ at `R/dx = 80` (`0.8918` at `R/dx = 40`, vs exact `0.8914`).
  - **Bow-shock standoff compression (`G3` PASS):** Higher post-shock density ratio ($\rho_2/\rho_\infty = 6.125$ TP vs $5.360$ CP, `+14.28%`) compresses the shock layer from $\Delta_{\text{mid}\rho}/R = 0.5325$ (CP) to $0.4693$ (TP) at `R/dx = 80` — a **`-11.86%` standoff reduction** ($\Delta_{\text{TP}}/\Delta_{\text{CP}} = 0.8814$ vs density-ratio scaling $0.8751$).
  - **Stagnation pressure & forebody profile (`G4` PASS):** `tp_ausm_r80` reaches $p_0 = 34.72\text{ kPa}$ (`-2.66%` vs exact `NormalShockTp::p02 = 35.67 kPa`), properly exceeding CP `34.38 kPa` (`+1.01%` vs exact `+1.25%`), with clean Wieting Run 37 $p/p_0$ RMS = `0.0592 <= 0.08` and fine-grid increment `|p80 - p40|/p80 = 1.24% <= 3%`.
  - **Enthalpy-driven stagnation heat-flux invariance (`G5` PASS):** Despite the `-10.8%` drop in stagnation temperature, cold-wall stagnation heat flux stays nearly invariant ($q_{0,\text{TP}}/q_{0,\text{CP}} = 0.9929$ at `R/dx = 80` and `0.9962` at `R/dx = 40`), reproducing 2-D Fay–Riddell enthalpy-driven invariance (`q0_FR,TP / q0_FR,CP = 0.9988`) through `k(T) = mu(T) * eos.cp(T) / Pr`.
  - **Flux-scheme cross-check (`G7` PASS):** `Rusanov` at `R/dx = 40` reproduces all three TP-vs-CP shifts cleanly (`T_ratio = 0.8901`, `Delta_ratio = 0.8784`, `q0_ratio = 0.9902`, `0/136` clamped ghosts).
- **`G1` PASS:** all 10 cases are steady. `cp_ausm_r80` takes 21,200 steps and `tp_ausm_r80` 19,400 (`ft = 20.9`, `sym_p_max = 1.63e-3 <= 0.02`, `0/274` clamped ghosts, `ptp_q = 4.84e-03`).
- **One honest FAIL recorded (`G6`; no pass bands widened):**
  - **`G6` FAIL (Blocker 2 — uniform-grid thermal-BL under-resolution):** At Wieting Run 37 ($\text{Re}_D = 1.0\times 10^5$), `R/dx = 80` still has $\Delta x / \delta_{\text{stag}} = 2.67$ and $\text{Re}_{\text{cell}} = 487 \gg 3$, so absolute `tp_ausm_r80` $q_0 = 158.09\text{ kW/m}^2$ sits `-67.5%` below 2-D Fay–Riddell (`486.33 kW/m²`) and `-76.4%` below Wieting TM-100484 (`670.04 kW/m²`) with `|q80 - q40|/q80 = 47.9%` and `q/q0 RMS = 0.1788`. Thermally-perfect air accurately fixes shock-layer thermodynamics, while resolving absolute hypersonic wall heating requires stretched body-fitted or near-wall anisotropic AMR grids.

---

## Primary Sources

- **McBride, B. J., Zehe, M. J., & Gordon, S. (2002).** *NASA Glenn Coefficients for Calculating Thermodynamic Properties of Individual Species*, **NASA/TP-2002-211556** (NTRS `20020085330`), Appendix D p. 284 (`Air`, 200–6000 K, `M = 28.9651159 g/mol`).
- **Wieting, A. R. (1987).** *Experimental Study of Shock Wave Interference Heating on a Cylindrical Leading Edge*, **NASA TM-100484** (NTRS `19870017721`), Table 10 (p. 204, Run 37 freestream: $M_\infty = 6.47$, $P_\infty = 648.11\text{ Pa}$, $T_\infty = 241.50\text{ K}$, $D = 0.0762\text{ m}$), Appendix C Eq. C1 (p. 202, 2-D Fay–Riddell), and Appendix E (p. 207, cold-wall $T_w = 294.44\text{ K}$).
- **Fay, J. A., & Riddell, F. R. (1958).** *Theory of Stagnation Point Heat Transfer in Dissociated Air*, *J. Aeronaut. Sci.* 25(2):73–85.
- **Billig, F. S. (1967).** *Shock-Wave Shapes Around Spherical- and Cylindrical-Nosed Bodies*, *J. Spacecraft Rockets* 4(6):822–823.

---

## 1. Pre-Declared Gate Ledger

All pass bands were fixed in [`sweep.py`](sweep.py) before running the solver and were not widened.

| Gate | Verdict | Measured (`linux-x86_64`) | Pre-declared Pass Band |
|---|---|---|---|
| `G1_steadiness_symmetry_and_hygiene` | **PASS** | `tp_ausm_r80`: `steady` (`19400` steps, `ft=20.9`, `sym_p=1.63e-3`, `clamped=0`); `cp_ausm_r80`: `steady` (`21200` steps, `sym_p=1.04e-3`, `clamped=0`) | Both `steady`, `sym_p <= 0.02`, `clamped == 0` |
| `G2_stagnation_temperature_tp_and_shift` | **PASS** | `T_TP = 2017.4 K` (`-0.01%` vs `2017.6 K`); `T_CP = 2262.6 K` (`-0.03%` vs `2263.4 K`); `T_TP/T_CP = 0.8916` (exact `0.8914`) | `|err_TP| <= 3%`, `|err_CP| <= 3%`, `T_TP/T_CP in [0.86, 0.92]` |
| `G3_bow_shock_standoff_compression` | **PASS** | `Delta_TP/R = 0.4693` vs `Delta_CP/R = 0.5325` (`ratio = 0.8814` at `r80`, `0.8836` at `r40`; density-ratio scaling `0.8751`) | `Delta_TP < Delta_CP` at `r40, r80`, `ratio_r80 in [0.80, 0.95]` |
| `G4_stagnation_pressure_and_profile` | **PASS** | `p0_TP = 34.72 kPa` (`-2.66%` vs `35.67 kPa`, `> p0_CP = 34.38 kPa`); clean `p/p0 RMS = 0.0592`; `|p80-p40|/p80 = 1.24%` | `|err| <= 5%`, `p0_TP > p0_CP`, `RMS <= 0.08`, `inc <= 3%` |
| `G5_enthalpy_driven_heatflux_ratio` | **PASS** | `q0_TP/q0_CP = 0.9929` at `r80` (`158.09` vs `159.23 kW/m²`), `0.9962` at `r40` (exact FR ratio `0.9988`) | `q0 > 0`, `q0_TP/q0_CP in [0.88, 1.12]` at `r40, r80` |
| `G6_absolute_heatflux_fay_riddell_wieting` | **FAIL** | `q0_TP = 158.09 kW/m²` (`-67.5%` vs FR `486.33`, `-76.4%` vs TM `670.04`, `|q80-q40|/q80 = 47.9%`, `q/q0 RMS = 0.1788`) | `|vs FR| <= 15%`, `|vs TM| <= 30%`, `inc <= 10%`, `RMS <= 0.12` |
| `G7_flux_scheme_crosscheck_r40` | **PASS** | `tp_rusanov_r40` & `cp_rusanov_r40` both `steady`, `0/136` clamped, `T_ratio = 0.8901`, `Delta_ratio = 0.8784`, `q0_ratio = 0.9902` | Both `steady`, `clamped == 0`, `T_ratio in [0.86, 0.92]`, `Delta_TP < Delta_CP` |

---

## 2. Full 10-Case Sweep Table (`linux-x86_64`)

| Tag | EOS | Scheme | $R/\Delta x$ | Mesh | Platform | Stop | Steps | FT | Wall [s] | $T_{\text{stag,peak}}$ [K] | $\Delta_{\text{mid}\rho}/R$ | $p_0$ [kPa] | $q_0$ [kW/m²] | $p/p_0$ RMS (clean) | `sym_p` | Clamped Ghosts |
|---|---|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `tp_ausm_r10` | TP | `ausm_fo` | 10 | 23×50 | `linux-x86_64` | `steady` | 4600 | 40.60 | 21.6 | 2015.7 | 0.7101 | 31.38 | 20.64 | 0.1071 | 1.73e-02 | 0/34 |
| `tp_ausm_r20` | TP | `ausm_fo` | 20 | 46×100 | `linux-x86_64` | `steady` | 6450 | 28.20 | 171.4 | 2016.6 | 0.6040 | 32.34 | 41.27 | 0.0966 | 1.42e-02 | 0/68 |
| `tp_ausm_r40` | TP | `ausm_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 8600 | 18.62 | 721.7 | 2017.0 | 0.5179 | 34.29 | 82.30 | 0.0668 | 3.22e-04 | 0/136 |
| `tp_ausm_r80` | TP | `ausm_fo` | 80 | 184×400 | `linux-x86_64` | `steady` | 19400 | 20.91 | 7636.3 | 2017.4 | 0.4693 | 34.72 | 158.09 | 0.0592 | 1.63e-03 | 0/274 |
| `tp_rusanov_r40` | TP | `rusanov_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 7400 | 16.06 | 563.5 | 2036.8 | 0.5233 | 34.92 | 83.23 | 0.0719 | 1.17e-15 | 0/136 |
| `cp_ausm_r10` | CP | `ausm_fo` | 10 | 23×50 | `linux-x86_64` | `steady` | 8400 | 71.94 | 20.5 | 2260.0 | 0.8016 | 30.76 | 20.80 | 0.1104 | 2.13e-02 | 0/34 |
| `cp_ausm_r20` | CP | `ausm_fo` | 20 | 46×100 | `linux-x86_64` | `steady` | 6900 | 29.25 | 92.8 | 2261.0 | 0.6700 | 32.70 | 41.63 | 0.0809 | 5.55e-03 | 0/68 |
| `cp_ausm_r40` | CP | `ausm_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 9400 | 19.78 | 1044.6 | 2261.8 | 0.5861 | 33.51 | 82.62 | 0.0711 | 4.89e-03 | 0/136 |
| `cp_ausm_r80` | CP | `ausm_fo` | 80 | 184×400 | `linux-x86_64` | `steady` | 21200 | 22.23 | 4982.4 | 2262.6 | 0.5325 | 34.38 | 159.23 | 0.0560 | 1.04e-03 | 0/274 |
| `cp_rusanov_r40` | CP | `rusanov_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 7600 | 15.95 | 689.4 | 2288.3 | 0.5958 | 34.63 | 84.06 | 0.0708 | 1.26e-15 | 0/136 |

### Old and new results

| `tp_ausm_r80` | 2026-12-07, old clock limit | 2026-12-27, old steadiness test | 2026-12-31 (recorded) |
|---|---|---|---|
| platform | `aarch64-macos` | `x86_64-linux` | `linux-x86_64` |
| stop, steps | `wall_cap`, 11,400 | `steady`, 13,200 | `steady`, 19,400 |
| gates | 5 PASS, 2 FAIL | 6 PASS, 1 FAIL | 6 PASS, 1 FAIL |
| $T_{\text{stag,peak}}$ [K] | 2031.0 | 2018.9 | 2017.4 |
| $T_{\text{TP}}/T_{\text{CP}}$ | 0.8980 | 0.8927 | 0.8916 |
| $\Delta_{\text{TP}}/\Delta_{\text{CP}}$ | 0.8778 | 0.8817 | 0.8814 |
| $p_0$ [kPa] | 34.51 | 34.50 | 34.72 |
| $q_0$ [kW/m²] | 154.49 | 155.21 | 158.09 |

The other cases, against 2026-12-27:

| case | flow-throughs | $p_0$ | $q_0$ | why |
|---|---|---|---|---|
| `cp_ausm_r80` | 15.2 → 22.2 | +0.6% | +1.5% | old test stopped too early |
| `cp_ausm_r10` | 27.2 → 71.9 | −6.3% | +0.3% | old test stopped on a false plateau |
| `tp_ausm_r10` | 25.5 → 40.6 | −0.7% | 0.0% | the same |
| the other six | 14.7 to 29.5 → 15.9 to 29.3 | within 0.1% | within 0.2% | |

### Are the recorded values those of the settled flow?

Yes, for all ten cases: $p_0$ is within 0.13% and $q_0$ within 0.14%. On 2026-12-28 the cases were run on to 40 to 100
flow-throughs. All values are in [`settled_flows.csv`](settled_flows.csv). The `cp` rows come from the same flow in
[`bench_wieting_cylinder`](../bench_wieting_cylinder/README.md).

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
2. **Per-step cost of `ThermallyPerfectGas::cons_to_prim`:** Newton inversion of $e(T)$ makes a thermally perfect step at `R/dx = 80` about 1.5× as expensive as a calorically perfect one on `x86_64-linux`, and 3.6× on `aarch64-macos`.
3. **Frozen dry air vs. 8-ft HTT methane–air combustion products:** NASA-9 dry air lowers $T_0$ from `2263 K` to `2018 K` (halfway to the 8-ft HTT's `1856 K`), but does not model $\text{CO}_2/\text{H}_2\text{O}$ combustion products or high-temperature chemical dissociation.
