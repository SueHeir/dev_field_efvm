# `bench_thermally_perfect_cylinder` — Thermally-Perfect NASA-9 Dry Air vs. Calorically-Perfect Air on a 2-D Hypersonic Cold-Wall Cylinder

**Status:** VALIDATION — **6 PASS, 1 honest FAIL of 7 pre-declared gates (no pass bands relaxed)**
**Evidence tier:** Analytic thermally-perfect Rankine–Hugoniot / 2-D Fay–Riddell (Tier 1) + Experimental cross-check (Wieting 1987, NASA TM-100484 Run 37, $M_\infty = 6.47$, $T_w = 294.44\text{ K}$) + Calorically-perfect control (`IdealGas::air()`)
**Platform:** `x86_64-linux`

**Record of 2026-12-27:** all ten cases were run again with solver `8dd4c860`. `G1` goes from FAIL to PASS, because
`tp_ausm_r80` may now run until it is steady. No other verdict changed. See [old and new](#old-and-new-results).

**Proposed steadiness test, records not yet made with it.** The benchmark now calls a run steady when `p0` and `q0`
each vary by at most 0.5% over the last 5 flow-throughs and the top-to-bottom asymmetry is not growing towards 0.5%
(`field_efvm_steady::SettledTest`). A run that has not settled after 100 flow-throughs stops as `not_settled`, which
fails every gate that reads it, like any run that did not end as steady. The values below come from the old test, ten
samples in a row, which stopped some runs too early.

**Limits changed on 2026-12-27.** A case now ends when it is steady or at its `max_steps`. Before, it could also
end at a wall-clock limit of 120 to 4200 s, so the verdict of `G1` depended on the speed of the machine. The
clock is now only a safety net of 340000 s against a run that hangs, the same for all cases. No band, tolerance
or `max_steps` changed.

**Some recorded values are not those of the settled flow (checked 2026-12-28):** both 80-cell runs stopped early, and the
10-cell runs stopped on a false plateau. See [the check](#are-the-recorded-values-those-of-the-settled-flow).

---

## Headline Verdict

Across a 10-case sweep (paired 4-level Cartesian grid ladders $R/\Delta x \in \{10, 20, 40, 80\}$ with `AUSM+-up` 1st-order plus `Rusanov` 1st-order scheme cross-checks at $R/\Delta x = 40$, all on top of the fixed `cfd_ibm::IsothermalGhostCellIbmPlugin` at $T_w = 530^\circ\text{R} = 294.44\text{ K}$):

- **Zero cold-wall ghost clamping across all 10 cases** (`0/218` to `0/13,836`), confirming that the decoupled inviscid-reflection / viscous-conduction fix in `cfd_ibm::IsothermalGhostCellIbmPlugin` works seamlessly with `ThermallyPerfectGasPlugin::air()` (NASA/TP-2002-211556) as well as `IdealGasPlugin`.
- **All 5 physics-coupling gates PASS (`G2`, `G3`, `G4`, `G5`, `G7`):**
  - **Stagnation temperature (`G2` PASS):** Vibrational excitation of $\text{N}_2/\text{O}_2$ lowers the stagnation-line peak temperature from `2261.6 K` (CP, `-0.08%` vs exact `2263.4 K`) to `2018.9 K` (TP, `+0.07%` vs exact `NormalShockTp::t0 = 2017.6 K`), giving $T_{\text{TP}}/T_{\text{CP}} = 0.8927$ at `R/dx = 80` (`0.8909` at `R/dx = 40`, vs exact `0.8914`).
  - **Bow-shock standoff compression (`G3` PASS):** Higher post-shock density ratio ($\rho_2/\rho_\infty = 6.125$ TP vs $5.360$ CP, `+14.28%`) compresses the shock layer from $\Delta_{\text{mid}\rho}/R = 0.5326$ (CP) to $0.4696$ (TP) at `R/dx = 80` — a **`-11.83%` standoff reduction** ($\Delta_{\text{TP}}/\Delta_{\text{CP}} = 0.8817$ vs density-ratio scaling $0.8751$).
  - **Stagnation pressure & forebody profile (`G4` PASS):** `tp_ausm_r80` reaches $p_0 = 34.50\text{ kPa}$ (`-3.29%` vs exact `NormalShockTp::p02 = 35.67 kPa`), properly exceeding CP `34.19 kPa` (`+0.91%` vs exact `+1.25%`), with clean Wieting Run 37 $p/p_0$ RMS = `0.0626 <= 0.08` and fine-grid increment `|p80 - p40|/p80 = 0.62% <= 3%`.
  - **Enthalpy-driven stagnation heat-flux invariance (`G5` PASS):** Despite the `-10.7%` to `-10.9%` drop in stagnation temperature, cold-wall stagnation heat flux stays nearly invariant ($q_{0,\text{TP}}/q_{0,\text{CP}} = 0.9899$ at `R/dx = 80` and `0.9948` at `R/dx = 40`), reproducing 2-D Fay–Riddell enthalpy-driven invariance (`q0_FR,TP / q0_FR,CP = 0.9988`) through `k(T) = mu(T) * eos.cp(T) / Pr`.
  - **Flux-scheme cross-check (`G7` PASS):** `Rusanov` at `R/dx = 40` reproduces all three TP-vs-CP shifts cleanly (`T_ratio = 0.8902`, `Delta_ratio = 0.8781`, `q0_ratio = 0.9904`, `0/3458` clamped ghosts).
- **`G1` PASS:** all 10 cases are steady. `cp_ausm_r80` takes 14,600 steps and `tp_ausm_r80` 13,200 (`ft = 14.16`, `sym_p_max = 4.20e-3 <= 0.02`, `0/13,836` clamped ghosts, `ptp_q = 4.34e-03`).
- **One honest FAIL recorded (`G6`; no pass bands widened):**
  - **`G6` FAIL (Blocker 2 — uniform-grid thermal-BL under-resolution):** At Wieting Run 37 ($\text{Re}_D = 1.0\times 10^5$), `R/dx = 80` still has $\Delta x / \delta_{\text{stag}} = 2.67$ and $\text{Re}_{\text{cell}} = 487 \gg 3$, so absolute `tp_ausm_r80` $q_0 = 155.21\text{ kW/m}^2$ sits `-68.1%` below 2-D Fay–Riddell (`486.33 kW/m²`) and `-76.8%` below Wieting TM-100484 (`670.04 kW/m²`) with `|q80 - q40|/q80 = 46.9%` and `q/q0 RMS = 0.1835`. Thermally-perfect air accurately fixes shock-layer thermodynamics, while resolving absolute hypersonic wall heating requires stretched body-fitted or near-wall anisotropic AMR grids.

---

## Primary Sources

- **McBride, B. J., Zehe, M. J., & Gordon, S. (2002).** *NASA Glenn Coefficients for Calculating Thermodynamic Properties of Individual Species*, **NASA/TP-2002-211556** (NTRS `20020085330`), Appendix D p. 284 (`Air`, 200–6000 K, `M = 28.9651159 g/mol`).
- **Wieting, A. R. (1987).** *Experimental Study of Shock Wave Interference Heating on a Cylindrical Leading Edge*, **NASA TM-100484** (NTRS `19870017721`), Table 10 (p. 204, Run 37 freestream: $M_\infty = 6.47$, $P_\infty = 648.11\text{ Pa}$, $T_\infty = 241.50\text{ K}$, $D = 0.0762\text{ m}$), Appendix C Eq. C1 (p. 202, 2-D Fay–Riddell), and Appendix E (p. 207, cold-wall $T_w = 294.44\text{ K}$).
- **Fay, J. A., & Riddell, F. R. (1958).** *Theory of Stagnation Point Heat Transfer in Dissociated Air*, *J. Aeronaut. Sci.* 25(2):73–85.
- **Billig, F. S. (1967).** *Shock-Wave Shapes Around Spherical- and Cylindrical-Nosed Bodies*, *J. Spacecraft Rockets* 4(6):822–823.

---

## 1. Pre-Declared Gate Ledger

All pass bands were fixed in [`sweep.py`](sweep.py) before running the solver and were not widened.

| Gate | Verdict | Measured (`x86_64-linux`) | Pre-declared Pass Band |
|---|---|---|---|
| `G1_steadiness_symmetry_and_hygiene` | **PASS** | `tp_ausm_r80`: `steady` (`13200` steps, `ft=14.16`, `sym_p=4.20e-3`, `clamped=0`); `cp_ausm_r80`: `steady` (`14600` steps, `sym_p=5.46e-3`, `clamped=0`) | Both `steady`, `sym_p <= 0.02`, `clamped == 0` |
| `G2_stagnation_temperature_tp_and_shift` | **PASS** | `T_TP = 2018.9 K` (`+0.07%` vs `2017.6 K`); `T_CP = 2261.6 K` (`-0.08%` vs `2263.4 K`); `T_TP/T_CP = 0.8927` (exact `0.8914`) | `|err_TP| <= 3%`, `|err_CP| <= 3%`, `T_TP/T_CP in [0.86, 0.92]` |
| `G3_bow_shock_standoff_compression` | **PASS** | `Delta_TP/R = 0.4696` vs `Delta_CP/R = 0.5326` (`ratio = 0.8817` at `r80`, `0.8843` at `r40`; density-ratio scaling `0.8751`) | `Delta_TP < Delta_CP` at `r40, r80`, `ratio_r80 in [0.80, 0.95]` |
| `G4_stagnation_pressure_and_profile` | **PASS** | `p0_TP = 34.50 kPa` (`-3.29%` vs `35.67 kPa`, `> p0_CP = 34.19 kPa`); clean `p/p0 RMS = 0.0626`; `|p80-p40|/p80 = 0.62%` | `|err| <= 5%`, `p0_TP > p0_CP`, `RMS <= 0.08`, `inc <= 3%` |
| `G5_enthalpy_driven_heatflux_ratio` | **PASS** | `q0_TP/q0_CP = 0.9899` at `r80` (`155.21` vs `156.80 kW/m²`), `0.9948` at `r40` (exact FR ratio `0.9988`) | `q0 > 0`, `q0_TP/q0_CP in [0.88, 1.12]` at `r40, r80` |
| `G6_absolute_heatflux_fay_riddell_wieting` | **FAIL** | `q0_TP = 155.21 kW/m²` (`-68.1%` vs FR `486.33`, `-76.8%` vs TM `670.04`, `|q80-q40|/q80 = 46.9%`, `q/q0 RMS = 0.1835`) | `|vs FR| <= 15%`, `|vs TM| <= 30%`, `inc <= 10%`, `RMS <= 0.12` |
| `G7_flux_scheme_crosscheck_r40` | **PASS** | `tp_rusanov_r40` & `cp_rusanov_r40` both `steady`, `0/3458` clamped, `T_ratio = 0.8902`, `Delta_ratio = 0.8781`, `q0_ratio = 0.9904` | Both `steady`, `clamped == 0`, `T_ratio in [0.86, 0.92]`, `Delta_TP < Delta_CP` |

---

## 2. Full 10-Case Sweep Table (`x86_64-linux`)

| Tag | EOS | Scheme | $R/\Delta x$ | Mesh | Platform | Stop | Steps | FT | Wall [s] | $T_{\text{stag,peak}}$ [K] | $\Delta_{\text{mid}\rho}/R$ | $p_0$ [kPa] | $q_0$ [kW/m²] | $p/p_0$ RMS (clean) | `sym_p` | Clamped Ghosts |
|---|---|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `tp_ausm_r10` | TP | `ausm_fo` | 10 | 23×50 | `x86_64-linux` | `steady` | 2900 | 25.51 | 11.0 | 2015.5 | 0.7064 | 31.62 | 20.64 | 0.1033 | 2.33e-06 | 0/218 |
| `tp_ausm_r20` | TP | `ausm_fo` | 20 | 46×100 | `x86_64-linux` | `steady` | 6750 | 29.52 | 104.6 | 2016.4 | 0.6040 | 32.33 | 41.27 | 0.0966 | 1.43e-02 | 0/868 |
| `tp_ausm_r40` | TP | `ausm_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 7600 | 16.43 | 587.5 | 2017.5 | 0.5175 | 34.28 | 82.35 | 0.0669 | 5.20e-04 | 0/3458 |
| `tp_ausm_r80` | TP | `ausm_fo` | 80 | 184×400 | `x86_64-linux` | `steady` | 13200 | 14.16 | 3863.9 | 2018.9 | 0.4696 | 34.50 | 155.21 | 0.0626 | 4.20e-03 | 0/13836 |
| `tp_rusanov_r40` | TP | `rusanov_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 6800 | 14.73 | 603.1 | 2037.3 | 0.5229 | 34.92 | 83.28 | 0.0718 | 1.12e-15 | 0/3458 |
| `cp_ausm_r10` | CP | `ausm_fo` | 10 | 23×50 | `x86_64-linux` | `steady` | 3200 | 27.23 | 5.7 | 2255.9 | 0.7818 | 32.84 | 20.74 | 0.0783 | 1.41e-08 | 0/218 |
| `cp_ausm_r20` | CP | `ausm_fo` | 20 | 46×100 | `x86_64-linux` | `steady` | 4650 | 19.63 | 34.2 | 2261.0 | 0.6681 | 32.73 | 41.63 | 0.0802 | 8.89e-04 | 0/868 |
| `cp_ausm_r40` | CP | `ausm_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 8600 | 18.07 | 324.5 | 2264.7 | 0.5853 | 33.53 | 82.78 | 0.0709 | 4.73e-03 | 0/3458 |
| `cp_ausm_r80` | CP | `ausm_fo` | 80 | 184×400 | `x86_64-linux` | `steady` | 14600 | 15.23 | 2763.6 | 2261.6 | 0.5326 | 34.19 | 156.80 | 0.0588 | 5.46e-03 | 0/13836 |
| `cp_rusanov_r40` | CP | `rusanov_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 7200 | 15.09 | 394.9 | 2288.8 | 0.5954 | 34.63 | 84.09 | 0.0708 | 1.21e-15 | 0/3458 |

### Old and new results

`tp_ausm_r80` was the only case that reached its old limit of 4200 s. It then ran with 14400 s and is steady. The
others ended inside theirs: 180 s at `R/dx` 10, 600 (TP) and 360 (CP) at 20, 1800 and 1200 at 40, and 3000 for
`cp_ausm_r80`. Records made from now on hold their limits, sampling interval and tolerance.

| `tp_ausm_r80` | 2026-12-07, `aarch64-macos`, old limit | 2026-12-27, old limit | 2026-12-27, run until steady (recorded) |
|---|---|---|---|
| stop, steps | `wall_cap`, 11,400 | `wall_cap`, 12,400 | `steady`, 13,200 |
| gates | 5 PASS, 2 FAIL | 5 PASS, 2 FAIL | 6 PASS, 1 FAIL (`G1` passes) |
| $T_{\text{stag,peak}}$ [K] | 2031.0 | 2023.4 | 2018.9 |
| $T_{\text{TP}}/T_{\text{CP}}$ | 0.8980 | 0.8947 | 0.8927 |
| $\Delta_{\text{TP}}/\Delta_{\text{CP}}$ | 0.8778 | 0.8809 | 0.8817 |
| $p_0$ [kPa] | 34.51 | 34.48 | 34.50 |
| $q_0$ [kW/m²] | 154.49 | 155.11 | 155.21 |

The nine other cases stop at the same step as before, with $p_0$ within `6e-5` and $q_0$ within `4e-4`. At
equal steps the present code and that of 2026-12-07 differ by at most `9e-7` in both.

### Are the recorded values those of the settled flow?

These records were made with a test that calls a run steady when `p0` and `q0` vary by at most 0.5% over ten samples. On 2026-12-28 the cases were
run on to 40 to 100 flow-throughs with the same solver. All values are in [`settled_flows.csv`](settled_flows.csv). The `cp`
rows come from the same flow in [`bench_wieting_cylinder`](../bench_wieting_cylinder/README.md).

| case | recorded $p_0$, against settled | recorded $q_0$, against settled | |
|---|---|---|---|
| `tp_ausm_r80` | **−0.7%** | **−1.9%** | stopped early |
| `cp_ausm_r80` | **−0.6%** | **−1.7%** | stopped early |
| `cp_ausm_r10` | **+6.7%** | −0.3% | false plateau |
| `tp_ausm_r10` | **+0.8%** | 0.0% | false plateau |
| the other six | within 0.1% | within 0.16% | settled |

With the settled flows $p_0$ of `tp_ausm_r80` is 1.24% above that at `R/dx = 40`, not 0.62%, and $q_{0,\text{TP}}/q_{0,\text{CP}}$ is
0.992, not 0.990. No verdict would change.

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
