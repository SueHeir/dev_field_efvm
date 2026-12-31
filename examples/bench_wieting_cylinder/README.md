# `bench_wieting_cylinder` — Wieting (1987, NASA TM-100484) Mach 6.47 Cylinder Hypersonic Pressure & Cold-Wall Heating Validation

**Record of 2026-12-31:** Arms A and B were run again with solver `43f9dd18` on `linux-x86_64`, for two reasons: a new
steadiness test, and second-order slopes that are now limited so that face states stay positive. **No verdict changed:**
Arm A 4 of 6 PASS, Arm B 4 of 4 PASS. Every first-order case now ends within 0.13% in `p0` and 0.31% in `q0` of the settled flow;
before, the 10-cell cases were 6.7% off. See [old and new](#old-and-new-results-of-arms-a-and-b).

**Arm C was not run again.** It holds its results of 2026-12-07, which stopped at the clock before the flows had settled. It
stays **FAIL, not settled**, 0 of 6.

**The steadiness test.** A run is steady when `p0` and `q0` each vary by at most 0.5% over the last 5 flow-throughs and the
top-to-bottom asymmetry is not growing towards 0.5% (`field_efvm_steady::SettledTest`). A run that has not settled after
100 flow-throughs stops as `not_settled`, which fails every gate that reads it, like any run that did not end as steady. Until
2026-12-31 the test was ten samples in a row, which stopped some runs too early. The clock is only a safety net of 340000 s
against a run that hangs. No band or `max_steps` changed.

**Status:** VALIDATION — gated against primary experimental tables (NASA TM-100484) and analytical hypersonic limits
**Evidence tier:** Experimental (NASA LaRC 8-ft HTT, Run 37 & Run 38 tables) + Analytical cross-checks (Rayleigh–Pitot, 2-D Fay–Riddell Eq. C1, Billig 1967)
**Platforms:** Arms A and B on `linux-x86_64`, Arm C on `aarch64-macos`

---

## Headline Verdict

- **Arm A (Primary — Cold Isothermal Wall, fixed `cfd_ibm::IsothermalGhostCellIbmPlugin` at $T_w = 530^\circ\text{R} = 294.44\text{ K}$):** **4 PASS, 2 FAIL of 6 pre-declared gates** (improved from **0 PASS, 6 FAIL** before the cold-wall ghost-density fix; **no pass bands relaxed**).
  Decoupling inviscid ghost reflection (`rho_g = rho_i, T_g = T_i`, zero inviscid wall mass flux) from viscous isothermal face conduction (`T_face = T_w`) in `cfd_ibm` + `cfd_solver` **completely eliminates Blocker 1**: clamped ghost count drops to **`0` across all 7 Arm A cases** (`0/34` to `0/274`). `AusmPlusUp` (`R/dx = 20, 40, 80`) and `Rusanov` (`R/dx = 40`) converge to `stop=steady`, `R/dx = 10` only after its symmetric flow has given way (`p0` falls between about 57 and 66 flow-throughs), with uncollapsed bow shocks ($\Delta/R = 0.5875$ at `R/dx = 40`, vs `0.0375` pre-fix) and carbuncle-free symmetry (`sym_p_max = 4.89e-3` for AUSM+-up, `1.23e-15` for Rusanov). `iso_ausm_fo_r80` is steady after 21,200 steps (`ft = 22.23`, `ptp_p = 1.18e-3`, `ptp_q = 4.70e-3`, `0/274` clamped ghosts, `sym_p_max = 1.04e-3`, $\Delta/R = 0.5312$). It **passes `G1`**, **`G2`** (clean pressure profile `RMS = 0.0560 <= 0.08`), **`G3`** (stagnation pressure `p0 = 34.38 kPa`, `-2.43%` vs RP and `-9.35%` vs TM), and **`G4`** (`|p80 - p40|/p80 = 2.54% <= 3%`). The heat-flux gates `G5` (`q/q0 RMS = 0.1679 > 0.12`, improving monotonically `0.2625 -> 0.2597 -> 0.2342 -> 0.1679` with grid refinement) and `G6` (`q0 = 159.23 kW/m²`, `-67.3%` vs 2-D Fay–Riddell, `-76.2%` vs TM-100484, `|q80 - q40|/q80 = 48.1% > 10%`) **fail honestly**, directly confirming **Blocker 2** (uniform-grid thermal boundary-layer under-resolution: $\Delta x / \delta_{\text{stag}} = 2.67$, $\text{Re}_{\text{cell}} = 487 \gg 3$ at `R/dx = 80`).
- **Arm B (Diagnostic Control — Adiabatic Viscous Wall, stock `cfd_ibm::GhostCellIbmPlugin`, Sutherland $\mu(T)$, $\text{Pr} = 0.72$):** **4 PASS, 0 FAIL of 4 surface-pressure and numerical-hygiene gates.**
  `adi_ausm_fo_r80` is steady after 18,800 steps: `sym_p_max = 3.81e-5`, `p0 = 34.50 kPa` (`-2.08%` vs Rayleigh–Pitot, `-9.02%` vs TM-100484 $P_0$), clean-tap pressure profile `RMS = 0.0557 <= 0.08`, fine-grid increment `|p80 - p40|/p80 = 2.52% <= 3%`, stagnation temperature `T_s0 = 2264.0 K` vs exact `2263.4 K`.
- **Arm C (Stretched-Grid Follow-Up — Wall-Clustered `UniformMesh` `x_edges`/`y_edges` around $x = -R$, Cold Isothermal Wall, `Re_cell = 100 -> 30 -> 10 -> 3`):** **0 PASS, 6 FAIL of 6 pre-declared gates** at finest `str_ausm_fo_re3` (`Re_cell = 3.00`, **no pass bands relaxed**).
  All 4 stretched cases run stably down to the Klopfer & Yee criterion ($\text{Re}_{\text{cell}} = 3.00$, $194 \times 126$, $R/\Delta x_{\text{stag}} = 12{,}983$, $\Delta x_{\text{stag}}/\delta_{\text{stag}} = 0.016$, $\text{AR}_{\text{stag}} = 162.3$) with **`0` clamped ghosts** (`0/144` to `0/206`), carbuncle-free symmetry (`sym_p_max = 7.59e-4` to `1.04e-3 <= 0.02`), and a pressure profile inside the `G2` band (`p/p0` clean-tap RMS `0.0625–0.0769 <= 0.08`). At `str_ausm_fo_re100` (`122 × 126`, `ft = 12.97`, `601.4 s`) the recorded `q0 = 512.01 kW/m²` is **one moment in a large swing, not a result**. **The earlier claim that it agrees with Fay–Riddell is withdrawn.** On this grid the answer depends on the flux: run on, AUSM⁺-up averages about **350 kW/m²** (`-28%` vs 2-D Fay–Riddell, still moving by 1.3%) and Rusanov is steady at **503 kW/m²** (`+3%`). Neither is a validated heating. Both are well above the settled `159.4 kW/m²` of uniform `r80` (`-67.3%`). The other three stretched cases were not run on, so whether their values mean anything is undecided. Pushing further to `Re_cell = 30 -> 10 -> 3` exposes two concrete remaining bottlenecks: (i) explicit diffusive-CFL stiffness ($\Delta t \propto \Delta x_{\text{stag}}^2$ drops to `2.00e-10 s` at `Re_cell = 3.0`, capping `str_ausm_fo_re3` at `ft = 0.44` / 100,000 steps in `2441.5 s`, failing `G1/G2/G3/G4/G6`), and (ii) rectilinear $x$-clustering anisotropy around a curved shoulder (`G5: q/q0 RMS = 0.5148 > 0.12`, because the cylinder surface exits the $x = -R$ fine band for $|\theta| \gtrsim 20^\circ$) plus `947–979 kW/m²` at `Re_cell = 30, 10`, far above Fay–Riddell but from flows that had not settled.

---

## Status of the Two Quantified Blockers for Coupled Hypersonic Wall Heating

1. **Blocker 1 — RESOLVED (`cfd_ibm::IsothermalGhostCellIbmPlugin` cold-wall ghost-density defect, $T_{\text{stag}} / T_w > 2$):**
   Previously, `apply_ibm_ghost_bc` wrote `T_g = max(2*T_w - T_i, 0.1*T_w)` and `rho_g = rho_i * (T_i / T_g)` into `state.u[solid]`, clamping `T_g` to `29.44 K` and injecting `77x` ghost density into the inviscid Riemann fluxes (`AusmPlusUp` NaN at steps 100–200, `Rusanov` 56.5% clamped ghosts and collapsed shock). `apply_ibm_ghost_bc` now keeps the inviscid ghost reflection density- and temperature-symmetric (`rho_g = rho_i, T_g = T_i, p_g = p_i, u_g = 2*u_w - u_i`, guaranteeing zero inviscid wall mass flux), while `cfd_solver::viscous_neighbour_thermal` / `assemble_viscous_pr_thermal` enforce `T_face = T_w` (`t_visc = 2*T_w - T_asker`, `k_face = 0.5*(k(T_w) + k(T_asker))`) directly in the viscous conduction flux. Result: `0` clamped ghosts across all 7 Arm A runs, clean steady convergence on `r10/r20/r40` + `rusanov_r40`, and `bench_wall_heatflux` still passes 46/46 gates unchanged.
2. **Blocker 2 — PARTIALLY ADDRESSED BY STRETCHED `UniformMesh` (Arm C), REMAINING STIFFNESS & CURVED-SHOULDER ANISOTROPY QUANTIFIED:**
   At TM-100484 Run 37 ($\text{Re}_D = 1.0 \times 10^5$), $\delta_{\text{stag}} \sim R / \sqrt{\text{Re}_R} \approx 0.178\text{ mm}$ ($R / \delta_{\text{stag}} \approx 214$). Fixing stretched-grid wall-flux spacing in `cfd_solver` (`viscous_neighbour_thermal_at_stretched`) and `cfd_ibm` (`compute_wall_heat_flux`, `compute_wall_forces`, `marker_force_system`, `refresh_cylinder_mask` ghost-band masking, and surface-adjacent ghost fallback) enables stable wall-clustered Cartesian `UniformMesh` (`x_edges`/`y_edges`) runs down to $\text{Re}_{\text{cell}} = 3.00$ ($\Delta x_{\text{stag}} / \delta_{\text{stag}} = 0.016$, `0` clamped ghosts). Stagnation heating leaves the uniform $1/\Delta x$ regime (about 350 with AUSM⁺-up and `503 kW/m²` with Rusanov at `Re_cell = 100`; the recorded values at 30, 10 and 3 are from unsettled flows), but reaching `stop=steady` at $\text{Re}_{\text{cell}} \le 3$ under explicit SSP-RK3 is blocked by the $\Delta t \propto \Delta x_{\text{stag}}^2$ diffusive CFL wall (`ft = 0.44` in `2441.5 s`), and rectilinear $x$-clustering degrades circumferential $q/q_0$ (`RMS = 0.51–0.61`) once the curved cylinder shoulder leaves the $x = -R$ cluster band. Full closure of `G1/G5/G6` requires local time stepping (`cfd_steady`) or implicit time integration together with body-fitted or wall-following anisotropic meshes.

---

## How to Run

```bash
python3 examples/bench_wieting_cylinder/reference_table.py          # regenerate TM-100484 reference JSON/CSV
python3 examples/bench_wieting_cylinder/sweep.py --plan             # print 18-case matrix & pre-declared pass bands
python3 examples/bench_wieting_cylinder/sweep.py --build            # release build
python3 examples/bench_wieting_cylinder/sweep.py --run              # run all 18 cases
uv run --with matplotlib --with numpy python3 examples/bench_wieting_cylinder/sweep.py --plot
```

---

## 1. Pre-Declared Gate Ledger

All pass bands were fixed in [`sweep.py`](sweep.py) before running the solver and were not widened.

### Arm A — Primary: Cold Isothermal Wall (`IsothermalGhostCellIbmPlugin`, $T_w = 294.44\text{ K}$)

| Gate | Verdict | Measured (`iso_ausm_fo_r80`) | Pre-declared Pass Band |
|---|---|---|---|
| `G1_steadiness_and_symmetry` | **PASS** | `stop=steady` (`ft=22.23`, 21,200 steps), `sym_p_max=1.042e-03` | `stop=steady` and `sym_p_max <= 0.02` |
| `G2_pressure_profile_norm` | **PASS** | `RMS(clean)=0.0560` ($n=39$), `RMS(all)=0.1185` | `RMS(clean) <= 0.08` |
| `G3_stagnation_pressure_abs` | **PASS** | `p0=34377.1 Pa` (vs RP `-2.43%`, vs TM `-9.35%`) | `|vs RP| <= 5%` and `|vs TM| <= 12%` |
| `G4_pressure_grid_convergence` | **PASS** | `|p80-p40|/p80=2.54%`, `p_obs=-0.11`, no GCI | `|p80-p40|/p80 <= 3%` |
| `G5_heatflux_profile_norm` | **FAIL** | `RMS=0.1679` ($n=31$; monotone `0.2625 -> 0.2597 -> 0.2342 -> 0.1679`) | `RMS <= 0.12` |
| `G6_stagnation_heatflux_abs_and_gci` | **FAIL** | `q0=159.23 kW/m2` (vs FR `-67.3%`, vs TM `-76.2%`, `|q80-q40|/q80=48.1%`) | `|q80-q40|/q80 <= 10%`, `|vs FR| <= 15%`, `|vs TM| <= 30%` |

### Arm B — Diagnostic Control: Adiabatic Viscous Wall (`GhostCellIbmPlugin`, Sutherland + $\text{Pr}=0.72$)

| Gate | Verdict | Measured (`adi_ausm_fo_r80`) | Pre-declared Pass Band |
|---|---|---|---|
| `G1_steadiness_and_symmetry` | **PASS** | `stop=steady` (`ft=19.36`, 18,800 steps), `sym_p_max=3.814e-05` | `stop=steady` and `sym_p_max <= 0.02` |
| `G2_pressure_profile_norm` | **PASS** | `RMS(clean)=0.0557` ($n=39$), `RMS(all)=0.1178` | `RMS(clean) <= 0.08` |
| `G3_stagnation_pressure_abs` | **PASS** | `p0=34499.6 Pa` (vs RP `-2.08%`, vs TM `-9.02%`) | `|vs RP| <= 5%` and `|vs TM| <= 12%` |
| `G4_pressure_grid_convergence` | **PASS** | `|p80-p40|/p80=2.52%` | `|p80-p40|/p80 <= 3%` |

**`G4` passes, but `p0` does not converge on these grids.** In Arm A it rises by 809 Pa from `R/dx = 20` to 40 and by
872 Pa from 40 to 80, in Arm B by 886 and 870 Pa. The steps do not shrink (`p_obs` about 0), so no GCI can be given.

### Arm C — Wall-Clustered Stretched `UniformMesh` (`x_edges`/`y_edges` around $x = -R$, Cold Isothermal Wall)

| Gate | Verdict | Measured (`str_ausm_fo_re3`) | Pre-declared Pass Band |
|---|---|---|---|
| `G1_steadiness_and_symmetry` | **FAIL** | `stop=wall_cap` (`ft=0.44`, 100,000 steps on 2400 s cap), `sym_p_max=1.042e-03` | `stop=steady` and `sym_p_max <= 0.02` |
| `G2_pressure_profile_norm` | **FAIL** | `RMS(clean)=0.0769` ($n=39$), `RMS(all)=0.1405`, `stop=wall_cap` | `RMS(clean) <= 0.08` |
| `G3_stagnation_pressure_abs` | **FAIL** | `p0=40232.4 Pa` (vs RP `+14.19%`, vs TM `+6.09%`; `re100` at `ft=12.97`: `35945.8 Pa`, `+2.03%` vs RP, not settled) | `|vs RP| <= 5%` and `|vs TM| <= 12%` |
| `G4_pressure_grid_convergence` | **FAIL** | `|p_re3-p_re10|/p_re3=7.28%` (`re3` still relaxing at `ft=0.44`) | `<= 3%` |
| `G5_heatflux_profile_norm` | **FAIL** | `RMS=0.5148` ($n=31$; rectilinear $x$-cluster leaves shoulder coarse) | `RMS <= 0.12` |
| `G6_stagnation_heatflux_abs_and_gci` | **FAIL** | `q0=1133.99 kW/m2` (vs FR `+132.9%`, vs TM `+69.2%`, `|q_re3-q_re10|/q_re3=13.7%`; `re100`: `512.01 kW/m2` recorded in a swing; about 350 on average later, and 503 with Rusanov) | `inc <= 10%`, `|vs FR| <= 15%`, `|vs TM| <= 30%` |

---

## 2. Full 18-Case Run Table

| Tag | Wall | Scheme | $R/\Delta x$ | Mesh | Platform | Stop | Steps | FT | Wall [s] | $p_0$ [kPa] | $q_0$ [kW/m²] | $p/p_0$ RMS (clean) | `sym_p` | $\Delta/R$ | Clamped Ghosts |
|---|---|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `iso_ausm_fo_r10` | iso | `ausm_fo` | 10 | 23×50 | `linux-x86_64` | `steady` | 8400 | 71.9 | 20.8 | 30.76 | 20.80 | 0.1104 | 2.13e-02 | 0.8500 | 0/34 |
| `iso_ausm_fo_r20` | iso | `ausm_fo` | 20 | 46×100 | `linux-x86_64` | `steady` | 6900 | 29.3 | 77.3 | 32.70 | 41.63 | 0.0809 | 5.55e-03 | 0.6750 | 0/68 |
| `iso_ausm_fo_r40` | iso | `ausm_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 9400 | 19.8 | 907.6 | 33.51 | 82.62 | 0.0711 | 4.89e-03 | 0.5875 | 0/136 |
| `iso_ausm_fo_r80` | iso | `ausm_fo` | 80 | 184×400 | `linux-x86_64` | `steady` | 21200 | 22.2 | 5829.3 | 34.38 | 159.23 | 0.0560 | 1.04e-03 | 0.5312 | 0/274 |
| `iso_ausm_muscl_r40` | iso | `ausm_muscl` | 40 | 92×200 | `linux-x86_64` | `not_settled` | 63000 | 100.2 | 4871.4 | 34.54 | 83.36 | 0.0540 | 3.21e-02 | 0.5125 | 0/136 |
| `iso_rusanov_fo_r40` | iso | `rusanov_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 7600 | 15.9 | 780.9 | 34.63 | 84.06 | 0.0708 | 1.23e-15 | 0.5875 | 0/136 |
| `iso_hllc_fo_r40` | iso | `hllc_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 22600 | 48.0 | 1467.9 | 25.65 | 72.27 | 0.2221 | 2.98e-01 | 0.5875 | 0/136 |
| `adi_ausm_fo_r10` | adi | `ausm_fo` | 10 | 23×50 | `linux-x86_64` | `steady` | 8100 | 69.4 | 19.5 | 30.76 | *(20.79)* | 0.1129 | 2.08e-02 | 0.8500 | 0/34 |
| `adi_ausm_fo_r20` | adi | `ausm_fo` | 20 | 46×100 | `linux-x86_64` | `steady` | 7500 | 31.8 | 80.9 | 32.74 | *(41.67)* | 0.0803 | 5.24e-03 | 0.6750 | 0/68 |
| `adi_ausm_fo_r40` | adi | `ausm_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 9600 | 20.2 | 1089.0 | 33.63 | *(83.41)* | 0.0698 | 3.39e-03 | 0.5875 | 0/136 |
| `adi_ausm_fo_r80` | adi | `ausm_fo` | 80 | 184×400 | `linux-x86_64` | `steady` | 18800 | 19.4 | 5049.9 | 34.50 | *(166.89)* | 0.0557 | 3.81e-05 | 0.5312 | 0/274 |
| `adi_ausm_muscl_r40` | adi | `ausm_muscl` | 40 | 92×200 | `linux-x86_64` | `not_settled` | 63000 | 100.1 | 5271.9 | 35.11 | *(84.29)* | 0.0462 | 1.28e-02 | 0.5125 | 0/136 |
| `adi_rusanov_fo_r40` | adi | `rusanov_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 7600 | 15.9 | 800.7 | 34.64 | *(87.31)* | 0.0718 | 1.21e-15 | 0.6125 | 0/136 |
| `adi_hllc_fo_r40` | adi | `hllc_fo` | 40 | 92×200 | `linux-x86_64` | `steady` | 20200 | 42.8 | 1222.3 | 25.64 | *(82.42)* | 0.2225 | 2.98e-01 | 0.5875 | 0/136 |
| `str_ausm_fo_re100` | iso (str) | `ausm_fo` | 389 ($\text{Re}_{\text{cell}}=100$) | 122×126 | `aarch64-macos` | `wall_cap` | 35750 | 13.0 | 601.4 | 35.95 | 512.01 | 0.0672 | 7.59e-04 | *(BL)* | 0/144 |
| `str_ausm_fo_re30` | iso (str) | `ausm_fo` | 1298 ($\text{Re}_{\text{cell}}=30$) | 146×126 | `aarch64-macos` | `wall_cap` | 69000 | 7.1 | 1201.2 | 37.20 | 947.14 | 0.0674 | 7.63e-04 | *(BL)* | 0/162 |
| `str_ausm_fo_re10` | iso (str) | `ausm_fo` | 3895 ($\text{Re}_{\text{cell}}=10$) | 168×126 | `aarch64-macos` | `wall_cap` | 79000 | 2.2 | 1801.0 | 37.30 | 979.18 | 0.0625 | 7.79e-04 | *(BL)* | 0/180 |
| `str_ausm_fo_re3` | iso (str) | `ausm_fo` | 12983 ($\text{Re}_{\text{cell}}=3$) | 194×126 | `aarch64-macos` | `wall_cap` | 100000 | 0.4 | 2441.5 | 40.23 | 1133.99 | 0.0769 | 1.04e-03 | *(BL)* | 0/206 |

*Note: Parenthesized $q_0$ values on Arm B are diagnostic post-hoc marker evaluations $k_{\text{eff}}(T_{\text{stag}} - T_w)/(1.5\Delta x)$ on the adiabatic shock layer; they double identically ($2.00\times$) at each grid doubling, directly illustrating the $1/\Delta x$ scaling of an unresolved uniform-grid boundary layer ($\Delta x / \delta_{\text{stag}} = 2.67$ at $R/\Delta x = 80$). On Arm C, `*(BL)*` notes that the peak stagnation-line $|\partial\rho/\partial x|$ detector picks up the resolved cold-wall thermal boundary layer ($\Delta/R = 0.0040 \to 0.0001$, where $\rho$ jumps $\sim 7\times$ across $\delta_{\text{stag}}$) rather than the outer bow shock.*

### Old and new results of Arms A and B

| | 2026-12-07, old limits | 2026-12-27, old steadiness test | 2026-12-31 (recorded) |
|---|---|---|---|
| platform | `aarch64-macos` | `x86_64-linux` | `linux-x86_64` |
| Arm A | 3 PASS, 3 FAIL | 4 PASS, 2 FAIL | 4 PASS, 2 FAIL |
| Arm B | 4 PASS | 4 PASS | 4 PASS |
| Arm A `G4`: $\lvert p_{80}-p_{40}\rvert/p_{80}$ | 1.97% | 1.91% | 2.54% |
| Arm B `G4`: $\lvert p_{80}-p_{40}\rvert/p_{80}$ | 2.55% | 2.55% | 2.52% |

Each cell gives the stop reason, flow-throughs, $p_0$ [kPa] and $q_0$ [kW/m²]:

| case | 2026-12-27, old steadiness test | 2026-12-31 | why it differs |
|---|---|---|---|
| `iso_ausm_fo_r10` | `steady` 27.2, 32.84, 20.74 | `steady` 71.9, 30.76, 20.80 | old test stopped on a false plateau |
| `adi_ausm_fo_r10` | `steady` 27.2, 32.85, 20.74 | `steady` 69.4, 30.76, 20.79 | the same |
| `iso_ausm_fo_r80` | `steady` 15.2, 34.19, 156.80 | `steady` 22.2, 34.38, 159.23 | old test stopped too early |
| `adi_ausm_fo_r80` | `steady` 16.2, 34.49, 167.07 | `steady` 19.4, 34.50, 166.89 | the same, hardly any effect |
| `iso_ausm_muscl_r40` | `non_finite` | `not_settled` 100.2, 34.54, 83.36 | limited slopes: no blow-up |
| `adi_ausm_muscl_r40` | `non_finite` | `not_settled` 100.1, 35.11, 84.29 | the same |
| the other eight | `steady` 15.1 to 47.2 | `steady` 15.9 to 48.0 | $p_0$ and $q_0$ within 0.2% of the old values |

- **The two `ausm_muscl` cases no longer blow up, but they never settle.** They ran to the cap of 100 flow-throughs, where $p_0$
  still moved by 5% over the last 5. Their values are those of one moment, not results. No gate reads them.
- **The `R/dx = 10` flow becomes slightly asymmetric.** The asymmetry is 0.1% near 50 flow-throughs and 2% once settled.
  `p0` is flat up to 55 and falls by 6% between about 57 and 66. The old test stopped before that.
- **Ghost-cell counts:** earlier versions of this file gave 218 to 13,836. That was wrong here only; the recorded
  results always held 34, 68, 136 and 274.
- **HLLC loses its symmetry late**, after about 20 flow-throughs in `iso_hllc_fo_r40`, and $p_0$ then falls from 32.1 to 25.7 kPa.
  No gate uses the HLLC cases.
- The limits of 2026-12-07 were 120 to 2400 s of wall-clock time. They stopped `iso_ausm_fo_r80` and `iso_hllc_fo_r40`.
- At equal steps the solvers of 2026-12-07 and 2026-12-27 differ by at most `6e-7` in $p_0$ and $q_0$ for first-order AUSM⁺-up
  and Rusanov, and `7e-5` for HLLC.

### Are the recorded values those of the settled flow?

Yes, for every first-order case of Arms A and B. On 2026-12-28 each of them, and `str_ausm_fo_re100`, was run on to 45 to
150 flow-throughs. All values are in [`settled_flows.csv`](settled_flows.csv).

| case | recorded $p_0$, against settled | recorded $q_0$, against settled | |
|---|---|---|---|
| Arms A and B, first order (12 cases) | within 0.13% | within 0.31% | settled |
| `iso_ausm_muscl_r40`, `adi_ausm_muscl_r40` | - | - | never settle |
| `str_ausm_fo_re100` | **+5.6%** | **+46%** | in a swing |
| `str_ausm_fo_re30`, `re10`, `re3` | not run on | not run on | undecided |

- **Swing of the stretched case:** [`re100_history.csv`](re100_history.csv). `q0` falls from 653 to 465 kW/m² between
  8 and 12 flow-throughs, is back at 629 at 15, and from 30 on moves between 346 and 363.
  The cause is numerical: on the same grid Rusanov does not swing and is steady from 17 flow-throughs on, at 503
  ([`re100_rusanov_history.csv`](re100_rusanov_history.csv)). That is one grid and a very dissipative flux, so its
  3% above Fay–Riddell is no validation either.

---

## 3. Figures

![Surface pressure distribution vs TM-100484 Run 37 and Run 38](plots/surface_pressure.png)

The `MUSCL` curve on the right is one moment of a flow that does not settle, not a result.

![Cold-wall heat flux diagnostic vs TM-100484 Run 37 and 2-D Fay-Riddell](plots/surface_heatflux.png)

![Grid convergence and flux-scheme cross-check](plots/grid_convergence.png)

![Arm C wall-clustered stretched-grid Re_cell convergence](plots/stretched_recell_convergence.png)

The `re100` point was recorded in a swing and is not a settled value: its closeness to the Fay–Riddell line is not an
agreement. See [the check](#are-the-recorded-values-those-of-the-settled-flow).

---

## 4. Primary-Source Provenance (NASA TM-100484)

All constants and tabulated reference points in [`reference_table.json`](reference_table.json) and [`reference_table.csv`](reference_table.csv) were read directly from the scanned NASA report (Allan R. Wieting, *Experimental Study of Shock Wave Interference Heating on a Cylindrical Leading Edge*, NASA TM-100484, May 1987, NTRS 19870017721), **not** from `benchmarks.csv`:

- **Geometry (Abstract & Ch. 3.3, p. 37):** Circular cylinder, $D = 3.0\text{ in} = 0.0762\text{ m}$ ($R = 0.0381\text{ m}$).
- **Run 37 Freestream (Table 10, p. 204):** $M_\infty = 6.47$, $P_\infty = 0.0940\text{ psia} = 648.11\text{ Pa}$, $T_\infty = 434.7^\circ\text{R} = 241.50\text{ K}$, $\rho_\infty = 0.566\times 10^{-3}\text{ lbm/ft}^3 = 0.009066\text{ kg/m}^3$, $u_\infty = 6674\text{ ft/s} = 2034.24\text{ m/s}$, $\text{Re}_\infty = 0.400\times 10^6\text{ /ft} = 1.312\times 10^6\text{ /m}$, $T_T = 3341^\circ\text{R} = 1856.1\text{ K}$, $P_T = 380\text{ psia} = 2.620\text{ MPa}$.
- **Cold-wall reference & normalizations (Appendix E, pp. 206–208):** Cold-wall corrected column `Q/Qo[cw]` is reduced to uniform $T_w = 530^\circ\text{R} = 294.44\text{ K}$, normalized by $Q_0 = 59\text{ Btu/(ft}^2\cdot\text{s)} = 670.03\text{ kW/m}^2$ and $P_0 = 5.5\text{ psia} = 37.921\text{ kPa}$.
- **Transcription notes from the original PDF:**
  1. Appendix E p. 223 (Run 65) prints byte-identical data rows to p. 208 (Run 38) — an apparent typesetting duplication in the 1987 NASA report; Run 37 is therefore the primary baseline and Run 38 is committed for experimental repeatability.
  2. Six pressure taps (Gages 9, 13, 14, 17, 18, 29 at $\theta = -35^\circ, -25^\circ, -20^\circ, -17^\circ, -16^\circ, -10^\circ$) read systematically low in **both** Run 37 and Run 38 (e.g., `0.528–0.630` where adjacent taps read `0.887–0.935`). All 46 taps are committed verbatim; `G2` gates on the 39 clean taps and reports the all-45-tap RMS alongside (`0.1180`).
- **Calorically perfect air analytical cross-checks** (`IdealGas::air()`: $\gamma = 1.4, R = 287.058\text{ J/(kg}\cdot\text{K)}$, Sutherland $\mu(T)$, $\text{Pr} = 0.72$):
  - Rayleigh–Pitot normal-shock stagnation pressure: $P_{t2,\text{RP}} = 35{,}231.8\text{ Pa}$ ($5.110\text{ psia}$, $-7.09\%$ vs TM's rounded $5.5\text{ psia}$).
  - 2-D Fay–Riddell stagnation heat flux (TM-100484 Appendix C Eq. C1, $C = 0.567$): $q_{0,\text{FR}} = 486.92\text{ kW/m}^2$ ($42.88\text{ Btu/(ft}^2\cdot\text{s)}$, $-27.3\%$ vs TM's $59\text{ Btu/(ft}^2\cdot\text{s)}$; Wieting p. 56 similarly notes Pratt & Whitney's body-fitted VSL code predicted $Q_0$ 18% below experiment).
  - Billig (1967) bow-shock standoff: $\Delta/R = 0.386\exp(4.67/6.47^2) = 0.4316$.

---

## 5. Honest Weaknesses

1. **Calorically perfect air vs. 8-ft HTT methane–air combustion products:** The LaRC 8-ft HTT burns methane and air ($R \approx 296\text{ J/(kg}\cdot\text{K)}$, $\gamma_\infty \approx 1.383$, thermally perfect $c_p(T)$ with $T_T = 1856\text{ K}$ vs. calorically perfect $T_{t2} = 2263\text{ K}$). `dev_field_efvm` currently ships only calorically perfect `IdealGas::air()`, which introduces an irreducible $\sim 7\%$ stagnation-pressure offset and $\sim 10\text{–}27\%$ stagnation-heating offset against the 8-ft HTT tables.
2. **Staircase IBM on a uniform Cartesian grid:** Even after Blocker 1 is fixed, `UniformMesh` + `cfd_ibm` cannot resolve $\delta_{\text{stag}} = 0.178\text{ mm}$ at $\text{Re}_D = 10^5$ without stretched or body-fitted/anisotropic-AMR grids, and first-order Godunov still leaves a $+23\%$ bow-shock standoff offset at `R/dx = 80` (`0.5312` vs Billig's `0.4316`).
3. **Second order does not settle on the staircased body:** `ausm_muscl` (MUSCL-minmod) blew up in the first step until second-order slopes were limited. It now stays physical in both arms but never settles within 100 flow-throughs, as in `bench_billig_standoff`.
4. **Arm C still stopped at the old wall-clock limits**, at `ft` 13.0, 7.1, 2.2 and 0.44, so its values are those of unfinished flows. It was not run again on 2026-12-31.
5. **Total wall heat of Arm C corrected on 2026-12-25:** `q_total_wall_w` and `area_wall_m2` of the stretched cases also counted a few outflow faces, 2.2% of the area. The areas now follow from the mesh, and the totals at `Re_cell` 100 and 30 from repeat runs. Those at 10 and 3 were not repeated, so their totals are `null` with the reason beside them. No gate, figure or conclusion uses these fields. On the uniform grids up to `R/dx = 40` the staircase total is 3.5 to 4 times the marker total; in the stretched cases at `Re_cell` 100 and 30 it is 0.45 and 0.15 of it.
6. **Marker totals are slightly off in three stretched cases:** `q_total_marker_w` and `area_marker_m2` at `Re_cell` 30, 10 and 3 count 40 of the 64 marker angles, two of them past the outflow boundary. The area is 5.3% too large there. The heat is 0.1% too low in `str_ausm_fo_re30`; it was not measured in the other two. No gate or figure uses these values. The benchmark now counts only markers inside the domain.
7. **Surface profiles of the stretched cases used the wrong cell width at some angles:** the probe distance was taken from the cell below the surface point, not the one that holds it. This affects `p`, `q`, `p_norm_rms_*`, `q_norm_rms`, `sym_p_max` and `sym_q_max` (and so gates `G2` and `G5`) of all four `str_*` cases, at about 70 of 201 angles each. `p0`, `q0`, the wall totals and the uniform grids are not affected. The benchmark now takes the right cell; the recorded values are unchanged. A repeat of `str_ausm_fo_re100` gives the same flow, `q` different by up to 5.7% and `p` by up to 0.2%, and nearly the same profile errors (`p` 0.0673 against 0.0672, `q` 0.5080 against 0.5074). Its `sym_p_max` falls from `7.6e-4` to `1.3e-7`: the asymmetry was not in the flow. The other three cases were not repeated. One of them, `str_ausm_fo_re3`, is inside the `G2` band only narrowly (0.0769, band 0.08).
