# `bench_wieting_cylinder` — Wieting (1987, NASA TM-100484) Mach 6.47 Cylinder Hypersonic Pressure & Cold-Wall Heating Validation

**Record of 2026-12-27:** Arms A and B were run again with solver `8dd4c860` on `x86_64-linux`. Arm A `G1` goes
from FAIL to PASS, because `iso_ausm_fo_r80` may now run until it is steady. No other verdict changed. See
[old and new](#old-and-new-results-of-arms-a-and-b). Arm C still holds its results of 2026-12-07, which
stopped at the old limits.

**Proposed steadiness test, records not yet made with it.** The benchmark now calls a run steady when `p0` and `q0`
each vary by at most 0.5% over the last 5 flow-throughs and the top-to-bottom asymmetry is not growing towards 0.5%
(`field_efvm_steady::SettledTest`). A run that has not settled after 100 flow-throughs stops as `not_settled`, which
fails every gate that reads it, like any run that did not end as steady. The values below come from the old test, ten
samples in a row, which stopped some runs too early. All four Arm C runs stopped at the clock, so its `G2` goes from
PASS to FAIL: its pressure profile is inside the band, but it is not that of a settled flow.

**Limits changed on 2026-12-27.** A case now ends when it is steady or at its `max_steps`. Before, it could also
end at a wall-clock limit of 120 to 2400 s, so the verdict of `G1` depended on the speed of the machine. The
clock is now only a safety net of 340000 s against a run that hangs, the same for all cases. No band, tolerance
or `max_steps` changed.

**Some recorded values are not those of the settled flow (checked 2026-12-28):** `iso_ausm_fo_r80` stopped early, the
10-cell runs stopped on a false plateau, and the stretched runs swing. See [the check](#are-the-recorded-values-those-of-the-settled-flow).
The verdicts are those of the recorded values.

**Status:** VALIDATION — gated against primary experimental tables (NASA TM-100484) and analytical hypersonic limits
**Evidence tier:** Experimental (NASA LaRC 8-ft HTT, Run 37 & Run 38 tables) + Analytical cross-checks (Rayleigh–Pitot, 2-D Fay–Riddell Eq. C1, Billig 1967)
**Platforms:** Arms A and B on `x86_64-linux`, Arm C on `aarch64-macos`

---

## Headline Verdict

- **Arm A (Primary — Cold Isothermal Wall, fixed `cfd_ibm::IsothermalGhostCellIbmPlugin` at $T_w = 530^\circ\text{R} = 294.44\text{ K}$):** **4 PASS, 2 FAIL of 6 pre-declared gates** (improved from **0 PASS, 6 FAIL** before the cold-wall ghost-density fix; **no pass bands relaxed**).
  Decoupling inviscid ghost reflection (`rho_g = rho_i, T_g = T_i`, zero inviscid wall mass flux) from viscous isothermal face conduction (`T_face = T_w`) in `cfd_ibm` + `cfd_solver` **completely eliminates Blocker 1**: clamped ghost count drops to **`0` across all 7 Arm A cases** (`0/218` to `0/13,836`). `AusmPlusUp` (`R/dx = 20, 40, 80`) and `Rusanov` (`R/dx = 40`) converge to `stop=steady` (`R/dx = 10` also stops there, but on [a false plateau](#are-the-recorded-values-those-of-the-settled-flow), and `R/dx = 80` a little early) with uncollapsed bow shocks ($\Delta/R = 0.5875$ at `R/dx = 40`, vs `0.0375` pre-fix) and carbuncle-free symmetry (`sym_p_max = 4.73e-3` for AUSM+-up, `1.16e-15` for Rusanov). `iso_ausm_fo_r80` is steady after 14,600 steps (`ft = 15.23`, `ptp_p = 2.20e-3`, `ptp_q = 4.45e-3`, `0/13,836` clamped ghosts, `sym_p_max = 5.46e-3`, $\Delta/R = 0.5312$). It **passes `G1`**, **`G2`** (clean pressure profile `RMS = 0.0588 <= 0.08`), **`G3`** (stagnation pressure `p0 = 34.19 kPa`, `-2.97%` vs RP and `-9.85%` vs TM), and **`G4`** (`|p80 - p40|/p80 = 1.91% <= 3%`). The heat-flux gates `G5` (`q/q0 RMS = 0.1706 > 0.12`, improving monotonically `0.2645 -> 0.2602 -> 0.2332 -> 0.1706` with grid refinement) and `G6` (`q0 = 156.80 kW/m²`, `-67.8%` vs 2-D Fay–Riddell, `-76.6%` vs TM-100484, `|q80 - q40|/q80 = 47.2% > 10%`) **fail honestly**, directly confirming **Blocker 2** (uniform-grid thermal boundary-layer under-resolution: $\Delta x / \delta_{\text{stag}} = 2.67$, $\text{Re}_{\text{cell}} = 487 \gg 3$ at `R/dx = 80`).
- **Arm B (Diagnostic Control — Adiabatic Viscous Wall, stock `cfd_ibm::GhostCellIbmPlugin`, Sutherland $\mu(T)$, $\text{Pr} = 0.72$):** **4 PASS, 0 FAIL of 4 surface-pressure and numerical-hygiene gates.**
  `adi_ausm_fo_r80` is steady after 15,800 steps: `sym_p_max = 3.39e-4`, `p0 = 34.49 kPa` (`-2.12%` vs Rayleigh–Pitot, `-9.06%` vs TM-100484 $P_0$), clean-tap pressure profile `RMS = 0.0558 <= 0.08`, fine-grid increment `|p80 - p40|/p80 = 2.55% <= 3%`, stagnation temperature `T_s0 = 2265.7 K` vs exact `2263.4 K`.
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
| `G1_steadiness_and_symmetry` | **PASS** | `stop=steady` (`ft=15.23`, 14,600 steps), `sym_p_max=5.465e-03` | `stop=steady` and `sym_p_max <= 0.02` |
| `G2_pressure_profile_norm` | **PASS** | `RMS(clean)=0.0588` ($n=39$), `RMS(all)=0.1214` | `RMS(clean) <= 0.08` |
| `G3_stagnation_pressure_abs` | **PASS** | `p0=34186.2 Pa` (vs RP `-2.97%`, vs TM `-9.85%`) | `|vs RP| <= 5%` and `|vs TM| <= 12%` |
| `G4_pressure_grid_convergence` | **PASS** | `|p80-p40|/p80=1.91%`, `p_obs=0.31`, `GCI=10.09%` | `|p80-p40|/p80 <= 3%` |
| `G5_heatflux_profile_norm` | **FAIL** | `RMS=0.1706` ($n=31$; monotone `0.2645 -> 0.2602 -> 0.2332 -> 0.1706`) | `RMS <= 0.12` |
| `G6_stagnation_heatflux_abs_and_gci` | **FAIL** | `q0=156.80 kW/m2` (vs FR `-67.8%`, vs TM `-76.6%`, `|q80-q40|/q80=47.2%`) | `|q80-q40|/q80 <= 10%`, `|vs FR| <= 15%`, `|vs TM| <= 30%` |

### Arm B — Diagnostic Control: Adiabatic Viscous Wall (`GhostCellIbmPlugin`, Sutherland + $\text{Pr}=0.72$)

| Gate | Verdict | Measured (`adi_ausm_fo_r80`) | Pre-declared Pass Band |
|---|---|---|---|
| `G1_steadiness_and_symmetry` | **PASS** | `stop=steady` (`ft=16.18`, 15,800 steps), `sym_p_max=3.386e-04` | `stop=steady` and `sym_p_max <= 0.02` |
| `G2_pressure_profile_norm` | **PASS** | `RMS(clean)=0.0558` ($n=39$), `RMS(all)=0.1180` | `RMS(clean) <= 0.08` |
| `G3_stagnation_pressure_abs` | **PASS** | `p0=34486.2 Pa` (vs RP `-2.12%`, vs TM `-9.06%`) | `|vs RP| <= 5%` and `|vs TM| <= 12%` |
| `G4_pressure_grid_convergence` | **PASS** | `|p80-p40|/p80=2.55%` | `|p80-p40|/p80 <= 3%` |

**The `G4` numbers of both arms are those of runs that stopped a little early.** With the settled flows
`|p80-p40|/p80` is 2.46% in Arm A and 2.45% in Arm B, still inside the band. **But `p0` does not converge on these
grids:** in Arm A it rises by 850 Pa from `R/dx = 20` to 40 and by 848 Pa from 40 to 80 (`p_obs` about 0), so no GCI
can be given, and the recorded 10.1% means nothing. In Arm B `p_obs` is 0.12.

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
| `iso_ausm_fo_r10` | iso | `ausm_fo` | 10 | 23×50 | `x86_64-linux` | `steady` | 3200 | 27.2 | 5.7 | 32.84 | 20.74 | 0.0783 | 1.41e-08 | 0.7500 | 0/218 |
| `iso_ausm_fo_r20` | iso | `ausm_fo` | 20 | 46×100 | `x86_64-linux` | `steady` | 4650 | 19.6 | 33.7 | 32.73 | 41.63 | 0.0802 | 8.89e-04 | 0.6750 | 0/868 |
| `iso_ausm_fo_r40` | iso | `ausm_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 8600 | 18.1 | 542.0 | 33.53 | 82.78 | 0.0709 | 4.73e-03 | 0.5875 | 0/3458 |
| `iso_ausm_fo_r80` | iso | `ausm_fo` | 80 | 184×400 | `x86_64-linux` | `steady` | 14600 | 15.2 | 2545.9 | 34.19 | 156.80 | 0.0588 | 5.46e-03 | 0.5312 | 0/13836 |
| `iso_ausm_muscl_r40` | iso | `ausm_muscl` | 40 | 92×200 | `x86_64-linux` | `non_finite` | 200 | 0.3 | 10.4 | NaN | NaN | NaN | — | — | 0/3458 |
| `iso_rusanov_fo_r40` | iso | `rusanov_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 7200 | 15.1 | 454.9 | 34.63 | 84.09 | 0.0708 | 1.16e-15 | 0.5875 | 0/3458 |
| `iso_hllc_fo_r40` | iso | `hllc_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 22200 | 47.2 | 838.0 | 25.67 | 72.32 | 0.2216 | 2.96e-01 | 0.5875 | 0/3458 |
| `adi_ausm_fo_r10` | adi | `ausm_fo` | 10 | 23×50 | `x86_64-linux` | `steady` | 3200 | 27.2 | 5.7 | 32.85 | *(20.74)* | 0.0785 | 6.20e-09 | 0.7500 | 0/218 |
| `adi_ausm_fo_r20` | adi | `ausm_fo` | 20 | 46×100 | `x86_64-linux` | `steady` | 4650 | 19.6 | 33.5 | 32.79 | *(41.69)* | 0.0797 | 3.86e-05 | 0.6750 | 0/868 |
| `adi_ausm_fo_r40` | adi | `ausm_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 9200 | 19.3 | 376.6 | 33.61 | *(83.41)* | 0.0702 | 4.18e-03 | 0.5875 | 0/3458 |
| `adi_ausm_fo_r80` | adi | `ausm_fo` | 80 | 184×400 | `x86_64-linux` | `steady` | 15800 | 16.2 | 2773.2 | 34.49 | *(167.07)* | 0.0558 | 3.39e-04 | 0.5312 | 0/13836 |
| `adi_ausm_muscl_r40` | adi | `ausm_muscl` | 40 | 92×200 | `x86_64-linux` | `non_finite` | 200 | 0.3 | 8.5 | NaN | NaN | NaN | — | — | 0/3458 |
| `adi_rusanov_fo_r40` | adi | `rusanov_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 7200 | 15.1 | 232.4 | 34.64 | *(87.34)* | 0.0718 | 1.10e-15 | 0.6125 | 0/3458 |
| `adi_hllc_fo_r40` | adi | `hllc_fo` | 40 | 92×200 | `x86_64-linux` | `steady` | 19800 | 41.9 | 728.6 | 25.63 | *(82.36)* | 0.2230 | 2.99e-01 | 0.5875 | 0/3458 |
| `str_ausm_fo_re100` | iso (str) | `ausm_fo` | 389 ($\text{Re}_{\text{cell}}=100$) | 122×126 | `aarch64-macos` | `wall_cap` | 35750 | 13.0 | 601.4 | 35.95 | 512.01 | 0.0672 | 7.59e-04 | *(BL)* | 0/144 |
| `str_ausm_fo_re30` | iso (str) | `ausm_fo` | 1298 ($\text{Re}_{\text{cell}}=30$) | 146×126 | `aarch64-macos` | `wall_cap` | 69000 | 7.1 | 1201.2 | 37.20 | 947.14 | 0.0674 | 7.63e-04 | *(BL)* | 0/162 |
| `str_ausm_fo_re10` | iso (str) | `ausm_fo` | 3895 ($\text{Re}_{\text{cell}}=10$) | 168×126 | `aarch64-macos` | `wall_cap` | 79000 | 2.2 | 1801.0 | 37.30 | 979.18 | 0.0625 | 7.79e-04 | *(BL)* | 0/180 |
| `str_ausm_fo_re3` | iso (str) | `ausm_fo` | 12983 ($\text{Re}_{\text{cell}}=3$) | 194×126 | `aarch64-macos` | `wall_cap` | 100000 | 0.4 | 2441.5 | 40.23 | 1133.99 | 0.0769 | 1.04e-03 | *(BL)* | 0/206 |

*Note: Parenthesized $q_0$ values on Arm B are diagnostic post-hoc marker evaluations $k_{\text{eff}}(T_{\text{stag}} - T_w)/(1.5\Delta x)$ on the adiabatic shock layer; they double identically ($2.00\times$) at each grid doubling, directly illustrating the $1/\Delta x$ scaling of an unresolved uniform-grid boundary layer ($\Delta x / \delta_{\text{stag}} = 2.67$ at $R/\Delta x = 80$). On Arm C, `*(BL)*` notes that the peak stagnation-line $|\partial\rho/\partial x|$ detector picks up the resolved cold-wall thermal boundary layer ($\Delta/R = 0.0040 \to 0.0001$, where $\rho$ jumps $\sim 7\times$ across $\delta_{\text{stag}}$) rather than the outer bow shock.*

### Old and new results of Arms A and B

| | 2026-12-07, `aarch64-macos`, old limits | 2026-12-27, `x86_64-linux`, old limits | 2026-12-27, run until steady (recorded) |
|---|---|---|---|
| Arm A | 3 PASS, 3 FAIL | 3 PASS, 3 FAIL | 4 PASS, 2 FAIL (`G1` passes) |
| Arm B | 4 PASS | 3 PASS, 1 FAIL (`G1`) | 4 PASS |
| Arm A `G4`: $\lvert p_{80}-p_{40}\rvert/p_{80}$, `GCI` | 1.97%, 12.5% | 0.85%, 0.59% | 1.91%, 10.1% |
| Arm B `G4`: $\lvert p_{80}-p_{40}\rvert/p_{80}$ | 2.55% | 1.36% | 2.55% |

The runs that were cut short look better in `G4` than the steady flow, so do not use the middle column.

The four cases that reached an old limit; each cell gives the stop reason and steps, $p_0$ [kPa] and $q_0$ [kW/m²]:

| case | 2026-12-07, old limits | 2026-12-27, old limits | recorded |
|---|---|---|---|
| `iso_ausm_fo_r80` | `wall_cap` 13,600, 34.21, 157.32 | `wall_cap` 9,000, 33.82, 154.22 | `steady` 14,600, 34.19, 156.80 |
| `iso_hllc_fo_r40` | `wall_cap` 18,600, 25.61, 72.46 | `wall_cap` 9,400, 32.08, 80.82 | `steady` 22,200, 25.67, 72.32 |
| `adi_ausm_fo_r80` | `steady` 15,800, 34.48, 167.08 | `wall_cap` 5,600, 34.07, 194.76 | `steady` 15,800, 34.49, 167.07 |
| `adi_hllc_fo_r40` | `steady` 21,600, 25.63, 82.36 | `wall_cap` 18,200, 25.59, 82.13 | `steady` 19,800, 25.63, 82.36 |

- **The solver changes hardly move these flows.** The eight other cases that finish do so at the same step as
  before, with $p_0$ and $q_0$ within `1.1e-5`. Over the first 200 to 2,000 steps the present code and that
  of 2026-12-07 differ by at most `6e-7` in both for AUSM⁺-up and Rusanov, and `7e-5` for HLLC.
- **HLLC runs separate once the flow loses its symmetry**, at 12,000 to 16,000 steps in `adi_hllc_fo_r40`.
  Tiny differences then decide when it happens: on one machine, $p_0$ of the two codes differs by 17% at step
  14,000, and the end states by 0.2%. No gate uses this case.
- **Both `ausm_muscl` cases still blow up, in the first step.** The table says 200 because the benchmark
  first looks then. They now have cell-centre states at the cylinder faces (the fault noted on 2026-12-26 is
  fixed), so that fault was not the only cause.
- The old limits were 120, 240, 600 and 1500 s at `R/dx` 10, 20, 40 and 80, and 2400 s for `iso_ausm_fo_r80`.
  Arm C had 600, 1200, 1800 and 2400 s.
- The four cases above ran with a limit of 14400 s. The others ended inside their old limits, so theirs
  does not matter. Records made from now on hold their limits, sampling interval and tolerance.
- **HLLC loses its symmetry late**, after `ft = 19.8` in `iso_hllc_fo_r40`, and $p_0$ then falls from 32.1 to 25.7 kPa.

### Are the recorded values those of the settled flow?

These records were made with a test that calls a run steady when `p0` and `q0` vary by at most 0.5% over ten samples. On 2026-12-28 every case
of Arms A and B except `ausm_muscl`, and `str_ausm_fo_re100`, was run on to 45 to 150 flow-throughs with the same solver.
All values are in [`settled_flows.csv`](settled_flows.csv).

| case | recorded $p_0$, against settled | recorded $q_0$, against settled | |
|---|---|---|---|
| `iso_ausm_fo_r10`, `adi_ausm_fo_r10` | **+6.7%** | −0.3%, −0.4% | false plateau |
| `iso_ausm_fo_r80` | **−0.6%** | **−1.7%** | stopped early |
| `adi_hllc_fo_r40` | −0.2% | −0.4% | stopped a little early |
| all at `R/dx` 20, AUSM⁺-up and Rusanov at 40, `iso_hllc_fo_r40`, `adi_ausm_fo_r80` | within 0.16% | within 0.17% | settled |
| `str_ausm_fo_re100` | **+5.6%** | **+46%** | in a swing |
| `str_ausm_fo_re30`, `re10`, `re3` | not run on | not run on | undecided |

- **False plateau:** at `R/dx = 10` the symmetric flow is unstable. It looks constant while its asymmetry grows
  from round-off, and at 50 flow-throughs it changes to a slightly asymmetric flow with a lower `p0`.
- **Swing of the stretched case:** [`re100_history.csv`](re100_history.csv). `q0` falls from 653 to 465 kW/m² between
  8 and 12 flow-throughs, is back at 629 at 15, and from 30 on moves between 346 and 363.
  The cause is numerical: on the same grid Rusanov does not swing and is steady from 17 flow-throughs on, at 503
  ([`re100_rusanov_history.csv`](re100_rusanov_history.csv)). That is one grid and a very dissipative flux, so its
  3% above Fay–Riddell is no validation either.
- **With the settled flows** no verdict of Arms A and B would change.

---

## 3. Figures

![Surface pressure distribution vs TM-100484 Run 37 and Run 38](plots/surface_pressure.png)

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
3. **MUSCL instability on staircased hypersonic IBM:** `ausm_muscl` (MUSCL-minmod) goes `non_finite` in the first step even on Arm B (adiabatic), confirming the same MUSCL-on-IBM instability previously seen in `bench_billig_standoff`.
4. **Arm C still stopped at the old wall-clock limits**, at `ft` 13.0, 7.1, 2.2 and 0.44, so its values are those of an unfinished flow.
5. **Total wall heat of Arm C corrected on 2026-12-25:** `q_total_wall_w` and `area_wall_m2` of the stretched cases also counted a few outflow faces, 2.2% of the area. The areas now follow from the mesh, and the totals at `Re_cell` 100 and 30 from repeat runs. Those at 10 and 3 were not repeated, so their totals are `null` with the reason beside them. No gate, figure or conclusion uses these fields. On the uniform grids up to `R/dx = 40` the staircase total is 3.5 to 4 times the marker total; in the stretched cases at `Re_cell` 100 and 30 it is 0.45 and 0.15 of it.
6. **Marker totals are slightly off in three stretched cases:** `q_total_marker_w` and `area_marker_m2` at `Re_cell` 30, 10 and 3 count 40 of the 64 marker angles, two of them past the outflow boundary. The area is 5.3% too large there. The heat is 0.1% too low in `str_ausm_fo_re30`; it was not measured in the other two. No gate or figure uses these values. The benchmark now counts only markers inside the domain.
7. **Surface profiles of the stretched cases used the wrong cell width at some angles:** the probe distance was taken from the cell below the surface point, not the one that holds it. This affects `p`, `q`, `p_norm_rms_*`, `q_norm_rms`, `sym_p_max` and `sym_q_max` (and so gates `G2` and `G5`) of all four `str_*` cases, at about 70 of 201 angles each. `p0`, `q0`, the wall totals and the uniform grids are not affected. The benchmark now takes the right cell; the recorded values are unchanged. A repeat of `str_ausm_fo_re100` gives the same flow, `q` different by up to 5.7% and `p` by up to 0.2%, and nearly the same profile errors (`p` 0.0673 against 0.0672, `q` 0.5080 against 0.5074). Its `sym_p_max` falls from `7.6e-4` to `1.3e-7`: the asymmetry was not in the flow. The other three cases were not repeated. One of them, `str_ausm_fo_re3`, passes `G2` narrowly (0.0769, band 0.08).
