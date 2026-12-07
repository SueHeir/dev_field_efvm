# `bench_wieting_cylinder` — Wieting (1987, NASA TM-100484) Mach 6.47 Cylinder Hypersonic Pressure & Cold-Wall Heating Validation

**Status:** VALIDATION — gated against primary experimental tables (NASA TM-100484) and analytical hypersonic limits
**Evidence tier:** Experimental (NASA LaRC 8-ft HTT, Run 37 & Run 38 tables) + Analytical cross-checks (Rayleigh–Pitot, 2-D Fay–Riddell Eq. C1, Billig 1967)
**Hosts:** `Elizabeths-Mac-Mini` (`mini-1`) and `Elizabeths-Mac-Mini-2` (`mini-2`), `aarch64-macos` (recorded per run below)

---

## Headline Verdict

- **Arm A (Primary — Cold Isothermal Wall, stock `cfd_ibm::IsothermalGhostCellIbmPlugin` at $T_w = 530^\circ\text{R} = 294.44\text{ K}$):** **0 PASS, 6 FAIL of 6 pre-declared gates.**
  `dev_field_efvm` **cannot currently compute hypersonic cold-wall heating** on an immersed cylinder. Every `AusmPlusUp` run (`R/dx = 10, 20, 40, 80`, plus `MUSCL-minmod` at `R/dx = 40`) goes `non_finite` within 100–200 steps (`ft = 0.3–1.1`). `Hllc` hits its 600 s wall cap with a collapsed bow shock ($\Delta/R = 0.0375$), severe carbuncle (`sym_p_max = 0.344`), and $q_0 = 5.88\text{ kW/m}^2$ ($114\times$ too low). `Rusanov` survives to steady state only by leaking cold dense gas out of the solid ghost cells into the shock layer (`1,954 / 3,458 = 56.5%` of ghost cells clamped), collapsing the bow shock to $\Delta/R = 0.0375$ and collapsing stagnation heat flux to $q_0 = 1.45\text{ kW/m}^2$ ($462\times$ below TM-100484's $Q_0 = 670.0\text{ kW/m}^2$).
- **Arm B (Diagnostic Control — Adiabatic Viscous Wall, stock `cfd_ibm::GhostCellIbmPlugin`, Sutherland $\mu(T)$, $\text{Pr} = 0.72$):** **4 PASS, 0 FAIL of 4 surface-pressure and numerical-hygiene gates.**
  Replacing ONLY `IsothermalGhostCellIbmPlugin` with `GhostCellIbmPlugin` makes `AusmPlusUp` rock-solid across all four grids (`R/dx = 10, 20, 40, 80`), converging cleanly to steady state (`adi_ausm_fo_r80`: `sym_p_max = 4.11e-4`, carbuncle-free; `p0 = 34.48 kPa`, `-2.12%` vs Rayleigh–Pitot and `-9.06%` vs TM-100484 $P_0$; clean-tap pressure profile `RMS = 0.0559 <= 0.08`; fine-grid increment `|p80 - p40|/p80 = 2.55% <= 3%`; stagnation temperature `T_s0 = 2265.7 K` vs exact `2263.4 K`, `+0.10%`). This causally isolates the Arm A failure to `IsothermalGhostCellIbmPlugin`.

---

## Two Quantified Blockers for Felt–Flow Hypersonic Heating Coupling

1. **Blocker 1 (Immediate defect in `cfd_ibm::IsothermalGhostCellIbmPlugin` at cold hypersonic walls, $T_{\text{stag}} / T_w > 2$):**
   `apply_ibm_ghost_bc` (`crates/cfd_ibm/src/lib.rs`) sets `T_g = max(2*T_w - T_i, 0.1*T_w)` and `rho_g = rho_i * (T_i / T_g)` in `state.u[solid]`. At Mach 6.47 ($T_{\text{stag}} = 2263.4\text{ K}$, $T_w = 294.44\text{ K}$), `2*T_w - T_i = -1675 K`, so `T_g` clamps to `29.44 K` and **`rho_g = 77 * rho_i`** (with $9\times$ slower ghost sound speed). Because `cfd_solver::flux_system` evaluates the **inviscid Riemann flux** across solid–fluid faces using `state.u[solid]`, this 77:1 density jump destroys wall impermeability ($\dot{m}_{\text{wall}} \ne 0$) in every Riemann solver (`AusmPlusUp` NaN, `Hllc` blowup/carbuncle, `Rusanov` cold-mass flooding). **Fix:** decouple the inviscid wall reflection (`rho_g = rho_i, T_g = T_i`, zero wall mass flux) from the viscous isothermal face flux (`T_face = T_w`) in `cfd_ibm` + `cfd_solver`.
2. **Blocker 2 (Fundamental resolution limit of `UniformMesh` IBM for high-Re hypersonic heating):**
   At TM-100484 Run 37 ($\text{Re}_D = 1.0 \times 10^5$), the laminar stagnation thermal boundary-layer thickness is $\delta_{\text{stag}} \sim R / \sqrt{\text{Re}_R} \approx 0.178\text{ mm}$ ($R / \delta_{\text{stag}} \approx 214$). On a uniform Cartesian grid, even `R/dx = 80` (`184 x 400` forebody cells, 25 min on M6) has $\Delta x / \delta_{\text{stag}} = 2.67$ and $\text{Re}_{\text{cell}} = \rho_\infty u_\infty \Delta x / \mu(T_w) = 487 \gg 3$ (Klopfer & Yee / Kitamura 2010 criterion). Reaching $\text{Re}_{\text{cell}} \lesssim 3$ on a uniform grid would require $R/\Delta x \gtrsim 1500$; hypersonic heating requires stretched body-fitted meshes or near-wall anisotropic AMR.

---

## How to Run

```bash
python3 examples/bench_wieting_cylinder/reference_table.py          # regenerate TM-100484 reference JSON/CSV
python3 examples/bench_wieting_cylinder/sweep.py --plan             # print 14-case matrix & pre-declared pass bands
python3 examples/bench_wieting_cylinder/sweep.py --build            # release build on mini-1 and mini-2
python3 examples/bench_wieting_cylinder/sweep.py --run              # run all 14 cases across the Mac minis
uv run --with matplotlib --with numpy python3 examples/bench_wieting_cylinder/sweep.py --plot
```

---

## 1. Pre-Declared Gate Ledger

All pass bands were fixed in [`sweep.py`](sweep.py) before running the solver and were not widened.

### Arm A — Primary: Cold Isothermal Wall (`IsothermalGhostCellIbmPlugin`, $T_w = 294.44\text{ K}$)

| Gate | Verdict | Measured (`iso_ausm_fo_r80`) | Pre-declared Pass Band |
|---|---|---|---|
| `G1_steadiness_and_symmetry` | **FAIL** | `stop=non_finite`, `sym_p_max=0.000e+00` | `stop=steady` and `sym_p_max <= 0.02` |
| `G2_pressure_profile_norm` | **FAIL** | `RMS(clean)=nan` | `RMS(clean) <= 0.08` |
| `G3_stagnation_pressure_abs` | **FAIL** | `p0=NaN` | `|vs RP| <= 5%` and `|vs TM| <= 12%` |
| `G4_pressure_grid_convergence` | **FAIL** | `|p80-p40|/p80=nan` | `|p80-p40|/p80 <= 3%` |
| `G5_heatflux_profile_norm` | **FAIL** | `RMS=nan` | `RMS <= 0.12` |
| `G6_stagnation_heatflux_abs_and_gci` | **FAIL** | `q0=NaN` | `|q80-q40|/q80 <= 10%`, `|vs FR| <= 15%`, `|vs TM| <= 30%` |

### Arm B — Diagnostic Control: Adiabatic Viscous Wall (`GhostCellIbmPlugin`, Sutherland + $\text{Pr}=0.72$)

| Gate | Verdict | Measured (`adi_ausm_fo_r80`) | Pre-declared Pass Band |
|---|---|---|---|
| `G1_steadiness_and_symmetry` | **PASS** | `stop=steady`, `sym_p_max=4.105e-04` | `stop=steady` and `sym_p_max <= 0.02` |
| `G2_pressure_profile_norm` | **PASS** | `RMS(clean)=0.0559` ($n=39$), `RMS(all)=0.1180` | `RMS(clean) <= 0.08` |
| `G3_stagnation_pressure_abs` | **PASS** | `p0=34484.8 Pa` (vs RP `-2.12%`, vs TM `-9.06%`) | `|vs RP| <= 5%` and `|vs TM| <= 12%` |
| `G4_pressure_grid_convergence` | **PASS** | `|p80-p40|/p80=2.55%` | `|p80-p40|/p80 <= 3%` |

---

## 2. Full 14-Case Run Table (`aarch64-macos`)

| Tag | Wall | Scheme | $R/\Delta x$ | Mesh | Host | Stop | Steps | FT | Wall [s] | $p_0$ [kPa] | $q_0$ [kW/m²] | $p/p_0$ RMS (clean) | `sym_p` | $\Delta/R$ | Clamped Ghosts |
|---|---|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `iso_ausm_fo_r10` | iso | `ausm_fo` | 10 | 23×50 | `Elizabeths-Mac-Mini-2` | `non_finite` | 100 | 1.1 | 0.1 | NaN | NaN | NaN | — | — | 6/218 |
| `iso_ausm_fo_r20` | iso | `ausm_fo` | 20 | 46×100 | `Elizabeths-Mac-Mini-2` | `non_finite` | 150 | 0.8 | 0.5 | NaN | NaN | NaN | — | — | 14/868 |
| `iso_ausm_fo_r40` | iso | `ausm_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini` | `non_finite` | 200 | 0.5 | 2.7 | NaN | NaN | NaN | — | — | 36/3458 |
| `iso_ausm_fo_r80` | iso | `ausm_fo` | 80 | 184×400 | `Elizabeths-Mac-Mini` | `non_finite` | 200 | 0.3 | 14.7 | NaN | NaN | NaN | — | — | 98/13836 |
| `iso_ausm_muscl_r40` | iso | `ausm_muscl` | 40 | 92×200 | `Elizabeths-Mac-Mini-2` | `non_finite` | 200 | 0.4 | 4.9 | NaN | NaN | NaN | — | — | 8/3458 |
| `iso_rusanov_fo_r40` | iso | `rusanov_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini` | `steady` | 6800 | 14.4 | 199.5 | 34.49 | 1.45 | 0.0788 | 1.27e-15 | 0.0375 | 1954/3458 |
| `iso_hllc_fo_r40` | iso | `hllc_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini-2` | `wall_cap` | 31000 | 66.8 | 602.0 | 25.83 | 5.88 | 0.2788 | 3.44e-01 | 0.0375 | 2250/3458 |
| `adi_ausm_fo_r10` | adi | `ausm_fo` | 10 | 23×50 | `Elizabeths-Mac-Mini-2` | `steady` | 3200 | 27.2 | 3.1 | 32.85 | *(20.74)* | 0.0785 | 1.40e-08 | 0.7500 | 0/218 |
| `adi_ausm_fo_r20` | adi | `ausm_fo` | 20 | 46×100 | `Elizabeths-Mac-Mini-2` | `steady` | 4650 | 19.6 | 19.4 | 32.79 | *(41.69)* | 0.0797 | 2.90e-04 | 0.6750 | 0/868 |
| `adi_ausm_fo_r40` | adi | `ausm_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini` | `steady` | 9200 | 19.3 | 302.2 | 33.61 | *(83.41)* | 0.0702 | 4.18e-03 | 0.5875 | 0/3458 |
| `adi_ausm_fo_r80` | adi | `ausm_fo` | 80 | 184×400 | `Elizabeths-Mac-Mini-2` | `steady` | 15800 | 16.2 | 1502.0 | 34.48 | *(167.08)* | 0.0559 | 4.11e-04 | 0.5312 | 0/13836 |
| `adi_ausm_muscl_r40` | adi | `ausm_muscl` | 40 | 92×200 | `Elizabeths-Mac-Mini-2` | `non_finite` | 200 | 0.3 | 3.4 | NaN | NaN | NaN | — | — | 0/3458 |
| `adi_rusanov_fo_r40` | adi | `rusanov_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini-2` | `steady` | 7200 | 15.1 | 114.8 | 34.64 | *(87.34)* | 0.0718 | 1.16e-15 | 0.6125 | 0/3458 |
| `adi_hllc_fo_r40` | adi | `hllc_fo` | 40 | 92×200 | `Elizabeths-Mac-Mini-2` | `steady` | 21600 | 45.8 | 408.7 | 25.63 | *(82.36)* | 0.2611 | 2.99e-01 | 0.5875 | 0/3458 |

*Note: Parenthesized $q_0$ values on Arm B are diagnostic post-hoc marker evaluations $k_{\text{eff}}(T_{\text{stag}} - T_w)/(1.5\Delta x)$ on the adiabatic shock layer; they double identically ($2.00\times$) at each grid doubling, directly illustrating the $1/\Delta x$ scaling of an unresolved uniform-grid boundary layer ($\Delta x / \delta_{\text{stag}} = 2.67$ at $R/\Delta x = 80$).*

---

## 3. Figures

![Surface pressure distribution vs TM-100484 Run 37 and Run 38](plots/surface_pressure.png)

![Cold-wall heat flux diagnostic vs TM-100484 Run 37 and 2-D Fay-Riddell](plots/surface_heatflux.png)

![Grid convergence and flux-scheme cross-check](plots/grid_convergence.png)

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
3. **MUSCL instability on staircased hypersonic IBM:** `ausm_muscl` (MUSCL-minmod) went `non_finite` at step 200 even on Arm B (adiabatic), confirming the same MUSCL-on-IBM instability previously seen in `bench_billig_standoff`.
4. **Mixed-host sweep:** Cases ran across both `Elizabeths-Mac-Mini` and `Elizabeths-Mac-Mini-2` (both `aarch64-macos`, identical Apple M6 hardware) to parallelize the 14-case sweep; every case's host is recorded in its JSON and the table above.
