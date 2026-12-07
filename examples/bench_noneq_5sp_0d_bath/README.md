# `bench_noneq_5sp_0d_bath` — 5-Species Two-Temperature Air Thermochemical Nonequilibrium 0-D Heat-Bath Validation (N01 & N02)

**Evidence tier:**
- **N01 (0-D vibrational relaxation heat bath):** **Analytical** (exact closed-form Landau–Teller exponential solution for isothermal `N2`/`O2`, plus exact equilibrium temperature root and $O(\Delta t^2)$ convergence for coupled adiabatic $(T, T_v)$).
- **N02 (0-D 5-species reacting air heat bath at $T_0 = 4000, 6000, 10000\;\text{K}$):** **Independent Thermodynamic Oracle** (independent Helmholtz/Gibbs free-energy minimization via elemental Lagrange multipliers using zero reaction-rate inputs, plus Law of Mass Action across all 5 elementary reactions, round-off conservation of mass/elements/energy, positivity, and $O(\Delta t^2)$ time-step convergence).

This benchmark validates the new reusable `cfd_noneq` crate (`crates/cfd_noneq/`), implementing 5-species neutral air (`N2`, `O2`, `NO`, `N`, `O`) two-temperature ($T, T_v$) thermochemical nonequilibrium with NASA/TP-2002-211556 9-coefficient polynomials (`200–20,000 K`), Millikan–White (1963) + Park (1993) high-temperature Landau–Teller vibrational relaxation, Park (1993) 5-species finite-rate chemistry, stiff L-stable 0-D integrators (`PointImplicitEuler`, `Rosenbrock2` ROS2, `Sdirk2`), allocation-free GPU-aware SoA kernels (`NoneqAir5Soa`), and a reusable GRASS plugin (`NoneqAir5BathPlugin`). Existing single-species `cfd_eos` / `cfd_solver` defaults are untouched.

## How to run

```bash
python3 examples/bench_noneq_5sp_0d_bath/sweep.py --plan
python3 examples/bench_noneq_5sp_0d_bath/sweep.py --build   # parallel release build on mini-1 and mini-2
python3 examples/bench_noneq_5sp_0d_bath/sweep.py --run     # parallel 12-case sweep via mac-run
python3 examples/bench_noneq_5sp_0d_bath/sweep.py --gate    # evaluate all 18 pre-declared gates
uv run --with matplotlib python3 examples/bench_noneq_5sp_0d_bath/sweep.py --plot
```

> **Host provenance:** All release builds and the full 12-case validation sweep executed on Apple-silicon Mac minis (`Elizabeths-Mac-Mini` and `Elizabeths-Mac-Mini-2`, `aarch64-macos`) via `mac-run`. Every per-case JSON in [`out/`](out/) records `host`, `arch`, and `wall_s`.

---

## 1. Pre-Declared Gate Ledger

**Overall: 18 PASS, 0 FAIL of 18 pre-declared gates.** All pass bands were declared in [`sweep.py`](sweep.py) prior to running and were never relaxed.

| Gate | Verdict | Measured (`aarch64-macos`) | Pre-declared Pass Band |
|---|---|---|---|
| `G01_n01_iso_n2_err_n256` | **PASS** | `ev=7.732e-07, tv=5.432e-07` | `<= 1.0e-05` |
| `G02_n01_iso_o2_err_n256` | **PASS** | `ev=7.729e-07, tv=6.054e-07` | `<= 1.0e-05` |
| `G03_n01_iso_n2_order_ros2` | **PASS** | `p_ev=2.002, p_tv=2.002` | `>= 1.90` |
| `G04_n01_iso_o2_order_ros2` | **PASS** | `p_ev=2.002, p_tv=2.002` | `>= 1.90` |
| `G05_n01_iso_n2_order_pie` | **PASS** | `p_ev=0.996, p_tv=0.996` | `[0.90, 1.15]` |
| `G06_n01_iso_n2_order_sdirk2` | **PASS** | `p_ev=2.002, p_tv=2.002` | `>= 1.90` |
| `G07_n01_adiab_energy_consv` | **PASS** | `max_drift=2.566e-16` | `<= 1.0e-13` |
| `G08_n01_adiab_eq_temp` | **PASS** | `max_rel_err=4.453e-15` | `<= 1.0e-06` |
| `G09_n01_adiab_dt_order` | **PASS** | `min_order=2.015` | `>= 1.85` |
| `G10_n02_mass_consv` | **PASS** | `max_drift=3.000e-14` | `<= 1.0e-13` |
| `G11_n02_elem_consv` | **PASS** | `max_drift=4.091e-14` | `<= 1.0e-13` |
| `G12_n02_energy_consv` | **PASS** | `max_drift=3.848e-16` | `<= 1.0e-12` |
| `G13_n02_positivity` | **PASS** | `min_all=6.398e-35, min_final=2.077e-07` | `min_all >= 0 and min_final > 0` |
| `G14_n02_thermal_eq` | **PASS** | `max_\|T-Tv\|/T=4.105e-16` | `<= 1.0e-06` |
| `G15_n02_gibbs_eq` | **PASS** | `max_dT/T=3.149e-13, max_dY=7.683e-14` | `dT/T <= 1.0e-05, dY <= 1.0e-05` |
| `G16_n02_lma_residual` | **PASS** | `max_\|Q/Kc-1\|=6.217e-15` | `<= 1.0e-05` |
| `G17_n02_dt_convergence` | **PASS** | `min_order=2.030 (4k:2.03, 6k:2.06, 10k:2.03)` | `>= 1.80` |
| `G18_n02_sdirk2_and_soa_crosscheck` | **PASS** | `sdirk2_dT=4.105e-15, sdirk2_dY=0.000e+00, soa_err=0.000e+00` | `sdirk2 <= 1.0e-06, soa <= 1.0e-13` |

### N01 Adiabatic Relaxation Summary (`Elizabeths-Mac-Mini` & `Elizabeths-Mac-Mini-2`, `aarch64-macos`)

| Case | Mixture | $T_0$ [K] | $T_{v,0}$ [K] | Exact $T_{\text{eq}}$ [K] | Final $T$ [K] | Max Energy Drift | Fitted Order $p$ | $\tau_{\text{Park}}/\tau_{\text{MW}}$ at 15,000 K |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `n01_adiab_n2` | Pure $\text{N}_2$ | 5500 | 300 | 4351.14 | 4351.14 | `2.49e-16` | `2.029` | `1.14×` |
| `n01_adiab_o2` | Pure $\text{O}_2$ | 4000 | 300 | 3085.73 | 3085.73 | `2.57e-16` | `2.026` | `1.45×` |
| `n01_adiab_air` | 79% $\text{N}_2$ / 21% $\text{O}_2$ | 5500 | 300 | 4289.11 | 4289.11 | `2.49e-16` | `2.015` | `1.14×` |

### N02 5-Species Reacting Air Equilibrium Summary (`Elizabeths-Mac-Mini` & `Elizabeths-Mac-Mini-2`, `aarch64-macos`)

Initial composition: dry air ($X_{\text{N}_2} = 0.79$, $X_{\text{O}_2} = 0.21$), $p_0 = 1\;\text{atm} = 101\,325\;\text{Pa}$, $T_{v,0} = 300\;\text{K}$.

| Case | $T_0$ [K] | Integrator | Gibbs $T_{\text{eq}}$ [K] | Final $T$ [K] | Final $p$ [Pa] | $Y_{\text{N}_2}$ | $Y_{\text{O}_2}$ | $Y_{\text{NO}}$ | $Y_{\text{N}}$ | $Y_{\text{O}}$ | Max LMA Res | Order $p$ | Wall [s] |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `n02_air_4000k` | 4000 | ROS2 | 2840.53 | 2840.53 | 73,086.4 | 0.7499 | 0.1959 | 0.0367 | 0.0000 | 0.0174 | `4.44e-16` | `2.030` | 0.125 |
| `n02_air_6000k` | 6000 | ROS2 | 3322.99 | 3322.99 | 60,036.2 | 0.7429 | 0.1280 | 0.0517 | 0.0001 | 0.0774 | `6.22e-15` | `2.059` | 0.375 |
| `n02_air_10000k` | 10000 | ROS2 | 4259.28 | 4259.28 | 51,239.3 | 0.7495 | 0.0115 | 0.0318 | 0.0028 | 0.2045 | `3.33e-15` | `2.034` | 0.378 |
| `n02_air_6000k_sdirk2` | 6000 | SDIRK2 | 3322.99 | 3322.99 | 60,036.2 | 0.7429 | 0.1280 | 0.0517 | 0.0001 | 0.0774 | `5.54e-14` | `1.990` | 0.335 |

---

## 2. Figures

![N01 Vibrational Relaxation and Time-Step Convergence](plots/n01_vibrational_relaxation.png)

![N02 5-Species Reacting Air Heat Bath at 4000, 6000, and 10000 K](plots/n02_reacting_air_5sp_bath.png)

![N02 Stiff ROS2 Time-Step Convergence](plots/n02_timestep_convergence.png)

---

## 3. Primary Literature Citations

All physical correlations, rate parameters, and thermodynamic polynomials are taken directly from primary sources (verified in `~/.openclaw/workspace/coordinator/artifacts/cfd_literature/nas_txt/` where present):

1. **Millikan, R. C., and White, D. R. (1963).** *Systematics of Vibrational Relaxation*, **Journal of Chemical Physics** 39(12):3209–3213 (local `nas_txt/`). Eqs. (1)–(2) and (5) for binary $p\tau_{s,r}^{\text{MW}}$ and harmonic mole-fraction mixture averaging.
2. **Park, C. (1993).** *Review of Chemical-Kinetic Problems of Future NASA Missions, I: Earth Entries*, **Journal of Thermophysics and Heat Transfer** 7(3):385–398 (local `nas_txt/` abstract + rates cross-verified in Park et al. 2001 Table 5). Table 1 5-species air reaction rates, third-body efficiencies, two-temperature dissociation controlling temperature $T_a = T^s T_v^{1-s}$ ($s = 0.5$), NO Millikan–White override, and high-temperature collision-limiting cross section $\sigma_v(T) = 3\times 10^{-21}(50\,000/T)^2\;\text{m}^2$.
3. **Park, C., Jaffe, R. L., and Partridge, H. (2001).** *Chemical-Kinetic Parameters of Hyperbolic Earth Entry*, **Journal of Thermophysics and Heat Transfer** 15(1):76–90 (local `nas_txt/`). Tables 5 & 6 (Park 1993 rate verification and 5-parameter equilibrium-constant curve fits cross-checked in `cfd_noneq` unit tests).
4. **Gnoffo, P. A., Gupta, R. N., and Shinn, J. L. (1989).** *Conservation Equations and Physical Models for Hypersonic Air Flows in Thermal and Chemical Nonequilibrium*, **NASA TP-2867** (local `nas_txt/ntrs_19890006744.txt`). Eqs. (19), (55)–(58) (non-preferential chemistry–vibration energy coupling and high-temperature relaxation time blending).
5. **Gupta, R. N., Yos, J. M., Thompson, R. A., and Lee, K.-P. (1990).** *A Review of Reaction Rates and Thermodynamic and Transport Properties for an 11-Species Air Model for Chemical and Thermal Nonequilibrium Calculations to 30,000 K*, **NASA RP-1232** (local `nas_txt/ntrs_19900017748.txt`). Thermodynamic Gibbs free-energy equilibrium formulation.
6. **McBride, B. J., Zehe, M. J., and Gordon, S. (2002).** *NASA Glenn Coefficients for Calculating Thermodynamic Properties of Individual Species*, **NASA/TP-2002-211556** (NTRS `20020085330`). Verbatim 9-coefficient polynomials (`200–1000`, `1000–6000`, `6000–20000 K`) for `N2`, `O2`, `NO`, `N`, `O` at `p° = 1 bar`.
7. **Verwer, J. G., Spee, E. J., Blom, J. G., and Hundsdorfer, W. (1999).** *A Second-Order Rosenbrock Method Applied to Photochemical Dispersion Problems*, **SIAM J. Sci. Comput.** 20(4):1456–1480 (L-stable 2nd-order ROS2 W-method).

---

## 4. Honest Weaknesses

1. **0-D spatially homogeneous heat bath only:** This first rung validates the thermochemical kinetics, V–T relaxation, thermodynamics, independent equilibrium oracle, and stiff ODE integrators in 0-D. Coupling `cfd_noneq` into multi-species convective/diffusive fluxes, Riemann solvers, and multi-D shock standoff benchmarks (N03 Lobb/Nonaka sphere, N04 Hornung/Wen cylinder, N05 Fire II) is the next rung on the ladder.
2. **Neutral 5-species air (no ionization):** At $T_0 = 10,000\;\text{K}$ and 1 atm, the adiabatic equilibrium cools to $4259\;\text{K}$ where ionization is negligible, but higher-enthalpy post-shock states ($T > 9000\;\text{K}$ sustained) require an 11-species ionized air extension (`N2+, O2+, NO+, N+, O+, e-`). Electronic excitation for all 5 neutral species is tracked in Boltzmann equilibrium at $T_v$ inside $e_{ve}(T_v) = e_v(T_v) + e_{\text{el}}(T_v)$, while translational-rotational energy uses constant $c_{v,\text{tr},s}$ (`5/2 R_s` diatomic, `3/2 R_s` atomic) per Park (1993) and Gnoffo et al. (1989).
3. **Non-preferential chemistry–vibro-electronic coupling:** Uses `Q_{c-ve} = sum_{s=0}^{4} omega_dot_s * e_{ve,s}(T_v)` (Gnoffo 1989 Eqs. 16–19), which guarantees positivity and exact equilibrium vanishing, rather than preferential dissociation (`c_pref * D_s`) or Marrone–Treanor CVDV coupling.
4. **NASA/TP-2002-211556 piecewise knot at 6000 K (Gibbs / $K_c$):** While $e_{\text{tr}}(T)$ and $e_{ve}(T_v)$ are $C^\infty$-smooth across `6000 K`, the official NASA9 fits used for standard-state Gibbs free energies $G^\circ_s(T)$ and equilibrium constants $K_c(T)$ have a small $O(10^{-5})$ $C^0$/$C^1$ mismatch across the `6000 K` interval boundary. Fixed-step smooth ODE convergence ladders for reacting trajectories that start directly on or cross `6000.0 K` can exhibit $O(\Delta t)$ order across the knot; trajectories within a single interval exhibit exact $O(\Delta t^2)$ convergence.
5. **No local Mutation++/Cantera binary oracle:** Neither Mutation++ nor Cantera is installed in the test environment, so N02 equilibrium is verified independently via our own Helmholtz/Gibbs free-energy minimizer (zero reaction rates used) and Law of Mass Action residuals rather than a third-party binary library.
