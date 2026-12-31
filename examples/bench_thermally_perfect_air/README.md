# Thermally Perfect Air Validation (`bench_thermally_perfect_air`)

**Evidence tier:** Analytic / exact thermally-perfect relations (Tier 1) + calorically-perfect control.  
**Status:** **9 / 9 PASS** (`cargo run --release --bin bench_thermally_perfect_air`, `linux-x86_64`, x86_64-unknown-linux-gnu; `mac-run` exited 75 / all slots busy).

## Primary source

- **McBride, B. J., Zehe, M. J., and Gordon, S. (2002).** *NASA Glenn Coefficients for Calculating Thermodynamic Properties of Individual Species*, **NASA/TP-2002-211556** (NTRS `20020085330`), Eqs. (1)–(3) (p. 2), Appendix A `R_u = 8.314510 J/(mol·K)` (p. 7), and Appendix D `Air` entry (`Mole%: N2 78.084, O2 20.9476, Ar 0.9365, CO2 0.0319`, `M = 28.9651159 g/mol`, 2 intervals `200–1000 K` and `1000–6000 K`, p. 284).
- **Ames Research Staff (1953).** *Equations, Tables, and Charts for Compressible Flow*, **NACA Report 1135** (calorically-perfect normal-shock control).

## Summary of gates

| Gate | Case | Reference | Pass band | Measured (`linux-x86_64`) | Verdict |
|---|---|---|---|---|---|
| `G1a_shock_tube_accuracy` | 1-D shock tube (`3000 K / 10 bar → 300 K / 1 bar`), `N=400`, MUSCL + HLLC | Exact thermally-perfect Riemann (`ExactRiemannTp`) | `L1(T) < 2.5%`, `L1(p) < 2.5%`, `L1(ρ) < 3.5%` | `L1_T = 0.659%`, `L1_p = 0.209%`, `L1_ρ = 2.077%` | **PASS** |
| `G1b_shock_tube_refinement` | 1-D shock tube grid convergence (`N = 100, 200, 400`) | `ExactRiemannTp` | Monotone `L1(400) < L1(200) < L1(100)` in `T`, `ρ` | `L1_T: 1.358% → 0.995% → 0.659%` | **PASS** |
| `G1c_riemann_solvers_and_positivity` | `N=200` across `Hllc`, `Rusanov`, `AusmPlusUp` + `PositivityTripwirePlugin` | `ExactRiemannTp` + positivity | `L1(T) < 4.0%`, 0 violations | `hllc 0.995%`, `rusanov 1.347%`, `ausm_plus_up 1.026%`; clean | **PASS** |
| `G1d_cp_control_sensitivity` | Calorically-perfect `IdealGas` control on the same `N=400` tube | `ExactRiemannTp` | `L1(T) > 2.0%` (non-trivial `c_p(T)` effect) | `L1_T = 2.089%` (3.2× TP error) | **PASS** |
| `G2a_normal_shock_tp_jump` | 1-D piston-driven `M₁ = 6.0` normal shock (`T₁ = 300 K`, `p₁ = 1 kPa`), `N=200` | `normal_shock_thermally_perfect` | `< 1.0%` on `ρ₂/ρ₁`, `p₂/p₁`, `T₂/T₁` | `ρ₂/ρ₁ = 6.0803` (0.001%), `p₂/p₁ = 43.109` (0.000%), `T₂/T₁ = 7.0899` (0.001%) | **PASS** |
| `G2b_normal_shock_cp_control` | Same `M₁ = 6.0` normal shock with `IdealGasPlugin` | NACA 1135 Eqs. (93)–(95) | `< 1.0%` on `ρ₂/ρ₁`, `p₂/p₁`, `T₂/T₁` | `ρ₂/ρ₁ = 5.2683` (0.001%), `T₂/T₁ = 7.9405` (0.001%) | **PASS** |
| `G2c_normal_shock_tp_vs_cp_trend` | High-T TP vs CP post-shock jump at `M₁ = 6.0` | Vibrational excitation physics | `T₂,TP < 0.90 T₂,CP`, `ρ₂/ρ₁,TP > 1.10 ρ₂/ρ₁,CP` | `T₂: 2127.0 K vs 2382.2 K (-10.71%)`; `ρ₂/ρ₁: 6.080 vs 5.268 (+15.41%)` | **PASS** |
| `G3a_couette_m10_wall_heatflux` | Steady `M = 10` compressible Couette (`T_w = 300 K`, Sutherland, `Pr = 0.72`) | Exact thermally-perfect Crocco-Busemann integral | `T_max` err `< 2%`, `q_w` err `< 3%`, `T_max,TP < T_max,CP`, `q_w,TP < q_w,CP` | `T_max = 1294.3 K` (ex `1290.8`, 0.27%) vs CP `1385.7 K`; `q_w = 246996 W/m²` (ex `248410`, 0.57%) vs CP `253910 W/m²` | **PASS** |
| `G3b_stagnation_endwall_heating_trend` | Unsteady `M ~ 6` reflected-shock stagnation end-wall (`IsothermalWall(300 K)`) | Enthalpy-driven thermal BL trend vs CP | `T_stag,TP < 0.90 T_stag,CP`, `q_w > 0`, `q_w,TP/q_w,CP ∈ (0.85, 1.15)` | `T_stag: 2143.3 K vs 2531.0 K (-15.32%)`; `q_w: 9.015e4 vs 9.430e4 W/m²` (ratio `0.9560`) | **PASS** |

![Validation summary](plots/validation.png)

## Reproducing

```bash
cargo run --release --example bench_thermally_perfect_air
uv run --quiet --with matplotlib --with numpy python3 examples/bench_thermally_perfect_air/plot.py
```

## Honest limitations

- **Frozen composition only:** uses the single-mixture NASA-9 `Air` curve fit (`200–6000 K`), which captures vibrational excitation of `N2`/`O2` but does not model chemical dissociation (`O2 -> 2O` above ~2500 K at low pressure, `N2 -> 2N` above ~4000 K) or thermal nonequilibrium.
- **Transport separation:** viscosity (`Viscosity::Sutherland`) and constant laminar `Prandtl::AIR = 0.72` are used as provided by `cfd_eos`; temperature-dependent transport improvements belong to `cfd-efvm-sutherland-variable-transport` and are deliberately not duplicated here.
- **1-D stagnation end-wall vs 2-D blunt-body bow shock:** G3b validates unsteady 1-D stagnation-region heating on a domain `IsothermalWall` rather than a 2-D isothermal IBM cylinder, avoiding the known `IsothermalGhostCellIbmPlugin` cold-wall ghost-density defect isolated by `bench_wieting_cylinder`.
