# Equilibrium Air Validation (`bench_equilibrium_air`)

**Evidence tier:** Analytic / exact equilibrium-air Rankine–Hugoniot relations + NASA RP-1181 primary juncture tables (Tier 1) + calorically-perfect (NACA 1135) and thermally-perfect (NASA/TP-2002-211556) controls.  
**Status:** **9 / 9 PASS** (`cargo run --release --bin bench_equilibrium_air`, `macos-arm64-a`, `aarch64-apple-darwin`), plus zero regression across workspace tests and `bench_thermally_perfect_air` (9/9 PASS).

## Primary source

- **Srinivasan, S., Tannehill, J. C., and Weilmuenster, K. J. (1987).** *Simplified Curve Fits for the Thermodynamic Properties of Equilibrium Air*, **NASA Reference Publication 1181** (NTRS `19870016876`, L-16276):
  - Reference constants (Symbols, pp. 1–2): `R = 287.06 J/(kg·K)`, `T₀ = 273.15 K`, `p₀ = 101325.0 Pa` (1 atm), `ρ₀ = p₀ / (R T₀) ≈ 1.292238 kg/m³`.
  - Pressure `p(e, ρ)` and `γ̃ = h/e`: Eqs. (25)–(26) (p. 9), **Tables A1–A3** (pp. 27–29).
  - Speed of sound `a(e, ρ)`: Eq. (27) (p. 9) and analytical derivatives Eqs. (A3)–(A6) (p. 26) from **Tables A1–A3**.
  - Temperature `T(e, ρ)`: Eq. (28) (p. 9), **Tables A4–A6** (pp. 30–32), with `T = p/(ρR)` for `Z_T = log₁₀(p/p₀) - log₁₀(ρ/ρ₀) ≤ 0.25`.
  - Density-region boundary blending across `Y = -4.5` (`±0.025`) and `Y = -0.5` (`±0.005`): Eqs. (A1)–(A2) (p. 26).
  - Juncture-point verification targets: **Tables 10, 11, and 12** (pp. 23–24).
  - **Two published typesetting errata in NASA RP-1181 Table A5 (p. 31)** caught and verified against Table 12 (p. 24):
    1. `0.25 < Z ≤ 0.95`, `b₄`: printed as `-3.27402E-01` (gives `16227 K` at `Y=-3, Z=0.95`); corrected to `-3.27402E-02` (`2346.7 K` vs Table 12 `2347 K`, `2399.8 K` vs `2400 K`).
    2. `1.40 < Z ≤ 2.00`, `b₁₈`: printed as `4.5413E-01` (5 digits, dropped leading `4`; gives `8795 K` at `Y=-3, Z=2.0`); corrected to `4.45413E-01` (`11190.5 K` vs Table 12 `11190 K`, `11957.9 K` vs `11958 K`, `12701.0 K` vs `12702 K`).
- **Ames Research Staff (1953).** *Equations, Tables, and Charts for Compressible Flow*, **NACA Report 1135** (calorically-perfect normal-shock control).
- **McBride, B. J., Zehe, M. J., and Gordon, S. (2002).** **NASA/TP-2002-211556** (thermally-perfect air control).

## Summary of gates

| Gate | Case | Reference | Pass band | Measured (`macos-arm64-a`, `arm64`) | Verdict |
|---|---|---|---|---|---|
| `G1a_rp1181_juncture_tables` | Juncture points A–E across `10⁻⁷..10³` amagats | NASA RP-1181 Tables 10, 11, 12 | `< 1.5%` rel err on `p`, `a`, `T` | `p=0.434%`, `a=1.303%`, `T=0.260%` | **PASS** |
| `G1b_invertibility_and_positivity` | 475 states over `Y ∈ [-6.5, 2.5]`, `T ∈ [273, ~16000] K` | `cons↔prim`, `(p,T)↔(ρ,e)`, `c²>0`, `IdealGas` bitwise | `< 1e-10` `p`, `< 1e-9` `T,ρ`, `c²>0`, no clamp | `max_rt_p=7.66e-13`, `max_rt_T=4.90e-13`, `max_(p,T)→ρ=3.02e-12`, `min_c²=6.88e4` | **PASS** |
| `G1c_patch_boundary_continuity` | `Y=-4.5, -0.5` blends + all `Z` patch seams | Eqs. (A1)–(A2) + RP-1181 Tables 10–12 | `Y < 0.1%`; `Z`: `p<2.5%`, `a<3.5%`, `T<2.5%` | `Y=0.0006%`; `Z`: `p=1.77%`, `a=2.90%`, `T=1.20%` | **PASS** |
| `G2a_normal_shock_mach_4_to_15` | 1-D piston-driven normal shock `M₁ = 4, 6, 8, 10, 12, 15` (`N=200` HLLC) | `normal_shock_equilibrium_air` | `< 1.0%` on `ρ₂/ρ₁`, `p₂/p₁`, `T₂/T₁`; 0 violations | Max err: `ρ=0.004%`, `p=0.001%`, `T=0.005%`; clean | **PASS** |
| `G2b_dissociation_trend_vs_cp_tp` | Post-shock `T₂` drop and `ρ₂/ρ₁` rise vs CP & TP (`M₁ = 10..15`) | Equilibrium O₂/N₂ dissociation physics | `M≥10`: `T₂<0.70 CP`, `<0.85 TP`, `ρ₂/ρ₁>1.50 CP`, `>1.25 TP`, `Z₂>1.10`; `M=15`: `T₂<0.50 CP`, `ρ₂/ρ₁>1.80 CP`, `Z₂>1.25` | `M=15`: `T₂=6005 K` (`-42.7%` vs TP, `-55.2%` vs CP); `ρ₂/ρ₁=11.19` (`+41.9%` vs TP, `+90.6%` vs CP); `Z₂=1.284` | **PASS** |
| `G3a_shock_tube_flux_positivity` | 1-D high-T shock tube (`6000 K / 10 bar → 300 K / 1 bar`), `N=200` across `Hllc`, `Rusanov`, `AusmPlusUp` | Fine `N=1200` HLLC ref + `PositivityTripwirePlugin` | `L1(T) < 3.5%` (HLLC/AUSM) / `< 4.5%` (Rusanov), 0 violations | `hllc 1.42%`, `ausm+ 1.46%`, `rusanov 2.33%`; clean | **PASS** |
| `G3b_shock_tube_grid_convergence` | `N = 100, 200, 400` HLLC shock tube | Fine `N=1200` HLLC ref | Monotone `L1(400) < L1(200) < L1(100)` in `T, ρ`, `L1_T(400) < 2.0%` | `L1_T: 2.57% → 1.42% → 0.68%`; `L1_ρ: 9.56% → 4.32% → 2.06%` | **PASS** |
| `G3c_shock_tube_real_gas_sensitivity` | `EquilibriumAir` vs `IdealGas` and `ThermallyPerfectGas` on `N=200` tube | Non-trivial dissociation sensitivity | `L1_T > 2.0%` vs CP & TP, `L1_ρ > 10.0%` vs CP | `CP: L1_T=5.00%, L1_ρ=12.01%`; `TP: L1_T=2.93%, L1_ρ=10.79%` | **PASS** |
| `G3d_viscous_wall_heatflux` | Unsteady `M ~ 8` reflected-shock end-wall (`IsothermalWall(300 K)`, `WallFluxCache`) | Dissociation-cooled stagnation BL + clean positivity | `q_w > 0`, `T_stag,eq < 0.75 T_stag,cp`, `< T_stag,tp`, 0 violations | `T_stag: 2730.5 K` vs TP `3037.4 K` vs CP `3764.5 K`; `q_w = 8.097e3 W/m²` (**not a physical heat flux, see below**); clean | **PASS** |

### Changed on 2026-12-31: the wall heat flux of `G3d`

The viscous operator now takes the heat flux at an isothermal wall from the wall temperature `T_w`. Before, it used the temperature of the ghost cell, `max(2 T_w - T_1, 0.1 T_w)`, where `T_1` is the temperature of the first cell. That limit acts from `T_1 > 1.9 T_w` and makes the flux too small. Here `T_1` is 3.4 to 4.8 times `T_w`, so the formula now gives about twice the old value on the same grid. The bands and the verdict are unchanged: the gate asks only for a positive heat flux.

| `G3d` | Before ([log](runs/2026-12-31.log)) | Now ([log](runs/2026-12-31-wall-temperature.log)) |
|---|---|---|
| `q_w`, equilibrium air | 4.156e3 W/m² | 8.097e3 W/m² |
| `q_w`, thermally perfect | 4.380e3 W/m² | 8.537e3 W/m² |
| `q_w`, ideal gas | 6.463e3 W/m² | 1.370e4 W/m² |
| `T_stag`, ideal gas | 3764.6 K | 3764.5 K |

**These heat fluxes, old and new, are the value of the wall formula on this grid, not a physical heat flux, and must not be quoted.** The cells are 8.3 mm wide. In the exact solution for the ideal gas, half of the temperature rise lies within 0.21 mm of the wall and 99% within 1.4 mm, so the whole layer is inside the first cell. The exact heat flux for the ideal gas is **5.8e5 W/m², 42 times the recorded 1.370e4**. It follows from one-dimensional heat conduction at constant pressure behind the reflected shock (similarity solution, Sutherland viscosity, `Pr = 0.72`). For equilibrium air and the thermally perfect gas it was not calculated. `G3d` shows that the operator runs with this equation of state and that the heat flux has the right sign, no more.

All other gates give the same digits.

## Mach 4–15 normal-shock jump comparison (`p₁ = 1 kPa`, `T₁ = 300 K`)

| `M₁` | `T₂` IdealGas (K) | `T₂` ThermallyPerfect (K) | `T₂` EquilibriumAir (K) | `T₂` drop vs CP / TP | `ρ₂/ρ₁` CP | `ρ₂/ρ₁` TP | `ρ₂/ρ₁` EqAir | `Z₂` EqAir | CFD `T₂` err |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1214 | 1153 | 1149 | -5.3% / -0.3% | 4.57 | 4.89 | 4.88 | 1.006 | 0.002% |
| 6 | 2382 | 2125 | 2088 | -12.4% / -1.7% | 5.27 | 6.08 | 6.15 | 1.008 | 0.005% |
| 8 | 4016 | 3417 | 2949 | -26.6% / -13.7% | 5.57 | 6.79 | 7.73 | 1.038 | 0.002% |
| 10 | 6116 | 5028 | 3601 | -41.1% / -28.4% | 5.71 | 7.25 | 9.43 | 1.113 | 0.001% |
| 12 | 8683 | 6955 | 4542 | -47.7% / -34.7% | 5.80 | 7.58 | 10.22 | 1.180 | 0.001% |
| 15 | 13408 | 10490 | 6005 | -55.2% / -42.7% | 5.87 | 7.88 | 11.19 | 1.284 | 0.001% |

![Validation summary](plots/validation.png)

## Reproducing

```bash
cargo run --release --example bench_equilibrium_air
uv run --quiet --with matplotlib --with numpy python3 examples/bench_equilibrium_air/sweep.py
```

## Honest limitations

- **Curve-fit domain and `Z`-seam jumps:** NASA RP-1181 is fitted over `10⁻⁷ ≤ ρ/ρ₀ ≤ 10³` and `T ≤ 25 000 K`. Across density-region boundaries (`Y = -4.5, -0.5`), Eqs. (A1)–(A2) linear blending holds continuity to `< 0.001%`; across energy `Z` patch boundaries, NASA RP-1181's piecewise fits retain small `O(1–3%)` `C⁰` steps (documented in RP-1181 Tables 10–12).
- **Transport separation:** This PR wires equilibrium `c_p(ρ, e)` and `γ_s(ρ, e)` into the existing Sutherland + constant-`Pr` transport path (`TransportModel` / `WallFluxCache`) without duplicating equilibrium viscosity/conductivity curve fits (Srinivasan & Tannehill 1987, NASA CR-178411), which are cleanly separable into a follow-up `TransportModel` variant.
- **Local chemical equilibrium only:** Assumes infinitely fast chemical relaxation (`Da → ∞`). Finite-rate thermochemical nonequilibrium (Park 5-species / two-temperature) belongs to the separate nonequilibrium chemistry track.
