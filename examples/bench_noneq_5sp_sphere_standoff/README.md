# `bench_noneq_5sp_sphere_standoff` — N03: 5-Species Two-Temperature Air Axisymmetric Blunt-Body Sphere Shock Standoff Validation

**Status:** VALIDATION — gated against primary ballistic-range experimental datasets (zero pass bands relaxed)
**Evidence tier:**
- **Experimental (primary):** Nonaka, Mizuno, Takayama & Park (2000), *JTHT* 14(2):225–229, **Table 1** (p. 227, 21 verbatim uncontaminated dry-air shots, $2.44\text{–}3.85\;\text{km/s}$) and Lobb (1964), *The High Temperature Aspects of Hypersonic Flow*, pp. 519–527 (reproduced in Nonaka et al. 2000 **Fig. 1**, p. 226, $3.8\text{–}6.5\;\text{km/s}$).
- **Empirical correlation (control):** Billig (1967), *J. Spacecraft Rockets* 4(6):822–823 ($\Delta/R = 0.143 \exp(3.24/M_\infty^2)$ for $\gamma = 1.4$ spheres).
- **Verification:** Binary scaling ($2\times$ radius at fixed $\rho_\infty R$), 3-level grid convergence (`32×32`, `64×64`, `128×128`), multi-species flux cross-check (`AUSM+-up`, `HLLC`, `Rusanov`), strict species positivity, point-implicit source invariant & global steady-state boundary conservation, and real OpenMPI rank invariance (`np = 1, 2, 4` under `--features mpi_uniform`).

**Result:** **8 PASS, 6 FAIL of 14 pre-declared gates** (no bands relaxed).
**Hosts:** **`Elizabeths-Mac-Mini`** and **`Elizabeths-Mac-Mini-2`** (`aarch64-macos`) via `mac-run` (all 18 validation cases + full workspace unit test suite `cargo test --release --workspace --lib`, 0 failures).

This benchmark couples the 5-species (`N2, O2, NO, N, O`) two-temperature ($T, T_v$) thermochemical nonequilibrium crate (`crates/cfd_noneq/`) into a 2-D axisymmetric body-fitted curvilinear finite-volume solver (`NoneqAxisymSolver`, `NoneqAxisymSpherePlugin`) with exact Pappus cylindrical cell volumes, exact geometric conservation law (GCL), multi-species flux splitting (`AUSM+-up`, `HLLC`, `Rusanov`), MUSCL reconstruction, point-implicit source integration with exact stoichiometric Jacobian nullspace projection, and MPI angular-slab halo exchange. All existing single-species `IdealGas` / `ThermallyPerfectGas` / `cfd_eos` / `cfd_riemann` / `cfd_solver` / `cfd_axisym` code paths are **bit-for-bit unchanged**.

---

## How to run

```bash
python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --plan
python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --build   # parallel release build (--features mpi_uniform) on mini-1 & mini-2
python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --run     # parallel 18-case Mac sweep (mini-1 + mini-2)
python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --gate    # evaluate all 14 pre-declared gates
uv run --with matplotlib --with numpy python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --plot
```

---

## 1. Pre-Declared Gate Ledger

**Overall: 8 PASS, 6 FAIL of 14 pre-declared gates.** Every pass band was declared in [`sweep.py`](sweep.py) before running and was **never relaxed**. Each `FAIL` reflects a genuine, diagnosed physical or numerical finding documented in Section 4.

| Gate | Verdict | Measured (`aarch64-macos`) | Pre-declared Pass Band |
|---|---|---|---|
| `G01_nonaka_3160_standoff` | **PASS** | `d/R=0.10671 vs exp=0.1040 (rel=2.61%)` | `\|rel\| <= 8.0%` |
| `G02_nonaka_3490_standoff` | **FAIL** | `d/R=0.10232 vs exp=0.1129 (rel=9.37%)` | `\|rel\| <= 8.0%` |
| `G03_nonaka_3850_standoff` | **FAIL** | `d/R=0.10193 vs exp=0.1212 (rel=15.90%)` | `\|rel\| <= 8.0%` |
| `G04_lobb_5000_standoff` | **PASS** | `d/R=0.08072 vs Lobb~0.087 (-7.2%), frozen=0.11997 (dep=32.7%)` | `Lobb in [-10%,+20%] and dep >= 15%` |
| `G05_lobb_6000_standoff` | **FAIL** | `d/R=0.06914 vs Lobb~0.080 (-13.6%), frozen=0.10664 (dep=35.2%)` | `Lobb in [-10%,+20%] and dep >= 20%` |
| `G06_departure_from_frozen` | **PASS** | `3.16km/s dep=19.90%, 3.49km/s dep=21.94%` | `dep(3.16)>=10% and dep(3.49)>=8%` |
| `G07_binary_scaling_2x_radius` | **PASS** | `R=7mm:0.10232, R=14mm:0.10256 (diff=0.233%)` | `\|diff\| <= 2.0%` |
| `G08_frozen_vs_billig_sphere` | **FAIL** | `max \|frozen - Billig\|/Billig = 26.22%` | `<= 9.0%` |
| `G09_grid_convergence_3level` | **FAIL** | `32:0.10284, 64:0.10232, 128:0.10150 (\|d128-d64\|/d128=0.81%, p=-0.66)` | `\|d128-d64\|/d128 <= 2.0% and shrinking` |
| `G10_flux_scheme_crosscheck` | **PASS** | `AUSM:0.10232, HLLC:0.10158, Rusanov:0.10157 (max diff=0.73%)` | `max diff <= 6.0%` |
| `G11_species_positivity_all_cases` | **PASS** | `min_rho_s=0.00e+00, min_T=293.0K, min_Tv=293.0K, nonfinite=False` | `min_rho_s >= 0, T/Tv > 50K, zero NaN` |
| `G12_source_invariant_conservation` | **FAIL** | `mass=2.06e-12, N=2.61e-12, O=2.06e-12, E=1.97e-09` | `mass/N/O <= 1e-11, E <= 1e-10` |
| `G13_global_boundary_conservation` | **PASS** | `mass=1.52e-03, N=1.52e-03, O=1.52e-03, E=9.40e-04` | `all <= 2.0e-3 at steady state` |
| `G14_mpi_rank_invariance_1_2_4` | **PASS** | `rel_diff(d/R)=0.00e+00, rel_diff(rho_L2)=4.40e-14, rel_diff(Tstag)=0.00e+00` | `all <= 1.0e-12 across np=1,2,4` |

---

## 2. Full 18-Case Sweep Summary (`aarch64-macos`)

All cases used dry air ($X_{\text{N}_2}=0.79, X_{\text{O}_2}=0.21$), $T_\infty = T_{v,\infty} = 293\;\text{K}$, 2nd-order MUSCL (`minmod`), and CFL $= 0.45$.

| Case | Host | Ranks | Grid | Flux | Mode | $V_\infty$ [m/s] | $\rho_\infty R$ [kg/m²] | $R$ [mm] | $\Delta/R$ (p50) | $T_{\text{peak}}$ [K] | $T_{\text{stag}}$ [K] | $Y_{\text{O,stag}}$ | Bdry Mass Bal | Wall [s] |
|---|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `nonaka_3160_rhoR17e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3160 | `1.7e-3` | 7.00 | `0.10671` | 4603 | 3701 | 0.0359 | `3.30e-4` | 160.36 |
| `nonaka_3490_rhoR4e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-4` | 7.00 | `0.10232` | 5645 | 3916 | 0.0883 | `1.41e-4` | 160.16 |
| `nonaka_3850_rhoR1e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3850 | `1.0e-4` | 7.00 | `0.10193` | 6962 | 4213 | 0.1466 | `3.02e-4` | 160.05 |
| `lobb_5000_rhoR1e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 5000 | `1.0e-4` | 6.35 | `0.08072` | 10566 | 5936 | 0.2191 | `1.64e-4` | 160.08 |
| `lobb_6000_rhoR1e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 6000 | `1.0e-4` | 6.35 | `0.06914` | 12805 | 6881 | 0.2242 | `1.52e-3` | 159.83 |
| `frozen_3160` | mini-1 | 1 | 64×64 | AUSM+-up | Frozen | 3160 | `1.7e-3` | 7.00 | `0.13323` | 5104 | 5104 | 0.0000 | `2.07e-4` | 24.73 |
| `frozen_3490` | mini-1 | 1 | 64×64 | AUSM+-up | Frozen | 3490 | `4.0e-4` | 7.00 | `0.13108` | 6112 | 6091 | 0.0000 | `3.39e-4` | 25.34 |
| `frozen_3850` | mini-1 | 1 | 64×64 | AUSM+-up | Frozen | 3850 | `1.0e-4` | 7.00 | `0.12716` | 7318 | 7318 | 0.0000 | `2.26e-4` | 25.43 |
| `frozen_5000` | mini-2 | 1 | 64×64 | AUSM+-up | Frozen | 5000 | `1.0e-4` | 6.35 | `0.11997` | 11354 | 11354 | 0.0000 | `4.44e-4` | 25.19 |
| `frozen_6000` | mini-2 | 1 | 64×64 | AUSM+-up | Frozen | 6000 | `1.0e-4` | 6.35 | `0.10664` | 14801 | 14801 | 0.0000 | `4.11e-4` | 25.07 |
| `binary_3490_r14mm` | mini-2 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-4` | 14.00 | `0.10256` | 5636 | 3811 | 0.0970 | `2.90e-4` | 149.64 |
| `grid_32` | mini-2 | 1 | 32×32 | AUSM+-up | 5sp 2T | 3490 | `4.0e-4` | 7.00 | `0.10284` | 5627 | 3924 | 0.0848 | `1.00e-5` | 24.13 |
| `grid_128` | mini-2 | 4 | 128×128 | AUSM+-up | 5sp 2T | 3490 | `4.0e-4` | 7.00 | `0.10150` | 5797 | 3966 | 0.0944 | `3.23e-4` | 435.40 |
| `flux_hllc_64` | mini-2 | 1 | 64×64 | HLLC | 5sp 2T | 3490 | `4.0e-4` | 7.00 | `0.10158` | 5716 | 3963 | 0.0929 | `3.08e-4` | 146.11 |
| `flux_rusanov_64` | mini-2 | 1 | 64×64 | Rusanov | 5sp 2T | 3490 | `4.0e-4` | 7.00 | `0.10157` | 5562 | 3968 | 0.0831 | `3.13e-4` | 151.11 |
| `mpi_np1` (600 steps) | mini-2 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-4` | 7.00 | `0.06986` | 6062 | 4388 | 0.1353 | `1.63e-1` | 14.96 |
| `mpi_np2` (600 steps) | mini-2 | 2 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-4` | 7.00 | `0.06986` | 6062 | 4388 | 0.1353 | `1.63e-1` | 9.01 |
| `mpi_np4` (600 steps) | mini-2 | 4 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-4` | 7.00 | `0.06986` | 6062 | 4388 | 0.1353 | `1.63e-1` | 8.62 |

---

## 3. Figures

![N03 Standoff vs Velocity](plots/n03_standoff_vs_velocity.png)

![N03 Stagnation-Line Temperature and Species Profiles](plots/n03_stagnation_profiles.png)

![N03 Grid Convergence, Binary Scaling, and MPI Rank Invariance](plots/n03_grid_binary_mpi.png)

---

## 4. Honest Weaknesses & Diagnosis of Failed Gates

1. **Park (1993) 2-T over-dissociation in the 3.4–3.9 km/s Nonaka regime (`G02` `-9.37%`, `G03` `-15.90%`):**
   At high Damköhler number (`3.16 km/s`, $\rho_\infty R = 1.7\times 10^{-3}$, `G01` **PASS** at `+2.61%`) and at `5.0 km/s` (`G04` **PASS** at `-7.2%` vs Lobb, `32.7%` below frozen), the Park (1993) 5-species 2-T model matches experiment closely. At intermediate velocities and lower $\rho_\infty R$ (`3.49` and `3.85 km/s`), our solver predicts $\Delta/R \approx 0.102$ vs Nonaka's uncontaminated dry-air Table 1 values (`0.1129`, `0.1212`). This is the well-known limitation of the single-$T_v$ Park (1993) $T_a = \sqrt{T T_v}$ model in the intermediate Mach 8–15 regime where $\text{O}_2$ and $\text{NO}$ vibrational modes are not equilibrated with $\text{N}_2$ — the exact phenomenon Nonaka et al. (2000, p. 225) and Furudate, Nonaka & Sawada (AIAA 99-0223) investigated.
2. **NASA9 electronic excitation folded into $e_{\text{tr}}(T)$ above 8,000 K (`G08` `26.22%`, `G05` `-13.6%`):**
   `cfd_noneq::thermo` defines $e_{\text{tr},s}(T) = e_s^{\text{NASA9}}(T) - e_{v,s}(T)$, which includes NASA9 electronic energy in the translational-rotational mode. Above $8000\;\text{K}$ (`frozen_5000` at $11\,354\;\text{K}$, `frozen_6000` at $14\,801\;\text{K}$), electronic excitation reduces $\gamma_f$ below $1.4$, pulling `frozen_6000` down to `0.1066` (vs ideal-gas $\gamma = 1.4$ Van Dyke & Gordon `~0.130` and Billig `0.144`) and contributing to `lobb_6000` sitting `-13.6%` below Lobb (`0.0691` vs `0.080`). Separating electronic energy into $e_{ve}(T_v)$ (or using strict $\frac{5}{2} R_s T$ for diatomic $e_{\text{tr}}$) is a clear next improvement.
3. **3-level grid convergence monotonicity vs increment ratio (`G09`):**
   Standoff refines monotonically across `32×32` (`0.10284`), `64×64` (`0.10232`), and `128×128` (`0.10150`), with a tight fine-to-medium change of `0.81% <= 2.0%`. Furthermore, `64×64` HLLC (`0.10158`) and `64×64` Rusanov (`0.10157`) already agree with `128×128` AUSM+-up (`0.10150`) to `0.08%`. However, `|d128 - d64| = 0.00082` exceeded `|d64 - d32| = 0.00052` (observed order `-0.66`) because `64×64` AUSM+-up retained a small residual `-5.7 m/s` stagnation-axis recirculation perturbation; hence `G09` is recorded as `FAIL`.
4. **Point-implicit energy inversion residual at the NASA9 6000 K knot (`G12`):**
   With exact stoichiometric nullspace projection on the finite-difference Jacobian, per-step point-implicit mass, elemental N, and elemental O conservation all pass by `>3×` (`<= 2.61e-12` vs `<= 1e-11`). The total internal energy inversion check reached `1.97e-9` (vs `<= 1e-10`) at cells crossing the NASA/TP-2002-211556 `6000 K` polynomial knot.
5. **Inviscid Euler only (no axisymmetric viscous boundary layer or catalytic wall):**
   Ballistic-range spheres at $R = 7\text{–}15\;\text{mm}$ have $\text{Re}_D \sim 10^4\text{–}10^5$, where the thin viscous boundary layer has a small ($O(1\%)$) displacement-thickness effect on $\Delta/R$ and governs surface heating (next rung: N05 Fire II with viscous transport and wall catalysis).

---

## 5. Primary Literature Citations

1. **Nonaka, S., Mizuno, H., Takayama, K., and Park, C. (2000).** *Measurement of Shock Standoff Distance for Sphere in Ballistic Range*, **Journal of Thermophysics and Heat Transfer** 14(2):225–229 (local `nas_txt/` and `~/nas-papers/`). Table 1 (p. 227) verbatim uncontaminated dry-air standoff data; Fig. 1 (p. 226) and Fig. 6 (p. 227) Lobb (1964) comparison and oil-vapor contamination analysis (p. 228).
2. **Lobb, R. K. (1964).** *Experimental Measurement of Shock Detachment Distance on Sphere Fired in Air at Hypervelocities*, in **The High Temperature Aspects of Hypersonic Flow**, ed. W. C. Nelson, Pergamon, New York, pp. 519–527 (data reproduced in Nonaka et al. 2000 Fig. 1 & Fig. 6).
3. **Billig, F. S. (1967).** *Shock-Wave Shapes around Spherical- and Cylindrical-Nosed Bodies*, **Journal of Spacecraft and Rockets** 4(6):822–823 (local `nas_txt/`). Eq. (2) sphere standoff correlation $\Delta/R = 0.143 \exp(3.24/M_\infty^2)$.
4. **Liou, M.-S. (2006).** *A Sequel to AUSM, Part II: AUSM+-up for All Speeds*, **Journal of Computational Physics** 214(1):137–170 (local `nas_txt/liou2006_jcp214_ausm_plus_up.txt`). Eqs. (18)–(24) and (69)–(77) for AUSM+-up flux splitting.
5. **Park, C. (1993).** *Review of Chemical-Kinetic Problems of Future NASA Missions, I: Earth Entries*, **Journal of Thermophysics and Heat Transfer** 7(3):385–398 (local `nas_txt/`). Table 1 5-species air reaction mechanism and two-temperature model.
6. **Gnoffo, P. A., Gupta, R. N., and Shinn, J. L. (1989).** *Conservation Equations and Physical Models for Hypersonic Air Flows in Thermal and Chemical Nonequilibrium*, **NASA TP-2867** (local `nas_txt/ntrs_19890006744.txt`). Point-implicit source formulation and non-preferential chemistry–vibration coupling.
7. **Candler, G. V., and MacCormack, R. W. (1991).** *Computation of Weakly Ionized Hypersonic Flows in Thermochemical Nonequilibrium*, **Journal of Thermophysics and Heat Transfer** 5(3):266–273 (local `nas_txt/`). Two-temperature blunt-body axisymmetric formulation.
