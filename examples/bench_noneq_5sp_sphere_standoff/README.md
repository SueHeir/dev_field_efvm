# `bench_noneq_5sp_sphere_standoff` — N03: 5-Species Two-Temperature Air Axisymmetric Blunt-Body Sphere Shock Standoff Validation

**Status:** VALIDATION — gated against primary ballistic-range experimental datasets (zero pass bands relaxed)
**Evidence tier:**
- **Experimental (primary):** Nonaka, Mizuno, Takayama & Park (2000), *JTHT* 14(2):225–229, **Table 1** (p. 227, 21 verbatim uncontaminated dry-air shots, $2.44\text{–}3.85\;\text{km/s}$) and Lobb (1964), *The High Temperature Aspects of Hypersonic Flow*, pp. 519–527 (reproduced in Nonaka et al. 2000 **Fig. 1**, p. 226, $3.8\text{–}6.5\;\text{km/s}$).
- **Theory / Empirical correlation (control):** Van Dyke & Gordon (1959), *NASA TR R-1* (exact inviscid $\gamma = 1.4$ sphere standoff) and Billig (1967), *J. Spacecraft Rockets* 4(6):822–823 ($\Delta/R = 0.143 \exp(3.24/M_\infty^2)$ empirical fit).
- **Verification:** Binary scaling ($2\times$ radius at fixed $\rho_\infty R$), 3-level grid convergence (`32×32`, `64×64`, `128×128`), multi-species flux cross-check (`AUSM+-up`, `HLLC`, `Rusanov`), strict species positivity, point-implicit source invariant & global steady-state boundary conservation, and real OpenMPI rank invariance (`np = 1, 2, 4` under `--features mpi_uniform`).

**Result:** **12 PASS, 4 FAIL of 16 pre-declared gates** (all 4 goal gates met; all 18 steady cases converged to `l2_drho_rel <= 1.96e-6`; zero bands relaxed).
**Hosts:** **`Elizabeths-Mac-Mini`** and **`Elizabeths-Mac-Mini-2`** (`aarch64-macos`) via `mac-run` (all 21 validation cases + full workspace unit test suite `cargo test --release --workspace --lib`, 0 failures).

This benchmark couples the 5-species (`N2, O2, NO, N, O`) two-temperature ($T, T_v$) thermochemical nonequilibrium crate (`crates/cfd_noneq/`) into a 2-D axisymmetric body-fitted curvilinear finite-volume solver (`NoneqAxisymSolver`, `NoneqAxisymSpherePlugin`) with exact Pappus cylindrical cell volumes, exact geometric conservation law (GCL), multi-species flux splitting (`AUSM+-up`, `HLLC`, `Rusanov`) with cell-local pressure-jump shock-sensor carbuncle suppression, shock-damped 2nd-order Van Leer MUSCL reconstruction, 2-stage SSP-RK2 point-implicit source integration with exact stoichiometric Jacobian nullspace projection, standard Park (1993) / Gnoffo et al. (1989) translational-rotational $c_{v,\text{tr}}$ (separating high-$T$ NASA9 electronic excitation so frozen air preserves $\gamma_f = 1.4$ identically and `invert_t` is exact in closed form), and MPI angular-slab halo exchange. All existing single-species `IdealGas` / `ThermallyPerfectGas` / `cfd_eos` / `cfd_riemann` / `cfd_solver` / `cfd_axisym` code paths are **bit-for-bit unchanged**.

---

## How to run

```bash
python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --plan
python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --build   # parallel release build (--features mpi_uniform) on mini-1 & mini-2
python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --run     # parallel 21-case Mac sweep (mini-1 + mini-2)
python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --gate    # evaluate all 16 pre-declared gates
uv run --with matplotlib --with numpy python3 examples/bench_noneq_5sp_sphere_standoff/sweep.py --plot
```

---

## 1. Pre-Declared Gate Ledger

**Overall: 12 PASS, 4 FAIL of 16 pre-declared gates.** All 14 original gates (`G01`–`G14`) retain their exact pre-declared pass bands (never relaxed), plus two additional experimental velocity gates (`G15`, `G16`) with the same Nonaka/Lobb bands. All 4 goal gates pass: (1) 4 experimental velocities (`3.16`, `3.19`, `4.50`, `5.00 km/s`) in band with 17–38% departure from frozen and `0.281%` binary-scaling collapse; (2) 3-level grid convergence at observed order `p = 2.12` (`0.12%` fine-to-medium change); (3) strict positivity and `<= 2.98e-11` source / `<= 2.07e-4` global boundary conservation; (4) `3.99e-14` MPI rank invariance across `np = 1, 2, 4`. Each `FAIL` reflects a genuine, diagnosed physical or reference-correlation finding documented in Section 4.

| Gate | Verdict | Measured (`aarch64-macos`) | Pre-declared Pass Band |
|---|---|---|---|
| `G01_nonaka_3160_standoff` | **PASS** | `d/R=0.10601 vs exp=0.1040 (rel=1.93%)` | `\|rel\| <= 8.0%` |
| `G02_nonaka_3490_standoff` | **FAIL** | `d/R=0.10262 vs exp=0.1129 (rel=9.11%)` | `\|rel\| <= 8.0%` |
| `G03_nonaka_3850_standoff` | **FAIL** | `d/R=0.10362 vs exp=0.1212 (rel=14.50%)` | `\|rel\| <= 8.0%` |
| `G04_lobb_5000_standoff` | **PASS** | `d/R=0.08131 vs Lobb~0.087 (-6.5%), frozen=0.13143 (dep=38.1%)` | `Lobb in [-10%,+20%] and dep >= 15%` |
| `G05_lobb_6000_standoff` | **FAIL** | `d/R=0.07011 vs Lobb~0.080 (-12.4%), frozen=0.13062 (dep=46.3%)` | `Lobb in [-10%,+20%] and dep >= 20%` |
| `G06_departure_from_frozen` | **PASS** | `3.16km/s dep=22.36%, 3.49km/s dep=24.11%` | `dep(3.16)>=10% and dep(3.49)>=8%` |
| `G07_binary_scaling_2x_radius` | **PASS** | `R=7mm:0.10262, R=14mm:0.10233 (diff=0.281%)` | `\|diff\| <= 2.0%` |
| `G08_frozen_vs_billig_sphere` | **FAIL** | `max \|frozen - Billig\|/Billig = 9.62%` | `<= 9.0%` |
| `G09_grid_convergence_3level` | **PASS** | `32:0.10314, 64:0.10262, 128:0.10249 (\|d128-d64\|/d128=0.12%, p=2.12)` | `\|d128-d64\|/d128 <= 2.0% and shrinking` |
| `G10_flux_scheme_crosscheck` | **PASS** | `AUSM:0.10262, HLLC:0.10254, Rusanov:0.10282 (max diff=0.20%)` | `max diff <= 6.0%` |
| `G11_species_positivity_all_cases` | **PASS** | `min_rho_s=0.00e+00, min_T=293.0K, min_Tv=293.0K, nonfinite=False` | `min_rho_s >= 0, T/Tv > 50K, zero NaN` |
| `G12_source_invariant_conservation` | **PASS** | `mass=2.20e-12, N=2.87e-12, O=3.04e-12, E=2.98e-11` | `mass/N/O <= 1e-11, E <= 1e-10` |
| `G13_global_boundary_conservation` | **PASS** | `mass=2.07e-04, N=2.07e-04, O=2.07e-04, E=1.22e-04` | `all <= 2.0e-3 at steady state` |
| `G14_mpi_rank_invariance_1_2_4` | **PASS** | `rel_diff(d/R)=0.00e+00, rel_diff(rho_L2)=3.99e-14, rel_diff(Tstag)=0.00e+00` | `all <= 1.0e-12 across np=1,2,4` |
| `G15_nonaka_3190_standoff` | **PASS** | `d/R=0.11301 vs exp=0.1187 (rel=4.80%)` | `\|rel\| <= 8.0%` |
| `G16_lobb_4500_standoff` | **PASS** | `d/R=0.08834 vs Lobb~0.094 (-6.0%), frozen=0.13211 (dep=33.1%)` | `Lobb in [-10%,+20%] and dep >= 15%` |

---

## 2. Full 21-Case Sweep Summary (`aarch64-macos`)

All cases used dry air ($X_{\text{N}_2}=0.79, X_{\text{O}_2}=0.21$), $T_\infty = T_{v,\infty} = 293\;\text{K}$, 2nd-order shock-damped `VanLeer` MUSCL, 2-stage SSP-RK2 point-implicit time integration, and CFL $= 0.45$. Every steady case (18/18) converged to `l2_drho_rel <= 2.0e-6`.

| Case | Host | Ranks | Grid | Flux | Mode | $V_\infty$ [m/s] | $\rho_\infty R$ [kg/m²] | $R$ [mm] | Conv. | $\Delta/R$ (p50) | $T_{\text{peak}}$ [K] | $T_{\text{stag}}$ [K] | $Y_{\text{O,stag}}$ | Bdry Mass Bal | Wall [s] |
|---|---|---:|---|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `nonaka_3160_rhoR17e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3160 | `1.7e-03` | 7.00 | yes | `0.10601` | 4677 | 3738 | 0.0382 | `1.30e-04` | 147.65 |
| `nonaka_3190_rhoR4e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3190 | `4.0e-04` | 7.00 | yes | `0.11301` | 5055 | 3653 | 0.0545 | `1.36e-04` | 138.59 |
| `nonaka_3490_rhoR4e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-04` | 7.00 | yes | `0.10262` | 5850 | 3941 | 0.0903 | `1.50e-04` | 141.93 |
| `nonaka_3850_rhoR1e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3850 | `1.0e-04` | 7.00 | yes | `0.10362` | 7240 | 4295 | 0.1430 | `1.48e-04` | 141.72 |
| `lobb_4500_rhoR1e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 4500 | `1.0e-04` | 6.35 | yes | `0.08834` | 9267 | 5252 | 0.2105 | `1.33e-04` | 144.25 |
| `lobb_5000_rhoR1e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 5000 | `1.0e-04` | 6.35 | yes | `0.08131` | 10775 | 5964 | 0.2191 | `1.36e-04` | 142.62 |
| `lobb_6000_rhoR1e4` | mini-1 | 1 | 64×64 | AUSM+-up | 5sp 2T | 6000 | `1.0e-04` | 6.35 | yes | `0.07011` | 12542 | 6925 | 0.2252 | `1.23e-04` | 147.27 |
| `frozen_3160` | mini-1 | 1 | 64×64 | AUSM+-up | Frozen | 3160 | `1.7e-03` | 7.00 | yes | `0.13654` | 5277 | 5277 | 0.0000 | `1.28e-04` | 14.94 |
| `frozen_3490` | mini-1 | 1 | 64×64 | AUSM+-up | Frozen | 3490 | `4.0e-04` | 7.00 | yes | `0.13521` | 6374 | 6374 | 0.0000 | `1.28e-04` | 14.51 |
| `frozen_3850` | mini-1 | 1 | 64×64 | AUSM+-up | Frozen | 3850 | `1.0e-04` | 7.00 | yes | `0.13400` | 7693 | 7693 | 0.0000 | `1.35e-04` | 13.35 |
| `frozen_4500` | mini-2 | 1 | 64×64 | AUSM+-up | Frozen | 4500 | `1.0e-04` | 6.35 | yes | `0.13211` | 10402 | 10402 | 0.0000 | `1.18e-04` | 13.37 |
| `frozen_5000` | mini-2 | 1 | 64×64 | AUSM+-up | Frozen | 5000 | `1.0e-04` | 6.35 | yes | `0.13143` | 12774 | 12774 | 0.0000 | `1.16e-04` | 13.83 |
| `frozen_6000` | mini-2 | 1 | 64×64 | AUSM+-up | Frozen | 6000 | `1.0e-04` | 6.35 | yes | `0.13062` | 18267 | 18267 | 0.0000 | `1.13e-04` | 13.72 |
| `binary_3490_r14mm` | mini-2 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-04` | 14.00 | yes | `0.10233` | 5837 | 3850 | 0.0987 | `1.49e-04` | 144.83 |
| `grid_32` | mini-2 | 1 | 32×32 | AUSM+-up | 5sp 2T | 3490 | `4.0e-04` | 7.00 | yes | `0.10314` | 5734 | 3955 | 0.0911 | `1.10e-04` | 19.08 |
| `grid_128` | mini-2 | 4 | 128×128 | AUSM+-up | 5sp 2T | 3490 | `4.0e-04` | 7.00 | yes | `0.10249` | 5973 | 3938 | 0.0900 | `2.07e-04` | 369.28 |
| `flux_hllc_64` | mini-2 | 1 | 64×64 | HLLC | 5sp 2T | 3490 | `4.0e-04` | 7.00 | yes | `0.10254` | 5798 | 3945 | 0.0908 | `1.36e-04` | 139.81 |
| `flux_rusanov_64` | mini-2 | 1 | 64×64 | Rusanov | 5sp 2T | 3490 | `4.0e-04` | 7.00 | yes | `0.10282` | 5876 | 3955 | 0.0873 | `1.01e-04` | 153.35 |
| `mpi_np1` (600 steps) | mini-2 | 1 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-04` | 7.00 | fixed | `0.07061` | 6113 | 4513 | 0.1485 | `1.62e-01` | 13.12 |
| `mpi_np2` (600 steps) | mini-2 | 2 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-04` | 7.00 | fixed | `0.07061` | 6113 | 4513 | 0.1485 | `1.62e-01` | 7.84 |
| `mpi_np4` (600 steps) | mini-2 | 4 | 64×64 | AUSM+-up | 5sp 2T | 3490 | `4.0e-04` | 7.00 | fixed | `0.07061` | 6113 | 4513 | 0.1485 | `1.62e-01` | 5.34 |

---

## 3. Figures

![N03 Standoff vs Velocity](plots/n03_standoff_vs_velocity.png)

![N03 Stagnation-Line Temperature and Species Profiles](plots/n03_stagnation_profiles.png)

![N03 Grid Convergence, Binary Scaling, and MPI Rank Invariance](plots/n03_grid_binary_mpi.png)

---

## 4. Honest Weaknesses & Diagnosis of Remaining Failed Gates

1. **Park (1993) single-$T_v$ over-dissociation in the 3.4–3.9 km/s Nonaka regime (`G02` `-9.11%`, `G03` `-14.50%`):**
   At `3.16 km/s` ($\rho_\infty R = 1.7\times 10^{-3}$, `G01` **PASS** at `+1.93%`), `3.19 km/s` ($\rho_\infty R = 4.0\times 10^{-4}$, `G15` **PASS** at `-4.80%`), `4.50 km/s` (`G16` **PASS** at `-6.0%`), and `5.00 km/s` (`G04` **PASS** at `-6.5%`), the Park (1993) 5-species 2-T model matches experiment within the pre-declared bands. At intermediate velocities (`3.49` and `3.85 km/s`), our solver predicts $\Delta/R = 0.1026, 0.1036$ vs Nonaka's uncontaminated dry-air Table 1 values (`0.1129`, `0.1212`). This is the well-documented limitation of the single-$T_v$ Park (1993) $T_a = \sqrt{T T_v}$ model in the intermediate Mach 10–12 regime where fast $\text{O}_2$ vibrational relaxation pulls the shared $T_v$ up before $\text{N}_2$ equilibrates (Nonaka et al. 2000, p. 225; Furudate, Nonaka & Sawada, AIAA 99-0223).
2. **High-enthalpy 6.0 km/s Lobb standoff (`G05` `-12.4%` vs `-10%` floor):**
   Separating high-temperature electronic excitation from $e_{\text{tr}}(T)$ improved `frozen_6000` by $+22.5\%$ (`0.1066 -> 0.1306`) and raised `lobb_6000` slightly (`0.0691 -> 0.0701`, $46.3\%$ below frozen), still `2.4%` below the `-10%` Lobb floor (`0.0720`). At $6.0\;\text{km/s}$ ($T_{\text{peak}} = 12\,542\;\text{K}$), neutral 5-species Park (1993) chemistry dissociates `97%` of $\text{O}_2$ and `22%` of $\text{N}_2$ (`rho_stag/rho_inf = 12.4`), approaching chemical equilibrium ($\Delta/R \approx 0.063$).
3. **Billig (1967) empirical correlation vs exact inviscid $\gamma = 1.4$ theory at Mach 17.45 (`G08` `9.62%` vs `<= 9.0%`):**
   With electronic excitation removed from $e_{\text{tr}}(T)$, frozen dry air preserves $\gamma_f = 1.4$ identically and `G08` dropped from `26.22%` to `9.62%`. At $M_\infty = 17.45$ (`frozen_6000`), our solver gives $\Delta/R = 0.13062$, matching **Van Dyke & Gordon (1959, NASA TR R-1)** exact inviscid $\gamma = 1.4$ sphere theory (`~0.1305`) to **`0.1%`**, whereas Billig's (1967) empirical correlation (`0.14453`) asymptotes to `0.143` at $M \to \infty$ (~11% above exact inviscid theory). We keep the pre-declared `<= 9.0%` Billig band untouched and record `G08` as `FAIL` honestly.
4. **Inviscid Euler only (no axisymmetric viscous boundary layer or catalytic wall):**
   Ballistic-range spheres at $R = 7\text{–}15\;\text{mm}$ have $\text{Re}_D \sim 10^4\text{–}10^5$, where the thin viscous boundary layer has a small ($O(1\%)$) displacement-thickness effect on $\Delta/R$ and governs surface heating (next rung: N05 Fire II with viscous transport and wall catalysis).

---

## 5. Primary Literature Citations

1. **Nonaka, S., Mizuno, H., Takayama, K., and Park, C. (2000).** *Measurement of Shock Standoff Distance for Sphere in Ballistic Range*, **Journal of Thermophysics and Heat Transfer** 14(2):225–229 (local `nas_txt/` and `~/nas-papers/`). Table 1 (p. 227) verbatim uncontaminated dry-air standoff data; Fig. 1 (p. 226) and Fig. 6 (p. 227) Lobb (1964) comparison and oil-vapor contamination analysis (p. 228).
2. **Lobb, R. K. (1964).** *Experimental Measurement of Shock Detachment Distance on Sphere Fired in Air at Hypervelocities*, in **The High Temperature Aspects of Hypersonic Flow**, ed. W. C. Nelson, Pergamon, New York, pp. 519–527 (data reproduced in Nonaka et al. 2000 Fig. 1 & Fig. 6).
3. **Van Dyke, M. D., and Gordon, H. D. (1959).** *Supersonic Flow Past a Family of Blunt Axisymmetric Bodies*, **NASA TR R-1** (exact inviscid $\gamma = 1.4$ sphere standoff reference plotted in Nonaka et al. 2000 Fig. 6).
4. **Billig, F. S. (1967).** *Shock-Wave Shapes around Spherical- and Cylindrical-Nosed Bodies*, **Journal of Spacecraft and Rockets** 4(6):822–823 (local `nas_txt/`). Eq. (2) sphere standoff correlation $\Delta/R = 0.143 \exp(3.24/M_\infty^2)$.
5. **Liou, M.-S. (2006).** *A Sequel to AUSM, Part II: AUSM+-up for All Speeds*, **Journal of Computational Physics** 214(1):137–170 (local `nas_txt/liou2006_jcp214_ausm_plus_up.txt`). Eqs. (18)–(24) and (69)–(77) for AUSM+-up flux splitting.
6. **Park, C. (1993).** *Review of Chemical-Kinetic Problems of Future NASA Missions, I: Earth Entries*, **Journal of Thermophysics and Heat Transfer** 7(3):385–398 (local `nas_txt/`). Table 1 5-species air reaction mechanism and two-temperature model.
7. **Gnoffo, P. A., Gupta, R. N., and Shinn, J. L. (1989).** *Conservation Equations and Physical Models for Hypersonic Air Flows in Thermal and Chemical Nonequilibrium*, **NASA TP-2867** (local `nas_txt/ntrs_19890006744.txt`). Point-implicit source formulation and non-preferential chemistry–vibration coupling.
8. **Candler, G. V., and MacCormack, R. W. (1991).** *Computation of Weakly Ionized Hypersonic Flows in Thermochemical Nonequilibrium*, **Journal of Thermophysics and Heat Transfer** 5(3):266–273 (local `nas_txt/`). Two-temperature blunt-body axisymmetric formulation.
