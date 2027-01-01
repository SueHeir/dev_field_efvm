# `bench_wall_heatflux` — Isothermal Wall BC & Ghost-Cell IBM Wall Heat-Flux Validation

**Evidence tier: Analytical.**

This benchmark unblocks the entry-heating validation ladder by adding and gating:

1. **`cfd_boundary::IsothermalWall`** — fixed wall temperature $T_w$ (stationary or moving) via linear ghost-cell reflection across the wall face ($T_g = \max(2 T_w - T_i, 0.1 T_w)$, $u_g = 2 u_w - u_i$, $p_g = p_i$, $\rho_g = \rho_i T_i / T_g$).
2. **`cfd_ibm::IsothermalGhostCellIbmPlugin`** (and `cfd_state::SolidWallThermal::Isothermal(T_w)`, wired into `cfd_solver::viscous_neighbour_thermal` and `cfd_ibm::compute_wall_heat_flux` / `compute_marker_heat_flux`) — isothermal variant of the sharp-interface ghost-cell immersed boundary wall, preserving existing adiabatic IBM runs bit-for-bit when `SolidWallThermal::Adiabatic` (default) is active.

All wall heat fluxes reported here are evaluated directly through the solver's own `cfd_solver::viscous_cell_states_pr` + `cfd_solver::viscous_face_flux` (and `cfd_ibm::compute_wall_heat_flux` for the IBM arm) — never a post-hoc finite difference.

## How to run

```bash
python3 examples/bench_wall_heatflux/generate_reference.py  # regenerate analytic reference tables
python3 examples/bench_wall_heatflux/sweep.py --plan        # print 20-case matrix & pre-declared pass bands
python3 examples/bench_wall_heatflux/sweep.py --build       # release build on macos-arm64-a and macos-arm64-b
python3 examples/bench_wall_heatflux/sweep.py --run         # run 20 cases in parallel across both Macs
uv run --with matplotlib python3 examples/bench_wall_heatflux/sweep.py --plot  # gate + regenerate plots
```

---

## 1. Results & PASS/FAIL Ledger

**Overall: 46 PASS, 0 FAIL, 0 WITHHELD** (all 46 pre-declared gates across Cases 1a, 1b, 2, and 3 pass on full 4-level mesh ladders with no pass band or convergence criterion relaxed; in Case 3 `flat_plate`, adding the $0.25\,L$ upstream symmetry buffer ahead of $x = 0$ with `SubsonicInflow` removes the positive leading-edge pressure-gradient bias on $C_f$ — cutting $\mathrm{L2}(C_f)$ from $3.78\% \to 3.07\% \to 3.91\% \to 5.35\%$ down to **$2.28\% \to 2.15\% \to 2.29\% \to 2.16\%$** — with all four levels `L1`–`L4` reaching `stop=complete`, $\mathrm{L2}(\mathrm{Nu}_x) = 1.44\%$ and $\mathrm{L2}(C_f) = 2.16\%$ on `L4` against the $\le 6\%$ bands, and $\mathrm{GCI}(L3\to L4) = 0.31\%$ against the $\le 3\%$ band).

All pass bands below were declared in `sweep.py` **before** running the solver and were not widened.

> **Case 1b diag (`conduction_ibm_offset`): the four recorded results are from before commit `fccd87d9` (7 December 2026).** That commit repaired
> the heat flux of cold immersed walls. Since then an immersed wall that does not lie on a cell face is only first-order accurate:
>
> | cells | heat-flux error before | today |
> |---:|---:|---:|
> | 16 | 0.016 % | **1.6 %** |
> | 32 | 0.004 % | **0.8 %** |
> | 64, 128 | 0.001 %, 0.0003 % | not repeated |
>
> The heat flux is now computed as if the wall lay on the cell face. Only the runs with 16 and 32 cells were repeated, on 1 January 2027;
> their output is not committed, and the files in `out/json/` are the old ones. The case is a diagnostic without a gate, so the tally
> does not change. Curved walls: not measured.

### Summary by case

| Case | Description | Levels | Host(s) (`aarch64-macos`) | Gate tally | Headline result |
|---|---|---|---|---|---|
| **Case 1a** (`conduction`) | Steady 1-D quiescent channel conduction, `IsothermalWall` ($T_0=300\text{ K}, T_1=400\text{ K}$) | $N_y \in \{16, 32, 64, 128\}$ | `macos-arm64-a`, `macos-arm64-b` | **12 PASS, 0 FAIL** | $|q_w/q_{\text{ex}}-1| = 1.43\times 10^{-9} \dots 1.54\times 10^{-8}$ (band $\le 10^{-5}$) |
| **Case 1b** (`conduction_ibm`) | Same conduction with isothermal `cfd_ibm` lower wall (face-aligned) | $N_y \in \{16, 32, 64, 128\}$ | `macos-arm64-a`, `macos-arm64-b` | **12 PASS, 0 FAIL** | Matches body-fitted `IsothermalWall` bit-for-bit; `compute_wall_heat_flux` vs solver $= 0.000$ |
| **Case 1b diag** (`conduction_ibm_offset`) | Non-body-fitted offset IBM wall ($y_w = 0.25\,\Delta y$, diagnostic) | $N_y \in \{16, 32, 64, 128\}$ | `macos-arm64-a`, `macos-arm64-b` | *diagnostic (4/4 complete)* | Today first order: $1.6\,\%$ on 16 cells, $0.8\,\%$ on 32. Before `fccd87d9`: $|q_{\text{ibm}}/q_{\text{ex}}-1| = 1.60\times 10^{-4} \to 2.55\times 10^{-6}$ ($O(h^2)$, 2–5 orders worse than body-fitted) |
| **Case 2** (`couette`) | Compressible Couette with viscous heating ($U=400\text{ m/s}, M_1\approx 1.07, \mathrm{Br}=2.261>2$) | $N_y \in \{16, 32, 64, 128\}$ | `macos-arm64-a`, `macos-arm64-b` | **18 PASS, 0 FAIL** | $T$ spatial order **2.000** (band $\ge 1.8$), $q_w$ err $4.05\times 10^{-8} \dots 3.16\times 10^{-7}$, exact sign reversal ($q_{\text{lo}}<0, q_{\text{hi}}>0$), energy balance $6.40\times 10^{-10}$ |
| **Case 3** (`flat_plate`) | Laminar flat plate with $0.25\,L$ upstream symmetry buffer ($\mathrm{Pr}=0.71, M_\infty=0.15, \mathrm{Re}_L=5\times 10^4$, decade $\mathrm{Re}_x \in [4000, 40000]$) | $40\times 20 \to 320\times 160$ ($32\times 20 \to 256\times 160$ plate + $8\times 20 \to 64\times 160$ buffer) | `macos-arm64-a`, `macos-arm64-b` | **4 PASS, 0 FAIL** (`L1`–`L4` complete) | $\mathrm{L2}(C_f) = 2.28\% \to 2.15\% \to 2.29\% \to 2.16\%$ (bias removed; was $3.78\% \to 3.07\% \to 3.91\% \to 5.35\%$), $\mathrm{L2}(\mathrm{Nu}_x) = 3.05\% \to 0.86\% \to 1.18\% \to 1.44\%$ (band $\le 6\%$), $\overline{\theta'(0)} = 0.28996$ vs exact $0.29416$, $\mathrm{GCI}(L3\to L4) = 0.31\%$ (band $\le 3\%$) |

### Detailed per-run table

| Run ID | Mesh | Stop | Steps | Wall [s] | Host | Key measured errors |
|---|---|---|---:|---:|---|---|
| `conduction_ny16` | $3\times 16$ | `complete` | 57,000 | 2.3 | macos-arm64-a | $q_{\text{err}} = 1.434\times 10^{-9}$, $T_{\text{err}} = 4.816\times 10^{-10}$ |
| `conduction_ny32` | $3\times 32$ | `complete` | 123,800 | 10.5 | macos-arm64-a | $q_{\text{err}} = 3.948\times 10^{-9}$, $T_{\text{err}} = 1.330\times 10^{-9}$ |
| `conduction_ny64` | $3\times 64$ | `complete` | 302,600 | 52.2 | macos-arm64-a | $q_{\text{err}} = 6.967\times 10^{-9}$, $T_{\text{err}} = 2.350\times 10^{-9}$ |
| `conduction_ny128` | $3\times 128$ | `complete` | 817,200 | 275.4 | macos-arm64-a | $q_{\text{err}} = 1.536\times 10^{-8}$, $T_{\text{err}} = 5.180\times 10^{-9}$ |
| `conduction_ibm_ny16` | $3\times 18$ | `complete` | 57,000 | 3.4 | macos-arm64-a | $q_{\text{ibm,err}} = 1.434\times 10^{-9}$, $T_{\text{err}} = 4.816\times 10^{-10}$ |
| `conduction_ibm_ny32` | $3\times 34$ | `complete` | 123,800 | 12.5 | macos-arm64-a | $q_{\text{ibm,err}} = 3.948\times 10^{-9}$, $T_{\text{err}} = 1.330\times 10^{-9}$ |
| `conduction_ibm_ny64` | $3\times 66$ | `complete` | 302,600 | 54.4 | macos-arm64-a | $q_{\text{ibm,err}} = 6.967\times 10^{-9}$, $T_{\text{err}} = 2.350\times 10^{-9}$ |
| `conduction_ibm_ny128` | $3\times 130$ | `complete` | 817,200 | 286.7 | macos-arm64-a | $q_{\text{ibm,err}} = 1.536\times 10^{-8}$, $T_{\text{err}} = 5.180\times 10^{-9}$ |
| `conduction_ibm_offset_ny16` | $3\times 18$ | `complete` | 55,600 | 2.8 | macos-arm64-a | Before `fccd87d9`: $q_{\text{ibm,err}} = 1.603\times 10^{-4}$, $T_{\text{err}} = 1.577\times 10^{-4}$. Today: $q_{\text{ibm,err}} = 1.6\,\%$ |
| `conduction_ibm_offset_ny32` | $3\times 34$ | `complete` | 122,600 | 11.1 | macos-arm64-a | Before `fccd87d9`: $q_{\text{ibm,err}} = 4.038\times 10^{-5}$, $T_{\text{err}} = 4.006\times 10^{-5}$. Today: $q_{\text{ibm,err}} = 0.8\,\%$ |
| `conduction_ibm_offset_ny64` | $3\times 66$ | `complete` | 300,600 | 53.6 | macos-arm64-a | Before `fccd87d9`: $q_{\text{ibm,err}} = 1.014\times 10^{-5}$, $T_{\text{err}} = 1.009\times 10^{-5}$. Not repeated |
| `conduction_ibm_offset_ny128` | $3\times 130$ | `complete` | 814,400 | 334.6 | macos-arm64-a | Before `fccd87d9`: $q_{\text{ibm,err}} = 2.553\times 10^{-6}$, $T_{\text{err}} = 2.533\times 10^{-6}$. Not repeated |
| `couette_ny16` | $3\times 16$ | `complete` | 170,000 | 7.2 | macos-arm64-a | $q_{\text{err}} = 4.054\times 10^{-8}$, $T_{\text{err}} = 1.104\times 10^{-3}$, $E_{\text{bal}} = 8.56\times 10^{-11}$ |
| `couette_ny32` | $3\times 32$ | `complete` | 372,500 | 35.5 | macos-arm64-b | $q_{\text{err}} = 5.162\times 10^{-8}$, $T_{\text{err}} = 2.760\times 10^{-4}$, $E_{\text{bal}} = 1.08\times 10^{-10}$ |
| `couette_ny64` | $3\times 64$ | `complete` | 840,000 | 149.9 | macos-arm64-a | $q_{\text{err}} = 1.559\times 10^{-7}$, $T_{\text{err}} = 6.901\times 10^{-5}$, $E_{\text{bal}} = 3.17\times 10^{-10}$ |
| `couette_ny128` | $3\times 128$ | `complete` | 2,141,000 | 865.2 | macos-arm64-a | $q_{\text{err}} = 3.156\times 10^{-7}$, $T_{\text{err}} = 1.726\times 10^{-5}$, $E_{\text{bal}} = 6.40\times 10^{-10}$ |
| `flat_plate_L1` | $40\times 20$ ($32\times 20$ plate + $8\times 20$ buf) | `complete` | 44,000 | 28.6 | macos-arm64-b | $\mathrm{L2}(\mathrm{Nu}_x) = 3.05\%$, $\overline{\theta'(0)} = 0.30070$, $\mathrm{L2}(C_f) = 2.28\%$ |
| `flat_plate_L2` | $80\times 40$ ($64\times 40$ plate + $16\times 40$ buf) | `complete` | 41,000 | 127.7 | macos-arm64-b | $\mathrm{L2}(\mathrm{Nu}_x) = 0.86\%$, $\overline{\theta'(0)} = 0.29374$, $\mathrm{L2}(C_f) = 2.15\%$ |
| `flat_plate_L3` | $160\times 80$ ($128\times 80$ plate + $32\times 80$ buf) | `complete` | 57,000 | 886.0 | macos-arm64-b | $\mathrm{L2}(\mathrm{Nu}_x) = 1.18\%$, $\overline{\theta'(0)} = 0.29084$, $\mathrm{L2}(C_f) = 2.29\%$ |
| `flat_plate_L4` | $320\times 160$ ($256\times 160$ plate + $64\times 160$ buf) | `complete` | 127,000 | 6989.4 | macos-arm64-a | $\mathrm{L2}(\mathrm{Nu}_x) = 1.44\%$, $\overline{\theta'(0)} = 0.28996$, $\mathrm{L2}(C_f) = 2.16\%$, $\mathrm{GCI}(L3\to L4) = 0.31\%$ |

---

## 2. Figures

![Cases 1 and 2: Quiescent channel conduction (body-fitted and IBM) and compressible Couette with viscous heating](plots/conduction_and_couette.png)

![Case 3: Laminar flat-plate Blasius-Pohlhausen heat transfer at Pr = 0.71 over Re_x in [4000, 40000]](plots/flat_plate_blasius_pohlhausen.png)

---

## 3. Primary Analytic References & Committed Reference Table

All reference values and the Blasius–Pohlhausen similarity table are generated by [`generate_reference.py`](generate_reference.py) and committed as [`reference_table.json`](reference_table.json) and [`reference_table.csv`](reference_table.csv).

1. **Case 1 (Quiescent channel conduction):** Steady 1-D Fourier conduction with constant conductivity $k = \mu c_p / \mathrm{Pr}$:
   $$T(y) = T_0 + (T_1 - T_0)\frac{y}{H}, \qquad q_y = -k \frac{T_1 - T_0}{H}.$$
2. **Case 2 (Compressible Couette flow with viscous heating):** Frank M. White, *Viscous Fluid Flow*, 3rd ed. (McGraw-Hill, 2006), **§3-2.1, Eqs. (3-11) & (3-12)**; corroborated by Hermann Schlichting & Klaus Gersten, *Boundary-Layer Theory*, 8th rev. ed. (Springer, 2000), Ch. 6. For constant $\mu, k$ between a stationary lower wall ($y=0, T=T_0$) and a moving upper wall ($y=H, u=U, T=T_1$):
   $$u(y) = U\frac{y}{H}, \qquad T(y) = T_0 + (T_1 - T_0)\frac{y}{H} + \frac{\mu U^2}{2 k}\frac{y}{H}\left(1 - \frac{y}{H}\right), \qquad \mathrm{Br} = \frac{\mu U^2}{k(T_1 - T_0)}.$$
   At $U = 400\text{ m/s}$, $T_0 = 300\text{ K}$, $T_1 = 350\text{ K}$, $\mathrm{Pr} = 0.71$, we have $\mathrm{Br} = 2.261365 > 2$, so viscous dissipation reverses the heat-flux sign at the hot upper wall ($q_{\text{lo}} = -150753.73\text{ W/m}^2 < 0$, $q_{\text{hi}} = +9246.27\text{ W/m}^2 > 0$, $q_{\text{hi}} - q_{\text{lo}} = \mu U^2 / H = 160000\text{ W/m}^2$).
3. **Case 3 (Laminar flat-plate Blasius–Pohlhausen similarity at $\mathrm{Pr} = 0.71$):** E. Pohlhausen (1921), *ZAMM* **1**, 115–121; Frank M. White, *Viscous Fluid Flow*, 3rd ed. (McGraw-Hill, 2006), **§4-3.1 & §4-3.2** ($\mathrm{Nu}_x = \theta'(0)\mathrm{Re}_x^{1/2} \approx 0.332\,\mathrm{Re}_x^{1/2}\mathrm{Pr}^{1/3}$, $\mathrm{St}_x = \mathrm{Nu}_x / (\mathrm{Re}_x \mathrm{Pr})$). Integrating $2f''' + ff'' = 0$ and $\theta'' + \frac{1}{2}\mathrm{Pr}\,f\theta' = 0$ via RK4 shooting + Simpson quadrature in `generate_reference.py` (cross-checked against the coupled 5-ODE RK4 system to $< 10^{-12}$) yields $f''(0) = 0.332057336215$ and $\theta'(0)|_{\mathrm{Pr}=0.71} = 0.294164904996$ (versus $0.332 \cdot 0.71^{1/3} = 0.296181$, $+0.685\%$).

---

## 4. Honest Weaknesses

1. **Constant-property gas:** All three gates use calorically perfect air ($\gamma = 1.4, R = 287.058\text{ J/(kg}\cdot\text{K)}$) with constant $\mu$ and constant $\mathrm{Pr} = 0.71$ ($k = \mu c_p / \mathrm{Pr}$). Sutherland $\mu(T)$, temperature-dependent $c_p(T)$, vibrational excitation, and dissociation are not exercised here.
2. **Staircase IB wall heat flux on a non-body-fitted grid (known weak point):** While the face-aligned `conduction_ibm` ladder matches body-fitted `IsothermalWall` to $10^{-8}$, shifting the immersed wall off the cell face by $0.25\,\Delta y$ (`conduction_ibm_offset`) makes the heat flux only first-order accurate: $1.6\,\%$ error at $N_y=16$ and $0.8\,\%$ at $N_y=32$ today. Before `fccd87d9`, which repaired the heat flux of cold walls, it was second order ($1.6\times 10^{-4}$ at $N_y=16$ down to $2.55\times 10^{-6}$ at $N_y=128$). $N_y=64$ and $128$ were not repeated, and curved walls were not measured. On curved hypersonic bodies (cylinders, spheres) where wall normals are oblique to Cartesian faces, staircase heat-flux error is substantially harder to control and requires explicit grid-convergence proof (Gnoffo & White 2004).
3. **Leading-edge singularity & residual finite-domain/first-order offset:** On the flat plate ($x \in [0, L]$), $q_w \propto x^{-1/2}$ is singular at $(0, 0)$. Adding the $0.25\,L$ upstream symmetry buffer ($x \in [-0.25, 0]$, `Symmetry` on `YLo` and `SubsonicInflow` on `XLo`) removed the positive leading-edge pressure-gradient bias that previously pushed $\mathrm{L2}(C_f)$ up to $5.35\%$ (signed mean $+5.11\%$), bringing $\mathrm{L2}(C_f)$ down to $2.15\%$–$2.29\%$ across `L1`–`L4` (signed mean $-2.14\%$ on converged `L4`). A residual $\sim -2.1\%$ signed offset in $C_f$ and $\sim -1.4\%$ in $\mathrm{Nu}_x$ remains on `L3`/`L4` from first-order HLLC inviscid dissipation and finite domain height ($H_y = 0.16$).
4. **No radiative equilibrium:** Walls are fixed-temperature Dirichlet boundaries ($T_w = \text{const}$), with no surface radiation balance ($q_{\text{conv}} = \varepsilon \sigma T_w^4$) and no conjugate solid conduction.

---

## 5. What Still Remains Before Fay–Riddell Stagnation Heating Is Reachable (FOLLOWUP)

This PR deliberately stops at constant-property isothermal walls and flat-plate heat transfer. Reaching **Fay–Riddell (1958) stagnation-point heating** on a blunt body requires the following follow-up rungs (none of which belong in this PR):

1. **MUSCL-on-stretched-mesh damping** to tighten the residual $\sim -2.1\%$ $C_f$ / $\sim -1.4\%$ $\mathrm{Nu}_x$ first-order HLLC offset on the flat-plate ladder.
2. **Axisymmetric $(r, z)$ viscous + conductive operator** in `cfd_solver` (stagnation-point heating on a hemisphere/sphere-cone is 2-D axisymmetric, avoiding 100× 3-D mesh cost).
3. **Curved-body isothermal IBM heat-flux validation** on a hypersonic cylinder (Kitamura et al. 2010, perfect-gas Mach 6–8 cylinder with $\mathrm{Re}_{\text{cell}} \lesssim 3$, Klopfer & Yee criterion) to quantify and close the staircase IB heat-flux error on non-body-fitted curved grids before touching high enthalpy.
4. **Variable-property transport and real-gas / reacting-air thermodynamics** (Sutherland $\mu(T)$ + $k(T)$ first for cold-wall perfect-gas Fay–Riddell limit, then equilibrium/finite-rate dissociated air with species diffusion / Lewis number for full Fay–Riddell Eq. 63).
5. **Radiative-equilibrium wall BC** ($q_{\text{conv}} = \varepsilon \sigma T_w^4$) and **conjugate solid-conduction coupling** to a downstream material-response solver.
