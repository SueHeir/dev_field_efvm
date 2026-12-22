# `bench_radiative_eq_wall` — Radiative-Equilibrium Wall BC & Ghost-Cell IBM Verification Gate

**Evidence tier: Analytical.**

This benchmark verifies the radiative-equilibrium wall boundary condition ($q_{\text{conv}} = \varepsilon \sigma (T_w^4 - T_{\text{amb}}^4)$) across both body-fitted and immersed-boundary paths:

1. **`cfd_boundary::RadiativeEquilibriumWall`** — solves $(k / \Delta n_w)(T_i - T_w) = \varepsilon \sigma (T_w^4 - T_{\text{amb}}^4)$ at each boundary face via damped Newton iteration (`cfd_eos::solve_radiative_equilibrium_temperature`), using the mesh's exact wall-normal distance $\Delta n_w$ and local fluid conductivity $k$ supplied by `cfd_boundary::boundary_system`, then mirrors the ghost cell across $T_w$ at zero normal pressure gradient ($T_g = \max(2 T_w - T_i, 0.1 T_w)$, $u_g = 2 u_w - u_i$, $p_g = p_i$, $\rho_g = \rho_i T_i / T_g$).
2. **`cfd_ibm::RadiativeEquilibriumGhostCellIbmPlugin`** (and `cfd_state::SolidWallThermal::RadiativeEquilibrium { emissivity, t_ambient }`, wired into `cfd_ibm::apply_ibm_ghost_bc` and `cfd_solver::viscous_neighbour_thermal`) — applies the same damped Newton solve at every IBM ghost cell using the image-point distance $\Delta n_w = \frac{1}{2}\|\mathbf{x}_{\text{img}} - \mathbf{x}_c\|$, preserving existing `SolidWallThermal::Adiabatic` runs bit-for-bit.

All wall heat fluxes reported here are extracted directly through `cfd_solver::viscous_cell_states_pr` + `cfd_solver::viscous_face_flux` (and `cfd_ibm::compute_wall_heat_flux` for the IBM arm) — never a post-hoc finite difference. The analytical reference $T_w^*$ is computed independently by pure bracketed bisection in both `main.rs` and `sweep.py` (never sharing code with the solver's damped Newton routine).

## How to run

```bash
python3 examples/bench_radiative_eq_wall/sweep.py --plan              # print 20-case matrix & pre-declared pass bands
python3 examples/bench_radiative_eq_wall/sweep.py --build             # release build on mini-1 and mini-2 (or --local)
python3 examples/bench_radiative_eq_wall/sweep.py --run               # run 20 cases in parallel on Macs (or --local via qsub)
uv run --with matplotlib python3 examples/bench_radiative_eq_wall/sweep.py --plot  # gate + regenerate plots
```

> **Host provenance:** All builds, unit tests, clippy/rustdoc checks, and the full 20-case verification sweep were executed across both Mac minis (`Elizabeths-Mac-Mini` / `mini-1` and `Elizabeths-Mac-Mini-2` / `mini-2`, `aarch64-macos`) via `mac-run`, and the exact host/architecture and wall time are recorded in every committed JSON below.

---

## 1. Results & PASS/FAIL Ledger

**Overall: 69 PASS, 0 FAIL, 0 WITHHELD** across all 16 gated cases (plus 4 diagnostic non-body-fitted offset IBM cases, all `stop=complete`).

All pass bands below were declared in `sweep.py` **before** running the solver and were never relaxed:
- `|T_w / T_w_exact - 1| <= 1e-5` (radiating walls)
- `max(|q_lo / q_exact - 1|, |q_hi / q_exact - 1|) <= 1e-5`
- `|q_conv / (eps * sigma * (T_w^4 - T_amb^4)) - 1| <= 1e-5`
- `max |T(y) - T_exact(y)| / T_hot <= 1e-5`
- `|q_ibm_staircase / q_solver - 1| <= 1e-10` (IBM arm)
- Adiabatic limit ($\varepsilon = 0$): `|T_w - T_hot| / T_hot <= 1e-6`, `|q_lo| <= 1e-3 W/m²`

### Summary by case group

| Group | Description | Levels / Parameters | Host (`arch`) | Gate tally | Headline result |
|---|---|---|---|---|---|
| **Case 1a** (`bc_ny*`) | Body-fitted `RadiativeEquilibriumWall` ($\varepsilon=0.85, T_{\text{hot}}=2000\text{ K}, T_{\text{amb}}=0\text{ K}, \mathrm{Bi}_{\text{rad}}=1.3625$) | $N_y \in \{8, 16, 32, 64\}$ | `Elizabeths-Mac-Mini`, `Elizabeths-Mac-Mini-2` (`aarch64-macos`) | **16 PASS, 0 FAIL** | $|T_w/T_w^*-1| = 7.53\times 10^{-10} \dots 1.04\times 10^{-8}$, balance $1.18\times 10^{-12} \dots 1.36\times 10^{-11}$ |
| **Case 1b** (`ibm_ny*`) | Face-aligned `RadiativeEquilibriumGhostCellIbmPlugin` (same parameters) | $N_y \in \{8, 16, 32, 64\}$ | `Elizabeths-Mac-Mini`, `Elizabeths-Mac-Mini-2` (`aarch64-macos`) | **20 PASS, 0 FAIL** | Matches body-fitted BC to every printed digit; `compute_wall_heat_flux` vs solver $= 0.000$ |
| **Case 2a** (`bc_eps*`) | Emissivity regime sweep at $N_y = 16$ (adiabatic $\to$ blackbody) | $\varepsilon \in \{0.0, 0.05, 0.25, 0.85, 1.0\}$ | `Elizabeths-Mac-Mini`, `Elizabeths-Mac-Mini-2` (`aarch64-macos`) | **16 PASS, 0 FAIL** | Strictly monotone $T_w = 2000.0 \to 1875.9 \to 1638.8 \to 1380.8 \to 1344.8\text{ K}$; $\varepsilon=0$ gives $|q|=7.68\times 10^{-7}\text{ W/m}^2$ |
| **Case 2b** (`ibm_eps*`) | IBM adiabatic ($\varepsilon=0$) & blackbody ($\varepsilon=1$) limits at $N_y = 16$ | $\varepsilon \in \{0.0, 1.0\}$ | `Elizabeths-Mac-Mini`, `Elizabeths-Mac-Mini-2` (`aarch64-macos`) | **8 PASS, 0 FAIL** | Matches body-fitted BC; $|T_w/T_w^*-1| = 3.71\times 10^{-9}, 1.70\times 10^{-9}$ |
| **Case 2c** (`*_amb500`) | Finite radiative sink ($T_{\text{amb}} = 500\text{ K}, \varepsilon = 0.85$) on BC and IBM | $N_y = 16$ | `Elizabeths-Mac-Mini`, `Elizabeths-Mac-Mini-2` (`aarch64-macos`) | **9 PASS, 0 FAIL** | $T_w = 1384.644\text{ K}$ ($|T_w/T_w^*-1| = 1.74\times 10^{-9}$), balance $2.71\times 10^{-12}$ |
| **Case 3** (`ibm_offset_ny*`) | Non-body-fitted offset IBM wall ($y_w = 0.25\,\Delta y$, diagnostic) | $N_y \in \{8, 16, 32, 64\}$ | `Elizabeths-Mac-Mini`, `Elizabeths-Mac-Mini-2` (`aarch64-macos`) | *diagnostic (4/4 complete)* | $|T_w/T_w^*-1| = 1.58\times 10^{-3} \to 1.89\times 10^{-4}$ ($O(h)$, staircase offset error) |

---

## 2. Figures

![1-D steady conduction-radiation profiles and mesh-refinement verification across BC, aligned IBM, and offset IBM](plots/conduction_radiation_ladder.png)

![Equilibrium wall temperature and heat flux vs surface emissivity against the exact quartic solution](plots/emissivity_regime_sweep.png)

---

## 3. Analytic Reference

For a quiescent calorically perfect ideal gas ($\gamma = 1.4, R = 287.058\text{ J/(kg}\cdot\text{K)}$, $\mu = 0.2\text{ Pa}\cdot\text{s}$, $\mathrm{Pr} = 0.71$, $k = \mu c_p / \mathrm{Pr} = 283.01493\text{ W/(m}\cdot\text{K)}$) in a 1-D channel $y \in [0, H]$ ($H = 1\text{ m}$) with upper isothermal wall $T(H) = T_{\text{hot}} = 2000\text{ K}$ and lower radiative-equilibrium wall at $y = 0$:

$$T(y) = T_w^* + (T_{\text{hot}} - T_w^*)\frac{y}{H}, \qquad q_{\text{conv}}^* = k\frac{T_{\text{hot}} - T_w^*}{H} = \varepsilon \sigma \left((T_w^*)^4 - T_{\text{amb}}^4\right),$$

with the 2019 SI exact CODATA Stefan–Boltzmann constant $\sigma = 5.670374419 \times 10^{-8}\text{ W/(m}^2\cdot\text{K}^4)$. At $\varepsilon = 0.85, T_{\text{amb}} = 0\text{ K}$, the unique positive root is $T_w^* = 1380.84415347\text{ K}$ and $q^* = 175230.3483\text{ W/m}^2$.

---

## 4. Honest Weaknesses

1. **Constant-property gas in the verification gate:** The analytical 1-D conduction–radiation gate uses constant $\mu$ and constant $\mathrm{Pr} = 0.71$ ($k = \text{const}$). With `Viscosity::Sutherland`, `boundary_system` and `apply_ibm_ghost_bc` currently evaluate $k$ at the adjacent fluid / image-point temperature $T_i$, which is first-order in $\Delta n_w$ for strongly varying $k(T)$ across a steep thermal boundary layer.
2. **Staircase error on non-body-fitted IBM walls:** While face-aligned `RadiativeEquilibriumGhostCellIbmPlugin` matches body-fitted `RadiativeEquilibriumWall` to $< 1.1\times 10^{-8}$, shifting the immersed wall off the cell face by $0.25\,\Delta y$ (`ibm_offset_ny*`) introduces an $O(h)$ error ($1.58\times 10^{-3}$ at $N_y = 8$ down to $1.89\times 10^{-4}$ at $N_y = 64$, with $q_{\text{ibm}}$ error $3.57\times 10^{-3} \to 4.22\times 10^{-4}$). Curved hypersonic bodies (cylinders, spheres) with oblique normals will inherit this staircase sensitivity and require explicit grid-convergence verification.
3. **No conjugate solid conduction or catalytic recombination:** This gate verifies pure radiative equilibrium ($q_{\text{conv}} = q_{\text{rad}}$, zero net heat conduction into the solid) in a quiescent 1-D perfect gas, without convective boundary-layer flow, surface catalysis, or coupling to a material-response solver.
