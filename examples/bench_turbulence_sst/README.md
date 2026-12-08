# `bench_turbulence_sst` — Menter $k$–$\omega$ SST RANS Verification & Validation

**Evidence tier: Reference-code Verification (NASA TMR 2DZP) + Experimental / Theoretical Validation (2-D Planar Mixing Layer) + Analytical MMS.**

This benchmark verifies and validates the generic RANS turbulence plugin crate `cfd_turbulence` (`SstPlugin`) coupled to `cfd_solver` / `cfd_steady` via the opt-in `cfd_state::EddyViscosity` seam:

1. **Exact model definition & variants (`cfd_turbulence::SstVariant`):**
   - **`SstVariant::SstVm` (default)** — Menter (1994, *AIAA J.* 32(8):1598–1605) with Menter (1992, NASA TM 103975) vorticity production $P = \mu_t \Omega^2$ and Menter (1993, AIAA 93-2906) $k$-production limiter $\tilde{P}_k = \min(P, 20\beta^*\rho\omega k)$, matching the exact NASA Turbulence Modeling Resource (TMR) `SST-Vm` specification (`https://tmbwg.github.io/turbmodels/sst.html`) used for the published `flatplate_sst.html` CFL3D and FUN3D solutions. Constants: $\sigma_{k1}=0.85, \sigma_{k2}=1.0, \sigma_{\omega 1}=0.5, \sigma_{\omega 2}=0.856, \beta_1=0.075, \beta_2=0.0828, \beta^*=0.09, \kappa=0.41, a_1=0.31, \gamma_1 = \beta_1/\beta^* - \sigma_{\omega 1}\kappa^2/\sqrt{\beta^*} = 0.55316667, \gamma_2 = \beta_2/\beta^* - \sigma_{\omega 2}\kappa^2/\sqrt{\beta^*} = 0.44035467$, $CD_{k\omega}$ floor $10^{-20}$, $\mathrm{Pr}=0.72$, $\mathrm{Pr}_t=0.90$.
   - **`SstVariant::Sst2003m`** — Menter, Kuntz & Langtry (2003, *THMT-4*, pp. 625–632) strain-rate variant ($\mu_t = \rho a_1 k / \max(a_1\omega, S F_2)$, $P = \mu_t S^2$, $10\beta^*\rho\omega k$ limiter in both $k$ and $\omega$, $CD_{k\omega}$ floor $10^{-10}$, $\gamma_1 = 5/9$, $\gamma_2 = 0.44$).
2. **Near-wall treatments (`cfd_turbulence::WallTreatment`):**
   - **`IntegrateToWall` (default, $y^+ \sim 1$):** $k_w = 0$, $\omega_w = 60\nu_w / (\beta_1 d_1^2)$, $\mu_{t,w} = 0$ (Menter 1994 Eq. A12; NASA TMR).
   - **`WallFunction` (automatic $y^+$-insensitive):** Spalding (1961) single-formula law of the wall ($\kappa = 0.41, B = 5.0$) solved by Newton iteration for $u_\tau, \tau_w, \mu_{\text{eff},w} = \mu_1 y^+/u^+$, combined with Menter & Esch (2001) $\omega_1 = \sqrt{\omega_{\text{vis}}^2 + \omega_{\text{log}}^2}$ blending.
3. **Compressible extensions (`cfd_turbulence::CompressibleExtensions`):** **off by default** (`dilatation_dissipation = false`, `isotropic_normal_stress = false`).
4. **Laminar default unchanged bit-for-bit:** When `SstPlugin` is not added to the `App`, `EddyViscosity` is never registered and `cfd_solver` / `cfd_steady` execute their untouched laminar code paths (gated in `cfd_turbulence::tests::laminar_default_is_bit_for_bit_unchanged`).

## How to run

```bash
python3 examples/bench_turbulence_sst/sweep.py --plan
python3 examples/bench_turbulence_sst/sweep.py --build
python3 examples/bench_turbulence_sst/sweep.py --run
uv run --with matplotlib python3 examples/bench_turbulence_sst/sweep.py --plot
```

---

## 1. Results & PASS/FAIL Ledger

**Overall: 15 PASS, 0 FAIL, 0 WITHHELD.**

All pass bands were declared in [`sweep.py`](sweep.py) and committed before running the solver; no band was relaxed.

### Summary by case

| Case | Description | Grids / Mode | Host (`aarch64-macos`) | Headline Result |
|---|---|---|---|---|
| **Case 1 (`mms`)** | MMS spatial convergence of coupled SST diffusion + production + destruction + cross-diffusion + stiff positivity stress test ($\omega_0 = 10^{10}$) | $N_y \in \{16, 32, 64, 128\}$ | `mini-2` (`Elizabeths-Mac-Mini-2`) | $p_k = 1.9986$, $p_\omega = 1.9986$ (band $\ge 1.90$), `positivity_ok = true` |
| **Case 2a (`flatplate_L1..L3`)** | NASA TMR 2DZP flat plate ($M=0.2, Re/L=5\times 10^6, L=2, T_\infty=300\text{ K}$, Sutherland, adiabatic wall $x\in[0,2]$, upstream symmetry $x\in[-0.333, 0]$), exact nested TMR grids | `35x25`, `69x49`, `137x97` (`SST-Vm`) + `69x49` (`SST-2003m`) | `mini-1`, `mini-2` | Monotone convergence $C_f(0.97)$ err: $8.90\% \to 2.91\% \to \mathbf{0.66\%}$ (band $\le 5\%$); $C_D$ err $\mathbf{0.62\%}$ (band $\le 6\%$); $C_f(x)$ L2 err $\mathbf{0.81\%}$ (band $\le 6\%$); `SST-2003m` vs `SST-Vm` $0.45\%$ |
| **Case 2b (`flatplate_wf`)** | Same NASA TMR 2DZP flow on a coarse wall-function grid ($y^+_1 \approx 36$) with `WallFunction` vs coarse `IntegrateToWall` negative control | `68x32` ($y^+_1 = 36.25$) | `mini-2` | `wf_on`: $C_f(0.97)$ err $\mathbf{1.47\%}$ (band $\le 12\%$), $C_D$ err $0.38\%$; `wf_off` control: $32.78\%$ error |
| **Case 3 (`mixing_layer_L1..L3`)** | 2-D planar turbulent free shear layer (Delville 1994 / Pope §5.4.2 conditions: $U_1=41.54, U_2=22.40\text{ m/s}, \lambda=0.2993$, $d=\infty \implies F_1=F_2=0$); run instead of ASJ because cylindrical SST transport/production/diffusion is not yet coupled to `cfd_axisym` | `48x40`, `96x80`, `144x120` | `mini-2` | Grid-converged $C_\omega = \frac{1}{\lambda}\frac{d\delta_\omega}{dx} = \mathbf{0.1568}$ on all 3 grids (band $[0.13, 0.21]$); self-similar profile collapse L2 $= \mathbf{0.0033}$ (band $\le 0.05$) |

### Detailed per-run table

| Run ID | Mesh | Stop | Steps | Wall [s] | Host | Key measured values |
|---|---|---|---:|---:|---|---|
| `mms` | $N_y=16\dots 128$ | `complete` | — | 0.01 | `mini-2` (`Elizabeths-Mac-Mini-2`) | $p_k = 1.9986$, $p_\omega = 1.9986$, `positivity_ok = true` |
| `flatplate_L1_sst_vm` | $34\times 24$ (TMR `35x25`) | `complete` | 88,001 | 177.6 | `mini-2` (`Elizabeths-Mac-Mini-2`) | $C_f(0.97) = 2.4513\times 10^{-3}$ ($-8.90\%$), $C_D = 2.5932\times 10^{-3}$, $y^+_1 = 0.725$ |
| `flatplate_L2_sst_vm` | $68\times 48$ (TMR `69x49`) | `complete` | 28,001 | 347.1 | `mini-1` (`Elizabeths-Mac-Mini`) | $C_f(0.97) = 2.6123\times 10^{-3}$ ($-2.91\%$; between FUN3D $2.6095$ & CFL3D $2.6262$), $C_D = 2.7652\times 10^{-3}$, $y^+_1 = 0.362$ |
| `flatplate_L2_sst_2003m` | $68\times 48$ (TMR `69x49`) | `complete` | 28,001 | 345.4 | `mini-2` (`Elizabeths-Mac-Mini-2`) | $C_f(0.97) = 2.6006\times 10^{-3}$ ($0.45\%$ vs `SST-Vm`), $C_D = 2.7533\times 10^{-3}$, $y^+_1 = 0.362$ |
| `flatplate_L3_sst_vm` | $136\times 96$ (TMR `137x97`) | `complete` | 40,001 | 1922.5 | `mini-2` (`Elizabeths-Mac-Mini-2`) | $C_f(0.97) = 2.6729\times 10^{-3}$ ($-0.66\%$ vs finest, $+0.30\%$ vs CFL3D `137x97`), $C_D = 2.8312\times 10^{-3}$ ($-0.62\%$), $C_f$ L2 $= 0.81\%$, $y^+_1 = 0.182$ |
| `flatplate_wf_on` | $68\times 32$ (wall-func) | `complete` | 51,001 | 283.1 | `mini-2` (`Elizabeths-Mac-Mini-2`) | $C_f(0.97) = 2.6513\times 10^{-3}$ ($-1.47\%$), $C_D = 2.8380\times 10^{-3}$ ($-0.38\%$), $y^+_1 = 36.25$ |
| `flatplate_wf_off` | $68\times 32$ (control) | `complete` | 37,001 | 194.6 | `mini-2` (`Elizabeths-Mac-Mini-2`) | $C_f(0.97) = 1.8088\times 10^{-3}$ ($-32.78\%$ error), $y^+_1 = 30.05$ |
| `mixing_layer_L1` | $48\times 40$ | `wall_cap` | 70,440 | 300.0 | `mini-2` (`Elizabeths-Mac-Mini-2`) | $d\delta_\omega/dx = 0.04695$, $C_\omega = 0.1568$, `last_ddw_rel = 5.1e-4` |
| `mixing_layer_L2` | $96\times 80$ | `wall_cap` | 43,135 | 900.0 | `mini-2` (`Elizabeths-Mac-Mini-2`) | $d\delta_\omega/dx = 0.04694$, $C_\omega = 0.1568$ |
| `mixing_layer_L3` | $144\times 120$ | `wall_cap` | 27,545 | 1500.0 | `mini-2` (`Elizabeths-Mac-Mini-2`) | $d\delta_\omega/dx = 0.04694$, $C_\omega = 0.1568$, self-sim L2 $= 0.0033$ |

---

## 2. Figures

![NASA TMR 2DZP Flat Plate: Cf(x), grid convergence at x=0.97008, and law of the wall u+(y+)](plots/flatplate_tmr_sst.png)

![2-D Planar Turbulent Mixing Layer growth, self-similar collapse, and MMS 2nd-order convergence](plots/mixing_layer_and_mms.png)

---

## 3. Primary References & Committed Reference Data

All NASA TMR reference files and nested flat-plate grid edge coordinates are committed verbatim in [`reference/`](reference/):

1. **Menter, F. R. (1994)**, "Two-Equation Eddy-Viscosity Turbulence Models for Engineering Applications," *AIAA Journal* **32**(8):1598–1605. DOI: `10.2514/3.12149`.
2. **Menter, F. R. (1992)**, "Improved Two-Equation $k$-$\omega$ Turbulence Models for Aerodynamic Flows," *NASA TM 103975*.
3. **Menter, F. R., Kuntz, M., and Langtry, R. (2003)**, "Ten Years of Industrial Experience with the SST Turbulence Model," *Turbulence, Heat and Mass Transfer 4*, pp. 625–632.
4. **NASA Langley Turbulence Modeling Resource (TMR)**, `https://tmbwg.github.io/turbmodels/sst.html` and `flatplate_sst.html` (CFL3D & FUN3D `SST-Vm` finest `545x385` reference: $C_f(0.970084) = 0.0026907$, $C_D = 0.0028487$).
5. **Spalding, D. B. (1961)**, "A Single Formula for the Law of the Wall," *J. Appl. Mech.* **28**(3):455–458; **Menter, F. R., and Esch, T. (2001)**, *COBEM 2001* (automatic wall function).
6. **Pope, S. B. (2000)**, *Turbulent Flows*, Cambridge University Press, §5.4.2; **Brown, G. L., and Roshko, A. (1974)**, *J. Fluid Mech.* **64**:775–816; **Delville, J. (1994)** / NASA TMR `2DML` (incompressible planar mixing-layer spreading rate $C_\omega \in [0.14, 0.20]$).

---

## 4. Honest Weaknesses & Scope Boundaries

1. **Axisymmetric Subsonic Jet (ASJ) not run:** While `cfd_axisym` (inviscid $r$–$z$ Euler) and `cfd_solver::axisym_viscous` (laminar axisymmetric viscous/conductive operator) are now merged on `main`, `cfd_turbulence` does not yet implement axisymmetric cylindrical SST transport, cylindrical turbulent diffusion $\frac{1}{r}\partial_r(r \mu_{\text{eff}} \partial_r \phi)$, or axisymmetric strain/vorticity invariants ($v_r/r$ terms) coupled to `AxisymmetricMesh`. Per the goal specification, the free-shear validation was therefore conducted on the **2-D planar turbulent mixing layer** ($d = \infty$, outer SST / $k$–$\varepsilon$ mode). Coupling `cfd_turbulence` to `cfd_axisym` and adding NASA TMR ASJ (`jetsubsonic_val.html`) is a follow-up goal.
2. **Mixing-layer runs hit `wall_cap` rather than strict `rel_tol = 1e-6`:** Although `C_omega = 0.1568` is grid-converged to 4 significant digits across `L1`–`L3` and `L3` self-similar collapse is `0.0033`, the low-Mach ($M \approx 0.12$) explicit acoustic CFL on the mixing layer left `stop_reason = wall_cap` (with `last_ddw_rel ~ 5e-4` on `L1`). Low-Mach preconditioning or implicit pseudo-time stepping would drive the residual to $10^{-10}$ rapidly.
3. **Finer TMR grids (`273x193`, `545x385`) not run:** On the explicit solver, `L3 (137x97)` took 32 min on `mini-2` and already reached $0.66\%$ of the `545x385` reference; `273x193` (~4× cells, ~2× smaller wall spacing) would exceed the per-goal wall budget without implicit line relaxation.
4. **Wall-function thermal law:** `WallTreatment::WallFunction` injects $\mu_{\text{eff},w}$ via the ghost cell so wall shear $\tau_w$ is exact and adiabatic walls have $q_w = 0$. For *isothermal* high-Mach turbulent walls at $y^+ \gg 1$, a dedicated Kader (1981) / Jayatilleke thermal wall function should be added before relying on coarse-grid turbulent heat flux.
5. **Compressible extensions untested against hypersonic SWBLI:** `CompressibleExtensions` (`dilatation_dissipation`, `isotropic_normal_stress`) are implemented and unit-tested, and kept **off by default** as specified; validation against Mach 5 turbulent SWBLI (Schülein 2006 / NASA TMR) is a follow-up goal.
6. **Note on Mac mini host failure during sweep:** `mini-1` hit `No space left on device (os error 28)` mid-sweep (after completing `flatplate_L2_sst_vm`), so `mixing_layer_L1..L3` were run on `mini-2`.

---

## 5. Opt-in Pope (1978) Round-Jet Correction Verification (`round-jet`)

`cfd_turbulence` includes an opt-in Pope (1978) vortex-stretching round-jet correction (`SstConfig::pope_round_jet`, **disabled by default** so all wall-bounded NASA TMR benchmarks above remain bitwise unchanged). It evaluates the compressible-invariant vortex-stretching parameter $\chi = W_{ij} W_{jk} \hat{S}_{ki} / (\beta^* \omega)^3$ with $\hat{S}_{ki} = S_{ki} - \frac{1}{2}(\nabla \cdot \mathbf{u})\delta_{ki}$ (identically zero in any 2-D planar shear flow) and applies Pope's (1978, $C_{\varepsilon 3} = 0.79$) $\beta_2$ reduction $\beta_{2,\text{eff}} = \mathrm{clamp}(\beta_2 - \beta^* C_{\varepsilon 3}\chi,\; 0.5\beta_2,\; 1.5\beta_2)$ on the outer ($1 - F_1$) SST branch.

A 3-D quarter-domain subsonic free round-jet verification check (`bench_turbulence_sst round-jet`, $M_e = 0.30$, $Re_D \approx 1.33 \times 10^5$, $x \in [0, 12D]$, $y, z \in [0, 4D]$, $d = \infty \implies F_1 = F_2 = 0$) was run on the Mac mini fleet (`aarch64-macos`) at two grid levels (`L1`: `48x18x18`, `L2`: `60x24x24`):

| Run | Mesh | `pope_round_jet` | Steps | Wall [s] | Host | $u_c(8D)/U_e$ | $u_c(10D)/U_e$ | $S = dr_{1/2}/dx$ ($6\text{--}10D$) |
|---|---|---|---:|---:|---|---:|---:|---:|
| `round_jet_pope_off_L1` | `48x18x18` | `false` | 7,250 | 362.5 | `Elizabeths-Mac-Mini-2` | `0.6966` | `0.5458` | `0.1035` |
| `round_jet_pope_on_L1` | `48x18x18` | `true` | 7,000 | 245.3 | `Elizabeths-Mac-Mini` | `0.8072` | `0.6637` | `0.0618` |
| `round_jet_pope_off_L2` | `60x24x24` | `false` | 8,750 | 629.1 | `Elizabeths-Mac-Mini` | `0.7029` | `0.5491` | `0.1054` |
| `round_jet_pope_on_L2` | `60x24x24` | `true` | 7,250 | 487.7 | `Elizabeths-Mac-Mini` | `0.8231` | `0.6727` | `0.0614` |

**Findings:** Standard SST (`pope_round_jet = false`) exhibits the expected round-jet over-spreading ($u_c(8D)/U_e = 0.697\text{--}0.703$, below the empirical $0.72\text{--}0.77$ band of Wygnanski & Fiedler 1969 / Hussein et al. 1994 / Pope 2000; far-field $S(8\text{--}12D) \approx 0.107$ vs empirical $0.094\text{--}0.096$). Enabling exact untuned Pope (1978) $C_{\varepsilon 3} = 0.79$ eliminates over-spreading and raises $u_c(8D)/U_e$ by $+0.11\text{--}0.12$ (to $0.807\text{--}0.823$, slightly over-correcting relative to $0.72\text{--}0.77$ because Menter SST's outer branch uses $\sigma_{\omega 2} = 0.856$ rather than standard $k$–$\varepsilon$'s $\sigma_\varepsilon = 1.30$). Raw JSON records are committed in `out/round_jet_pope_{off,on}_L{1,2}.json`.
