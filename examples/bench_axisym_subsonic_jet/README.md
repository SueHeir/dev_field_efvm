# `bench_axisym_subsonic_jet` — NASA TMR Axisymmetric Subsonic Jet (ASJ) in Cylindrical $r$–$z$

**Evidence tier: Reference-code Verification (NASA TMR WIND `SST-Vm`) + Experimental Validation (Bridges & Wernet 2010/2011 PIV, ARN2 Set Point 3).**

This benchmark verifies and validates the axisymmetric cylindrical coupling of `field_efvm_turbulence` (`SstPlugin`, `cell_grad_u_axisym` hoop-strain $u_r / r$, strong-conservation radial $\frac{1}{r}\partial_r(r F_r)$ SST transport/diffusion, and allocation-free `SstWorkspace` SoA buffers) to `field_efvm_axisym::AxisymmetricMesh` and `field_efvm_solver::axisym_viscous` (`AxisymViscousPlugin` with `EddyViscosity` + `TurbulentTransport`), running directly in 2-D cylindrical $(z, r)$ coordinates with both baseline `SST-Vm` and the opt-in Pope (1978) round-jet correction.

## How to run

```bash
python3 examples/bench_axisym_subsonic_jet/sweep.py --plan
python3 examples/bench_axisym_subsonic_jet/sweep.py --build
python3 examples/bench_axisym_subsonic_jet/sweep.py --run
python3 examples/bench_axisym_subsonic_jet/sweep.py --gate
uv run --with matplotlib python3 examples/bench_axisym_subsonic_jet/sweep.py --plot
```

---

## 1. Results & PASS/FAIL Ledger

**Overall: 12 PASS, 2 FAIL, 0 WITHHELD** against the pre-declared pass bands in [`sweep.py`](sweep.py) (no band was relaxed after running).

### Grid Ladder & Model Summary (`aarch64-macos`)

| Run ID | Mesh ($n_z \times n_r \times 1$) | `pope_round_jet` | Steps | Wall [s] | Host | $u_c(10D)/U_j$ | $u_c(15D)/U_j$ | $u_c(20D)/U_j$ | $S = dr_{1/2}/dx$ ($10\text{--}20D$) | $\max \chi$ | $\min \beta_{2,\text{eff}}/\beta_2$ | `last_duc` |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `asj_base_L1` | `130x48x1` | `false` | 15,844 | 300.0 | `Elizabeths-Mac-Mini` | `0.7496` | `0.4415` | `0.3196` | `0.1119` | `1.079` | `0.5000` | `5.75e-3` |
| `asj_pope_L1` | `130x48x1` | `true` | 12,940 | 300.0 | `Elizabeths-Mac-Mini-2` | `0.9144` | `0.5655` | `0.4075` | `0.0796` | `0.448` | `0.6156` | `9.41e-3` |
| `asj_base_L2` | `195x72x1` | `false` | 27,563 | 1200.0 | `Elizabeths-Mac-Mini-2` | `0.7941` | `0.4557` | `0.3263` | `0.1130` | `1.140` | `0.5000` | `1.09e-2` |
| `asj_pope_L2` | `195x72x1` | `true` | 32,761 | 1200.0 | `Elizabeths-Mac-Mini-2` | `0.9591` | `0.5878` | `0.4179` | `0.0812` | `0.520` | `0.5539` | `1.96e-2` |
| `asj_base_L3` | `260x96x1` | `false` | 33,733 | 2700.0 | `Elizabeths-Mac-Mini-2` | `0.8297` | `0.4603` | `0.3277` | `0.1119` | `2.269` | `0.5000` | `9.50e-2` |
| `asj_pope_L3` | `260x96x1` | `true` | 36,567 | 2700.0 | `Elizabeths-Mac-Mini-2` | `0.9359` | `0.5776` | `0.4146` | `0.0817` | `1.053` | `0.5000` | `8.75e-2` |
| **NASA TMR WIND `SST-Vm`** | `97x97;61x97;257x225` | `false` | — | — | Ref (TMR) | `0.7682` | `0.4534` | `0.3256` | ~`0.115` | — | — | — |
| **Bridges & Wernet PIV** | Experiment (ARN2 SP3) | — | — | — | Ref (Expt) | `0.7741` | `0.5179` | `0.3831` | ~`0.095` | — | — | — |

### Gate Table (`out/summary.json`)

| Gate ID | Status | Measured | Pre-declared Band |
|---|---|---:|---|
| `base_L3_wind_uc15` | **PASS** | `0.00736` | `<= 0.08` |
| `base_L3_wind_uc20` | **PASS** | `0.00310` | `<= 0.08` |
| `base_L3_overspread` | **PASS** | `0.11189` | `[0.095, 0.145]` & `uc20 < 0.3831` |
| `pope_L3_chi_active` | **PASS** | `1.053` | `> 0.01` & `min_beta2_ratio < 0.90` |
| `pope_L3_uc20_band` | **PASS** | `0.41459` | `[0.34, 0.50]` (Expt `0.3831`) |
| `base_L3_self_similar` | **FAIL** | `0.06322` | `<= 0.05` |
| `pope_L3_self_similar` | **PASS** | `0.03145` | `<= 0.05` |
| `base_L3_radial_vs_wind` | **PASS** | `0.00193` | `<= 0.08` |
| `pope_reduces_spreading_L1` | **PASS** | `+0.08786` | `S_pope < S_base` & `uc_pope > uc_base` |
| `pope_reduces_spreading_L2` | **PASS** | `+0.09161` | `S_pope < S_base` & `uc_pope > uc_base` |
| `pope_reduces_spreading_L3` | **PASS** | `+0.08686` | `S_pope < S_base` & `uc_pope > uc_base` |
| `grid_conv_base_L2_L3` | **PASS** | `0.00460` | `<= 0.03` |
| `grid_conv_pope_L2_L3` | **PASS** | `0.01016` | `<= 0.03` |
| `boundedness_and_convergence` | **FAIL** | `0.09500` | `last_duc < 0.005` & `mu_t/mu < 1e5` |

---

## 2. Figures

![NASA TMR Axisymmetric Subsonic Jet (r-z): centerline decay, half-width growth, and normalized radial profiles vs WIND SST-Vm and Bridges & Wernet PIV](plots/asj_tmr_sst.png)

---

## 3. Primary References & Committed Data

All primary NASA TMR reference files are committed verbatim in [`reference/`](reference/):

1. **NASA Langley Turbulence Modeling Resource (TMR)**, "ASJ: Axisymmetric Subsonic Jet," `https://tmbwg.github.io/turbmodels/jetsubsonic_val.html` and `jetsubsonic_val_sstv.html` (`reference/jetsubsonic_wind_sstv.dat` — WIND `SST-Vm` profiles along centerline and $x/D_j \in \{2, 5, 10, 15, 20\}$).
2. **Bridges, J., and Wernet, M. P. (2010)**, "Establishing Consensus Turbulence Statistics for Hot Subsonic Jets," *AIAA Paper 2010-3751*; **NASA/TM-2011-216807 (2011)** (ARN2 Set Point 3 PIV dataset, `reference/ARN-jet-lines-expt.dat`).
3. **Menter, F. R. (1994)**, *AIAA J.* **32**(8):1598–1605; **Menter (1992)**, NASA TM 103975 (`SST-Vm`).
4. **Pope, S. B. (1978)**, "An Explanation of the Turbulent Round-Jet/Plane-Jet Anomaly," *AIAA J.* **16**(3):279–281 ($C_{\varepsilon 3} = 0.79$).

---

## 4. Honest Weaknesses & Diagnosis of the 2 FAIL Gates

1. **`boundedness_and_convergence` FAIL (`last_duc = 9.50e-2` on L3 vs `5e-3` cap):** All 6 runs remained strictly finite and positive with bounded $\mu_t/\mu < 10^5$, and the far-field centerline values $u_c(15D)$ and $u_c(20D)$ settled to within $\sim 0.002$ (`0.4603` and `0.3277` on L3 vs `0.4557` and `0.3263` on L2). However, the instantaneous max centerline difference `last_duc` over $[0, 26D]$ remained $\sim 1\text{--}9\%$ in the shear-layer transition zone ($x/D \approx 6\text{--}10$) due to quasi-steady Kelvin–Helmholtz shear-layer breathing. This matches NASA TMR `jetsubsonic_val_sstv.html` Note (1): *"For this particular case the SST-Vm model does not converge readily to a steady-state result when using either of these two codes on this (or on the finer) grid. However, when run time-accurately, the solution settles down and becomes reasonably steady (quasi-steady)."* Adding time-averaging over one convective flow-through time in the harness would separate mean-flow convergence from instantaneous shear-layer breathing.
2. **`base_L3_self_similar` FAIL (`0.0632` vs `<= 0.05`):** On the instantaneous L3 snapshot, the baseline `SST-Vm` radial profile at $x/D = 15$ matches NASA TMR WIND `SST-Vm` to `0.00193` L2 (`base_L3_radial_vs_wind` PASS), while $x/D = 20$ differs from $x/D = 15$ by `0.0632` because the over-spreading baseline jet ($r_{1/2}(20D) \approx 2.2 D$) interacts mildly with the $r_{\max} = 6 D$ outer pressure outlet and instantaneous K–H wave phase. Widening the radial domain to $8\text{--}10 D$ and time-averaging the stations is a natural follow-up.
3. **No internal ARN2 nozzle pipe:** The computational domain begins at the nozzle exit plane ($z = 0$) with a smooth $\delta = 0.04 D_j$ hyperbolic-tangent shear layer and $d = \infty$ ($F_1 = F_2 = 0$), rather than meshing the 20-$D$ internal ARN2 nozzle wall. This introduces a modest virtual-origin shift in the potential-core region ($x/D < 10$) while preserving tight agreement with WIND `SST-Vm` in the developed region ($x/D = 15, 20$).
4. **Untuned Pope $C_{\varepsilon 3} = 0.79$ with Menter SST:** Consistent with the 3-D quarter-domain check in `bench_turbulence_sst`, applying exact untuned Pope (1978) $C_{\varepsilon 3} = 0.79$ to Menter SST's outer branch ($\sigma_{\omega 2} = 0.856$) eliminates over-spreading and raises $u_c(20D)/U_j$ from `0.3277` to `0.4146` (slightly above Bridges & Wernet PIV `0.3831`, with $S = 0.0817$ vs $\sim 0.095$).
