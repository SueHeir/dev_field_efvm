# `bench_sutherland_couette` — Variable-Property Sutherland Viscosity & Thermal Conductivity Verification

**Evidence tier: Analytical** (exact semi-analytic Crocco–Busemann + Sutherland quadrature solution to $< 10^{-14}$).

This benchmark verifies the variable-property transport path added to `cfd_eos` (`SutherlandParams`, `ViscosityLaw`, `TransportModel`, allocation-free SoA `TransportModel::eval_soa`) and `cfd_solver` (allocation-free SoA `ViscousScratch` + `assemble_viscous_soa`, wired into `viscous_system`, `SolverPlugin`, `cfl_system`, and `cfl_generic_system` with zero dynamic dispatch while preserving all existing constant-property and legacy `(Res<Viscosity>, Res<Prandtl>)` defaults).

All wall shear stresses $\tau_w$ and heat fluxes $q_{\text{lo}}, q_{\text{hi}}$ are read directly from the solver's own SoA `ViscousScratch` + `viscous_face_flux`, never a post-hoc finite difference.

## How to run

```bash
python3 examples/bench_sutherland_couette/sweep.py --plan
python3 examples/bench_sutherland_couette/sweep.py --build   # release build on macos-arm64-a and macos-arm64-b
python3 examples/bench_sutherland_couette/sweep.py --run     # parallel sweep via mac-run (or --run --local via qsub fallback)
python3 examples/bench_sutherland_couette/sweep.py --gate    # evaluate all 16 pre-declared gates
uv run --with matplotlib python3 examples/bench_sutherland_couette/sweep.py --plot
```

> **Run again on 2026-12-27** on `x86_64-linux` with the solver of `82005844`. All 16 gates pass with unchanged bands. The only gate value that moved is the energy balance `G12`, from 3.692e-12 to 6.031e-12.
>
> **The solver did not cause this.** Nine of the ten files recorded on 2026-12-07 were made with a stricter stopping tolerance than the benchmark had when it was committed: a residual drop of 1e-10 instead of 1e-9. With 1e-10 today's code gives all nine old files again, bit for bit. Those runs therefore stopped about 10 % later than the committed benchmark does. The tenth file, conduction on 128 cells, was made with 1e-9 and is bit-identical now. All ten now come from the benchmark as it is committed; no setting was changed.

---

## 1. Results & Pre-Declared Gate Ledger

**Overall: 16 PASS, 0 FAIL of 16 pre-declared gates.** All pass bands were declared in [`sweep.py`](sweep.py) before running the solver and were never relaxed.

| Gate | Verdict | Measured | Pre-declared Pass Band |
|---|---|---|---|
| `G1_cond_complete` | **PASS** | `complete,complete,complete,complete` | all complete |
| `G2_cond_q_ny16` | **PASS** | `2.380e-03` | `<= 1.0e-02` |
| `G3_cond_q_ny128` | **PASS** | `3.657e-05` | `<= 5.0e-04` |
| `G4_cond_flux_balance` | **PASS** | `5.527e-10` | `<= 1.0e-07` |
| `G5_cond_l2_t_ny128` | **PASS** | `2.690e-05` | `<= 5.0e-04` |
| `G6_cond_order_t` | **PASS** | `2.006` | `>= 1.85` |
| `G7_couette_complete` | **PASS** | `complete,complete,complete,complete` | all complete |
| `G8_couette_sign_reversal` | **PASS** | `q_lo=-62213.7, q_hi=4888.4` | `q_lo < 0 and q_hi > 0` at all levels |
| `G9_couette_tau_ny128` | **PASS** | `4.083e-05` | `<= 1.0e-03` |
| `G10_couette_q_lo_ny128` | **PASS** | `6.238e-05` | `<= 1.0e-03` |
| `G11_couette_q_hi_ny128` | **PASS** | `2.335e-04` | `<= 5.0e-03` |
| `G12_couette_energy_balance` | **PASS** | `6.031e-12` | `<= 1.0e-06` |
| `G13_couette_order_u` | **PASS** | `2.017` | `>= 1.85` |
| `G14_couette_order_t` | **PASS** | `2.010` | `>= 1.85` |
| `G15_white_sutherland_override` | **PASS** | `tau_err=1.582e-04, q_lo_err=2.411e-04` | `<= 2.0e-03` |
| `G16_negative_control_const_mu` | **PASS** | `tau_err=45.4%, q_lo_err=45.4%` | `>= 40%` (rejects constant $\mu$) |

### Per-Run Table (`x86_64-linux`, release, on a busy machine)

| Run ID | Mesh | Stop | Steps | Wall [s] | $L_2(u)/U$ | $L_2(T)/\Delta T$ | $\tau_{\text{err}}$ | $q_{\text{lo,err}}$ | $q_{\text{hi,err}}$ | Balance |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `suth_conduction_ny16` | $1\times 16$ | `complete` | 28,000 | 1.6 | — | `1.743e-03` | — | `2.380e-03` | `2.380e-03` | `2.164e-10` |
| `suth_conduction_ny32` | $1\times 32$ | `complete` | 89,500 | 8.8 | — | `4.317e-04` | — | `5.875e-04` | `5.875e-04` | `4.742e-10` |
| `suth_conduction_ny64` | $1\times 64$ | `complete` | 320,000 | 56.6 | — | `1.077e-04` | — | `1.464e-04` | `1.464e-04` | `6.024e-10` |
| `suth_conduction_ny128` | $1\times 128$ | `complete` | 1,218,000 | 426.6 | — | `2.690e-05` | — | `3.657e-05` | `3.657e-05` | `5.527e-10` |
| `suth_couette_ny16` | $1\times 16$ | `complete` | 53,000 | 3.0 | `2.220e-03` | `5.902e-03` | `2.740e-03` | `4.149e-03` | `1.520e-02` | `4.431e-12` |
| `suth_couette_ny32` | $1\times 32$ | `complete` | 145,000 | 14.1 | `5.400e-04` | `1.451e-03` | `6.609e-04` | `1.007e-03` | `3.751e-03` | `7.775e-13` |
| `suth_couette_ny64` | $1\times 64$ | `complete` | 454,500 | 81.4 | `1.340e-04` | `3.611e-04` | `1.637e-04` | `2.500e-04` | `9.348e-04` | `1.717e-12` |
| `suth_couette_ny128` | $1\times 128$ | `complete` | 1,583,500 | 553.0 | `3.345e-05` | `9.018e-05` | `4.083e-05` | `6.238e-05` | `2.335e-04` | `6.031e-12` |
| `suth_couette_white_ny64` | $1\times 64$ | `complete` | 462,500 | 85.8 | `1.286e-04` | `3.458e-04` | `1.582e-04` | `2.411e-04` | `9.996e-04` | `2.666e-12` |
| `const_couette_control_ny64` | $1\times 64$ | `complete` | 471,000 | 64.9 | `5.327e-02` | `6.681e-02` | `4.536e-01` | `4.536e-01` | `4.536e-01` | `4.917e-12` |

---

## 2. Figures

![Variable-property Sutherland conduction, heated Couette profiles, negative control, and O(h^2) convergence](plots/sutherland_conduction_and_couette.png)

---

## 3. Primary Analytic References

1. **Sutherland's law:** Frank M. White, *Viscous Fluid Flow*, 3rd ed. (McGraw-Hill, 2006), Table 1-2 (`SutherlandParams::AIR_WHITE`: $\mu_0 = 1.716\times 10^{-5}\text{ Pa}\cdot\text{s}$, $T_0 = 273.15\text{ K}$, $S = 110.4\text{ K}$), alongside `cfd_eos::SutherlandParams::AIR` ($\mu_{\text{ref}} = 1.827\times 10^{-5}\text{ Pa}\cdot\text{s}$, $T_{\text{ref}} = 291.15\text{ K}$, $S = 120.0\text{ K}$, matching `cfd_eos::sutherland_viscosity` bit-for-bit).
2. **Variable-property 1-D conduction ($U = 0$, $T_0 = 300\text{ K}$, $T_1 = 1200\text{ K}$, $p_0 = 648.11\text{ Pa}$, $H = 1\text{ mm}$):**
   $$q = -\frac{1}{H}\int_{T_0}^{T_1} k(T)\, dT, \qquad \frac{y(T)}{H} = \frac{\int_{T_0}^{T} k(\tilde{T})\, d\tilde{T}}{\int_{T_0}^{T_1} k(\tilde{T})\, d\tilde{T}}.$$
3. **Variable-property compressible Couette flow with viscous heating (White §3-2.1 & §7-2; Schlichting & Gersten, *Boundary-Layer Theory*, 8th ed., Ch. 6):** For arbitrary $\mu(T)$ with $k(T) = \mu(T) c_p / \mathrm{Pr}$ and constant $c_p, \mathrm{Pr}$, the Crocco–Busemann integral holds exactly:
   $$T(u) = T_0 + (T_1 - T_0)\frac{u}{U} + \frac{\mathrm{Pr}\, U^2}{2 c_p}\frac{u}{U}\left(1 - \frac{u}{U}\right), \qquad \tau_w = \frac{1}{H}\int_0^U \mu(T(\tilde{u}))\, d\tilde{u},$$
   $$\frac{y(u)}{H} = \frac{\int_0^u \mu(T(\tilde{u}))\, d\tilde{u}}{\int_0^U \mu(T(\tilde{u}))\, d\tilde{u}}, \qquad q_{\text{lo}} = -\tau_w\left[\frac{c_p(T_1 - T_0)}{\mathrm{Pr}\, U} + \frac{U}{2}\right], \qquad q_{\text{hi}} = -\tau_w\left[\frac{c_p(T_1 - T_0)}{\mathrm{Pr}\, U} - \frac{U}{2}\right].$$
   At $T_0 = 300\text{ K}$, $T_1 = 900\text{ K}$, $U = 1400\text{ m/s}$, $\mathrm{Pr} = 0.72$, we have $\mathrm{Br}_{\text{eff}} = 2.341 > 2$, producing an interior temperature maximum above $T_1$, heat-flux sign reversal ($q_{\text{lo}} < 0, q_{\text{hi}} > 0$), and $> 2.3\times$ variation in $\mu(T)$ and $k(T)$ across the channel.

---

## 4. Honest Weaknesses

1. **1-D channel geometry, body-fitted isothermal walls only:** This benchmark verifies variable-property $\mu(T)$ and $k(T)$ on uniform Cartesian 1-D channels with body-fitted `IsothermalWall` BCs. It does not exercise 2-D boundary-layer growth (flat plate), curved-body IBM staircase heat flux (`bench_wieting_cylinder`), or axisymmetric stagnation heating (Fay–Riddell).
2. **Calorically perfect $c_p$ and constant $\mathrm{Pr}$:** Temperature-dependent $c_p(T)$ (thermally perfect air), vibrational excitation, and dissociation are outside scope here; $k(T) = \mu(T) c_p / \mathrm{Pr}$ varies strictly in proportion to $\mu(T)$.
3. **One platform:** all runs are from `x86_64-linux`; `aarch64` is not covered.
