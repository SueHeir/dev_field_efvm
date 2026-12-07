# `bench_axisym_viscous_mms` — 2-D Axisymmetric $(r, z)$ Viscous & Heat-Conduction Operator Verification

**Evidence tier:** Closed-form analytic reference (code verification by manufactured solution + exact cylindrical Navier–Stokes & Fourier conduction solutions). The continuum reference in [`field.rs`](field.rs) never calls `cfd_solver` and is cross-checked unconditionally at runtime against 4th-order central finite differences (worst relative mismatch $1.63 \times 10^{-10}$, gated $\le 10^{-7}$).

**What it gates:** `cfd_solver::axisym_viscous` (`assemble_axisym_viscous_with_workspace`, `axisym_cell_contribution`, `axisym_radial_face_flux`, `axisym_axial_face_flux`, `axisym_hoop_source`, `AxisymViscousWorkspace`, `AxisymViscousPlugin`) — the 2-D axisymmetric $(r, z)$ viscous stress, hoop-stress source, viscous shear work, and Fourier heat-conduction operator with Sutherland $\mu(T)$ and $k(T) = \mu(T) c_p / \mathrm{Pr}$ ($\mathrm{Pr} = 0.72$), designed as the flow-coupling prerequisite for 2-D axisymmetric Fay–Riddell blunt-body stagnation heating.

**Verdict:** **PASS — 35 / 35 gates** (`0 FAIL`, `0 WITHHELD`), run on `Elizabeths-Mac-Mini` (`mini-1`, `aarch64-macos`, wall time `0.06 s`).

---

## 1. Continuum Formulation & Finite-Volume Discretisation

In cylindrical coordinates $(r, z, \theta)$ with $\partial/\partial\theta \equiv 0$, velocity $\mathbf{u} = (u_r, u_z, u_\theta)$, Sutherland dynamic viscosity $\mu(T)$, thermal conductivity $k(T) = \mu(T) c_p / \mathrm{Pr}$, and Stokes' hypothesis $\lambda = -\frac{2}{3}\mu$:

$$\nabla \cdot \mathbf{u} = \frac{\partial u_r}{\partial r} + \frac{u_r}{r} + \frac{\partial u_z}{\partial z}$$

$$\tau_{rr} = 2\mu\frac{\partial u_r}{\partial r} - \frac{2}{3}\mu(\nabla\cdot\mathbf{u}), \quad \tau_{zz} = 2\mu\frac{\partial u_z}{\partial z} - \frac{2}{3}\mu(\nabla\cdot\mathbf{u}), \quad \tau_{\theta\theta} = 2\mu\frac{u_r}{r} - \frac{2}{3}\mu(\nabla\cdot\mathbf{u})$$

$$\tau_{rz} = \mu\left(\frac{\partial u_r}{\partial z} + \frac{\partial u_z}{\partial r}\right), \quad \tau_{r\theta} = \mu\left(\frac{\partial u_\theta}{\partial r} - \frac{u_\theta}{r}\right), \quad \tau_{z\theta} = \mu\frac{\partial u_\theta}{\partial z}$$

$$R_{\rho u_r} = \frac{1}{r}\frac{\partial(r\tau_{rr})}{\partial r} + \frac{\partial \tau_{rz}}{\partial z} - \frac{\tau_{\theta\theta}}{r}, \quad R_{\rho u_z} = \frac{1}{r}\frac{\partial(r\tau_{rz})}{\partial r} + \frac{\partial \tau_{zz}}{\partial z}, \quad R_{\rho u_\theta} = \frac{1}{r}\frac{\partial(r\tau_{r\theta})}{\partial r} + \frac{\partial \tau_{z\theta}}{\partial z} + \frac{\tau_{r\theta}}{r}$$

$$R_{\rho E} = \frac{1}{r}\frac{\partial(r G_r)}{\partial r} + \frac{\partial G_z}{\partial z}, \qquad \mathbf{G} = \boldsymbol{\tau}\cdot\mathbf{u} - \mathbf{q}, \qquad \mathbf{q} = -k\nabla T.$$

### Finite-Volume & GPU-Ready Properties
- **Conservative cylindrical flux divergence:** Over cell $[r_-, r_+] \times [z_-, z_+]$ with $r_m = \frac{1}{2}(r_- + r_+)$ and volume per radian $V_{\text{cyl}} = r_m \Delta r \Delta z$, radial divergence is $(r_+ F_{r,+} - r_- F_{r,-})/(r_m \Delta r)$ using bit-identical shared face radii `face_r[ir]`. Axial momentum and total energy telescope conservatively to boundary fluxes to machine precision on both uniform and stretched meshes.
- **$r = 0$ axis regularity:** At the symmetry axis face $r_- = 0$, the area factor $r_- = 0$ vanishes identically, and `axisym_radial_face_flux` applies L'Hôpital's limit ($u_r/r \to \partial_r u_r$, $u_\theta/r \to \partial_r u_\theta$) so no `0/0` NaN can occur.
- **Allocation-free SoA layout:** `AxisymViscousWorkspace` holds contiguous `Vec<f64>` columns for every primitive, transport property, and gradient, plus cell-centric writes (zero floating-point atomics) for direct future CubeCL/GPU portability.

---

## 2. Declared Pass Bands & Gate Results (`N = 16, 32, 64, 128`)

Pre-declared pass bands (fixed before running):
- 4-level least-squares fitted order $p_{\text{fit}} \in [1.75, 2.25]$
- Finest-pair order ($N = 64 \to 128$) $p_{\text{pair}} \in [1.80, 2.20]$
- Strictly monotone error reduction across all 4 levels
- Exact analytical checks relative error $\le 10^{-11}$
- `field.rs` 4th-order finite-difference self-check $\le 10^{-7}$
- Stretched-mesh minimum spacing ratio $\ge 3.5$

### Non-Vacuity & Structural Checks
| Check | Result | Threshold | Verdict |
|---|---:|---:|:---:|
| `field.rs` 4th-order FD self-check | `1.63e-10` | `<= 1.0e-7` | **PASS** |
| Bitwise match `axisym_cell_contribution` vs `state.rhs` | `65,280 / 65,280` cells | exact bits | **PASS** |
| Allocation-free SoA workspace reuse | 0 reallocations | 0 | **PASS** |
| Stretched mesh min spacing ratio | `5.43` | `>= 3.50` | **PASS** |
| Negative control `neg-no-hoop` (drop $-\tau_{\theta\theta}/r$) | `p_fit = -0.027`, `rel = 0.571` | `p < 0.25 & rel > 0.05` | **PASS** |

### 4-Level MMS Convergence Ladder (Sutherland $\mu(T)$ and $k(T)$, $\mathrm{Pr} = 0.72$)
| Case | Quantity | $p_{\text{fit}}$ | $p_{\text{pair}}$ ($64\to 128$) | Finest Rel $L_2$ | Verdict |
|---|---|---:|---:|---:|:---:|
| `mms-annulus-uniform-sutherland` | `div_tau_r` | `1.987` | `1.996` | `3.08e-5` | **PASS** |
| `mms-annulus-uniform-sutherland` | `div_tau_z` | `1.982` | `1.993` | `4.20e-5` | **PASS** |
| `mms-annulus-uniform-sutherland` | `div_tau_theta` | `1.980` | `1.992` | `3.11e-5` | **PASS** |
| `mms-annulus-uniform-sutherland` | `work` | `1.997` | `2.001` | `6.83e-5` | **PASS** |
| `mms-annulus-uniform-sutherland` | `conduction` | `1.985` | `1.994` | `3.35e-5` | **PASS** |
| `mms-annulus-uniform-sutherland` | `energy` | `1.985` | `1.994` | `3.35e-5` | **PASS** |
| `mms-annulus-stretched-sutherland` | `div_tau_r` | `1.893` | `1.956` | `1.11e-4` | **PASS** |
| `mms-annulus-stretched-sutherland` | `div_tau_z` | `1.929` | `1.969` | `2.62e-4` | **PASS** |
| `mms-annulus-stretched-sutherland` | `div_tau_theta` | `1.919` | `1.973` | `1.58e-4` | **PASS** |
| `mms-annulus-stretched-sutherland` | `work` | `1.898` | `1.957` | `2.30e-4` | **PASS** |
| `mms-annulus-stretched-sutherland` | `conduction` | `1.973` | `1.995` | `1.95e-4` | **PASS** |
| `mms-annulus-stretched-sutherland` | `energy` | `1.973` | `1.995` | `1.95e-4` | **PASS** |
| `mms-axis-regular-sutherland` ($r \in [0, 1]$) | `div_tau_r` | `1.948` | `1.952` | `8.17e-5` | **PASS** |
| `mms-axis-regular-sutherland` ($r \in [0, 1]$) | `div_tau_z` | `2.041` | `2.018` | `7.10e-5` | **PASS** |
| `mms-axis-regular-sutherland` ($r \in [0, 1]$) | `div_tau_theta` | `1.928` | `1.921` | `8.42e-5` | **PASS** |
| `mms-axis-regular-sutherland` ($r \in [0, 1]$) | `work` | `2.047` | `2.021` | `8.70e-5` | **PASS** |
| `mms-axis-regular-sutherland` ($r \in [0, 1]$) | `conduction` | `2.036` | `2.016` | `4.81e-5` | **PASS** |
| `mms-axis-regular-sutherland` ($r \in [0, 1]$) | `energy` | `2.036` | `2.016` | `4.81e-5` | **PASS** |

![MMS 4-level convergence](plots/mms_convergence.png)

### Exact Cylindrical & $r = 0$ Axis-Regularity Checks
| Check | Metric | Value | Band / Threshold | Verdict |
|---|---|---:|---:|:---:|
| `hagen-poiseuille` momentum ($r \in [0, 0.5]$) | max rel err vs $-4\mu U_{\max}/R^2$ | `1.78e-16` | `<= 1.0e-11` | **PASS** |
| `hagen-poiseuille` viscous work | $p_{\text{fit}}$ / $p_{\text{pair}}$ | `2.000` / `2.000` | `[1.75, 2.25]` | **PASS** |
| `cylindrical-couette-axial` `div_tau_z` | $p_{\text{fit}}$ / $p_{\text{pair}}$ | `1.998` / `2.000` | `[1.75, 2.25]` | **PASS** |
| `cylindrical-couette-axial` `energy` (visc. heating) | $p_{\text{fit}}$ / $p_{\text{pair}}$ | `1.998` / `2.000` | `[1.75, 2.25]` | **PASS** |
| `cylindrical-couette-taylor` `div_tau_theta` | $p_{\text{fit}}$ / $p_{\text{pair}}$ | `1.995` / `1.999` | `[1.75, 2.25]` | **PASS** |
| `radial-conduction-const-k` `conduction` | $p_{\text{fit}}$ / $p_{\text{pair}}$ | `1.998` / `2.000` | `[1.75, 2.25]` | **PASS** |
| `radial-conduction-const-k` heat rate $Q' = 2\pi r q_r$ | $p_{\text{fit}}$ / $p_{\text{pair}}$ | `2.000` / `2.000` | `[1.75, 2.25]` | **PASS** |
| `radial-conduction-sutherland` (Kirchhoff exact) | $p_{\text{fit}}$ / $p_{\text{pair}}$ | `1.991` / `1.996` | `[1.75, 2.25]` | **PASS** |
| `axis-regularity-linear-strain-hoop-cancel` | max $|R_{\rho u_r}|$ incl. $r_m = \Delta r/2$ | `1.50e-13` | `<= 1.0e-11` | **PASS** |
| `axis-regularity-linear-strain-dissipation` | max rel err vs $\frac{4}{3}\mu(a-b)^2$ | `4.40e-14` | `<= 1.0e-11` | **PASS** |
| `axis-regularity-solid-body-rotation` | max $|R|$ incl. $r_m = \Delta r/2$ | `7.84e-13` | `<= 1.0e-11` | **PASS** |
| `axis-regularity-mms-adjacent-cell-bounded` | finest rel err at $r_m = \Delta r/2$ | `9.01e-5` | monotone & `< 0.05` | **PASS** |

![Exact cylindrical benchmarks](plots/exact_cylindrical.png)
![Order summary and negative control](plots/order_summary.png)

---

## 3. Honest Weaknesses & Scope Boundaries

1. **Operator-only verification (no time integration or inviscid coupling yet):** This harness evaluates the axisymmetric viscous + conductive operator directly on analytic states. Full coupled axisymmetric Euler + viscous time-marching (inviscid axisymmetric $1/r$ geometric source terms, symmetry-axis BC plugin, and axisymmetric IBM blunt-body Fay–Riddell stagnation heating) is a separate follow-up rung.
2. **Outer non-axis boundary layer excluded in 2-D MMS:** Just like `bench_mms_viscous_operator`, tangential derivatives at faces touching an outer ghost cell are one-sided because FIELD's halo exchanges axis-face slabs only (no corner ghosts). On the symmetry axis (`ir = 0`), `r_lo_f = 0` eliminates the axis face flux so `ir = 0` IS included in the gated norm.
3. **Structured separable meshes only:** `AxisymViscousWorkspace` relies on `StructuredMesh` axis-aligned stencils and does not yet support unstructured/octree AMR (`ForestMesh`).
4. **Serial execution only:** Multi-rank MPI halo invariance of tangential derivatives across subdomain seams shares the same known `O(h)` caveat documented in `cfd_solver::assemble_viscous`.

---

## 4. Reproducing

```bash
# Run on a Mac mini and pull results:
~/projects/fleet/bin/mac-run --pull examples/bench_axisym_viscous_mms/results \
    -- cargo run --release --bin bench_axisym_viscous_mms

# Independently verify CSV vs JSON and regenerate plots:
uv run --quiet --with matplotlib --with numpy python examples/bench_axisym_viscous_mms/sweep.py
```
