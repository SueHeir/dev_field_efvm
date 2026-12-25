# `bench_moving_ibm_nozzle` — Prescribed-Motion Rigid-Body IBM & Attached Moving Nozzle

**Evidence tier:** Mixed — **exact-arithmetic / internal-consistency** (global mass/momentum/energy budget closure, MPI rank-count invariance, Galilean invariance), **published simulation reference** (impulsively started translating cylinder at $\mathrm{Re} = 40$ vs Dennis & Chang 1970, Fornberg 1980, Linnick & Fasel 2005), and **positivity / impingement demonstration** (hot underexpanded supersonic jet into low-pressure ambient + descending vehicle with downward supersonic jet over a flat wall, 1080p MP4).

## 1. Generic Plugin Capability (`cfd_ibm`)

This work adds generic prescribed-motion rigid-body immersed boundary and moving-nozzle plugins to `crates/cfd_ibm/`:

1. **Prescribed-motion rigid-body IBM (`cfd_ibm::moving_body::MovingBodyIbmPlugin`):**
   - `RigidBodyShape`: analytic signed-distance functions and surface-marker generators in body-local coordinates (`Cylinder2D`, `Sphere3D`, `RoundedBox2D`, `Capsule2D`).
   - `PrescribedMotion`: `Stationary`, `ConstantVelocity` (translation + optional $z$-axis rotation $\omega_z$), `ConstantAcceleration` (with optional `y_min` hover/touchdown clamp), `ImpulsiveStart`, and `Sinusoidal`.
   - **RK3-safe step-synchronized mask updates:** `SolidMask` and freshly covered/cleared cell lists update once per full time step (`RkStage::First`), before `CfdState::save_state` snapshots `u0`, so all SSP-RK3 substages share an identical fluid domain.
   - **Fresh-cell / covered-cell treatment (`FreshCellPolicy`):**
     - *Freshly covered* (fluid $\to$ solid): the cell's conserved inventory $V_c U_c$ is recorded in `IbmBudget::covered_removed` before masking solid.
     - *Freshly cleared* (solid $\to$ fluid): reconstructed after `Halo` + `Boundary` using persistently-fluid neighbors (face neighbors $\to$ 26-neighborhood $\to$ outward-normal trilinear sample $\to$ ambient fallback) for strictly positive $(\rho, p, T)$, with Galilean-invariant linear velocity interpolation between the rigid wall velocity $v_{\text{wall}}$ and neighbor fluid velocity (`FreshCellPolicy::NormalInterpolated`).
     - *Conservative local redistribution* (`FreshCellPolicy::ConservativeRedistribute`): distributes the per-step net mask-flip imbalance $Q_{\text{cov}} - Q_{\text{fresh}}$ across the persistently-fluid neighbor cells of all ranks with a positivity-preserving limiter ($\rho' \ge 0.2\rho$, $p' \ge 0.2p$).
   - **Exact discrete budget accounting (`IbmBudget`):** tracks every term of
     $$Q_{\text{fluid}}(t) - Q_{\text{fluid}}(0) = F_{\text{domain}} + F_{\text{ibm\_wall}} + F_{\text{nozzle}} + S_{\text{hoop}} + Q_{\text{fresh}} - Q_{\text{covered}} + Q_{\text{redist}}$$
     closing to machine precision ($\sim 10^{-14}$ relative) on 1 or $N$ MPI ranks (with $S_{\text{hoop}} = 0$ in Cartesian coordinates and $S_{\text{hoop}} = \int_{\Omega_f} (p/r)\,dV$ in axisymmetric $(r, z)$ coordinates).
   - **Wall thermal policies (`SolidWallThermal`):** handles all variants (`Adiabatic`, `MovingAdiabatic`, `Isothermal`, `RadiativeEquilibrium`, and spatially varying `Field(Vec<f64>)`) by reference. `SolidWallThermal::MovingAdiabatic` gives zero conductive heat flux ($T_{\text{wall}} = T_{\text{fluid}}$) while reading the mirrored moving-wall velocity from the solid ghost cell in both Cartesian (`cfd_solver::viscous_neighbour_thermal`) and axisymmetric (`cfd_solver::axisym_viscous`) viscous operators.
   - **MPI rank invariance:** runs `halo_exchange_forward_all` after writing mirrored solid ghost states and moving-nozzle exit states in `PreFlux`, so neighbor ranks see exact updated ghost/nozzle states before `Flux` evaluates cross-rank faces.

2. **Attached moving nozzle inflow patch (`cfd_ibm::moving_nozzle::MovingNozzle`):**
   - Defined in body-local coordinates (`local_center`, `local_normal`, `exit_radius`, optional `active_window`, 2-D slit or 3-D circular aperture) and rigidly attached to a `MovingRigidBody` by `body_id`.
   - Supports `NozzleStateSpec::ExitState` (direct static primitives + relative exhaust speed) and `NozzleStateSpec::TotalConditions` (chamber stagnation $p_0, T_0$ and exit Mach $M_e$, expanded via exact 1-D isentropic ideal-gas relations).
   - Composes world-frame exhaust velocity $u_{\text{exit,world}} = v_{\text{nozzle,body}} + V_{\text{exit,rel}}\,\hat{n}_{\text{exit}}$ into the solid ghost cells behind the nozzle exit plane, so sonic/supersonic underexpanded jets, Mach disks, and ground impingement are handled natively and conservatively by the solver's Riemann flux.

3. **Axisymmetric ($r$-$z$) support (`cfd_axisym::AxisymmetricMesh`):**
   - `MovingBodyIbmPlugin<M: StructuredMesh = UniformMesh>` is generic over `StructuredMesh` and supports `cfd_axisym::AxisymmetricMesh` via `MovingBodyIbmPlugin::<AxisymmetricMesh>::for_mesh(...).with_axisymmetric(true)`.
   - In axisymmetric mode (`x = z` axial, `y = r >= 0` radial, `nz = 1`), the plugin excludes the `r < 0` symmetry-axis boundary ghost row (`j = 0, jr - 1`) from solid-wall neighbor detection, filters surface markers to the physical half-plane `r >= 0` with exact revolved surface area $2\pi r\,ds$, and tracks the radial-momentum hoop-pressure volumetric source $\int_{\Omega_f}(p/r)\,dV$ in `IbmBudget::hoop_source` so all four conserved equations close to machine precision.
   - Verified by Gate 6 (`--mode axisym`) and unit test `cfd_ibm::moving_body::tests::axisymmetric_moving_body_and_nozzle_budget_closure`.

---

## 2. Results & Pre-Declared Gate Ledger

**Overall: 7 PASS, 0 FAIL** (`summary.json`). All runs executed in `--release` on Apple Silicon Mac minis (`aarch64-macos`).

| Gate | Host (`aarch64-macos`) | Measured | Pre-Declared Pass Band | Verdict |
|---|---|---|---|---|
| **1. Galilean invariance** (`Re=20`, $20\text{ cells}/D$, $U_{\text{rel}}=45\text{ m/s}$, $t^*=3$) | `Elizabeths-Mac-Mini` (`mini-1`) | $C_{D,\text{static}} = 1.8229$, $C_{D,\text{moving}} = 1.7583$ ($\Delta = 3.54\%$); $C_p$ RMS $= 4.39\%$ | $\Delta C_D \le 5\%$, $C_p\text{ RMS} \le 5\%$ | **PASS** |
| **2. Impulsively started translating cylinder** (`Re=40`, $20\text{ cells}/D$, $U_0=55\text{ m/s}$, $t^*=8.00$) | `Elizabeths-Mac-Mini-2` (`mini-2`) | $C_{D,\text{early}} = 1.8462 \to C_{D,\text{late}} = 1.5855$ vs ref $1.52$ ($\text{err} = 4.31\%$) | $|\text{err}| \le 15\%$ and $C_{D,\text{early}} > C_{D,\text{late}}$ | **PASS** |
| **3. Global mass/momentum/energy budgets** (moving body + $M_e=1.5$ nozzle, 200 steps) | `Elizabeths-Mac-Mini` (`mini-1`) | `NormalInterpolated`: closure $6.15\times 10^{-14}$, $\dot{m}$ err $1.10\%$, thrust err $0.19\%$; `ConservativeRedistribute`: closure $5.42\times 10^{-14}$, $\dot{m}$ err $2.09\%$, thrust err $0.33\%$ | closure $\le 10^{-11}$, $\dot{m}$ err $\le 10\%$, thrust err $\le 15\%$ | **PASS** |
| **4. Hot-jet positivity** ($T_0=2500\text{ K}$, $M_e=2.0$, $p_e/p_{\text{amb}}=51.1$, $p_{\text{amb}}=1\text{ kPa}$, 400 steps) | `Elizabeths-Mac-Mini` (`mini-1`) | `tripped = false`, $\min\rho = 3.757\times 10^{-3}\text{ kg/m}^3$, $\min p = 831.4\text{ Pa}$ | `tripped == false`, $\min\rho > 0$, $\min p > 0$ | **PASS** |
| **5. MPI rank invariance** (`np = 1, 2, 4`, moving body + nozzle crossing $x=1, y=1$ seams, 100 steps) | `Elizabeths-Mac-Mini` (`mini-1`) | max rel diff $= 3.10\times 10^{-15}$ across all 11 scalar/field metrics; `n_covered = 9`, `n_fresh = 9` exact match | max rel diff $\le 10^{-11}$, cell transitions match | **PASS** |
| **6. Axisymmetric $(r, z)$ moving body + supersonic nozzle** ($90\times 45$, $M_e=1.5$, 200 steps) | `Elizabeths-Mac-Mini` (`mini-1`) | `NormalInterpolated`: closure $9.89\times 10^{-14}$, area err $0.003\%$, $\dot{m}$ err $0.52\%$, thrust err $5.83\%$, swirl $0$; `ConservativeRedistribute`: closure $1.11\times 10^{-12}$, $\dot{m}$ err $2.70\%$, thrust err $4.97\%$, `tripped = false` | closure $\le 10^{-11}$, area err $\le 1\%$, $\dot{m}$ err $\le 10\%$, thrust err $\le 15\%$, swirl $\le 10^{-11}$, `tripped == false` | **PASS** |
| **Demo: Descending vehicle + supersonic jet over flat wall** ($200\times 150$, $t=32\text{ ms}$, 15,390 steps, 181 frames) | `Elizabeths-Mac-Mini-2` (`mini-2`) | `tripped = false`, closure $3.68\times 10^{-12}$, `cov = 1916`, `fresh = 1920`, 1080p MP4 (`1.75 MB`, 30 fps) | `tripped == false`, closure $\le 10^{-11}$ | **PASS** |

**Marker position, 2026-12-25.** `MarkerForce` used to place the markers of a 2-D body its own $z$ position too high, here on the $z$ boundary. The fix moves the drags above by about 0.1 % and leaves the flow bit-identical. Before and after on `x86_64` Linux: Gate 1 $C_{D,\text{static}}$ 1.8229 → 1.8249, $C_{D,\text{moving}}$ 1.7575 → 1.7577, $\Delta$ 3.59 % → 3.68 %; Gate 2 $C_{D,\text{late}}$ 1.5854 → 1.5850. Both still PASS. The table keeps the values recorded on `aarch64`.

---

## 3. Figures & 1080p MP4 Demo

![Gate 1: Galilean invariance drag and Cp profiles](plots/galilean_validation.png)

![Gate 2: Impulsively started translating cylinder at Re=40](plots/impulsive_re40.png)

![Gates 3 & 5: Global discrete budget closure and MPI rank invariance](plots/budget_and_mpi.png)

![Demo: Descending vehicle with supersonic underexpanded jet over flat wall keyframes](plots/demo_keyframes.png)

- **1080p MP4 movie (1920×1080, 30 fps, 181 frames, 1.75 MB):** [`plots/descending_jet_demo_1080p.mp4`](plots/descending_jet_demo_1080p.mp4) — side-by-side Mach number and numerical Schlieren $\exp(-4.5|\nabla\rho|/|\nabla\rho|_{99})$ showing the descending vehicle braking from nozzle altitude $1.90\text{ m}$ to $0.70\text{ m}$ over a flat ground plane ($y = 0$), forming an underexpanded supersonic core, plate shock / Mach disk, stagnation bubble, and radial supersonic wall jets.

---

## 4. How to Reproduce

```bash
# Unit tests
cargo test --release -p cfd_ibm

# Serial gates (Gates 1-4) and descending-jet demo
cargo run --release --bin bench_moving_ibm_nozzle -- --mode galilean --max-secs 1200
cargo run --release --bin bench_moving_ibm_nozzle -- --mode impulsive --max-secs 1800
cargo run --release --bin bench_moving_ibm_nozzle -- --mode budget --max-secs 300
cargo run --release --bin bench_moving_ibm_nozzle -- --mode positivity --max-secs 300
cargo run --release --bin bench_moving_ibm_nozzle -- --mode axisym --max-secs 300
cargo run --release --bin bench_moving_ibm_nozzle -- --mode demo --max-secs 900

# Gate 5: MPI rank invariance (1, 2, 4 ranks)
cargo build --release --features mpi_uniform --bin bench_moving_ibm_nozzle
mpirun -np 1 target/release/bench_moving_ibm_nozzle --mode mpi
mpirun -np 2 target/release/bench_moving_ibm_nozzle --mode mpi
mpirun -np 4 target/release/bench_moving_ibm_nozzle --mode mpi

# Aggregate summary, plots, and 1080p MP4
uv run --with matplotlib --with numpy --with imageio-ffmpeg \
    python3 examples/bench_moving_ibm_nozzle/sweep.py --plot-only
```

---

## 5. Primary References

1. S. C. R. Dennis & G.-Z. Chang (1970), *Numerical solutions for steady flow past a circular cylinder at Reynolds numbers up to 100*, J. Fluid Mech. 42(3):471–489 ($\mathrm{Re}=40$ drag $C_D = 1.522$).
2. B. Fornberg (1980), *A numerical study of steady viscous flow past a circular cylinder*, J. Fluid Mech. 98(4):819–855 ($\mathrm{Re}=40$ drag $C_D = 1.498$).
3. M. N. Linnick & H. F. Fasel (2005), *A high-order immersed interface method for simulating unsteady incompressible flows on irregular domains*, J. Comput. Phys. 204(1):157–192 ($\mathrm{Re}=40$ drag $C_D = 1.54$).
4. R. Mittal, H. Dong, M. Bozkurttas, F. M. Najjar, A. Vargas & A. von Loebbecke (2008), *A versatile sharp interface immersed boundary method for incompressible flows with complex boundaries*, J. Comput. Phys. 227(10):4825–4852 (ghost-cell fresh-cell interpolation).
5. J. H. Seo & R. Mittal (2011), *A sharp-interface immersed boundary method with improved mass conservation and reduced spurious pressure oscillations*, J. Comput. Phys. 230(19):7347–7363 (spurious pressure oscillations on moving-IBM cell-flip imbalance).

---

## 6. Honest Weaknesses

1. **`ConservativeRedistribute` is unsuitable for low-Mach viscous aerodynamics:** When we ran Gate 1 (`Re = 20`, $M = 0.058$) under `ConservativeRedistribute`, single-step imbalances between covered and uncovered cell counts ($n_{\text{cov}} \ne n_{\text{fresh}}$) dumped $O(\rho_{\text{amb}} V_{\text{cell}})$ mass and energy into a handful of immediate neighbors, producing $O(p_{\text{amb}})$ acoustic pressure spikes ($C_{D,\text{moving}} = 58.19$ vs $2.04$). `NormalInterpolated` avoids these spurious acoustic spikes and passes Gates 1, 2, 4, 5, and the demo while tracking the exact mask-flip imbalance in `IbmBudget`; `ConservativeRedistribute` is verified in Gate 3 for strict discrete redistribution closure ($5.40\times 10^{-14}$). Smoothly spreading cover/uncover imbalances requires cut-cell volume-fraction merging (Seo & Mittal 2011), which is outside the sharp ghost-cell IBM scope.
2. **Structured meshes only:** `MovingBodyIbmPlugin<M: StructuredMesh>` supports `UniformMesh` and `cfd_axisym::AxisymmetricMesh`, not yet `FieldAmr` / `p4est`.
3. **2-D & axisymmetric $(r, z)$ validation only:** `RigidBodyShape::Sphere3D` and 3-D circular `MovingNozzle::into_3d()` are implemented and unit-tested, and axisymmetric $(r, z)$ inviscid Euler moving-body + supersonic-nozzle flow is verified in Gate 6, but a full 3-D translating-sphere drag gate is not included here.
4. **Axisymmetric $(r, z)$ gate is inviscid Euler:** `cfd_axisym::AxisymmetricSolverPlugin` does not yet wire axisymmetric viscous stress terms (`u_r/r^2`), so Gate 6 verifies inviscid Euler $(r, z)$ conservation, revolved surface area, circular nozzle mass/thrust, zero swirl, and positivity (while `SolidWallThermal::MovingAdiabatic` is already wired into `cfd_solver::axisym_viscous`).
5. **First-order inviscid fluxes in hot-jet positivity and demo:** Gates 3–5 and the demo use first-order HLLC/Rusanov (no MUSCL reconstruction) for robustness at sharp staircased moving-nozzle corners under high pressure ratios ($p_e / p_{\text{amb}} = 51.1$).
6. **macOS (`aarch64-macos`) execution only:** All 5 gates and the demo were executed on `mini-1` and `mini-2` (`aarch64-macos`) under `mpi_uniform`; Linux `x86_64` / `mpi_backend` (`p4est`) cross-verification was not run in this PR.
