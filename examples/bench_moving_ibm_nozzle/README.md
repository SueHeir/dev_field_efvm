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
   - Takes the exhaust velocity in the world frame, $u_{\text{exit,world}} = v_{\text{nozzle,body}} + V_{\text{exit,rel}}\,\hat{n}_{\text{exit}}$, and imposes the flux of that exit state on the part of each face that the exit covers. A subsonic exit takes the pressure outside. Underexpanded jets, Mach disks and ground impingement then follow from the solver.

3. **Axisymmetric ($r$-$z$) support (`cfd_axisym::AxisymmetricMesh`):**
   - `MovingBodyIbmPlugin<M: StructuredMesh = UniformMesh>` is generic over `StructuredMesh` and supports `cfd_axisym::AxisymmetricMesh` via `MovingBodyIbmPlugin::<AxisymmetricMesh>::for_mesh(...).with_axisymmetric(true)`.
   - In axisymmetric mode (`x = z` axial, `y = r >= 0` radial, `nz = 1`), the plugin excludes the `r < 0` symmetry-axis boundary ghost row (`j = 0, jr - 1`) from solid-wall neighbor detection, filters surface markers to the physical half-plane `r >= 0` with exact revolved surface area $2\pi r\,ds$, and tracks the radial-momentum hoop-pressure volumetric source $\int_{\Omega_f}(p/r)\,dV$ in `IbmBudget::hoop_source` so all four conserved equations close to machine precision.
   - Verified by Gate 6 (`--mode axisym`) and unit test `cfd_ibm::moving_body::tests::axisymmetric_moving_body_and_nozzle_budget_closure`.

---

## 2. Results & Pre-Declared Gate Ledger

**Overall: 7 PASS, 0 FAIL** (`summary.json`). All gates run in `--release` on `x86_64-linux`, 2026-12-26 and 27. Gates 1 and 2 have no nozzle and ran before the nozzle changes of 2026-12-27, which do not reach them.

| Gate | Measured | Pre-Declared Pass Band | Verdict |
|---|---|---|---|
| **1. Galilean invariance** (`Re=20`, $20\text{ cells}/D$, $U_{\text{rel}}=45\text{ m/s}$, $t^*=3$) | $C_{D,\text{static}} = 1.8249$, $C_{D,\text{moving}} = 1.7577$ ($\Delta = 3.68\%$); $C_p$ RMS $= 4.93\%$ | $\Delta C_D \le 5\%$, $C_p\text{ RMS} \le 5\%$ | **PASS** |
| **2. Impulsively started translating cylinder** (`Re=40`, $20\text{ cells}/D$, $U_0=55\text{ m/s}$, $t^*=8.00$) | $C_{D,\text{early}} = 1.8459 \to C_{D,\text{late}} = 1.5850$ vs ref $1.52$ ($\text{err} = 4.28\%$) | $|\text{err}| \le 15\%$ and $C_{D,\text{early}} > C_{D,\text{late}}$ | **PASS** |
| **3. Global mass/momentum/energy budgets** (moving body + $M_e=1.5$ nozzle, 200 steps) | `NormalInterpolated`: closure $5.68\times 10^{-14}$; `ConservativeRedistribute`: closure $5.82\times 10^{-14}$; both: $\dot{m}$, thrust and exit area exact to $10^{-6}$ or better | closure $\le 10^{-11}$, $\dot{m}$ err $\le 10\%$, thrust err $\le 15\%$, exit area err $\le 10^{-9}$; also $\dot{m}$ and thrust err $\le 10^{-6}$ | **PASS** |
| **4. Hot-jet positivity** ($T_0=2500\text{ K}$, $M_e=2.0$, $p_e/p_{\text{amb}}=51.1$, $p_{\text{amb}}=1\text{ kPa}$, 400 steps) | `tripped = false`, $\min\rho = 3.83\times 10^{-3}\text{ kg/m}^3$, $\min p = 831.4\text{ Pa}$ | `tripped == false`, $\min\rho > 0$, $\min p > 0$ | **PASS** |
| **5. MPI rank invariance** (`np = 1, 2, 4`, moving body + nozzle crossing $x=1, y=1$ seams, 100 steps) | max rel diff $= 4.06\times 10^{-15}$ across all 11 scalar/field metrics; `n_covered = 9`, `n_fresh = 9` exact match | max rel diff $\le 10^{-11}$, cell transitions match | **PASS** |
| **6. Axisymmetric $(r, z)$ moving body + supersonic nozzle** ($90\times 45$, $M_e=1.5$, 200 steps) | `NormalInterpolated`: closure $6.18\times 10^{-14}$; `ConservativeRedistribute`: closure $8.64\times 10^{-14}$; both: surface area err $0.003\%$, $\dot{m}$, thrust and exit area exact to $10^{-6}$ or better, swirl $0$, `tripped = false` | closure $\le 10^{-11}$, area err $\le 1\%$, $\dot{m}$ err $\le 10\%$, thrust err $\le 15\%$, exit area err $\le 10^{-9}$, swirl $\le 10^{-11}$, `tripped == false`; also $\dot{m}$ and thrust err $\le 10^{-6}$ | **PASS**, also on 2 and 3 times finer grids |
| **Demo: Descending vehicle + supersonic jet over flat wall** ($200\times 150$, $t=32\text{ ms}$, 15,475 steps) | `tripped = false`, closure $1.93\times 10^{-13}$, `cov = 1916`, `fresh = 1920`, 1080p MP4 | `tripped == false`, closure $\le 10^{-11}$ | **PASS** |

**Gate 1 is close to its limit and depends on the time step.** Its $C_p$ RMS is 4.93 % against 5 %; the 2026-12-07 record has 4.39 %. The difference comes from `88df96dd`, not from the platform. The time step is limited over all cells, solid ones included. That commit stopped giving a moving state to cells buried in a body on a mesh one cell thick, so the step became about 2.5 % longer (5478 steps instead of 5621). With the old condition put back, this platform gives 4.3873 % and 5621 steps again.

**Nozzle exit corrected, 2026-12-27.** Four faults of the solver are fixed. No limit changed.

- **Side faces blew.** On a curved body the exit steps from one cell layer to the next. The side faces of the nozzle cells also gave off gas, up to 5 % of the flow. They are wall now.
- **Part of the exit was wall.** Exit faces more than 1.5 cells behind the exit plane did not blow. The finer the grid, the more was lost.
- **A tilted nozzle lost flow.** Only faces within 60 degrees of the jet blew. On a tilted, stepped exit the other forward faces carry part of the flow, 22 % at a tilt of 29 degrees. Every forward face blows now. Tilts of 5, 15 and 29 degrees along one grid axis give flow and thrust within 1.4 % on a slit and on a sphere. Over 63 cases on a sphere, tilted by 2 to 75 degrees and some of them between two axes, the flow is 0.996 to 1.035 of the specified one, and seven are more than 2 % high. No gate here has a tilted nozzle.
- **The gas outside slowed the jet.** The exit state went through a Riemann problem with the gas outside, so the flow fell when that gas was above the exit pressure, and at the start of a run. Nothing outside can reach a supersonic exit. It now gets the flux of its own state. An exit at or below Mach 1 keeps its total pressure and temperature and takes the pressure outside, down to the pressure at which it chokes.

| Flow error, limit 10 % | Before | Now |
|---|---|---|
| Gate 3 | 1.50 %, 2.69 % | 0 |
| Gate 6, recorded grid | 2.67 %, 4.73 % | 0 |
| Gate 6, twice as fine (`--refine 2`) | 15.5 %, 16.1 %: fails | 0, closure 1.3e-13 |
| Gate 6, three times as fine (`--refine 3`) | 42.4 %, 43.1 %: fails | 0, closure 1.1e-13 |

The two values are for `NormalInterpolated` and `ConservativeRedistribute`. In gate 4 the lowest density moved from 3.897e-3 to 3.834e-03 kg/m³, because the jet now starts at full strength. The closure of gate 6 is smaller because its pressure source is summed with less rounding error.

**What gates 3 and 6 test now.** The solver imposes the exit flux; it does not predict it. An error of zero says that the exit has the right area, state and speed at every step, and nothing about the jet downstream. The limits of 10 and 15 % prove nothing by themselves any more: a nozzle that is 8 % short in everything would pass them. Beside them, both gates now require the exit area that the solver uses to be right to $10^{-9}$, and flow and thrust to $10^{-6}$. The proof that the gas receives this flux is in the tests `nozzle_on_sphere.rs` and `nozzle_outside_pressure.rs` of `crates/field_efvm_ibm/tests`.

**Correction to gates 3 and 6, 2026-12-26.** The 2026-12-07 record compared the nozzle flow with the wrong reference. The limits have not changed.

- **Wrong exit area.** The gates took their reference area from whole grid cells: a count of nozzle cells in gate 3, whole rings in gate 6. On these grids the exit is 4.8 cells wide and 4.2 rings deep. The solver of that date filled only whole cells and blew 17 % (gate 3) and 9 % (gate 6) less than specified. The reference was short by the same share, so both gates passed.
- **Failure from `f2707db0` on.** That commit weights partly covered faces, so the solver blows through the exact exit area. The gate 3 count then took 6 cells for 4.8 and reported 21 % error; gate 6 reported 14 %. No later run of either gate was recorded, and the record kept saying PASS.
- **Wrong speed in gate 6.** Its reference left out the 60 m/s of the body, although the flux is taken through fixed grid faces. Gate 3 had this right.
- **Now** both gates compare with the specified exit area and the exhaust speed relative to the grid. This reference is the flux through fixed grid faces, $\rho (v + w) A$ for a body moving at $w$ in the direction of the jet. It is not what the nozzle supplies, $\rho v A$. The difference is gas that the body covers as it advances, which the budget counts separately. The solver of 2026-12-07 fails them, with a flow error of 17.6 % and 15.0 %.
- **Independent check of gate 3's nozzle.** In a sealed box with the body at rest, the gas gains 99.5 % of the specified mass on this grid and 99.7 % on a grid twice as fine. With whole cells only it gains 83 % and 104 %.
- **Test:** `cargo test --example bench_moving_ibm_nozzle` checks that both gates fail a nozzle of whole cells and one with 15 % less exit area.

---

## 3. Figures & 1080p MP4 Demo

![Gate 1: Galilean invariance drag and Cp profiles](plots/galilean_validation.png)

![Gate 2: Impulsively started translating cylinder at Re=40](plots/impulsive_re40.png)

![Gates 3 & 5: Global discrete budget closure and MPI rank invariance](plots/budget_and_mpi.png)

![Demo: Descending vehicle with supersonic underexpanded jet over flat wall keyframes](plots/demo_keyframes.png)

- **1080p MP4 movie (1920×1080, 30 fps):** [`plots/descending_jet_demo_1080p.mp4`](plots/descending_jet_demo_1080p.mp4) — side-by-side Mach number and numerical Schlieren $\exp(-4.5|\nabla\rho|/|\nabla\rho|_{99})$ showing the descending vehicle braking from nozzle altitude $1.90\text{ m}$ to $0.70\text{ m}$ over a flat ground plane ($y = 0$), forming an underexpanded supersonic core, plate shock / Mach disk, stagnation bubble, and radial supersonic wall jets.

---

## 4. How to Reproduce

```bash
# Unit tests
cargo test --release -p field_efvm_ibm
cargo test --example bench_moving_ibm_nozzle

# Serial gates (Gates 1-4) and descending-jet demo
cargo run --release --example bench_moving_ibm_nozzle -- --mode galilean --max-secs 20000
cargo run --release --example bench_moving_ibm_nozzle -- --mode impulsive --max-secs 20000
cargo run --release --example bench_moving_ibm_nozzle -- --mode budget --max-secs 300
cargo run --release --example bench_moving_ibm_nozzle -- --mode positivity --max-secs 300
cargo run --release --example bench_moving_ibm_nozzle -- --mode axisym --max-secs 300
cargo run --release --example bench_moving_ibm_nozzle -- --mode demo --max-secs 20000

# Gate 5: MPI rank invariance (1, 2, 4 ranks)
cargo build --release --features mpi_uniform --example bench_moving_ibm_nozzle
mpirun -np 1 target/release/examples/bench_moving_ibm_nozzle --mode mpi
mpirun -np 2 target/release/examples/bench_moving_ibm_nozzle --mode mpi
mpirun -np 4 target/release/examples/bench_moving_ibm_nozzle --mode mpi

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
6. **Uniform mesh only:** the gates run on `x86_64-linux` with `mpi_uniform`; the `p4est` mesh is not covered.
7. **Viscous flow past a stepped exit:** the viscous terms still see the nozzle state on the side faces of nozzle cells. All nozzle cases here are inviscid.
8. **A supersonic exit is not valid against a much higher outside pressure.** It always blows at full strength. In a real nozzle a shock moves inside when the outside pressure exceeds that behind a normal shock in the exit, 4.5 times the exit pressure at Mach 2 and 2.5 times at Mach 1.5, and the flow separates before that. The solver warns when the pressure at the exit stays above this limit for more than ten times as long as the exhaust takes to cross the exit. The pressure peak at the start of a jet is usually shorter. In a narrow channel it can last longer and set off the warning although the gas outside was below the limit: this happened with that gas at 0.82 of the limit.
9. **A subsonic exit needs time to settle.** It follows the pressure of the gas next to it, which swings after the start. For a slit 0.4 m wide the flow came within 2 to 3 % of the isentropic value after 30 to 40 ms.
