# dev_field_efvm Validation Examples

Status of every top-level example and gate, decided from what the code actually checks. The declarative source of truth — references, bands, measured values and known weaknesses — is [`validation/manifest.toml`](../validation/manifest.toml); [`validation/run.sh`](../validation/run.sh) runs the set (`smoke` by default, `full` for the heavy, MPI and p4est gates).

Following DIRT's split: a **validation** compares against something this repo did not produce, a **verification** is a real gate but only against the code itself, and a **demo** compares against nothing and gates nothing.

## Validations

| case | evidence tier | mode | result |
|---|---|---|---|
| `crates/cfd_solver/tests/isentropic_vortex_convergence.rs` | analytical (Shu vortex) | smoke | PASS — fitted order 0.889, finest L1 1.467e-3 |
| `crates/cfd_solver/tests/isentropic_vortex_muscl_convergence.rs` | analytical (Shu vortex, MUSCL) | smoke | PASS — fitted order 2.064 (gate >= 1.8), finest L1 4.820e-5 |
| `crates/cfd_solver/tests/poiseuille_channel_validation.rs` | analytical (plane Poiseuille) | smoke | PASS — relative L2 7.610e-4 (tol 5e-3), wrong-mu control rejected |
| `crates/cfd_solver/tests/sod_exact_convergence.rs` | analytical (exact Riemann, Sod 1978 / Toro Ch. 4) | smoke | PASS — L1 1.734e-2 / 1.071e-2 / 6.782e-3, each under 0.25/sqrt(N); wrong-gamma control correctly rejected |
| [periodic_advected_pulse](periodic_advected_pulse/README.md) | analytical (exact contact wave) | smoke | PASS — order 0.791, mass drift 3.035e-14 |
| [poisson_mms](poisson_mms/README.md) | analytical (manufactured solution) | smoke | PASS — order 2.001, finest L2 1.004e-4 |
| [sphere_drag_resolved](sphere_drag_resolved/README.md) | analytical (volume, Archimedes) | smoke | PASS — 0.10% / 4.3e-12 / 0.58% |
| [isentropic_vortex](isentropic_vortex/README.md) | analytical (Shu vortex, declarative path) | full | PASS — fitted order 0.911 |
| `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs` | analytical (Shu vortex on a p4est forest) | full, needs p4est | PASS — fitted order 0.846, finest L1 1.937e-3 (**numbers moved** 2026-12-05: this gate rides `cfl_generic_system`, whose estimate was corrected, so it now runs at a larger, correct time step; was 0.848 / 1.933e-3. Every check still passes, no band touched — see [bench_cfl_consistency](bench_cfl_consistency/README.md)) |
| [bench_cfl_consistency](bench_cfl_consistency/README.md) | analytical (Shu vortex, uniform **and** forest at matched CFL) | full, needs p4est | PASS — fitted order 0.842 (uniform) vs 0.878 (forest), each in band 1.0 +/- 0.2 and both L1 ladders monotone; gap 0.035 <= 0.15 |
| [cylinder_drag_validation](cylinder_drag_validation/README.md) | published benchmark (Schaefer-Turek DFG 2D-1) | full | PASS — Cd 5.6312 vs 5.5795 (0.93%), ptp 0.19% |
| [sphere_drag_validation](sphere_drag_validation/README.md) | empirical correlation (Schiller-Naumann) | full | PASS - Cd 2.5402 vs 2.6095 (2.66%), ptp 2.65% |
| [dkt_sedimentation](dkt_sedimentation/README.md) | qualitative (DKT phase sequence) | full | PASS — draft 51.7%, kiss 3.47 cells, tumble 5.754d, Mach 0.286 |
| [bench_blast_waves](bench_blast_waves/README.md) | cross-code + published simulation (Woodward & Colella 1984, Table I + Fig. 2h) | full | PASS — L1 0.99x/0.99x/0.98x their Godunov (HLLC 1st) and 1.33x/1.43x/1.52x their MUSCL; shocks within 0.0028 of the published positions at N=1600; no positivity violation |
| [bench_axisymmetric](bench_axisymmetric/README.md) — gate 2, cone | analytical (Taylor & Maccoll 1933 ODE, integrated here; procedure per Anderson *Modern Compressible Flow* 3rd ed. §10.4 + oblique-shock eqs. 4.9/4.10/4.11 and θ–β–M eq. 4.17 of §4.3–4.4; equations and procedure corroborated against Anderson *Hypersonic and High-Temperature Gas Dynamics* 2nd ed. §14.8, eqs. (14.59)/(14.64) and oblique-shock (2.1)/(2.3)/(2.16), which IS in the local drop) | full | **PASS with one recorded FAIL and 5 WITHHELD** — M {2,4,8} × θ_c {10,20,30}° × nr {40,80,160}, MUSCL-HLLC/MC, on mini-1/mini-2 (aarch64). 22 of 27 cases completed: 21 PASS, 1 FAIL. P1 surface pressure PASS in all 22 (worst |E_p| 1.39 % vs band 2 %, converging at ~1st order on every column). P2 shock angle PASS in 21 of 22; the single FAIL is M 2 / θ_c 10° / nr 40 at Δβ -0.8105° — **and the ladder settles it as a resolution effect**: Δβ -0.8105° → -0.2824° → -0.0964° (order 1.52, 1.55) with the cfd_diag locator spread falling at the same rate (0.2185° → 0.0267°), so it is PASS at nr 80 and nr 160 with the 0.5° band untouched. P3 observed order on L1_smooth FAILS the weak ≥0.8 gate on 6 of 9 columns (M4/10°=0.24, M4/20°=0.61, M4/30°=0.63, M8/10°=0.33, M8/20°=0.74, M8/30°=0.44). The --no-hoop control at M 2 / θ_c 20° moves p_surf/p∞ from 1.90491 to 7.09892 — i.e. 3.73× the cone value and 2.50× the 2-D wedge value 2.84286, *past* the wedge rather than toward it, which pins the hoop coefficient to |λ−1| ≲ 1.3e-03. See the README |
| [bench_carbuncle](bench_carbuncle/README.md) | analytical + qualitative-structure (Quirk 1992/94 odd-even duct; Quirk §2.4 carbuncle; Kitamura 2/1/0 grade) | full (17 cases, both Macs) | **FAIL recorded, by design** — Rusanov PASSes all 5 of its gated points (1 duct + 4 cylinder); HLLC FAILs the duct (Dmax 4.86e-1 vs band 1e-2) and carbuncles at 40 cells/D at M=10 and M=20 (P = 3.24 / 4.02 cells vs band 1.0); MUSCL-HLLC FAILs the duct and goes non-physical on all 4 cylinder points. 15 gated, 8 not PASS. |

## Verifications (self-consistency, not physical validation)

| case | what it pins | mode | result |
|---|---|---|---|
| [restart_determinism](restart_determinism/README.md) | bitwise checkpoint replay; rank-count-invariant digest | full, needs MPI + p4est | PASS at np = 1 and np = 2 |
| [p4est_multirank](p4est_multirank/README.md) | cross-rank ghost exchange, uniform-flow preservation, global mass, closed coarse/fine seam | full, needs MPI + p4est | PASS — 40 ghost cells, 64 C/F faces |
| [bench_cfl_consistency](bench_cfl_consistency/README.md) | `cfl_system` and `cfl_generic_system` return the same `dt` on the same uniform mesh, at three cell aspect ratios | full, needs p4est | PASS — worst relative difference 2.264e-16 (band 1e-13) |
| [bench_axisymmetric](bench_axisymmetric/README.md) — gate 1 | that the r-z cylindrical metrics and the `p/r` hoop source preserve a uniform state to round-off, **including the axis row**, on two grids so that round-off is distinguishable from an O(dr) source error | smoke | PASS — all 16 cases; worst relative drift 2.74e-14 over 200 SSP-RK3 steps vs band 1e-12, and it does not grow under radial refinement |

## Demos (not validations)

| case | what it shows | why it is not a validation |
|---|---|---|
| [sod_shock_tube](sod_shock_tube/README.md) | end-to-end FIELD/CFD path and VTK output for the classic Sod problem | no reference comparison, no verdict; the gate is `cargo test -p cfd_solver --test sod_exact_convergence` |
| [config_driven](config_driven/README.md) | the same Sod state driven entirely from TOML via `grass_io` | no reference comparison, no verdict |
