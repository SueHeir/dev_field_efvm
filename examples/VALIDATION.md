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
| [bench_carbuncle](bench_carbuncle/README.md) | analytical + qualitative-structure (Quirk 1992/94 odd-even duct; Quirk §2.4 carbuncle; Kitamura 2/1/0 grade) | full (17 cases, both Macs) | **FAIL recorded, by design** — Rusanov PASSes all 5 of its gated points (1 duct + 4 cylinder); HLLC FAILs the duct (Dmax 4.86e-1 vs band 1e-2) and carbuncles at 40 cells/D at M=10 and M=20 (P = 3.24 / 4.02 cells vs band 1.0); MUSCL-HLLC FAILs the duct and goes non-physical on all 4 cylinder points. 15 gated, 8 not PASS. |
| [bench_prandtl_meyer](bench_prandtl_meyer/README.md) | analytical (exact centred Prandtl-Meyer fan; Anderson, *Modern Compressible Flow* 3rd ed. §4.14, Eqs. (4.44)/(4.45) for ν and ν(M₂)=ν(M₁)+θ, Eq. (4.1) for the Mach angle, Eqs. (3.28)/(3.30)/(3.31) for the isentropic ratios) | full (12 cases, both Macs) | **PASS, with 1 point WITHHELD and diagnosed** — 208 gated checks, 0 gated failures. Five matrix points at n_x = 192 land M₂, p₂/p₁ and ρ₂/ρ₁ within 0.235 % / 0.208 % / 0.191 % against bands of 1.0 / 2.5 / 2.0 %, characteristic angles within 1.25° of 1.5°, and in-fan spurious entropy (exact value: zero) at |Δs/c_v| rms 1.1e-5–2.2e-4 against 5e-3. The 48/96/192/384 ladder passes all 18 convergence gates; the n384 rung settles the angle order at **0.97 / 1.05 between the two finest rungs — first order, not the sub-first-order 0.73 / 0.83 a 48/96/192 ladder reports**, and the rate is independent of the extraction threshold. WITHHELD: M₁=5, θ=20° goes non-physical at 0.48 flow-throughs; **no band was widened and the point was not dropped** (still scored, 22 checks out of band). Two diagnostics locate the cause in the limiter, not the time step: minmod at the same CFL removes the failure entirely, monotonized-central at half the CFL does not. Minmod was not substituted — it fails too (10 checks out of band, residual plateaus at 8.9e-3). Reproduced on x86_64 Linux to round-off. |

## Verifications (self-consistency, not physical validation)

| case | what it pins | mode | result |
|---|---|---|---|
| [restart_determinism](restart_determinism/README.md) | bitwise checkpoint replay; rank-count-invariant digest | full, needs MPI + p4est | PASS at np = 1 and np = 2 |
| [p4est_multirank](p4est_multirank/README.md) | cross-rank ghost exchange, uniform-flow preservation, global mass, closed coarse/fine seam | full, needs MPI + p4est | PASS — 40 ghost cells, 64 C/F faces |
| [bench_cfl_consistency](bench_cfl_consistency/README.md) | `cfl_system` and `cfl_generic_system` return the same `dt` on the same uniform mesh, at three cell aspect ratios | full, needs p4est | PASS — worst relative difference 2.264e-16 (band 1e-13) |

## Demos (not validations)

| case | what it shows | why it is not a validation |
|---|---|---|
| [sod_shock_tube](sod_shock_tube/README.md) | end-to-end FIELD/CFD path and VTK output for the classic Sod problem | no reference comparison, no verdict; the gate is `cargo test -p cfd_solver --test sod_exact_convergence` |
| [config_driven](config_driven/README.md) | the same Sod state driven entirely from TOML via `grass_io` | no reference comparison, no verdict |
