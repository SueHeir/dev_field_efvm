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
| `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs` | analytical (Shu vortex on a p4est forest) | full, needs p4est | PASS — fitted order 0.848, finest L1 1.933e-3 |
| [cylinder_drag_validation](cylinder_drag_validation/README.md) | published benchmark (Schaefer-Turek DFG 2D-1) | full | PASS — Cd 5.6312 vs 5.5795 (0.93%), ptp 0.19% |
| [sphere_drag_validation](sphere_drag_validation/README.md) | empirical correlation (Schiller-Naumann) | full | PASS - Cd 2.5402 vs 2.6095 (2.66%), ptp 2.65% |
| [dkt_sedimentation](dkt_sedimentation/README.md) | qualitative (DKT phase sequence) | full | PASS — draft 51.7%, kiss 3.47 cells, tumble 5.754d, Mach 0.286 |
| [bench_billig_standoff](bench_billig_standoff/README.md) | empirical correlation (Billig 1967 Eqs. 1/3/5; standoff fit is Ambrosio & Wortman 1962) | full, Mac-mini sweep | NOT YET MEASURED — 30-case sweep dispatched, queued behind other fleet jobs on both minis; no verdict is claimed until `data/summary.md` exists |

## Verifications (self-consistency, not physical validation)

| case | what it pins | mode | result |
|---|---|---|---|
| [restart_determinism](restart_determinism/README.md) | bitwise checkpoint replay; rank-count-invariant digest | full, needs MPI + p4est | PASS at np = 1 and np = 2 |
| [p4est_multirank](p4est_multirank/README.md) | cross-rank ghost exchange, uniform-flow preservation, global mass, closed coarse/fine seam | full, needs MPI + p4est | PASS — 40 ghost cells, 64 C/F faces |

## Demos (not validations)

| case | what it shows | why it is not a validation |
|---|---|---|
| [sod_shock_tube](sod_shock_tube/README.md) | end-to-end FIELD/CFD path and VTK output for the classic Sod problem | no reference comparison, no verdict; the gate is `cargo test -p cfd_solver --test sod_exact_convergence` |
| [config_driven](config_driven/README.md) | the same Sod state driven entirely from TOML via `grass_io` | no reference comparison, no verdict |
