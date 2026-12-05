# dev_field_efvm Validation Examples

Status of every top-level example and gate, decided from what the code actually checks. The declarative source of truth — references, bands, measured values and known weaknesses — is [`validation/manifest.toml`](../validation/manifest.toml); [`validation/run.sh`](../validation/run.sh) runs the set (`smoke` by default, `full` for the heavy, MPI and p4est gates).

Following DIRT's split: a **validation** compares against something this repo did not produce, a **verification** is a real gate but only against the code itself, and a **demo** compares against nothing and gates nothing. The numerical/software verification gates — free-stream preservation, discrete conservation, MPI rank-count invariance — are written up at length, with evidence tier, pass band and weakness per entry, in [`VERIFICATION.md`](VERIFICATION.md).

Software/harness verification — evidence that a green CI run means something, rather than evidence about the physics — lives in [`VERIFICATION.md`](VERIFICATION.md).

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
| [cylinder_drag_validation](cylinder_drag_validation/README.md) | published benchmark (Schaefer-Turek DFG 2D-1) | full | PASS — Cd 5.6312 vs 5.5795 (0.93%), ptp 0.19%; density residual 1.88 orders (reported, not gated) |
| [sphere_drag_validation](sphere_drag_validation/README.md) | empirical correlation (Schiller-Naumann) | full | PASS - Cd 2.5402 vs 2.6095 (2.66%), ptp 2.65%; density residual 1.31 orders (reported, not gated). **Number moved, NOT re-baselined** 2026-12-05: on today's main, which now assembles the shear work and the Fourier flux into one viscous energy flux, this case measures Cd 2.5413 (2.61%), ptp 2.57% - still PASS, no band touched. The 2.5402 here is the pre-fix value; whoever re-runs the `full` set next should update it with their own evidence. |
| [dkt_sedimentation](dkt_sedimentation/README.md) | qualitative (DKT phase sequence) | full | PASS — draft 51.7%, kiss 3.47 cells, tumble 5.754d, Mach 0.286 |
| [bench_blast_waves](bench_blast_waves/README.md) | cross-code + published simulation (Woodward & Colella 1984, Table I + Fig. 2h) | full | PASS — L1 0.99x/0.99x/0.98x their Godunov (HLLC 1st) and 1.33x/1.43x/1.52x their MUSCL; shocks within 0.0028 of the published positions at N=1600; no positivity violation |
| [bench_carbuncle](bench_carbuncle/README.md) | analytical + qualitative-structure (Quirk 1992/94 odd-even duct; Quirk §2.4 carbuncle; Kitamura 2/1/0 grade) | full (17 cases, both Macs) | **FAIL recorded, by design** — Rusanov PASSes all 5 of its gated points (1 duct + 4 cylinder); HLLC FAILs the duct (Dmax 4.86e-1 vs band 1e-2) and carbuncles at 40 cells/D at M=10 and M=20 (P = 3.24 / 4.02 cells vs band 1.0); MUSCL-HLLC FAILs the duct and goes non-physical on all 4 cylinder points. 15 gated, 8 not PASS. |
| [bench_stokes_first](bench_stokes_first/README.md) | analytical (Stokes' first problem, `u/U = erfc(y/(2*sqrt(nu t)))`; White, *Viscous Fluid Flow*, 2nd ed. 1991, §3-5 Eq. (3-107), p. 137, **and** Schlichting, *Boundary-Layer Theory*, 7th ed. 1979, Chap. V §V.a.4 Eq. (5.22), p. 90) | full (11 cases, both Macs) | **FAIL recorded, by design** — 70 of 71 gated checks PASS. Spatial order 2.0026 / 2.0013 / 2.0004 at the three sample times on the ny = 64..512 ladder (band 2.0 +/- 0.3, finest L2 2.6e-6 of U); momentum-thickness exponent 0.499969 over exactly one decade in t with worst |theta/theta_exact - 1| = 8.4e-5 (band 0.02). The temporal ladder gives 3.0107 and 3.0424 at t = 5e-3 and 1e-2 s but **2.4580 at t = 2e-2 s against band [2.70, 3.30]**, because its two finest rungs differ by 3.9e-13 of U — the f64 round-off floor — and the floor test declared in advance checked the largest difference, not each rung. The three resolved triples at that time give 3.005 / 3.017 / 3.138. The rule is deliberately **not** corrected in the PR that found it; `cfd_solver` was not touched. |
| [bench_oblique_shock](bench_oblique_shock/README.md) | analytical (Anderson2006 2nd ed. Eqs. (2.16), (2.1), (2.3), (2.6)/(2.8), by equation number) | full (ONE case, one coarse grid, fixed step budget) | PASS — 8/8 bands; M=3, θ=20°, n_x=64, 8000 fixed RK3 steps: Δβ +0.0228° (band 0.25°), p₂/p₁ +0.006%, ρ₂/ρ₁ +0.038%, M₂ +0.029% (band 2%). The β extraction spread, 0.175°, EXCEEDS Δβ and is the honest bar. ONE UNREFINED GRID — no grid-convergence claim. |
| [bench_sedov_blast](bench_sedov_blast/README.md) | analytical (exact self-similar Sedov, Kamm & Timmes LA-UR-07-2849 Tables 2/4/5) | full (13 cases) | **FAIL, 6 of 13 cases WITHHELD** — 14 PASS / 5 FAIL / 12 WITHHELD of 31 points, no band widened. PASS: L1 order 0.577 (rho) / 0.721 (p), azimuthal asymmetry 1.77% at 200^2, per-step positivity clean, energy drift 1.4e-13 on the reflecting box. FAIL: the rho=2 shock-contour radius sits +13 to +15% out at every level and does not converge (fitted order 0.140 vs band 0.5); `field_amr`'s coarse/fine interface loses 3.2e-2 of total energy where an unrefined forest loses 1.4e-13. WITHHELD: 400^2 and 800^2 hit the 600 s wall-clock cap (both Macs were saturated by other agents), so the 4-level ladder is a 2-level ladder and the AMR accuracy half of the comparison has no number. |

## Verifications (self-consistency, not physical validation)

| case | what it pins | mode | result |
|---|---|---|---|
| [restart_determinism](restart_determinism/README.md) | bitwise checkpoint replay; rank-count-invariant digest | full, needs MPI + p4est | PASS at np = 1 and np = 2 |
| [p4est_multirank](p4est_multirank/README.md) | cross-rank ghost exchange, uniform-flow preservation, global mass, closed coarse/fine seam | full, needs MPI + p4est | PASS — 40 ghost cells, 64 C/F faces |
| [bench_cfl_consistency](bench_cfl_consistency/README.md) | `cfl_system` and `cfl_generic_system` return the same `dt` on the same uniform mesh, at three cell aspect ratios | full, needs p4est | PASS — worst relative difference 2.264e-16 (band 1e-13) |
| [bench_verification](bench_verification/README.md) | free-stream preservation (uniform mesh + p4est 2:1 jumps), discrete conservation, MPI rank-count invariance — written up in [VERIFICATION.md](VERIFICATION.md) | smoke (free-stream, conservation); full, needs MPI + p4est (AMR, rank invariance) | PASS — drift 1.634e-16 (one ulp), mass/energy 2.0e-13 / 6.1e-14, rank agreement 4.8e-15 |

## Demos (not validations)

| case | what it shows | why it is not a validation |
|---|---|---|
| [sod_shock_tube](sod_shock_tube/README.md) | end-to-end FIELD/CFD path and VTK output for the classic Sod problem | no reference comparison, no verdict; the gate is `cargo test -p cfd_solver --test sod_exact_convergence` |
| [config_driven](config_driven/README.md) | the same Sod state driven entirely from TOML via `grass_io` | no reference comparison, no verdict |
