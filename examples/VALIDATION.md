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
| [sphere_drag_resolved](sphere_drag_resolved/README.md) | analytical (volume, Archimedes) | smoke | PASS — 0.10% / 4.3e-12 / 0.58% (unchanged by the viscous-stress fix: no flow solve) |
| [isentropic_vortex](isentropic_vortex/README.md) | analytical (Shu vortex, declarative path) | full | PASS — fitted order 0.911 |
| `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs` | analytical (Shu vortex on a p4est forest) | full, needs p4est | PASS — fitted order 0.846, finest L1 1.937e-3 (**numbers moved** 2026-12-05: this gate rides `cfl_generic_system`, whose estimate was corrected, so it now runs at a larger, correct time step; was 0.848 / 1.933e-3. Every check still passes, no band touched — see [bench_cfl_consistency](bench_cfl_consistency/README.md)) |
| [bench_cfl_consistency](bench_cfl_consistency/README.md) | analytical (Shu vortex, uniform **and** forest at matched CFL) | full, needs p4est | PASS — fitted order 0.842 (uniform) vs 0.878 (forest), each in band 1.0 +/- 0.2 and both L1 ladders monotone; gap 0.035 <= 0.15 |
| [cylinder_drag_validation](cylinder_drag_validation/README.md) | published benchmark (Schaefer-Turek DFG 2D-1) | full | PASS — Cd 5.6564 vs 5.5795 (1.38%), ptp 0.16% (was 5.6312 / 0.93% / 0.19% pre-stress-fix); density residual 1.77 orders (reported, not gated; was 1.88 pre-stress-fix) |
| [sphere_drag_validation](sphere_drag_validation/README.md) | empirical correlation (Schiller-Naumann) | full | PASS - Cd 2.5413 vs 2.6095 (2.61%), ptp 2.57% (was 2.5402 / 2.66% / 2.65% pre-stress-fix; shift 0.04%, under the ripple; an independent run on main had already reported 2.5413 / 2.61% / 2.57% before this one, so these digits are reproduced, not single-sourced); density residual 1.31 orders (reported, not gated; re-measured here, and unlike the cylinder's it had NOT gone stale) |
| [dkt_sedimentation](dkt_sedimentation/README.md) | qualitative (DKT phase sequence) | full | PASS — draft 50.6%, kiss 3.53 cells, tumble 5.463d, Mach 0.269 (was 51.7 / 3.47 / 5.754 / 0.286 pre-stress-fix) |
| [bench_riemann_suite](bench_riemann_suite/README.md) | analytical (exact Riemann solution, Toro 2009 Ch. 4 tests + Lax) | full | **FAIL** (band defect, not widened) — 15 of 40 cases break the declared L1 band, all first-order HLLC (1.04-1.53x); all 20 MUSCL cases pass; positivity, shock position (worst 2.07 of 3 cells), monotone refinement and achieved time all PASS. One constant in units of the exact density range does not transfer across the five tests — see the manifest weakness |
| [bench_blast_waves](bench_blast_waves/README.md) | cross-code + published simulation (Woodward & Colella 1984, Table I + Fig. 2h) | full | PASS — L1 0.99x/0.99x/0.98x their Godunov (HLLC 1st) and 1.33x/1.43x/1.52x their MUSCL; shocks within 0.0028 of the published positions at N=1600; no positivity violation |
| [bench_carbuncle](bench_carbuncle/README.md) | analytical + qualitative-structure (Quirk 1992/94 odd-even duct; Quirk §2.4 carbuncle; Kitamura 2/1/0 grade) | full (17 cases, both Macs) | **FAIL recorded, by design** — Rusanov PASSes all 5 of its gated points (1 duct + 4 cylinder); HLLC FAILs the duct (Dmax 4.86e-1 vs band 1e-2) and carbuncles at 40 cells/D at M=10 and M=20 (P = 3.24 / 4.02 cells vs band 1.0); MUSCL-HLLC FAILs the duct and goes non-physical on all 4 cylinder points. 15 gated, 8 not PASS. |
| [bench_stokes_first](bench_stokes_first/README.md) | analytical (Stokes' first problem, `u/U = erfc(y/(2*sqrt(nu t)))`; White, *Viscous Fluid Flow*, 2nd ed. 1991, §3-5 Eq. (3-107), p. 137, **and** Schlichting, *Boundary-Layer Theory*, 7th ed. 1979, Chap. V §V.a.4 Eq. (5.22), p. 90) | full (11 cases on a Mac mini; 17 more re-run on x86_64-linux as a non-gated cross-check) | **PASS** — 71 of 71 gated checks. Spatial order 2.0026 / 2.0013 / 2.0004 on the ny = 64..512 ladder (band 2.0 +/- 0.3, finest L2 2.6e-6 of U); temporal order 3.0176 / 3.0099 / 3.0070 by self-convergence on an ny = 16, 6-level dt ladder (band [2.70, 3.30], SSP-RK3); momentum-thickness exponent 0.499969 over exactly one decade in t with worst |theta/theta_exact - 1| = 8.4e-5 (band 0.02). **This supersedes a recorded FAIL** (gate 2 gave 2.4580 at t = 2e-2 s) and **no band was moved**: the 1e-12 f64 noise floor the gate had always declared was being tested on the LARGEST consecutive difference only, so a rung already saturated at round-off entered a 5-point fit. It is now tested per rung, with a ladder that stalls ABOVE the floor failing rather than being discarded, and the ladder was shifted upward in dt (ny 32 -> 16, k 120..3840 -> 60..1920) so the truncation error stays clear of round-off at the latest sample time. Rule and ladder were committed before the re-run. Cross-check finding: the 11 gated records are BIT-IDENTICAL between Elizabeths-Mac-Mini, Elizabeths-Mac-Mini-2 and x86_64-unknown-linux-gnu, but the superseded records differ from all three by up to 53 % on the round-off floor — because they were **stale**, not because of the target. A binary rebuilt at the predecessor's own commit `8bce9f5` reproduces them bit-for-bit (0 of 192 profile cells differ) on a different target with a different toolchain: `crates/cfd_solver` was reworked on main (`eabf27d`/`f8f318e`, the conservative viscous energy flux) after that sweep ran and before its branch merged, and `out/json/` was never regenerated. All 11 cases are re-run against current main here; no guard detects such drift — FOLLOWUP. `cfd_solver` untouched. |
| [bench_oblique_shock](bench_oblique_shock/README.md) | analytical (Anderson2006 2nd ed. Eqs. (2.16), (2.1), (2.3), (2.6)/(2.8), by equation number) | full (ONE case, one coarse grid, fixed step budget) | PASS — 8/8 bands; M=3, θ=20°, n_x=64, 8000 fixed RK3 steps: Δβ +0.0228° (band 0.25°), p₂/p₁ +0.006%, ρ₂/ρ₁ +0.038%, M₂ +0.029% (band 2%). The β extraction spread, 0.175°, EXCEEDS Δβ and is the honest bar. ONE UNREFINED GRID — no grid-convergence claim. |
| [bench_sedov_blast](bench_sedov_blast/README.md) | analytical (exact self-similar Sedov, Kamm & Timmes LA-UR-07-2849 Tables 2/4/5) | full (13 cases) | **FAIL, 6 of 13 cases WITHHELD** — 14 PASS / 5 FAIL / 12 WITHHELD of 31 points, no band widened. PASS: L1 order 0.577 (rho) / 0.721 (p), azimuthal asymmetry 1.77% at 200^2, per-step positivity clean, energy drift 1.4e-13 on the reflecting box. FAIL: the rho=2 shock-contour radius sits +13 to +15% out at every level and does not converge (fitted order 0.140 vs band 0.5); `field_amr`'s coarse/fine interface loses 3.2e-2 of total energy where an unrefined forest loses 1.4e-13. WITHHELD: 400^2 and 800^2 hit the 600 s wall-clock cap (both Macs were saturated by other agents), so the 4-level ladder is a 2-level ladder and the AMR accuracy half of the comparison has no number. |
| [bench_sedov_blast](bench_sedov_blast/README.md) | analytical (exact self-similar Sedov, Kamm & Timmes LA-UR-07-2849 Tables 2/4/5) | full (13 cases) | **FAIL, 1 of 13 cases WITHHELD** — 18 PASS / 9 FAIL / 3 WITHHELD of 30 points, no band widened. PASS: `L1` order 0.658 (rho) / 0.755 (p) over a 3-level ladder, azimuthal asymmetry 0.137% at 400^2, per-step positivity clean, energy drift 1.6e-12 at 400^2 on the reflecting box. The AMR-vs-uniform accuracy half is now measured and passes **by 0.1%** (L1 ratio 1.998 vs band 2.0) at 150320 cells against 160000 uniform — which is not a pass for AMR: the same run fails conservation and degrades symmetry to 7.70%. FAIL: the rho=2 shock-contour radius sits +12 to +15% out at every level and does not converge (fitted order 0.140 vs band 0.5) — the locator measures the outer edge of a smeared first-order capture, evidenced by the rho=4 contour reading +2.58% where rho=2 reads +12.11%; and `field_amr`'s coarse/fine interface loses 3.6e-2 of total energy, growing monotonically in time, where an unrefined forest and both uniform meshes lose 1.4e-13 to 1.6e-12. WITHHELD: 800^2 reached t=0.909 of 1.0 after 10020 steps against a 2400 s cap, so the 4-level ladder is a 3-level ladder and G2b (defined only at 800^2) has no number; steps grow 3.2x per refinement, not 2x, so it needs `--max-secs 3600`. |
| [bench_sedov_blast](bench_sedov_blast/README.md) | analytical (exact self-similar Sedov, Kamm & Timmes LA-UR-07-2849 Tables 2/4/5) | full (13 cases) | **FAIL, nothing WITHHELD** — 23 PASS / 13 FAIL / 0 WITHHELD of 36 points, no band widened, all 13 cases at t = 1.0 so the 4-level ladder (100/200/400/800^2) is measured. PASS: `L1` order 0.710 (rho) / 0.788 (p) over four levels; G2b at 800^2 `L1(rho)/rho2` = 0.00896 and `L1(p)/P2` = 0.00928 against a 0.010 band that was extrapolated from 100^2 before the run and predicted "1.0%"; azimuthal asymmetry 0.137% / 0.200% at 400^2 / 800^2 (not monotone); per-step positivity clean at every level; energy drift 4.2e-14 → 5.5e-12 across the ladder, i.e. 1.3–5.0e-16 **per step** — machine epsilon — against a 1e-11 band that is absolute and so would fail at 1600^2 on round-off alone. The AMR-vs-uniform accuracy half passes **by 0.1%** (L1 ratio 1.998 vs band 2.0) at 150320 cells against 160000 uniform — which is not a pass for AMR: the same run fails conservation and degrades symmetry to 7.70%. FAIL, two defects not thirteen: **(a) G1/G1b is a gate whose reference value is wrong**, which 800^2 settled — the locator takes the *outermost* rho=2 crossing, which converges to the shock front, and compares it against the contour radius 9.4% inside it, so dR/R converges first-order to 1/0.9061−1 = +10.361% (measured +14.71 / +13.35 / +12.11 / +11.33%, excess halving) instead of to 0, with the rho=4 control converging to its own +3.169%, and the 800^2 binned peak sitting at r = 0.745 against an exact r2 = 0.74999. The solver finds the shock radius to first order; the gate subtracts the wrong exact value. Left as a FAIL rather than redefined after the fact. **(b)** `field_amr`'s coarse/fine interface loses 3.6e-2 of total energy, growing monotonically, where an unrefined forest and all three uniform meshes lose 1.4e-13 to 5.5e-12 — reported as a finding against FIELD, not fixed. |
| [bench_billig_standoff](bench_billig_standoff/README.md) | empirical correlation (Billig 1967 Eq. (3), read from the primary PDF; the standoff fit is Ambrosio & Wortman's, reprinted by Billig) | full (6 cases, ONE Mac mini) | **WITHHELD, no value reportable** — the M = 6 ladder is non-monotone (Δ/R 0.6369/0.5532/0.6067/0.5827 vs Billig 0.4395) because the front carbuncles: roughness over each case's OWN measured locator floor goes 1.27x/3.61x/4.26x/32.49x and front asymmetry 1.2e-6/0.043/2.762/7.016 cells (tol 0.5) at R/Δx = 10/20/40/80, onset between 40 and 80 cells/D. R/Δx = 80 also hit its 3600 s cap at 9.9 of 10 flow-throughs; that is not the load-bearing reason. MUSCL-HLLC went non-physical; Rusanov ran clean. |

## Verifications (self-consistency, not physical validation)

| case | what it pins | mode | result |
|---|---|---|---|
| [restart_determinism](restart_determinism/README.md) | bitwise checkpoint replay; rank-count-invariant digest | full, needs MPI + p4est | PASS at np = 1 and np = 2 |
| [p4est_multirank](p4est_multirank/README.md) | cross-rank ghost exchange, uniform-flow preservation, global mass, closed coarse/fine seam | full, needs MPI + p4est | PASS — 40 ghost cells, 64 C/F faces |
| [bench_cfl_consistency](bench_cfl_consistency/README.md) | `cfl_system` and `cfl_generic_system` return the same `dt` on the same uniform mesh, at three cell aspect ratios | full, needs p4est | PASS — worst relative difference 2.264e-16 (band 1e-13) |
| [bench_verification](bench_verification/README.md) | free-stream preservation (uniform mesh + p4est 2:1 jumps), discrete conservation, MPI rank-count invariance — written up in [VERIFICATION.md](VERIFICATION.md) | smoke (free-stream, conservation); full, needs MPI + p4est (AMR, rank invariance) | PASS — drift 1.634e-16 (one ulp), mass/energy 2.0e-13 / 6.1e-14, rank agreement 4.8e-15 |
| [bench_local_time_stepping](bench_local_time_stepping/README.md) | local (per-cell CFL) time stepping reaches the same converged answer as global `dt`, faster on a stiff mesh, and is bitwise inert when off | full (4 cases, one process, mini-1, main @ 4eafe63) | PASS — wedge/billig/stiff agree to 4.2e-10 / 9.7e-8 / 1.1e-8 relative; β identical to 2.1e-13°, Δ/R to 5.9e-9; ×1.73 wall clock on the stiff viscous mesh (band ×1.2); plugin absent vs disabled bitwise identical; all nine residual CSVs byte-identical over nine runs across mini-1, mini-2 and elizabeth-hpc. Wedge wall clock is only ×0.91 (×0.86–×1.02 over nine runs) — reported, not gated, see README |

## Demos (not validations)

| case | what it shows | why it is not a validation |
|---|---|---|
| [sod_shock_tube](sod_shock_tube/README.md) | end-to-end FIELD/CFD path and VTK output for the classic Sod problem | no reference comparison, no verdict; the gate is `cargo test -p cfd_solver --test sod_exact_convergence` |
| [config_driven](config_driven/README.md) | the same Sod state driven entirely from TOML via `grass_io` | no reference comparison, no verdict |

## Appendix: post-merge re-verification of the four viscous cases (2026-12-05)

The four rows `cylinder_drag_validation`, `sphere_drag_validation`,
`dkt_sedimentation` and `sphere_drag_resolved` were re-measured after commit
`eabf27d` gave the momentum operator the full Newtonian stress
`tau_ij = mu (du_i/dx_j + du_j/dx_i) - (2/3) mu div(u) delta_ij`. Those
measurements were taken on this branch before it was merged with
`origin/main @ 3e393b6`, so each one was re-run a final time on the **merged**
tree (merge commit `c94af8a`) to establish that the merge did not move them.
All four logs reproduced **byte-for-byte**, on `mini-2`
(`aarch64-apple-darwin`, release):

| case | merged-tree re-run | wall on mini-2 | outcome |
|---|---|---|---|
| cylinder_drag_validation | Cd 5.6564, ptp 0.16%, Cl 0.0129, residual 1.77 orders | 553 s | log byte-identical |
| dkt_sedimentation | draft 50.6%, kiss 3.53 cells at t.u_g/d 10.24, tumble 5.463d, Mach 0.269 | 917 s | log byte-identical |
| sphere_drag_resolved | volume 0.10%, uniform residual 4.35e-12, buoyancy 0.58% | < 1 s | log byte-identical |
| sphere_drag_validation | Cd 2.5413, ptp 2.57%, residual 1.31 orders | 2711 s | log byte-identical |

**Those wall clocks are not the cases' runtimes** and must not be compared
against the per-case numbers in `validation/manifest.toml`: all four Mac slots
were occupied by other fleet jobs throughout, so the cylinder finished in 553 s
here against 725 s and 663 s on quieter runs of the same binary. Only the
physics digits are claimed reproducible; the wall clocks are not.

Why the merge could not have moved them, independently of the re-runs: between
the commit each value was measured at and `c94af8a`, the only change anywhere in
these four binaries' dependency closure is a purely additive
`cfd_output::movie` module (`pub mod movie;` plus its re-exports in
`crates/cfd_output/src/lib.rs`). `cfd_solver`, `cfd_ibm`, `cfd_state`,
`cfd_eos`, `cfd_riemann`, `cfd_boundary`, `cfd_output::residual` and all four
example `main.rs` files are untouched, and the `field` / `grass` pins in
`Cargo.lock` are unchanged. The re-runs are the evidence; this is the reason to
have expected it.

The committed plots are reproducible: running
`examples/make_validation_plots.py` on the merged tree regenerates all four
`plots/validation.png` **byte-identically** and leaves `VALIDATION.md`
unchanged, including the rows other benchmarks own.
