# dev_field_efvm Verification

<!-- GENERATED FILE. Do not edit by hand: run `python3 tools/registry.py index`.
     This is an INDEX. Each write-up below lives in the directory that
     owns the evidence it is about and declares itself with a `[[doc]]`
     block in that directory's own registry fragment (bench.toml), so
     two benchmarks adding verification evidence at once touch two
     different files. `tools/registry.py check`, which CI runs, fails
     if this index is stale or if a declared page is not in the tree.
     Order is the `order` key each `[[doc]]` carries; ties break by
     path. -->

Verification evidence: that the discretisation conserves what it says it conserves, gives the same answer however the mesh is partitioned, converges at its design order, and that the test machinery itself is not lying about what it ran. **None of it is evidence that the CFD physics is right** — that is [`VALIDATION.md`](VALIDATION.md). Same split as DIRT's ([`dirt/examples/VERIFICATION.md`](https://github.com/SueHeir/dirt)).

Each gate's own PASS/FAIL and numbers are a row in [`VALIDATION.md`](VALIDATION.md), read out of its committed result files at generate time. What the pages below add is the long form: evidence tier, where the band came from, the measured residual, and where the test is weak.

A new benchmark does **not** append to this file. It writes its own page in its own directory and declares it with a `[[doc]]` block in its own `bench.toml`; see [`CONTRIBUTING.md`](../CONTRIBUTING.md).

## [Test-harness MPI thread safety](../crates/cfd_test_harness/VERIFICATION.md)

Owned by `crates/cfd_test_harness/` — the directory whose code and evidence it is about.

Measured abort rate of the real CI command on two hosts, with and without the process-wide gate in `crates/cfd_test_harness` that keeps libtest's threads from calling MPI concurrently: a few to ~15 percent of runs abort without it and 0 of 360 with it. Software/harness verification -- evidence that a green CI run means something, not evidence about the physics.

## [Numerical and parallel-correctness verification of the finite-volume core](bench_verification/VERIFICATION.md)

Owned by `examples/bench_verification/` — the directory whose code and evidence it is about.

Free-stream preservation on the uniform FIELD mesh and across p4est 2:1 refinement jumps, discrete conservation in a closed box with a negative control, and MPI rank-count invariance of the isentropic vortex -- each with its evidence tier, the round-off model its band came from, the measured residual and an honest statement of what it does not cover.

## [MUSCL order of accuracy across a 2:1 AMR seam](bench_amr_interface_order/VERIFICATION.md)

Owned by `examples/bench_amr_interface_order/` — the directory whose code and evidence it is about.

Code order-of-accuracy verification of MUSCL reconstruction over a coarse/fine p4est seam against an exact smooth entropy wave, with the uniform-mesh and first-order controls that make the seam the only variable. The declared result is a PASS on the three muscl_mc ladders and a recorded FAIL on the first_order control.

## [Viscous operator cross-validation against a manufactured solution](bench_mms_viscous_operator/VERIFICATION.md)

Owned by `examples/bench_mms_viscous_operator/` — the directory whose code and evidence it is about.

Closed-form `div(tau)`, `div(tau.u)` and `div(kappa grad T)` of a manufactured solution against the discrete flux divergence `cfd_solver` actually assembles, on an N = 8..128 ladder in four cases including a stretched mesh and Sutherland `mu(T)`, with the bitwise non-vacuity check that the compared object IS the shipped operator's rhs, and the one interior layer that is excluded from the gated norm by declaration.

## [Viscous conservation on a triply periodic decaying shear layer (1/2/4/8 ranks)](bench_viscous_periodic_shear/VERIFICATION.md)

Owned by `examples/bench_viscous_periodic_shear/` — the directory whose code and evidence it is about.

Whole-domain conservation of mass, all three momenta and total energy on a triply periodic viscous shear layer at 1, 2, 4 and 8 MPI ranks. Exact-invariant verification whose declared result is a FAIL: 15 of 108 gated checks, all of them the energy row, which is the measured defect, plus one band-derivation failure of this benchmark's own.

## [Behaviour preservation of the 2026-12-05 sink + diagnostics harvest](bench_verification/VERIFICATION-harvest.md)

Owned by `examples/bench_verification/` — the directory whose code and evidence it is about.

Before/after evidence that moving this benchmark's result sink into `crates/cfd_verify` and its three mesh reductions into their own crate changed no gate's verdict and no printed number, on both architectures and with and without `mpi_backend`, including the one behaviour that did change deliberately and a pre-existing defect the comparison surfaced.
