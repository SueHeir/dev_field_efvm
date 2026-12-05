# p4est Cross-Rank Ghost Exchange

**Status:** VERIFICATION — self-consistency gate, not physical validation  
**Evidence tier:** self-consistency (no external reference)

![validation comparison](plots/validation.png)

Exercises the real p4est partition, ghost layer and halo exchange on two MPI ranks. Measured at np = 2: **40 cross-rank ghost cells exchanged, 64 cross-rank coarse/fine faces, uniform flow preserved exactly, closed-box global mass conserved, coarse/fine seam geometrically closed — PASS**. The two counts are the non-vacuity gate: a multi-rank run that exchanged nothing would make the other checks meaningless, so zero exits non-zero.

This binary does NOT measure order of accuracy. The AMR order-of-accuracy gate on a p4est forest is a separate cargo test, `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs` (fitted order 0.848, finest L1 1.933e-3 < 4e-3, PASS). An earlier version of this README carried that test's numbers, which was wrong.

## Pass band

Exact: uniform flow must stay bit-for-bit uniform, global mass must be conserved, the seam must close, and both cross-rank counts must be greater than zero.

## Where this is weak

Self-consistency only, on 2 ranks on one node. These are partition/exchange invariants, not an accuracy claim against any external CFD result. Needs `--features mpi_backend`, an MPI launcher, and a p4est install (`P4EST_PREFIX`).

## Run it

```bash
cargo build --release -p dev_field_efvm --example p4est_multirank --features mpi_backend
mpirun -np 2 target/release/examples/p4est_multirank
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
