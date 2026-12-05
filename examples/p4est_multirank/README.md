# p4est Cross-Rank Ghost Exchange

**Status:** VERIFICATION — self-consistency gate, not physical validation  
**Evidence tier:** self-consistency (no external reference)

![validation comparison](plots/validation.png)

Exercises the real p4est partition, ghost layer and halo exchange on two MPI ranks. Measured at np = 2: **40 cross-rank ghost cells exchanged, 64 cross-rank coarse/fine faces, uniform flow preserved exactly, closed-box global mass conserved, coarse/fine seam geometrically closed — PASS**. The two counts are the non-vacuity gate: a multi-rank run that exchanged nothing would make the other checks meaningless, so zero exits non-zero.

This binary does NOT measure order of accuracy. The AMR order-of-accuracy gate on a p4est forest is a separate cargo test, `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs` (fitted order 0.848, finest L1 1.933e-3 < 4e-3, PASS). An earlier version of this README carried that test's numbers, which was wrong.

## Results sink

Since 2026-12-05 every check is a [`cfd_verify::Results`](../../crates/cfd_verify/README.md) row, so the gate writes one `gate,case,metric,value,band,status` CSV — `--out DIR`, default `examples/p4est_multirank/results`, one file per rank count (`p4est_multirank_np<N>.csv`) — instead of only printing booleans. Before that it printed three hand-formatted PASS/FAIL words and stored nothing.

Three consequences worth naming:

- The two non-vacuity conditions (`exchanged == 0`, `seam_faces == 0`) were hand-rolled `exit(1)`s **inside `if rank == 0`**, so on a multi-rank run only rank 0 exited non-zero. They are `require` rows now, which fails every rank. `mpirun`'s own exit status is unchanged either way.
- The gate **declares its three cases** (`uniform/partitioned`, `mass/slipwall-box`, `seam/checkerboard`) as a literal list, so a case that silently stopped running is a FAIL naming the case rather than an invisible gap. See [the declared-case rule](../VERIFICATION.md#the-declared-case-rule-a-gate-must-run-the-cases-it-declared-2026-12-05).
- Every number is reduced across the communicator, so the CSV speaks for all ranks.

## Pass band

Exact: uniform flow must stay bit-for-bit uniform, global mass must be conserved (relative drift `<= 1e-10`), the seam must close (`|Σ area_normal| / ref_area <= 1e-9`), and both cross-rank counts must be greater than zero on more than one rank.

Those two bands are the same `1e-10` and `1e-9` this gate has always applied; the inline tests were strict `<`, and `Results::check` is `<=`, so a value of *exactly* the band now passes where it previously failed. Measured values are ~1e-16 and 0, so nothing sits near that edge.

## Where this is weak

Self-consistency only. These are partition/exchange invariants, not an accuracy claim against any external CFD result. Needs `--features mpi_backend`, an MPI launcher, and a p4est install (`P4EST_PREFIX`).

The declared-case rule catches a case that stopped reporting; it cannot catch a case that reports the **wrong quantity under the right name**, and a case deleted from the loop and the declaration in one edit is invisible to it.

Verified at np = 1, 2 and 4 on elizabeth-hpc and on both Mac minis (2026-12-05, `arm64`, rustc 1.100.1): all twelve runs rc = 0 with identical numbers. Nothing here has been run above 4 ranks or across nodes.

## Run it

```bash
cargo build --release -p dev_field_efvm --bin p4est_multirank --features mpi_backend
mpirun -np 2 target/release/p4est_multirank
mpirun -np 2 target/release/p4est_multirank --out /tmp/my-results   # CSV elsewhere
```

Membership, references and bands for the whole set are declared in [`validation/manifest.toml`](../../validation/manifest.toml); [`examples/VALIDATION.md`](../VALIDATION.md) is the index.
