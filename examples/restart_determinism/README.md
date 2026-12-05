# Restart Determinism

**Status:** VERIFICATION — self-consistency gate, not physical validation  
**Evidence tier:** self-consistency (no external reference)

![validation comparison](plots/validation.png)

Two exact-equality gates. The restart check writes a rank-local checkpoint after a completed step, rebuilds the app, reloads, continues, and requires the final state to be **bitwise identical** to an uninterrupted run. The rank-count check advances a fixed smooth Euler problem and compares a coordinate-keyed digest against the single-rank reference. Measured: **digest (21398001286, 21099935807) identical at np = 1 and np = 2; both gates PASS, zero delta**.

## Pass band

Exact equality — zero digest delta. There is no tolerance.

## Where this is weak

Self-consistency only, and only up to 2 ranks on one node. Bitwise agreement is a strong statement about halo/ownership bookkeeping and about reproducibility, but it says nothing about whether the physics is right. Needs `--features mpi_backend`, which pulls `field_p4est` and therefore a p4est install.

## Run it

```bash
cargo build --release -p dev_field_efvm --example restart_determinism --features mpi_backend
mpirun -np 1 target/release/examples/restart_determinism
mpirun -np 2 target/release/examples/restart_determinism
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
