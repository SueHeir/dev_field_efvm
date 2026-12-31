# Restart Determinism

**Status:** VERIFICATION — self-consistency gate, not physical validation  
**Evidence tier:** self-consistency (no external reference)

![validation comparison](plots/validation.png)

Two exact-equality gates. The restart check writes a rank-local checkpoint after a completed step, rebuilds the app, reloads, continues, and requires the final state to be **bitwise identical** to an uninterrupted run. The rank-count check advances a fixed smooth Euler problem on all ranks and, on each rank alone, on the whole mesh, and requires the same coordinate-keyed digest. Measured on x86_64 Linux: **digest (21696989373, 21159939328) from both runs at np = 1, 2 and 4; both gates PASS, zero delta** (run on 2026-12-31, [`2026-12-31-np1.log`](runs/2026-12-31-np1.log), [`2026-12-31-np2.log`](runs/2026-12-31-np2.log), [`2026-12-31-np4.log`](runs/2026-12-31-np4.log); same digits as recorded by hand on 2026-12-25). Until 2026-12-25 the check compared with a stored digest, (21398001286, 21099935807). That went stale when FIELD `9b98996` changed the order in which face contributions are added, which was not an error.

## Pass band

Exact equality — zero digest delta. There is no tolerance.

## Where this is weak

Self-consistency only, and only up to 4 ranks on one node. At np = 1 the rank-count check has nothing to compare but two one-rank runs. It cannot see a change that moves both runs alike. Bitwise agreement is a strong statement about halo/ownership bookkeeping and about reproducibility, but it says nothing about whether the physics is right. Needs `--features mpi_backend`, which pulls `field_p4est` and therefore a p4est install.

## Run it

```bash
cargo build --release -p dev_field_efvm --example restart_determinism --features mpi_backend
mpirun -np 1 target/release/examples/restart_determinism
mpirun -np 2 target/release/examples/restart_determinism
```

Membership, references and bands for the whole set are declared in [`validation/manifest.toml`](../../validation/manifest.toml); [`examples/VALIDATION.md`](../VALIDATION.md) is the index.
