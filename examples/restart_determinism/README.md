# Restart Determinism

**Status:** VERIFICATION — self-consistency gate, not physical validation  
**Evidence tier:** self-consistency (no external reference)

![validation comparison](plots/validation.png)

Two exact-equality gates. The restart check writes a rank-local checkpoint after a completed step, rebuilds the app, reloads, continues, and requires the final state to be **bitwise identical** to an uninterrupted run. The rank-count check advances a fixed smooth Euler problem and compares a coordinate-keyed digest against the single-rank reference. Measured: **digest (21398001286, 21099935807) identical at np = 1 and np = 2; both gates PASS, zero delta**.

## Results sink

Since 2026-12-05 both gates are [`cfd_verify::Results`](../../crates/cfd_verify/README.md) rows, so this binary writes one `gate,case,metric,value,band,status` CSV — `--out DIR`, default `examples/restart_determinism/results`, one file per rank count (`restart_determinism_np<N>.csv`) — instead of only printing booleans. The CSV carries the digest at full `{:.17e}` precision, which is where the exact-equality claim is now readable.

Three consequences worth naming:

- Each exactness claim gained a **non-vacuity precondition** beside it, which it never had: a bitwise comparison over *zero owned cells* is satisfied perfectly and means nothing, so `comparison_nonvacuous` requires that cells were compared at all, and `digest_nonvacuous` does the same for a `(0, 0)` digest.
- The restart comparison is now **reduced across the communicator**. It was purely rank-local: a mismatch on rank 1 failed rank 1 only and never appeared anywhere a human would read.
- The gate **declares its two cases** (`restart/checkpoint`, `ranks/fixed-problem`) as a literal list, so a case that silently stopped running is a FAIL naming the case. See [the declared-case rule](../VERIFICATION.md#the-declared-case-rule-a-gate-must-run-the-cases-it-declared-2026-12-05).

## Pass band

Exact equality — zero digest delta, zero mismatching cells, and more than zero cells compared. There is no tolerance.

## Where this is weak

Self-consistency only, and only up to 2 ranks on one node. Bitwise agreement is a strong statement about halo/ownership bookkeeping and about reproducibility, but it says nothing about whether the physics is right. Needs `--features mpi_backend`, which pulls `field_p4est` and therefore a p4est install.

The declared-case rule catches a case that stopped reporting; it cannot catch a case that reports the **wrong quantity under the right name**, and a case deleted from the loop and the declaration in one edit is invisible to it.

Verified at np = 1 and 2 on elizabeth-hpc and on both Mac minis (2026-12-05, `arm64`, rustc 1.100.1): all four runs rc = 0, same digest.

## Run it

```bash
cargo build --release -p dev_field_efvm --bin restart_determinism --features mpi_backend
mpirun -np 1 target/release/restart_determinism
mpirun -np 2 target/release/restart_determinism
mpirun -np 2 target/release/restart_determinism --out /tmp/my-results   # CSV elsewhere
```

Membership, references and bands for the whole set are declared in [`validation/manifest.toml`](../../validation/manifest.toml); [`examples/VALIDATION.md`](../VALIDATION.md) is the index.
