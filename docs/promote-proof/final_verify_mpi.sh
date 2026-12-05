#!/usr/bin/env bash
# The `mpi_backend` half. Run on elizabeth-hpc (via qsub): the Macs have no
# p4est, and `mpi_backend` pulls `field_p4est`.
set -u
cd "$(dirname "$0")/../.." || exit 64
OUT="${1:-docs/promote-proof/verify-mpi}"
mkdir -p "$OUT"
# `field_p4est`'s build script needs a p4est install. This box has one under
# ~/.local/p4est-validation -- the same one validation/run.sh probes for via
# P4EST_PREFIX -- and it is not on pkg-config's path, so point at it explicitly.
: "${P4EST_PREFIX:=$HOME/.local/p4est-validation}"
export P4EST_PREFIX
echo "host=$(hostname)  rustc=$(rustc --version)  P4EST_PREFIX=$P4EST_PREFIX" | tee "$OUT/env.txt"

cargo build --release --features mpi_backend --all-targets > "$OUT/build_mpi.log" 2>&1
rc=$?; echo "$rc" > "$OUT/build_mpi.rc"; echo "build --features mpi_backend rc=$rc"

cargo test --release --workspace --features mpi_backend > "$OUT/test_mpi.log" 2>&1
rc=$?; echo "$rc" > "$OUT/test_mpi.rc"; echo "test --features mpi_backend rc=$rc"
