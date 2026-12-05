#!/bin/bash
# Build the mpi_backend binaries and run every p4est/MPI gate, capturing each
# exit code directly (no pipes).
#   $1 = tree to build and run in
#   $2 = output directory
# Needs mpirun and a p4est install on P4EST_PREFIX. The Mac minis have no
# p4est, so this one runs on elizabeth-hpc.
set -u
source "$HOME/projects/.build-env"
export P4EST_PREFIX="$HOME/.local/p4est-validation"
W="$1"
OUT="$2"
cd "$W" || exit 1
mkdir -p "$OUT"

cargo build --release --features mpi_backend \
  --bin bench_verification --bin p4est_multirank --bin restart_determinism \
  > "$OUT/build_mpi.log" 2>&1
rc=$?
echo "build_mpi rc=$rc" | tee "$OUT/exitcodes.txt"
[ $rc -ne 0 ] && exit 1

R="$OUT/results"
rm -rf "$R"; mkdir -p "$R"

run() {  # run <label> <np> <cmd...>
  local label="$1"; shift
  local np="$1"; shift
  mpirun --oversubscribe -np "$np" "$@" > "$OUT/$label.log" 2>&1
  local rc=$?
  echo "$label rc=$rc" >> "$OUT/exitcodes.txt"
}

B=target/release/bench_verification
run freestream_amr_np1 1 "$B" freestream-amr --out "$R"
run freestream_amr_np2 2 "$B" freestream-amr --out "$R"
run freestream_amr_np4 4 "$B" freestream-amr --out "$R"
run vortex_ranks_np1 1 "$B" vortex-ranks --out "$R"
run vortex_ranks_np2 2 "$B" vortex-ranks --out "$R"
run vortex_ranks_np4 4 "$B" vortex-ranks --out "$R"
# `--out` is new with the 2026-12-05 expect_cases conversion; the pre-conversion
# binaries take no arguments at all and ignore it, so the same invocation works
# on both trees and the before/after comparison stays a comparison.
run p4est_multirank_np1 1 target/release/p4est_multirank --out "$R"
run p4est_multirank_np2 2 target/release/p4est_multirank --out "$R"
run p4est_multirank_np4 4 target/release/p4est_multirank --out "$R"
run restart_determinism_np1 1 target/release/restart_determinism --out "$R"
run restart_determinism_np2 2 target/release/restart_determinism --out "$R"
echo "ALL DONE"
cat "$OUT/exitcodes.txt"
