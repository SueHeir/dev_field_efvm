#!/bin/bash
# NOTE (per-bench-registries, 2026-12-05): the example binaries moved from
# `[[bin]]` to cargo EXAMPLE targets, so `--bin <name>` is `--example <name>`
# and the artefact is `target/release/examples/<name>`. This script is rewritten
# so it still RUNS; the logs committed beside it were produced by the `--bin`
# form on the tree of their date and are left exactly as they were recorded.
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
  --example bench_verification --example p4est_multirank --example restart_determinism \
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

B=target/release/examples/bench_verification
run freestream_amr_np1 1 "$B" freestream-amr --out "$R"
run freestream_amr_np2 2 "$B" freestream-amr --out "$R"
run freestream_amr_np4 4 "$B" freestream-amr --out "$R"
run vortex_ranks_np1 1 "$B" vortex-ranks --out "$R"
run vortex_ranks_np2 2 "$B" vortex-ranks --out "$R"
run vortex_ranks_np4 4 "$B" vortex-ranks --out "$R"
run p4est_multirank_np1 1 target/release/examples/p4est_multirank
run p4est_multirank_np2 2 target/release/examples/p4est_multirank
run p4est_multirank_np4 4 target/release/examples/p4est_multirank
run restart_determinism_np1 1 target/release/examples/restart_determinism
run restart_determinism_np2 2 target/release/examples/restart_determinism
echo "ALL DONE"
cat "$OUT/exitcodes.txt"
