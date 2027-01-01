#!/usr/bin/env bash
# Run the rank-seam, immersed-body and unusable-state tests on 1, 2 and 4 ranks.
#
# Usage: rank-seam-tests.sh [--forest]
#   --forest  also run the p4est MUSCL seam and slope order tests (needs p4est; see P4EST_PREFIX).
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

# Prints the path of the one test binary built for package $1, test $2, features $3.
build_test() {
  cargo test --locked --release --no-run --message-format=json \
    -p "$1" --test "$2" --features "$3" |
    python3 -I -c '
import json, sys
paths = [m["executable"] for m in map(json.loads, sys.stdin)
         if m.get("reason") == "compiler-artifact"
         and m["target"]["name"] == sys.argv[1] and m.get("executable")]
assert len(paths) == 1, paths
print(paths[0])' "$2"
}

# Runs test binary $1 under mpirun on each rank count.
run_ranks() {
  for np in 1 2 4; do
    echo "== $(basename "$1") on $np rank(s)"
    # Ranks that may share a processor must yield it while they wait for each other.
    OMPI_MCA_mpi_yield_when_idle=$((np >= $(nproc))) timeout 900 mpirun --oversubscribe -np "$np" "$1" --test-threads=1 --nocapture
  done
}

for name in rank_seam_conservation cfl_rejects_unusable_state; do
  binary=$(build_test field_efvm_solver "$name" mpi_backend)
  run_ranks "$binary"
done
for name in unusable_state_is_diverged local_step_transport; do
  binary=$(build_test field_efvm_steady "$name" mpi_backend)
  run_ranks "$binary"
done
for name in solid_mask_before_cfl body_rank_seam body_faces_do_not_leak exact_forces curved_walls_are_sealed \
  nozzle_on_sphere nozzle_gas positivity_default_with_body slope_order time_step_order; do
  binary=$(build_test field_efvm_ibm "$name" mpi_backend)
  run_ranks "$binary"
done
binary=$(build_test dev_field_efvm immersed_loads_rank_seam mpi_uniform)
run_ranks "$binary"

if [ "${1:-}" = "--forest" ]; then
  forest=$(build_test test_cfd p4est_muscl_rank_seam mpi_backend)
  ref=$(mktemp -d)
  trap 'rm -r -- "$ref"' EXIT
  export SEAM_FOREST_REF="$ref/one_rank.bin"
  run_ranks "$forest"
  run_ranks "$(build_test test_cfd p4est_slope_order mpi_backend)"
fi
