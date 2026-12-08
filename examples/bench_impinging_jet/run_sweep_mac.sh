#!/usr/bin/env bash
# Run the bench_impinging_jet sweep on a Mac mini (split into arm a and arm b).
# Usage:
#   mac-run --pull examples/bench_impinging_jet/out/json -- \
#       'bash examples/bench_impinging_jet/run_sweep_mac.sh a'
#   mac-run --pull examples/bench_impinging_jet/out/json -- \
#       'bash examples/bench_impinging_jet/run_sweep_mac.sh b'
set -euo pipefail

ARM="${1:-all}"
OUT_DIR="examples/bench_impinging_jet/out/json"
mkdir -p "$OUT_DIR"

cargo build --release --example bench_impinging_jet
BIN="./target/release/examples/bench_impinging_jet"

run_case() {
    local id="$1"; shift
    echo "=== Running $id ==="
    "$BIN" --case-id "$id" --out "$OUT_DIR/${id}.json" --max-secs 300 "$@"
}

if [[ "$ARM" == "a" || "$ARM" == "all" ]]; then
    run_case pr1.42_freejet_n16 --free-jet --pr-exit 1.42 --cells-per-d 16
    run_case pr1.42_z1.96_n8    --pr-exit 1.42 --z-over-d 1.96 --cells-per-d 8
    run_case pr1.42_z1.96_n16   --pr-exit 1.42 --z-over-d 1.96 --cells-per-d 16
    run_case pr1.42_z1.96_n24   --pr-exit 1.42 --z-over-d 1.96 --cells-per-d 24
    run_case pr1.42_z5.00_n16   --pr-exit 1.42 --z-over-d 5.00 --cells-per-d 16
    run_case pr1.42_z7.32_n16   --pr-exit 1.42 --z-over-d 7.32 --cells-per-d 16
    run_case pr1.42_z10.00_n16  --pr-exit 1.42 --z-over-d 10.00 --cells-per-d 16
fi

if [[ "$ARM" == "b" || "$ARM" == "all" ]]; then
    run_case pr3.57_freejet_n16 --free-jet --pr-exit 3.57 --cells-per-d 16
    run_case pr3.57_z1.96_n8    --pr-exit 3.57 --z-over-d 1.96 --cells-per-d 8
    run_case pr3.57_z1.96_n16   --pr-exit 3.57 --z-over-d 1.96 --cells-per-d 16
    run_case pr3.57_z1.96_n24   --pr-exit 3.57 --z-over-d 1.96 --cells-per-d 24
    run_case pr3.57_z5.00_n16   --pr-exit 3.57 --z-over-d 5.00 --cells-per-d 16
    run_case pr3.57_z7.32_n16   --pr-exit 3.57 --z-over-d 7.32 --cells-per-d 16
    run_case pr3.57_z10.00_n16  --pr-exit 3.57 --z-over-d 10.00 --cells-per-d 16
fi

echo "=== Arm $ARM complete ==="
