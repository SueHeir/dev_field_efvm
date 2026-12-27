#!/usr/bin/env bash
# Run the bench_impinging_jet sweep on a Mac mini.
# Euler arms: a, b, all
# RANS (SST-Vm + Pope round-jet) arms: rans_a, rans_b, rans_c, rans_d, rans_ff_a, rans_ff_b, rans_all
# Usage:
#   mac-run --pull examples/bench_impinging_jet/out/json_rans -- \
#       'bash examples/bench_impinging_jet/run_sweep_mac.sh rans_a'
set -euo pipefail

ARM="${1:-all}"
MAX_SECS="${MAX_SECS:-600}"
MAX_SECS_FARFIELD="${MAX_SECS_FARFIELD:-2700}"
OUT_DIR="examples/bench_impinging_jet/out/json"
OUT_DIR_RANS="examples/bench_impinging_jet/out/json_rans"
mkdir -p "$OUT_DIR" "$OUT_DIR_RANS"

cargo build --release --example bench_impinging_jet
BIN="./target/release/examples/bench_impinging_jet"

run_case() {
    local id="$1"; shift
    echo "=== Running $id (euler) ==="
    # Plate cases average over 3 to 10 crossings; free jets stop when settled.
    local window=(--avg-from 3 --max-crossings 10 --max-secs 9000)
    [[ "$1" == "--free-jet" ]] && window=(--max-secs 300)
    "$BIN" --physics euler --case-id "$id" --out "$OUT_DIR/${id}.json" "${window[@]}" "$@"
}

run_rans_case() {
    local id="$1"; shift
    local cap="$1"; shift
    echo "=== Running $id (sst-pope, max_secs=${cap}) ==="
    "$BIN" --physics sst-pope --case-id "$id" --out "$OUT_DIR_RANS/${id}.json" --max-secs "$cap" "$@"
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

if [[ "$ARM" == "rans_a" || "$ARM" == "rans_all" ]]; then
    run_rans_case sst_pope_pr1.42_freejet_n16 "$MAX_SECS" --free-jet --pr-exit 1.42 --cells-per-d 16
    run_rans_case sst_pope_pr1.42_z1.96_n8    "$MAX_SECS" --pr-exit 1.42 --z-over-d 1.96 --cells-per-d 8
    run_rans_case sst_pope_pr1.42_z1.96_n16   "$MAX_SECS" --pr-exit 1.42 --z-over-d 1.96 --cells-per-d 16
    run_rans_case sst_pope_pr1.42_z1.96_n24   "$MAX_SECS" --pr-exit 1.42 --z-over-d 1.96 --cells-per-d 24
fi

if [[ "$ARM" == "rans_b" || "$ARM" == "rans_all" ]]; then
    run_rans_case sst_pope_pr1.42_z5.00_n16   "$MAX_SECS"          --pr-exit 1.42 --z-over-d 5.00 --cells-per-d 16
    run_rans_case sst_pope_pr1.42_z7.32_n16   "$MAX_SECS_FARFIELD" --pr-exit 1.42 --z-over-d 7.32 --cells-per-d 16
    run_rans_case sst_pope_pr1.42_z10.00_n16  "$MAX_SECS_FARFIELD" --pr-exit 1.42 --z-over-d 10.00 --cells-per-d 16
fi

if [[ "$ARM" == "rans_c" || "$ARM" == "rans_all" ]]; then
    run_rans_case sst_pope_pr3.57_freejet_n16 "$MAX_SECS" --free-jet --pr-exit 3.57 --cells-per-d 16
    run_rans_case sst_pope_pr3.57_z1.96_n8    "$MAX_SECS" --pr-exit 3.57 --z-over-d 1.96 --cells-per-d 8
    run_rans_case sst_pope_pr3.57_z1.96_n16   "$MAX_SECS" --pr-exit 3.57 --z-over-d 1.96 --cells-per-d 16
    run_rans_case sst_pope_pr3.57_z1.96_n24   "$MAX_SECS" --pr-exit 3.57 --z-over-d 1.96 --cells-per-d 24
fi

if [[ "$ARM" == "rans_d" || "$ARM" == "rans_all" ]]; then
    run_rans_case sst_pope_pr3.57_z5.00_n16   "$MAX_SECS"          --pr-exit 3.57 --z-over-d 5.00 --cells-per-d 16
    run_rans_case sst_pope_pr3.57_z7.32_n16   "$MAX_SECS_FARFIELD" --pr-exit 3.57 --z-over-d 7.32 --cells-per-d 16
    run_rans_case sst_pope_pr3.57_z10.00_n16  "$MAX_SECS_FARFIELD" --pr-exit 3.57 --z-over-d 10.00 --cells-per-d 16
fi

if [[ "$ARM" == "rans_ff_a" ]]; then
    run_rans_case sst_pope_pr1.42_z7.32_n16   "$MAX_SECS_FARFIELD" --pr-exit 1.42 --z-over-d 7.32 --cells-per-d 16
    run_rans_case sst_pope_pr1.42_z10.00_n16  "$MAX_SECS_FARFIELD" --pr-exit 1.42 --z-over-d 10.00 --cells-per-d 16
fi

if [[ "$ARM" == "rans_ff_b" ]]; then
    run_rans_case sst_pope_pr3.57_z7.32_n16   "$MAX_SECS_FARFIELD" --pr-exit 3.57 --z-over-d 7.32 --cells-per-d 16
    run_rans_case sst_pope_pr3.57_z10.00_n16  "$MAX_SECS_FARFIELD" --pr-exit 3.57 --z-over-d 10.00 --cells-per-d 16
fi

echo "=== Arm $ARM complete ==="
