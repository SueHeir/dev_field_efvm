#!/usr/bin/env bash
# Run the bench_rodrigues2024_mars_plate sweep on the Mac mini fleet.
#
# Full matrix: 6 altitudes (h/De = 10, 8, 5, 4, 3, 2) x 3 grids (8, 16, 24 cells/De)
# = 18 runs, plus 2-D time-averaged field dumps on the finest (n=24) grid for
# shock-structure comparison against Rodrigues et al. (2024) Fig. 3 PLIF images.
#
# Split into 4 balanced arms (a, b, c, d) so macos-arm64-a and macos-arm64-b can run
# concurrently across slots.
#
# Usage:
#   mac-run --host auto --pull examples/bench_rodrigues2024_mars_plate/out -- \
#       'bash examples/bench_rodrigues2024_mars_plate/run_sweep_mac.sh a'
set -euo pipefail

ARM="${1:-all}"
OUT_DIR="examples/bench_rodrigues2024_mars_plate/out/json"
FIELD_DIR="examples/bench_rodrigues2024_mars_plate/out/fields"
mkdir -p "$OUT_DIR" "$FIELD_DIR"

cargo build --release --example bench_rodrigues2024_mars_plate
BIN="./target/release/examples/bench_rodrigues2024_mars_plate"

run_case() {
    local hd="$1"
    local n="$2"
    local max_secs="$3"
    local dump="${4:-no}"
    local id
    id=$(printf "h%02d_n%02d" "$hd" "$n")
    echo "=== Running $id (h/De=$hd, cells/De=$n, cap=${max_secs}s) ==="
    if [[ "$dump" == "yes" ]]; then
        "$BIN" --case-id "$id" --h-over-de "$hd" --cells-per-de "$n" \
            --max-secs "$max_secs" \
            --out "$OUT_DIR/${id}.json" \
            --dump-field "$FIELD_DIR/${id}_field.json"
    else
        "$BIN" --case-id "$id" --h-over-de "$hd" --cells-per-de "$n" \
            --max-secs "$max_secs" \
            --out "$OUT_DIR/${id}.json"
    fi
}

# Arm a: h/De = 10 (all 3 grids; heaviest single altitude)
if [[ "$ARM" == "a" || "$ARM" == "all" ]]; then
    run_case 10 8  180  no
    run_case 10 16 480  no
    run_case 10 24 1200 yes
fi

# Arm b: h/De = 8 (all 3 grids; second heaviest altitude)
if [[ "$ARM" == "b" || "$ARM" == "all" ]]; then
    run_case 8  8  180  no
    run_case 8  16 420  no
    run_case 8  24 1000 yes
fi

# Arm c: h/De = 5 and 4 (all 3 grids each)
if [[ "$ARM" == "c" || "$ARM" == "all" ]]; then
    run_case 5  8  180 no
    run_case 5  16 360 no
    run_case 5  24 720 yes
    run_case 4  8  180 no
    run_case 4  16 360 no
    run_case 4  24 720 yes
fi

# Arm d: h/De = 3 and 2 (all 3 grids each)
if [[ "$ARM" == "d" || "$ARM" == "all" ]]; then
    run_case 3  8  180 no
    run_case 3  16 300 no
    run_case 3  24 600 yes
    run_case 2  8  180 no
    run_case 2  16 300 no
    run_case 2  24 600 yes
fi

echo "=== Arm $ARM complete ==="
