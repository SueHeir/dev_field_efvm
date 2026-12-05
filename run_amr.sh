#!/usr/bin/env bash
# Build the p4est-enabled binary and run the AMR arm of the underexpanded-jet
# ladder. p4est is not available on the Mac minis, so the AMR arm runs on
# elizabeth-hpc while the uniform arm runs on a Mac (see README section 6).
set -u
source ~/projects/.build-env
cd /home/suehr/projects/worktrees/fleet-cfd-efvm-underexpanded-jet-machdisk
export CARGO_BUILD_JOBS=4
export P4EST_PREFIX="$HOME/.local/p4est-validation"
cargo build --release --features mpi_backend --bin underexpanded_jet || exit 1
OUT=examples/bench_underexpanded_jet/out/json
mkdir -p "$OUT"
run() {  # pr n cap
  local pr=$1 n=$2 cap=$3
  local lbl="pr${pr}_n${n}_amr"
  ./target/release/underexpanded_jet --pr "$pr" --cells-per-d "$n" --mesh amr --amr-levels 3 \
     --min-crossings 1.5 --max-crossings 3.0 --max-secs "$cap" \
     --out "$OUT/${lbl}.json" --label "$lbl" > "$OUT/${lbl}.log" 2>&1
  echo "rc=$? $lbl"
}
run 15   16 900 &
run 100  12 900 &
run 1000 6  1500 &
run 5000 4  1800 &
wait
echo "AMR DONE"
