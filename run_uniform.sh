#!/usr/bin/env bash
# Uniform-mesh arm of the underexpanded-jet ladder.
#
# This normally goes to a Mac mini (mac-fleet rule). On 2026-12-05 mini-1 was
# unhealthy ("cargo -V failed/hung: timeout") and mini-2 had all four slots
# taken by other agents, so the arm was run on elizabeth-hpc instead. That is
# recorded in the README rather than hidden: it has the side benefit that both
# arms then run on one host, so gate 4 (AMR vs uniform) is no longer a
# cross-architecture comparison.
#
# The binary is the same one run_amr.sh builds (--features mpi_backend); the
# uniform mesh path does not use p4est, it just shares the executable.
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
  local lbl="pr${pr}_n${n}_uniform"
  ./target/release/underexpanded_jet --pr "$pr" --cells-per-d "$n" --mesh uniform \
     --min-crossings 1.5 --max-crossings 3.0 --max-secs "$cap" \
     --out "$OUT/${lbl}.json" --label "$lbl" > "$OUT/${lbl}.log" 2>&1
  echo "rc=$? $lbl"
}
run 15    8  900 &
run 15   12  900 &
run 15   16  900 &
run 100   6  900 &
run 100   8  900 &
run 100  12  900 &
run 1000  3 1500 &
run 1000  4 1500 &
run 1000  6 1500 &
run 5000  2 1800 &
run 5000  3 1800 &
run 5000  4 1800 &
wait
echo "UNIFORM DONE"
