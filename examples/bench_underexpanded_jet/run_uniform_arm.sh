#!/usr/bin/env bash
# Uniform-mesh arm of the underexpanded-jet ladder, as it was actually run.
#
# The arm goes to the Mac minis (mac-fleet rule). It is split in two halves so
# both Macs work at once: the six cheap cases plus p0/pa = 1000 at D*/h = 3 and 4
# on one host, and the four expensive cases (p0/pa = 1000 at D*/h = 6 and all of
# p0/pa = 5000) on the other. Each case is one single-threaded process, so eight
# at a time fits a 12-core M6 without oversubscription; `RAYON_NUM_THREADS=1`
# makes that explicit.
#
# This arm does NOT need p4est, so it builds on the default feature set. The AMR
# arm (run_amr_arm.sh) does need p4est and therefore runs on linux-x86_64.
#
# Usage, from the worktree root:
#     bash examples/bench_underexpanded_jet/run_uniform_arm.sh a    # cheap half
#     bash examples/bench_underexpanded_jet/run_uniform_arm.sh b    # costly half
# or, to drive both Macs at once (what the recorded run did):
#     MR=~/projects/fleet/bin/mac-run
#     $MR --host macos-arm64-a --wait 1200 --pull examples/bench_underexpanded_jet/out/json \
#         -- "bash examples/bench_underexpanded_jet/run_uniform_arm.sh a" &
#     $MR --host macos-arm64-b --wait 1200 --pull examples/bench_underexpanded_jet/out/json \
#         -- "bash examples/bench_underexpanded_jet/run_uniform_arm.sh b" &
#     wait
set -u
HALF=${1:-a}
export RAYON_NUM_THREADS=1
cargo build --release --example underexpanded_jet || { echo BUILD_FAILED; exit 1; }
OUT=examples/bench_underexpanded_jet/out/json
mkdir -p "$OUT"

# pr  cells-per-d  wall-clock cap (s)
run() {
  local pr=$1 n=$2 cap=$3 lbl="pr${1}_n${2}_uniform"
  ./target/release/examples/underexpanded_jet --pr "$pr" --cells-per-d "$n" --mesh uniform \
     --min-crossings 1.5 --max-crossings 3.0 --max-secs "$cap" \
     --out "$OUT/${lbl}.json" --label "$lbl" > "$OUT/${lbl}.log" 2>&1
  echo "rc=$? $lbl"
}

case "$HALF" in
  a) run 15 8 600 & run 15 12 600 & run 15 16 600 &
     run 100 6 600 & run 100 8 600 & run 100 12 900 &
     run 1000 3 1200 & run 1000 4 1200 & ;;
  b) run 1000 6 2100 & run 5000 2 1200 & run 5000 3 2100 & run 5000 4 2700 & ;;
  *) echo "usage: $0 [a|b]"; exit 64 ;;
esac
wait
echo "UNIFORM ARM $HALF DONE on ${MAC_RUN_HOST:-$(uname -s | sed 's/Darwin/macos/;s/Linux/linux/')-$(uname -m)}"
