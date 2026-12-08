#!/usr/bin/env bash
# p4est-AMR arm of the underexpanded-jet ladder, as it was actually run.
#
# p4est is not installed on either Mac mini, so this arm runs on elizabeth-hpc
# through the `sim` queue while the uniform arm runs on the Macs. Every record
# carries its own `host` and `arch`, and README section 6 states that gate 4
# (AMR vs. uniform) is therefore a cross-architecture comparison.
#
# One case per queue job, so the four run concurrently in the `sim` queue's
# slots rather than fighting for cores inside one job.
#
# Usage, from the worktree root:
#     bash examples/bench_underexpanded_jet/run_amr_arm.sh
set -u
source ~/projects/.build-env
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
cd "$ROOT"
export P4EST_PREFIX="${P4EST_PREFIX:-$HOME/.local/p4est-validation}"
export LD_LIBRARY_PATH="$P4EST_PREFIX/lib:${LD_LIBRARY_PATH:-}"
export CARGO_BUILD_JOBS=4
cargo build --release --features mpi_backend --example underexpanded_jet || { echo BUILD_FAILED; exit 1; }
OUT=examples/bench_underexpanded_jet/out/json
mkdir -p "$OUT"

# AMR runs at the finest spacing of each pressure ratio's ladder.
# pr  cells-per-d  wall-clock cap (s)
for spec in "15 16 600" "100 12 900" "1000 6 2100" "5000 4 2700"; do
  set -- $spec
  lbl="pr${1}_n${2}_amr"
  qsub -N "uxj-$lbl" -q sim -- bash -lc \
    "cd '$ROOT' && export P4EST_PREFIX='$P4EST_PREFIX' \
     LD_LIBRARY_PATH='$LD_LIBRARY_PATH' RAYON_NUM_THREADS=1 && \
     ./target/release/examples/underexpanded_jet --pr $1 --cells-per-d $2 --mesh amr \
       --amr-levels 3 --min-crossings 1.5 --max-crossings 3.0 --max-secs $3 \
       --out $OUT/$lbl.json --label $lbl > $OUT/$lbl.log 2>&1; echo \"rc=\$? $lbl\""
done
echo "AMR ARM SUBMITTED; poll with qstat"
