#!/usr/bin/env bash
# Old-against-new driver for the TimeTarget / bench-recorder harvest.
#
#   docs/migrations/verify-time-target.sh cheap   # the four cfd_solver gates + the
#                                                 # two convergence binaries
#   docs/migrations/verify-time-target.sh blast   # the whole 15-case blast-waves
#                                                 # matrix, then --gate
#
# Run it through mac-run from the SAME worktree at two commits that differ only
# in the call sites, pull `verify-out/` back, and diff the two trees. Every
# command's exit code is captured directly (no pipes), and printed, so a failure
# is visible rather than swallowed.
set -uo pipefail
cd "$(dirname "$0")/../.."
PHASE="${1:?usage: verify-time-target.sh cheap|blast}"
OUT="verify-out/$PHASE"
mkdir -p "$OUT"
echo "HOST: ${MAC_RUN_HOST:-$(hostname)}  ARCH: $(uname -m)  PHASE: $PHASE"

run() { # run <logname> <cmd...>
  local name="$1"; shift
  echo "--- $name: $*"
  "$@" > "$OUT/$name.log" 2>&1
  local rc=$?
  echo "RC $name = $rc" | tee -a "$OUT/exit-codes.txt"
  return 0
}

: > "$OUT/exit-codes.txt"

if [ "$PHASE" = cheap ]; then
  run build cargo build --release --workspace --bins --tests
  for t in sod_exact_convergence isentropic_vortex_convergence \
           isentropic_vortex_muscl_convergence poiseuille_channel_validation; do
    run "test_$t" cargo test --release -p cfd_solver --test "$t" -- --nocapture
  done
  run bin_isentropic_vortex cargo run --release -p dev_field_efvm \
      --example isentropic_vortex -- examples/isentropic_vortex/config.toml
  run bin_periodic_advected_pulse cargo run --release -p dev_field_efvm \
      --example periodic_advected_pulse -- examples/periodic_advected_pulse/config.toml
fi

if [ "$PHASE" = blast ]; then
  BW=examples/bench_blast_waves
  run build cargo build --release -p dev_field_efvm --example blast_waves
  rm -rf "$BW/out"
  # The three heavy reference levels first, backgrounded, then the twelve cheap
  # ladder cases; `wait` collects every exit code.
  pids=(); names=()
  for n in 3200 6400 12800; do
    ( cargo run --release -p dev_field_efvm --example blast_waves -- \
        "$BW/config.toml" --case muscl_rk3:$n > "$OUT/case_muscl_rk3_$n.log" 2>&1 ) &
    pids+=($!); names+=("case_muscl_rk3_$n")
  done
  for s in hllc1 muscl_rk3 rusanov1; do
    for n in 200 400 800 1600; do
      ( cargo run --release -p dev_field_efvm --example blast_waves -- \
          "$BW/config.toml" --case $s:$n > "$OUT/case_${s}_$n.log" 2>&1 ) &
      pids+=($!); names+=("case_${s}_$n")
    done
  done
  for i in "${!pids[@]}"; do
    wait "${pids[$i]}"; echo "RC ${names[$i]} = $?" | tee -a "$OUT/exit-codes.txt"
  done
  run gate cargo run --release -p dev_field_efvm --example blast_waves -- \
      "$BW/config.toml" --gate
  cp -R "$BW/out" "$OUT/out"
fi

echo "=== exit codes ($PHASE) ==="
cat "$OUT/exit-codes.txt"
