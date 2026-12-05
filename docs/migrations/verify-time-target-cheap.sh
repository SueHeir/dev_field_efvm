#!/usr/bin/env bash
# Old-against-new for the cheap TimeTarget call sites.
#
#   verify-time-target-cheap.sh <tree-root> <out-dir> <label>
#
# Runs, in `<tree-root>`, every gate the TimeTarget harvest touched that finishes
# in minutes, writing one log per gate into `<out-dir>` and one `exit-codes.txt`
# with every command's exit code captured DIRECTLY (no pipes, so no exit status
# is ever swallowed by a `tail`).
#
# Point it at this worktree for the NEW side and at a `git archive origin/main`
# checkout for the OLD side, on the SAME host, and diff the two output trees.
set -uo pipefail
TREE="${1:?usage: verify-time-target-cheap.sh <tree-root> <out-dir> <label>}"
OUT="${2:?}"
LABEL="${3:?}"
mkdir -p "$OUT"
cd "$TREE"
echo "LABEL: $LABEL"
echo "TREE:  $TREE"
echo "HOST:  $(hostname)   ARCH: $(uname -m)   DATE: $(date -u +%FT%TZ)"
: > "$OUT/exit-codes.txt"

run() { # run <logname> <cmd...>
  local name="$1"; shift
  echo "--- $name: $*"
  "$@" > "$OUT/$name.log" 2>&1
  local rc=$?
  echo "RC $name = $rc" >> "$OUT/exit-codes.txt"
  echo "RC $name = $rc"
}

run build cargo build --release --workspace --bins --tests

for t in sod_exact_convergence isentropic_vortex_convergence \
         isentropic_vortex_muscl_convergence; do
  run "test_$t" cargo test --release -p cfd_solver --test "$t" -- --nocapture
done

run bin_isentropic_vortex cargo run --release -p dev_field_efvm \
    --example isentropic_vortex -- examples/isentropic_vortex/config.toml
run bin_periodic_advected_pulse cargo run --release -p dev_field_efvm \
    --example periodic_advected_pulse -- examples/periodic_advected_pulse/config.toml

# Only the new tree has these; they are the harvest's own unit tests.
if [ -f crates/cfd_solver/tests/time_target_landing.rs ]; then
  run test_time_target_landing cargo test --release -p cfd_solver \
      --test time_target_landing -- --nocapture
  run test_time_target_unit cargo test --release -p cfd_solver \
      --lib time_target -- --nocapture
  run test_bench_unit cargo test --release -p cfd_output -- --nocapture
fi

echo "=== exit codes ($LABEL) ==="
cat "$OUT/exit-codes.txt"
