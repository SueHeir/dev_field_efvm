#!/bin/bash
# The three default-feature bench_verification gates, run on a Mac mini through
# `mac-run`, with each gate's exit code captured directly (`cmd; echo $?`, never
# a pipe). Writes the transcript to stdout; redirect it to a log.
#
#   run_mac_gates.sh <tree> [<mac-run host>]
#
# `mac-run` ships the *current git worktree*, so the tree is `cd`-ed into first
# and must be a git checkout of its own (the before tree is a `git clone
# --local` of this one). The Macs have no p4est, so only the default-feature
# gates run here; `run_mpi_gates.sh` covers the rest on elizabeth-hpc.
set -u
TREE="$1"
HOST="${2:-auto}"
cd "$TREE" || exit 1
~/projects/fleet/bin/mac-run --host "$HOST" -- '
  set -u
  cargo build --release --example bench_verification || exit 1
  rm -rf proof-out; mkdir -p proof-out
  for g in freestream-uniform conservation conservation-control; do
    echo "=== GATE $g ==="
    ./target/release/examples/bench_verification "$g" --out proof-out
    echo "EXITCODE $g = $?"
  done
  echo "MACHOST=$(hostname -s) ARCH=$(uname -m)"
  rustc -V
'
echo "mac-run rc=$?"
