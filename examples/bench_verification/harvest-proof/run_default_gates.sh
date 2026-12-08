#!/bin/bash
# Default-feature bench_verification gates, with exit codes captured directly.
set -u
source "$HOME/projects/.build-env"
TREE="$1"; OUT="$2"
cd "$TREE" || exit 1
mkdir -p "$OUT"
cargo build --release --example bench_verification > "$OUT/build_default.log" 2>&1
rc=$?
echo "build_default rc=$rc" > "$OUT/exitcodes_default.txt"
[ $rc -ne 0 ] && exit 1
R="$OUT/results_default"; rm -rf "$R"; mkdir -p "$R"
for g in freestream-uniform conservation conservation-control; do
  ./target/release/examples/bench_verification "$g" --out "$R" > "$OUT/default_$g.log" 2>&1
  echo "$g rc=$?" >> "$OUT/exitcodes_default.txt"
done
cat "$OUT/exitcodes_default.txt"
