#!/bin/bash
# NOTE (per-bench-registries, 2026-12-05): the example binaries moved from
# `[[bin]]` to cargo EXAMPLE targets, so `--bin <name>` is `--example <name>`
# and the artefact is `target/release/examples/<name>`. This script is rewritten
# so it still RUNS; the logs committed beside it were produced by the `--bin`
# form on the tree of their date and are left exactly as they were recorded.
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
