#!/usr/bin/env bash
# The twelve cheap bench_blast_waves ladder cases, run in <tree> and copied to
# <out>. Exit codes captured directly. The three reference levels (3200/6400/
# 12800) are NOT run here: they are ~1200 s each and the point of this phase is
# the bit-identity check on the case CSVs, which the twelve cheap cases settle.
set -uo pipefail
TREE="${1:?usage: verify-blast-cheap.sh <tree-root> <out-dir> <label>}"
OUT="${2:?}"; LABEL="${3:?}"
mkdir -p "$OUT"
cd "$TREE"
BW=examples/bench_blast_waves
echo "LABEL: $LABEL  TREE: $TREE  HOST: $(hostname)  ARCH: $(uname -m)"
: > "$OUT/exit-codes.txt"
cargo build --release -p dev_field_efvm --example blast_waves > "$OUT/build.log" 2>&1
echo "RC build = $?" | tee -a "$OUT/exit-codes.txt"
rm -rf "$BW/out"
pids=(); names=()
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
mkdir -p "$OUT/out"
cp -R "$BW/out/." "$OUT/out/" 2>/dev/null
echo "=== exit codes ($LABEL) ==="; cat "$OUT/exit-codes.txt"
