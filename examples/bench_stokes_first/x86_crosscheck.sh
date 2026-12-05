#!/usr/bin/env bash
# Re-run every ladder level of bench_stokes_first on x86_64-unknown-linux-gnu,
# so the committed aarch64-apple-darwin digits have a second-architecture
# witness. Writes into out/x86/; nothing here is gated by sweep.py, which
# scores out/json/ only. Compared digit-for-digit in README section 7.4.
#
# Three groups:
#   space_*      the gate-1 wall-normal ladder, as committed
#   time_ny32_*  the SUPERSEDED temporal ladder, so the exact numbers in
#                out/superseded_ny32/ (and the 3.9e-13 round-off floor that
#                made gate 2 fail) can be checked against a second target
#   time_ny16_*  the re-shaped temporal ladder this PR gates
set -u
cd "$(dirname "$0")/../.."
BIN=./target/release/bench_stokes_first
# `OUT=<dir>` sends the records elsewhere, which is how the same 17 levels get
# re-run at a later revision without overwriting the committed witness.
OUT=${OUT:-examples/bench_stokes_first/out/x86}
mkdir -p "$OUT"
rc=0
run() { echo "[x86] $*"; "$BIN" "$@" || rc=1; }
for ny in 64 128 256 512; do
  run --mode profile --ny "$ny" --max-secs 2400 --out "$OUT/profile_ny${ny}.json"
done
for k in 120 240 480 960 1920 3840; do
  run --mode profile --ny 32 --steps-t1 "$k" --max-secs 900 \
      --out "$OUT/time_ny32_k$(printf %05d "$k").json"
done
for k in 60 120 240 480 960 1920; do
  run --mode profile --ny 16 --steps-t1 "$k" --max-secs 900 \
      --out "$OUT/time_ny16_k$(printf %05d "$k").json"
done
run --mode thickness --ny 512 --samples 9 --max-secs 2400 \
    --out "$OUT/thickness_ny512.json"
exit $rc
