#!/usr/bin/env bash
# Run THE one case of bench_oblique_shock: M = 3, theta = 20 deg, n_x = 64,
# a fixed 8000-step RK3 budget. One case, one JSON, no table and no sweep.
#
#   examples/bench_oblique_shock/run_case.sh
#   BENCH_BIN=/path/to/bench_oblique_shock examples/bench_oblique_shock/run_case.sh
#
# Deliberately NOT parameterised. The three previous attempts at this gate each
# had a case table, and each died before reporting; this attempt has one case so
# that there is nothing to leave half-finished. Overriding the physics means
# calling the binary directly, which is then obviously not this gate.
set -uo pipefail
cd "$(dirname "$0")/../.."
OUT=examples/bench_oblique_shock/results
mkdir -p "$OUT"

LABEL=onepoint_m3_t20_n64
MACH=3
THETA=20
NX=64
STEPS=8000
BETA_EVERY=250

if [ -n "${BENCH_BIN:-}" ]; then
  cmd=("$BENCH_BIN")
else
  cmd=(cargo run --release --quiet --example bench_oblique_shock --)
fi

echo "=== $LABEL (M=$MACH theta=$THETA nx=$NX, fixed budget $STEPS RK3 steps) ==="
# --mesh-sizing legacy-clamped: this is the case PR #31 landed, and its
# committed JSON was produced under the old (clamped, dy = dx) mesh rule. Pinning
# it here keeps `run_case.sh` a reproduction of that result rather than a
# different run under the same label. The M = 3, theta = 20 deg point was never
# on the 24-row floor, so the fixed rule changes nothing physical here -- but it
# does change the mesh, and a reproduction must not do that.
"${cmd[@]}" --label "$LABEL" --mach "$MACH" --theta-deg "$THETA" --nx "$NX" \
    --steps "$STEPS" --beta-every "$BETA_EVERY" --dump-field \
    --mesh-sizing legacy-clamped --out "$OUT"
rc=$?
echo "--- $LABEL exit=$rc ---"
exit "$rc"
