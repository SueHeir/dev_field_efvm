#!/usr/bin/env bash
# Run the (point x option) matrix of bench_expansion_positivity.
#
# Seven points, swept in two directions THROUGH the strength of the failure
# bench_prandtl_meyer withheld (M1 = 5, theta = 20 deg, p1/p2 = 23.94): turn
# angle at fixed M1, and M1 at fixed turn. Three points are weaker, one IS it,
# three are stronger -- up to p1/p2 = 372.6, 15.6x past it.
#
# Six options: {conserved, primitive, characteristic} x {clip off, clip on}.
# `conserved` with the clip off was the default scheme when the record was made and is the baseline.
#
# Every run has a wall-clock cap, so the matrix cannot outrun its budget; a run
# that hits it is recorded with stop_reason = wall_clock_cap, which is NOT a
# positivity pass and is judged INCOMPLETE by sweep.py.
#
# Exit codes of individual runs are deliberately NOT aggregated into a verdict:
# a non-zero exit means that one (point, option) went non-physical, which for
# the baseline at f_m5_t20 is the EXPECTED result and the whole point of the
# matrix. `sweep.py` judges.
#
#   ./run_cases.sh                 # the whole 42-run matrix, 6 at a time
#   ./run_cases.sh -j 2            # ... 2 at a time
#   ./run_cases.sh -- f_m5_t20     # only the points named
#
# Written for bash 3.2 (the macOS system bash): no `wait -n`, no associative
# arrays, and the concurrency semaphore is a `jobs -rp` poll.
set -uo pipefail

JOBS=6
if [ "${1:-}" = "-j" ]; then JOBS="$2"; shift 2; fi
if [ "${1:-}" = "--" ]; then shift; fi

BIN=target/release/examples/bench_expansion_positivity
OUT=examples/bench_expansion_positivity/results
NX=${NX:-96}
MAX_FT=${MAX_FT:-3.0}
MAX_SECS=${MAX_SECS:-240}

# label  M1  theta_deg   # p1/p2 (exact; the binary prints and records it)
POINTS="
w1_m3_t20 3 20
w2_m5_t10 5 10
w3_m5_t15 5 15
f_m5_t20 5 20
p1_m5_t25 5 25
p2_m5_t30 5 30
p3_m8_t20 8 20
"
OPTIONS="conserved primitive characteristic conserved_clip primitive_clip characteristic_clip"

[ -x "$BIN" ] || { echo "missing $BIN -- cargo build --release --example bench_expansion_positivity" >&2; exit 64; }
mkdir -p "$OUT" "$OUT/logs"

echo "bench_expansion_positivity: nx=$NX max_ft=$MAX_FT max_secs=$MAX_SECS, $JOBS at a time"
started=0
begin="$OUT/logs/.begin"
touch "$begin"
sleep 1 # some shells compare file times in whole seconds
# NOT `echo "$POINTS" | while read`: a pipeline puts the loop in a SUBSHELL, so
# the background runs are that subshell's children and the `wait` below -- which
# runs in the parent -- returns without waiting for them. The first run of this
# matrix lost 2 of 42 cells exactly that way (the enclosing job exited and took
# the two still-running children with it). A here-string keeps the loop in this
# shell, so `wait` waits for every run and `started` is visible afterwards.
while read -r label mach theta; do
  [ -n "${label:-}" ] || continue
  if [ $# -gt 0 ]; then
    want=0
    for a in "$@"; do [ "$a" = "$label" ] && want=1; done
    [ "$want" = 1 ] || continue
  fi
  for opt in $OPTIONS; do
    # Semaphore: never more than $JOBS runs in flight.
    while [ "$(jobs -rp | wc -l | tr -d ' ')" -ge "$JOBS" ]; do sleep 1; done
    (
      log="$OUT/logs/${label}__${opt}.log"
      "$BIN" --label "$label" --option "$opt" --mach "$mach" --theta-deg "$theta" \
          --nx "$NX" --max-ft "$MAX_FT" --max-secs "$MAX_SECS" --out "$OUT" > "$log" 2>&1
      printf '%-12s %-22s rc=%s\n' "$label" "$opt" "$?"
    ) &
    started=$((started + 1))
    launched="${launched:-} ${label}__${opt}"
  done
done <<< "$POINTS"
wait
rc=0
for c in ${launched:-}; do
  [ "$OUT/$c.json" -nt "$begin" ] || { echo "FAIL $c: not written by this run"; rc=1; }
done
rm -f "$begin"
echo "done: $(ls -1 "$OUT"/*.json 2>/dev/null | wc -l | tr -d ' ') result files in $OUT"
exit "$rc"
