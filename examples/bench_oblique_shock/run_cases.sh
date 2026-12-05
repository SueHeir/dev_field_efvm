#!/usr/bin/env bash
# Run one or more named bench_oblique_shock cases, in order, writing one JSON
# result per case the moment it finishes. Designed to be split across hosts:
# each invocation is independent, so a timeout only loses the case in flight.
#
#   examples/bench_oblique_shock/run_cases.sh grid_n256 m3_t20
#
# Case definitions live in CASES below:
#   label|kind|mach|theta_deg|nx|max_ft|max_steps|max_secs|extra
#
# The caps that normally fire are max_ft and max_steps, both deterministic and
# reproducible on any host. max_secs is a safety net; if it fires the case is a
# FAIL in sweep.py, because a wall-clock-truncated result is not reproducible.
set -uo pipefail
cd "$(dirname "$0")/../.."
OUT=examples/bench_oblique_shock/results
BIN=${BENCH_BIN:-}
RESID_DROP=${RESID_DROP:-1e-4}
MIN_STEPS=${MIN_STEPS:-200}

CASES=$(cat <<'TBL'
diag_n64|diagnostic|3|20|64|400|400000|3600|--beta-every 500
grid_n64|gated_grid|3|20|64|20|60000|1800|--beta-every 500
grid_n128|gated_grid|3|20|128|20|60000|1800|--beta-every 1000
grid_n256|gated_grid|3|20|256|20|60000|3600|--beta-every 2000
grid_n384|gated_grid|3|20|384|20|60000|5400|--dump-field --beta-every 3000
m2_t10|matrix|2|10|192|20|60000|3600|
m2_t20|matrix|2|20|192|20|60000|3600|
m3_t10|matrix|3|10|192|20|60000|3600|
m3_t20|matrix|3|20|192|20|60000|3600|
m5_t10|matrix|5|10|192|20|60000|3600|
m5_t20|matrix|5|20|192|20|60000|3600|
neardetach_m2_t22|near_detachment|2|22|192|20|60000|3600|--dump-field
TBL
)

mkdir -p "$OUT"
rc_all=0
for want in "$@"; do
  line=$(printf '%s\n' "$CASES" | awk -F'|' -v w="$want" '$1==w')
  if [ -z "$line" ]; then echo "unknown case '$want'" >&2; rc_all=64; continue; fi
  IFS='|' read -r label kind mach theta nx maxft maxsteps maxs extra <<<"$line"
  echo "=== $label (M=$mach theta=$theta nx=$nx caps: ${maxft} FT / ${maxsteps} steps / ${maxs}s) ==="
  if [ -n "$BIN" ]; then
    cmd=("$BIN")
  else
    cmd=(cargo run --release --quiet --bin bench_oblique_shock --)
  fi
  "${cmd[@]}" --label "$label" --kind "$kind" --mach "$mach" --theta-deg "$theta" \
      --nx "$nx" --max-ft "$maxft" --max-steps "$maxsteps" --max-secs "$maxs" \
      --resid-drop "$RESID_DROP" --min-steps "$MIN_STEPS" --out "$OUT" ${extra:+$extra}
  rc=$?
  echo "--- $label exit=$rc ---"
  [ "$rc" -eq 0 ] || rc_all=$rc
done
exit "$rc_all"
