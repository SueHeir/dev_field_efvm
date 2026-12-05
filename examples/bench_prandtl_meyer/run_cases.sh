#!/usr/bin/env bash
# bench_prandtl_meyer — case definitions and launcher.
#
#   run_cases.sh                 # print every case label
#   run_cases.sh m3_t20 grid_n96 # run those cases, serially, in this shell
#   PM_OUT=results_linux run_cases.sh m3_t20   # write somewhere else
#
# One process = one case; each writes results/<label>.json the moment it
# finishes. The sweep is split across the two Macs by launching several
# `mac-run` jobs concurrently, each given a subset of these labels — see the
# README's "Run strategy".
set -uo pipefail
cd "$(dirname "$0")/../.."
# Override with PM_OUT to write a second, parallel set (used to run the same
# sweep on x86_64 Linux as a cross-platform check without clobbering the Macs'
# committed results).
OUT="${PM_OUT:-examples/bench_prandtl_meyer/results}"
BIN="target/release/examples/bench_prandtl_meyer"

# label|kind|mach|theta_deg|nx|max_secs|extra
CASES="
m2_t10|matrix|2|10|192|1500|
m2_t20|matrix|2|20|192|1500|
m3_t10|matrix|3|10|192|1500|
m3_t20|matrix|3|20|192|1500|--dump-field
m5_t10|matrix|5|10|192|1500|
m5_t20|strong|5|20|192|1500|
grid_n48|ladder|3|20|48|300|
grid_n96|ladder|3|20|96|600|
grid_n384|ladder|3|20|384|3600|
shakedown_n64|shakedown|3|20|64|300|
m5_t20_minmod|diagnostic|5|20|192|1500|--limiter minmod
m5_t20_cfl02|diagnostic|5|20|192|1500|--cfl 0.2
"

if [ "$#" -eq 0 ]; then
  echo "$CASES" | awk -F'|' 'NF>1 {printf "%-14s %-10s M=%-3s theta=%-3s nx=%-4s cap=%ss\n", $1,$2,$3,$4,$5,$6}'
  exit 0
fi

rc=0
for want in "$@"; do
  line=$(echo "$CASES" | awk -F'|' -v w="$want" '$1==w {print; exit}')
  if [ -z "$line" ]; then
    echo "run_cases.sh: unknown case '$want'" >&2
    rc=64
    continue
  fi
  IFS='|' read -r label kind mach theta nx caps extra <<<"$line"
  echo "=== $label (kind=$kind M=$mach theta=$theta nx=$nx cap=${caps}s) ==="
  # shellcheck disable=SC2086
  "$BIN" --label "$label" --kind "$kind" --mach "$mach" --theta-deg "$theta" \
         --nx "$nx" --max-secs "$caps" --out "$OUT" $extra
  s=$?
  if [ "$s" -ne 0 ]; then
    echo "=== $label FAILED (exit $s) ==="
    rc=$s
  fi
done
exit $rc
