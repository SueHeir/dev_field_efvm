#!/usr/bin/env bash
# Run the declared cases of bench_oblique_shock, one process per case.
#
#   examples/bench_oblique_shock/run_matrix.sh                 # every case
#   examples/bench_oblique_shock/run_matrix.sh matrix          # one group
#   examples/bench_oblique_shock/run_matrix.sh ladder detach aspect
#   examples/bench_oblique_shock/run_matrix.sh ladder_m3_t20_n192
#   BENCH_BIN=/path/to/bench_oblique_shock examples/bench_oblique_shock/run_matrix.sh
#
# Arguments select by `group` or by exact `label` from cases.tsv. With no
# arguments every case runs, in file order.
#
# This script chooses NOTHING. Every M, theta, n_x, step budget and wall-clock
# cap comes from `cases.tsv`, which `size_cases.py` derives from the one landed
# measurement (results/onepoint_m3_t20_n64.json). Editing a budget means
# editing the sizing script, where the derivation is on the page.
#
# Properties that matter when this is killed half-way, which is how the three
# status-less attempts at this gate ended:
#
#   * one process per case, so the blast radius of a kill is one case;
#   * the binary writes results/<label>.json the moment its march ends, before
#     any analysis, so a case that finished is on disk even if the next one dies;
#   * a case that fails does NOT stop the sweep -- the remaining cases still run,
#     and the failure is reported in the summary and in this script's exit code;
#   * every case gets --max-secs from the table, so no single case can eat the
#     sweep. A case that hits it stops with stop_reason=wall_clock_cap, which
#     fails band B8. The cap is a backstop, never a result.
set -uo pipefail
cd "$(dirname "$0")/../.."
BENCH=examples/bench_oblique_shock
# Where the per-case JSONs land. Overridable ONLY so that a re-verification run
# can write beside the committed results instead of over them -- the committed
# numbers are evidence and a re-check must not be able to quietly replace them.
OUT=${OBLIQUE_OUT:-$BENCH/results}
TABLE=$BENCH/cases.tsv
mkdir -p "$OUT"

[ -f "$TABLE" ] || { echo "no $TABLE -- run size_cases.py first" >&2; exit 2; }

if [ -n "${BENCH_BIN:-}" ]; then
  cmd=("$BENCH_BIN")
else
  cmd=(cargo run --release --quiet --bin bench_oblique_shock --)
fi

want=("$@")
selected() {
  [ ${#want[@]} -eq 0 ] && return 0
  local w
  for w in "${want[@]}"; do [ "$w" = "$1" ] || [ "$w" = "$2" ] && return 0; done
  return 1
}

host=$(uname -n)
echo "=== bench_oblique_shock matrix on ${MAC_RUN_HOST:-$host} ($(uname -m)) ==="
echo "=== table: $TABLE   selection: ${want[*]:-ALL} ==="

ok=0; bad=0; failed=()
t0=$SECONDS
while IFS=$'\t' read -r group label mach theta nx steps cap ny_override; do
  case "$group" in '#'*|group|'') continue;; esac
  selected "$group" "$label" || continue
  # There is ONE mesh rule, so there is nothing to select. The only per-case
  # mesh knob is `ny_override`: '-' means ny comes from the declared row count
  # (every gated case), an integer means --ny N, which varies dx/dy at fixed
  # (M, theta, nx) and is the cell-aspect-ratio arm. Never chosen here.
  [ -n "${ny_override:-}" ] || { echo "no ny_override column for $label in $TABLE" >&2; exit 2; }
  # Built up as one array rather than with a conditional `"${maybe[@]}"`:
  # macOS ships bash 3.2, where expanding an EMPTY array under `set -u` is an
  # unbound-variable error, and every gated case has an empty one.
  argv=("${cmd[@]}" --label "$label" --mach "$mach" --theta-deg "$theta" --nx "$nx"
        --steps "$steps" --max-secs "$cap" --beta-every 250 --dump-field)
  [ "$ny_override" = "-" ] || argv+=(--ny "$ny_override")
  argv+=(--out "$OUT")
  echo
  echo "--- $label: M=$mach theta=$theta deg nx=$nx steps=$steps cap=${cap}s ny_override=$ny_override ---"
  c0=$SECONDS
  "${argv[@]}" 2>&1 | tee "$OUT/$label.log"
  rc=${PIPESTATUS[0]}
  echo "--- $label exit=$rc  $((SECONDS-c0))s wall ---"
  if [ "$rc" -eq 0 ]; then ok=$((ok+1)); else bad=$((bad+1)); failed+=("$label(rc=$rc)"); fi
done < "$TABLE"

echo
echo "=== $ok case(s) ran, $bad failed, $((SECONDS-t0))s total ==="
[ "$bad" -eq 0 ] || { echo "failed: ${failed[*]}"; exit 1; }
