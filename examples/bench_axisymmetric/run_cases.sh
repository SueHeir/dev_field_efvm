#!/usr/bin/env bash
# Run a subset of the cone ladder in parallel on one host.
#   run_cases.sh <parallel-jobs> <case> [<case> ...]
# with each case "mach:theta_deg:nr".  Writes out/cone_m<M>_t<T>_n<N>.json and
# .log next to it.  Exits non-zero if any case exits non-zero.
set -u
jobs=$1; shift
mkdir -p examples/bench_axisymmetric/out
printf '%s\n' "$@" | xargs -P "$jobs" -I{} bash -c '
  IFS=: read -r m t n <<< "{}"
  o=examples/bench_axisymmetric/out/cone_m${m}_t${t}_n${n}
  rm -f "${o}.json.tmp"
  ./target/release/examples/bench_axisym_cone --mach "$m" --theta-deg "$t" --nr "$n" \
      --flux muscl_hllc --max-seconds 600 --json "${o}.json.tmp" > "${o}.log.tmp"  # committed, so stdout only
  rc=$?
  echo "case {} rc=$rc"
  # A crash leaves the record of an earlier run as it is.
  [ "$rc" -le 1 ] && mv "${o}.json.tmp" "${o}.json" && mv "${o}.log.tmp" "${o}.log" && exit "$rc"
  echo "FAIL case {}: no record" && exit 1
'
