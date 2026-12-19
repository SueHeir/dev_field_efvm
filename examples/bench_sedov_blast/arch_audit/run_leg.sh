#!/usr/bin/env bash
# Run bench_sedov_blast cases into a chosen directory, optionally with the raw
# (sector, shell) accumulator dump switched on.
#
#   run_leg.sh --out-dir <dir rel. to repo root> [--dump] <case> [case ...]
#
# Two legs run on two architectures with --dump are what the contour/ray
# comparability claim rests on; the dump is what separates a difference in the
# solution field from a difference in which cell landed in which bin.
# Case flags are kept identical to sweep.py's COMMANDS, including --max-secs.
set -euo pipefail
outdir=""
dump=0
while [ $# -gt 0 ]; do
  case "$1" in
    --out-dir) outdir="$2"; shift 2;;
    --dump) dump=1; shift;;
    *) break;;
  esac
done
[ -n "$outdir" ] || { echo "usage: run_leg.sh --out-dir <dir> [--dump] <case>..." >&2; exit 2; }
[ $# -gt 0 ] || { echo "no cases given" >&2; exit 2; }

root="$(cd "$(dirname "$0")/../../.." && pwd)"
cd "$root"
mkdir -p "$outdir"

cargo build --release --bin bench_sedov_blast

flags_for() {
  case "$1" in
    hllc_n100)      echo "--n 100 --mesh uniform --flux hllc1 --rdep-cells 4";;
    hllc_n200)      echo "--n 200 --mesh uniform --flux hllc1 --rdep-cells 4";;
    hllc_n400)      echo "--n 400 --mesh uniform --flux hllc1 --rdep-cells 4";;
    hllc_n800)      echo "--n 800 --mesh uniform --flux hllc1 --rdep-cells 4";;
    muscl_n400)     echo "--n 400 --mesh uniform --flux muscl_hllc_rk3 --rdep-cells 4 --cfl 0.30";;
    ugen_n200)      echo "--n 200 --mesh uniform-generic --flux hllc1 --rdep-cells 4";;
    ugen_n400)      echo "--n 400 --mesh uniform-generic --flux hllc1 --rdep-cells 4";;
    amr_n400)       echo "--n 400 --mesh amr --flux hllc1 --rdep-cells 4 --amr-radius 0.85";;
    amr_n400_noref) echo "--n 400 --mesh amr --flux hllc1 --rdep-cells 4 --amr-radius 0.0";;
    rdep2_n200)     echo "--n 200 --mesh uniform --flux hllc1 --rdep-cells 2";;
    rdep8_n200)     echo "--n 200 --mesh uniform --flux hllc1 --rdep-cells 8";;
    rdepfix_n200)   echo "--n 200 --mesh uniform --flux hllc1 --rdep-abs 0.05";;
    rdepfix_n400)   echo "--n 400 --mesh uniform --flux hllc1 --rdep-abs 0.05";;
    *) echo "unknown case $1" >&2; exit 2;;
  esac
}

for c in "$@"; do
  echo "=== $c -> $outdir"
  if [ "$dump" = 1 ]; then
    export SEDOV_DUMP_SECTORS="$outdir/${c}.sectors"
  else
    unset SEDOV_DUMP_SECTORS
  fi
  ./target/release/bench_sedov_blast \
      --label "$c" $(flags_for "$c") --max-secs 3600 \
      --out "$outdir/${c}.json"
done
echo "=== done: $* -> $outdir"
