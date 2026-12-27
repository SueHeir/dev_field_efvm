#!/usr/bin/env bash
# Re-run the three sibling benchmarks READ-ONLY under each reconstruction
# option, so this PR can say what the fix would do to gates it must not edit.
#
# bench_prandtl_meyer, bench_riemann_suite and bench_carbuncle are owned by
# concurrent goals. This script does not touch one byte of their directories:
# every output lands under examples/bench_expansion_positivity/crossruns/, and
# the option is selected through the documented CFD_RECONSTRUCTION /
# CFD_POSITIVITY_CLIP escape hatch (read in exactly one place,
# `MusclPlugin::build`) rather than by editing their sources.
#
#   ./crossrun.sh pm    -j 6     # bench_prandtl_meyer: 6 matrix points x 6 options
#   ./crossrun.sh rs             # bench_riemann_suite: the whole gate x 6 options
#   ./crossrun.sh cb    -j 6     # bench_carbuncle:     4 cylinder cases x 6 options
#   ./crossrun.sh cb-no-slip -j 6  # the same with a no-slip cylinder wall
#
# Written for bash 3.2 (macOS system bash): no `wait -n`, no associative arrays.
set -uo pipefail
cd "$(dirname "$0")/../.."

GROUP="${1:?usage: crossrun.sh pm|rs|cb|cb-no-slip [-j N]}"; shift
JOBS=6
if [ "${1:-}" = "-j" ]; then JOBS="$2"; shift 2; fi

ROOT=examples/bench_expansion_positivity/crossruns
OPTIONS="conserved primitive characteristic conserved_clip primitive_clip characteristic_clip"

# Map an option name onto the two environment variables. `conserved` with the
# clip off is today's DEFAULT, so it is run with both variables UNSET -- that is
# what makes it a control for the override machinery itself and not just for
# the reconstruction: if the banner appears in its log, the hatch leaked.
set_env() {
  unset CFD_RECONSTRUCTION CFD_POSITIVITY_CLIP
  case "$1" in
    conserved)            : ;;
    primitive)            export CFD_RECONSTRUCTION=primitive ;;
    characteristic)       export CFD_RECONSTRUCTION=characteristic ;;
    conserved_clip)       export CFD_RECONSTRUCTION=conserved      CFD_POSITIVITY_CLIP=on ;;
    primitive_clip)       export CFD_RECONSTRUCTION=primitive      CFD_POSITIVITY_CLIP=on ;;
    characteristic_clip)  export CFD_RECONSTRUCTION=characteristic CFD_POSITIVITY_CLIP=on ;;
    *) echo "crossrun.sh: unknown option '$1'" >&2; return 64 ;;
  esac
}

sem() { while [ "$(jobs -p | wc -l | tr -d ' ')" -ge "$JOBS" ]; do sleep 1; done; }

case "$GROUP" in
pm)
  # The SIX matrix points of bench_prandtl_meyer, at its own nx and caps (read
  # out of its run_cases.sh, not re-chosen here). m5_t20 is the withheld one.
  CASES="
m2_t10 matrix 2 10 192 1500
m2_t20 matrix 2 20 192 1500
m3_t10 matrix 3 10 192 1500
m3_t20 matrix 3 20 192 1500
m5_t10 matrix 5 10 192 1500
m5_t20 strong  5 20 192 1500
"
  BIN=target/release/examples/bench_prandtl_meyer
  [ -x "$BIN" ] || { echo "missing $BIN" >&2; exit 64; }
  for opt in $OPTIONS; do
    out="$ROOT/prandtl_meyer/$opt"; mkdir -p "$out/logs"
    while read -r label kind mach theta nx caps; do
      [ -n "${label:-}" ] || continue
      sem
      ( set_env "$opt"
        "$BIN" --label "$label" --kind "$kind" --mach "$mach" --theta-deg "$theta" \
               --nx "$nx" --max-secs "$caps" --out "$out" \
               > "$out/logs/$label.log" 2>&1
        printf 'pm %-20s %-8s rc=%s\n' "$opt" "$label" "$?" ) &
    done <<< "$CASES"
  done
  wait
  ;;
rs)
  # The whole declared matrix (5 Toro Ch.4 tests x 2 schemes x 4 resolutions)
  # and --gate of bench_riemann_suite, writing every per-case JSON and gate.log
  # into crossruns/riemann_suite/<opt>/.
  BIN=target/release/examples/riemann_suite
  CFG=examples/bench_riemann_suite/config.toml
  [ -x "$BIN" ] || { echo "missing $BIN" >&2; exit 64; }
  TESTS="sod lax toro2_123 toro3_strong_shock toro4_two_shock"
  SCHEMES="hllc1 muscl_rk3"
  NS="100 200 400 800"
  for opt in $OPTIONS; do
    out="$ROOT/riemann_suite/$opt"; mkdir -p "$out"
    for t in $TESTS; do
      for s in $SCHEMES; do
        for n in $NS; do
          sem
          ( set_env "$opt"
            "$BIN" "$CFG" --case "$t:$s:$n" --out-dir "$out" > /dev/null 2>&1
          ) &
        done
      done
    done
  done
  wait
  for opt in $OPTIONS; do
    out="$ROOT/riemann_suite/$opt"
    set_env "$opt"
    "$BIN" "$CFG" --gate --out-dir "$out" > "$out/gate.log" 2>&1
    printf 'rs %-20s gate_rc=%s\n' "$opt" "$?"
  done
  ;;
cb|cb-no-slip)
  # The four MUSCL cylinder cases of bench_carbuncle. The quirk-duct half of
  # that benchmark hand-wires `compute_slopes_system` / `muscl_flux_system`
  # directly instead of going through `MusclPlugin`, so the escape hatch cannot
  # reach it; `quirk` is run under one option anyway to SHOW that, rather than
  # leaving it as an assertion.
  CASES="
m10_n20 10 20
m10_n40 10 40
m20_n20 20 20
m20_n40 20 40
"
  WALL=slip; DIR=carbuncle
  if [ "$GROUP" = cb-no-slip ]; then WALL=no-slip; DIR=carbuncle_no_slip; fi
  BIN=target/release/examples/bench_carbuncle_cylinder
  [ -x "$BIN" ] || { echo "missing $BIN" >&2; exit 64; }
  for opt in $OPTIONS; do
    out="$ROOT/$DIR/$opt"; mkdir -p "$out/logs"
    while read -r label mach n; do
      [ -n "${label:-}" ] || continue
      sem
      ( set_env "$opt"
        "$BIN" --flux muscl_hllc --mach "$mach" --cells-per-d "$n" --wall "$WALL" \
               --json "$out/cyl_muscl_hllc_$label.json" --max-seconds 900 \
               > "$out/logs/cyl_$label.log" 2>&1
        printf 'cb %-20s %-8s rc=%s\n' "$opt" "$label" "$?" ) &
    done <<< "$CASES"
  done
  wait
  ;;
*) echo "crossrun.sh: unknown group '$GROUP' (pm|rs|cb|cb-no-slip)" >&2; exit 64 ;;
esac
echo "crossrun $GROUP: done"
