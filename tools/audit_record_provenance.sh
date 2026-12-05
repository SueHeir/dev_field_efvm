#!/usr/bin/env bash
# Rebuild a benchmark at two revisions and re-run its cases, so that a
# provenance-stamp mismatch can be turned into a number.
#
# `ci/assert-record-provenance.py` can only say "the source that can change
# these digits has moved". It cannot say whether the digits actually moved, and
# it must not: re-running a benchmark is minutes of compute. This script is the
# one-off that answers the second question, by the method
# `examples/bench_stokes_first` README section 7.4 used:
#
#   leg A   build from a `git archive` of the revision the committed records
#           were produced at, run the cases, compare to the committed records.
#           Identical => the committed digits are reproducible from their own
#           tree on this host, so any later difference is the source change and
#           not the machine.
#   leg B   build from today's HEAD on the SAME host, run the SAME cases,
#           compare again. Different => the committed numbers are stale, and
#           the difference is the magnitude.
#
# Running both legs on one host is what makes the verdict platform-free. A
# single leg against today's build cannot distinguish "the solver changed" from
# "these records came off an aarch64 Mac and you are on x86_64 Linux".
#
# Nothing here writes into a tracked record directory. Every run happens inside
# a throwaway export under WORKDIR and its output is copied to
# WORKDIR/produced/<rev>/<bench>/, so a committed record set can never be
# quietly overwritten by the audit that is supposed to be checking it.
#
# Usage
#   tools/audit_record_provenance.sh WORKDIR GIT_URL BENCH REV [REV...]
#
#   WORKDIR   scratch directory (never /tmp on elizabeth-hpc: that is tmpfs)
#   GIT_URL   clone source for the exports; reused if already cloned
#   BENCH     bench_oblique_shock | bench_sedov_blast | bench_prandtl_meyer
#   REV       any revision; `HEAD` means the clone's default branch tip
#
# Exit 0 if every requested (bench, rev) built and ran. A non-zero case exit is
# reported and kept -- a benchmark that fails to run at its own revision is
# itself a finding -- but makes the overall status non-zero.

set -uo pipefail

WORK=${1:?workdir}; shift
URL=${1:?git url}; shift
BENCH=${1:?bench}; shift
[ "$#" -gt 0 ] || { echo "no revisions given" >&2; exit 64; }

mkdir -p "$WORK"/{exports,produced,logs}
REPO=$WORK/repo
if [ ! -d "$REPO/.git" ]; then
  echo "=== cloning $URL"
  git clone --quiet "$URL" "$REPO" || exit 2
else
  git -C "$REPO" fetch --quiet --all || true
fi

# One shared target dir. Cargo keys a path dependency's fingerprint on its path,
# so two exports of different revisions are distinct package instances and
# cannot be confused for one another; sharing only reuses the registry and git
# dependencies, which is the expensive part. The binary hash is printed per
# revision precisely so a reader can check that two revisions did not somehow
# produce the same bytes.
export CARGO_TARGET_DIR=$WORK/target-shared
export CARGO_BUILD_JOBS=${CARGO_BUILD_JOBS:-6}

# Which binary each benchmark needs, and which cases it has. The case lists are
# the benchmark's own, copied from its runner, with the slowest rungs omitted
# where noted -- an omission is recorded in the audit document as WITHHELD
# rather than quietly dropped.
case "$BENCH" in
  bench_oblique_shock)  BIN=bench_oblique_shock ;;
  bench_sedov_blast)    BIN=bench_sedov_blast ;;
  bench_prandtl_meyer)  BIN=bench_prandtl_meyer ;;
  *) echo "audit: no case list for $BENCH" >&2; exit 64 ;;
esac

SEDOV_CASES="
hllc_n100|--n 100 --mesh uniform --flux hllc1 --rdep-cells 4
hllc_n200|--n 200 --mesh uniform --flux hllc1 --rdep-cells 4
hllc_n400|--n 400 --mesh uniform --flux hllc1 --rdep-cells 4
hllc_n800|--n 800 --mesh uniform --flux hllc1 --rdep-cells 4
muscl_n400|--n 400 --mesh uniform --flux muscl_hllc_rk3 --rdep-cells 4 --cfl 0.30
ugen_n200|--n 200 --mesh uniform-generic --flux hllc1 --rdep-cells 4
ugen_n400|--n 400 --mesh uniform-generic --flux hllc1 --rdep-cells 4
amr_n400|--n 400 --mesh amr --flux hllc1 --rdep-cells 4 --amr-radius 0.85
amr_n400_noref|--n 400 --mesh amr --flux hllc1 --rdep-cells 4 --amr-radius 0.0
rdep2_n200|--n 200 --mesh uniform --flux hllc1 --rdep-cells 2
rdep8_n200|--n 200 --mesh uniform --flux hllc1 --rdep-cells 8
rdepfix_n200|--n 200 --mesh uniform --flux hllc1 --rdep-abs 0.05
rdepfix_n400|--n 400 --mesh uniform --flux hllc1 --rdep-abs 0.05
"
# grid_n384 (3600 s cap) and the five 192-cell matrix/diagnostic cases are
# omitted: the point is a bit-for-bit comparison on representative cases, not a
# re-run of the sweep, and the omitted rungs are recorded as WITHHELD.
PM_CASES="m3_t20 grid_n48 grid_n96 shakedown_n64"

rc=0
for REV in "$@"; do
  SHORT=$(git -C "$REPO" rev-parse --short "$REV") || { rc=2; continue; }
  EX=$WORK/exports/$SHORT
  if [ ! -d "$EX" ]; then
    mkdir -p "$EX"
    git -C "$REPO" archive "$REV" | tar -x -C "$EX" || { rc=2; continue; }
  fi
  LOG=$WORK/logs/${BENCH}_${SHORT}.log
  OUT=$WORK/produced/$SHORT/$BENCH
  mkdir -p "$OUT"
  {
    echo "=== $BENCH at $SHORT on $(uname -m)-$(uname -s), host ${MAC_RUN_HOST:-$(hostname -s)}"
    cargo -V; rustc -V
    cd "$EX" || exit 2
    cargo build --release -p dev_field_efvm --bin "$BIN" || exit 3
    echo "binary sha256: $(shasum -a 256 "$CARGO_TARGET_DIR/release/$BIN" 2>/dev/null \
        || sha256sum "$CARGO_TARGET_DIR/release/$BIN")"
    B=$CARGO_TARGET_DIR/release/$BIN
    case "$BENCH" in
      bench_oblique_shock)
        BENCH_BIN=$B ./examples/bench_oblique_shock/run_case.sh
        cp -a examples/bench_oblique_shock/results/. "$OUT"/ 2>/dev/null
        ;;
      bench_sedov_blast)
        mkdir -p "$OUT"
        bad=0
        while IFS='|' read -r label flags; do
          [ -n "$label" ] || continue
          echo "--- $label"
          # shellcheck disable=SC2086
          "$B" --label "$label" $flags --max-secs 900 --out "$OUT/$label.json" || bad=1
        done <<< "$SEDOV_CASES"
        [ "$bad" -eq 0 ]
        ;;
      bench_prandtl_meyer)
        mkdir -p examples/bench_prandtl_meyer/audit_out
        # run_cases.sh wants the binary at target/release/<bin> relative to the
        # export root; the shared CARGO_TARGET_DIR is elsewhere, so link it.
        mkdir -p target/release && ln -sf "$B" target/release/$BIN
        # shellcheck disable=SC2086
        PM_OUT=examples/bench_prandtl_meyer/audit_out \
            ./examples/bench_prandtl_meyer/run_cases.sh $PM_CASES
        cp -a examples/bench_prandtl_meyer/audit_out/. "$OUT"/ 2>/dev/null
        ;;
    esac
  } > "$LOG" 2>&1
  s=$?
  echo "$BENCH @ $SHORT exit=$s  log=$LOG  out=$OUT  files=$(ls -1 "$OUT" 2>/dev/null | wc -l)"
  [ "$s" -eq 0 ] || rc=$s
done
exit $rc
