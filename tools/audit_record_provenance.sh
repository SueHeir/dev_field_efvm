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
#             | bench_local_time_stepping | bench_riemann_suite | bench_carbuncle
#             | bench_cfl_consistency | bench_verification
#             | bench_billig_standoff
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

# One target directory PER REVISION, not one shared across revisions.
#
# The first version of this script shared `$WORK/target-shared`, on the
# argument that cargo keys a path dependency's fingerprint on its path and so
# cannot confuse two exports. That argument was wrong in practice: on a cold
# cache on `mini-2` the leg B build failed with
# `error[E0432]: unresolved import cfd_solver::TimeTarget` at a revision that
# declares and re-exports exactly that item, and which built fine minutes later
# on another host. It cost the first run of this audit both of its Mac leg Bs.
# A per-revision target dir costs a full rebuild per revision and removes the
# whole class of failure; the registry and git dependency caches are still
# shared through `CARGO_HOME`, which is the expensive part anyway.
#
# The binary hash is printed per revision precisely so a reader can check that
# two revisions did not somehow produce the same bytes.
export CARGO_BUILD_JOBS=${CARGO_BUILD_JOBS:-6}
EXTRA_BINS=${EXTRA_BINS:-}
FEATURES=${FEATURES:-}

# Which binary each benchmark needs, and which cases it has. The case lists are
# the benchmark's own, copied from its runner, with the slowest rungs omitted
# where noted -- an omission is recorded in the audit document as WITHHELD
# rather than quietly dropped.
case "$BENCH" in
  bench_oblique_shock)         BIN=bench_oblique_shock ;;
  # Its committed records declare `arch: aarch64`, `target: aarch64-macos`, so a
  # verdict-bearing leg pair has to run on a Mac. Four of its five committed
  # cases stopped at `plateau` -- a RESIDUAL condition, which is reproducible --
  # and only `m6_r80_hllc_fo` stopped at `wall_cap`. The first pass of this
  # audit ran a leg on x86_64 Linux, where even the plateau cases ran out of
  # wall clock, and read the result as non-determinism; see the audit document.
  bench_billig_standoff)       BIN=bench_billig_standoff ;;
  bench_sedov_blast)           BIN=bench_sedov_blast ;;
  bench_prandtl_meyer)         BIN=bench_prandtl_meyer ;;
  bench_local_time_stepping)   BIN=bench_local_time_stepping ;;
  bench_riemann_suite)         BIN=riemann_suite ;;
  # Two binaries, so BIN is the one whose hash is printed; the build line below
  # asks for both. Carbuncle's committed records declare `target: arm64-darwin`,
  # so a verdict-bearing leg pair for it has to run on a Mac (see the
  # architecture rule in docs/RECORD-PROVENANCE-AUDIT-2026-12-05.md).
  bench_carbuncle)             BIN=bench_carbuncle_cylinder
                               EXTRA_BINS='--bin bench_carbuncle_quirk' ;;
  # p4est + `--features mpi_backend`, so both legs must be elizabeth-hpc: the
  # Macs have no p4est. That is also where its committed records came from.
  bench_cfl_consistency)       BIN=bench_cfl_consistency
                               FEATURES='--features mpi_backend' ;;
  # MPI rank-invariance records at np1/np2/np4 plus p4est AMR free-stream, so
  # "same host" here also has to mean "same rank counts". Linux only, which is
  # where its records came from.
  bench_verification)          BIN=bench_verification
                               FEATURES='--features mpi_backend' ;;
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
# Overridable, because this benchmark commits TWO single-architecture record
# sets -- `results/` (aarch64) and `results_linux/` (x86_64) -- and a leg must
# take the one its host can speak for. `grid_n384` is excluded from both by
# default: the x86_64 record for it declares `wall_clock_cap`, so it is
# unauditable for the same reason bench_billig_standoff's r80 case is.
PM_CASES=${PM_CASES:-"m3_t20 grid_n48 grid_n96 shakedown_n64"}

# `bench_local_time_stepping` is the whole committed record set in one
# invocation: `--case all` writes every `data/*.csv` the benchmark commits,
# including `summary.csv`. The flags are the ones `sweep.py --run` passes, so
# the audit runs the benchmark's own configuration and not a variant of it.
# Its total solver time is ~30 s (see the committed `data/summary.csv`), which
# makes it the cheapest full-record-set leg in this audit.
LTS_FLAGS="--case all --max-secs 600 --rel-tol 1e-8 --n-wedge 60 --n-billig 20"

# `bench_carbuncle`'s matrix, transcribed from `examples/bench_carbuncle/sweep.py`
# `cases()` at the revision being audited: three gated duct fluxes, two
# non-gating duct diagnostics, and a 3-flux x 2-Mach x 2-resolution cylinder
# ladder -- all 17 cases the benchmark commits, with no rung omitted. Its own
# sweep.py cannot drive this leg: that script dispatches each case *through*
# `mac-run`, which does not work from inside a Mac, and its `--local` fallback
# hard-codes `CARB_TARGET=x86_64-linux`, which would stamp an arm64 run with an
# x86_64 target and make the `target` field a spurious difference. So the cases
# are run directly and `CARB_TARGET` is set the way sweep.py's remote path sets
# it, from `uname`.
CARB_CASES="
quirk_rusanov|bench_carbuncle_quirk|--flux rusanov --nx 800 --ny 20 --eps 1e-6 --steps 2000
quirk_hllc|bench_carbuncle_quirk|--flux hllc --nx 800 --ny 20 --eps 1e-6 --steps 2000
quirk_muscl_hllc|bench_carbuncle_quirk|--flux muscl_hllc --nx 800 --ny 20 --eps 1e-6 --steps 2000
quirk_hllc_textbook|bench_carbuncle_quirk|--flux hllc_textbook --nx 800 --ny 20 --eps 1e-6 --steps 2000
quirk_hllc_eps0|bench_carbuncle_quirk|--flux hllc --nx 800 --ny 20 --eps 0 --steps 2000
cyl_rusanov_m10_n20|bench_carbuncle_cylinder|--flux rusanov --mach 10 --cells-per-d 20
cyl_rusanov_m10_n40|bench_carbuncle_cylinder|--flux rusanov --mach 10 --cells-per-d 40
cyl_rusanov_m20_n20|bench_carbuncle_cylinder|--flux rusanov --mach 20 --cells-per-d 20
cyl_rusanov_m20_n40|bench_carbuncle_cylinder|--flux rusanov --mach 20 --cells-per-d 40
cyl_hllc_m10_n20|bench_carbuncle_cylinder|--flux hllc --mach 10 --cells-per-d 20
cyl_hllc_m10_n40|bench_carbuncle_cylinder|--flux hllc --mach 10 --cells-per-d 40
cyl_hllc_m20_n20|bench_carbuncle_cylinder|--flux hllc --mach 20 --cells-per-d 20
cyl_hllc_m20_n40|bench_carbuncle_cylinder|--flux hllc --mach 20 --cells-per-d 40
cyl_muscl_hllc_m10_n20|bench_carbuncle_cylinder|--flux muscl_hllc --mach 10 --cells-per-d 20
cyl_muscl_hllc_m10_n40|bench_carbuncle_cylinder|--flux muscl_hllc --mach 10 --cells-per-d 40
cyl_muscl_hllc_m20_n20|bench_carbuncle_cylinder|--flux muscl_hllc --mach 20 --cells-per-d 20
cyl_muscl_hllc_m20_n40|bench_carbuncle_cylinder|--flux muscl_hllc --mach 20 --cells-per-d 40
"
CARB_CAP=${CARB_CAP:-1200}

# `bench_riemann_suite` commits a single `results.json` that is assembled by
# its own `sweep.py` from 40 per-case JSONs under `out/` -- and `out/` is NOT
# committed. So reproducing the committed record means running the whole matrix
# (5 tests x 2 schemes x 4 rungs, all 1-D) through sweep.py, which needs
# numpy/matplotlib and therefore `$BENCH_PYTHON`: Linux only, which is also
# where its records came from (all 40 cases declare host elizabeth-hpc).

# `bench_billig_standoff`: the four cases whose COMMITTED records stopped at
# `plateau`, which is a residual-plateau condition and therefore reproducible on
# any machine fast enough to reach it inside the per-case cap. The fifth
# committed case, `m6_r80_hllc_fo`, stopped at `wall_cap` (3600.088 s of a
# 3600 s cap, `steady: false`) and is deliberately NOT run: a wall-clock-capped
# record is not reproducible by anyone who does not have the original machine,
# which is this benchmark's own finding, and running it would only re-measure
# the clock of whichever host this leg lands on. It is recorded as WITHHELD.
#
# Split two ways rather than four: the caps are sized to a measured cost on an
# unloaded mini-2 (`m6_r40_hllc_fo` took 732 s of its 1800 s cap), and the Macs
# here carry concurrent fleet jobs. Four-way self-contention could push a case
# into its own cap, which would turn a reproducible `plateau` record into an
# incomparable `wall_cap` one and destroy the measurement. The heavy case runs
# alone; the three cheap ones share the other stream.
BILLIG_HEAVY="m6_r40_hllc_fo"
BILLIG_CHEAP="m6_r10_hllc_fo m6_r20_hllc_fo m6_r40_rusanov_fo"

rc=0
for REV in "$@"; do
  # `git rev-parse` does not DWIM `origin/<name>` the way `git checkout` does,
  # so a bare branch name that exists only as a remote-tracking ref in the
  # clone fails to resolve. Try it as given, then under `origin/`; a caller
  # should not have to know which of the two their revision is.
  SHORT=$(git -C "$REPO" rev-parse --short "$REV" 2>/dev/null) \
    || SHORT=$(git -C "$REPO" rev-parse --short "origin/$REV" 2>/dev/null) \
    || { echo "$BENCH: cannot resolve revision $REV" >&2; rc=2; continue; }
  EX=$WORK/exports/$SHORT
  if [ ! -d "$EX" ]; then
    mkdir -p "$EX"
    git -C "$REPO" archive "$SHORT" | tar -x -C "$EX" || { rc=2; continue; }
  fi
  LOG=$WORK/logs/${BENCH}_${SHORT}.log
  OUT=$WORK/produced/$SHORT/$BENCH
  mkdir -p "$OUT"
  export CARGO_TARGET_DIR=$WORK/target-$SHORT
  {
    echo "=== $BENCH at $SHORT on $(uname -m)-$(uname -s), host ${MAC_RUN_HOST:-$(hostname -s)}"
    echo "=== CARGO_TARGET_DIR=$CARGO_TARGET_DIR"
    cargo -V; rustc -V
    cd "$EX" || exit 2
    # shellcheck disable=SC2086
    cargo build --release -p dev_field_efvm $FEATURES --bin "$BIN" $EXTRA_BINS || exit 3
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
          # `CASES` restricts the leg to a named subset. This benchmark's
          # committed record set is MIXED-ARCHITECTURE -- seven cases declare
          # `arch: x86_64`, six declare `aarch64` on two different Macs -- so
          # the audit's architecture rule forbids running all thirteen on one
          # host. A leg must take the subset its own host can legitimately
          # speak for, and say which subset that was.
          if [ -n "${CASES:-}" ] && ! printf '%s\n' $CASES | grep -qx "$label"; then
            echo "--- $label SKIPPED (not in CASES)"
            continue
          fi
          echo "--- $label"
          # shellcheck disable=SC2086
          # `SEDOV_CAP` is the per-case wall cap. It is a KNOB, not a
          # tolerance: this benchmark does not record `max_secs`, so the cap
          # cannot change a single compared digit -- it only decides whether a
          # case finishes. `hllc_n800` needs 10 875 steps on a 640 000-cell
          # grid and does not fit the 900 s default.
          "$B" --label "$label" $flags --max-secs "${SEDOV_CAP:-900}" \
              --out "$OUT/$label.json" || bad=1
        done <<< "$SEDOV_CASES"
        [ "$bad" -eq 0 ]
        ;;
      bench_local_time_stepping)
        # shellcheck disable=SC2086
        "$B" $LTS_FLAGS --out "$OUT" | tee "$OUT/gate.log"
        ;;
      bench_riemann_suite)
        # The committed record is `results.json`, and the BINARY DOES NOT WRITE
        # IT. `--all` runs the 40-case matrix and gates it, but only
        # `sweep.py` assembles results.json (its line "results.json written:
        # N/40 cases inside the declared L1 band"). An earlier version of this
        # branch ran the binary and then did
        #     cp examples/bench_riemann_suite/results.json "$OUT"/
        # which copies the EXPORT'S TRACKED FILE -- that is, the committed
        # record itself -- and the comparison then reports a perfect match
        # having measured nothing. Two guards against that, both load-bearing:
        #
        #   1. the tracked results.json is DELETED from the export first, so
        #      the file can only exist if this leg wrote it;
        #   2. its absence is a hard failure below.
        #
        # sweep.py also exits non-zero when the gate verdict is FAIL -- which
        # is this benchmark's own committed verdict -- so its exit code must
        # not abort the leg. The verdict is a record to compare, not this
        # script's business.
        # sweep.py runs the binary as ./target/release/riemann_suite relative
        # to the repo root; CARGO_TARGET_DIR points elsewhere, so link it (the
        # prandtl_meyer leg below does the same for the same reason).
        mkdir -p target/release && ln -sf "$B" target/release/$BIN
        rm -f examples/bench_riemann_suite/results.json
        "${BENCH_PYTHON:-python3}" examples/bench_riemann_suite/sweep.py
        echo "sweep.py exit=$? (non-zero is expected: the committed verdict is FAIL)"
        [ -f examples/bench_riemann_suite/results.json ] \
          || { echo "sweep.py wrote no results.json -- leg produced nothing"; exit 4; }
        cp -a examples/bench_riemann_suite/results.json "$OUT"/ || exit 5
        ;;
      bench_carbuncle)
        # One JSON per case, written straight into the audit output directory.
        # CARB_TARGET is what the benchmark stamps into its `target` field, and
        # it is set from `uname` exactly as sweep.py's remote command sets it,
        # so an arm64 leg records `arm64-darwin` and the field compares equal.
        CARB_TARGET="$(uname -m)-$(uname -s | tr '[:upper:]' '[:lower:]')"
        export CARB_TARGET
        echo "CARB_TARGET=$CARB_TARGET"
        # Case logs go beside the audit log, NOT under $OUT: $OUT is compared
        # against the committed record directory, and a file the committed set
        # does not have reads as `only_produced` noise in that comparison.
        CARB_LOG=$WORK/logs/${BENCH}_${SHORT}_cases
        mkdir -p "$OUT/json" "$CARB_LOG"
        bad=0
        while IFS='|' read -r label bin flags; do
          [ -n "$label" ] || continue
          echo "--- $label ($bin)"
          # shellcheck disable=SC2086
          timeout -k 10 $((CARB_CAP + 120)) "$CARGO_TARGET_DIR/release/$bin" $flags \
              --json "$OUT/json/$label.json" --max-seconds "$CARB_CAP" \
              > "$CARB_LOG/$label.log" 2>&1 || bad=1
          tail -3 "$CARB_LOG/$label.log"
        done <<< "$CARB_CASES"
        [ "$bad" -eq 0 ]
        ;;
      bench_cfl_consistency)
        # The gate binary writes examples/bench_cfl_consistency/results.json
        # relative to the repo root -- here, inside the throwaway export.
        "$B" || exit 4
        cp -a examples/bench_cfl_consistency/results.json "$OUT"/ || exit 5
        ;;
      bench_verification)
        # Its own sweep.py builds, runs all three gates at np1/np2/np4, does
        # the cross-rank comparison only it can see, and writes
        # examples/bench_verification/results/*.csv -- inside the throwaway
        # export. Same anti-vacuity guard as the riemann leg: the tracked
        # results are deleted first, so a file can only be here if this leg
        # wrote it. Its exit code is not this script's business (a gate may
        # legitimately report FAIL, and the committed set contains one).
        mkdir -p target/release && ln -sf "$B" target/release/$BIN
        rm -rf examples/bench_verification/results
        P4EST_PREFIX=${P4EST_PREFIX:-$HOME/.local/p4est-validation} \
          "${BENCH_PYTHON:-python3}" examples/bench_verification/sweep.py
        echo "sweep.py exit=$?"
        # Non-EMPTY, not merely present: sweep.py creates results/ before it
        # runs anything, so `-d` alone would let a leg that produced no record
        # at all read as a successful (and vacuously matching) comparison.
        [ -n "$(ls -A examples/bench_verification/results 2>/dev/null)" ] \
          || { echo "sweep.py wrote no results/ -- leg produced nothing"; exit 4; }
        cp -a examples/bench_verification/results/. "$OUT"/ || exit 5
        ;;
      bench_billig_standoff)
        # The binary takes ONE per-case TOML and writes
        # `examples/bench_billig_standoff/data/{case,shape,history}_<tag>.*`
        # relative to the repo root -- here, inside the throwaway export. The
        # TOMLs are generated by the EXPORT'S OWN sweep.py, so each leg runs the
        # configuration its own revision declares and not a variant of it.
        "${BENCH_PYTHON:-python3}" examples/bench_billig_standoff/sweep.py generate \
          || exit 4
        # Same anti-vacuity guard as the riemann and verification legs: `data/`
        # is TRACKED and holds the committed records themselves, so it is
        # deleted first and a file can only be here if this leg wrote it.
        rm -rf examples/bench_billig_standoff/data
        mkdir -p examples/bench_billig_standoff/data
        BILLIG_LOG=$WORK/logs/${BENCH}_${SHORT}_cases
        mkdir -p "$BILLIG_LOG"
        run_billig() {
          ( "$B" "examples/bench_billig_standoff/sweep/$1.toml" \
                > "$BILLIG_LOG/$1.log" 2>&1; echo $? > "$BILLIG_LOG/$1.rc" )
        }
        ( for t in $BILLIG_HEAVY; do run_billig "$t"; done ) &
        ( for t in $BILLIG_CHEAP; do run_billig "$t"; done ) &
        wait
        bad=0
        for t in $BILLIG_HEAVY $BILLIG_CHEAP; do
          crc=$(cat "$BILLIG_LOG/$t.rc" 2>/dev/null || echo 99)
          j=examples/bench_billig_standoff/data/case_$t.json
          echo "--- $t exit=$crc"
          [ -s "$j" ] || { echo "    NO RECORD at $j"; bad=1; }
          [ "$crc" = 0 ] || bad=1
          # The stop point is the whole reason this benchmark was unauditable,
          # so print it per case where a reader of the log can see it.
          grep -o '"stop_reason":[^,]*' "$j" 2>/dev/null
          grep -o '"steps":[^,]*' "$j" 2>/dev/null
        done
        [ -n "$(ls -A examples/bench_billig_standoff/data 2>/dev/null)" ] \
          || { echo "no records written -- leg produced nothing"; exit 4; }
        cp -a examples/bench_billig_standoff/data/. "$OUT"/ || exit 5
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
