#!/usr/bin/env bash
# dev_field_efvm validation harness.
#
#   ./validation/run.sh          # smoke: fast analytic/manufactured gates (every CI push/PR)
#   ./validation/run.sh full     # smoke + heavy, MPI and p4est gates (scheduled / on-demand)
#   VALIDATION_DRY_RUN=1 ./validation/run.sh full    # print the plan, run nothing
#
# THIS SCRIPT CONTAINS NO LIST OF GATES. Membership is declared per bench, in
# the fragment owned by the directory the gate lives in
# (examples/<case>/bench.toml, or validation/rows/<id>.toml for a gate
# that is a cargo test with no examples/ directory), and
# validation/collect.py collects those into the run plan this script executes:
#
#     python3 validation/collect.py plan full      # exactly what will run, in order
#
# So adding a gate needs no edit here. That is the point: with ~24 agents in one
# repo, every benchmark appending to this script meant the second approved PR of
# any pair conflicted on it (four approved PRs bounced in ten minutes on
# 2026-12-05). The rules for the fragments, and the reasoning behind the kinds
# and modes, are in validation/manifest.toml; the generated reviewer-facing
# index is examples/VALIDATION.md.
#
# What this script still owns:
#   * the smoke/full split (it runs the plan for the mode it was given);
#   * probing host capabilities (p4est, mpirun) and reporting a gate whose
#     prerequisite is missing as SKIPPED BY NAME -- A SKIP IS NOT A PASS: the
#     summary names every skipped gate and withholds the "ALL VALIDATIONS
#     PASSED" wording whenever anything was skipped;
#   * `set -e`, which is what makes this a gate and not a report: every gate in
#     the plan exits non-zero when its number leaves its declared band.
#
# [[demo]] entries (sod_shock_tube, config_driven) are never in the plan: they
# compare against nothing and print no verdict, so a green validation run must
# not depend on them. Entries that declare `run_by_run_sh = false` are also out
# of the plan -- and this script PRINTS every one of them at the end, by name,
# with its recorded outcome and the reason out of its own entry, rather than
# carrying a prose list that goes stale. That prose went stale three times in a
# row before this ("the ONLY entry" with three flagged, then two conflicting
# copies claiming FOUR and two, then "FIVE" one commit before the sixth
# landed), which is why it is derived now. How many there are:
#
#     grep -h '^run_by_run_sh = false' examples/*/bench.toml validation/rows/*.toml | wc -l   # -> 10
#
# `tools/registry.py check`, which CI runs, re-derives that number and fails if
# the line above disagrees with it, and fails if any flagged entry has no
# `run_by_run_sh_reason` for this script to print. The typical reason is a gate
# whose reproduced result deliberately CONTAINS FAILS (`carbuncle` exists to
# establish that this repo's Hllc grows a carbuncle) and whose cases exit 0 so
# that a FAIL is recorded evidence rather than a harness error -- both
# properties incompatible with a `set -e` gate, which would either print "ALL
# VALIDATIONS PASSED" over a known carbuncle or wedge the set red forever on a
# FAIL that is the deliverable.
#
# Bash 3.2 compatible on purpose: this script is run on the Mac minis through
# mac-run, and macOS ships bash 3.2 (and python 3.9, which is why collect.py
# carries a fallback TOML parser).
set -euo pipefail
cd "$(dirname "$0")/.."
MODE="${1:-smoke}"
PY="${PYTHON:-python3}"

# Several gate commands invoke `$BENCH_PYTHON` -- the plotting venv with numpy
# and matplotlib, which the Mac minis need and which CI does not have. The
# hand-written script this replaced spelled that `"${BENCH_PYTHON:-python3}"` at
# each call site; it is defaulted and EXPORTED once here instead, so the entries
# can carry the command verbatim and `set -u` cannot abort the run over an
# unset variable.
export BENCH_PYTHON="${BENCH_PYTHON:-python3}"

if [ "$MODE" != "smoke" ] && [ "$MODE" != "full" ]; then
  echo "usage: validation/run.sh [smoke|full]" >&2
  exit 64
fi

echo "=== dev_field_efvm validation set (mode=$MODE) ==="

# Build the plan first, into a file, and check the collector's exit status
# before running anything. A pipeline would report the status of the LAST
# command, so a collector that died would look like an empty gate set -- i.e.
# a green run that validated nothing. That failure mode is the whole reason
# this is three lines instead of one.
PLAN="$(mktemp "${TMPDIR:-/tmp}/efvm-plan.XXXXXX")"
EXCLUDED_FILE="$(mktemp "${TMPDIR:-/tmp}/efvm-excl.XXXXXX")"
trap 'rm -f "$PLAN" "$EXCLUDED_FILE"' EXIT
"$PY" validation/collect.py plan "$MODE" > "$PLAN"
"$PY" validation/collect.py notrun "$MODE" > "$EXCLUDED_FILE"

PLANNED=$(wc -l < "$PLAN" | tr -d ' ')
if [ "$PLANNED" -lt 1 ]; then
  echo "validation/run.sh: the collected plan for mode=$MODE is EMPTY -- refusing to" >&2
  echo "report success over zero gates. Check the fragments with:" >&2
  echo "    $PY validation/collect.py check" >&2
  exit 1
fi
echo "--- $PLANNED gate invocation(s) in the plan (python3 validation/collect.py plan $MODE) ---"

# --- host capabilities -------------------------------------------------------
#
# Some gates need the `mpi_backend` feature, which pulls field_p4est and
# therefore a p4est install (P4EST_PREFIX, or field_p4est's sibling toy-cfd
# fallback); the multi-rank ones also need an MPI launcher. CI installs both and
# sets P4EST_PREFIX=/usr, and runs this script in `full` mode on its nightly
# schedule, so those gates do execute there. On a developer box without p4est a
# prerequisite is absent, and then the affected gates are reported as SKIPPED by
# name rather than silently dropped.
have_mpirun=0
if command -v mpirun >/dev/null 2>&1; then
  have_mpirun=1
fi
have_p4est=0
if [ -n "${P4EST_PREFIX:-}" ] && [ -d "${P4EST_PREFIX}/include" ]; then
  have_p4est=1
elif [ -d "../toy-cfd/third_party/p4est-install/include" ]; then
  have_p4est=1
fi

# Echoes a reason when the capability is absent, nothing when it is present.
# Only ever called for a name `known_cap` has already accepted -- the `*` arm
# here is unreachable defence, and it cannot be the place that aborts, because
# this function runs inside a command substitution where `exit` would only kill
# the subshell. `known_cap` does the aborting, from the main shell.
missing_cap() {
  case "$1" in
    mpirun) [ "$have_mpirun" = 1 ] || echo "no mpirun on PATH" ;;
    p4est)  [ "$have_p4est" = 1 ] || echo "no p4est install (set P4EST_PREFIX to a dir with include/ and lib/)" ;;
    *)      echo "unknown capability [$1]" ;;
  esac
}

# An unrecognised capability is NOT a skip. It means this script and collect.py
# disagree about the plan, and the shape that bug takes is "every gate is
# skipped for a nonsense reason and the script still exits 0" -- which is how a
# false green gets manufactured. It happened for real on 2026-12-05 on mini-1:
# `IFS=<tab> read -r a b c d` COLLAPSES the empty field of
# `ids<tab>kinds<tab><tab>command`, because a tab is IFS whitespace, so every
# capability-free gate parsed its own command as its capability list. The plan
# is now split with cut, which does not collapse empty fields, and this check is
# fatal rather than forgiving.
known_cap() {
  case "$1" in
    mpirun|p4est) return 0 ;;
  esac
  echo "validation/run.sh: INTERNAL ERROR: unknown capability [$1] in the" >&2
  echo "collected plan. This script and validation/collect.py disagree; refusing" >&2
  echo "to report a skip (or a pass) over it." >&2
  exit 70
}

SKIPPED=""
RAN=0

# `while read` over a FILE, not a pipeline, so the loop body keeps the parent
# shell's `set -e` behaviour and the counters survive it. The line is read WHOLE
# (IFS=) and split with cut: `read` with IFS set to a tab collapses empty
# fields, because a tab is IFS whitespace, and a gate with no required
# capability has an empty capability field.
while IFS= read -r line; do
  [ -n "${line:-}" ] || continue
  ids=$(printf '%s' "$line" | cut -f1)
  kinds=$(printf '%s' "$line" | cut -f2)
  caps=$(printf '%s' "$line" | cut -f3)
  command=$(printf '%s' "$line" | cut -f4-)
  if [ -z "$ids" ] || [ -z "$command" ]; then
    echo "validation/run.sh: INTERNAL ERROR: unparseable plan line: $line" >&2
    exit 70
  fi
  reason=""
  if [ -n "${caps:-}" ]; then
    for cap in $(echo "$caps" | tr ',' ' '); do
      known_cap "$cap"
      why="$(missing_cap "$cap")"
      if [ -n "$why" ]; then
        if [ -n "$reason" ]; then reason="$reason; "; fi
        reason="$reason$why"
      fi
    done
  fi
  if [ -n "$reason" ]; then
    # One SKIPPED line per gate id, naming its kind, so the log reads the same
    # way whether one entry or two share a binary.
    i=1
    for id in $(echo "$ids" | tr ',' ' '); do
      kind=$(echo "$kinds" | cut -d, -f$i)
      echo "SKIPPED $kind $id ($reason)"
      SKIPPED="$SKIPPED $id"
      i=$((i + 1))
    done
    continue
  fi
  echo "--- running: $ids"
  echo "    $command"
  if [ "${VALIDATION_DRY_RUN:-0}" = 1 ]; then
    :   # printed above; deliberately not executed
  else
    bash -c "$command" </dev/null
  fi
  RAN=$((RAN + 1))
done < "$PLAN"

# Gates deliberately outside the plan: named, with their recorded outcome, so
# their absence is on the record in the log and not only in a comment.
while IFS= read -r line; do
  [ -n "${line:-}" ] || continue
  id=$(printf '%s' "$line" | cut -f1)
  kind=$(printf '%s' "$line" | cut -f2)
  expected=$(printf '%s' "$line" | cut -f3-)
  echo "NOT RUN BY run.sh, by declaration: $kind $id -- recorded outcome: $expected"
  echo "    (run_by_run_sh = false in its fragment, which carries the argument;"
  echo "     re-run it on demand with the command in that fragment)"
done < "$EXCLUDED_FILE"

# Nothing ran at all? That is a harness fault, not a pass. The smoke set has no
# prerequisites, so it can never legitimately be empty, and in `full` mode a box
# with neither p4est nor mpirun still runs every smoke and heavy gate.
if [ "$RAN" = 0 ]; then
  echo "validation/run.sh: NOT ONE of the $PLANNED planned invocations ran -- refusing" >&2
  echo "to report success. Skipped:$SKIPPED" >&2
  exit 1
fi

if [ "${VALIDATION_DRY_RUN:-0}" = 1 ]; then
  echo "DRY RUN (VALIDATION_DRY_RUN=1): the $RAN invocation(s) above were PRINTED,"
  echo "not executed. This is NOT a validation result."
  exit 0
fi

if [ -n "$SKIPPED" ]; then
  echo "ALL EXECUTED VALIDATIONS PASSED (mode=$MODE, $RAN of $PLANNED invocations); SKIPPED (not run, not passed):$SKIPPED"
else
  echo "ALL VALIDATIONS PASSED (mode=$MODE, $RAN invocations)"
fi
