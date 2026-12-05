#!/usr/bin/env bash
#
# Negative controls for tools/registry.py, run on demand.
#
# `registry.py check` proves the committed index matches the fragments. It
# cannot prove the other half of the contract -- that a fragment claiming
# evidence the tree does not contain is a NON-ZERO EXIT and not a row. That
# half is what keeps a drifted or failing gate from staying green in
# examples/VALIDATION.md, so it is worth a test that can fail.
#
# Each control below breaks one thing, regenerates, and requires exit 2 AND an
# unchanged examples/VALIDATION.md, then restores the file. The whole script
# exits non-zero if any control does not behave, so it is usable as a gate. CI
# DOES run it (.github/workflows/ci.yml, "Assert the index generator fails loud
# rather than inventing a row"): it mutates the working tree, but it restores
# every file it touches and the final `restored:` line re-checks that, so a CI
# runner's throwaway checkout is a fine place for it.
#
#   bash tools/registry_selftest.sh
#   mac-run -- 'bash tools/registry_selftest.sh'      # on a Mac mini
#
# The Macs ship only the system python 3.9, which has no tomllib, so there this
# needs uv; $REGISTRY_PY overrides the interpreter.
set -u
cd "$(dirname "$0")/.."

if [ -n "${REGISTRY_PY:-}" ]; then PY="$REGISTRY_PY"
elif python3 -c 'import tomllib' 2>/dev/null; then PY="python3 -I"
elif command -v uv >/dev/null; then PY="uv run --no-project --python 3.12 python"
else echo "no python with tomllib and no uv" >&2; exit 77; fi

if command -v sha256sum >/dev/null; then sha() { sha256sum "$1" | cut -d' ' -f1; }
else sha() { shasum -a 256 "$1" | cut -d' ' -f1; }; fi

INDEX=examples/VALIDATION.md
VINDEX=examples/VERIFICATION.md
BAK=$(mktemp -d)
trap 'rm -rf "$BAK"' EXIT
fails=0
echo "host=$(hostname)  python=$($PY -V 2>&1 | tail -1)"

# A clean tree first: the index must already be what the fragments generate,
# or every control below would pass for the wrong reason.
$PY tools/registry.py check >"$BAK/chk.log" 2>&1
rc=$?; echo "baseline: check exit=$rc (want 0)"
[ $rc -eq 0 ] || { tail -20 "$BAK/chk.log"; echo "FAIL baseline"; exit 1; }
S0=$(sha "$INDEX")
V0=$(sha "$VINDEX")

# `--require-json` must still report the rows that are not derived. If this
# ever exits 0, every row is JSON-backed and the paragraph in registry.py's
# docstring about the remaining work needs deleting, not ignoring.
$PY tools/registry.py check --require-json >/dev/null 2>&1
echo "baseline: check --require-json exit=$? (want 1 while any row is not derived)"

# nc <name> <file> <perl-expr|MOVE> [index|check] -- break it, require a
# non-zero exit and an untouched index, put it back.
nc() {
  local name="$1" f="$2" act="$3" cmd="${4:-index}" rc same
  cp "$f" "$BAK/keep"
  if [ "$act" = MOVE ]; then mv "$f" "$BAK/moved"; else perl -0pi -e "$act" "$f"; fi
  if [ "$act" != MOVE ] && cmp -s "$f" "$BAK/keep"; then
    echo "FAIL [$name]: the mutation matched nothing -- this control has rotted"
    cp "$BAK/keep" "$f"; fails=$((fails+1)); return
  fi
  $PY tools/registry.py "$cmd" >"$BAK/nc.log" 2>&1; rc=$?
  if [ "$(sha "$INDEX")" = "$S0" ] && [ "$(sha "$VINDEX")" = "$V0" ]
    then same=yes; else same=NO; fi
  if [ $rc -ne 0 ] && [ "$same" = yes ]; then
    echo "ok   [$name] exit=$rc, index untouched"
  else
    echo "FAIL [$name] exit=$rc (want non-zero), index unchanged=$same"
    head -2 "$BAK/nc.log"; fails=$((fails+1))
  fi
  if [ "$act" = MOVE ]; then mv "$BAK/moved" "$f"; else cp "$BAK/keep" "$f"; fi
}

# The bug this whole generator exists to stop: a benchmark lands and the index
# does not know it. bench_local_time_stepping did exactly this on 2026-12-05.
nc "bench_* directory with no fragment"   examples/bench_oblique_shock/bench.toml MOVE
# `onepoint_m3_t20_n64.json` until 2026-12-05, which ROTTED: the one-point
# fragment grew into a ten-case one that reads results/summary.json and the
# per-case matrix JSONs, and stopped reading the one-point file at all -- so
# moving it away broke nothing and the control passed for no reason. Point it
# at a file the fragment actually reads, and it has teeth again.
nc "result JSON not in the tree"          examples/bench_oblique_shock/results/summary.json MOVE
nc "result JSON not in the tree"          examples/bench_riemann_suite/results.json MOVE
nc "band path absent from result JSON"    examples/bench_riemann_suite/bench.toml \
   's{band\.shock_position_cells}{band.shock_position_cells_typo}'
nc "gated value with no recorded band"    examples/bench_oblique_shock/bench.toml \
   's{band_py = "sweep\.py:BAND_BETA_DEG"\n}{}'
nc "log regex matches nothing"            examples/bench_local_time_stepping/bench.toml \
   's{max over all 5 vars = \(\[0-9\.eE\+-\]\+\)}{max over all 6 vars = ([0-9.eE+-]+)}'
nc "agg filter selects nothing"           examples/bench_riemann_suite/bench.toml \
   's{where_not = \{ l1_verdict = "PASS" \}\nop = "min"}{where = \{ l1_verdict = "NOSUCH" \}\nop = "min"}'
nc "quoted literal left the write-up"     examples/bench_riemann_suite/bench.toml \
   's{pass monotone refinement everywhere}{pass monotone refinement in every case}'
# The one declared escape from "every benchmark has a row": a fragment may say
# `indexed = false`, and then it MUST say why. Both halves are controls, because
# an escape nobody tests is an escape that turns into a hole.
# Both mutations are anchored at the start of a line (`^...`/m), because the
# words they rewrite also appear in that fragment's own comments and an
# unanchored substitution hits the comment and leaves the declaration alone --
# which is a mutation that matches, and so does not even trip the "this control
# has rotted" guard above.
nc "indexed = false with no reason"       examples/bench_viscous_periodic_shear/bench.toml \
   's{^not_indexed_reason}{some_other_key}m'
# `indexed = true` with no [[row]] and no [[doc]] is the hole; this fragment
# declares a [[doc]], so the control also needs the doc gone to be a hole at all.
nc "a fragment with no row and no escape" examples/bench_viscous_periodic_shear/bench.toml \
   's{^indexed = false}{indexed = true}m; s{^\[\[doc\]\]}{[[notadoc]]}m'

# The membership boundary. run.sh no longer carries a LIST of the gates it
# skips -- it prints them from the collected plan, so it cannot name a stale one
# -- but three files still state the COUNT, and that count went stale three
# times before it was gated. One control per file that states it, plus one for
# the other half of the boundary: the reason has to travel with the entry, as
# data run.sh can print, or run.sh has nothing to say about a gate it skipped.
#
# Each mutation is written WITHOUT the current count in it (it replaces whatever
# digits are there with 0), which is main's fix for the way these three rotted:
# a mutation naming `# -> 6` stopped matching the moment the count reached 9 and
# the control then passed by doing nothing.
nc "manifest understates the skip count"  validation/manifest.toml \
   's{(validation/rows/\*\.toml \| wc -l   # -> )\d+}{${1}0}' check
nc "run.sh understates the skip count"    validation/run.sh \
   's{(validation/rows/\*\.toml \| wc -l   # -> )\d+}{${1}0}' check
nc "CONTRIBUTING understates the count"   CONTRIBUTING.md \
   's{(validation/rows/\*\.toml \| wc -l   # -> )\d+}{${1}0}' check
nc "flagged entry loses its reason"       examples/bench_carbuncle/bench.toml \
   's{^run_by_run_sh_reason = """}{unread_run_by_run_sh_reason = """}m' check

# examples/VERIFICATION.md is the SECOND generated index: prose pages, one per
# owning directory, declared by `[[doc]]`. Its two ways to go wrong are a page
# that is not in the tree and an index that no longer matches the declarations.
nc "declared doc page missing"            examples/bench_verification/VERIFICATION.md MOVE
nc "doc declaration edited, index stale"  examples/bench_verification/bench.toml \
   's{^title = "Numerical and parallel}{title = "Renamed, numerical and parallel}m' check
nc "two fragments claim one doc page"     crates/cfd_test_harness/bench.toml \
   's{^page = "VERIFICATION\.md"$}{page = "../../examples/bench_verification/VERIFICATION.md"}m' check

$PY tools/registry.py check >/dev/null 2>&1
rc=$?; echo "restored: check exit=$rc (want 0), index sha $(sha "$INDEX"), verification index sha $(sha "$VINDEX")"
[ $rc -eq 0 ] || fails=$((fails+1))
[ "$(sha "$INDEX")" = "$S0" ] || { echo "FAIL: the tree was left modified"; fails=$((fails+1)); }
[ "$(sha "$VINDEX")" = "$V0" ] || { echo "FAIL: the verification index was left modified"; fails=$((fails+1)); }

if [ $fails -ne 0 ]; then echo "SELFTEST FAILED: $fails control(s)"; exit 1; fi
echo "SELFTEST OK: every control exits non-zero and writes nothing"
