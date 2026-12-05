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
# exits non-zero if any control does not behave, so it is usable as a gate; CI
# does not run it, because it mutates the working tree.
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
  [ "$(sha "$INDEX")" = "$S0" ] && same=yes || same=NO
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
nc "result JSON not in the tree"          examples/bench_oblique_shock/results/onepoint_m3_t20_n64.json MOVE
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
# The membership boundary: run.sh and the manifest must agree on how many
# entries run.sh skips by design, and that count went stale three times.
nc "manifest understates the skip count"  validation/manifest.toml \
   's{validation/manifest\.toml   # -> 6}{validation/manifest.toml   # -> 5}' check
nc "run.sh stops naming a skipped entry"  validation/run.sh \
   's{`local_time_stepping_equivalence` \(examples/bench_local_time_stepping\)}{(an entry this comment no longer names)}' check

$PY tools/registry.py check >/dev/null 2>&1
rc=$?; echo "restored: check exit=$rc (want 0), index sha $(sha "$INDEX")"
[ $rc -eq 0 ] || fails=$((fails+1))
[ "$(sha "$INDEX")" = "$S0" ] || { echo "FAIL: the tree was left modified"; fails=$((fails+1)); }

if [ $fails -ne 0 ]; then echo "SELFTEST FAILED: $fails control(s)"; exit 1; fi
echo "SELFTEST OK: every control exits non-zero and writes nothing"
