#!/usr/bin/env bash
#
# Negative controls for examples/_sweeplib/registry.py, run on demand.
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
#   bash examples/_sweeplib/registry_selftest.sh
#   mac-run -- 'bash examples/_sweeplib/registry_selftest.sh'      # on a Mac mini
#
# The Macs ship only the system python 3.9, which has no tomllib, so there this
# needs uv; $REGISTRY_PY overrides the interpreter.
set -u
cd "$(dirname "$0")/../.."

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
echo "host=${MAC_RUN_HOST:-$(uname -s | sed 's/Darwin/macos/;s/Linux/linux/')-$(uname -m)}  python=$($PY -V 2>&1 | tail -1)"

# A clean tree first: the index must already be what the fragments generate,
# or every control below would pass for the wrong reason.
$PY examples/_sweeplib/registry.py check >"$BAK/chk.log" 2>&1
rc=$?; echo "baseline: check exit=$rc (want 0)"
[ $rc -eq 0 ] || { tail -20 "$BAK/chk.log"; echo "FAIL baseline"; exit 1; }
S0=$(sha "$INDEX")

# `--require-json` must still report the rows that are not derived. If this
# ever exits 0, every row is JSON-backed and the paragraph in registry.py's
# docstring about the remaining work needs deleting, not ignoring.
$PY examples/_sweeplib/registry.py check --require-json >/dev/null 2>&1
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
  $PY examples/_sweeplib/registry.py "$cmd" >"$BAK/nc.log" 2>&1; rc=$?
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
# `onepoint_m3_t20_n64.json` until 2026-12-05, which ROTTED: the one-point
# fragment grew into a ten-case one that reads results/summary.json and the
# per-case matrix JSONs, and stopped reading the one-point file at all -- so
# moving it away broke nothing and the control passed for no reason. Point it
# at a file the fragment actually reads, and it has teeth again.
nc "result JSON not in the tree"          examples/bench_oblique_shock/results/summary.json MOVE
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
   's{\[\[row\]\].*}{indexed = false\n}s'
nc "a fragment with no row and no escape" examples/bench_viscous_periodic_shear/bench.toml \
   's{\[\[row\]\].*}{}s'

# The membership boundary: ci_validation.py and the manifest must agree on how
# many entries ci_validation.py skips by design, and that count went stale three
# times. Both mutations below are written WITHOUT the current value in them.
nc "manifest understates the skip count"  examples/manifest.toml \
   's{(examples/manifest\.toml   # -> )\d+}{${1}0}' check
# Rename every mention of a skipped entry in ci_validation.py.
nc "ci_validation.py stops naming a skipped entry"  examples/ci_validation.py \
   's{local_time_stepping_equivalence}{local_time_stepping_NOT_NAMED_HERE}g' check

# A registered command must parse, and a skipped record must state its solver commit.
nc "command with a flag its script lacks" examples/manifest.toml \
   's{(bench_impinging_jet/sweep\.py)"}{$1 --plot"}' check
nc "command with a package that is gone"  examples/manifest.toml \
   's{-p field_efvm_solver}{-p cfd_solver}' check
nc "command with an example that is gone" examples/manifest.toml \
   's{--example poisson_mms}{--example poisson_nms}' check
nc "example that is gone, with ="         examples/manifest.toml \
   's{--example poisson_mms}{--example=poisson_nms}' check
nc "shell script that is gone"            examples/manifest.toml \
   's{command = "cargo run --release -p dev_field_efvm --example poisson_mms}{command = "bash examples/gone.sh}' check
nc "skipped record with no solver commit" examples/manifest.toml \
   's{solver_commit = "unknown"\n}{}' check

# warns <name> <commit> <text> -- a record of stokes_first made with <commit> must give
# a warning with <text> and leave the check green.
warns() {
  cp examples/manifest.toml "$BAK/keep"
  perl -0pi -e "s{(id = \"stokes_first\".*?solver_commit = )\"[^\"]*\"}{\$1\"$2\"}s" examples/manifest.toml
  $PY examples/_sweeplib/registry.py check >"$BAK/warn.log" 2>&1; local rc=$?
  if [ $rc -eq 0 ] && grep -q "WARNING.*stokes_first.*$3" "$BAK/warn.log"; then
    echo "ok   [$1] warns, exit=0"
  else
    echo "FAIL [$1] exit=$rc (want 0 and a warning)"; fails=$((fails+1))
  fi
  cp "$BAK/keep" examples/manifest.toml
}
# Forms that must pass.
cp examples/manifest.toml "$BAK/keep"
perl -0pi -e 's{command = "cargo run --release -p dev_field_efvm --example poisson_mms}{command = "bash .github/scripts/rank-seam-tests.sh --forest && python3 examples/bench_wieting_cylinder/sweep.py --help && ./target/release/examples/bench_moving_ibm_nozzle --mode mpi && cargo test --test=poiseuille_channel_validation && cargo run --example=poisson_mms}' examples/manifest.toml
if cmp -s examples/manifest.toml "$BAK/keep"; then
  echo "FAIL [valid forms]: the mutation matched nothing"; fails=$((fails+1))
elif $PY examples/_sweeplib/registry.py check >"$BAK/forms.log" 2>&1; then
  echo "ok   [valid forms pass]"
else
  echo "FAIL [valid forms]"; grep manifest.toml: "$BAK/forms.log"; fails=$((fails+1))
fi
cp "$BAK/keep" examples/manifest.toml

warns "record older than its crates"      f2707db0 "field_efvm_solver"
warns "commit that is not in the clone"   0123456 "not in this clone"
warns "record made with an older FIELD"   5a0d0155 "FIELD went from 5c26fda to"

# The two questions behind those warnings, on commits whose answer is known: ecaa3c77
# changed comments only, 5edeb07b changed code, fe09d495 changed a message.
if $PY - <<'PYTHON'
import sys
sys.path.insert(0, "examples/_sweeplib")
import registry
crates = [(c, registry.code_changed(f"{c}^", c, "crates")) for c in ("ecaa3c77", "5edeb07b", "fe09d495")]
assert [changed for _, changed in crates] == [False, True, True], crates
assert registry.locked_revisions("5a0d0155") == {"FIELD": "5c26fda", "GRASS": "3e00781"}
assert registry.locked_revisions("0123456") == {}
PYTHON
then echo "ok   [comments, code and locked revisions are told apart]"
else echo "FAIL [comments, code and locked revisions]"; fails=$((fails+1)); fi

$PY examples/_sweeplib/registry.py check >/dev/null 2>&1
rc=$?; echo "restored: check exit=$rc (want 0), index sha $(sha "$INDEX")"
[ $rc -eq 0 ] || fails=$((fails+1))
[ "$(sha "$INDEX")" = "$S0" ] || { echo "FAIL: the tree was left modified"; fails=$((fails+1)); }

if [ $fails -ne 0 ]; then echo "SELFTEST FAILED: $fails control(s)"; exit 1; fi
echo "SELFTEST OK: every control exits non-zero and writes nothing"
