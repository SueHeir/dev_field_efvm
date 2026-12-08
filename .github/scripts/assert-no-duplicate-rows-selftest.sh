#!/usr/bin/env bash
#
# Negative controls for .github/scripts/assert-no-duplicate-rows.py.
#
# A checker that has never been seen to fail is not a check. These two fixtures
# are the control: .github/scripts/fixtures/dup-rows-bad.md is the real 2026-12-05 defect
# reduced to its shape (one benchmark with four different PASS/FAIL tallies in
# one table) and must exit 1 with five findings; .github/scripts/fixtures/dup-rows-ok.md
# collects every pattern in the real documents that LOOKS like a duplicate and
# is not, and must exit 0. The second fixture is the load-bearing one: a rule
# that fires on `README.md`'s two legitimate `origin/main` rows would be turned
# off within a day.
#
#   bash .github/scripts/assert-no-duplicate-rows-selftest.sh
set -u
cd "$(dirname "$0")/../.."

CHECK="python3 -I .github/scripts/assert-no-duplicate-rows.py"
fails=0

out=$($CHECK .github/scripts/fixtures/dup-rows-ok.md 2>&1); rc=$?
if [ $rc -eq 0 ]; then
  echo "ok   [legitimate repetition is not an error] exit=0"
else
  echo "FAIL [legitimate repetition is not an error] exit=$rc"; echo "$out"
  fails=$((fails+1))
fi

out=$($CHECK .github/scripts/fixtures/dup-rows-bad.md 2>&1); rc=$?
n=$(printf '%s\n' "$out" | grep -c '^  \* ')
if [ $rc -ne 0 ] && [ "$n" -eq 5 ]; then
  echo "ok   [a union-merged table is an error] exit=$rc, 5 findings"
else
  echo "FAIL [a union-merged table is an error] exit=$rc, $n findings (want non-zero, 5)"
  echo "$out"; fails=$((fails+1))
fi

# The real documents, which must be clean. Same invocation CI makes.
out=$($CHECK 2>&1); rc=$?
if [ $rc -eq 0 ]; then
  echo "ok   [the committed documents are clean] exit=0"
else
  echo "FAIL [the committed documents are clean] exit=$rc"; echo "$out"
  fails=$((fails+1))
fi

if [ $fails -ne 0 ]; then echo "SELFTEST FAILED: $fails control(s)"; exit 1; fi
echo "SELFTEST OK"
