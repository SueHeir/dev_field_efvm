#!/usr/bin/env bash
# Negative controls for ci/assert-record-provenance.py.
#
# `assert-record-provenance.py` currently reports "10 in grace, 0 failing",
# because the audit found that every record-bearing benchmark had already
# drifted. A gate in that state is indistinguishable, from its exit code alone,
# from a gate that has been accidentally disabled -- and that is exactly how a
# check like this dies. These controls prove it still bites, by mutation:
#
#   1 a benchmark that commits records with no stamp must FAIL. This is the
#     original defect, and it is the case a NEW benchmark hits, so it is the
#     control that matters most: it is what stops the hole being re-dug.
#   2 a benchmark in GRACE whose fingerprint matches the tree again must FAIL
#     ("remove it from GRACE"). Without this the grace list silently outlives
#     the drift it covers and never shrinks.
#   3 a malformed or future-versioned stamp must FAIL rather than be skipped.
#     A gate that ignores what it cannot parse is a gate that passes on a typo.
#
# Every mutation is restored, including on failure, and the script asserts the
# tree is clean at the end. Run from the repository root; a few seconds.
set -uo pipefail
cd "$(dirname "$0")/.."

BENCH=bench_sedov_blast
STAMP=examples/$BENCH/records.provenance.json
SAVE=$(mktemp)
trap 'cp "$SAVE" "$STAMP" 2>/dev/null; rm -f "$SAVE"' EXIT
cp "$STAMP" "$SAVE"

fails=0
want() { # want <expected-rc> <description> <grep-pattern>
  local exp=$1 desc=$2 pat=$3 out rc
  out=$(python3 -I ci/assert-record-provenance.py 2>&1); rc=$?
  if [ "$rc" != "$exp" ]; then
    echo "FAIL  $desc: exit $rc, expected $exp"; fails=$((fails+1)); return
  fi
  if ! grep -q -- "$pat" <<<"$out"; then
    echo "FAIL  $desc: exit $rc as expected but no message matching '$pat'"
    fails=$((fails+1)); return
  fi
  echo "ok    $desc (exit $rc)"
}

echo "=== baseline: the committed tree must pass"
want 0 "committed tree passes" "in grace"

echo "=== control 1: records with no stamp must fail"
rm -f "$STAMP"
want 1 "unstamped record set fails" "no provenance stamp"
cp "$SAVE" "$STAMP"

echo "=== control 2: a graced bench that matches the tree again must fail"
python3 - "$BENCH" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, "examples")
from _sweeplib import provenance as prov
root = Path(".").resolve()
bench = sys.argv[1]
bd = f"examples/{bench}"
prov.write_provenance(root / bd / prov.STAMP_NAME, root, bd, rev="HEAD",
                      records=prov.record_files(root, bd),
                      reproduces="unverified",
                      note="selftest control: re-stamped at HEAD")
PY
want 1 "grace entry whose drift ended fails" "is in GRACE"
cp "$SAVE" "$STAMP"

echo "=== control 3: a stamp from an unknown format version must fail"
echo '{"stamp_version": 99}' > "$STAMP"
want 1 "unparseable stamp fails" "stamp_version"
cp "$SAVE" "$STAMP"

echo "=== restored: the gate is green again and the tree is unmodified"
want 0 "gate green after restore" "0 failing"
if [ -n "$(git status --porcelain -- "$STAMP")" ]; then
  echo "FAIL  $STAMP was left modified by the selftest"; fails=$((fails+1))
fi

if [ "$fails" -ne 0 ]; then
  echo; echo "record-provenance selftest FAILED: $fails control(s) wrong"; exit 1
fi
echo; echo "record-provenance selftest: all controls behaved correctly"
