#!/usr/bin/env bash
# Diff an old/ against a new/ proof directory, ignoring only the things that are
# not results: the output path each run was told to write to, the wall clock, and
# the host name. Anything else that differs is a number that moved and is a
# FINDING, not something to re-baseline.
set -u
OLD="${1:?usage: compare.sh OLD_DIR NEW_DIR}"
NEW="${2:?usage: compare.sh OLD_DIR NEW_DIR}"
scrub() { sed -E "s#$OLD|$NEW#<OUT>#g" "$1" | grep -viE 'wall|elapsed|us/step|us/cell-step|host=|\[Elizabeths'; }
rc=0
for o in "$OLD"/*.log "$OLD"/*.json "$OLD"/*.rc; do
    [ -e "$o" ] || continue
    b="$(basename "$o")"
    # The build log is the one file that is MEANT to differ: the point of the
    # change is that the code changed. Its exit code is still compared.
    case "$b" in build.log) echo "SKIPPED    $b (the code changed; build.rc is still compared)"; continue;; esac
    n="$NEW/$b"
    if [ ! -e "$n" ]; then echo "MISSING in new: $b"; rc=1; continue; fi
    if diff -q <(scrub "$o") <(scrub "$n") > /dev/null; then
        echo "IDENTICAL  $b"
    else
        echo "DIFFERS    $b"
        diff <(scrub "$o") <(scrub "$n") | head -40
        rc=1
    fi
done
exit $rc
