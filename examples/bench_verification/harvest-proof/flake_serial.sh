#!/bin/bash
# The documented control: the same binary with libtest's concurrency removed.
set -u
source "$HOME/projects/.build-env"
export P4EST_PREFIX="$HOME/.local/p4est-validation"
TREE="$1"; RUNS="$2"; LABEL="$3"
cd "$TREE" || exit 1
BIN=$(cargo test --no-run -p cfd_solver --lib --features cfd_solver/mpi_backend --message-format=json 2>/dev/null \
      | python3 -I -c "
import sys, json
for l in sys.stdin:
    try: m = json.loads(l)
    except Exception: continue
    if m.get('reason')=='compiler-artifact' and m.get('profile',{}).get('test') and m.get('target',{}).get('name')=='cfd_solver':
        print(m['executable'])
" | tail -1)
echo "$LABEL binary: $BIN"
deaths=0; codes=""
for i in $(seq 1 "$RUNS"); do
  "$BIN" --test-threads=1 > "/tmp/.devnull_$$" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then deaths=$((deaths+1)); codes="$codes $rc"; fi
done
rm -f "/tmp/.devnull_$$"
echo "$LABEL SERIAL RESULT runs=$RUNS deaths=$deaths codes=[$codes]"
"$BIN" --test-threads=1 2>&1 | tail -3
