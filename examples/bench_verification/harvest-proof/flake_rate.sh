#!/bin/bash
# Measure the abort rate of cfd_solver's lib test binary under mpi_backend.
# $1 = tree, $2 = runs, $3 = label
set -u
source "$HOME/projects/.build-env"
export P4EST_PREFIX="$HOME/.local/p4est-validation"
TREE="$1"; RUNS="$2"; LABEL="$3"
cd "$TREE" || exit 1
cargo test --no-run -p cfd_solver --lib --features cfd_solver/mpi_backend > /dev/null 2>&1
rc=$?
if [ $rc -ne 0 ]; then echo "$LABEL BUILD FAILED rc=$rc"; exit 1; fi
BIN=$(cargo test --no-run -p cfd_solver --lib --features cfd_solver/mpi_backend --message-format=json 2>/dev/null \
      | python3 -I -c "
import sys, json
for l in sys.stdin:
    try: m = json.loads(l)
    except Exception: continue
    if m.get('reason')=='compiler-artifact' and m.get('profile',{}).get('test') and m.get('target',{}).get('name')=='cfd_solver':
        print(m['executable'])
")
BIN=$(echo "$BIN" | tail -1)
echo "$LABEL binary: $BIN"
echo "$LABEL sha256: $(sha256sum "$BIN" | cut -d' ' -f1)"
echo "$LABEL ntests: $("$BIN" --list 2>/dev/null | grep -c ': test$')"
echo "$LABEL mpi_symbol: $(nm -D --undefined-only "$BIN" 2>/dev/null | grep -c MPI_Allreduce)"
deaths=0
codes=""
for i in $(seq 1 "$RUNS"); do
  "$BIN" > /dev/null 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then deaths=$((deaths+1)); codes="$codes $rc"; fi
done
echo "$LABEL RESULT runs=$RUNS deaths=$deaths codes=[$codes]"
