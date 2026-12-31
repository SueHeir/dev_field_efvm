#!/usr/bin/env bash
# Reproducer and rate meter for the nondeterministic abort that used to redden
# the CI step "Test workspace (mpi_backend + p4est AMR tests)" at random.
#
# The defect
# ----------
# With the `mpi_backend` comm compiled in, every `#[test]` in `field_efvm_solver`'s lib
# test binary builds its own GRASS `App`, and FIELD's `CommPlugin` gives each of
# them an `MpiCommBackend` over `MPI_COMM_WORLD`. libtest runs those tests on
# several threads at once, so `cfl_system` / `cfl_generic_system` call
# `MPI_Allreduce` concurrently from different threads of one process. MPI was
# initialized by `grass_mpi`'s `mpi::initialize()`, i.e. plain `MPI_Init`, which
# provides only `MPI_THREAD_SINGLE`. Concurrent calls are therefore outside what
# the implementation promises, and in practice OpenMPI corrupts its own state:
# `free(): invalid size` or SIGSEGV inside `PMPI_Allreduce`, or a fatal
# `MPI_ERR_OP` claiming `MPI_MIN` is undefined on `MPI_DOUBLE` (a trampled
# handle). The production path only ever calls MPI from one thread per process,
# which is exactly what `MPI_THREAD_SINGLE` licenses, so the defect is the test
# harness asking for something it does not have — see
# `crates/cfd_test_harness/src/lib.rs`.
#
# The fix is the process-wide gate in `cfd_test_harness::serialize_mpi`, taken as
# the first statement of every test in the affected binaries.
#
# What this script measures
# -------------------------
# The abort is probabilistic — a few percent of runs — so it can only be
# described as a rate over many repeats. `--both` measures that rate twice on
# **one binary**: once with `CFD_TEST_MPI_GATE=off`, which switches the gate off
# and restores the old behaviour, and once with the gate on. Using one binary for
# both arms is deliberate: it rules out the two ways a before/after comparison
# like this gets faked, namely comparing two different builds and comparing
# against a build that quietly had no MPI in it at all.
#
# Usage
# -----
#   .github/scripts/mpi-thread-flake-repro.sh [RUNS] [TEST_THREADS]     # gated arm only
#   .github/scripts/mpi-thread-flake-repro.sh --both [RUNS] [TEST_THREADS]
#
#   RUNS          repeats per arm (default 60)
#   TEST_THREADS  value for libtest's --test-threads. Empty/unset leaves
#                 libtest's default (one thread per core), which is what CI runs
#                 and the only setting that reproduces. Pass 1 for the serial
#                 control, which never aborted either way.
#
# Exit status: 0 iff the gated arm had zero deaths (and, under `--both`, that is
# the only arm that has to be clean).
set -uo pipefail

BOTH=0
if [ "${1:-}" = "--both" ]; then BOTH=1; shift; fi
RUNS="${1:-60}"
TEST_THREADS="${2:-}"

cd "$(dirname "$0")/../.."
root=$(pwd)

printf 'repro: field_efvm_solver lib tests, mpi_backend comm\n'
printf 'host:          %s\n' "${MAC_RUN_HOST:-$(uname -s | sed 's/Darwin/macos/;s/Linux/linux/')-$(uname -m)}"
printf 'uname:         %s\n' "$(uname -srm)"
printf 'rustc:         %s\n' "$(rustc -V 2>&1)"
# `mpirun --version` is unhelpful on some OpenMPI 5 packagings (it tries to open a
# missing help file); ompi_info answers reliably, so try it first.
printf 'mpi:           %s\n' "$( (ompi_info --version 2>/dev/null || mpirun --version 2>&1) \
  | grep -iom1 'open mpi[^,]*' || echo unknown)"
printf 'git HEAD:      %s\n' "$(git -C "$root" rev-parse --short HEAD 2>/dev/null || echo '(no git)')"
printf 'runs per arm:  %s\n' "$RUNS"
printf 'test-threads:  %s\n' "${TEST_THREADS:-<libtest default, = cores>}"

if ! json=$(cargo test --release -p field_efvm_solver --lib \
            --features field_efvm_solver/mpi_backend --no-run --message-format=json); then
  printf 'repro: build failed\n' >&2
  exit 2
fi

bin=$(printf '%s\n' "$json" | python3 -I -c '
import json, sys
for line in sys.stdin:
    try:
        m = json.loads(line)
    except ValueError:
        continue
    if (m.get("reason") == "compiler-artifact"
            and m.get("executable")
            and m.get("profile", {}).get("test")
            and m.get("target", {}).get("name") == "field_efvm_solver"):
        print(m["executable"])
' | tail -1)
if [ -z "$bin" ] || [ ! -x "$bin" ]; then
  printf 'repro: could not locate the field_efvm_solver lib test binary\n' >&2
  exit 2
fi

printf 'binary:        %s\n' "$bin"
printf 'binary sha256: %s\n' "$( (sha256sum "$bin" 2>/dev/null || shasum -a 256 "$bin") | awk '{print $1}')"
printf 'tests in it:   %s\n' "$("$bin" --list 2>/dev/null | grep -c ': test$')"

# Positive control on the binary itself: if MPI is not actually linked in, the
# "0 aborts" arm proves nothing. An undefined dynamic MPI_Allreduce symbol is
# direct evidence that the mpi_backend comm is compiled in and will be called.
if command -v nm >/dev/null 2>&1; then
  if nm -u "$bin" 2>/dev/null | grep -q 'MPI_Allreduce'; then
    printf 'links MPI:     yes (undefined dynamic symbol MPI_Allreduce present)\n'
  else
    printf 'links MPI:     NOT DETECTED — a zero abort count would be meaningless\n'
  fi
fi
printf '\n'

# arm <label> <gate-off?>; sets ARM_DEATHS and ARM_CODES
arm() {
  local label="$1" gate_off="$2" log deaths=0 codes="" rc i first=""
  log=$(mktemp)
  printf '==== arm: %s ====\n' "$label"
  i=1
  while [ "$i" -le "$RUNS" ]; do
    if [ "$gate_off" = 1 ]; then export CFD_TEST_MPI_GATE=off; else unset CFD_TEST_MPI_GATE; fi
    if [ -n "$TEST_THREADS" ]; then
      "$bin" --test-threads="$TEST_THREADS" >"$log" 2>&1
    else
      "$bin" >"$log" 2>&1
    fi
    rc=$?
    if [ "$rc" -ne 0 ]; then
      deaths=$((deaths + 1)); codes="$codes $rc"
      if [ -z "$first" ]; then first=$(mktemp); cp "$log" "$first"; fi
      printf '  run %3d/%s: DIED rc=%s\n' "$i" "$RUNS" "$rc"
    fi
    i=$((i + 1))
  done
  unset CFD_TEST_MPI_GATE
  rm -f "$log"
  printf '  %s: %s/%s runs died   codes:%s\n' "$label" "$deaths" "$RUNS" "${codes:- none}"
  if [ -n "$first" ]; then
    printf '  ---- first failing run, tail ----\n'
    sed -n '1,200p' "$first" | tail -25 | sed 's/^/  | /'
    rm -f "$first"
  fi
  printf '\n'
  ARM_DEATHS="$deaths"
}

off_deaths="(not run)"
if [ "$BOTH" = 1 ]; then
  arm "gate OFF (CFD_TEST_MPI_GATE=off) — the old behaviour" 1
  off_deaths="$ARM_DEATHS/$RUNS"
fi
arm "gate ON (default) — the fix" 0
on_deaths="$ARM_DEATHS/$RUNS"

printf '==== summary ====\n'
printf 'gate OFF: %s aborts\n' "$off_deaths"
printf 'gate ON:  %s aborts\n' "$on_deaths"
[ "$ARM_DEATHS" -eq 0 ]
