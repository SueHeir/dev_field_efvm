#!/usr/bin/env bash
# The rank ladder, exactly as it was run. Both legs, both arms, every exit code
# captured on its own line and echoed, so a zero cannot be inherited from a
# pipe (`cargo build | tail` returns tail's status, which has produced a false
# success in this project before).
#
#   bash examples/bench_surface_loads_ranks/run_ladder.sh [NY] [SUBSTEPS]
#
# Leg A: no MPI feature at all. `field_core::CommPlugin` installs
#        `SingleProcessComm`, whose collectives are the identity. One rank.
#        This is the serial reference the ladder compares against.
# Leg B: `--features mpi_uniform` -- real MPI, no p4est, so it builds on a Mac
#        mini. `mpirun -np 1 2 4`.
#
# `mpi_uniform` and not `mpi_backend`: `mpi_backend` additionally pulls
# `field_p4est`, whose build.rs needs a p4est install that neither mini has.
# The two features enable the same `grass_mpi`/`field_core`/`field_efvm_surface` MPI
# backends; p4est is the only difference and this benchmark is a plain
# `UniformMesh`.
set -u

NY="${1:-64}"
SUBSTEPS="${2:-300}"
BIN=target/release/examples/bench_surface_loads_ranks
OUT=examples/bench_surface_loads_ranks/out
mkdir -p "$OUT"
rc_total=0
note() { echo "[ladder] $*"; }
record() {
    local label="$1" rc="$2"
    echo "EXIT ${label} = ${rc}"
    [ "$rc" -ne 0 ] && rc_total=1
    return 0
}

note "leg A: serial build, no MPI feature"
cargo build --release --example bench_surface_loads_ranks
record buildA $?

"$BIN" --mode exact --ny "$NY" --out "$OUT/serial"
record "serial:exact" $?
"$BIN" --mode cfd --ny "$NY" --steps "$SUBSTEPS" --out "$OUT/serial"
record "serial:cfd" $?

note "leg B: mpi_uniform build"
cargo build --release --example bench_surface_loads_ranks --features mpi_uniform
record buildB $?

for np in 1 2 4; do
    mpirun --oversubscribe -np "$np" "$BIN" --mode exact --ny "$NY" --out "$OUT/mpi"
    record "mpi:np${np}:exact" $?
    mpirun --oversubscribe -np "$np" "$BIN" --mode cfd --ny "$NY" --steps "$SUBSTEPS" --out "$OUT/mpi"
    record "mpi:np${np}:cfd" $?
done

note "gates (serial leg)"
"${BENCH_PYTHON:-python3}" examples/bench_surface_loads_ranks/sweep.py \
    --out "$OUT/serial" --ranks 1 --no-plot
record "gates:serial" $?

note "gates (MPI leg) + plot"
"${BENCH_PYTHON:-python3}" examples/bench_surface_loads_ranks/sweep.py --out "$OUT/mpi"
record "gates:mpi" $?

echo "LADDER_EXIT=${rc_total}"
exit "$rc_total"
