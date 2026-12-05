#!/usr/bin/env bash
# NOTE (per-bench-registries, 2026-12-05): the example binaries moved from
# `[[bin]]` to cargo EXAMPLE targets, so `--bin <name>` is `--example <name>`
# and the artefact is `target/release/examples/<name>`. This script is rewritten
# so it still RUNS; the logs committed beside it were produced by the `--bin`
# form on the tree of their date and are left exactly as they were recorded.
# Re-runnable proof harness for the cfd_riemann/cfd_eos PROMOTE harvest.
#
# Runs EVERY gate the harvest touches and writes one log per gate into
# $1 (default docs/promote-proof/out). Exit codes are captured per gate,
# never through a pipe, and written next to each log as <gate>.rc.
#
#   docs/promote-proof/run_gates.sh docs/promote-proof/old   # at the base commit
#   docs/promote-proof/run_gates.sh docs/promote-proof/new   # at the harvest tip
#   diff -ru docs/promote-proof/old docs/promote-proof/new
#
# `arm` selects which half runs, so the two Macs can work at once:
#   ARM=a  exact-solver consumers (sod test, Toro suite gate, sod demo)
#   ARM=b  rotated-flux + gasdynamics consumers (Quirk duct, cylinder)
#   ARM=all (default)
set -u
OUT="${1:-docs/promote-proof/out}"
ARM="${ARM:-all}"
mkdir -p "$OUT"
cd "$(dirname "$0")/../.." || exit 64

run() {  # run <name> <cmd...>
    local name="$1"; shift
    echo "### $name: $*" >&2
    "$@" > "$OUT/$name.log" 2>&1
    local rc=$?
    echo "$rc" > "$OUT/$name.rc"
    echo "### $name rc=$rc" >&2
}

echo "host=$(hostname)  rustc=$(rustc --version)" > "$OUT/env.txt"

cargo build --release --bins > "$OUT/build.log" 2>&1
echo "$?" > "$OUT/build.rc"
[ "$(cat "$OUT/build.rc")" = 0 ] || { echo "BUILD FAILED"; tail -40 "$OUT/build.log"; exit 1; }

if [ "$ARM" = a ] || [ "$ARM" = all ]; then
    # (1) exact Riemann reference: the cfd_solver Sod gate and the Toro suite gate.
    run sod_exact_convergence \
        cargo test --release -p cfd_solver --test sod_exact_convergence -- --nocapture --test-threads=1
    # The Toro suite gate reads per-case output, which is not committed, so the
    # whole 40-case matrix is run into a proof-local out-dir first and gated
    # from there. 1-D, so the matrix is seconds.
    for t in sod lax toro2_123 toro3_strong_shock toro4_two_shock; do
        for s in hllc1 muscl_rk3; do
            for n in 100 200 400 800; do
                ./target/release/examples/riemann_suite examples/bench_riemann_suite/config.toml \
                    --case "$t:$s:$n" --out-dir "$OUT/riemann_out" \
                    >> "$OUT/riemann_matrix.log" 2>&1
                echo "$t:$s:$n rc=$?" >> "$OUT/riemann_matrix.rc"
            done
        done
    done
    run riemann_suite_gate \
        ./target/release/examples/riemann_suite examples/bench_riemann_suite/config.toml \
            --gate --out-dir "$OUT/riemann_out"
    run sod_shock_tube_demo ./target/release/examples/sod_shock_tube
    # The 40 per-case JSONs are bulk; the gate log and the matrix log are the
    # evidence. Drop them so the committed proof directory stays readable.
    rm -rf "$OUT/riemann_out"
    # Unit tests of the harvested modules themselves (no-ops at the base commit).
    run crate_unit_tests cargo test --release -p cfd_riemann -p cfd_eos
fi

if [ "$ARM" = b ] || [ "$ARM" = all ]; then
    # (2) RotatedFlux: every Quirk duct case, including the two non-gating
    #     diagnostics, since the duct's centre-row faces are the only
    #     non-axis-aligned faces in the repo.
    for f in rusanov hllc hllc_textbook muscl_hllc; do
        run "quirk_$f" ./target/release/examples/bench_carbuncle_quirk \
            --flux "$f" --steps 2000 --json "$OUT/quirk_$f.json"
    done
    run quirk_hllc_eps0 ./target/release/examples/bench_carbuncle_quirk \
        --flux hllc --eps 0 --steps 2000 --json "$OUT/quirk_hllc_eps0.json"
    # (3) gasdynamics (pitot / normal-shock / post-shock state): the cylinder
    #     arm. Two of the twelve gated points, the cheapest resolution, one
    #     stable flux and one that carbuncles.
    for f in rusanov hllc; do
        run "cyl_${f}_m10_n20" ./target/release/examples/bench_carbuncle_cylinder \
            --flux "$f" --mach 10 --cells-per-d 20 --json "$OUT/cyl_${f}_m10_n20.json"
    done
fi
echo "done; logs in $OUT"
