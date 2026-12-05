#!/usr/bin/env bash
# NOTE (per-bench-registries, 2026-12-05): the example binaries moved from
# `[[bin]]` to cargo EXAMPLE targets, so `--bin <name>` is `--example <name>`
# and the artefact is `target/release/examples/<name>`. This script is rewritten
# so it still RUNS; the logs committed beside it were produced by the `--bin`
# form on the tree of their date and are left exactly as they were recorded.
# The two host-sensitive checks, on elizabeth-hpc: CI's exact pinned-toolchain
# clippy invocation, and the registry/index consistency check (needs python >=
# 3.11 for tomllib). See final_verify.sh for why they are not on the Macs.
set -u
cd "$(dirname "$0")/../.." || exit 64
OUT="${1:-docs/promote-proof/verify-ci}"
mkdir -p "$OUT"
echo "host=$(hostname)" | tee "$OUT/env.txt"

# Byte-for-byte the command in .github/workflows/ci.yml.
cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings \
    -A clippy::excessive_precision \
    -A clippy::approx_constant \
    -A clippy::neg_cmp_op_on_partial_ord \
    -A clippy::doc_overindented_list_items > "$OUT/clippy.log" 2>&1
rc=$?; echo "$rc" > "$OUT/clippy.rc"; echo "clippy (CI command, 1.96.1) rc=$rc"

python3 tools/registry.py check --require-json > "$OUT/registry.log" 2>&1
rc=$?; echo "$rc" > "$OUT/registry.rc"; echo "registry check rc=$rc"

# The workspace clippy above fails on PRE-EXISTING lints in
# examples/bench_oblique_shock/main.rs (two `unnecessary_cast`, lines 1172 and
# 1191), which this branch does not touch and which reproduce at the base
# commit. clippy stops at the first failing crate, so this second pass scopes it
# to everything this branch DID change, and that pass must be clean.
cargo +1.96.1 clippy --locked -p cfd_riemann -p cfd_eos -p cfd_solver \
    --all-targets -- -D warnings \
    -A clippy::excessive_precision \
    -A clippy::approx_constant \
    -A clippy::neg_cmp_op_on_partial_ord \
    -A clippy::doc_overindented_list_items > "$OUT/clippy_changed_crates.log" 2>&1
rc=$?; echo "$rc" > "$OUT/clippy_changed_crates.rc"
echo "clippy (crates this branch changed) rc=$rc"

cargo +1.96.1 clippy --locked -p dev_field_efvm \
    --example bench_carbuncle_quirk --example bench_carbuncle_cylinder \
    --example riemann_suite --example sod_shock_tube -- -D warnings \
    -A clippy::excessive_precision \
    -A clippy::approx_constant \
    -A clippy::neg_cmp_op_on_partial_ord \
    -A clippy::doc_overindented_list_items > "$OUT/clippy_changed_bins.log" 2>&1
rc=$?; echo "$rc" > "$OUT/clippy_changed_bins.rc"
echo "clippy (binaries this branch changed) rc=$rc"
