#!/usr/bin/env bash
# Final verification of the harvest: full-workspace build and test suite, exit
# codes captured directly (never through a pipe).
set -u
cd "$(dirname "$0")/../.." || exit 64
OUT="${1:-docs/promote-proof/verify}"
mkdir -p "$OUT"
echo "host=$(hostname)  rustc=$(rustc --version)" | tee "$OUT/env.txt"

cargo build --release --all-targets > "$OUT/build_all_targets.log" 2>&1
rc=$?; echo "$rc" > "$OUT/build_all_targets.rc"; echo "build --all-targets rc=$rc"

cargo test --release --workspace > "$OUT/test_workspace.log" 2>&1
rc=$?; echo "$rc" > "$OUT/test_workspace.rc"; echo "test --workspace rc=$rc"

# clippy and the registry check are NOT run here. Both are host-sensitive in
# ways that have nothing to do with this change:
#   * clippy must be the pinned 1.96.1 with CI's exact `-A` list
#     (.github/workflows/ci.yml); stable 1.100 on the Macs raises 1.100-only
#     lints in code this branch never touched.
#   * tools/registry.py needs `tomllib`, i.e. python >= 3.11, which the Macs'
#     python3 is not.
# Both are run on elizabeth-hpc instead, by final_verify_ci.sh.
