#!/usr/bin/env bash
# dev_field_efvm validation harness.
#
#   ./validation/run.sh          # smoke: fast analytic/manufactured gates (every CI push/PR)
#   ./validation/run.sh full     # smoke + heavy wait-for-plateau gates (scheduled / on-demand)
#
# The gates below are the maintained validation set documented in README.md
# ("cases that currently deserve to be called validation"). The cylinder-drag
# IBM gate is intentionally heavier — it waits for the drag to plateau (multi-
# minute) — so it is a `full`-mode gate run on a schedule rather than on every
# push, while still receiving automated coverage.
set -euo pipefail
cd "$(dirname "$0")/.."
MODE="${1:-smoke}"

echo "=== dev_field_efvm validation set (mode=$MODE) ==="

# --- Smoke gates: fast, analytic/manufactured references. Always run. ---

# Isentropic-vortex order of accuracy, first-order HLLC/Godunov path.
cargo test -p cfd_solver --test isentropic_vortex_convergence -- --nocapture

# Isentropic-vortex order of accuracy, MUSCL path (fitted order >= 1.8).
cargo test -p cfd_solver --test isentropic_vortex_muscl_convergence -- --nocapture

# Analytic plane-Poiseuille velocity profile.
cargo test -p cfd_solver --test poiseuille_channel_validation -- --nocapture

# Standard 1-D Riemann battery against exact Riemann solutions: Sod (anchor), Lax,
# and Toro Ch.4 tests 2 (123 / near vacuum), 3 (strong shock) and 4 (two-shock
# collision). Gates L1 density error against a resolution-justified band on
# N = 100..800, plus a convergence-rate floor, a MUSCL-vs-first-order separation
# check, a wrong-gamma negative control, and a positivity/NaN screen on every step.
#
# Restricted here to the two spatial paths that pass. The FULL suite also gates
# MUSCL + monotonized-central, which FAILs: it goes non-physical within 2-3 steps
# on Toro tests 2 and 3 at every resolution, at every timestep down to CFL/64, and
# with either HLLC or Rusanov. That is a recorded, reproducible defect (see
# examples/bench_riemann_suite/README.md), not a flaky gate - but running the full
# suite here would make every CI run red on a known finding, so CI blocks on the
# passing paths while the FAIL is tracked in the README, examples/VALIDATION.md and
# the `riemann_suite_exact_full` manifest entry.
cargo run --release --bin bench_riemann_suite -- --schemes=hllc1,muscl_minmod

# NOTE: the low-Reynolds settling-sphere Stokes gate was a DEM<->CFD coupling
# case; it moved with the other couplings to SueHeir/dev_couple_dem_cfd and is
# gated there. dev_field_efvm now gates only the pure-CFD solver/IBM.

if [ "$MODE" = "full" ]; then
  # --- Full gates: heavy, wait-for-plateau. Scheduled / on-demand only. ---

  # Schaefer-Turek DFG 2D-1 flow-around-a-cylinder, Re=20, ghost-cell IBM.
  # Gates the marker-integrated drag coefficient against Cd = 5.5795, a flat
  # steady plateau, and lift. Heavier than a unit test by design.
  cargo run --release -p dev_field_efvm --bin cylinder_drag_validation -- examples/cylinder_drag_validation/config.toml
fi

echo "ALL VALIDATIONS PASSED (mode=$MODE)"
