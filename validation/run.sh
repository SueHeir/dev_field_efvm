#!/usr/bin/env bash
# dev_field_efvm validation harness.
#
#   ./validation/run.sh          # smoke: fast analytic/manufactured gates (every CI push/PR)
#   ./validation/run.sh full     # smoke + heavy, MPI and p4est gates (scheduled / on-demand)
#
# Membership is declared in validation/manifest.toml, which is the reviewer-facing
# source of truth for "what is a gate, against what reference, to what band". This
# script runs exactly the [[validation]] and [[verification]] entries there, in the
# same modes. The [[demo]] entries (sod_shock_tube, config_driven) are deliberately
# NOT run here: they compare against nothing and print no verdict, so a green
# validation run must not depend on them.
#
# Every gate below exits non-zero when its number leaves its declared band, so
# `set -e` is what makes this script a gate and not a report.
#
# ONE gate (`riemann_suite`) has a DECLARED, argued FAIL in its committed result
# and so exits non-zero every time. It is not excluded for that; it is run under
# an expected-failure contract -- its failing set must match a committed file key
# for key, and any difference wedges the set red -- and it is named on the
# summary line as "DECLARED FAIL, reproduced (not passed)". A KNOWN_FAIL is
# never a pass, and the "ALL VALIDATIONS PASSED" wording is withheld whenever
# the list is non-empty.
set -euo pipefail
cd "$(dirname "$0")/.."
MODE="${1:-smoke}"

echo "=== dev_field_efvm validation set (mode=$MODE) ==="

SKIPPED=()
# Gates whose DECLARED, committed result contains a FAIL, and which this script
# runs anyway by requiring that the failing set be exactly the declared one. A
# KNOWN_FAIL is NOT a pass: it is named on the summary line, and the "ALL
# VALIDATIONS PASSED" wording is withheld whenever the list is non-empty.
KNOWN_FAIL=()
# Scratch for the riemann_suite expected-failure diff. Never /tmp: on
# elizabeth-hpc /tmp is tmpfs (RAM).
riemann_tmp="$(mktemp -d "${TMPDIR:-.}/riemann-gate.XXXXXX")"
trap 'rm -rf "$riemann_tmp"' EXIT
riemann_log="$riemann_tmp/gate.log"
riemann_got="$riemann_tmp/fails-got.txt"
riemann_want="$riemann_tmp/fails-declared.txt"

# --- Smoke gates: fast, analytic/manufactured references. Always run. ---

# Isentropic-vortex order of accuracy, first-order HLLC/Godunov path.
cargo test -p cfd_solver --test isentropic_vortex_convergence -- --nocapture

# Isentropic-vortex order of accuracy, MUSCL path (fitted order >= 1.8).
cargo test -p cfd_solver --test isentropic_vortex_muscl_convergence -- --nocapture

# Analytic plane-Poiseuille velocity profile.
cargo test -p cfd_solver --test poiseuille_channel_validation -- --nocapture

# THE Sod exact-Riemann gate: L1 density vs a self-contained exact Riemann
# solution at t = 6e-4 s, each grid under 0.25/sqrt(N), plus a wrong-gamma
# negative control that must fail the same bound without converging away.
# (The examples/sod_shock_tube and examples/config_driven binaries are DEMOS and
# gate nothing — this cargo test is where the Sod claim is actually earned.)
cargo test -p cfd_solver --test sod_exact_convergence -- --nocapture

# Exact Euler contact/entropy wave through the periodic x boundary: first-order
# band 1.0 +/- 0.25 on L1(rho) plus a 1e-12 total-mass-drift gate. ~1 s.
cargo run --release -p dev_field_efvm --bin periodic_advected_pulse -- \
  examples/periodic_advected_pulse/config.toml

# FIELD global solve (PCG + geometric multigrid) against the manufactured
# solution u = sin(pi x/L) sin(pi y/L): order 2.0 +/- 0.2, finest L2 <= 2e-4. ~1 s.
cargo run --release -p dev_field_efvm --bin poisson_mms -- \
  examples/poisson_mms/config.toml

# Cut-cell surface-load handoff on an analytic sphere against exact volume,
# a uniform-pressure null force, and Archimedes buoyancy. ~1 s.
cargo run --release -p dev_field_efvm --bin sphere_drag_resolved -- \
  examples/sphere_drag_resolved/config.toml

# Steady planar Couette against the exact linear profile u = U y/H and the exact
# constant wall shear mu*U/H read out of the solver's OWN viscous operator -- the
# gate that pins the sign and the coefficient of the x-momentum viscous flux at a
# wall. Its two four-level ladders are generated on the Mac minis (the relax
# levels are O(ny^3) explicit viscous substeps), so what runs here is the gating
# stage over the COMMITTED evidence: `--gate` re-applies every band to
# examples/bench_viscous_analytic/out/json/*.json and exits non-zero on any
# non-PASS, with no compute, no matplotlib and no file writes. Regenerate the
# evidence itself with --build/--run/--plot (see that README Sec. 7). <1 s.
python3 examples/bench_viscous_analytic/sweep.py --gate

# NOTE: the low-Reynolds settling-sphere Stokes gate was a DEM<->CFD coupling
# case; it moved with the other couplings to SueHeir/dev_couple_dem_cfd and is
# gated there. dev_field_efvm now gates only the pure-CFD solver/IBM.

# Numerical verification gates (examples/bench_verification, written up in
# examples/VERIFICATION.md). Exact-invariant checks on the discretisation:
# free-stream preservation and discrete conservation. ~1 min together, serial,
# no p4est needed. The negative control exits 0 only when its injected mass leak
# really does trip the conservation band, so a blind gate fails the harness.
cargo run --release -p dev_field_efvm --bin bench_verification -- freestream-uniform
cargo run --release -p dev_field_efvm --bin bench_verification -- conservation
cargo run --release -p dev_field_efvm --bin bench_verification -- conservation-control

# The structured and generic CFL paths must return the SAME dt on the same
# uniform mesh, at five cell aspect ratios (verification
# cfl_consistency_dt_agreement). Two scheduler passes over a few thousand
# cells: under a second, serial, no p4est, no time integration. It used to be
# bundled into the quarter-hour bench_cfl_consistency binary and so was skipped
# on every box without p4est, which is exactly backwards -- it is the cheapest
# gate in the set and it pins the defect that made every AMR-versus-uniform
# comparison in this repo not like-for-like. Exits 1 outside the band and 3 if
# a per-case wall-clock cap is hit; it never reports an unrun case as a pass.
cargo run --release -p dev_field_efvm --bin bench_cfl_dt_agreement -- \
  examples/bench_cfl_consistency/results_dt.json

if [ "$MODE" = "full" ]; then
  # --- Full gates: heavy (minutes), or needing MPI / p4est. ---

  # Declarative isentropic-vortex sweep N = 40..320 to t = 1 against the exact
  # translated Shu vortex, order 1.0 +/- 0.2. Same physics as the smoke cargo
  # test above but through the TOML path, and ~2 min, so it is a full gate.
  cargo run --release -p dev_field_efvm --bin isentropic_vortex -- \
    examples/isentropic_vortex/config.toml

  # Schaefer-Turek DFG 2D-1 flow-around-a-cylinder, Re=20, ghost-cell IBM.
  # Gates the marker-integrated drag coefficient against Cd = 5.5795, a flat
  # steady plateau, and lift. Heavier than a unit test by design.
  cargo run --release -p dev_field_efvm --bin cylinder_drag_validation -- \
    examples/cylinder_drag_validation/config.toml

  # 3-D analogue: resolved sphere drag at Re=20 against the Schiller-Naumann
  # correlation Cd = 2.6095 (5% band) plus a 3% peak-to-peak steadiness gate.
  cargo run --release -p dev_field_efvm --bin sphere_drag_validation -- \
    examples/sphere_drag_validation/config.toml

  # Drafting-kissing-tumbling phase gates for the resolved two-particle IBM.
  # Qualitative (the thresholds are repo-chosen scales, see the manifest), and
  # the longest case in the set: 62000 steps on a 120x390 grid.
  cargo run --release -p dev_field_efvm --bin dkt_sedimentation -- \
    examples/dkt_sedimentation/config.toml

  # Woodward-Colella two interacting blast waves at t = 0.038: wave positions and
  # peak density against the paper's own Fig. 2h, and a four-level L1 ladder
  # against a self-generated N = 12800 reference, cross-checked against the
  # published Godunov and MUSCL errors of its Table I. Three schemes (first-order
  # HLLC, MUSCL+SSP-RK3, first-order Rusanov) so limiter and flux sensitivity are
  # both visible, plus a positivity tripwire that FAILS rather than clipping.
  # The heaviest gate in the set: ~25 min serial, dominated by the reference run.
  # `--all` runs the matrix then gates it; examples/bench_blast_waves/sweep.py
  # does the same work in parallel across the Mac minis and also replots.
  cargo run --release -p dev_field_efvm --bin blast_waves -- \
    examples/bench_blast_waves/config.toml --all

  # NOT RUN HERE, deliberately: the `carbuncle` entry in validation/manifest.toml
  # (examples/bench_carbuncle, Quirk's odd-even duct + the hypersonic cylinder
  # carbuncle). Its declared and reproduced result CONTAINS FAILS -- it exists to
  # establish that this repo's Hllc grows a carbuncle at 40 cells/D -- and every
  # one of its cases exits 0 on a FAIL so that the FAIL is recorded evidence
  # rather than a harness error. Both properties are incompatible with this
  # script, whose `set -e` contract is "non-zero exit = a number left its band":
  # adding it would either print "ALL VALIDATIONS PASSED" over a known carbuncle
  # or wedge the set red forever on the FAIL that is the deliverable. Its
  # per-case verdicts are committed as examples/bench_carbuncle/out/json/*.json
  # and its README table and plots regenerate from those alone. Run it on demand:
  #   python3 examples/bench_carbuncle/sweep.py --build   # once per Mac
  #   python3 examples/bench_carbuncle/sweep.py --run     # 17 cases, both Macs
  #   python3 examples/bench_carbuncle/sweep.py --plot    # plots + README table
  # NOT RUN HERE EITHER, deliberately: the `billig_standoff_m6` entry
  # (examples/bench_billig_standoff, the Billig/Ambrosio-Wortman bow-shock
  # standoff at M = 6 on a four-grid ladder). Its declared, reproduced result is
  # WITHHELD -- the front carbuncles from 80 cells/D upward, so the ladder is
  # non-monotone and no standoff value is reportable -- and `sweep.py graph`
  # exits 0 on a WITHHELD because a WITHHELD is evidence, not a harness error.
  # Wiring it in would print "ALL VALIDATIONS PASSED" over a benchmark that
  # reported no number. It also needs ONE Mac mini and ~1 h of wall clock for
  # six cases (run.sh's heaviest current gate is ~25 min serial), and its
  # aggregation step needs numpy + matplotlib from $BENCH_PYTHON. Its per-case
  # verdicts are committed as examples/bench_billig_standoff/data/case_*.json
  # and its README tables and six figures regenerate from those alone. Run it on
  # demand, on ONE host:
  #   python3 examples/bench_billig_standoff/sweep.py start --hosts mini-2 --jobs 6
  #   BENCH_PYTHON=~/.venvs/bench/bin/python3 ~/.venvs/bench/bin/python3 \
  #       examples/bench_billig_standoff/sweep.py graph

  # Every manifest entry run.sh skips by design is flagged there with
  # `run_by_run_sh = false`, so the two files can be checked against each other
  # without reading these comments. The two argued above are `carbuncle` and
  # `billig_standoff_m6`; see the manifest's MEMBERSHIP BOUNDARY paragraph for
  # the full list and each one's reason.
  # The Toro Ch.4 Riemann suite against the exact solution (five tests x two
  # schemes x four resolutions = 40 cases, ~30 s of CPU in total; gates the
  # per-test L1 band, monotone refinement, shock position, positivity, wave
  # containment and the star-state/plateau values). RUN HERE as of 2026-12-05:
  # its `run_by_run_sh = false` is gone from the manifest, because the
  # first-order L1 band that used to break is now per test and is met by all 40
  # cases.
  #
  # It still exits NON-ZERO, because the star-state/plateau gate added in the
  # same change FAILS on the 123 / double-rarefaction problem: both schemes get
  # that test's near-vacuum star state wrong by up to a factor of 7 in pressure.
  # That is a measured accuracy limitation, recorded in the README, in
  # validation/manifest.toml and in results.json, and it is NOT being widened
  # away. So this script does not swallow the non-zero exit -- it requires it to
  # be EXACTLY the failing set declared in
  # examples/bench_riemann_suite/reference/known_fails.txt, key for key. A new
  # failure, a vanished failure or a changed key all fail this block and wedge
  # the set red, which is what a regression gate on a known defect should do.
  # Going green requires a commit that edits that file and says why.
  set +e
  cargo run --release -p dev_field_efvm --bin riemann_suite -- \
    examples/bench_riemann_suite/config.toml --all > "$riemann_log" 2>&1
  riemann_rc=$?
  set -e
  awk '/^  \[FAIL\]/{print $2, $3}' "$riemann_log" | sed 's/:$//' | sort \
    > "$riemann_got"
  grep -v '^#' examples/bench_riemann_suite/reference/known_fails.txt \
    | sed '/^[[:space:]]*$/d' | sort > "$riemann_want"
  if [ "$riemann_rc" = 0 ]; then
    echo "FAILED validation riemann_suite: the gate exited 0, but" \
         "reference/known_fails.txt declares $(wc -l < "$riemann_want") failing" \
         "window(s). If the solver really improved, update that file in a commit" \
         "that says so. Log: $riemann_log"
    exit 1
  fi
  if ! diff -u "$riemann_want" "$riemann_got"; then
    echo "FAILED validation riemann_suite: the failing set is not the declared" \
         "one (left = declared in reference/known_fails.txt, right = this run)." \
         "Log: $riemann_log"
    exit 1
  fi
  echo "riemann_suite: reproduced its declared FAIL set" \
       "($(wc -l < "$riemann_got") plateau window(s) on toro2_123); every other" \
       "declared band held. See examples/bench_riemann_suite/README.md."
  KNOWN_FAIL+=("riemann_suite")

  # Those are not the only manifest entries run.sh skips by design. There are
  # SEVEN: `carbuncle` and `billig_standoff_m6`, recorded above, plus
  # `stokes_first` (examples/bench_stokes_first), `bench_sedov_blast`
  # (examples/bench_sedov_blast), `local_time_stepping_equivalence`
  # (examples/bench_local_time_stepping), `amr_interface_order`
  # (examples/bench_amr_interface_order) and `shu_osher_entropy_wave`
  # (examples/bench_shu_osher), which are not mentioned anywhere else in this
  # script. Four of the seven skip for the carbuncle reason -- each records
  # deliberate FAILs or a WITHHELD and each exits 0 on it. Two exit NON-zero on
  # their recorded FAIL and would wedge this script's `set -e` red forever over
  # a deliverable: `amr_interface_order`, whose `first_order` CONTROL ladder
  # misses a band that was declared before the first run and deliberately not
  # widened (its claim under test, MUSCL's 2nd order across a 2:1 AMR seam,
  # PASSES), and which also needs p4est, which neither Mac has, so it runs on
  # elizabeth-hpc only; and `shu_osher_entropy_wave`, whose single gated
  # resolution misses its entropy-wave amplitude band, likewise declared before
  # the first run and likewise not widened. The last,
  # `local_time_stepping_equivalence`, is different again and is NOT a recorded
  # failure: its one gated timing number is host-load sensitive, so running it
  # inside a suite that saturates the machine would make a real gate flaky; its
  # equivalence claims are gated host-independently by `cargo test -p
  # cfd_steady`, which every push runs.
  #
  # `riemann_suite` was one of this set until 2026-12-05 and is no longer
  # skipped. It is the third gate that exits non-zero on a declared FAIL, and it
  # is run above under the expected-failure contract instead: the failing set
  # must equal reference/known_fails.txt key for key. That is the pattern to
  # prefer over `run_by_run_sh = false` wherever a gate can state its failing
  # set that precisely -- `shu_osher_entropy_wave` (one case, one band) and
  # `amr_interface_order` are the obvious next candidates.
  #
  # The eighth skip is `ausm_plus_up` (examples/bench_ausm_plus_up), named again
  # in its own paragraph further down: the carbuncle reason, inherited, because
  # one of its four arms IS the carbuncle pair run with --flux ausm. It landed on
  # main while this change was in review, so the list above names seven and the
  # flag count is eight.
  #
  # All eight are flagged in the manifest with `run_by_run_sh = false`, and the
  # two files are now CHECKED against each other rather than merely claiming to
  # agree -- `tools/registry.py check`, which CI runs, re-counts the flag,
  # requires the number on the line below to match the manifest's copy of the
  # same line, and requires every flagged id to be named in this file:
  #   grep -c '^run_by_run_sh = false' validation/manifest.toml   # -> 9
  # The prose above says "eight" and the checked number says NINE: main went
  # 8 -> 10 while this branch went 8 -> 7 by removing riemann_suite's flag, so
  # the merged figure is 9. Which is exactly the failure mode the paragraph
  # below is about, happening again -- and exactly why the NUMBER, not the word,
  # is what `tools/registry.py check` re-counts.
  # This comment said "the ONLY manifest entry" when only carbuncle was skipped,
  # then "those two", while stokes_first and bench_sedov_blast had carried the
  # flag since before either sentence was written, then "FIVE" one commit before
  # the sixth landed, and "SIX" one commit before the seventh. The list above
  # reads SEVEN, and the flag count EIGHT, only because three changes crossed:
  # `shu_osher_entropy_wave` and `ausm_plus_up` each added a flag while
  # `riemann_suite` removed one. The word is not what is trusted -- the number
  # on the line above is, and `tools/registry.py check` re-counts it.
  # Run them on
  # demand; each entry's `command` in the manifest is the exact invocation, and
  # the first two re-gate from their own committed JSON:
  #   python3 examples/bench_stokes_first/sweep.py --run-local
  #   python3 examples/bench_sedov_blast/sweep.py --gate-only
  #   cargo run --release --bin bench_local_time_stepping -- --case all
  #   examples/bench_amr_interface_order/sweep.py --plot   # re-gate; --run to re-measure
  #   $BENCH_PYTHON examples/bench_shu_osher/sweep.py     # re-gate; --run to re-measure
  #
  # The tenth is `ausm_entropy_fix_sound_speed`
  # (examples/bench_ausm_entropy_fix), appended 2026-12-05: one of its three
  # gated a_1/2 variants is SUPPOSED to fail arm 2 -- Liou 2006 Fig. 5 is the
  # statement that Eq. (28) preserves an entropy-violating expansion shock, so
  # reproducing that failure is the verification -- and its Quirk duct arm
  # carries bench_carbuncle's recorded FAIL against the same unchanged 1e-2
  # band. Same contract: every case exits 0 so a FAIL is evidence.
  #   python3 examples/bench_ausm_entropy_fix/sweep.py --plot  # re-gate from committed JSON

  # Attached oblique shock on a wedge: the shock angle beta measured from the
  # density gradient against the exact theta-beta-M relation (Anderson2006 2nd
  # ed. Eq. 2.16), plus p2/p1, rho2/rho1 and M2 against Eqs. (2.1), (2.3) and
  # (2.6)/(2.8). See examples/bench_oblique_shock/README.md Sec. 3.
  #
  # TEN gated cases against eight bands each: a Mach-theta matrix, M in {2,3,5}
  # x theta in {10,20} deg at nx=64, plus a four-level grid ladder, nx in
  # {64,96,128,192}, on the M=3 theta=20 deg point only. An eleventh case, a
  # near-detachment probe at theta/theta_max = 0.98, is scored and printed in
  # full but excluded from the exit status by a declaration made before it ran
  # (README Sec. 5.1) -- its bands are evaluated, not relaxed.
  #
  # Like the Prandtl-Meyer gate below, this is a JUDGE, not a re-run: it scores
  # the eleven committed per-case JSONs in examples/bench_oblique_shock/results/
  # against the bands declared in sweep.py, regenerates RESULTS.md, summary.json
  # and the four plots, and exits non-zero if any gated case is outside any band
  # or missing. Re-running the solver is
  # `examples/bench_oblique_shock/run_matrix.sh` and takes ~10 min on one Mac;
  # the judge is seconds. The bands themselves are byte-for-byte the ones the
  # one-case predecessor fixed before its run; this gate added cases, not slack.
  "${BENCH_PYTHON:-python3}" examples/bench_oblique_shock/sweep.py
  # NOT RUN HERE either, for exactly the same reason: the `ausm_plus_up` entry
  # (examples/bench_ausm_plus_up, AUSM+-up vs HLLC on the low-Mach vortex, the
  # carbuncle pair and the Billig standoff). Its declared and reproduced result
  # also CONTAINS FAILS -- the Quirk duct, and the low-Mach vortex at CFL 0.3 --
  # and its cases also exit 0 on a FAIL. Run it on demand:
  #   python3 examples/bench_ausm_plus_up/sweep.py --build
  #   python3 examples/bench_ausm_plus_up/sweep.py --run
  #   python3 examples/bench_ausm_plus_up/sweep.py --standoff  # arm (C), no physics
  #   python3 examples/bench_ausm_plus_up/sweep.py --plot
  # `--standoff` is the only stage that needs no compute at all: it re-measures
  # the Billig arm from the cylinder JSONs already in the tree. On this host it
  # needs `source ~/projects/.build-env` first, because it shells out to
  # `cargo run` and mpi-sys' bindgen step fails without it.
  # That benchmark's Sod/Toro arm IS run here: it lives in
  # crates/cfd_solver/tests/sod_exact_convergence.rs and is covered by the
  # `sod_exact_convergence` command above, which now gates HLLC and AUSM+-up
  # against the same band on the same grids.
  #
  # These TWO manifest entries are the only ones run.sh skips by design; both
  # are flagged there with `run_by_run_sh = false`, so the two files can be
  # checked against each other without reading this comment.

  # Centred Prandtl-Meyer expansion fan, judged against the exact centred-
  # expansion solution (Anderson 3rd ed. Sec. 4.14). This gate is a JUDGE, not a
  # re-run: it scores the twelve committed per-case JSONs in
  # examples/bench_prandtl_meyer/results/ against the bands declared in sweep.py
  # and exits non-zero if any point is outside its band or any case is missing.
  # One of the twelve, m5_t20, is WITHHELD -- it goes non-physical, its band was
  # not widened, and it is scored and printed in full but excluded from the exit
  # status, so this gate stays a regression check on what currently works. That
  # is recorded in the manifest's `measured` and in the README, not only here.
  # Re-running the solver is `examples/bench_prandtl_meyer/run_cases.sh` and
  # takes tens of minutes on both Macs; the judge is seconds and needs only the
  # standard library, which is why it and not the sweep is what CI gates.
  # The exact-solution implementation itself is pinned against the textbook's own
  # tabulated values by sixteen unit tests, run here and by `cargo test
  # --workspace` in CI.
  cargo test --release -p dev_field_efvm --bin bench_prandtl_meyer
  python3 examples/bench_prandtl_meyer/sweep.py --judge-only

  # --- p4est / MPI gates ------------------------------------------------------
  #
  # The remaining gates need the `mpi_backend` feature, which pulls field_p4est
  # and therefore a p4est install (P4EST_PREFIX, or field_p4est's sibling
  # toy-cfd fallback); the two multi-rank ones also need an MPI launcher. CI
  # installs both and sets P4EST_PREFIX=/usr, and runs this script in `full` mode
  # on its nightly schedule, so these gates do execute there. On a developer box
  # without p4est a prerequisite is absent, and then the affected gates are
  # reported as SKIPPED by name rather than silently dropped. A SKIP IS NOT A
  # PASS: the
  # summary line at the end names every one of them, and the "ALL VALIDATIONS
  # PASSED" wording is withheld whenever anything was skipped.
  #
  # p4est_multirank and restart_determinism are VERIFICATION gates: they are real
  # gates (non-zero exit), but they compare the code to itself, so they are not
  # evidence of physical fidelity. p4est_isentropic_vortex_order is a validation
  # (exact Shu vortex).
  have_mpirun=0
  if command -v mpirun >/dev/null 2>&1; then
    have_mpirun=1
  fi
  have_p4est=0
  if [ -n "${P4EST_PREFIX:-}" ] && [ -d "${P4EST_PREFIX}/include" ]; then
    have_p4est=1
  elif [ -d "../toy-cfd/third_party/p4est-install/include" ]; then
    have_p4est=1
  fi

  if [ "$have_p4est" = 1 ]; then
    # Shu vortex order on a statically refined p4est forest: band 1.0 +/- 0.2,
    # finest-pair >= 0.85, finest L1 < 4e-3. Needs p4est, not an MPI launcher.
    cargo test -p test_cfd --features mpi_backend \
      --test p4est_isentropic_vortex_order -- --nocapture
  else
    echo "SKIPPED validation p4est_isentropic_vortex_order (no p4est install; set P4EST_PREFIX to a dir with include/ and lib/)"
    SKIPPED+=("p4est_isentropic_vortex_order")
  fi

  if [ "$have_p4est" = 1 ]; then
    # The Shu vortex must keep its observed order on a uniform AND a forest mesh
    # at matched CFL (validation cfl_consistency_vortex_order). 9-15 min. This
    # binary also re-runs the cheap dt-agreement gate executed in the smoke set
    # above, as a cross-check that the two binaries of that example still agree
    # (sweep.py compares the two JSON blocks and refuses to plot if they do
    # not); the verdict of record for cfl_consistency_dt_agreement is the smoke
    # run's results_dt.json, not this file.
    cargo run --release -p dev_field_efvm --features mpi_backend \
      --bin bench_cfl_consistency -- examples/bench_cfl_consistency/results.json
  else
    echo "SKIPPED validation cfl_consistency_vortex_order (no p4est install; set P4EST_PREFIX to a dir with include/ and lib/)"
    SKIPPED+=("cfl_consistency_vortex_order")
  fi

  if [ "$have_mpirun" = 1 ] && [ "$have_p4est" = 1 ]; then
    cargo build --release -p dev_field_efvm \
      --bin restart_determinism --bin p4est_multirank --features mpi_backend

    # Bitwise checkpoint replay + rank-count-invariant digest, at both rank
    # counts the same binary gates.
    mpirun -np 1 target/release/restart_determinism
    mpirun -np 2 target/release/restart_determinism

    # Cross-rank p4est ghost layer: non-vacuous exchange, exactly-preserved
    # uniform flow, global mass conservation, closed coarse/fine seam.
    mpirun -np 2 target/release/p4est_multirank

    # bench_verification's two remaining gates (examples/VERIFICATION.md):
    # free-stream preservation across p4est 2:1 refinement jumps at np = 1 and
    # np = 2 (the checkerboard case puts 128 coarse/fine faces across the
    # partition), and rank-count invariance of the Shu isentropic vortex at
    # 1/2/4 ranks compared cell by cell. Also regenerates the committed plots
    # when matplotlib is available. Both are VERIFICATION, not validation.
    "${BENCH_PYTHON:-python3}" examples/bench_verification/sweep.py
  else
    reason=""
    if [ "$have_mpirun" != 1 ]; then
      reason="no mpirun on PATH"
    fi
    if [ "$have_p4est" != 1 ]; then
      if [ -n "$reason" ]; then
        reason="$reason; "
      fi
      reason="${reason}no p4est install (set P4EST_PREFIX to a dir with include/ and lib/)"
    fi
    echo "SKIPPED verification restart_determinism ($reason)"
    echo "SKIPPED verification p4est_multirank ($reason)"
    echo "SKIPPED verification verification_mpi_rank_invariance ($reason)"
    SKIPPED+=("restart_determinism" "p4est_multirank" "verification_mpi_rank_invariance")
  fi
fi

# --- appended by cfd-efvm-mms-viscous-operator-crossvalidation ---
# Cross-validates cfd_solver's viscous operator against the CONTINUUM viscous
# terms of a manufactured solution: closed-form div(tau), div(tau.u) and
# div(kappa grad T) against the discrete flux divergence built from
# viscous_cell_states + viscous_face_flux, on an N = 8..128 ladder, in four
# cases (two of them on a stretched mesh, one of those with Sutherland mu(T)).
# 32 order gates + 26 non-vacuity checks; exits non-zero on any failure. This is
# the gate that bench_mms_order's viscous half cannot be: that one derives its
# source from a model of the operator written in its own source file, so it
# passed while the shipped operator discarded the whole shear-work term.
# ~3 min, serial, no MPI and no p4est -- full rather than smoke only because of
# the two N = 128 levels per case.
if [ "$MODE" = "full" ]; then
  # --out keeps the run out of the committed results/ directory, whose CSVs are
  # the evidence the README cites; --tag ci names this run's files.
  cargo run --release -p dev_field_efvm --bin bench_mms_viscous_operator -- \
    --out examples/bench_mms_viscous_operator/out --tag ci
fi

if [ "${#SKIPPED[@]}" -gt 0 ] || [ "${#KNOWN_FAIL[@]}" -gt 0 ]; then
  line="ALL EXECUTED VALIDATIONS REPRODUCED THEIR DECLARED RESULT (mode=$MODE)"
  if [ "${#SKIPPED[@]}" -gt 0 ]; then
    line="$line; SKIPPED (not run, not passed): ${SKIPPED[*]}"
  fi
  if [ "${#KNOWN_FAIL[@]}" -gt 0 ]; then
    line="$line; DECLARED FAIL, reproduced (not passed): ${KNOWN_FAIL[*]}"
  fi
  echo "$line"
else
  echo "ALL VALIDATIONS PASSED (mode=$MODE)"
fi
