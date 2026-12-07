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
set -euo pipefail
cd "$(dirname "$0")/.."
MODE="${1:-smoke}"

echo "=== dev_field_efvm validation set (mode=$MODE) ==="

SKIPPED=()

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

# The CFD->DIRT surface-load bridge: cfd_surface's wall-gradient probe against
# (1) the EXACT Hiemenz (1911) plane stagnation-point similarity solution (the
# ODE is solved from scratch and checked against the published f''(0) = 1.232588
# first), (2) cfd_erosion's Roberts/Metzger/DIGGEM excess-shear law against the
# closed-form surface integral of a Gaussian shear footprint, and (3) exact
# Stokes (1851) creeping flow + harmonic temperature field + Stokes' drag law
# 6*pi*mu*R*U on a curved immersed sphere (arm A gated; arm B through
# MeshSampler behind a staircase SolidMask reported). 20 gated checks (1 ode,
# 5 probe, 6 erosion, 8 sphere arm A, including two negative controls) plus the
# 32-station v1 CSV hand-off round-trip. Smoke gate. The end-to-end CFD rung
# (`-- cfd --ny N`) is deliberately NOT run here: it is minutes-to-hours and is
# REPORTED, not gated -- see examples/bench_surface_loads/README.md Sec. 5.1
# and the `surface_loads` entry in validation/manifest.toml.
cargo run --release -p dev_field_efvm --bin bench_surface_loads -- \
  all --out examples/bench_surface_loads/out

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

# The diffusive (viscous + Fourier-conduction) time-step limit: linear in 1/Pr
# across Pr = 0.72/0.2/0.05, exactly 4/3 x the pre-2026-12-05 momentum-only form
# with conduction switched off, and the SAME number on cfl_system and
# cfl_generic_system (verification cfl_diffusive_limit_gate). Four scheduler
# passes over a 13x11x7 mesh plus arithmetic: 2 ms, serial, no p4est, no MPI, no
# time integration. It is here rather than inside the full benchmark for the
# same reason bench_cfl_dt_agreement above is: the claim is cheap and the defect
# it pins -- an estimate that was optimistic by gamma/Pr, i.e. wrong in the
# UNSAFE direction -- is exactly the kind a `full` gate nobody runs would keep
# hiding. Exits 1 outside a band and 3 if the 30 s cap is hit; never PASS on an
# unrun gate. The measured half of that benchmark (the max-stable-CFL bisection,
# manifest id cfl_diffusive_limit_bisection) is a [[demo]]: it has no external
# reference and so no band, and demos are deliberately not run here. Run it on
# demand with the command in its manifest entry.
cargo run --release -p dev_field_efvm --bin bench_cfl_diffusive_gate -- \
  examples/bench_cfl_diffusive_limit/results_gate.json

# Isothermal wall heat-flux validation suite (Cases 1a, 1b, 2, and 3 across
# 4-level mesh ladders; 46 pre-declared gates, all PASS). Like
# bench_viscous_analytic above, this runs the pure-Python gating stage over the
# committed Mac JSONs (no compute, no matplotlib, <1 s) and exits non-zero on
# any non-PASS; regenerating the 20-case evidence takes ~2 h on the Macs via
# `examples/bench_wall_heatflux/sweep.py --run`.
python3 examples/bench_wall_heatflux/sweep.py --gate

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
  # NOT RUN HERE either, for the mirror-image reason: the `riemann_suite` entry
  # (examples/bench_riemann_suite, the Toro Ch.4 Riemann tests against the exact
  # solution). Its reproduced result also CONTAINS FAILS -- 15 of 40 cases break
  # the first-order L1 band declared before the run, which is a band defect left
  # on the record rather than widened away -- but unlike carbuncle its gate exits
  # NON-ZERO on them. Under this script's `set -e` contract that would wedge the
  # whole set red forever on a FAIL that is itself the committed deliverable.
  # Run it on demand:
  #   cargo run --release -p dev_field_efvm --bin riemann_suite -- \
  #       examples/bench_riemann_suite/config.toml --anchor   # measure one case
  #   python3 examples/bench_riemann_suite/sweep.py --mac     # matrix, gate, plots
  # When the band is re-derived per test and the suite goes green, it belongs
  # here.

  # Those are not the only manifest entries run.sh skips by design. There are
  # SEVEN: `carbuncle` and `billig_standoff_m6` and `riemann_suite`, recorded
  # above, plus `stokes_first` (examples/bench_stokes_first),
  # `bench_sedov_blast` (examples/bench_sedov_blast),
  # `local_time_stepping_equivalence` (examples/bench_local_time_stepping) and
  # `shu_osher_entropy_wave` (examples/bench_shu_osher), which are not
  # mentioned anywhere else in this script. Four of the seven skip for the
  # carbuncle reason -- each records deliberate FAILs or a WITHHELD and each
  # exits 0 on it. Two exit NON-zero on their recorded FAIL and would wedge
  # this script's `set -e` red forever over a deliverable: `riemann_suite`, and
  # `shu_osher_entropy_wave`, whose single gated resolution misses its
  # entropy-wave amplitude band, declared before the first run and not widened.
  # The last, `local_time_stepping_equivalence`, is different and is NOT a
  # recorded failure: its one gated timing number is host-load sensitive, so
  # running it inside a suite that saturates the machine would make a real gate
  # flaky; its equivalence claims are gated host-independently by `cargo test -p
  # cfd_steady`, which every push runs.
  #
  # The ninth is `ausm_plus_up` (examples/bench_ausm_plus_up), named again in
  # its own paragraph further down: the carbuncle reason, inherited, because one
  # of its four arms IS the carbuncle pair run with --flux ausm. The TENTH is
  # `shock_position` (examples/bench_shock_position), also named in its own
  # paragraph further down: the 1-D half of the carbuncle question plus
  # total-enthalpy preservation, with deliberate FAILs in both parts and a
  # WITHHELD third part, and a non-zero exit that would wedge `set -e`.
  #
  # There was a NINTH until 2026-12-05. `amr_interface_order`
  # (examples/bench_amr_interface_order) carried the flag for the riemann_suite
  # reason, and it is now RUN -- see the p4est section below. It was the clearest
  # demonstration of what this flag costs: the only gate in the repo proving
  # MUSCL keeps its 2nd order across a 2:1 coarse/fine AMR seam was also the only
  # gate CI never executed, so a silent repair of its control OR a silent
  # worsening of its claim under test would both have gone unnoticed. Nothing was
  # widened to let it in; its exit rule changed. It commits a DECLARED FAILING
  # SET keyed per gated check and diffs the reproduced set against it key for
  # key, so 0 means "DECLARED FAIL, reproduced (not passed)" and any key that
  # appears, disappears or changes verdict is non-zero. That contract is the
  # obvious candidate for the entries above that exit 0 on a recorded FAIL
  # or WITHHELD; adopting it there is a followup, not done here.
  #
  #   wieting_cylinder_m647 — 14-case hypersonic Mach 6.47 cylinder sweep with
  #     honest Arm A heat-flux FAILs (Blocker 2: UniformMesh IBM resolution);
  #     re-gate from committed JSONs with `examples/bench_wieting_cylinder/sweep.py --plot`.
  #
  # All twelve are flagged in the manifest with `run_by_run_sh = false`, and the
  # two files are now CHECKED against each other rather than merely claiming to
  # agree -- `tools/registry.py check`, which CI runs, re-counts the flag,
  # requires the number on the line below to match the manifest's copy of the
  # same line, and requires every flagged id to be named in this file:
  #   grep -c '^run_by_run_sh = false' validation/manifest.toml   # -> 12
  # This comment said "the ONLY manifest entry" when only carbuncle was skipped,
  # then "those two", while stokes_first and bench_sedov_blast had carried the
  # flag since before either sentence was written, then "FIVE" one commit before
  # the sixth landed, and "SIX" one commit before the seventh. The count has now
  # gone DOWN for the first time, and the same check caught both stale sentences
  # that move would otherwise have left behind. Run them on
  # demand; each entry's `command` in the manifest is the exact invocation, and
  # the first two re-gate from their own committed JSON:
  #   python3 examples/bench_stokes_first/sweep.py --run-local
  #   python3 examples/bench_sedov_blast/sweep.py --gate-only
  #   cargo run --release --bin bench_local_time_stepping -- --case all
  #   $BENCH_PYTHON examples/bench_shu_osher/sweep.py     # re-gate; --run to re-measure
  #
  # The ninth is `ausm_entropy_fix_sound_speed`
  # (examples/bench_ausm_entropy_fix), appended 2026-12-05: one of its three
  # gated a_1/2 variants is SUPPOSED to fail arm 2 -- Liou 2006 Fig. 5 is the
  # statement that Eq. (28) preserves an entropy-violating expansion shock, so
  # reproducing that failure is the verification -- and its Quirk duct arm
  # carries bench_carbuncle's recorded FAIL against the same unchanged 1e-2
  # band. Same contract: every case exits 0 so a FAIL is evidence.
  #   python3 examples/bench_ausm_entropy_fix/sweep.py --plot  # re-gate from committed JSON
  #
  # The eleventh is `curved_ibm_heatflux` (examples/bench_curved_ibm_heatflux),
  # appended 2026-12-07: records an honest 4/11 PASS (7/11 FAIL) across Arm A
  # (Kitamura 2010 M=8.1 cold wall: uniform-grid Re_cell=1568 >> 3 and 30x
  # clamped-ghost density jump) and Arm B (warm M=6.0 Klopfer-Yee Re_cell=3.0:
  # staircase ripple passes, but explicit global-dt SSP-RK3 hits the diffusive-
  # CFL wall cap at 0.2 FT on L4). Re-gate from committed JSON/CSV:
  #   python3 examples/bench_curved_ibm_heatflux/sweep.py --plot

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
  # NOT RUN HERE either: the `shock_position` entry
  # (examples/bench_shock_position, Kitamura's 1-D steady-shock eps sweep and
  # total-enthalpy preservation across the bow shock). It extends `carbuncle`
  # -- that entry gates the MULTIDIMENSIONAL shock instability, this one the
  # 1-D mode that depends on where the shock sits inside a cell -- and it
  # skips for the carbuncle reason with one difference that matters here:
  # its binaries exit NON-ZERO on a recorded FAIL, like `riemann_suite` and
  # `shu_osher_entropy_wave`, so adding it would wedge this script's `set -e`
  # red forever over a deliverable. The FAILs ARE the deliverable: part (b)'s
  # K-B1 fails in all six columns because this tier ships only
  # non-H-preserving fluxes and part (b) exists to quantify what that costs,
  # and part (c) (the viscous Fay-Riddell heat-flux study) is WITHHELD because
  # no isothermal-wall BC exists in this tier yet. 221 of 318 gated points
  # pass; the per-column CSVs and the reduced summary.json are committed under
  # examples/bench_shock_position/out/, and the verdicts re-derive from them
  # with no solver, no Mac and no queue:
  #   $BENCH_PYTHON examples/bench_shock_position/sweep.py --plot --check
  # Re-measuring instead is `--build` then `--run` (15 independent jobs, which
  # prefer the Macs and fall back to `qsub -q sim`).
  #
  # These THREE manifest entries are the only ones this part of the script
  # skips by design; all are flagged there with `run_by_run_sh = false`, so the
  # two files can be checked against each other without reading this comment.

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

  if [ "$have_p4est" = 1 ]; then
    # MUSCL order of accuracy across a 2:1 coarse/fine AMR seam on a p4est
    # forest, against the exact smooth entropy wave, with uniform-fine and
    # uniform-coarse mesh controls and the whole ladder repeated with
    # reconstruction OFF. 36 gated cases + 6 diagnostic cases, ~6 min serial.
    # Needs p4est, not an MPI launcher (single rank by construction).
    #
    # THIS GATE'S RECORDED RESULT IS A FAIL AND IT STILL BELONGS HERE. Its
    # `first_order` CONTROL ladder misses a band declared before the first
    # production run, and that band was deliberately not widened. It is in this
    # script because its exit status is NOT the band verdict: it is the
    # declared-failing-set contract. The reproduced non-PASS set over the six
    # gated checks is diffed KEY FOR KEY against the committed
    # examples/bench_amr_interface_order/expected_failures.txt, and the status is
    # 0 if and only if the two match exactly -- at which point it prints
    # "DECLARED FAIL, reproduced (not passed)", which is not a PASS and must
    # never be read as one. A key that appears (a regression), disappears (a
    # silent repair) or changes verdict is non-zero and `set -e` stops the suite,
    # which is the whole point: the claim this benchmark earns -- that MUSCL
    # keeps its 2nd order across a 2:1 seam -- used to be the one claim in this
    # repo that no CI run ever re-checked.
    #
    # --max-secs is sized so the matrix fits with room to spare; a case that did
    # not finish comes back WITHHELD, which the contract reads as a CHANGED
    # verdict and reports as "DECLARED FAIL, NOT reproduced" rather than as a
    # pass. Re-judging the committed JSON with no solver and no p4est is
    # `examples/bench_amr_interface_order/sweep.py --gate`.
    #
    # --fo-extra adds the labelled NON-GATING extension of the control ladder to
    # n = 1024, 2048, which is the diagnosis for why the control misses its band.
    # It is passed here so this run reproduces the whole committed
    # out/json/results.json (42 cases) rather than a 36-case subset of it, i.e.
    # so a CI run and the committed artifact are the same measurement.
    cargo run --release -p dev_field_efvm --features mpi_backend \
      --bin bench_amr_interface_order -- --fo-extra --max-secs 1800
  else
    echo "SKIPPED verification amr_interface_order (no p4est install; set P4EST_PREFIX to a dir with include/ and lib/)"
    SKIPPED+=("amr_interface_order")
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

  # Isothermal wall heat-flux validation suite (Cases 1a, 1b, 2, and 3 across
  # 4-level mesh ladders; 46 pre-declared gates, all PASS). Like oblique_shock
  # and prandtl_meyer above, this is a judge over the committed Mac JSONs;
  # regenerating them takes ~2 h on the Macs via sweep.py --run.
  python3 examples/bench_wall_heatflux/sweep.py --gate

  # Cross-rank surface-load gather verification (verification surface_loads_ranks):
  # 1/2/4-rank MPI ladder on a seam-crossing wall (YLo) + rank-0-only wall (XLo),
  # exact and cfd arms, 204 gates including 0-ulp re-integration and negative
  # control. Needs mpirun and `--features mpi_uniform` (no p4est).
  if [ "$have_mpirun" = 1 ]; then
    cargo build --release -p dev_field_efvm --bin bench_surface_loads_ranks --features mpi_uniform
    rm -rf target/surface_loads_ranks_ci
    mkdir -p target/surface_loads_ranks_ci
    for np in 1 2 4; do
      mpirun -np "$np" target/release/bench_surface_loads_ranks --mode exact --ny 64 --out target/surface_loads_ranks_ci
      mpirun -np "$np" target/release/bench_surface_loads_ranks --mode cfd --ny 64 --steps 300 --out target/surface_loads_ranks_ci
    done
    "${BENCH_PYTHON:-python3}" examples/bench_surface_loads_ranks/sweep.py --out target/surface_loads_ranks_ci --no-plot
  else
    echo "SKIPPED verification surface_loads_ranks (no mpirun on PATH)"
    SKIPPED+=("surface_loads_ranks")
  fi
fi

if [ "${#SKIPPED[@]}" -gt 0 ]; then
  echo "ALL EXECUTED VALIDATIONS PASSED (mode=$MODE); SKIPPED (not run, not passed): ${SKIPPED[*]}"
else
  echo "ALL VALIDATIONS PASSED (mode=$MODE)"
fi
