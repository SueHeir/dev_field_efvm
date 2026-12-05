# Verified migrations waiting on an unlanded branch

Each patch here was **applied, built and run** before being exported, with the
old and new numbers compared field by field. It is parked rather than landed
because the benchmark it patches is not on `main` yet, so there is nothing in
this repository for it to apply to.

Apply one with:

    git apply docs/migrations/<name>.patch

If the target file has moved on since the patch was taken, re-derive it rather
than force it: the verification below is only evidence for the exact base commit
named.

## `bench_billig_standoff-to-cfd_diag.patch`

Switches `examples/bench_billig_standoff/main.rs` off its inline shock locator
and onto `cfd_diag`. Deletes `locate_gradient_max`, `row_x_coords`, `row_y`,
`row_density`, `search_x_max`, `stagnation_standoff`, `scan_shock_front`,
`nearest_row` and the hand-rolled roughness loop — 136 lines net — and calls
`cfd_diag::mesh::scan_structured_front`, `cfd_diag::mesh::blunt_body_standoff`,
`cfd_diag::SearchWindow::billig_blunt_body`, `Front::roughness_cells` and
`Front::nearest_row` instead.

* **Base:** `origin/auto/cfd-efvm-billig-bowshock-standoff` at `d530cfe`,
  merged with this branch's `crates/cfd_diag`.
* **Verified 2026-12-05 on mini-2 (Apple M6, aarch64), release build.**
  Case `m6_r20_hllc_fo`, 7925 steps, run old and new from the same config:
  `data/case_m6_r20_hllc_fo.csv` is **identical in every column** except
  `wall_s` (130.9 s old, 140.9 s new — scheduling noise on a shared host, the
  locator is a once-per-run diagnostic). `data/shape_m6_r20_hllc_fo.csv` is
  byte-identical. Stdout differs on the one `# wall time` line and nowhere else.
  `rough_cells = 4.646768e-1`, `asym_cells = 4.277902e-2`,
  `delta_over_r_meas = 5.531735620e-1`, `carbuncle_suspect = false` — and those
  are bit-identical to the row **already committed** on that branch from an
  x86_64 run, so the locator agrees across architectures too.

## `bench_carbuncle-to-cfd_diag.patch`

Switches `examples/bench_carbuncle/cylinder_carbuncle.rs` off its inline
`front_of` closure and `fit_parabola`, and onto
`cfd_diag::FrontRule::HalfJumpCrossing` (with the solid mask stopping the scan),
`cfd_diag::nose_protrusion` and `cfd_diag::Front`.

* **Base:** `origin/auto/cfd-efvm-carbuncle-retry` at `87fb481`, merged with
  this branch's `crates/cfd_diag`.
* **Verified 2026-12-05 on mini-2 (Apple M6, aarch64), release build.** Three
  cases spanning both verdicts and the whole protrusion range —
  `cyl_hllc_m10_n20` (PASS, P = 0.688), `cyl_hllc_m10_n40` (FAIL, P = 3.235),
  `cyl_rusanov_m20_n40` (PASS, P = 0.446). Every field of every output JSON is
  **identical**, including `N`, `P`, `P_at_y`, `fit_a`, `fit_b`,
  `fit_points`, `asymmetry_cells`, `standoff`, `grade`, `verdict`, and the
  whole per-row `front` array. All three stdout logs are identical line for
  line, 26 lines each.
* `quirk_duct.rs` is **untouched, and that is a gap, not a clean bill of
  health.** Its `measure()` carries a *fifth* locator — "the largest interior
  column whose pressure still exceeds the half-jump level", i.e. the mirror of
  `cfd_diag`'s `HalfJumpCrossing`, scanning from the downstream end for a
  right-running shock — reported in cell *indices* rather than positions, on a
  `PerturbedDuctMesh` that is not uniform in `y`. Harvesting it needs a scan
  direction on the rule and a non-uniform-mesh row adapter, neither of which
  exists yet; doing it here would invalidate the two patches above, which are
  verified against the API as it stands. It is written up as a follow-up
  instead.

## How the comparison was made

Both phases ran from the same worktree, on the same host, at two commits that
differ only in these files; the driver checked out each commit in turn, built
release, ran the cases concurrently, pulled the artifacts, and compared them
field by field (JSON keys, CSV columns, and stdout with wall-clock lines
removed). The scratch commits were `3ddd17470abbf9a560f73ef6215708940df3116a` (before) and `f23974d698cf57325e51476b87c7069da585ed30` (after); they are
local to the verification and are not pushed, because they contain two other
agents' unlanded branches.

## `per-bench-registries-2026-12-05.md`

Not a patch: the record for the restructure that made a new benchmark touch only
`examples/bench_<name>/` (per-bench manifest fragments, cargo example-target
auto-discovery, a generated `examples/VALIDATION.md`, per-bench ignore rules).
It carries the before/after gate evidence that the move changed no PASS/FAIL and
no number, the two harness bugs the restructure's own runs exposed, and the one
gate whose value differs between the two Mac minis. Read it with
[CONTRIBUTING.md](../../CONTRIBUTING.md), which is the forward-looking version.

# Verified harvests whose switch-over is a separate goal

Not every harvest can ship as a patch. When the shared code lands but the
benchmarks that would call it are owned by other goals, or are not on `main`
yet, the evidence that a switch-over will not move a number has to be written
down separately — otherwise the next author has to re-derive it, or (worse)
switch a benchmark over and discover a moved digit with nothing to compare
against.

## `verification-convergence-2026-12-05.md`

Goal `cfd-plugin-efvm-convergence-diag` merged nine hand-written copies of one
convergence reduction into `crates/cfd_diag/src/convergence.rs` and
`examples/_sweeplib/convergence.py`, and switched **no** benchmark. The
verification re-derives **49 committed numbers** across `bench_shu_osher`,
`bench_blast_waves`, `bench_low_mach` and `bench_stokes_first` — every L1
error, every fractional error, every fitted order, and the real saturated rung
`bench_stokes_first` discards — from each benchmark's **committed records**,
with the shared code, and shows them identical to the committed digits. **0
moved.**

Re-run it yourself (standard library only, no network, nothing to build):

    python3 -I docs/migrations/rederive-convergence.py

Exit 0 means every number still matches. The captured run is
`rederive-convergence.out`. Two of the four benchmarks are not on `main`;
their records are read with `git show <branch>:<path>` and nothing from those
branches is copied into the tree.
