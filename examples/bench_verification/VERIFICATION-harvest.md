<!-- This page is one of the per-directory verification write-ups indexed by
     examples/VERIFICATION.md. It was SPLIT OUT of that file (where it was
     hand-appended on 2026-12-05) by the per-bench-registries restructure, so
     that two benchmarks adding verification evidence at once touch two
     different files instead of colliding on one. The text is unchanged apart
     from relative links, which are one directory deeper now, and this comment.
     Declared by the `[[doc]]` block in this directory's bench.toml. -->

## Behaviour preservation of the 2026-12-05 sink + diagnostics harvest

`examples/bench_verification/main.rs` carried its own result sink and its own
copies of three mesh reductions. Both were harvested — the sink into
[`crates/cfd_verify`](../../crates/cfd_verify/README.md), the reductions into
`cfd_solver::diagnostics` — and `bench_verification`, `p4est_multirank` and
`restart_determinism` switched over with the inline copies deleted. This section
is the evidence that nothing moved.

**What moved, and what did not.** No band, no physics, no initial condition and
no entry in `validation/manifest.toml` changed. All four reductions visit cells
in ascending index order and accumulate in a plain `f64`, exactly as the inline
copies did, so the result is bit-identical rather than merely within tolerance.

| harvested | from | to |
|---|---|---|
| `struct Results` (`check` / `note` / `require` / `finish`, the CSV) | `examples/bench_verification/main.rs` | `cfd_verify::Results`, 11 unit tests |
| `max_rel_drift`, `totals`, `rho_stats` | same file | `cfd_solver::diagnostics`, 14 unit tests |
| `owned_cells` (the halo-skipping loop) | all three binaries | `cfd_solver::diagnostics::owned_cells` |
| `count_cells_beyond` (absolute-tolerance cell count, written twice) | `examples/p4est_multirank/main.rs` | `cfd_solver::diagnostics::count_cells_beyond` |

### The side-by-side

Each gate was run on a **pristine checkout of `main` at `3d62e40`** and on the
changed tree, on the same host, and both the stdout transcript and the
`{:.17e}` CSV were diffed. Exit codes were captured directly into a file
(`cmd; echo "rc=$?"`), never through a pipe.

| gate | ranks | before | after | exit (before → after) |
|---|---|---|---|---|
| `freestream-uniform` | 1 | `12/12 checks passed -> PASS`, `max_rel_drift` 1.6339e-16 on all six cases | identical | 0 → 0 |
| `conservation` | 1 | `45/45 checks passed -> PASS`, e.g. muscl-minmod/periodic mass 1.9915e-13, energy 5.8132e-14 | identical | 0 → 0 |
| `conservation-control` | 1 | `band tripped as required -> control PASS` (sink reports `0/1 -> FAIL`, inverted on purpose), mass 9.9725e-11 | identical | 0 → 0 |
| `freestream-amr` | 1, 2, 4 | `13/13 checks passed -> PASS` at each; `cross_rank_cf_faces_total` 0 / 256 / 1024 | identical | 0 → 0 |
| `vortex-ranks` | 1, 2, 4 | `2/2 checks passed -> PASS`; `l1_density_error` 1.02512163123212735e-2 at every rank count | identical | 0 → 0 |
| `p4est_multirank` | 1, 2, 4 | all three checks PASS; ghosts exchanged 0 / 40 / 88, cross-rank C/F faces 0 / 64 / 128 | identical | 0 → 0 |
| `restart_determinism` | 1, 2 | bitwise replay PASS, digest `(21398001286, 21099935807)`, rank-count invariant PASS | identical | 0 → 0 |

Artefacts diffed, all **byte-identical**: 3 default-feature result CSVs
(`conservation.csv` 61 rows, `freestream_uniform.csv` 19,
`conservation_negative_control.csv` 2); 16 `mpi_backend` CSVs including the raw
per-rank vortex field dumps (`vortex_np1_rank0.csv` 4097 rows, and the np=2 and
np=4 splits) and the three `vortex_summary_np*.csv`; and 15 stdout transcripts.
The only lines excluded from the transcript diff are cargo build chatter, the
`wrote <path>` line (the `--out` directory differs by construction) and
OpenMPI's `mca_btl_tcp_proc` interface-pairing warning, whose job id and rank
interleave vary per run and which is present identically on both sides.

**Re-verified after rebasing onto `main` tip `d642334`** (which added
`crates/cfd_steady` and local time stepping). The whole comparison was re-run,
base against branch, on the new merge base: 19 CSVs, 15 transcripts and both
exit-code files, **all identical** — see
[`harvest-proof/POST-REBASE-d642334.txt`](harvest-proof/POST-REBASE-d642334.txt).
As a by-product, `main` moving `3d62e40` → `d642334` also left every number in
these gates unchanged.

**Re-verified twice more, each time `main` moved under the branch.** `main` is
busy — it moved twice while this branch was being finished — and a
behaviour-preservation claim measured two bases ago is not a claim about what
will merge, so the whole comparison was re-run from scratch each time, from a
fresh `git clone --local` of pristine `main` as the before tree:

| base | what `main` had just landed | result |
|---|---|---|
| `8b1269a` | `cfd_solver::time_target`, AUSM+-up, `bench_amr_interface_order`, deletion of `SolverConfig::muscl` | 19 CSVs, 15 transcripts, both exit-code files **ALL IDENTICAL**, comparator exit 0 |
| `f6f0253` | Liou Eq. (28)/(30) interface sound speeds, the Sedov compensated reduction, periodic MPI unblocked in `cfd_boundary`, **and the MPI-thread gate turned green** | 19 CSVs, 15 transcripts, both exit-code files **ALL IDENTICAL**, comparator exit 0 — [`harvest-proof/POST-REBASE-f6f0253.txt`](harvest-proof/POST-REBASE-f6f0253.txt) |

At each base, all **14 gate invocations** (3 default-feature, 11 `mpi_backend`
across np = 1, 2, 4) and both cargo builds exited 0 on each tree — 16 exit codes
per side, 32 in all, each captured with `cmd; echo "rc=$?"` straight into a file
rather than through a pipe. So the harvest is bit-exact on `3d62e40`,
`d642334`, `8b1269a` and `f6f0253`, and as a by-product each of those `main`
moves also left every number in these gates unchanged.

Only the newest base's artefacts are kept (`POST-REBASE-f6f0253.txt` and the
`…-f6f0253` evidence files); the `8b1269a` ones were deleted rather than carried,
because keeping four generations of an identical "ALL IDENTICAL" invites reading
a stale one as current. `POST-REBASE-d642334.txt` and the original
`BEFORE-AFTER-2026-12-05.txt` are kept because they are the only record of the
two earlier bases.

On the Mac side of the `f6f0253` re-run the three default-feature gates were run
before and after on **`mini-2`** (`Elizabeths-Mac-Mini-2`, aarch64-apple-darwin,
rustc 1.100.1) — both passes pinned to the *same* host, because the transcript
carries `rustc -V` and two different Macs would read as a difference. Their
**98 compared gate lines are identical line for line**, `rustc -V` included,
with all three `EXITCODE … = 0` on both sides —
[`mac-mini-2-before-gate-transcript-f6f0253.log`](harvest-proof/mac-mini-2-before-gate-transcript-f6f0253.log)
and [`…-after-…`](harvest-proof/mac-mini-2-after-gate-transcript-f6f0253.log).
The raw logs differ only in cargo's own `Compiling`/`Finished` chatter and
`mac-run`'s wall-clock line, which the comparator drops for the reasons listed
in [`harvest-proof/README.md`](harvest-proof/README.md). The
after run rebuilt more crates, and **that is not a performance number**.
No timing is reported here and none of these numbers are performance data.

### The whole workspace, with and without `mpi_backend`, at the branch tip

Measured at this branch's tip, each exit code captured into a file rather than
read off a pipe:

| what | where | result |
|---|---|---|
| `cargo test --release --locked --workspace` | `mini-2`, aarch64-apple-darwin | **257 passed, 0 failed, 61 binaries, rc = 0** |
| `cargo test --release --locked --workspace` | elizabeth-hpc, x86_64-linux | **257 passed, 0 failed, 61 binaries, rc = 0** |
| `cargo build --release --locked --workspace --all-targets --features dev_field_efvm/mpi_backend,test_cfd/mpi_backend` | elizabeth-hpc | **rc = 0** |
| the same `--features …mpi_backend` test suite, `-- --test-threads=1` | elizabeth-hpc | **264 passed, 0 failed, 70 binaries, rc = 0** |
| `cargo build --locked --workspace --all-targets` (CI's build step) | elizabeth-hpc | **rc = 0** |
| `cargo +1.96.1 clippy --locked -p cfd_verify -p cfd_solver --all-targets -- -D warnings` + CI's four `-A`s | elizabeth-hpc | **rc = 0, no warnings** |

The two architectures agree on the count exactly, which is the point of running
both: **257 / 61 / 0** on an Apple M6 and on x86_64. (At the previous base
`8b1269a` the same matrix read 241 / 57 / 0 and 248 / 66 / 0; the growth is
`main`'s own new tests arriving, not this branch's.) That total includes the new
crate's **11 unit tests and its doctest** and the **14 `diagnostics` tests** —
among them `require_row_with_no_data_fails_rather_than_passing_vacuously`, the
one this harvest exists for. `--test-threads=1` on the `mpi_backend` row is the
repo's already-documented serial control for the MPI-thread flake, not a
workaround invented to get a green line here.

Hosts: the `mpi_backend` gates and the full-precision default-feature CSVs on
elizabeth-hpc (x86_64-unknown-linux-gnu, Open MPI, p4est at
`$HOME/.local/p4est-validation`), because the Mac minis have no p4est. The three
default-feature gates were *also* run before and after on `mini-1`
(`Elizabeths-Mac-Mini`, aarch64-apple-darwin) and their 98-line transcripts are
identical there too, with all three exit codes 0 on both sides. No timing is
reported here and none of these numbers are performance data.

### One behaviour that did change, deliberately

`cfd_verify::Results::verdict` is `checks > 0 && failed == 0`. The inline sink
returned `failed == 0`, so a gate that emitted only `note` rows — or whose
`check`/`require` calls were all skipped by an early `return`, a `cfg`, or a loop
over an empty case list — printed `0/0 checks passed -> PASS` and exited 0.
"Nothing failed" is not the claim "something passed". Every gate in the repo
today has at least one gated row, so no current verdict moves; the change closes
the hole before something walks into it, and
`gate_with_no_gated_rows_is_not_a_pass` pins it.

The companion test is the one this harvest exists for:
`require_row_with_no_data_fails_rather_than_passing_vacuously` builds the exact
shape of `freestream_amr`'s `coarse_fine_faces` precondition on a mesh that
turned out to carry no refinement jump — the measurement comes back `0.0`, the
drift `check` beside it passes perfectly on a mesh with nothing to get wrong,
and the gate verdict is `false`.

### A pre-existing defect this work measured

The harvest did not touch MPI, but running the `mpi_backend` suite surfaced the
flake described under [Test-harness MPI thread safety](../../crates/cfd_test_harness/VERIFICATION.md#test-harness-mpi-thread-safety)
again. It is **already live on `main`** and is not caused by this change:

* [`ci/assert-mpi-gate.py`](../../ci/assert-mpi-gate.py) fails on a pristine
  `3d62e40` checkout, and on the current `main` tip `d642334`, with an offender
  list byte-identical to this branch's — 22 ungated tests in
  `crates/cfd_output/src/movie.rs` (6), `crates/cfd_output/src/residual.rs` (7)
  and `crates/cfd_solver/src/positivity.rs` (9). `positivity.rs` builds a real
  `App` with `FieldDefaultPlugins` in two of its tests and takes no
  `serialize_mpi()` guard. That is exactly the regression the anti-rot gate was
  written to catch, and it is currently catching it.

  Re-measured on `main` tip `8b1269a`: still failing on a pristine checkout, and
  the offender list had **grown to 28** (the same 22, plus 3 in
  `crates/cfd_solver/tests/sod_exact_convergence.rs` and 3 in
  `crates/cfd_solver/tests/time_target_landing.rs`, landed by other branches);
  `assert-mpi-gate.py`'s whole output was byte-identical between that pristine
  tree and this one, both exit 1.

  **This has since been fixed on `main`, and the paragraphs above are kept as
  history rather than as a current claim.** Re-measured again on `main` tip
  `f6f0253`, which contains `cfd-efvm-mpi-thread-gate-green`:
  `assert-mpi-gate.py` now reports `OK — 10 multi-test MPI-touching test
  file(s), every test gated`, **rc = 0, zero offenders**, on a pristine clone
  *and* on this branch, with byte-identical output. So the defect this work
  measured was real when measured and is no longer live; this branch neither
  introduced it nor fixed it, and does not regress the now-green gate.
  Captured in
  [`harvest-proof/mpi-gate-pristine-main-f6f0253.txt`](harvest-proof/mpi-gate-pristine-main-f6f0253.txt)
  and [`…-this-branch-f6f0253.txt`](harvest-proof/mpi-gate-this-branch-f6f0253.txt).
* Measured abort rate of `cfd_solver`'s lib test binary under
  `--features cfd_solver/mpi_backend` on elizabeth-hpc, debug profile, libtest's
  default thread count:

  | tree | tests in binary | runs | aborts | exit codes |
  |---|---|---|---|---|
  | pristine `main` `3d62e40` | 25 | 40 | **4** (10.0%) | 134, 10, 10, 10 |
  | this branch | 39 | 40 | **1** (2.5%) | 134 |

  Same two signatures the section above documents: 134 is `free(): invalid size`
  from the allocator, 10 is OpenMPI's fatal handler carrying `MPI_ERR_OP`. The
  14 tests this branch adds to that binary touch no mesh resource, no `App` and
  no MPI, so they cannot call a collective; on these sample sizes the two rates
  are not distinguishable and the honest reading is "unchanged, and pre-existing".
* **A second pre-existing failure, found the same way — and it is a moving
  target.** CI's clippy step
  (`cargo +1.96.1 clippy --locked --workspace --all-targets -- -D warnings`,
  with CI's four `-A` exceptions) was red on pristine `main` at **both** bases
  checked, but on *different* lints, which is the real finding:

  | base | pristine `main` | this branch |
  |---|---|---|
  | `8b1269a` | 2 × `unnecessary_cast` in `examples/bench_oblique_shock/main.rs:1172,1191` (`(theta_deg as f64)` where `theta_deg` is already `f64`), rc = 101 | the same two, rc = 101 |
  | `f6f0253` | 1 × `unused import: FvMesh` in `crates/cfd_boundary/src/lib.rs:683`, rc = 101 | the same one, rc = 101 |

  At each base the branch's error list is **identical** to pristine `main`'s, so
  this change adds no lint error and removes none, and the two crates it touches
  are clippy-clean on their own (`-p cfd_verify -p cfd_solver --all-targets`,
  rc = 0, no warnings) — as is CI's plain
  `cargo build --locked --workspace --all-targets` (rc = 0). Recorded in
  [`harvest-proof/clippy-gate-f6f0253.txt`](harvest-proof/clippy-gate-f6f0253.txt)
  and left unfixed: both files are outside this goal. That the offending lint
  changed completely between two same-day bases says the clippy step is being
  broken and repaired faster than any one branch can verify against it, which
  is worth a standing gate rather than per-branch archaeology — followup
  emitted.
* The documented serial control is clean on both trees: with
  `--test-threads=1`, 0 aborts in 12 runs each, 39/39 and 25/25 tests passing.
  Concurrency, not the collective, is the trigger — as the section above says.
* The current numbers for that suite are in
  [the branch-tip matrix above](#the-whole-workspace-with-and-without-mpi_backend-at-the-branch-tip)
  (264 / 70 / 0 under `mpi_backend`, 257 / 61 / 0 without). The older counts
  this section used to quote — 170 and 163 — were measured at the `d642334`
  base and are superseded; they are not comparable to the numbers above, because
  `main` has since added test binaries of its own.

The fleet goal `cfd-efvm-mpi-thread-gate-green` **has since landed on `main`**
and `ci/assert-mpi-gate.py` is green at base `f6f0253` on a pristine clone and
on this branch alike, so there is nothing left here to fix or to follow up:
`positivity.rs`, `movie.rs` and `residual.rs` are gated now. What this section
records is a defect that was real while it was being measured, together with
the measurement, rather than a standing complaint.
