# Behaviour-preservation proof, 2026-12-05 sink + diagnostics harvest

What is in here, and how it was produced. The written-up result is the
*Behaviour preservation of the 2026-12-05 sink + diagnostics harvest* section
of [`examples/VERIFICATION.md`](../../VERIFICATION.md); this directory is its
raw evidence and the scripts that regenerate it.

The claim being supported: moving the `Results` sink into `cfd_verify` and
`max_rel_drift` / `totals` / `rho_stats` into `cfd_solver::diagnostics` changed
no gate's verdict and no gate's numbers — not to within a tolerance, but
bit-for-bit.

## How to regenerate

A pristine tree is what makes this a comparison rather than a self-check:

```bash
git clone --local . /path/to/scratch/before-src
git -C /path/to/scratch/before-src checkout f6f0253    # main at the time

# default-feature gates on both trees
examples/bench_verification/harvest-proof/run_default_gates.sh /path/to/scratch/before-src  OUT/before
examples/bench_verification/harvest-proof/run_default_gates.sh "$PWD"                       OUT/after

# mpi_backend gates (needs mpirun and P4EST_PREFIX; the Macs have no p4est)
examples/bench_verification/harvest-proof/run_mpi_gates.sh /path/to/scratch/before-src OUT/before
examples/bench_verification/harvest-proof/run_mpi_gates.sh "$PWD"                       OUT/after

python3 -I examples/bench_verification/harvest-proof/compare_before_after.py OUT/before OUT/after
```

The three default-feature gates also run on a Mac mini, one tree at a time and
pinned to the *same* host both times (the transcript carries `rustc -V`, so two
different Macs would show up as a difference):

```bash
examples/bench_verification/harvest-proof/run_mac_gates.sh /path/to/scratch/before-src mini-2 \
    > OUT/before/mac_default.log 2>&1
examples/bench_verification/harvest-proof/run_mac_gates.sh "$PWD" mini-2 \
    > OUT/after/mac_default.log 2>&1
```

Run that one **inside a `qsub -q agent` job**, not from a backgrounded shell:
`mac-run` waits for a free slot, and a wrapper shell that gets torn down
under it delivers SIGINT, which kills the remote job and truncates the
transcript at whatever gate it had reached (`mac-run rc=130`). That happened
once on 2026-12-05 and is why the recipe says so.

`run_*_gates.sh` capture every exit code with `cmd; echo "rc=$?"` straight into
a file. Nothing goes through a pipe, because `cargo build | tail` returns
*tail's* status and that mistake has already produced a false success in this
repo.

| file | what it is |
|---|---|
| `BEFORE-AFTER-2026-12-05.txt` | the comparator's output against the authoring base `3d62e40`: 19 CSVs and 15 transcripts, all IDENTICAL, all exit codes identical |
| `POST-REBASE-d642334.txt` | the same comparison re-run against the rebased merge base `d642334` (which added `crates/cfd_steady`): 19 CSVs, 15 transcripts and both exit-code files, all IDENTICAL |
| `POST-REBASE-f6f0253.txt` | the comparison re-run against `main` tip `f6f0253`: 19 CSVs, 15 transcripts and both exit-code files, all IDENTICAL, comparator exit 0. This is the current one — `POST-REBASE-d642334.txt` and `BEFORE-AFTER-2026-12-05.txt` are the two earlier bases, kept as history |
| `mac-mini-2-{before,after}-gate-transcript-f6f0253.log` | the three default-feature gates on `mini-2` (`Elizabeths-Mac-Mini-2`, aarch64-apple-darwin, rustc 1.100.1) at the `f6f0253` base, both passes pinned to the same host. The 98 lines the comparator keeps are identical line for line including `rustc -V`, and all three exit codes are 0 on both sides. The raw logs differ only in cargo build chatter and `mac-run`'s wall-clock line. **No timing here is a performance number.** |
| `compare_before_after.py` | the comparator. Diffs the `{:.17e}` CSVs, the stdout transcripts and the exit-code files |
| `run_default_gates.sh` | builds and runs `freestream-uniform`, `conservation`, `conservation-control` |
| `run_mpi_gates.sh` | builds with `mpi_backend` and runs `freestream-amr`, `vortex-ranks`, `p4est_multirank`, `restart_determinism` at np = 1, 2, 4 |
| `run_mac_gates.sh` | the same three default-feature gates on a Mac mini through `mac-run`, exit codes echoed per gate |
| `mpi-gate-{pristine-main,this-branch}-f6f0253.txt` | `ci/assert-mpi-gate.py` on both trees at `f6f0253`. Byte-identical and now **rc = 0, zero offenders**: `cfd-efvm-mpi-thread-gate-green` fixed this on `main` after this branch first measured it red. Kept because the branch must be shown not to regress a gate that is now green |
| `workspace-build-test-tip-f6f0253.txt` | the build/test matrix at the branch tip: whole workspace with and without `mpi_backend`, on `mini-2` and on elizabeth-hpc, every exit code echoed to a file. 257/61/0 on both architectures; 264/70/0 under `mpi_backend`; the 11 `cfd_verify` tests and 14 `diagnostics` tests matched by name rather than inferred from the total |
| `clippy-gate-f6f0253.txt` | CI's clippy step on both trees. Identical error lists, so pre-existing; at this base it is one `unused import: FvMesh` in `crates/cfd_boundary/src/lib.rs:683` (at the previous base it was two `unnecessary_cast`s elsewhere — the failing lint moves). `-p cfd_verify -p cfd_solver` alone is rc = 0 |
| `mac-mini-1-{before,after}-gate-transcript.log` | the three default-feature gates run on `mini-1` (`Elizabeths-Mac-Mini`, aarch64-apple-darwin, rustc 1.100.1), before and after, with their exit codes. 106 lines each; the only two lines that differ are the `MACHOST=` provenance banner and `mac-run`'s own wall-clock line (55 s vs 80 s — the after run also built the whole workspace). **Neither is a performance number and nothing here may be cited as one.** |
| `flake_rate.sh`, `mpi-flake-rate-*.txt` | the **pre-existing** MPI-thread abort rate of `cfd_solver`'s lib test binary, measured on pristine `main` and on this branch |
| `flake_serial.sh`, `mpi-flake-serial-control-*.txt` | the documented `--test-threads=1` control for the same binary: 0 aborts in 12 runs on both trees |

## What the comparator deliberately ignores

Three classes of line, each of which differs for a reason that is not a gate
result:

* cargo build chatter (`Compiling`, `Finished`, …);
* the `wrote <path>` line — the `--out` directory differs between the two trees
  by construction;
* OpenMPI's `mca_btl_tcp_proc` "Unable to find reachable pairing" warning on
  this box, whose job id and per-rank interleave vary run to run, and which is
  present identically on both sides;
* macOS's per-pid `MallocStackLogging` line, emitted once per spawned
  cargo/rustc process;
* the `MACHOST=` provenance banner the runner echoes (host, arch, rustc) — it is
  environment rather than gate output, and the two runs deliberately printed
  different amounts of it.

Everything else is compared verbatim, including every metric row, every
`precondition` row, every `(diagnostic)` row and every
`N/M checks passed -> PASS` verdict.

## Weakness

This proves the *numbers* did not move; it does not prove the refactor is good.
It also cannot see a gate that was never run: the comparator only diffs gates
present in the before directory, so deleting a gate outright would show up as a
missing file rather than as changed numbers — which is why the file list above
is enumerated in `VERIFICATION.md` and not left implicit.
