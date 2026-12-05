# Behaviour-preservation proof, 2026-12-05 `expect_cases` adoption

Raw evidence and the scripts that regenerate it for the change that added
`cfd_verify::Results::expect_cases` and adopted it in seven gates.

**The claim being supported.** Declaring a gate's case matrix, and converting
`p4est_multirank` and `restart_determinism` from hand-printed booleans to
`Results` rows, changed **no gate's verdict and no gate's numbers**. For the
five gates that already had a CSV, "no numbers" is bit-for-bit at `{:.17e}`
once the one row the coverage rule adds is set aside. For the two converted
gates there was no CSV to compare, so the before numbers are read out of the
transcript and tabulated against the after CSV.

**The one number that moves, stated rather than re-baselined.** Each declaring
gate's summary line counts one more gated row, because the coverage rule writes
a row:

| gate | before | after |
|---|---|---|
| `freestream_uniform` | `12/12 checks passed -> PASS` | `13/13 checks passed -> PASS` |
| `conservation` | `45/45 checks passed -> PASS` | `46/46 checks passed -> PASS` |
| `conservation_negative_control` | `0/1 checks passed -> FAIL` | `1/2 checks passed -> FAIL` |
| `freestream_amr` (np 1, 2, 4) | `13/13 checks passed -> PASS` | `14/14 checks passed -> PASS` |
| `vortex_ranks` (np 1, 2, 4) | `6/6 checks passed -> PASS` | `7/7 checks passed -> PASS` |

That extra row is `<gate>,(declared-cases),declared_cases_present,<n>,,PASS`,
and it is deliberate: a coverage rule that leaves no trace in the CSV when it
passes is exactly the kind of unprovable claim `cfd_verify` exists to refuse.
Every measurement row, band, status and verdict is unchanged, and every process
exit code is unchanged. Nothing was re-baselined: no band and no physics moved,
and the `before` side is a pristine `git clone` of `main`, not this tree with
the change reverted.

## Base

`main` @ `961035e` (the merge of `cfd-plugin-efvm-verify-sink-and-diagnostics`,
which is the commit that created `cfd_verify` and recorded the weakness this
change closes).

## How to regenerate

```bash
git clone --local . /path/to/scratch/before-src
git -C /path/to/scratch/before-src checkout 961035e

# both trees, default-feature gates and mpi_backend gates, on elizabeth-hpc
examples/bench_verification/harvest-proof/run_default_gates.sh /path/to/scratch/before-src OUT/before
examples/bench_verification/harvest-proof/run_default_gates.sh "$PWD"                       OUT/after
examples/bench_verification/harvest-proof/run_mpi_gates.sh     /path/to/scratch/before-src OUT/before
examples/bench_verification/harvest-proof/run_mpi_gates.sh     "$PWD"                       OUT/after

python3 -I examples/bench_verification/declared-cases-proof/compare_declared_cases.py OUT/before OUT/after
```

`run_mpi_gates.sh` now passes `--out "$R"` to `p4est_multirank` and
`restart_determinism`. The pre-conversion binaries take no arguments at all and
ignore it, so the same invocation works on both trees and the comparison stays a
comparison.

Both runner scripts capture every exit code with `cmd; echo "rc=$?"` straight
into a file. Nothing goes through a pipe, because `cargo build | tail` returns
*tail's* status and that mistake has already produced a false success in this
repo.

| file | what it is |
|---|---|
| `BEFORE-AFTER-961035e.txt` | the comparator's output. 19 CSVs identical apart from the coverage row; 15 p4est and 8 restart quantities `SAME`; both exit-code files identical; comparator exit 0 |
| `compare_declared_cases.py` | the comparator. Two different comparisons, because the change is two different things — see its docstring |
| `mac-mpi-gates-before.log` / `mac-mpi-gates-after.log` | **every `mpi_backend` gate on a Mac mini**, before on `mini-1` (`Elizabeths-Mac-Mini`) and after on `mini-2` (`Elizabeths-Mac-Mini-2`), both `arm64` / rustc 1.100.1. 12 gate runs each (`freestream-amr`, `vortex-ranks`, `p4est_multirank` at np 1/2/4 and `restart_determinism` at np 1/2), every exit code echoed with `echo "EXITCODE $l = $?"`. All 24 are 0, and the numbers that carry over match the Linux run exactly: 40 / 88 ghost cells and 64 / 128 cross-rank C/F faces at np 2 / 4, digest `(21398001286, 21099935807)` at both rank counts. **No timing in these logs is a performance number**, and the two sides ran on two different Macs, so a last-bit difference between them would have been a host difference rather than a code change — none appeared |
| `mac-default-gates-and-tests-after.log` | `cargo test --release --locked --workspace` plus the three default-feature gates and an `mpi_backend` build, after, on `mini-2`. Workspace tests rc 0, all three gates rc 0, `mpi_backend` build rc 0, and the nine new `expect_cases` unit tests seen running by name rather than inferred from a total |
| `new-csvs/` | the CSVs `p4est_multirank` and `restart_determinism` now write and previously did not write at all. There is no before counterpart by construction; these are committed so the row set is reviewable without running MPI |

## Weakness

Three, stated plainly:

* **This proves the numbers did not move; it does not prove the rule works.**
  That is what the nine unit tests in `crates/cfd_verify/src/lib.rs` are for —
  a complete matrix passing, a missing case failing *and being named*, an
  undeclared case being reported, and an undeclared gate behaving byte for byte
  as before. A green before/after with no test would only show that the new
  code is inert on inputs where it has nothing to say.
* **The seven declarations are only as good as their literal lists.** A case
  deleted from both the loop and the declaration in one edit is invisible to
  this; what the rule catches is the two drifting apart. The literal list at
  least puts a shrink in the diff.
* **The two Mac MPI runs used two different hosts.** `mini-1` was free when the
  before run was launched and `mini-2` when the after run was. Both are M6 /
  `arm64` on rustc 1.100.1, and nothing differed, but a last-bit difference here
  could not have been attributed to the code without re-running one side on the
  other host.
