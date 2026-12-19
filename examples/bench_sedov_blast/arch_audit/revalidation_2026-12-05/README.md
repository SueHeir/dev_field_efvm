# Same-base before/after, on `elizabeth-hpc` (x86_64) and `mini-2` (arm64)

This directory closes two gaps in the first pass of
[`../CONTOUR-ARCH-SENSITIVITY-2026-12-05.md`](../CONTOUR-ARCH-SENSITIVITY-2026-12-05.md):

1. its post-fix arm64 leg ran on **`mini-1`**, not on `mini-2`, which is the
   host its pre-fix arm64 leg ran on, so "same two hosts, before and after"
   held for the x86_64 leg only;
2. its before and after legs were taken at base `f6f0253`, and `main` has since
   moved on (`961035e`), so the proof was no longer at the tree this branch
   actually merges into.

Both legs here were run at **this branch's rebased base**, on
**`elizabeth-hpc` (x86_64, glibc)** and **`mini-2` (arm64, Apple libm)** via
`mac-run --host mini-2`, with the same four cases and the same
[`../run_leg.sh`](../run_leg.sh) / [`../compare_legs.py`](../compare_legs.py).

The **after** legs are this branch's code. The **before** legs are this branch's
code with [`../legacy_atan2_binning.patch`](../legacy_atan2_binning.patch)
applied, which restores the pre-2026-12-05 `floor(atan2(y, x) / TAU * 64)`
binning and nothing else — so before and after differ in the binning rule
alone, not in the solver, the mesh, the dependency revisions or the compiler.

## Result

`compare_legs.py` walks every leaf of both records (2521 values per case;
`wall_seconds`, `host`, `arch` and the `sector_tie_rule` string are declared
volatile) and, with `--sectors`, the raw `[sector][shell]` mass and volume
accumulators the extraction reads. Full output in
[`audit_logs/`](audit_logs/).

| case | before: differing | before: worst contour (abs / rel) | before: worst `front_mw` (abs / rel) | before: differing accumulators | after: differing | after: worst |
|---|---:|---|---|---:|---:|---:|
| `hllc_n100`  | 0 | `0` | `0` | 0 | **0** | **`0`** |
| `hllc_n200`  | 9 | `3.081e-05` / `4.032e-05` | `4.471e-05` / `6.222e-05` | 112 | **0** | **`0`** |
| `ugen_n200`  | 9 | `3.081e-05` / `4.032e-05` | `4.471e-05` / `6.222e-05` | 112 | **0** | **`0`** |
| `rdep2_n200` | 9 | `7.959e-05` / `1.038e-04` | `5.645e-05` / `7.830e-05` | 112 | **0** | **`0`** |

Worst contour difference is over
`snapshots[*]/contours[*]/{rays,r_mean,r_min,r_max,asymmetry,rel_error}`; worst
`front_mw` over `snapshots[*]/front_mw/*`. In every case the worst single value
is `snapshots[3]/contours[0]/rays[7]` and `snapshots[3]/front_mw/rays[7]`, the
sector pair straddling the 45-degree diagonal, exactly as the first pass found.

The `4.032e-05` relative difference on `contours[0].rays[7]` of `hllc_n200`
reproduces the figure the provenance audit raised the followup on, to four
figures, 20 commits of `main` later and on a separately built binary. After the fix both legs are identical **bit for bit** in every compared
value, and so are the accumulators underneath them.

## What is here

| file | what it is |
|---|---|
| `before_x86_64/`, `before_arm64/` | four cases with the `atan2` binning restored by the patch |
| `after_x86_64/`, `after_arm64/` | the same four cases as this branch ships them |
| `audit_logs/compare_before_*.log`, `audit_logs/compare_after_*.log` | `compare_legs.py --sectors` output, including the worst-12 tables |
| `audit_logs/after_arm64_mini2.log` | the `mac-run` transcript, including `cargo test --release --bin bench_sedov_blast` passing its six binning tests on arm64 |
| `audit_logs/before_arm64_mini2.log` | the `mac-run` transcript of the patched (`atan2`) leg on `mini-2` |
| `audit_logs/workspace_test_mini1.log` | `cargo test --release --workspace` at this base |

(The directory is `audit_logs/` rather than `logs/` because this clone's
`.git/info/exclude` ignores `logs/`.)

The `*.sectors` accumulator dumps were produced for both pairs (that is what
`--sectors` compared) but are **not** committed here: at 4.5 MB per leg the
archival copies under [`../x86_64/`](../x86_64/) and [`../arm64/`](../arm64/)
already serve that purpose, and the comparison of these ones is in `audit_logs/`.
Re-create them by re-running the two commands in [`../README.md`](../README.md)
with `--out-dir` pointed here.

## Where this is weak

* The x86_64 records say `"host": "unknown"` — the binary does not read the
  hostname on Linux, only `MAC_RUN_HOST` on the Macs. Those legs were run by
  `qsub` jobs `8492` (after) and `8502` (before) in this worktree on
  `elizabeth-hpc`; the host attribution rests on that, not on the record.
* Two targets, not many: x86_64/glibc and arm64/Apple libm. That the new
  binning is target-independent rests on IEEE-754 semantics for division and
  comparison; what is *measured* is that the one disagreement there was is gone.
* `hllc_n100` disagreed on nothing even before the fix, here as before. Whether
  a given resolution trips the `atan2` tie is luck.
* The before legs come from a patched binary that is deliberately not on this
  branch, so they are reproducible only by re-applying the patch.
