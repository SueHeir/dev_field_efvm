# `arch_audit/` — the cross-architecture reproducibility leg

Not part of the gated record set. This directory holds the measurement behind
[`CONTOUR-ARCH-SENSITIVITY-2026-12-05.md`](CONTOUR-ARCH-SENSITIVITY-2026-12-05.md):
the same cases run on two architectures and compared field by field, which is
what established that the `atan2` sector binning, not the solution field, was
the thing that differed between them.

| file | what it is |
|---|---|
| `run_leg.sh` | runs chosen cases into a chosen directory, with `--dump` for the raw accumulators. Case flags are identical to `sweep.py`'s `COMMANDS`. |
| `compare_legs.py` | walks two legs' JSONs field by field and reports the worst absolute and relative difference per family (contour / `front_mw` / field). Also compares the raw `(sector, shell)` accumulators with `--sectors`. Always exits 0: a measurement, not a gate. |
| `diag_probe.py` | prints, per diagonal cell of the `n = 200` mesh, the ulp offset of `atan2(v, v)` from the nearest double to `pi/4` and the sector it implies. Run it on two hosts to see the disagreement directly. |
| `x86_64/`, `arm64/` | **before** the fix, at base `f6f0253`: four cases on `elizabeth-hpc` (x86_64, glibc) and on `mini-2` (arm64, Apple libm). |
| `x86_64_after/`, `arm64_after/` | the same four cases with the libm-free binning. |
| `legacy_atan2_binning.patch` | restores the pre-2026-12-05 `floor(atan2(y, x) / TAU * 64)` binning, and nothing else, so a "before" leg can be taken at the same base commit as the "after" leg. Apply, run a leg, `git checkout examples/bench_sedov_blast/main.rs`. Deliberately not on the branch: it reintroduces the defect. |
| `revalidation_2026-12-05/` | the before/after pair re-run **after the rebase onto `main` 961035e**, on `elizabeth-hpc` and `mini-2`, with the patch above supplying the "before" side. This is the pair that satisfies "same two hosts, before and after" literally. |
| `post_fix_records/` | twelve of the thirteen production cases re-run with the fix, on `mini-1`, so the cost of the fix to every committed number is measured. **Not** committed over `out/`; see its own README. |

`*.sectors` files are the raw `[sector][shell]` mass and volume accumulators at
17 digits, one line per populated `(snapshot, sector, shell)`, written when
`SEDOV_DUMP_SECTORS` names a path. They are the input side of the extraction:
volume carries no field at all, so a difference in volume is a difference in
*binning* and nothing else. That is the single observation the whole diagnosis
rests on.

Reproduce:

```bash
# leg A, arm64
mac-run --host mini-2 --pull examples/bench_sedov_blast/arch_audit/arm64_after \
  -- 'bash examples/bench_sedov_blast/arch_audit/run_leg.sh \
        --out-dir examples/bench_sedov_blast/arch_audit/arm64_after --dump \
        hllc_n100 hllc_n200 ugen_n200 rdep2_n200'
# leg B, x86_64
bash examples/bench_sedov_blast/arch_audit/run_leg.sh \
      --out-dir examples/bench_sedov_blast/arch_audit/x86_64_after --dump \
      hllc_n100 hllc_n200 ugen_n200 rdep2_n200
# compare
python3 examples/bench_sedov_blast/arch_audit/compare_legs.py \
      examples/bench_sedov_blast/arch_audit/x86_64_after \
      examples/bench_sedov_blast/arch_audit/arm64_after --sectors
```
