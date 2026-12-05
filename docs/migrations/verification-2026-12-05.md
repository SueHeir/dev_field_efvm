# Old-against-new verification, 2026-12-05

Driver: two release builds from the same worktree at two commits that differ
**only** in the locator call sites, run on `mini-2` (Apple M6, aarch64, Darwin
27.2.0), artifacts pulled back and compared field by field — JSON keys, CSV
columns, and stdout with wall-clock lines removed.

## `bench_blast_waves --gate`: `origin/main` against this branch

The locator here is applied at *gate* time, reading case CSVs that the solver
already wrote, so both runs read the **same 15 case files** and the solver cannot
be a confound. Gate stdout, 139 lines:

```
origin/main (7c47c3a, inline detect_features)  md5 1b4ed44cb5646320a106558d62ae921f
this branch (cfd_diag::detect_features)        md5 1b4ed44cb5646320a106558d62ae921f
```

Byte-identical. Both print `RESULT: PASS — every declared band held.` and exit 0.
Re-checked on the final tree after the clippy fixes: identical again (md5
`8520473e2d3e0ade428eb95ee1db8583` with the harness's `GATE_RC` line stripped
from both sides).

The 15 cases — `hllc1`, `muscl_rk3`, `rusanov1` at N = 200/400/800/1600 plus
`muscl_rk3` at 3200/6400/12800 — were run for this on mini-2, 12 of them
concurrently in 17 s and the three large ones in 1254 s.

## `bench_billig_standoff` and `bench_carbuncle`: inline against `cfd_diag`

Base commits in `README.md` in this directory. Output of the comparison:

```
=== carbuncle cylinder JSON, field by field ===
  cyl_hllc_m10_n20.json: verdict PASS -> PASS  [IDENTICAL]
  cyl_hllc_m10_n40.json: verdict FAIL -> FAIL  [IDENTICAL]
  cyl_rusanov_m20_n40.json: verdict PASS -> PASS  [IDENTICAL]

=== billig case CSV, column by column ===
  case_m6_r20_hllc_fo.csv: IDENTICAL

=== stdout logs (wall-clock lines removed) ===
  billig_m6_r20.log: DIFFERS
      --- old
      +++ new
      @@ -328,7 +328,7 @@
       #
       # ── case result ────────────────────────────────────────
       # steps run          : 7925  (max 120000)
      -# wall time          : 130.9 s
      +# wall time          : 140.9 s
       # steady             : true   (ptp_rel 1.451e-3 vs tol 1.500e-3; 12.57 flow-throughs run)
       # Delta/R measured   : 0.553174
       # Delta/R Billig     : 0.439466
  cyl_hllc_m10_n20.log: IDENTICAL (26 lines)
  cyl_hllc_m10_n40.log: IDENTICAL (26 lines)
  cyl_rusanov_m20_n40.log: IDENTICAL (26 lines)

=== 1 DIFFERENCE(S) ===
```

The one difference is the `# wall time` line of the Billig stdout (130.9 s old,
140.9 s new) — scheduling noise on a shared host. The locator runs once at the
end of a 7925-step solve.

`shape_m6_r20_hllc_fo.csv`, the per-row front the Billig case writes for its
shock-shape plot, is **byte-identical** between the two runs: every one of the
120 rows' `x_s(y)` agrees to the last printed digit, which is the strongest
single statement available that the reconciled locator is the same locator.

The new `case_m6_r20_hllc_fo.csv` is also identical to the row **already
committed** on that branch from an x86_64 run, except for `host`, `arch` and
`wall_s` — so `rough_cells = 4.646768e-1`, `asym_cells = 4.277902e-2` and
`delta_over_r_meas = 5.531735620e-1` reproduce bit-for-bit across architectures
as well as across the refactor.

## What was not verified this way

`bench_carbuncle`'s `quirk_duct.rs` keeps its own locator (see `README.md` here),
so there is nothing to compare for it. `bench_oblique_shock`,
`bench_prandtl_meyer`, `bench_double_mach_reflection` and
`bench_underexpanded_jet_machdisk` have no locator at all yet, so there is no
old behaviour to preserve — they are the crate's future consumers, not its
migrations.
