# `post_fix_records/` — the production matrix re-run with the libm-free binning

**Not the gated record set, and deliberately not committed over it.**
`examples/bench_sedov_blast/out/` still holds the records of the 2026-12-05
fourth production sweep, which were binned with `atan2`. These are the same
cases re-run with the binning fix, on `mini-1` (arm64), at this branch's base,
so that the cost of the fix to every committed number is measured rather than
asserted.

Re-running and re-stamping `out/` is the existing followup
`cfd-efvm-sedov-blast-restamp-verified`, which owes a full-matrix run anyway;
replacing `out/` here would mean also regenerating `examples/VALIDATION.md`, the
committed plots and the `bench.toml` quotes inside this goal, which is a
different change from fixing the extraction. Two further reasons not to:
`hllc_n800` is **WITHHELD** below, so the set is incomplete; and the AMR note
below is an unexplained host difference that should not be imported silently.

## What the fix costs the gates: nothing

`steps` is identical in all twelve cases, and so are `bin_rho`, `bin_p`,
`l1_rho`, `l1_p` and `energy_drift` in all but one (see the AMR note). The fix
moves only the sector-binned quantities, and it moves them far below every band.

| case | G1 band `3h` | worst move in G1's `front_mw.abs_error` | as a fraction of the band | worst move in G3's `contours[0].asymmetry` | `steps`, `energy_drift`, `bin_rho`, `bin_p`, `l1_rho`, `l1_p` all identical |
|---|---:|---:|---:|---:|:---:|
| `amr_n400` | `0.01800` | `2.55e-06` | `1.4e-04` | `7.94e-07` | yes |
| `amr_n400_noref` | `0.01800` | `5.45e-08` | `3.0e-06` | `0.00e+00` | NO |
| `hllc_n100` | `0.07200` | `1.45e-05` | `2.0e-04` | `0.00e+00` | yes |
| `hllc_n200` | `0.03600` | `1.03e-07` | `2.9e-06` | `0.00e+00` | yes |
| `hllc_n400` | `0.01800` | `9.60e-10` | `5.3e-08` | `0.00e+00` | yes |
| `muscl_n400` | `0.01800` | `2.66e-09` | `1.5e-07` | `1.21e-11` | yes |
| `rdep2_n200` | `0.03600` | `1.05e-07` | `2.9e-06` | `0.00e+00` | yes |
| `rdep8_n200` | `0.03600` | `1.24e-07` | `3.4e-06` | `0.00e+00` | yes |
| `rdepfix_n200` | `0.03600` | `1.03e-07` | `2.9e-06` | `0.00e+00` | yes |
| `rdepfix_n400` | `0.01800` | `9.77e-10` | `5.4e-08` | `6.32e-06` | yes |
| `ugen_n200` | `0.03600` | `1.03e-07` | `2.9e-06` | `0.00e+00` | yes |
| `ugen_n400` | `0.01800` | `9.60e-10` | `5.3e-08` | `1.00e-15` | yes |

G1's band is `3h` on `front_mw.abs_error`; G3's band at `n = 200` is about 4% on
`contours[0].asymmetry`. The largest move in a gated quantity anywhere in the
matrix is `1.45e-05`, two parts in ten thousand of its band, and in nine of the
twelve cases the G3 quantity does not move at all. **No gate verdict changes,
and no band was touched.**

The differences, in full, are confined to `snapshots[*]/contours[*]/*` and
`snapshots[*]/front_mw/*`, and within those they cluster on sectors 7/8, 23/24,
39/40 and 55/56 — the four pairs straddling the diagonals, which is exactly what
the fix changes. Worst over the matrix: `7.451e-04` on a contour ray
(`rdep8_n200`, `snapshots[0]/contours[0]/rays[23]`) and `7.144e-03` on a front
ray (`hllc_n100`, `snapshots[0]/front_mw/rays[56]`). Both are at `t = 0.25`,
where the swept-up shell is a few cells across and a sector's first moment is at
its most sensitive; at `t = 1.00` the moves are two to four orders smaller.

## WITHHELD

`hllc_n800` is **WITHHELD**: it is a 10 875-step case that took 2012 s on an
idle `mini-2` and did not finish inside this goal's wall-clock budget with both
Macs loaded by other work. The ladder gates G1b and G2 fit an order across all
four rungs, so the post-fix ledger cannot be recomputed from these twelve files
alone, and no post-fix ledger is claimed here.

## An unexplained host difference, reported not fixed

`amr_n400_noref` is the one case whose conserved totals are **not** bit-identical
to the committed record: `energy_drift` differs by up to `7.1e-16` and
`mass_drift` by up to `6.2e-16`, absolute, on drifts of `1e-13`, and `bin_ur`
differs in the undisturbed ambient at `1e-13` and below. `amr_n400` and all ten
uniform-mesh cases are bit-identical in those quantities. The sector binning
cannot cause this — it feeds neither the conserved totals nor the radial bins —
so the likely cause is an ordering difference in the `field_amr` forest path
between `mini-1` and `mini-2`, which would make the forest cases only
*statistically* reproducible where the uniform cases are bitwise. It is three to
four orders inside the G5 band and does not threaten a gate. Followup:
`cfd-efvm-sedov-amr-reduction-order-determinism`.

`bin_ur` in the far-field ambient is a cancelling sum of signed round-off on a
quantity that is identically zero there; its values reach down to `1e-37` and
comparing them relatively is meaningless. The gated `L1` window is
`r` in `[0.10, 1.00]` and uses `rho` and `p`.
