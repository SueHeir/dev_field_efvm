# The cross-architecture contour/ray difference in `bench_sedov_blast`

**2026-12-05.** Goal `cfd-efvm-sedov-contour-arch-amplification`, from the
followup `cfd-efvm-sedov-blast-contour-arch-sensitivity` raised by
`docs/RECORD-PROVENANCE-AUDIT-2026-12-05.md`.

## What was reported, and what it actually was

The provenance audit rebuilt `hllc_n200` on both architectures and found
`snapshots[3]/contours[0]/rays[7]` differing by a relative `4.03e-05` while
every other value in the record agreed. It read that as

> a geometric/iterative search amplifying a `~1e-16` input difference by eleven
> orders of magnitude

and that reading is wrong. **There is no `1e-16` field difference being
amplified.** The quantity that differed between the two targets is not the
solution field, it is `atan2`, and the response to it is not an amplification
but one whole cell changing which angular sector it is counted in.

The audit's own measurement is reproduced exactly here, so the discrepancy is
real and the diagnosis is the only thing that changes.

## The measurement that settles it

`SEDOV_DUMP_SECTORS=<path>` makes the binary write the raw `[sector][shell]`
**mass and volume** accumulators the ray extraction reads, before any division,
at 17 digits, for every snapshot (`arch_audit/run_leg.sh --dump`). Comparing
those between two legs separates a difference in the field from a difference in
the binning, because the volume accumulator contains no field at all.

Legs: `hllc_n100`, `hllc_n200`, `ugen_n200`, `rdep2_n200` at base `f6f0253`,
run on **`elizabeth-hpc` (x86_64, glibc)** and on **`mini-2` (arm64, Apple
libm)** via `mac-run`, compared with `arch_audit/compare_legs.py`.

In `hllc_n200`, **at snapshot 0** — the analytic initial condition, where the
field is bit-identical on both targets by construction:

```
snap0/sector7/shell64/volume   8.640000e-06 (x86_64)   6.912000e-06 (arm64)
snap0/sector7/shell65/volume   1.555200e-05            1.382400e-05
snap0/sector7/shell68/volume   1.209600e-05            1.036800e-05
snap0/sector7/shell70/volume   1.728000e-05            1.555200e-05
snap0/sector7/shell71/volume   8.640000e-06            6.912000e-06
snap0/sector7/shell72/volume   1.555200e-05            1.382400e-05
snap0/sector7/shell74/volume   1.209600e-05            1.036800e-05
```

Every difference is exactly `+1.728000e-06 = h^3`, one whole cell, with the
mirror-image deficit in sector 8. Cell volume is pure mesh geometry. **Seven
cells of the 40 000 are binned into sector 8 on x86_64 and into sector 7 on
arm64**, and that is the entire story.

## Why, exactly

The binning was

```rust
let mut th = y.atan2(x);
if th < 0.0 { th += TAU; }
let k = (((th / TAU) * N_SECTORS as f64) as usize).min(N_SECTORS - 1);
```

`N_SECTORS = 64` is a multiple of 8, so the two axes and the two diagonals are
all sector boundaries, and this mesh puts cells exactly on them:

* **Cells land exactly on the 45-degree boundaries.** The record now counts
  them: `binning.sector_exact_ties` is **104** of the 40 000 cells at
  `n = 200` and **47** at `n = 100` (counted over the cells inside
  `r < R_BIN_MAX` that the binning actually visits). For each of those,
  `(atan2(v, v) / TAU) * 64` is a tie at exactly `8.0`, and whether it lands at
  `8.0` or one ulp below decides sector 8 against sector 7. `atan2` is not
  required by IEEE-754 to be correctly rounded, glibc and Apple libm do not
  agree on its last bit there, and seven cells came out differently.

* **And an exact test on the coordinates would not have been enough** — this is
  the part worth dwelling on, because it is the reason the first attempt at this
  fix was wrong. Two separate things put cells *near* a boundary without putting
  them exactly on it:

  1. `field_core::UniformMesh::cell_centroid` returns
     `[x_center_raw(ir), y_arr[jr], z_arr[kr]]`: `x` is computed from a scalar
     spacing and `y` is read out of a precomputed edge array, because only `y`
     and `z` can be graded. The two coordinates of a nominally diagonal cell are
     therefore **not always bitwise equal**, even though the mesh is square.
  2. The centroid expression is not exactly antisymmetric in the index either,
     so cells near the *anti*-diagonal have `x` and `-y` differing by one ulp.

  In both cases `atan2` rounds the result onto the boundary anyway. Measured
  over the analytic centroid formula, the closest cell that is **not** exactly
  on a boundary is nevertheless **0 sectors** from one at every resolution:

  | `n` | exactly antisymmetric centroid pairs | closest non-exact cell to a boundary |
  |---:|---:|---:|
  | 100 | 24 of 100 | `0` sectors |
  | 200 | 62 of 200 | `0` sectors |
  | 400 | 106 of 400 | `0` sectors |
  | 800 | 206 of 800 | `0` sectors |

  So the hazard is not a handful of special points to special-case. The angle
  itself has to stop being computed by a library function.

One cell moving sector changes one `(sector, shell)` density mean by up to
**20.8% relative** (`1.1116e-05` against `8.8076e-06` of mass in
`snap3/sector7/shell64`), which is what moves the ray radii. Nothing is being
amplified: the input difference is `O(1)` in the accumulator, not `1e-16`.

### Why only two of the 64 sectors, and why the contour more than the front

Sectors 7 and 8 are the pair straddling the 45-degree diagonal. The solution is
mirror-symmetric about that diagonal and the record shows that symmetry holding
**bitwise**: in the committed `hllc_n200`, `rays[k] == rays[15-k]` exactly for
every `k` except `k = 7`. That one pair is the only one the diagonal cells
break, because they all belong to one side of it.

The two locators respond differently, and that difference is the benchmark's
own earlier finding showing up again:

* the **contour** locator is a root — the outermost crossing of `rho = 2`
  between two adjacent shell means — so moving a cell between sectors moves the
  crossing by a step, and in `hllc_n200` the result is an exact swap of
  `rays[7]` and `rays[8]`. `r_mean`, `r_min`, `r_max` and `asymmetry` are
  permutation-invariant, so they do **not** move;
* the **mass-weighted front** locator is a first moment over every shell above
  the excess floor, so the migration lands in several shells at once and is not
  a swap: `front_mw/r_min`, `asymmetry`, `r_mean`, `abs_error` and `rel_error`
  all move, by `1.9e-06`, `2.6e-06`, `2.2e-09`, `2.2e-09` and `3.0e-09`.

That is to say the *gated* locator was affected too, which is why the followup's
proposed alternative — declare `contours[*]`/`rays[*]` non-comparable across
targets and move on — was rejected: it would have left the same defect sitting
under `front_mw`, which G1 and G1b gate, and under the azimuthal-asymmetry gate
G3, which reads `contours[0].asymmetry`.

**No gate verdict was ever at risk.** G1's band is `3h = 0.036` against an
`abs_error` that moved by `2.2e-09`; G3's band at `n = 200` is `~4%` against an
`asymmetry` that did not move at all. The defect made the *record* unusable as
a cross-target comparable, which is a reproducibility defect, not a physics
one. Stating that plainly matters: the followup's "any gate or comparison
reading them is comparing noise" overstates it by about six orders of
magnitude.

## The fix

`sector_of(x, y)` in `main.rs` now computes the sector with no transcendental:

1. fold the direction into one of eight octants using sign tests and one
   magnitude comparison (`|y| < |x|`) — all exact;
2. place it within the octant by comparing `t = min(|x|,|y|) / max(|x|,|y|)`
   against the seven `SECTOR_TAN` f64 **literals**, `tan(pi (j+1) / 32)`;
3. a direction lying exactly on a boundary takes the sector counter-clockwise of
   it — the same thing `floor` did away from a boundary, now stated as a rule
   instead of left to a rounding.

One exactly-rounded division and a handful of comparisons: **bit-identical on
any IEEE-754 double target.** The constants are literals rather than `tan()`
calls for the same reason — a constant a libm computes at run time is exactly
the thing that is not the same on two targets.

This changes the **binning** only. Neither locator's functional is touched, no
band is touched, and the contour crossing and the front first moment read the
same accumulators assembled the same way from the same cells. Six unit tests
(`cargo test --release --bin bench_sedov_blast`) cover the eight exact
directions, agreement with `floor(atan2(...))` everywhere `atan2` is *not* on a
boundary, the near-anti-diagonal cells, and mirror symmetry about the diagonal.

Each record now also declares the rule it was binned with:

```json
"binning": {"n_sectors": 64, "n_bins": 120,
            "sector_tie_rule": "libm-free: octant by exact comparison, ...",
            "sector_exact_ties": 104, "shell_tie_margin": 2.525284732627e-03}
```

`shell_tie_margin` is the same question for the radial binning and answers it in
the record: `r / h_fine` never comes near an integer, so `(r/h) as usize` has no
tie to break. (It cannot, in exact arithmetic: `r/h = sqrt((2i+1)^2 + (2j+1)^2)/2`
and a sum of two odd squares is `2 mod 8`, which is never a perfect square.)

## Result

Same four cases, same two hosts, `compare_legs.py`, before and after.
"Worst contour" is over `snapshots[*]/contours[*]/{rays,r_mean,r_min,r_max,
asymmetry,rel_error}`; "worst front" over `snapshots[*]/front_mw/*`.
`wall_seconds` is excluded throughout — it is a timing, not a result.

| case | values compared | differing, before | worst contour, before | worst front, before | differing, after | worst, after |
|---|---:|---:|---:|---:|---:|---:|
| `hllc_n100` | 2517 / 2521 | 0 | `0` | `0` | **0** | **`0`** |
| `hllc_n200` | 2517 / 2521 | 9 | `3.081e-05` (rel `4.03e-05`) | `4.471e-05` (rel `6.22e-05`) | **0** | **`0`** |
| `ugen_n200` | 2517 / 2521 | 9 | `3.081e-05` (rel `4.03e-05`) | `4.471e-05` (rel `6.22e-05`) | **0** | **`0`** |
| `rdep2_n200` | 2517 / 2521 | 9 | `7.959e-05` (rel `1.04e-04`) | `5.645e-05` (rel `7.83e-05`) | **0** | **`0`** |

After the fix the two legs are **bit-for-bit identical in every compared value**,
and so are the raw `(sector, shell)` mass and volume accumulators underneath
them — not merely equal to a tolerance. (The compared count rises from 2517 to
2521 because the post-fix records carry the four new `binning` fields, of which
three are numeric and compared; `sector_tie_rule` is a string.)

`hllc_n100` had no disagreement even before the fix, which is the uncomfortable
half of the result: whether a given resolution trips the tie is luck.

The `4.03e-05` in the followup is the *relative* difference of
`snapshots[3]/contours[0]/rays[7]` in `hllc_n200`, reproduced here to three
figures, so this is the same discrepancy the audit saw and not a different one.

### Re-proved on the two named hosts, at the rebased base

The table above was taken at base `f6f0253`, and its post-fix arm64 leg ran on
`mini-1` because `mini-2` was busy. Both legs were therefore re-run, after this
branch was rebased onto `main` at `961035e`, on **`elizabeth-hpc` (x86_64,
glibc)** and **`mini-2` (arm64, Apple libm)** — the two hosts the goal names —
with before and after differing in the binning rule *alone*: the "before" leg
is this same tree with
[`legacy_atan2_binning.patch`](legacy_atan2_binning.patch) applied, which
restores `floor(atan2(y, x) / TAU * 64)` and touches nothing else.

| case | differing, before | worst contour, before | worst front, before | differing, after | worst, after |
|---|---:|---|---|---:|---:|
| `hllc_n100`  | 0 | `0` | `0` | **0** | **`0`** |
| `hllc_n200`  | 9 | `3.081e-05` (rel `4.032e-05`) | `4.471e-05` (rel `6.222e-05`) | **0** | **`0`** |
| `ugen_n200`  | 9 | `3.081e-05` (rel `4.032e-05`) | `4.471e-05` (rel `6.222e-05`) | **0** | **`0`** |
| `rdep2_n200` | 9 | `7.959e-05` (rel `1.038e-04`) | `5.645e-05` (rel `7.830e-05`) | **0** | **`0`** |

Identical to the `f6f0253` measurement in every figure, which is itself worth
recording: twenty commits of `main` landed in between and moved none of it. The
raw `(sector, shell)` accumulators tell the same story — **112** of them differ
before the fix in each `n = 200` case, worst `2.076e-01` relative on
`snap3/sector7/shell64/mass`, and **zero** after. Records, comparator logs and
the host/job attribution are under
[`revalidation_2026-12-05/`](revalidation_2026-12-05/README.md).

The binning unit tests pass on both targets at this base — six of six, on
`elizabeth-hpc` (`qsub` job `8492`) and on `mini-2` — and
`cargo test --release --workspace` is green at this base on `mini-1`: 290
passed, 0 failed.

## What the fix costs the committed record set

`out/` was binned with `atan2` and is left exactly as the fourth production
sweep wrote it; re-running and re-stamping it is the existing followup
`cfd-efvm-sedov-blast-restamp-verified`. The cost of the fix to it is measured
rather than asserted: all thirteen cases are re-run under
[`post_fix_records/`](post_fix_records/README.md), which tabulates every gated
quantity's move. The headline is that `steps`, `bin_rho`, `bin_p`, `l1_rho`,
`l1_p` and `energy_drift` are bit-identical in all but one case, the largest
move in any gated quantity anywhere is `1.45e-05` against a band of `0.072`,
and G3's gated asymmetry does not move at all in eight of the thirteen cases. No
gate verdict changes. A post-fix gate *ledger* is not claimed: `sweep.py` reads
`out/`, and moving these files into it is the restamp goal's work.

## Where this is weak

* The `f6f0253` post-fix arm64 leg in `arm64_after/` ran on **`mini-1`**, not
  `mini-2`, because `mini-2` was occupied with the `hllc_n800` production case
  and concurrent `mac-run` jobs on one host share a remote directory. That is
  why the before/after pair was re-run on `mini-2` at the rebased base (section
  above); the two measurements agree in every figure, so this is now a note on
  the older leg rather than a gap in the proof.
* The x86_64 records carry `"host": "unknown"` — the binary reads `MAC_RUN_HOST`
  on the Macs but no hostname on Linux. The x86_64 legs' attribution to
  `elizabeth-hpc` rests on the `qsub` job ids recorded alongside them, not on
  the record itself.
* The two architectures tested are x86_64/glibc and arm64/Apple libm. The claim
  that the new binning is target-independent rests on IEEE-754 semantics for
  division and comparison, not on a measurement across more targets; what is
  *measured* is that the one disagreement there was is gone.
* `n = 100` showed no disagreement even before the fix. Whether a given
  resolution trips the `atan2` tie is luck, which is the point — a record set
  can look clean and still be binned by a coin flip.
* The margins reported in `binning` are mesh geometry at the finest level. On
  the AMR forest the coarse cells have their own centroids; they are included in
  the same minimum, but no AMR-specific tie was looked for separately.
* The run-to-run determinism this rests on was established by the provenance
  audit (three runs per host, 2202 values, zero differences), not re-measured
  here.
