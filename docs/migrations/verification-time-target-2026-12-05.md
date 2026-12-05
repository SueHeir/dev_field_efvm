# TimeTarget + case-record harvest: old against new, 2026-12-05

Every gate the harvest touched, run **old and new on the same host, from two
trees that differ only in these files**, with each command's exit code captured
directly (no pipes, so nothing is swallowed by a `tail`).

* **OLD** = `origin/main` at `bd5ee20`, extracted with `git archive` — i.e. the
  `loop { if t >= t_final { break } for _ in 0..n_sub { app.run() } }` driver.
* **NEW** = this branch, i.e. `TimeTargetPlugin` + `advance_to_time_target`.
* **Host** for the side-by-side: `elizabeth-hpc` (x86_64, Linux, release).
  Independently re-run on `mini-1` / `mini-2` (Apple M6, aarch64) — see
  *Cross-host* below.
* Driver: [`verify-time-target-cheap.sh`](verify-time-target-cheap.sh) (the
  convergence gates and the two binaries) and
  [`verify-blast-cheap.sh`](verify-blast-cheap.sh) (the twelve cheap
  `bench_blast_waves` ladder cases). Both take `<tree> <out> <label>`, so the two
  sides are the *same script* pointed at two trees.

Exit codes, both sides:

```
OLD                                             NEW
RC build                           = 0          RC build                           = 0
RC test_sod_exact_convergence      = 0          RC test_sod_exact_convergence      = 0
RC test_isentropic_vortex_conv.    = 0          RC test_isentropic_vortex_conv.    = 0
RC test_isentropic_vortex_muscl    = 0          RC test_isentropic_vortex_muscl    = 0
RC bin_isentropic_vortex           = 0          RC bin_isentropic_vortex           = 0
RC bin_periodic_advected_pulse     = 0          RC bin_periodic_advected_pulse     = 0
                                                RC test_time_target_landing        = 0
                                                RC test_time_target_unit           = 0
                                                RC test_bench_unit                 = 0
```

**Every affected gate prints the same PASS.** No band was widened, no check was
removed, nothing was re-baselined. The numbers that moved are below, each with
its cause.

## Why any number moves at all

The old loop tests the clock *before* a step and then takes a whole step, so it
stops at the first `t >= t_final` — somewhere in `[t_final, t_final + dt)`. The
error norm was then evaluated against the exact solution **at that achieved
time**, which is self-consistent per grid but makes a refinement ladder a
comparison across *times* as well as across *meshes*, because `dt` shrinks with
the mesh. Removing the overshoot therefore genuinely changes every error norm,
by a different amount on every rung. That is the defect, not a side effect.

The size of it is measured directly, not argued, by
`crates/cfd_solver/tests/time_target_landing.rs`
(`an_awkward_cfl_lands_on_t_end_where_the_old_loop_overshot`), which runs the old
loop and the clamp on the same mesh and the same data:

```
N=120 cfl=0.37131596254: clamped t = 4.17390000000000014e-4 (177 steps);
      old loop t = 4.19225775377677224e-4 (177 steps),
      overshoot 1.835775e-6 = 80.3% of the final dt 2.285420e-6
ladder N=120 vs 240 — old: 4.19225775377677224e-4 vs 4.18857991223402692e-4
                             (spread 3.678e-7);
                      new: 4.17390000000000014e-4 vs 4.17390000000000014e-4
                             (spread 0.000e0)
```

Two rungs of a ladder stopped **3.678e-7 apart in physical time** under the old
loop — 0.09% of `t_final` here — and land on the *same* time under the clamp.

## 1. `sod_exact_convergence` — the clearest instance, and it is the one that moves most

```
                OLD (origin/main)        NEW (TimeTarget)        change
N=100 L1        1.733831e-2              1.729423e-2            -0.25%
N=200 L1        1.070826e-2              1.094240e-2            +2.19%
N=400 L1        6.782218e-3              6.782194e-3            -3.5e-6 (rel)
order 100→200   0.695                    0.660
order 200→400   0.659                    0.690
verdict         PASS                     PASS
```

Bands, unchanged and all still met: monotone decrease ✓; finest-pair order
`>= 0.5` → 0.690 ✓; each grid under `0.25/sqrt(N)` ✓; the wrong-γ negative
control still fails the same bound at both N (2.551618e-2 > 1.767767e-2 at
N=200, 2.432698e-2 > 1.250000e-2 at N=400) and still does not converge away ✓;
both runs still conserve mass identically (5.62500000e-5) ✓.

**Cause.** Exactly the mechanism above, and the *pattern* of the change is the
evidence for it: the three grids move by −0.25%, +2.19% and −0.0000035%, in
different directions and by wildly different amounts. A change that affected the
discretization would move all three the same way; a change that removes a
per-grid time offset moves each one by however much that grid happened to
overshoot. The old ladder's two reported orders, 0.695 and 0.659, were each
contaminated by that offset; the new ones, 0.660 and 0.690, are measured at one
time. Note that the old pair *decreases* with refinement (0.695 → 0.659) while
the new pair *increases* (0.660 → 0.690) — a first-order scheme's blended Sod
rate should climb toward its asymptote, so the old ladder's apparently
deteriorating order was an artefact of the stopping rule.

## 2. `isentropic_vortex_convergence` (first-order path)

```
          OLD           NEW           change
N= 40     5.029291e-3   5.024006e-3   -0.11%
N= 80     2.774181e-3   2.765523e-3   -0.31%
N=160     1.467073e-3   1.466025e-3   -0.07%
orders    0.858, 0.919  0.861, 0.916
fitted    0.889         0.888
verdict   PASS          PASS
```

Bands unchanged: monotone ✓; fitted order in `[0.8, 1.2]` → 0.888 ✓; finest-pair
`>= 0.85` → 0.916 ✓; finest-grid L1 `< 2.0e-3` → 1.466025e-3 ✓.

## 3. `isentropic_vortex_muscl_convergence` (second-order path)

```
          OLD           NEW           change
N= 40     8.425960e-4   8.385735e-4   -0.48%
N= 80     2.122594e-4   2.120622e-4   -0.09%
N=160     4.820156e-5   4.808164e-5   -0.25%
orders    1.989, 2.139  1.983, 2.141
fitted    2.064         2.062
verdict   PASS          PASS
```

Bands unchanged: fitted `>= 1.8` → 2.062 ✓; finest-pair `>= 1.8` → 2.141 ✓;
finest-grid L1 `< 3.0e-4` → 4.808164e-5 ✓.

This gate was **not named in the goal**, and was migrated anyway, on purpose: it
carries the identical overshoot, and it is the second-order control for gate 2.
Migrating one and not the other would have left the repo's only order-1 /
order-2 pair measured by two different stopping rules.

## 4. `isentropic_vortex` binary (the declarative/TOML path)

```
          OLD           NEW           change
N= 40     5.029291e-3   5.024006e-3   -0.11%
N= 80     2.774181e-3   2.765523e-3   -0.31%
N=160     1.467073e-3   1.466025e-3   -0.07%
N=320     7.577411e-4   7.574386e-4   -0.04%
fitted    0.911         0.910
verdict   PASS          PASS
```

The manifest's standing claim about this binary — that it reproduces
`isentropic_vortex_convergence`'s L1 "to every printed digit" at the three
shared resolutions — **still holds after the migration**: compare the three
values here with gate 2's. That claim is why both had to move together.

## 5. `periodic_advected_pulse`

```
          OLD                    NEW                    change
N= 40     1.491960e-2            1.489010e-2            -0.20%
N= 80     8.918114e-3            8.910928e-3            -0.08%
N=160     4.986845e-3            4.979774e-3            -0.14%
orders    0.742, 0.839           0.741, 0.839
fitted    0.791                  0.790
mass drift 3.035e-14             3.002e-14
verdict   PASS                   PASS
```

Bands unchanged: fitted order in `[0.75, 1.25]` → 0.790 ✓; max mass drift
`<= 1.0e-12` → 3.002e-14 ✓.

## 6. `bench_blast_waves` — unchanged, and expected to be

See the per-case comparison below. This case is the one place the harvest was
*not* allowed to change a number, because the clamp was taken **out of this
file**: the loop still computes its own 1-D CFL `dt` and injects it as
`fixed_dt`, and `TimeTarget` then applies the same `min(dt, next_target - t)`
the loop used to apply inline. The 1-D CFL is deliberately kept rather than
switched to the solver's structured CFL, which sums `(|u|+a)/dx` over all three
axes and on this one-cell-thick tube would cut `dt` by ~3x and move every number
in the benchmark.

All twelve cheap ladder cases (`hllc1`, `muscl_rk3`, `rusanov1` at
N = 200/400/800/1600) were run old and new on `elizabeth-hpc`, twelve at a time,
every exit code 0 on both sides, and compared file by file:

```
=== case profile + snapshot CSVs, 24 files ===
  hllc1_N200.csv              BYTE-IDENTICAL   hllc1_N200_snapshots.csv       BYTE-IDENTICAL
  hllc1_N400.csv              BYTE-IDENTICAL   hllc1_N400_snapshots.csv       BYTE-IDENTICAL
  hllc1_N800.csv              BYTE-IDENTICAL   hllc1_N800_snapshots.csv       BYTE-IDENTICAL
  hllc1_N1600.csv             BYTE-IDENTICAL   hllc1_N1600_snapshots.csv      BYTE-IDENTICAL
  muscl_rk3_N200.csv          BYTE-IDENTICAL   muscl_rk3_N200_snapshots.csv   BYTE-IDENTICAL
  muscl_rk3_N400.csv          BYTE-IDENTICAL   muscl_rk3_N400_snapshots.csv   BYTE-IDENTICAL
  muscl_rk3_N800.csv          BYTE-IDENTICAL   muscl_rk3_N800_snapshots.csv   BYTE-IDENTICAL
  muscl_rk3_N1600.csv         BYTE-IDENTICAL   muscl_rk3_N1600_snapshots.csv  BYTE-IDENTICAL
  rusanov1_N200.csv           BYTE-IDENTICAL   rusanov1_N200_snapshots.csv    BYTE-IDENTICAL
  rusanov1_N400.csv           BYTE-IDENTICAL   rusanov1_N400_snapshots.csv    BYTE-IDENTICAL
  rusanov1_N800.csv           BYTE-IDENTICAL   rusanov1_N800_snapshots.csv    BYTE-IDENTICAL
  rusanov1_N1600.csv          BYTE-IDENTICAL   rusanov1_N1600_snapshots.csv   BYTE-IDENTICAL
  identical = 24   differs = 0
```

`x`, `rho`, `u`, `p` to all ten printed digits in every cell of every case, and
the snapshot series at the paper's published intermediate output times likewise.
Each case's `.toml` is identical in `steps`, `t_final`, `min_rho`, `min_p` and
`positivity_violation`; it differs only in `wall_seconds` (host noise) and in
the two keys the recorder adds:

```
--- old/out/hllc1_N400.toml
+++ new/out/hllc1_N400.toml
 t_final = 3.79999999999999991e-2
 min_rho = 1.5944456041e-1
 min_p = 1.0000000000e-2
-wall_seconds = 0.425
+wall_seconds = 0.782
+stop_reason = "reached_t_out"
+snapshot_landing_err = 0.000e0
 positivity_violation = false
```

`snapshot_landing_err = 0.000e0` on all twelve: the clamped steps hit the
paper's intermediate output times **exactly**, not within a tolerance.
`stop_reason = "reached_t_out"` on all twelve, which is what the gate now
requires before it will score a case.

Stdout gains the two STATUS lines and nothing else:

```
--- old/case_hllc1_400.log
+++ new/case_hllc1_400.log
+STATUS: start hllc1:N400 t_ref=0.038 cap=5400s host=elizabeth-hpc
 running hllc1:400 to t = 0.038 ...
-  1489 steps, t_final = 3.79999999999999991e-2, min rho = ..., 0.4 s
+STATUS: done hllc1:N400 stop_reason=reached_t_out steps=1489 t_final=3.800000e-2 wall=0.782s min_rho=1.5944e-1 min_p=1.0000e-2
+  1489 steps, t_final = 3.79999999999999991e-2, min rho = ..., 0.8 s
```

### The whole matrix, and the gate, on one Mac

The full 15-case matrix plus `--gate` was then run on `mini-2` (Apple M6,
aarch64-apple-darwin, release) in a single `mac-run` job, 965 s wall:

```
RC build = 0
RC case_muscl_rk3_3200 = 0   RC case_hllc1_200 = 0     RC case_rusanov1_200 = 0
RC case_muscl_rk3_6400 = 0   RC case_hllc1_400 = 0     RC case_rusanov1_400 = 0
RC case_muscl_rk3_12800 = 0  RC case_hllc1_800 = 0     RC case_rusanov1_800 = 0
RC case_muscl_rk3_200 = 0    RC case_hllc1_1600 = 0    RC case_rusanov1_1600 = 0
RC case_muscl_rk3_400 = 0
RC case_muscl_rk3_800 = 0
RC case_muscl_rk3_1600 = 0
RC gate = 0
[mac-run] exit=0 host=mini-2 wall=965s
```

`RESULT: PASS — every declared band held.` And the gate's **full 138-line
output is byte-identical** to the block committed on `origin/main`, once the 15
new `stop_reason` check lines are removed:

```
$ diff -u gate_old.txt gate_new_without_stop_reason_lines.txt
$ echo $?
0          # 138 lines each, no differences
```

That covers every positivity line, every landed-on-`t` line, the
reference-convergence ratio `d2/d1 = 0.3735`, all twelve `eps` values, all twelve
W&C Table I ratios, and every position and peak check — to every printed digit.

## 7. `dkt_sedimentation` — a finding, not a migration

The goal asks for `dkt_sedimentation` to be switched to `TimeTarget`. **It
should not be, and has not been.** Its driver is

```rust
for step in 0..run.steps { app.run(); ... }
```

— bounded by a **step count**, with a CFL-driven `dt` and no `fixed_dt`, so the
final time is an *output* of the run rather than a target of it. Its gate
measures *when* the three DKT phases occur, at whatever times they occur; there
is no requested output time, so there is nothing for the clamp to clamp onto and
nothing is overshooting. Giving it a `TimeTarget` would mean inventing a
`t_end`, which would change the run length and therefore every measured number
in a gate the goal explicitly forbids re-baselining.

What `dkt_sedimentation` *did* lack, and now has, is the other half of the
harvest: it is a 62000-step run that had no wall-clock cap and no STATUS line at
all — precisely the shape of run that dies as "no STATUS line; timed out or
crashed". It now takes `bench::RunGuard` (cap checked before every step, default
5400 s, ~4x the observed runtime), prints a STATUS line before and after, and
exits **2** with a `WITHHELD` record if it spends the cap, rather than letting
the phase gate turn "ran out of wall clock" into a physics FAIL. With the cap
not hit, the run is step-for-step what it was.

### The `dkt_sedimentation` run, and four numbers that moved for a reason that is not this goal

The migrated case was run to completion on `mini-1` (Apple M6,
aarch64-apple-darwin, release): **exit 0, 1245 s wall, 62000/62000 steps,
`stop_reason = reached_t_out`**, STATUS lines before and after, and
`VALIDATION: PASS` on all four phase gates.

```
STATUS: start dkt_sedimentation steps=62000 grid=120x390 d/dx=10.0 Ga=40.00 cap=5400s host=Elizabeths-Mac-Mini
...
# DRAFTING: gap closed by      50.6% of the max approach gap  (gate >= 40%);  trailing-caught-up: true
# KISSING:  min gap            0.353 d = 3.53 cells at t = 0.00051s  (t.u_g/d = 10.24)  (gate <= 5.0 cells)
# TUMBLING: max post-kiss |dx| 5.463 d   (gate >= 0.50 d);  overtake: true
# max Mach over run:           0.269   (gate <= 0.30)
STATUS: done dkt_sedimentation stop_reason=reached_t_out steps=62000 wall=1243.3s draft=0.506 kiss_cells=3.529 tumble_d=5.463 mach=0.269
VALIDATION: PASS  (draft 51%>=40%; kiss 3.53<=5.0 cells; tumble 5.46d>=0.50d & overtake; M 0.269<=0.30)
```

Those four numbers are **not** what `validation/manifest.toml` recorded
(51.7% / 3.47 cells / 5.754 d / 0.286). That difference is not caused by
anything in this goal, and the evidence for that is a measurement, not an
argument:

```
OLD (origin/main, elizabeth-hpc, x86_64)     NEW (this branch, mini-1, aarch64)
    2000  0.00003  0.05981  0.06301  0.6013      2000  0.00003  0.05981  0.06301  0.6013
    4000  0.00007  0.05932  0.06254  0.6102      4000  0.00007  0.05932  0.06254  0.6102
   setup header: IDENTICAL (d/dx, cells, u_g, Ga, g, mu, M_g, k_n, contact_range)
```

`origin/main`'s `dkt_sedimentation` and this branch's print the **same trace to
every printed digit** from the same config — across two architectures. The only
change made to this example is a wall-clock guard that reads a clock and
increments a counter, and it never fired.

Then the same thing properly, on **one host**: both trees run from the same
config with `steps = 2000` on `elizabeth-hpc`, stdout compared with the STATUS
lines and the wall-time line removed —

```
OLD_RC=1
NEW_RC=1
SHORT_TRACE_IDENTICAL (15 lines)
```

Fifteen lines, byte-identical: the setup header, the trace rows, and all four
phase-analysis numbers (`max approach gap 0.6000 d`, `DRAFTING 0.0%`,
`KISSING 0.600 d = 6.00 cells`, `TUMBLING 0.008 d`, `max Mach 0.056`). Both sides
exit **1**, for the same correct reason — 2000 steps is 3% of the run and has not
reached kissing, so the phase gate fails on both, identically. A short run that
*passed* would have meant the gate was not testing anything.

The cause is upstream of this goal. The `measured` row dates from **2026-11-28**
(`d107d6f`). Two solver changes landed on `main` on **2026-12-05**, after it:

* `eabf27d` — the shear work and the Fourier flux folded into one conservative
  viscous energy flux. `dkt_sedimentation` sets `solver_cfg.viscous = true`.
* `d81ac36` — the CFL unification, which changes `dt`. The manifest's
  `p4est_isentropic_vortex_order` row already carries a note about exactly this.

Separating the two would need `dkt_sedimentation` re-run at each of those commits
and is beyond this goal's scope; it is written up as a follow-up. The new values
are recorded with that attribution, every band still holds, and **no band was
touched**. The old `origin/main` full run was started on `elizabeth-hpc` to close
this properly and was killed: at 4000 steps in 16 minutes on a box carrying 50+
other agents' jobs, the 62000-step run would have taken about four hours. That is
stated rather than hidden.

### A documentation hazard found on the way, and not fixed here

`examples/make_validation_plots.py` *generates* `examples/VALIDATION.md` and
several example READMEs, but several agents have hand-edited the generated files
instead of the generator. Running the generator therefore **deletes** their
paragraphs — it silently dropped the residual-probe sections from
`cylinder_drag_validation/README.md` and `sphere_drag_validation/README.md`, and
nine hand-added rows from `VALIDATION.md` (`bench_sedov_blast`,
`bench_stokes_first`, `bench_cfl_consistency`, `bench_verification`, and the
`sphere_drag_validation` moved-number note). Those deletions were reverted and
`VALIDATION.md` was edited by hand instead, so this change loses nobody's work.
The same hazard was found and fixed inside `bench_blast_waves/sweep.py`, where
the positivity-harvest paragraph is now in the template. The general problem is a
follow-up: either the generator owns those files or it does not, and right now it
half-owns them, which is the worst of both.

## Cross-host

The NEW tree was built and its **whole workspace test suite** run in release on
`mini-1` (Apple M6, aarch64, Darwin, via `~/projects/fleet/bin/mac-run`):

```
cargo test --release --workspace -- --nocapture
...
test result: ok. 30 passed; 0 failed   (cfd_solver lib, incl. time_target::tests)
test result: ok. 13 passed; 0 failed   (cfd_output lib, incl. bench::tests)
test result: ok.  3 passed; 0 failed   (tests/time_target_landing.rs)
test result: ok.  1 passed; 0 failed   (tests/sod_exact_convergence.rs)
test result: ok.  1 passed; 0 failed   (tests/isentropic_vortex_convergence.rs)
test result: ok.  1 passed; 0 failed   (tests/isentropic_vortex_muscl_convergence.rs)
test result: ok.  1 passed; 0 failed   (tests/poiseuille_channel_validation.rs)
... 42 test binaries, every one `ok`, 0 failed anywhere
[mac-run] exit=0 host=mini-1 wall=20s
MAC_TESTSUITE3_RC=0
```

The two unit tests that failed on the **first** such run are worth recording
rather than quietly fixing: `clamps_only_the_landing_step` and
`snapshot_times_are_sorted_filtered_and_landed_on_in_order` asserted
`clamp_dt(0.9, 0.3) == 0.1` and `== 0.05` with `assert_eq!` on `f64`. The clamp
returns `target - t` *as computed in floating point*, and `1.0 - 0.9` is
`0.09999999999999998`. The *tests* were wrong, not the clamp; they now assert
that expression and that `t + dt` lands inside the tolerance. The commit that
first added them had never been run, which is why this leg exists.

The **final tree** — after the two unit-test fixes, the two documented clippy
allows and the `dkt_sedimentation` change — was built and tested once more, on
`mini-2`:

```
cargo build --release --workspace --bins --tests && cargo test --release --workspace -- --nocapture
...
42 test binaries, every one `test result: ok`, 0 FAILED anywhere
[mac-run] exit=0 host=mini-2 wall=25s
MAC_FINAL_RC=0
```

The OLD numbers measured on `elizabeth-hpc` for the side-by-side reproduce the
`measured` rows already committed in `validation/manifest.toml` **to every
printed digit** (`5.029291e-3 / 2.774181e-3 / 1.467073e-3`, fitted `0.889`;
`1.733831e-2 / 1.070826e-2 / 6.782218e-3`; `0.791`, `3.035e-14`) — which is the
check that `elizabeth-hpc` is a valid host for the comparison in the first
place, since those rows were produced elsewhere.

## What this does not cover

* `examples/bench_riemann_suite` is **not on `main`** (it lives on
  `origin/auto/cfd-efvm-riemann-strong-shock-suite` and
  `origin/auto/cfd-efvm-riemann-suite-retry2`). It is the file both clusters were
  harvested *from*, and switching it over is a follow-up for whoever lands it;
  there is nothing in this repository for that part of the migration to apply
  to.
* The three heavy `bench_blast_waves` reference levels (N = 3200/6400/12800,
  ~1200 s each) were run on the **new** side only. They exercise the identical
  code path as the twelve cheap cases, whose CSVs are byte-identical, so running
  them twice would have cost ~45 min of Mac time to re-confirm a result already
  established 24 files over.
* No MPI leg. `TimeTarget`'s clamp runs after the MPI `dt` min-reduce and
  therefore applies the same truncation on every rank, but that is an argument
  from the system's schedule position, not a measurement. Recorded as a
  follow-up.

## After the merge with `origin/main` @ 7666d5a

`main` moved a long way during this verification: `bench_riemann_suite`,
`bench_billig_standoff`, `bench_prandtl_meyer`, `cfd_steady`, the `.cfdmovie`
recorder, and a per-bench registry that now generates `examples/VALIDATION.md`.
Everything above was re-run on the merged tree, with every exit code captured
directly:

```
RC build                                 = 0
RC test_sod_exact_convergence            = 0
RC test_isentropic_vortex_convergence    = 0
RC test_isentropic_vortex_muscl_convergence = 0
RC bin_isentropic_vortex                 = 0
RC bin_periodic_advected_pulse           = 0
RC test_time_target_landing              = 0
RC test_time_target_unit                 = 0     <- was 101 before the fix
RC test_bench_unit                       = 0
```

Every gate's printed numbers are **identical to the pre-merge run**, line for
line — the Sod ladder, both vortex ladders, the vortex binary and the pulse
binary. The only textual difference anywhere is one cargo progress line
(`has been running for over 60 seconds`) that appeared in one run and not the
other. The merge brought in no change that reaches these gates.

The merged tree also builds and passes the whole workspace test suite in release
on `mini-2`:

```
cargo build --release --workspace --bins --tests && cargo test --release --workspace -- --nocapture
48 test binaries, every one `test result: ok`, 0 failed anywhere
[mac-run] exit=0 host=mini-2 wall=27s
MAC_MERGED_RC=0
```

### Two things the merge changed about *where* numbers live

`examples/VALIDATION.md` is generated now, from one `bench.toml` per example plus
`validation/rows/*.toml` for the gates that have no example directory. The five
moved `measured` rows therefore moved out of `VALIDATION.md` and into the
fragments that own them, each carrying its previous value and its cause.

`tools/registry.py index` **cannot be run on this tree**, and that is not this
branch's doing:

```
FATAL: examples/bench_prandtl_meyer/ is a benchmark with no bench.toml
registry fragment, so the index would not know it exists
```

It reproduces on a pristine `git archive` of `origin/main`, so
`bench_prandtl_meyer` landed without its fragment and the index generator — which
`main` gates in CI — is blocked on `main` today. The six rows in `VALIDATION.md`
were therefore written by hand to be byte-for-byte what the generator would emit
from the fragments. Adding the missing fragment and re-running the generator, so
that claim stops needing to be made by hand, is a follow-up.

### The documentation hazard, revisited

The paragraph above about `make_validation_plots.py` deleting other agents'
hand-edits is now **historical**: `main` found the same hazard independently and
fixed it properly, by deleting `write_index()` and generating the index from the
per-bench fragments instead. `main`'s fix supersedes the workaround used here
(revert the deletions, hand-edit instead), and the merge takes `main`'s side. The
equivalent fix inside `bench_blast_waves/sweep.py` — the positivity paragraph
moved into the template — stands, because that README is still generated by that
script.

## Scope not taken

`examples/bench_riemann_suite` is on `main` as of this merge, and is **not**
migrated. It is the file both clusters were harvested *from*, and it is not in
this goal's switch list (`sod_exact_convergence`, `isentropic_vortex`,
`periodic_advected_pulse`, `dkt_sedimentation`, `bench_blast_waves`). It now
carries its own `StopReason`, wall-clock cap, JSON writer and STATUS convention
alongside the crate's, which is duplication worth removing — but doing it
honestly means matching `bench::json_arr`'s formatting against the committed
`results.json` digit for digit and re-running the whole suite matrix to prove
nothing moved. That does not fit in what is left of this goal. Half-migrated and
unverified would be worse than untouched, so it is left alone and written up as a
follow-up with the work named.
