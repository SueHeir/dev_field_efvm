# Two Interacting Blast Waves (Woodward & Colella 1984)

**Status:** VALIDATION — gated against an independent reference
**Evidence tier:** cross-code + published simulation
**Result:** PASS — every declared band held

**Headline:** the first-order HLLC path lands on W&C's own first-order Godunov
errors to within 2.5% at all three grids they published (0.99x, 0.99x, 0.98x),
and at N = 1600 the two shocks sit within 0.0001 and 0.0028 of their published
positions. Two codes written 42 years apart, compared in the error norm the
paper itself defined. The MUSCL path is 1.3–1.5x worse than theirs, which is
what a conserved-variable minmod reconstruction should be against a
characteristic-variable MUSCL with two Riemann solves per update.

![density profile](plots/profile.png)

Density at t = 0.038 on the coarsest and the finest ladder level, against the
converged profile published as Fig. 2h of Woodward & Colella (1984), digitized
from the paper. Dotted verticals are the three gated wave positions.

## The problem, as published

Woodward, P. and Colella, P., *The numerical simulation of two-dimensional fluid
flow with strong shocks*, J. Comput. Phys. **54** (1984) 115–173,
DOI [10.1016/0021-9991(84)90142-6](https://doi.org/10.1016/0021-9991(84)90142-6).

Section IVa, p. 125, in full: *"The initial condition consists of three constant
states of a gamma-law gas, with γ = 1.4, which is at rest between reflecting
walls separated by a distance of unity. The density is everywhere unity, while
in the leftmost tenth of the volume the pressure is 1000, in the rightmost tenth
it is 100, and in between it is 0.01."*

So: domain [0, 1], γ = 1.4, ρ ≡ 1, u ≡ 0, p = 1000 (x < 0.1) / 0.01 / 100
(x > 0.9), **reflecting walls at both ends**, output at the paper's eight
published times 0.010, 0.016, 0.026, 0.028, 0.030, 0.032, 0.034, 0.038, of which
t = 0.038 is the reference: p. 129, *"In Fig. 2h the flow is shown at time 0.038.
This is the time at which all our test runs in Section VIa are displayed."*

None of this was taken from the fleet's `benchmarks.csv`, whose row V07 names the
paper and the reference time and nothing else.

The reflecting wall here is `field_efvm_boundary::SlipWall` on axis 0: the ghost cell
mirrors the wall-normal momentum and copies density and total energy.
`field_efvm_solver::muscl_flux_system` deliberately drops to first order on physical
boundary faces, so the wall mass flux stays identically zero and a closed box
conserves mass exactly; the reconstruction is full second order everywhere else.

## What is gated

Five things, all declared in [`config.toml`](config.toml) **before the sweep ran**
(commit `bench_blast_waves: declare the problem and the bands before running
anything`) and none of them fitted afterwards.

1. **Wave positions at t = 0.038**, from the density field by a stated detection
   rule, against the same rule applied to the digitized published figure.
2. **Peak density and its location**, against the published converged peak.
3. **L1 density error of a four-level ladder** against a self-generated
   converged fine reference, in W&C's own error norm, cross-checked against the
   published errors of their Godunov and MUSCL runs (Table I, p. 143).
4. **Convergence of that reference itself.**
5. **Positivity** — reported as a FAIL with the offending state, never relaxed.

Three schemes run the same matrix so limiter and flux sensitivity are both
visible: first-order HLLC, MUSCL (minmod) + HLLC + SSP-RK3, and first-order
Rusanov. Rusanov is run at the *same* order and Courant number as the
first-order HLLC path, so the difference between them is the flux and nothing
else. Courant number 0.4 throughout (W&C used 0.8; see Weaknesses).

### 1 & 2 — positions and peak

Measured at N = 1600, tolerance ±0.01 on position.

| discontinuity | published (Fig. 2h) | `hllc1` | `muscl_rk3` | `rusanov1` |
|---|---|---|---|---|
| contact_from_x0.1 | 0.5949 | not resolved | 0.5963 | not resolved |
| shock_from_x0.9 | 0.6476 | **0.6477** | **0.6468** | **0.6493** |
| contact_from_collision | 0.7638 | not resolved | **0.7642** | not resolved |
| contact_from_x0.9 | 0.7938 | 0.7991 | 0.7980 | 0.8010 |
| shock_from_x0.1 | 0.8655 | **0.8654** | **0.8662** | **0.8627** |

The five features and their left-to-right identity are the paper's own (p. 146):
the contact that originally formed at x = 0.1, the shock that originally formed
at x = 0.9, the contact created when the two shocks collided, the contact that
originally formed at x = 0.9, and the shock that originally formed at x = 0.1.
Every entry above is the nearest detected discontinuity of the right jump sign;
**bold** entries are the ones actually gated. `muscl_rk3` must reproduce all five
in order with the right signs and put the two shocks *and the collision contact*
in band. The first-order schemes are gated on the two shocks only — W&C p. 144,
of their own first-order run: *"Godunov's scheme gives unacceptable smearing of
the three contact discontinuities while the shocks are only two zones wide."*
Requiring more of a first-order scheme than the source says it can do would be a
wrong band, not a strict one; see the commit `bench_blast_waves: correct two
bands that were specified against the wrong thing`.

Published peak: ρ = 6.411 at x = 0.7782, on a flat spike spanning
x ∈ [0.7703, 0.7903].

![peak and positions](plots/peak_and_positions.png)

### 3 — the ladder, against Table I

W&C's error definition (p. 142), reused verbatim:
ε = N⁻¹ Σᵢ |ρᵢ − ρᵢ^ref|, with ρᵢ^ref the fine reference conservatively
block-averaged onto the coarse grid.

| scheme | N | ε | W&C Table I | ρ_max | x(ρ_max) | features found | steps |
|---|---|---|---|---|---|---|---|
| `hllc1` | 200 | 3.2731e-01 | 0.33 (0.99x) | 4.839 | 0.7425 | 2 | 726 |
| `hllc1` | 400 | 2.7112e-01 | 0.274 (0.99x) | 4.816 | 0.7562 | 2 | 1489 |
| `hllc1` | 800 | 2.0957e-01 | 0.215 (0.97x) | 4.866 | 0.7644 | 3 | 3037 |
| `hllc1` | 1600 | 1.5329e-01 | — | 5.207 | 0.7759 | 3 | 6170 |
| `muscl_rk3` | 200 | 2.1512e-01 | 0.162 (1.33x) | 5.093 | 0.7575 | 3 | 755 |
| `muscl_rk3` | 400 | 1.4229e-01 | 0.0996 (1.43x) | 5.053 | 0.6512 | 3 | 1539 |
| `muscl_rk3` | 800 | 8.4019e-02 | 0.0553 (1.52x) | 5.819 | 0.7794 | 4 | 3124 |
| `muscl_rk3` | 1600 | 4.6928e-02 | — | 6.266 | 0.7784 | 5 | 6310 |
| `rusanov1` | 200 | 3.8261e-01 | 0.33 (1.16x) | 4.681 | 0.7425 | 0 | 672 |
| `rusanov1` | 400 | 3.3922e-01 | 0.274 (1.24x) | 4.731 | 0.7488 | 2 | 1407 |
| `rusanov1` | 800 | 2.7827e-01 | 0.215 (1.29x) | 4.732 | 0.7556 | 2 | 2917 |
| `rusanov1` | 1600 | 2.1724e-01 | — | 4.801 | 0.7659 | 3 | 5998 |

Fitted orders over the ladder: `hllc1` 0.365; `muscl_rk3` 0.735; `rusanov1` 0.274. For comparison, the same least-squares
fit over W&C's own Table I rows (200…1200 zones) gives 0.33 for their Godunov
and 0.78 for their MUSCL — this problem converges far more slowly than the
formal order of any of these schemes, which is the paper's central point
(p. 146: *"only the error of the PPM scheme converges to zero as fast as Δx"*).

![error ladder](plots/ladder.png)

Flux sensitivity, same order and Courant number, Rusanov relative to HLLC:
N=200: 1.169x; N=400: 1.251x; N=800: 1.328x; N=1600: 1.417x.

### 4 — the reference's own convergence

The reference is `muscl_rk3` at N = 12800; its convergence is demonstrated
with the ladder N = [3200, 6400, 12800], all projected onto the coarsest gate grid:
|ρ_3200 − ρ_12800| = 2.0445e-02, |ρ_6400 − ρ_12800| = 7.6355e-03, a ratio of
0.373. The Richardson estimate of the reference's own residual error is
1.1493e-02, which is 24.5% of the smallest error the ladder
reports (4.6928e-02).

![evolution](plots/evolution.png)

The reference run at the paper's eight published output times, for structural
comparison with its Fig. 2a–2h. The paper narrates three of these peaks in
words, and they are reproduced:

| t | ρ_max (reference run) | x | what the paper says |
|---|---|---|---|
| 0.01 | 5.999 | 0.3324 | strong-shock limit (gamma+1)/(gamma-1) = 6 |
| 0.016 | 5.992 | 0.7964 | strong-shock limit 6 |
| 0.026 | 5.992 | 0.7250 | strong-shock limit 6 |
| 0.028 | 28.031 | 0.6945 | p. 128: "does not reach the limiting value of 36" |
| 0.03 | 24.129 | 0.7072 | p. 128: "brought the peak density down to about 24" |
| 0.032 | 16.539 | 0.7130 |  |
| 0.034 | 8.972 | 0.7276 |  |
| 0.038 | 6.440 | 0.7769 | digitized Fig. 2h gives 6.411 at 0.7782 |

These are **reported, not gated**. They are not in `config.toml`, and adding a
band for them now, after seeing the numbers, would be fitting rather than
testing. They are here because they are an unusually direct structural check:
the peak at t = 0.028 is the collision spike, and W&C say in prose that it falls
short of the 36 that two equal reflected shocks would give and has decayed to
about 24 by t = 0.030.

### 5 — positivity

no cell in any case lost positive density or pressure at any step.

The tripwire is `field_efvm_solver::positivity` — `PositivityTripwirePlugin`, scanning
every interior cell in the `Output` phase of every **completed** step (not of
every RK substage: the Shu–Osher stages are convex combinations that are allowed
to be individually ugly, and scanning them would report violations the scheme
never committed to). It was harvested out of this file, unchanged: the same
`!(x > 0.0)` predicate — chosen over `x <= 0.0` because `NaN <= 0.0` is false
and `NaN` is the common failure — the same first-violation-wins rule, the same
`min rho` / `min p` tracking that continues past the trip, and the same verbatim
record (step, t, cell, x, rho, p, u) written into each case's `.toml`. The scan
asserts nothing; this benchmark decides that a violation is a FAIL, and the
per-case numbers below are unchanged by the move.

### 6 — the record itself

All 15 cases stopped with `stop_reason = "reached_t_out"`, and every case landed on its requested output times to
`snapshot_landing_err` = 0 — exactly, not within a tolerance.

Those two keys in each case `.toml` are the gate's answer to the question "did
this case finish, or did it merely stop?". The time loop carries a hard
wall-clock cap (`[run].wall_cap_seconds`, 5400 s) checked **before**
every step, so the cap bounds the loop rather than describing it, and a case that
spends it records `stop_reason = "wall_clock_cap"` and is reported WITHHELD
instead of being silently averaged into the ladder — gate check 3 refuses to
score any case whose `stop_reason` is not `reached_t_out`. Every output file goes
out through a temp name and a `rename`, so this gate and a concurrent `sweep.py`
can never read a half-written case. Both come from `field_efvm_output::bench`
([`crates/field_efvm_output/src/bench.rs`](../../crates/field_efvm_output/src/bench.rs)),
harvested out of this benchmark and `bench_riemann_suite`.

The exact-time landing is `field_efvm_solver::TimeTarget` + `field_efvm_output::SnapshotPlugin`,
also harvested from here. The arithmetic is unchanged — this file still computes
its own 1-D CFL `dt` (deliberately **not** the solver's structured CFL, which
sums `(|u|+a)/dx` over all three axes and on this one-cell-thick tube would cut
`dt` by about 3x) and injects it as `fixed_dt`; `TimeTarget` then applies the
same `min(dt, next_target - t)` this loop used to apply inline. The twelve cheap
ladder cases were run before and after the move and all 24 case and snapshot CSVs
are byte-identical, so nothing in the numbers above moved with it; see
[`docs/migrations/verification-time-target-2026-12-05.md`](../../docs/migrations/verification-time-target-2026-12-05.md).

## Weaknesses, stated plainly

- **The wave positions are read off a printed figure.** The paper publishes this
  profile only as Fig. 2h; Table I publishes errors, not coordinates. The
  digitization ([`reference/digitize_fig2h.py`](reference/digitize_fig2h.py))
  calibrates on the plot's own tick marks and is reproducible, but the plotted
  line is about 0.1 thick in ρ and one pixel is 0.00087 in x, so the published
  positions are good to roughly ±0.002 and no better. The ±0.010 band is five
  times that for exactly this reason, which also means it is a loose test.
- **The L1 reference is self-generated.** W&C measured against a 3096-zone
  PPMLR run with front tracking and 8× local refinement; this benchmark has no
  PPM and no tracking, so its reference is its own best scheme on a very fine
  uniform grid. Section 4 bounds how much that contaminates the ladder, but a
  bound computed from the same solver is not the same as an independent one. The
  cross-check against Table I is what keeps this honest, and it only applies at
  the three grids W&C also ran (200, 400, 800).
- **The reference is the same scheme as one of the ladder entries**, so
  `muscl_rk3`'s errors are measured against a refinement of itself and the other
  two schemes' are not. Whatever systematic error survives to N = 12800 is
  therefore subtracted more effectively from `muscl_rk3` than from `hllc1` or
  `rusanov1`, which biases the measured MUSCL error low. W&C had the same
  structural problem and solved it by using a *different and better* scheme
  (PPMLR with front tracking) for the reference; this repo has no such scheme,
  so the bias is stated rather than removed. It is one more reason the Table I
  cross-check, not the ladder, is the load-bearing comparison.
- **Peak density at the shock collision is strongly resolution-dependent** and
  is the number to distrust first. The spike is about 0.02 wide; at N = 200 that
  is four cells. First-order schemes are given no absolute peak band here
  because inventing one would be inventing a number — they are gated only on
  not overshooting the converged peak and on the finest grid being no worse
  than the coarsest. Even the second-order scheme at N = 1600 recovers only
  97.7% of the published peak, and at N = 400 its argmax was not on the spike
  at all (x = 0.651, in the post-shock maximum) — read the first-order peak
  columns in the table above as "how much of the spike survived", not as a
  measurement of the spike.
- **Courant number 0.4, not W&C's 0.8.** A single declared Courant number
  across the matrix is what makes the flux/limiter comparison controlled, and
  the positivity gate exists to report a failure truthfully rather than to court
  one. The published errors were produced at 0.8, so the cross-code ratios carry
  that difference inside them.
- **Our MUSCL is not their MUSCL.** Theirs reconstructs characteristic variables
  and takes two Riemann solutions per zone update (their ref. [8]); this one is
  minmod-limited reconstruction of *conserved* variables with one HLLC solve and
  SSP-RK3 in time. The band is one-sidedly generous upward for that reason.
- **Two bands were corrected after they were first committed**, before the
  declared matrix ran, because they were specified against the wrong thing: the
  feature gate demanded contact resolution the paper itself says a first-order
  scheme will not deliver, and the peak gate demanded monotone peak capture,
  for which there is no source. Both corrections are argued from the paper, not
  from a measured number, and the commit `bench_blast_waves: correct two bands
  that were specified against the wrong thing` is the record. Nothing else was
  touched; a reviewer who thinks the corrections are self-serving can read that
  commit and `git diff d5908e2..98b5c39` and decide.
- One dimension, serial, uniform structured mesh. Nothing here exercises AMR,
  MPI, the p4est forest, or the viscous terms.
- The implementation and this harness were produced with AI assistance. The
  published-figure comparison, the Table I cross-check and the independent
  Python recomputation in `sweep.py` are the available checks, not a claim of
  broad solver verification.

## Reproducing

```bash
python3 examples/bench_blast_waves/sweep.py            # run the matrix, gate, replot
python3 examples/bench_blast_waves/sweep.py --mac      # ... on the Mac minis
cargo run --release -p dev_field_efvm --example blast_waves -- \
    examples/bench_blast_waves/config.toml --gate      # gate alone, from out/
```

Wall times, for the record: 4742 s of CPU across 15 independent cases. The N = 12800 reference run alone is
3228 s; the twelve ladder cases together are 76 s. The
numbers committed with this README were produced on `linux-x86_64` (release,
solver `43f9dd18`, 2026-12-31), three cases at a time beside other jobs, so the
wall times are not a speed measurement.

**What changed on 2026-12-31.** Second-order slopes are now limited so that face
states stay positive, and the limit acts here on about one cell at a time. The
seven `muscl_rk3` cases were run again for that reason. Every band still holds:

| | 2026-12-05 | 2026-12-31 |
|---|---|---|
| L1 error, `muscl_rk3`, N = 200 / 800 / 1600 | 2.1509e-01 / 8.4018e-02 / 4.6926e-02 | 2.1512e-01 / 8.4019e-02 / 4.6928e-02 |
| peak position of the reference, t = 0.016 | 0.7940 | 0.7964 |
| peak position of the reference, t = 0.026 | 0.7258 | 0.7250 |

The eight first-order cases were run again only to complete the set. They have no
slopes; their errors move in the sixth digit, because the reference moved. The
movie is still of 2026-12-05.

`sweep.py` reloads every case CSV and recomputes the errors, orders, positions
and peaks in its own Python implementation of the detection rule; it refuses to
write this README if those disagree with the Rust gate. The published reference
files under `reference/` are regenerated from the paper's PDF by
`digitize_fig2h.py`; the PDF itself is not committed.

Membership, references and bands for the whole set are declared in
[`validation/manifest.toml`](../../validation/manifest.toml);
[`examples/VALIDATION.md`](../VALIDATION.md) is the index. This README is
generated by `sweep.py` — edit the script, not the file.

<details><summary>Full gate output</summary>

```
=== Woodward & Colella (1984) interacting blast waves — t = 0.038 ===
reference: J. Comput. Phys. 54 (1984) 115-173, Sec. IVa/VIa, Fig. 2h + Table I

--- Positivity (rho > 0 and p > 0 in every cell after every step) ---
  [PASS] hllc1 N=200: min rho 1.627541e-1, min p 1.000000e-2 over 726 steps
  [PASS] hllc1 N=400: min rho 1.594446e-1, min p 1.000000e-2 over 1489 steps
  [PASS] hllc1 N=800: min rho 1.558339e-1, min p 1.000000e-2 over 3037 steps
  [PASS] hllc1 N=1600: min rho 1.529093e-1, min p 1.000000e-2 over 6170 steps
  [PASS] muscl_rk3 N=200: min rho 1.565277e-1, min p 1.000000e-2 over 755 steps
  [PASS] muscl_rk3 N=400: min rho 1.522120e-1, min p 1.000000e-2 over 1539 steps
  [PASS] muscl_rk3 N=800: min rho 1.494820e-1, min p 1.000000e-2 over 3124 steps
  [PASS] muscl_rk3 N=1600: min rho 1.478410e-1, min p 1.000000e-2 over 6310 steps
  [PASS] muscl_rk3 N=3200: min rho 1.468447e-1, min p 1.000000e-2 over 12706 steps
  [PASS] muscl_rk3 N=6400: min rho 1.462398e-1, min p 1.000000e-2 over 25525 steps
  [PASS] muscl_rk3 N=12800: min rho 1.458758e-1, min p 1.000000e-2 over 51207 steps
  [PASS] rusanov1 N=200: min rho 1.638552e-1, min p 1.000000e-2 over 672 steps
  [PASS] rusanov1 N=400: min rho 1.626615e-1, min p 1.000000e-2 over 1407 steps
  [PASS] rusanov1 N=800: min rho 1.598327e-1, min p 1.000000e-2 over 2917 steps
  [PASS] rusanov1 N=1600: min rho 1.563355e-1, min p 1.000000e-2 over 5998 steps
  [PASS] hllc1 N=200: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] hllc1 N=400: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] hllc1 N=800: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] hllc1 N=1600: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] muscl_rk3 N=200: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] muscl_rk3 N=400: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] muscl_rk3 N=800: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] muscl_rk3 N=1600: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] muscl_rk3 N=3200: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] muscl_rk3 N=6400: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] muscl_rk3 N=12800: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] rusanov1 N=200: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] rusanov1 N=400: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] rusanov1 N=800: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] rusanov1 N=1600: landed on t = 3.79999999999999991e-2 (target 0.038)
  [PASS] hllc1 N=200: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] hllc1 N=400: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] hllc1 N=800: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] hllc1 N=1600: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] muscl_rk3 N=200: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] muscl_rk3 N=400: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] muscl_rk3 N=800: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] muscl_rk3 N=1600: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] muscl_rk3 N=3200: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] muscl_rk3 N=6400: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] muscl_rk3 N=12800: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] rusanov1 N=200: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] rusanov1 N=400: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] rusanov1 N=800: stop_reason = reached_t_out (must be reached_t_out)
  [PASS] rusanov1 N=1600: stop_reason = reached_t_out (must be reached_t_out)

--- Reference convergence (muscl_rk3 at N = [3200, 6400, 12800] -> 12800) ---
  [ -- ] |rho_3200 - rho_12800| projected on N=200: 2.044524e-2
  [ -- ] |rho_6400 - rho_12800| projected on N=200: 7.635453e-3
  [PASS] successive difference shrinks: d2/d1 = 0.3735 <= 0.6

--- L1 density error, eps = (1/N) sum |rho_i - rho_i^ref| ---
      scheme       N           eps   W&C Table I     ratio
       hllc1     200    3.27307e-1        0.3300     0.992
       hllc1     400    2.71123e-1        0.2740     0.990
       hllc1     800    2.09573e-1        0.2150     0.975
       hllc1    1600    1.53287e-1             -         -
   muscl_rk3     200    2.15118e-1        0.1620     1.328
   muscl_rk3     400    1.42294e-1        0.0996     1.429
   muscl_rk3     800    8.40190e-2        0.0553     1.519
   muscl_rk3    1600    4.69282e-2             -         -
    rusanov1     200    3.82609e-1        0.3300     1.159
    rusanov1     400    3.39221e-1        0.2740     1.238
    rusanov1     800    2.78272e-1        0.2150     1.294
    rusanov1    1600    2.17240e-1             -         -

  [PASS] hllc1: eps decreases monotonically with N ([0.327, 0.271, 0.210, 0.153])
  [PASS] hllc1: fitted order 0.365 in [0.2, 0.7]
  [PASS] hllc1 N=200: eps/eps_Godunov = 0.992 in [0.6, 1.6]
  [PASS] hllc1 N=400: eps/eps_Godunov = 0.990 in [0.6, 1.6]
  [PASS] hllc1 N=800: eps/eps_Godunov = 0.975 in [0.6, 1.6]
  [PASS] muscl_rk3: eps decreases monotonically with N ([0.215, 0.142, 0.084, 0.047])
  [PASS] muscl_rk3: fitted order 0.735 in [0.55, 1.1]
  [PASS] muscl_rk3 N=200: eps/eps_MUSCL = 1.328 in [0.5, 2.5]
  [PASS] muscl_rk3 N=400: eps/eps_MUSCL = 1.429 in [0.5, 2.5]
  [PASS] muscl_rk3 N=800: eps/eps_MUSCL = 1.519 in [0.5, 2.5]
  [PASS] rusanov1: eps decreases monotonically with N ([0.383, 0.339, 0.278, 0.217])
  [PASS] rusanov1: fitted order 0.274 in [0.2, 0.7]
  [PASS] flux sensitivity: Rusanov eps > HLLC eps at every N ([0.3826, 0.3392, 0.2783, 0.2172] vs [0.3273, 0.2711, 0.2096, 0.1533])
  [PASS] reference residual 1.1493e-2 (Richardson, p = 0.735) <= 0.35 x finest ladder error 4.6928e-2

--- Discontinuity positions at t = 0.038 (detection rule in [detection]) ---
published (W&C Fig. 2h, digitized):
    contact_from_x0.1        x = 0.5949
    shock_from_x0.9          x = 0.6476
    contact_from_collision   x = 0.7638
    contact_from_x0.9        x = 0.7938
    shock_from_x0.1          x = 0.8655
  hllc1        N=200   2 features: [0.6502(1.49->3.78), 0.8580(1.02->0.29)]
  hllc1        N=400   2 features: [0.6489(1.61->4.11), 0.8620(0.91->0.29)]
  hllc1        N=800   3 features: [0.6483(1.73->4.52), 0.8018(3.92->1.69), 0.8643(0.90->0.30)]
  hllc1        N=1600  3 features: [0.6477(1.84->4.85), 0.7991(4.74->1.46), 0.8654(0.90->0.30)]
  muscl_rk3    N=200   3 features: [0.6484(1.72->4.59), 0.8082(3.79->1.25), 0.8677(0.86->0.30)]
  muscl_rk3    N=400   3 features: [0.6470(1.96->4.91), 0.8021(4.61->1.30), 0.8680(0.89->0.30)]
  muscl_rk3    N=800   4 features: [0.5984(0.73->1.69), 0.6466(2.07->5.14), 0.7990(5.56->1.05), 0.8669(0.90->0.31)]
  muscl_rk3    N=1600  5 features: [0.5963(0.49->1.84), 0.6468(2.12->5.20), 0.7642(3.47->6.20), 0.7980(6.10->0.87), 0.8662(0.90->0.31)]
  rusanov1     N=200   0 features: []
  rusanov1     N=400   2 features: [0.6517(1.68->3.52), 0.8523(1.13->0.30)]
  rusanov1     N=800   2 features: [0.6508(1.68->4.20), 0.8590(0.96->0.29)]
  rusanov1     N=1600  3 features: [0.6493(1.79->4.59), 0.8010(4.04->1.67), 0.8627(0.92->0.30)]
  [PASS] hllc1 N=1600: shock_from_x0.9 at x = 0.6477 vs published 0.6476 (|dx| = 0.0001 <= 0.01)
  [PASS] hllc1 N=1600: shock_from_x0.1 at x = 0.8654 vs published 0.8655 (|dx| = 0.0001 <= 0.01)
  [ -- ] hllc1 N=1600: contacts reported, not gated (W&C p. 144: a first-order scheme smears them)
  [PASS] muscl_rk3 N=1600: detected 5 discontinuities (expected 5)
  [PASS] muscl_rk3 N=1600: jump signs match the published ordering
  [PASS] muscl_rk3 N=1600: shock_from_x0.9 at x = 0.6468 vs published 0.6476 (|dx| = 0.0008 <= 0.01)
  [PASS] muscl_rk3 N=1600: contact_from_collision at x = 0.7642 vs published 0.7638 (|dx| = 0.0004 <= 0.01)
  [PASS] muscl_rk3 N=1600: shock_from_x0.1 at x = 0.8662 vs published 0.8655 (|dx| = 0.0007 <= 0.01)
  [PASS] rusanov1 N=1600: shock_from_x0.9 at x = 0.6493 vs published 0.6476 (|dx| = 0.0017 <= 0.01)
  [PASS] rusanov1 N=1600: shock_from_x0.1 at x = 0.8627 vs published 0.8655 (|dx| = 0.0028 <= 0.01)
  [ -- ] rusanov1 N=1600: contacts reported, not gated (W&C p. 144: a first-order scheme smears them)

--- Peak density at t = 0.038 ---
published: rho_max = 6.4112 at x = 0.7782 (spike plateau x in [0.7703, 0.7903])
  hllc1        N=200   rho_max = 4.8387 at x = 0.7425  (75.5% of published)
  hllc1        N=400   rho_max = 4.8159 at x = 0.7562  (75.1% of published)
  hllc1        N=800   rho_max = 4.8657 at x = 0.7644  (75.9% of published)
  hllc1        N=1600  rho_max = 5.2075 at x = 0.7759  (81.2% of published)
  muscl_rk3    N=200   rho_max = 5.0928 at x = 0.7575  (79.4% of published)
  muscl_rk3    N=400   rho_max = 5.0526 at x = 0.6512  (78.8% of published)
  muscl_rk3    N=800   rho_max = 5.8187 at x = 0.7794  (90.8% of published)
  muscl_rk3    N=1600  rho_max = 6.2658 at x = 0.7784  (97.7% of published)
  rusanov1     N=200   rho_max = 4.6807 at x = 0.7425  (73.0% of published)
  rusanov1     N=400   rho_max = 4.7306 at x = 0.7488  (73.8% of published)
  rusanov1     N=800   rho_max = 4.7317 at x = 0.7556  (73.8% of published)
  rusanov1     N=1600  rho_max = 4.8012 at x = 0.7659  (74.9% of published)
  [PASS] hllc1 N=200: rho_max 4.8387 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] hllc1 N=400: rho_max 4.8159 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] hllc1 N=800: rho_max 4.8657 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] hllc1 N=1600: rho_max 5.2075 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] hllc1: finest-grid rho_max 5.207 >= coarsest-grid 4.839 (sequence ["4.839", "4.816", "4.866", "5.207"])
  [ -- ] hllc1 N=1600: peak at x = 0.7759 (published spike [0.756, 0.804]); location not gated at first order
  [ -- ] hllc1: no absolute peak band for a first-order scheme — it captured 81.2% of the converged peak at N = 1600
  [PASS] muscl_rk3 N=200: rho_max 5.0928 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] muscl_rk3 N=400: rho_max 5.0526 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] muscl_rk3 N=800: rho_max 5.8187 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] muscl_rk3 N=1600: rho_max 6.2658 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] muscl_rk3: finest-grid rho_max 6.266 >= coarsest-grid 5.093 (sequence ["5.093", "5.053", "5.819", "6.266"])
  [PASS] muscl_rk3 N=1600: peak location x = 0.7784 in [0.756, 0.804]
  [PASS] muscl_rk3 N=1600: rho_max = 6.2658 in [5.45, 6.92]
  [PASS] rusanov1 N=200: rho_max 4.6807 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] rusanov1 N=400: rho_max 4.7306 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] rusanov1 N=800: rho_max 4.7317 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] rusanov1 N=1600: rho_max 4.8012 <= 6.9241 (no more than 8% over the converged peak)
  [PASS] rusanov1: finest-grid rho_max 4.801 >= coarsest-grid 4.681 (sequence ["4.681", "4.731", "4.732", "4.801"])
  [ -- ] rusanov1 N=1600: peak at x = 0.7659 (published spike [0.756, 0.804]); location not gated at first order
  [ -- ] rusanov1: no absolute peak band for a first-order scheme — it captured 74.9% of the converged peak at N = 1600

RESULT: PASS — every declared band held.
```

</details>
