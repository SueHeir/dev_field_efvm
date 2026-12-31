# The Toro Ch.4 Riemann Test Suite, Against the Exact Solution

**Status:** VALIDATION — gated against a closed-form analytic reference  
**Evidence tier:** Analytical (exact Riemann solution)  
**Result:** FAIL — 15 of 40 cases break the L1 band declared before the run, all of them on the first-order HLLC path. Every other declared band held: positivity, shock position, monotone refinement, wave containment, achieved time, and the whole MUSCL path. The band is **not** being widened; see [the diagnosis](#the-declared-l1-band-fails-and-it-is-not-being-widened).

**Run again 2026-12-31** (solver `43f9dd18`, `linux-x86_64`), because second-order slopes are now limited so that face states stay positive. **No verdict changed.** The limit matters in the near-vacuum test `toro2_123`: its `muscl_rk3` L1 errors at N = 100/200/400/800 fall from 2.520e-02/1.418e-02/7.425e-03/3.750e-03 to 2.173e-02/1.262e-02/6.832e-03/3.624e-03, and its lowest density rises from 6.0e-03 to 7.48e-03. The other 36 cases were run again only to complete the set: 32 give the same numbers, and in four (`sod` at N = 800, `toro3_strong_shock` at N = 200 to 800, all `muscl_rk3`) the limit acts briefly and moves the L1 error by at most 4e-05 of itself.

**Headline:** the first deliverable here is a *timing measurement*, not a matrix. One 1-D case — Sod, first-order HLLC, the coarsest grid — costs **0.007 s** (108 steps, 64.1 us/step, 0.641 us/cell-step on `linux-x86_64`). The whole declared matrix of 40 cases then costs **28.9 s** of CPU. A 1-D Riemann suite is not slow, so the two previous failures of this goal ("no STATUS line; timed out or crashed") were not the physics being expensive — see [Why this goal failed twice](#why-this-goal-failed-twice).

![density profiles](plots/profiles.png)

Density at the declared output time for every test, coarsest grid (points) and finest (line), against the exact Riemann solution (black). Dotted verticals are the exact wave positions.

## What one case costs

`riemann_suite --anchor` runs exactly one case end to end before the matrix is launched, and prints this:

```
host                : linux-x86_64 (x86_64/linux)
steps               : 108
wall clock          : 0.0069 s
per step            : 64.05 us
per cell-step       : 0.6405 us
stop_reason         : reached_t_out
```

Everything else is sized from that number. The per-case hard wall-clock cap is 300 s, which is 43365x the anchor and about two orders of magnitude above the most expensive case in the matrix, so it fires only on a real hang and never trims a legitimate run.

**Only the ORDER of these numbers should be read, not their digits.** This same anchor case — same binary, same host, same `N` — was measured three times while this file was being produced and came out at **0.0101 s, 0.0062 s and 0.0056 s** (93.6, 57.2 and 52.2 us/step). That near-2x spread is machine load: linux-x86_64 was carrying ~24 other fleet agents. The conclusion the goal needed is robust to it by three orders of magnitude — a 1-D case costs milliseconds and the matrix costs tens of seconds, against a 3 h budget — but no single digit here is a reproducible benchmark of the solver, and the wall-clock column below should be read the same way. The step counts, and every physics number in this file, are exactly reproducible; those are the numbers to diff between runs.

Measured cost of the full matrix, per case:

| test | scheme | N | steps | wall (s) | us/step | us/cell-step | host |
|---|---|---|---|---|---|---|---|
| `sod` | `hllc1` | 100 | 108 | 0.007 | 64.1 | 0.6406 | `linux-x86_64` |
| `sod` | `hllc1` | 200 | 217 | 0.028 | 129.9 | 0.6493 | `linux-x86_64` |
| `sod` | `hllc1` | 400 | 436 | 0.081 | 186.1 | 0.4651 | `linux-x86_64` |
| `sod` | `hllc1` | 800 | 875 | 0.457 | 522.2 | 0.6528 | `linux-x86_64` |
| `sod` | `muscl_rk3` | 100 | 108 | 0.036 | 337.5 | 3.3747 | `linux-x86_64` |
| `sod` | `muscl_rk3` | 200 | 217 | 0.138 | 636.3 | 3.1813 | `linux-x86_64` |
| `sod` | `muscl_rk3` | 400 | 437 | 0.546 | 1248.9 | 3.1223 | `linux-x86_64` |
| `sod` | `muscl_rk3` | 800 | 875 | 2.166 | 2475.0 | 3.0938 | `linux-x86_64` |
| `lax` | `hllc1` | 100 | 188 | 0.013 | 69.7 | 0.6973 | `linux-x86_64` |
| `lax` | `hllc1` | 200 | 377 | 0.054 | 143.3 | 0.7166 | `linux-x86_64` |
| `lax` | `hllc1` | 400 | 753 | 0.211 | 280.7 | 0.7018 | `linux-x86_64` |
| `lax` | `hllc1` | 800 | 1505 | 0.796 | 528.7 | 0.6608 | `linux-x86_64` |
| `lax` | `muscl_rk3` | 100 | 189 | 0.065 | 344.3 | 3.4433 | `linux-x86_64` |
| `lax` | `muscl_rk3` | 200 | 377 | 0.239 | 634.1 | 3.1703 | `linux-x86_64` |
| `lax` | `muscl_rk3` | 400 | 753 | 0.932 | 1237.6 | 3.0939 | `linux-x86_64` |
| `lax` | `muscl_rk3` | 800 | 1505 | 3.538 | 2350.8 | 2.9385 | `linux-x86_64` |
| `toro2_123` | `hllc1` | 100 | 104 | 0.007 | 69.9 | 0.6993 | `linux-x86_64` |
| `toro2_123` | `hllc1` | 200 | 207 | 0.027 | 130.2 | 0.6512 | `linux-x86_64` |
| `toro2_123` | `hllc1` | 400 | 413 | 0.124 | 299.2 | 0.7481 | `linux-x86_64` |
| `toro2_123` | `hllc1` | 800 | 825 | 0.495 | 600.4 | 0.7505 | `linux-x86_64` |
| `toro2_123` | `muscl_rk3` | 100 | 104 | 0.037 | 354.8 | 3.5478 | `linux-x86_64` |
| `toro2_123` | `muscl_rk3` | 200 | 207 | 0.151 | 729.6 | 3.6482 | `linux-x86_64` |
| `toro2_123` | `muscl_rk3` | 400 | 413 | 0.571 | 1383.7 | 3.4591 | `linux-x86_64` |
| `toro2_123` | `muscl_rk3` | 800 | 825 | 2.232 | 2705.8 | 3.3822 | `linux-x86_64` |
| `toro3_strong_shock` | `hllc1` | 100 | 159 | 0.011 | 68.4 | 0.6845 | `linux-x86_64` |
| `toro3_strong_shock` | `hllc1` | 200 | 320 | 0.045 | 140.5 | 0.7023 | `linux-x86_64` |
| `toro3_strong_shock` | `hllc1` | 400 | 641 | 0.173 | 270.3 | 0.6757 | `linux-x86_64` |
| `toro3_strong_shock` | `hllc1` | 800 | 1282 | 0.711 | 554.9 | 0.6937 | `linux-x86_64` |
| `toro3_strong_shock` | `muscl_rk3` | 100 | 160 | 0.055 | 343.5 | 3.4353 | `linux-x86_64` |
| `toro3_strong_shock` | `muscl_rk3` | 200 | 321 | 0.203 | 632.0 | 3.1601 | `linux-x86_64` |
| `toro3_strong_shock` | `muscl_rk3` | 400 | 642 | 0.850 | 1324.5 | 3.3113 | `linux-x86_64` |
| `toro3_strong_shock` | `muscl_rk3` | 800 | 1284 | 3.482 | 2711.6 | 3.3895 | `linux-x86_64` |
| `toro4_two_shock` | `hllc1` | 100 | 263 | 0.027 | 103.5 | 1.0346 | `linux-x86_64` |
| `toro4_two_shock` | `hllc1` | 200 | 525 | 0.066 | 126.3 | 0.6315 | `linux-x86_64` |
| `toro4_two_shock` | `hllc1` | 400 | 1049 | 0.241 | 230.1 | 0.5752 | `linux-x86_64` |
| `toro4_two_shock` | `hllc1` | 800 | 2098 | 1.134 | 540.7 | 0.6758 | `linux-x86_64` |
| `toro4_two_shock` | `muscl_rk3` | 100 | 263 | 0.080 | 302.4 | 3.0244 | `linux-x86_64` |
| `toro4_two_shock` | `muscl_rk3` | 200 | 525 | 0.346 | 659.2 | 3.2958 | `linux-x86_64` |
| `toro4_two_shock` | `muscl_rk3` | 400 | 1049 | 1.421 | 1354.7 | 3.3868 | `linux-x86_64` |
| `toro4_two_shock` | `muscl_rk3` | 800 | 2098 | 7.096 | 3382.3 | 4.2279 | `linux-x86_64` |

Total: **28.9 s** of CPU across 40 independent cases, on `linux-x86_64`.

## The problems, as declared

All on a 1-D uniform mesh with transmissive x-ends and gamma = 1.4, Courant number 0.4 throughout, one cell thick in y and z with slip walls there. Every number below is in [`config.toml`](config.toml), which was committed **before** the matrix ran.

| test | (rho,u,p) left | (rho,u,p) right | x0 | t_out | p* | u* | wave pattern |
|---|---|---|---|---|---|---|---|
| `sod` | (1.0, 0.0, 1.0) | (0.125, 0.0, 0.1) | 0.5 | 0.2 | 0.30313 | 0.927453 | left rarefaction, contact, right shock |
| `lax` | (0.445, 0.698, 3.528) | (0.5, 0.0, 0.571) | 0.5 | 0.16 | 2.4661 | 1.52872 | left rarefaction, contact, right shock |
| `toro2_123` | (1.0, -2.0, 0.4) | (1.0, 2.0, 0.4) | 0.5 | 0.15 | 0.00189387 | 0 | left rarefaction, contact, right rarefaction |
| `toro3_strong_shock` | (1.0, 0.0, 1000.0) | (1.0, 0.0, 0.01) | 0.5 | 0.012 | 460.894 | 19.5975 | left rarefaction, contact, right shock |
| `toro4_two_shock` | (5.99924, 19.5975, 460.894) | (5.99242, -6.19633, 46.095) | 0.4 | 0.035 | 1691.65 | 8.68977 | left shock, contact, right shock |

- **`sod`** — Sod (Toro Table 4.1 Test 1). Source: Sod1978; Toro2009 Table 4.1 Test 1.
  Output time: t = 0.2 with x0 = 0.5 is the universal Sod convention and is what Hermes-3's test page gives for its length-1 Sod case; also the time used by crates/field_efvm_solver/tests/sod_exact_convergence.rs (at that test's dimensional pressures).
- **`lax`** — Lax shock tube. Source: Lax1954; data as tabulated by Liska & Wendroff 2003 Table 4.
  Output time: UNVERIFIED IN THIS RUN. t = 0.16 at x0 = 0.5 is the value this benchmark declares; Liska & Wendroff's PDF (www-troja.fjfi.cvut.cz) refused the connection, so no source was read for it here. Treat the TIME as unconfirmed. The gate is unaffected: the exact solution is evaluated at the achieved time, and the wave-containment check below confirms every wave is inside the scored domain at it.
- **`toro2_123`** — 123 problem / double rarefaction (Toro Table 4.1 Test 2). Source: Toro2009 Table 4.1 Test 2; Einfeldt et al. 1991.
  Output time: CONTESTED. 0.15 is declared here; Mackey's table (citing Toro 1999 p.225) gives 0.14 and Hermes-3 (citing Walker 2012) gives 0.6 on a length-5 domain. All three are self-consistent problems; only comparability with a published figure is at stake, and this benchmark compares against the analytic solution at its own achieved time.
- **`toro3_strong_shock`** — Strong shock, p ratio 1e5 (Toro Table 4.1 Test 3). Source: Toro2009 Table 4.1 Test 3.
  Output time: 0.012 at x0 = 0.5 is confirmed by Mackey's shock-tube table citing Toro 1999 p.225. Hermes-3 gives 0.04 (no x0, different domain).
- **`toro4_two_shock`** — Two-shock collision (Toro Table 4.1 Test 4). Source: Toro2009 Table 4.1 Test 4.
  Output time: 0.035 at x0 = 0.4 is confirmed by Tiam Kapen & Tchuen 2014 (J. Comput. Methods Phys. 2014:827034), whose figure caption reads 'test 4 with x0 = 0.4 at t = 0.035'. Mackey gives 0.05 at x0 = 0.3; Hermes-3 gives 0.15. Contested, and declared here as the Kapen value.

### The exact solution is checked against the book's own printed digits

The exact solver is not merely asserted to be right. Where a secondary source quotes star-state digits *out of Toro's Table 4.1/4.3*, this suite reproduces them:

| test | Toro's published value | computed here | source of the digits |
|---|---|---|---|
| `sod` | p* = 0.30313 | 0.30313018 | digits quoted out of Toro Table 4.1/4.3 by hpc-maths/samurai-euler euler/init/sod.hpp |
| `sod` | u* = 0.92745 | 0.92745262 | digits quoted out of Toro Table 4.1/4.3 by hpc-maths/samurai-euler euler/init/sod.hpp |
| `toro2_123` | p* = 0.00189 | 0.00189387 | digit quoted out of Toro Table 4.1/4.3 by hpc-maths/samurai-euler euler/init/double_rarefaction.hpp |

That is the only direct contact this benchmark has with the primary source (see Weaknesses), and it is a check of the *reference*, which is what matters: if the exact solver were wrong, every band in the suite would be measuring the wrong thing.

### And `p*` is re-solved by a second, independent root-finder

The published digits above cover only three numbers on two of the five tests, so they cannot catch a transcription slip in the other three. `star_p_bisect` closes that gap: it transcribes Toro's pressure functions (eqs. 4.6-4.7) separately and finds the root by **bracketed bisection** instead of the Newton iteration `star_state` uses, sharing no code path and no initial guess with it. `sweep.py` refuses to write this README if the two disagree by more than a relative 1e-9.

| test | `p*` (Newton) | `p*` (bisection) | relative difference |
|---|---|---|---|
| `sod` | 0.3031301781 | 0.3031301781 | 1.83e-16 |
| `lax` | 2.466097919 | 2.466097919 | 0.00e+00 |
| `toro2_123` | 0.00189387342 | 0.00189387342 | 1.05e-13 |
| `toro3_strong_shock` | 460.8937875 | 460.8937875 | 1.23e-16 |
| `toro4_two_shock` | 1691.646955 | 1691.646955 | 1.34e-16 |

This is a check that the *same algorithm* was transcribed twice without error, not an independent derivation of the Riemann solution — see Weaknesses.

## What is gated, and why the bands are what they are

Five things, all in [`config.toml`](config.toml) before the sweep ran (commit `bench_riemann_suite: declare the suite, the matrix and the bands before running anything`), none fitted afterwards.

**1. L1 density error against the exact solution**, `eps = (1/|D|) sum_i |rho_i - <rho^exact>_i| dx`, with the exact value taken as a cell average by 64-point midpoint quadrature. Band:

```
  first order:  eps <= 0.3 * Dr * N^(-0.5)
  MUSCL:        eps <= 0.3 * Dr * N0^(-0.5) * (N/N0)^(-0.6667),  N0 = 100
```

`Dr` is the exact solution's own density range at `t_out` — a property of the *analytic* solution, so writing the band in units of it is not fitting to a numerical result. It is what lets one constant cover tests whose density scales differ by 25x. The constant 0.30 is **inherited, not invented**: `crates/field_efvm_solver/tests/sod_exact_convergence.rs` already gates Sod's first-order HLLC L1 error at `0.25 * N^(-1/2)` absolute, which at Sod's `Dr = 0.875` is `k = 0.286`. The exponent 1/2 is the contact-smearing rate: a Godunov-type scheme smears a linearly degenerate contact over O(sqrt(N)) cells of amplitude at most `Dr`. The MUSCL band starts *equal* to the first-order band at the coarsest grid — a minmod-limited second-order scheme is not guaranteed to beat first order where a 1:8 density jump spans a handful of cells — and then tightens at 2/3, the classical L1 rate of a second-order TVD scheme at a contact.

**2. Monotone refinement.** `eps` must fall at every doubling.

**3. Shock position** within 3 cells of the exact position, for every shock in the exact solution, by the jump-midpoint-crossing rule stated in `main.rs::locate_shock` and reimplemented independently in `sweep.py`. This is the sharp gate: L1 is fairly insensitive to a shock a couple of cells out of place, and the band shrinks as 1/N. The detector searches 20 cells either side, wide enough to *find* a badly placed shock and so to fail on it.

**4. Positivity** — `rho > 0`, `p > 0`, both finite, in every cell after every step of every case, reported as a FAIL naming the flux, test and resolution with the offending state quoted. Never relaxed, never traded for a wider L1 band.

**5. Wave containment** — the exact solution's waves must stay inside the scored domain, so the transmissive ends never touch the interior being scored. A violation is a bad test definition, not a solver failure.

Each case also carries a hard wall-clock cap and records a `stop_reason`. A case that does not reach `t_out` is reported WITHHELD with its partial record; it is never scored as if it had.

## Results

![L1 ladder](plots/l1_ladder.png)

| test | scheme | N | eps | band | eps/band | k measured | fitted order | shocks (cells off) |
|---|---|---|---|---|---|---|---|---|
| `sod` | `hllc1` | 100 | 1.3801e-02 | 2.6250e-02 | 0.526 | 0.1577 | 0.657 | Right 0.55 |
| `sod` | `hllc1` | 200 | 9.0474e-03 | 1.8562e-02 | 0.487 | 0.1462 | 0.657 | Right 0.60 |
| `sod` | `hllc1` | 400 | 5.6580e-03 | 1.3125e-02 | 0.431 | 0.1293 | 0.657 | Right 0.62 |
| `sod` | `hllc1` | 800 | 3.5344e-03 | 9.2808e-03 | 0.381 | 0.1142 | 0.657 | Right 0.62 |
| `sod` | `muscl_rk3` | 100 | 6.4517e-03 | 2.6250e-02 | 0.246 | 0.0737 | 0.829 | Right 0.35 |
| `sod` | `muscl_rk3` | 200 | 3.8026e-03 | 1.6536e-02 | 0.230 | 0.0615 | 0.829 | Right 0.32 |
| `sod` | `muscl_rk3` | 400 | 2.0976e-03 | 1.0417e-02 | 0.201 | 0.0479 | 0.829 | Right 0.33 |
| `sod` | `muscl_rk3` | 800 | 1.1588e-03 | 6.5625e-03 | 0.177 | 0.0375 | 0.829 | Right 0.35 |
| `lax` | `hllc1` | 100 | 4.2418e-02 | 2.8785e-02 | 1.474 | 0.4421 | 0.543 | Right 0.84 |
| `lax` | `hllc1` | 200 | 3.1187e-02 | 2.0354e-02 | 1.532 | 0.4597 | 0.543 | Right 0.85 |
| `lax` | `hllc1` | 400 | 2.0508e-02 | 1.4393e-02 | 1.425 | 0.4275 | 0.543 | Right 0.89 |
| `lax` | `hllc1` | 800 | 1.3902e-02 | 1.0177e-02 | 1.366 | 0.4098 | 0.543 | Right 0.86 |
| `lax` | `muscl_rk3` | 100 | 2.0729e-02 | 2.8785e-02 | 0.720 | 0.2160 | 0.684 | Right 0.41 |
| `lax` | `muscl_rk3` | 200 | 1.4550e-02 | 1.8134e-02 | 0.802 | 0.2145 | 0.684 | Right 0.46 |
| `lax` | `muscl_rk3` | 400 | 8.4671e-03 | 1.1424e-02 | 0.741 | 0.1765 | 0.684 | Right 0.40 |
| `lax` | `muscl_rk3` | 800 | 5.1080e-03 | 7.1964e-03 | 0.710 | 0.1506 | 0.684 | Right 0.46 |
| `toro2_123` | `hllc1` | 100 | 3.1944e-02 | 2.9344e-02 | 1.089 | 0.3266 | 0.548 | none in exact soln |
| `toro2_123` | `hllc1` | 200 | 2.1911e-02 | 2.0750e-02 | 1.056 | 0.3168 | 0.548 | none in exact soln |
| `toro2_123` | `hllc1` | 400 | 1.5243e-02 | 1.4672e-02 | 1.039 | 0.3117 | 0.548 | none in exact soln |
| `toro2_123` | `hllc1` | 800 | 1.0169e-02 | 1.0375e-02 | 0.980 | 0.2941 | 0.548 | none in exact soln |
| `toro2_123` | `muscl_rk3` | 100 | 2.1726e-02 | 2.9344e-02 | 0.740 | 0.2221 | 0.864 | none in exact soln |
| `toro2_123` | `muscl_rk3` | 200 | 1.2617e-02 | 1.8486e-02 | 0.682 | 0.1824 | 0.864 | none in exact soln |
| `toro2_123` | `muscl_rk3` | 400 | 6.8319e-03 | 1.1645e-02 | 0.587 | 0.1397 | 0.864 | none in exact soln |
| `toro2_123` | `muscl_rk3` | 800 | 3.6238e-03 | 7.3361e-03 | 0.494 | 0.1048 | 0.864 | none in exact soln |
| `toro3_strong_shock` | `hllc1` | 100 | 2.1853e-01 | 1.6273e-01 | 1.343 | 0.4029 | 0.479 | Right 0.89 |
| `toro3_strong_shock` | `hllc1` | 200 | 1.7422e-01 | 1.1506e-01 | 1.514 | 0.4542 | 0.479 | Right 1.61 |
| `toro3_strong_shock` | `hllc1` | 400 | 1.2157e-01 | 8.1363e-02 | 1.494 | 0.4482 | 0.479 | Right 1.95 |
| `toro3_strong_shock` | `hllc1` | 800 | 8.1536e-02 | 5.7532e-02 | 1.417 | 0.4252 | 0.479 | Right 2.07 |
| `toro3_strong_shock` | `muscl_rk3` | 100 | 1.4329e-01 | 1.6273e-01 | 0.881 | 0.2642 | 0.706 | Right 0.82 |
| `toro3_strong_shock` | `muscl_rk3` | 200 | 9.8693e-02 | 1.0251e-01 | 0.963 | 0.2573 | 0.706 | Right 0.98 |
| `toro3_strong_shock` | `muscl_rk3` | 400 | 5.6907e-02 | 6.4578e-02 | 0.881 | 0.2098 | 0.706 | Right 0.99 |
| `toro3_strong_shock` | `muscl_rk3` | 800 | 3.3710e-02 | 4.0681e-02 | 0.829 | 0.1758 | 0.706 | Right 1.01 |
| `toro4_two_shock` | `hllc1` | 100 | 8.4436e-01 | 7.5151e-01 | 1.124 | 0.3371 | 0.540 | Left 0.26; Right 0.77 |
| `toro4_two_shock` | `hllc1` | 200 | 5.8682e-01 | 5.3139e-01 | 1.104 | 0.3313 | 0.540 | Left 0.34; Right 0.81 |
| `toro4_two_shock` | `hllc1` | 400 | 3.9528e-01 | 3.7575e-01 | 1.052 | 0.3156 | 0.540 | Left 0.29; Right 0.77 |
| `toro4_two_shock` | `hllc1` | 800 | 2.7641e-01 | 2.6570e-01 | 1.040 | 0.3121 | 0.540 | Left 0.30; Right 0.81 |
| `toro4_two_shock` | `muscl_rk3` | 100 | 4.4492e-01 | 7.5151e-01 | 0.592 | 0.1776 | 0.670 | Left 0.21; Right 0.43 |
| `toro4_two_shock` | `muscl_rk3` | 200 | 2.8608e-01 | 4.7342e-01 | 0.604 | 0.1615 | 0.670 | Left 0.27; Right 0.43 |
| `toro4_two_shock` | `muscl_rk3` | 400 | 1.7084e-01 | 2.9824e-01 | 0.573 | 0.1364 | 0.670 | Left 0.18; Right 0.46 |
| `toro4_two_shock` | `muscl_rk3` | 800 | 1.1230e-01 | 1.8788e-01 | 0.598 | 0.1268 | 0.670 | Left 0.18; Right 0.48 |

`k measured` is `eps * sqrt(N) / Dr`, i.e. the band constant the case actually needed; compare it against the declared 0.30. The fitted order is **reported, not gated** — inventing a per-test order band after seeing these numbers would be fitting rather than testing.

### The declared L1 band FAILS, and it is not being widened

15 of 40 cases exceed the band declared before the run. Every one of them is on the **first-order HLLC** path:

| test | scheme | N | eps | declared band | over by | k measured |
|---|---|---|---|---|---|---|
| `lax` | `hllc1` | 100 | 4.2418e-02 | 2.8785e-02 | **1.47x** | 0.4421 |
| `lax` | `hllc1` | 200 | 3.1187e-02 | 2.0354e-02 | **1.53x** | 0.4597 |
| `lax` | `hllc1` | 400 | 2.0508e-02 | 1.4393e-02 | **1.42x** | 0.4275 |
| `lax` | `hllc1` | 800 | 1.3902e-02 | 1.0177e-02 | **1.37x** | 0.4098 |
| `toro2_123` | `hllc1` | 100 | 3.1944e-02 | 2.9344e-02 | **1.09x** | 0.3266 |
| `toro2_123` | `hllc1` | 200 | 2.1911e-02 | 2.0750e-02 | **1.06x** | 0.3168 |
| `toro2_123` | `hllc1` | 400 | 1.5243e-02 | 1.4672e-02 | **1.04x** | 0.3117 |
| `toro3_strong_shock` | `hllc1` | 100 | 2.1853e-01 | 1.6273e-01 | **1.34x** | 0.4029 |
| `toro3_strong_shock` | `hllc1` | 200 | 1.7422e-01 | 1.1506e-01 | **1.51x** | 0.4542 |
| `toro3_strong_shock` | `hllc1` | 400 | 1.2157e-01 | 8.1363e-02 | **1.49x** | 0.4482 |
| `toro3_strong_shock` | `hllc1` | 800 | 8.1536e-02 | 5.7532e-02 | **1.42x** | 0.4252 |
| `toro4_two_shock` | `hllc1` | 100 | 8.4436e-01 | 7.5151e-01 | **1.12x** | 0.3371 |
| `toro4_two_shock` | `hllc1` | 200 | 5.8682e-01 | 5.3139e-01 | **1.10x** | 0.3313 |
| `toro4_two_shock` | `hllc1` | 400 | 3.9528e-01 | 3.7575e-01 | **1.05x** | 0.3156 |
| `toro4_two_shock` | `hllc1` | 800 | 2.7641e-01 | 2.6570e-01 | **1.04x** | 0.3121 |

**The diagnosis, and why the band stays at 0.30.** The band was declared as one dimensionless constant `k = 0.30` in units of each test's own exact density range `Dr`, on the argument that normalising by `Dr` lets the constant already committed for Sod transfer to the rest of the suite. The measurement falsifies that argument: the first-order path's measured `k` spans 0.11 to 0.46 across these five tests — a factor of 4.0 — so no single constant in `Dr` units covers them. The reason is structural: the L1 error is the sum over each smeared feature of *that feature's own jump amplitude* times its smear width, and the ratio of the contact jump to the global `Dr` varies wildly across the suite (0.18 for Sod, where the contact jump is 0.161 against `Dr` = 0.875; 1.00 for Lax, where they coincide; exactly 0 for the symmetric 123 problem, which has no contact jump at all). Sod is the *easiest* member of the suite by this measure, and a constant inherited from Sod is therefore the tightest one available.

Normalising by the contact jump instead does not rescue it: that moves the first-order constant to 0.62-0.86 for Sod against 0.41-0.46 for Lax, reversing the ordering, and is undefined for the 123 problem. There is no obvious single-constant normalisation, which is the finding.

So the band is **wrong, and it is left wrong on the record**. Widening `k` now, after seeing which cases failed, would convert a falsified prediction into a fitted one and would make every future reading of this gate worthless. The FOLLOWUP in the PR proposes re-deriving a *per-test* band from a per-test argument (or from a published error table, as `bench_blast_waves` does against Woodward & Colella's Table I) and declaring it before the next run. Until then the first-order L1 gate on these four tests reads FAIL.

What this FAIL does **not** say: it is not evidence the solver is wrong. The same runs pass every shock-position gate (worst case 2.07 cells against a 3-cell band), pass monotone refinement everywhere, converge at first-order-contact rates (fitted 0.48-0.66), and hold positivity in every cell of every step. The MUSCL path clears the same L1 band on all 20 of its cases. The honest reading is that the first-order L1 constant was mis-transferred, not that first-order HLLC is broken.

### Negative controls: the L1 measure can fail

A case inside its band means nothing unless the error functional can leave the band. Each row below takes the **finest MUSCL run of that test** -- an accepted, passing case -- and rescores it against a reference that is deliberately wrong in one way, with the band and the run left untouched:

- `wrong gamma` evaluates the exact solution at gamma = 1.6 instead of 1.4 (star state re-solved), so the wave speeds and the plateau values are all wrong while the structure is right.
- `shifted 5 dx` keeps the exact solution exactly as it is and moves the diaphragm 5 cells downstream, so the shape is right and only the position is wrong.

| test | scheme | N | band | eps (true ref) | eps (wrong gamma) | rejected? | eps (shifted 5 dx) | rejected? |
|---|---|---|---|---|---|---|---|---|
| `sod` | `muscl_rk3` | 800 | 6.5625e-03 | 1.1588e-03 | 1.9894e-02 | **yes** | 5.5488e-03 | NO -- see below |
| `lax` | `muscl_rk3` | 800 | 7.1964e-03 | 5.1080e-03 | 5.0853e-02 | **yes** | 1.1993e-02 | **yes** |
| `toro2_123` | `muscl_rk3` | 800 | 7.3361e-03 | 3.6238e-03 | 5.9498e-03 | NO -- see below | 1.3012e-02 | **yes** |
| `toro3_strong_shock` | `muscl_rk3` | 800 | 4.0681e-02 | 3.3710e-02 | 1.4044e-01 | **yes** | 6.3242e-02 | **yes** |
| `toro4_two_shock` | `muscl_rk3` | 800 | 1.8788e-01 | 1.1230e-01 | 2.4687e+00 | **yes** | 3.1061e-01 | **yes** |

**Only 3 of 5 tests reject both wrong references, and that is a measured finding about this gate rather than about the solver.** Where a control stays inside the band, the L1 band on that test cannot see an error of that kind, so its PASSes carry correspondingly less weight. Case by case:

- `sod`: L1 does **not** reject a 5-cell shift (5.5488e-03 against band 6.5625e-03). The shock-position gate does: its band is 3 cells, so a 5-cell misplacement fails it. This is the quantitative reason the shock gate, not L1, is the sharp one on this suite.
- `toro2_123`: L1 does **not** reject a gamma = 1.6 reference (5.9498e-03 against band 7.3361e-03), and with no shock in its exact solution there is no shock-position gate to fall back on. This test is gated on L1, monotone refinement and positivity only, and the first of those is demonstrably blunt here -- a plateau-value or star-state check is the proposed followup.

### Positivity, and the 123 problem

![near vacuum](plots/near_vacuum.png)

No cell in any case lost positive density or pressure, and nothing went non-finite, at any step. The margin on the hardest case:

| test | scheme | N | min rho | min p |
|---|---|---|---|---|
| `toro2_123` | `hllc1` | 100 | 2.060628e-02 | 6.882197e-03 |
| `toro2_123` | `hllc1` | 200 | 1.748233e-02 | 5.466629e-03 |
| `toro2_123` | `hllc1` | 400 | 1.518674e-02 | 4.488667e-03 |
| `toro2_123` | `hllc1` | 800 | 1.311563e-02 | 3.655651e-03 |
| `toro2_123` | `muscl_rk3` | 100 | 9.450993e-03 | 3.570546e-03 |
| `toro2_123` | `muscl_rk3` | 200 | 9.450993e-03 | 3.570546e-03 |
| `toro2_123` | `muscl_rk3` | 400 | 9.021232e-03 | 3.189932e-03 |
| `toro2_123` | `muscl_rk3` | 800 | 7.483388e-03 | 2.565866e-03 |

For scale, the exact star state of the 123 problem is `rho* = 2.185212e-02`, `p* = 1.893873e-03`, and Toro's eq. 4.40 margin to an actual vacuum is 3.4833 against a velocity difference of 4.0. HLLC holding positivity here is the result that matters for a plume-into-vacuum calculation.

## Why this goal failed twice

Both previous attempts were recorded as *"no STATUS line; timed out or crashed"* on a matrix the measurements above show costs seconds. The evidence is that the physics was never the problem: 40 cases, 28.9 s of CPU in total, the single most expensive case 7.10 s. Whatever consumed those runs, it was not the solver.

This harness is built so that failure mode cannot recur silently:

- `sweep.py` writes `out/STATUS` **before any work**, and appends at every transition. A run killed at any point leaves a file saying what it was doing.
- `--case` prints its `STATUS: start ...` line *before* the run and `STATUS: done ... stop_reason=...` after, so a truncated log still identifies the case in flight.
- Each case JSON is written the moment that case finishes, to a temp name and renamed, so a reader never sees a half-written record and a kill later in the sweep cannot lose earlier results.
- Every case has a hard wall-clock cap and records a `stop_reason`; a capped case is WITHHELD, not scored.
- `--anchor` measures one case before the matrix is launched, so a genuinely slow 1-D case would have been *the finding*, with a number, rather than a budget spent on a matrix that could not finish.

### A sufficient mechanism, measured: the queue, not the physics

The third attempt at this goal measured something that would produce exactly the recorded symptom. Across 2026-12-05T07:11-07:45 both Mac minis were saturated by the ~24 other agents in the fleet — `mac-run --status` reported `macos-arm64-a active=5/4` (over its own stated maximum) and `macos-arm64-b active=4/4` — and every `mac-run` call this sweep makes either blocked to its ceiling or was killed outright:

| call | `--wait` given | outcome | wall |
|---|---|---|---|
| build on `macos-arm64-a` | 600 s | got a slot, built from sccache | 2 s |
| build on `macos-arm64-b` | 600 s | `rc=-15`, SIGTERM, never got a slot | 449 s |
| anchor on `macos-arm64-a` (`--no-sync`) | 600 s | `rc=75`, *no free slot within 600 s* | 608 s |
| build on `macos-arm64-a` (retry) | 2700 s | `rc=-15`, SIGTERM at 313 s | 313 s |

Two things in that table are worth separating. The `rc=75` row is `mac-run` behaving exactly as documented: it waited out its ceiling and returned its "no usable Mac" code — **608 s of wall clock to not perform a 0.006 s computation.** The two `rc=-15` rows are *not* the ceiling: the last one was SIGTERMed at 313 s with a 2700 s ceiling given, so raising `--wait` does not buy a slot. Something outside this sweep terminates `mac-run` on a saturated box; this run measured that it happens but did not establish what does it, and both kills landed before this session sent any signal of its own. The same matrix then ran locally, end to end, in **17 s** (07:30:11 to 07:30:28).

The mechanism follows. `mac-run`'s *default* `--wait` is **2 hours**. A sweep that issues one build call per host plus one call per batch — seven or more — each able to block for two hours on a saturated fleet, can consume a 3 h goal budget without ever running a single case, and dies with no output. That is *"no STATUS line; timed out or crashed"*, on a matrix that costs seconds, with the physics entirely innocent.

This is offered as a **sufficient mechanism, not a proven cause**: the two failed attempts left no artifact, which is precisely why their cause cannot be established and why the first deliverable here was a measurement. Three things in this harness are what convert that hang into a report: every `mac-run` call is capped at `MAC_WAIT` (600 s as run, `--mac-wait` to change) rather than left at the two-hour default; a host that fails to build is **dropped** rather than retried forever; and `out/STATUS` is written before any work. The `STATUS` file from the run above is the evidence — it records the dropped hosts and the `rc=75` anchor, then the local run that succeeded, because a degraded path that *reports* is worth more than a fast path that hangs.

### The STATUS file itself had this bug, and the reproduction run found it

Worth recording, because it is the same class of defect as the failure this goal exists to explain. The first revision of `run_anchor` pulled the **whole** of the remote `out/` back from the Mac. `out/STATUS` lives in `out/`, and the build step is the one `mac-run` call that syncs the worktree *up*, so the Mac held a copy of `STATUS` frozen at whatever it said when the build started. Pulling `out/` down overwrote the local file and discarded every line written while the remote jobs ran.

The measured cost of that: in the first reproduction run of this suite the committed `STATUS` file lost the `macos-arm64-b` build attempt entirely — both the "building once on macos-arm64-b" line and the `build on macos-arm64-b failed, rc=-15 (that host is dropped)` line that explained why the whole matrix then ran on one Mac. Those lines reached stdout and *only* stdout. A reader of the artifact would have seen a single-host run with no record of why. **No measurement was affected** — every per-case JSON is written by the Rust binary and was intact, which is why the numbers reproduced bit-for-bit — but the forensic trail, the one thing the file exists for, was silently truncated.

The fix pulls only `out/anchor`, mirroring what `run_matrix` already did with its per-batch `out/<tag>` directories. That also closes a second hazard in the same line: under `--no-sync` nothing is uploaded, so a stale `*.json` left in the remote `out/` by an earlier revision would have been pulled down and then counted as present by `needed()`, quietly keeping a case from being rerun. Results now come from this run or not at all.

## Weaknesses, stated plainly

- **The primary source was not obtainable.** Toro (2009) could not be retrieved: the fleet's own acquisition log records it as failed on every route, and three further attempts here returned 403, a refused connection, and a paper with no such table. So the six-number state vectors are taken from four mutually independent secondary sources that agree to all printed digits (Hermes-3's test page citing Walker 2012; Mackey's shock-tube table citing Toro 1999 p.225; the Enzo problem-type docs; Tiam Kapen & Tchuen 2014), and the star-state check above is the one place the book's own printed digits are touched. A reviewer with the book should check `config.toml` against Table 4.1 directly.
- **The output times are the weak link, and the sources disagree.** For the 123 problem, Mackey gives 0.14 where this suite declares 0.15; for test 4, Mackey gives t = 0.05 at x0 = 0.3 where this suite declares t = 0.035 at x0 = 0.4 (the value Tiam Kapen & Tchuen 2014 state in a figure caption); Hermes-3 differs again on a different domain. **This does not weaken the gate**: the exact solution is evaluated at the time each run actually reached, so the comparison is exact at whatever `t_out` is declared. What a contested `t_out` costs is comparability with a published *figure* — which this benchmark does not use, its reference being analytic. Each test's `t_out_attestation` field records exactly what was and was not confirmed.
- **"Lax" is not a Toro test.** The goal asked for it among "the Toro Ch.4 tests ... by test number and table". It has no number in Table 4.1; its data comes from its own lineage (Lax 1954, as tabulated by Liska & Wendroff 2003) and its output time could not be confirmed at all in this run, because Liska & Wendroff's PDF server refused the connection. It is labelled for what it is rather than given a number it does not have.
- **The exact solver is shared ancestry, not an independent code.** It is the solver already in `crates/field_efvm_solver/tests/sod_exact_convergence.rs`, copied and generalised, and since 2026-12-05 promoted to `field_efvm_riemann::exact` so there is only one copy (see that module's header). It shares no flux, EOS, reconstruction or time-integration path with the solver under test, which is the independence that matters, but it is not a second author's implementation. The Python recomputation in `sweep.py` is a separate implementation of the same algorithm and is what catches a transcription error; it is not an independent derivation either. The same holds for the bisection `p*` check above: two transcriptions of Toro's eqs. 4.6-4.7 agreeing to 1e-9 rules out a transcription slip in either, and rules out nothing about the equations themselves. What would actually close this gap is the book, or a second author's code — neither was obtainable.
- **The absolute L1 band carries real headroom.** The `eps/band` column above shows how much. The band is a *bound* argued from contact smearing, not a prediction, so a case well inside it is expected; the sharp gates here are the shock position (cells, shrinking as 1/N) and monotone refinement. A reviewer who wants a tighter absolute band should ask for one argued from a published error table, as `bench_blast_waves` does against Woodward & Colella's Table I — there is no such table for these tests in anything that could be retrieved. The headroom is now *quantified* rather than merely admitted: see the negative controls above, where two of five tests fail to reject a deliberately wrong reference.
- **The fitted convergence order is not gated.** It is reported. There is no published per-test order for this scheme pair to gate against, and a band drawn around the numbers in the table above would be a fit.
- **One dimension, serial, uniform structured mesh, inviscid.** Nothing here exercises AMR, MPI, the p4est forest, the viscous terms, or more than one cell transverse. A 1-D Riemann suite is a necessary gate, not a sufficient one.
- **This matrix was measured on ONE host, not split across the two Macs.** Every case above ran on `linux-x86_64`. The goal asked for the two-Mac `--no-sync` split, and the harness does implement it (`sweep.py --mac`, one build per host, one `out/<tag>` per batch) — it was exercised on this benchmark by the earlier reproduction recorded in `reference/xplat_mac_vs_linux.json`, which ran 21 cases on `macos-arm64-a` and 19 on `macos-arm64-b`. It could not be re-run for *this* file: both minis were saturated by the rest of the fleet and every `mac-run` call either timed out or was killed (the table under *Why this goal failed twice* has the measured numbers). Since the whole matrix is 28.9 s of CPU on one core, nothing about the result depends on the split; what is lost is only the demonstration of the multi-host path, and the scored numbers from the two-host run are reproduced here field for field.
- **Cross-platform, measured — but against a *previous* run, not within this one.** `sweep.py --xplat` (which compares whole density profiles in one invocation) could not run here, because the Macs were saturated and this matrix was measured on one host. The durable comparison was done instead, on the committed summaries: `reference/xplat_mac_vs_linux.json`, regenerated by `compare_results.py OLD.json NEW.json`, compares the macos-arm64-a, macos-arm64-b matrix (aarch64/macos) against the linux-x86_64 matrix on every **scored** field: 680 fields across 40 cases, **0 differences**, verdict FAIL on both. That covers each case's L1 error, band, band ratio, measured constant, every shock offset, the positivity minima, the step count and the stop reason — which is everything the gates read. Two things it does **not** cover, and `--xplat` does: the density profiles cell by cell (only the functionals of them are compared here), and any difference finer than the precision `results.json` was written with. It is therefore **not** a bitwise claim, and it is a property of these cases rather than a promise about the platforms.
- The implementation and this harness were produced with AI assistance. The analytic reference, the published-star-state check and the independent Python recomputation are the available checks, not a claim of broad solver verification.

## Reproducing

```bash
# 1. measure ONE case before anything else
cargo run --release -p dev_field_efvm --example riemann_suite -- \
    examples/bench_riemann_suite/config.toml --anchor

# 2. the whole matrix, gate, recompute, replot, regenerate this README
#    $BENCH_PYTHON is ~/.venvs/bench/bin/python on linux-x86_64; the system
#    python3 there has neither numpy nor matplotlib.
$BENCH_PYTHON examples/bench_riemann_suite/sweep.py          # local, serial
$BENCH_PYTHON examples/bench_riemann_suite/sweep.py --mac    # across both Mac minis
$BENCH_PYTHON examples/bench_riemann_suite/sweep.py --no-run # gate from out/ as it stands
$BENCH_PYTHON examples/bench_riemann_suite/sweep.py --mac --xplat  # + cross-platform check

# 3. the gate alone
cargo run --release -p dev_field_efvm --example riemann_suite -- examples/bench_riemann_suite/config.toml --gate

# 4. compare this run's scored numbers against an earlier committed run
#    (exits non-zero on any difference; excludes host and wall clock)
git show <rev>:examples/bench_riemann_suite/results.json > /tmp/old.json
python3 examples/bench_riemann_suite/compare_results.py \
    /tmp/old.json examples/bench_riemann_suite/results.json \
    -o examples/bench_riemann_suite/reference/xplat_mac_vs_linux.json
```

`sweep.py --mac` builds the binary **once on each Mac**, then runs every case batch with `mac-run --no-sync` so both minis work at the same time and no two jobs rsync into the same remote tree. It reloads every case JSON afterwards and recomputes the exact solution, the L1 errors, the bands and the shock positions in its own Python implementation; it refuses to write this README if any of those disagree with the Rust gate.

The gate itself runs wherever the binary is. After `--mac` there is no release binary on linux-x86_64, so `sweep.py` gates on the Mac that built one, through a *syncing* `mac-run` — that sync is what carries `out/*.json` up for the gate to read. With a local binary present it gates locally. Either way the transcript below is the gate's own output, not a Python paraphrase of it.


Per-case data: [`results.json`](results.json) carries every scored case as data -- its L1 error, its declared band, the band ratio, the measured band constant, each shock's offset in cells, the positivity minima and the PASS/FAIL that the tables above state in prose. The full case records in `out/` (whole profiles) are not committed; this summary of them is, so a reviewer can audit each verdict and a future run can be diffed against this one case by case.

Membership, references and bands for the whole set are declared in [`validation/manifest.toml`](../../validation/manifest.toml); [`examples/VALIDATION.md`](../VALIDATION.md) is the index. This README is generated by `sweep.py` — edit the script, not the file.

<details><summary>Full gate output</summary>

```
=== Toro Ch.4 Riemann test suite — L1 density error vs the exact solution ===
reference: exact Riemann solution (Toro 2009, Ch. 4), cell-averaged with
           64-point midpoint quadrature at the time each run reached


--- The analytic reference ---
  [PASS] sod: exact waves span x in [0.2634, 0.8504], inside [0.0200, 0.9800] (transmissive ends never touch the scored interior)
  [ -- ] sod [Sod1978; Toro2009 Table 4.1 Test 1]: p* = 3.031302e-1, u* = 9.274526e-1 (6 Newton iters, residual 9.38e-17); rho range [0.125000, 1.000000], Dr = 0.875000; vacuum margin (Toro 4.40) = 1.1208e1
  [PASS] sod: exact solver reproduces Toro's published p* = 0.30313 (computed 0.30313018, rounded to 5 dp = 0.30313)
  [PASS] sod: exact solver reproduces Toro's published u* = 0.92745 (computed 0.92745262)
  [PASS] lax: exact waves span x in [0.0786, 0.8967], inside [0.0200, 0.9800] (transmissive ends never touch the scored interior)
  [ -- ] lax [Lax1954; data as tabulated by Liska & Wendroff 2003 Table 4]: p* = 2.466098e0, u* = 1.528723e0 (5 Newton iters, residual 6.66e-17); rho range [0.344568, 1.304085], Dr = 0.959516; vacuum margin (Toro 4.40) = 2.3678e1
  [PASS] toro2_123: exact waves span x in [0.0878, 0.9122], inside [0.0200, 0.9800] (transmissive ends never touch the scored interior)
  [ -- ] toro2_123 [Toro2009 Table 4.1 Test 2; Einfeldt et al. 1991]: p* = 1.893873e-3, u* = 0.000000e0 (14 Newton iters, residual 1.19e-15); rho range [0.021852, 1.000000], Dr = 0.978148; vacuum margin (Toro 4.40) = 3.4833e0
  [PASS] toro2_123: exact solver reproduces Toro's published p* = 0.00189 (computed 0.00189387, rounded to 5 dp = 0.00189)
  [PASS] toro3_strong_shock: exact waves span x in [0.0510, 0.7822], inside [0.0200, 0.9800] (transmissive ends never touch the scored interior)
  [ -- ] toro3_strong_shock [Toro2009 Table 4.1 Test 3]: p* = 4.608938e2, u* = 1.959745e1 (5 Newton iters, residual 2.85e-16); rho range [0.575062, 5.999241], Dr = 5.424178; vacuum margin (Toro 4.40) = 1.8767e2
  [PASS] toro4_two_shock: exact waves span x in [0.4276, 0.8288], inside [0.0200, 0.9800] (transmissive ends never touch the scored interior)
  [ -- ] toro4_two_shock [Toro2009 Table 4.1 Test 4]: p* = 1.691647e3, u* = 8.689774e0 (7 Newton iters, residual 0.00e0); rho range [5.992420, 31.042602], Dr = 25.050182; vacuum margin (Toro 4.40) = 9.4056e1

--- Stop reason and achieved time (every case) ---
  [PASS] lax:hllc1:N100: landed on t = 1.60000000000000003e-1 (target 0.16)
  [PASS] lax:hllc1:N200: landed on t = 1.60000000000000003e-1 (target 0.16)
  [PASS] lax:hllc1:N400: landed on t = 1.60000000000000003e-1 (target 0.16)
  [PASS] lax:hllc1:N800: landed on t = 1.60000000000000003e-1 (target 0.16)
  [PASS] lax:muscl_rk3:N100: landed on t = 1.60000000000000003e-1 (target 0.16)
  [PASS] lax:muscl_rk3:N200: landed on t = 1.60000000000000003e-1 (target 0.16)
  [PASS] lax:muscl_rk3:N400: landed on t = 1.60000000000000003e-1 (target 0.16)
  [PASS] lax:muscl_rk3:N800: landed on t = 1.60000000000000003e-1 (target 0.16)
  [PASS] sod:hllc1:N100: landed on t = 2.00000000000000011e-1 (target 0.2)
  [PASS] sod:hllc1:N200: landed on t = 2.00000000000000011e-1 (target 0.2)
  [PASS] sod:hllc1:N400: landed on t = 2.00000000000000011e-1 (target 0.2)
  [PASS] sod:hllc1:N800: landed on t = 2.00000000000000011e-1 (target 0.2)
  [PASS] sod:muscl_rk3:N100: landed on t = 2.00000000000000011e-1 (target 0.2)
  [PASS] sod:muscl_rk3:N200: landed on t = 2.00000000000000011e-1 (target 0.2)
  [PASS] sod:muscl_rk3:N400: landed on t = 2.00000000000000011e-1 (target 0.2)
  [PASS] sod:muscl_rk3:N800: landed on t = 2.00000000000000011e-1 (target 0.2)
  [PASS] toro2_123:hllc1:N100: landed on t = 1.49999999999999994e-1 (target 0.15)
  [PASS] toro2_123:hllc1:N200: landed on t = 1.49999999999999994e-1 (target 0.15)
  [PASS] toro2_123:hllc1:N400: landed on t = 1.49999999999999994e-1 (target 0.15)
  [PASS] toro2_123:hllc1:N800: landed on t = 1.49999999999999994e-1 (target 0.15)
  [PASS] toro2_123:muscl_rk3:N100: landed on t = 1.49999999999999994e-1 (target 0.15)
  [PASS] toro2_123:muscl_rk3:N200: landed on t = 1.49999999999999994e-1 (target 0.15)
  [PASS] toro2_123:muscl_rk3:N400: landed on t = 1.49999999999999994e-1 (target 0.15)
  [PASS] toro2_123:muscl_rk3:N800: landed on t = 1.49999999999999994e-1 (target 0.15)
  [PASS] toro3_strong_shock:hllc1:N100: landed on t = 1.20000000000000002e-2 (target 0.012)
  [PASS] toro3_strong_shock:hllc1:N200: landed on t = 1.20000000000000002e-2 (target 0.012)
  [PASS] toro3_strong_shock:hllc1:N400: landed on t = 1.20000000000000002e-2 (target 0.012)
  [PASS] toro3_strong_shock:hllc1:N800: landed on t = 1.20000000000000002e-2 (target 0.012)
  [PASS] toro3_strong_shock:muscl_rk3:N100: landed on t = 1.20000000000000002e-2 (target 0.012)
  [PASS] toro3_strong_shock:muscl_rk3:N200: landed on t = 1.20000000000000002e-2 (target 0.012)
  [PASS] toro3_strong_shock:muscl_rk3:N400: landed on t = 1.20000000000000002e-2 (target 0.012)
  [PASS] toro3_strong_shock:muscl_rk3:N800: landed on t = 1.20000000000000002e-2 (target 0.012)
  [PASS] toro4_two_shock:hllc1:N100: landed on t = 3.50000000000000033e-2 (target 0.035)
  [PASS] toro4_two_shock:hllc1:N200: landed on t = 3.50000000000000033e-2 (target 0.035)
  [PASS] toro4_two_shock:hllc1:N400: landed on t = 3.50000000000000033e-2 (target 0.035)
  [PASS] toro4_two_shock:hllc1:N800: landed on t = 3.50000000000000033e-2 (target 0.035)
  [PASS] toro4_two_shock:muscl_rk3:N100: landed on t = 3.50000000000000033e-2 (target 0.035)
  [PASS] toro4_two_shock:muscl_rk3:N200: landed on t = 3.50000000000000033e-2 (target 0.035)
  [PASS] toro4_two_shock:muscl_rk3:N400: landed on t = 3.50000000000000033e-2 (target 0.035)
  [PASS] toro4_two_shock:muscl_rk3:N800: landed on t = 3.50000000000000033e-2 (target 0.035)

--- Positivity (rho > 0, p > 0, both finite, every cell after every step) ---
  [PASS] lax:hllc1:N100 (flux HLLC): min rho 3.392542e-1, min p 5.710000e-1 over 188 steps
  [PASS] lax:hllc1:N200 (flux HLLC): min rho 3.392542e-1, min p 5.710000e-1 over 377 steps
  [PASS] lax:hllc1:N400 (flux HLLC): min rho 3.392542e-1, min p 5.710000e-1 over 753 steps
  [PASS] lax:hllc1:N800 (flux HLLC): min rho 3.392542e-1, min p 5.710000e-1 over 1505 steps
  [PASS] lax:muscl_rk3:N100 (flux HLLC): min rho 3.326029e-1, min p 5.710000e-1 over 189 steps
  [PASS] lax:muscl_rk3:N200 (flux HLLC): min rho 3.326029e-1, min p 5.710000e-1 over 377 steps
  [PASS] lax:muscl_rk3:N400 (flux HLLC): min rho 3.326029e-1, min p 5.710000e-1 over 753 steps
  [PASS] lax:muscl_rk3:N800 (flux HLLC): min rho 3.326029e-1, min p 5.710000e-1 over 1505 steps
  [PASS] sod:hllc1:N100 (flux HLLC): min rho 1.250000e-1, min p 1.000000e-1 over 108 steps
  [PASS] sod:hllc1:N200 (flux HLLC): min rho 1.250000e-1, min p 1.000000e-1 over 217 steps
  [PASS] sod:hllc1:N400 (flux HLLC): min rho 1.250000e-1, min p 1.000000e-1 over 436 steps
  [PASS] sod:hllc1:N800 (flux HLLC): min rho 1.250000e-1, min p 1.000000e-1 over 875 steps
  [PASS] sod:muscl_rk3:N100 (flux HLLC): min rho 1.250000e-1, min p 1.000000e-1 over 108 steps
  [PASS] sod:muscl_rk3:N200 (flux HLLC): min rho 1.250000e-1, min p 1.000000e-1 over 217 steps
  [PASS] sod:muscl_rk3:N400 (flux HLLC): min rho 1.250000e-1, min p 1.000000e-1 over 437 steps
  [PASS] sod:muscl_rk3:N800 (flux HLLC): min rho 1.250000e-1, min p 1.000000e-1 over 875 steps
  [PASS] toro2_123:hllc1:N100 (flux HLLC): min rho 2.060628e-2, min p 6.882197e-3 over 104 steps
  [PASS] toro2_123:hllc1:N200 (flux HLLC): min rho 1.748233e-2, min p 5.466629e-3 over 207 steps
  [PASS] toro2_123:hllc1:N400 (flux HLLC): min rho 1.518674e-2, min p 4.488667e-3 over 413 steps
  [PASS] toro2_123:hllc1:N800 (flux HLLC): min rho 1.311563e-2, min p 3.655651e-3 over 825 steps
  [PASS] toro2_123:muscl_rk3:N100 (flux HLLC): min rho 9.450993e-3, min p 3.570546e-3 over 104 steps
  [PASS] toro2_123:muscl_rk3:N200 (flux HLLC): min rho 9.450993e-3, min p 3.570546e-3 over 207 steps
  [PASS] toro2_123:muscl_rk3:N400 (flux HLLC): min rho 9.021232e-3, min p 3.189932e-3 over 413 steps
  [PASS] toro2_123:muscl_rk3:N800 (flux HLLC): min rho 7.483388e-3, min p 2.565866e-3 over 825 steps
  [PASS] toro3_strong_shock:hllc1:N100 (flux HLLC): min rho 5.595041e-1, min p 1.000000e-2 over 159 steps
  [PASS] toro3_strong_shock:hllc1:N200 (flux HLLC): min rho 5.595041e-1, min p 1.000000e-2 over 320 steps
  [PASS] toro3_strong_shock:hllc1:N400 (flux HLLC): min rho 5.595041e-1, min p 1.000000e-2 over 641 steps
  [PASS] toro3_strong_shock:hllc1:N800 (flux HLLC): min rho 5.595041e-1, min p 1.000000e-2 over 1282 steps
  [PASS] toro3_strong_shock:muscl_rk3:N100 (flux HLLC): min rho 5.359103e-1, min p 1.000000e-2 over 160 steps
  [PASS] toro3_strong_shock:muscl_rk3:N200 (flux HLLC): min rho 5.359103e-1, min p 1.000000e-2 over 321 steps
  [PASS] toro3_strong_shock:muscl_rk3:N400 (flux HLLC): min rho 5.359103e-1, min p 1.000000e-2 over 642 steps
  [PASS] toro3_strong_shock:muscl_rk3:N800 (flux HLLC): min rho 5.359103e-1, min p 1.000000e-2 over 1284 steps
  [PASS] toro4_two_shock:hllc1:N100 (flux HLLC): min rho 5.992420e0, min p 4.609500e1 over 263 steps
  [PASS] toro4_two_shock:hllc1:N200 (flux HLLC): min rho 5.992420e0, min p 4.609500e1 over 525 steps
  [PASS] toro4_two_shock:hllc1:N400 (flux HLLC): min rho 5.992420e0, min p 4.609500e1 over 1049 steps
  [PASS] toro4_two_shock:hllc1:N800 (flux HLLC): min rho 5.992420e0, min p 4.609500e1 over 2098 steps
  [PASS] toro4_two_shock:muscl_rk3:N100 (flux HLLC): min rho 5.992420e0, min p 4.609500e1 over 263 steps
  [PASS] toro4_two_shock:muscl_rk3:N200 (flux HLLC): min rho 5.992420e0, min p 4.609500e1 over 525 steps
  [PASS] toro4_two_shock:muscl_rk3:N400 (flux HLLC): min rho 5.992420e0, min p 4.609500e1 over 1049 steps
  [PASS] toro4_two_shock:muscl_rk3:N800 (flux HLLC): min rho 5.992420e0, min p 4.609500e1 over 2098 steps

--- L1 density error vs the exact solution, eps = (1/|D|) sum |rho_i - <rho^ex>_i| dx ---
  [PASS] sod:hllc1:N100: eps = 1.380135e-2 <= band 2.625000e-2 (= 0.3 x Dr 0.87500 x N^-0.5) 
  [PASS] sod:hllc1:N200: eps = 9.047435e-3 <= band 1.856155e-2 (= 0.3 x Dr 0.87500 x N^-0.5) 
  [PASS] sod:hllc1:N400: eps = 5.657976e-3 <= band 1.312500e-2 (= 0.3 x Dr 0.87500 x N^-0.5) 
  [PASS] sod:hllc1:N800: eps = 3.534394e-3 <= band 9.280777e-3 (= 0.3 x Dr 0.87500 x N^-0.5) 
  [PASS] sod:muscl_rk3:N100: eps = 6.451662e-3 <= band 2.625000e-2 (= 0.3 x Dr 0.87500 x N^-0.5 at N0, then 0.6667) 
  [PASS] sod:muscl_rk3:N200: eps = 3.802586e-3 <= band 1.653646e-2 (= 0.3 x Dr 0.87500 x N^-0.5 at N0, then 0.6667) 
  [PASS] sod:muscl_rk3:N400: eps = 2.097584e-3 <= band 1.041732e-2 (= 0.3 x Dr 0.87500 x N^-0.5 at N0, then 0.6667) 
  [PASS] sod:muscl_rk3:N800: eps = 1.158754e-3 <= band 6.562500e-3 (= 0.3 x Dr 0.87500 x N^-0.5 at N0, then 0.6667) 
  [FAIL] lax:hllc1:N100: eps = 4.241835e-2 <= band 2.878548e-2 (= 0.3 x Dr 0.95952 x N^-0.5) 
  [FAIL] lax:hllc1:N200: eps = 3.118720e-2 <= band 2.035441e-2 (= 0.3 x Dr 0.95952 x N^-0.5) 
  [FAIL] lax:hllc1:N400: eps = 2.050751e-2 <= band 1.439274e-2 (= 0.3 x Dr 0.95952 x N^-0.5) 
  [FAIL] lax:hllc1:N800: eps = 1.390190e-2 <= band 1.017720e-2 (= 0.3 x Dr 0.95952 x N^-0.5) 
  [PASS] lax:muscl_rk3:N100: eps = 2.072859e-2 <= band 2.878548e-2 (= 0.3 x Dr 0.95952 x N^-0.5 at N0, then 0.6667) 
  [PASS] lax:muscl_rk3:N200: eps = 1.455014e-2 <= band 1.813372e-2 (= 0.3 x Dr 0.95952 x N^-0.5 at N0, then 0.6667) 
  [PASS] lax:muscl_rk3:N400: eps = 8.467126e-3 <= band 1.142353e-2 (= 0.3 x Dr 0.95952 x N^-0.5 at N0, then 0.6667) 
  [PASS] lax:muscl_rk3:N800: eps = 5.107988e-3 <= band 7.196370e-3 (= 0.3 x Dr 0.95952 x N^-0.5 at N0, then 0.6667) 
  [FAIL] toro2_123:hllc1:N100: eps = 3.194436e-2 <= band 2.934444e-2 (= 0.3 x Dr 0.97815 x N^-0.5) 
  [FAIL] toro2_123:hllc1:N200: eps = 2.191100e-2 <= band 2.074965e-2 (= 0.3 x Dr 0.97815 x N^-0.5) 
  [FAIL] toro2_123:hllc1:N400: eps = 1.524263e-2 <= band 1.467222e-2 (= 0.3 x Dr 0.97815 x N^-0.5) 
  [PASS] toro2_123:hllc1:N800: eps = 1.016950e-2 <= band 1.037483e-2 (= 0.3 x Dr 0.97815 x N^-0.5) 
  [PASS] toro2_123:muscl_rk3:N100: eps = 2.172564e-2 <= band 2.934444e-2 (= 0.3 x Dr 0.97815 x N^-0.5 at N0, then 0.6667) 
  [PASS] toro2_123:muscl_rk3:N200: eps = 1.261656e-2 <= band 1.848584e-2 (= 0.3 x Dr 0.97815 x N^-0.5 at N0, then 0.6667) 
  [PASS] toro2_123:muscl_rk3:N400: eps = 6.831909e-3 <= band 1.164535e-2 (= 0.3 x Dr 0.97815 x N^-0.5 at N0, then 0.6667) 
  [PASS] toro2_123:muscl_rk3:N800: eps = 3.623847e-3 <= band 7.336109e-3 (= 0.3 x Dr 0.97815 x N^-0.5 at N0, then 0.6667) 
  [FAIL] toro3_strong_shock:hllc1:N100: eps = 2.185291e-1 <= band 1.627254e-1 (= 0.3 x Dr 5.42418 x N^-0.5) 
  [FAIL] toro3_strong_shock:hllc1:N200: eps = 1.742230e-1 <= band 1.150642e-1 (= 0.3 x Dr 5.42418 x N^-0.5) 
  [FAIL] toro3_strong_shock:hllc1:N400: eps = 1.215667e-1 <= band 8.136268e-2 (= 0.3 x Dr 5.42418 x N^-0.5) 
  [FAIL] toro3_strong_shock:hllc1:N800: eps = 8.153625e-2 <= band 5.753210e-2 (= 0.3 x Dr 5.42418 x N^-0.5) 
  [PASS] toro3_strong_shock:muscl_rk3:N100: eps = 1.432917e-1 <= band 1.627254e-1 (= 0.3 x Dr 5.42418 x N^-0.5 at N0, then 0.6667) 
  [PASS] toro3_strong_shock:muscl_rk3:N200: eps = 9.869260e-2 <= band 1.025105e-1 (= 0.3 x Dr 5.42418 x N^-0.5 at N0, then 0.6667) 
  [PASS] toro3_strong_shock:muscl_rk3:N400: eps = 5.690683e-2 <= band 6.457760e-2 (= 0.3 x Dr 5.42418 x N^-0.5 at N0, then 0.6667) 
  [PASS] toro3_strong_shock:muscl_rk3:N800: eps = 3.371008e-2 <= band 4.068134e-2 (= 0.3 x Dr 5.42418 x N^-0.5 at N0, then 0.6667) 
  [FAIL] toro4_two_shock:hllc1:N100: eps = 8.443555e-1 <= band 7.515054e-1 (= 0.3 x Dr 25.05018 x N^-0.5) 
  [FAIL] toro4_two_shock:hllc1:N200: eps = 5.868200e-1 <= band 5.313946e-1 (= 0.3 x Dr 25.05018 x N^-0.5) 
  [FAIL] toro4_two_shock:hllc1:N400: eps = 3.952793e-1 <= band 3.757527e-1 (= 0.3 x Dr 25.05018 x N^-0.5) 
  [FAIL] toro4_two_shock:hllc1:N800: eps = 2.764131e-1 <= band 2.656973e-1 (= 0.3 x Dr 25.05018 x N^-0.5) 
  [PASS] toro4_two_shock:muscl_rk3:N100: eps = 4.449161e-1 <= band 7.515054e-1 (= 0.3 x Dr 25.05018 x N^-0.5 at N0, then 0.6667) 
  [PASS] toro4_two_shock:muscl_rk3:N200: eps = 2.860819e-1 <= band 4.734188e-1 (= 0.3 x Dr 25.05018 x N^-0.5 at N0, then 0.6667) 
  [PASS] toro4_two_shock:muscl_rk3:N400: eps = 1.708394e-1 <= band 2.982351e-1 (= 0.3 x Dr 25.05018 x N^-0.5 at N0, then 0.6667) 
  [PASS] toro4_two_shock:muscl_rk3:N800: eps = 1.122952e-1 <= band 1.878764e-1 (= 0.3 x Dr 25.05018 x N^-0.5 at N0, then 0.6667) 
                      test     scheme      N           eps          band eps/band   k_meas
                       sod      hllc1    100    1.38013e-2    2.62500e-2    0.526   0.1577
                       sod      hllc1    200    9.04744e-3    1.85616e-2    0.487   0.1462
                       sod      hllc1    400    5.65798e-3    1.31250e-2    0.431   0.1293
                       sod      hllc1    800    3.53439e-3    9.28078e-3    0.381   0.1142
                       sod  muscl_rk3    100    6.45166e-3    2.62500e-2    0.246   0.0737
                       sod  muscl_rk3    200    3.80259e-3    1.65365e-2    0.230   0.0615
                       sod  muscl_rk3    400    2.09758e-3    1.04173e-2    0.201   0.0479
                       sod  muscl_rk3    800    1.15875e-3    6.56250e-3    0.177   0.0375
                       lax      hllc1    100    4.24184e-2    2.87855e-2    1.474   0.4421
                       lax      hllc1    200    3.11872e-2    2.03544e-2    1.532   0.4597
                       lax      hllc1    400    2.05075e-2    1.43927e-2    1.425   0.4275
                       lax      hllc1    800    1.39019e-2    1.01772e-2    1.366   0.4098
                       lax  muscl_rk3    100    2.07286e-2    2.87855e-2    0.720   0.2160
                       lax  muscl_rk3    200    1.45501e-2    1.81337e-2    0.802   0.2145
                       lax  muscl_rk3    400    8.46713e-3    1.14235e-2    0.741   0.1765
                       lax  muscl_rk3    800    5.10799e-3    7.19637e-3    0.710   0.1506
                 toro2_123      hllc1    100    3.19444e-2    2.93444e-2    1.089   0.3266
                 toro2_123      hllc1    200    2.19110e-2    2.07497e-2    1.056   0.3168
                 toro2_123      hllc1    400    1.52426e-2    1.46722e-2    1.039   0.3117
                 toro2_123      hllc1    800    1.01695e-2    1.03748e-2    0.980   0.2941
                 toro2_123  muscl_rk3    100    2.17256e-2    2.93444e-2    0.740   0.2221
                 toro2_123  muscl_rk3    200    1.26166e-2    1.84858e-2    0.682   0.1824
                 toro2_123  muscl_rk3    400    6.83191e-3    1.16453e-2    0.587   0.1397
                 toro2_123  muscl_rk3    800    3.62385e-3    7.33611e-3    0.494   0.1048
        toro3_strong_shock      hllc1    100    2.18529e-1    1.62725e-1    1.343   0.4029
        toro3_strong_shock      hllc1    200    1.74223e-1    1.15064e-1    1.514   0.4542
        toro3_strong_shock      hllc1    400    1.21567e-1    8.13627e-2    1.494   0.4482
        toro3_strong_shock      hllc1    800    8.15363e-2    5.75321e-2    1.417   0.4252
        toro3_strong_shock  muscl_rk3    100    1.43292e-1    1.62725e-1    0.881   0.2642
        toro3_strong_shock  muscl_rk3    200    9.86926e-2    1.02511e-1    0.963   0.2573
        toro3_strong_shock  muscl_rk3    400    5.69068e-2    6.45776e-2    0.881   0.2098
        toro3_strong_shock  muscl_rk3    800    3.37101e-2    4.06813e-2    0.829   0.1758
           toro4_two_shock      hllc1    100    8.44355e-1    7.51505e-1    1.124   0.3371
           toro4_two_shock      hllc1    200    5.86820e-1    5.31395e-1    1.104   0.3313
           toro4_two_shock      hllc1    400    3.95279e-1    3.75753e-1    1.052   0.3156
           toro4_two_shock      hllc1    800    2.76413e-1    2.65697e-1    1.040   0.3121
           toro4_two_shock  muscl_rk3    100    4.44916e-1    7.51505e-1    0.592   0.1776
           toro4_two_shock  muscl_rk3    200    2.86082e-1    4.73419e-1    0.604   0.1615
           toro4_two_shock  muscl_rk3    400    1.70839e-1    2.98235e-1    0.573   0.1364
           toro4_two_shock  muscl_rk3    800    1.12295e-1    1.87876e-1    0.598   0.1268

--- Monotone refinement (gated) and fitted order (reported, not gated) ---
  [PASS] sod:hllc1: eps decreases at every doubling (1.3801e-2, 9.0474e-3, 5.6580e-3, 3.5344e-3)
  [ -- ] sod:hllc1: fitted L1 order 0.657 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)
  [PASS] sod:muscl_rk3: eps decreases at every doubling (6.4517e-3, 3.8026e-3, 2.0976e-3, 1.1588e-3)
  [ -- ] sod:muscl_rk3: fitted L1 order 0.829 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)
  [PASS] lax:hllc1: eps decreases at every doubling (4.2418e-2, 3.1187e-2, 2.0508e-2, 1.3902e-2)
  [ -- ] lax:hllc1: fitted L1 order 0.543 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)
  [PASS] lax:muscl_rk3: eps decreases at every doubling (2.0729e-2, 1.4550e-2, 8.4671e-3, 5.1080e-3)
  [ -- ] lax:muscl_rk3: fitted L1 order 0.684 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)
  [PASS] toro2_123:hllc1: eps decreases at every doubling (3.1944e-2, 2.1911e-2, 1.5243e-2, 1.0169e-2)
  [ -- ] toro2_123:hllc1: fitted L1 order 0.548 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)
  [PASS] toro2_123:muscl_rk3: eps decreases at every doubling (2.1726e-2, 1.2617e-2, 6.8319e-3, 3.6238e-3)
  [ -- ] toro2_123:muscl_rk3: fitted L1 order 0.864 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)
  [PASS] toro3_strong_shock:hllc1: eps decreases at every doubling (2.1853e-1, 1.7422e-1, 1.2157e-1, 8.1536e-2)
  [ -- ] toro3_strong_shock:hllc1: fitted L1 order 0.479 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)
  [PASS] toro3_strong_shock:muscl_rk3: eps decreases at every doubling (1.4329e-1, 9.8693e-2, 5.6907e-2, 3.3710e-2)
  [ -- ] toro3_strong_shock:muscl_rk3: fitted L1 order 0.706 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)
  [PASS] toro4_two_shock:hllc1: eps decreases at every doubling (8.4436e-1, 5.8682e-1, 3.9528e-1, 2.7641e-1)
  [ -- ] toro4_two_shock:hllc1: fitted L1 order 0.540 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)
  [PASS] toro4_two_shock:muscl_rk3: eps decreases at every doubling (4.4492e-1, 2.8608e-1, 1.7084e-1, 1.1230e-1)
  [ -- ] toro4_two_shock:muscl_rk3: fitted L1 order 0.670 over N = [100, 200, 400, 800] (reported; no band — inventing one per test after the fact would be fitting)

--- Shock position vs the exact position (band: shock_position_cells cells) ---
  [PASS] sod:hllc1:N100 RightShock at x = 0.85595 vs exact 0.85043 (|dx| = 0.00552 = 0.55 cells <= 3)
  [PASS] sod:hllc1:N200 RightShock at x = 0.85342 vs exact 0.85043 (|dx| = 0.00299 = 0.60 cells <= 3)
  [PASS] sod:hllc1:N400 RightShock at x = 0.85197 vs exact 0.85043 (|dx| = 0.00154 = 0.62 cells <= 3)
  [PASS] sod:hllc1:N800 RightShock at x = 0.85120 vs exact 0.85043 (|dx| = 0.00077 = 0.62 cells <= 3)
  [PASS] sod:muscl_rk3:N100 RightShock at x = 0.85393 vs exact 0.85043 (|dx| = 0.00349 = 0.35 cells <= 3)
  [PASS] sod:muscl_rk3:N200 RightShock at x = 0.85205 vs exact 0.85043 (|dx| = 0.00162 = 0.32 cells <= 3)
  [PASS] sod:muscl_rk3:N400 RightShock at x = 0.85126 vs exact 0.85043 (|dx| = 0.00083 = 0.33 cells <= 3)
  [PASS] sod:muscl_rk3:N800 RightShock at x = 0.85086 vs exact 0.85043 (|dx| = 0.00043 = 0.35 cells <= 3)
  [PASS] lax:hllc1:N100 RightShock at x = 0.90507 vs exact 0.89669 (|dx| = 0.00837 = 0.84 cells <= 3)
  [PASS] lax:hllc1:N200 RightShock at x = 0.90096 vs exact 0.89669 (|dx| = 0.00426 = 0.85 cells <= 3)
  [PASS] lax:hllc1:N400 RightShock at x = 0.89892 vs exact 0.89669 (|dx| = 0.00223 = 0.89 cells <= 3)
  [PASS] lax:hllc1:N800 RightShock at x = 0.89777 vs exact 0.89669 (|dx| = 0.00108 = 0.86 cells <= 3)
  [PASS] lax:muscl_rk3:N100 RightShock at x = 0.90075 vs exact 0.89669 (|dx| = 0.00406 = 0.41 cells <= 3)
  [PASS] lax:muscl_rk3:N200 RightShock at x = 0.89900 vs exact 0.89669 (|dx| = 0.00231 = 0.46 cells <= 3)
  [PASS] lax:muscl_rk3:N400 RightShock at x = 0.89770 vs exact 0.89669 (|dx| = 0.00101 = 0.40 cells <= 3)
  [PASS] lax:muscl_rk3:N800 RightShock at x = 0.89726 vs exact 0.89669 (|dx| = 0.00057 = 0.46 cells <= 3)
  [ -- ] toro2_123: the exact solution contains no shock (p* = 1.8939e-3 is below both data pressures — two rarefactions), so there is nothing to gate here
  [PASS] toro3_strong_shock:hllc1:N100 RightShock at x = 0.79115 vs exact 0.78221 (|dx| = 0.00894 = 0.89 cells <= 3)
  [PASS] toro3_strong_shock:hllc1:N200 RightShock at x = 0.79026 vs exact 0.78221 (|dx| = 0.00805 = 1.61 cells <= 3)
  [PASS] toro3_strong_shock:hllc1:N400 RightShock at x = 0.78710 vs exact 0.78221 (|dx| = 0.00489 = 1.95 cells <= 3)
  [PASS] toro3_strong_shock:hllc1:N800 RightShock at x = 0.78480 vs exact 0.78221 (|dx| = 0.00259 = 2.07 cells <= 3)
  [PASS] toro3_strong_shock:muscl_rk3:N100 RightShock at x = 0.79044 vs exact 0.78221 (|dx| = 0.00823 = 0.82 cells <= 3)
  [PASS] toro3_strong_shock:muscl_rk3:N200 RightShock at x = 0.78710 vs exact 0.78221 (|dx| = 0.00489 = 0.98 cells <= 3)
  [PASS] toro3_strong_shock:muscl_rk3:N400 RightShock at x = 0.78469 vs exact 0.78221 (|dx| = 0.00248 = 0.99 cells <= 3)
  [PASS] toro3_strong_shock:muscl_rk3:N800 RightShock at x = 0.78348 vs exact 0.78221 (|dx| = 0.00127 = 1.01 cells <= 3)
  [PASS] toro4_two_shock:hllc1:N100 LeftShock at x = 0.43020 vs exact 0.42764 (|dx| = 0.00257 = 0.26 cells <= 3)
  [PASS] toro4_two_shock:hllc1:N100 RightShock at x = 0.83652 vs exact 0.82878 (|dx| = 0.00774 = 0.77 cells <= 3)
  [PASS] toro4_two_shock:hllc1:N200 LeftShock at x = 0.42935 vs exact 0.42764 (|dx| = 0.00171 = 0.34 cells <= 3)
  [PASS] toro4_two_shock:hllc1:N200 RightShock at x = 0.83281 vs exact 0.82878 (|dx| = 0.00403 = 0.81 cells <= 3)
  [PASS] toro4_two_shock:hllc1:N400 LeftShock at x = 0.42836 vs exact 0.42764 (|dx| = 0.00073 = 0.29 cells <= 3)
  [PASS] toro4_two_shock:hllc1:N400 RightShock at x = 0.83071 vs exact 0.82878 (|dx| = 0.00193 = 0.77 cells <= 3)
  [PASS] toro4_two_shock:hllc1:N800 LeftShock at x = 0.42802 vs exact 0.42764 (|dx| = 0.00038 = 0.30 cells <= 3)
  [PASS] toro4_two_shock:hllc1:N800 RightShock at x = 0.82979 vs exact 0.82878 (|dx| = 0.00101 = 0.81 cells <= 3)
  [PASS] toro4_two_shock:muscl_rk3:N100 LeftShock at x = 0.42969 vs exact 0.42764 (|dx| = 0.00206 = 0.21 cells <= 3)
  [PASS] toro4_two_shock:muscl_rk3:N100 RightShock at x = 0.83310 vs exact 0.82878 (|dx| = 0.00432 = 0.43 cells <= 3)
  [PASS] toro4_two_shock:muscl_rk3:N200 LeftShock at x = 0.42899 vs exact 0.42764 (|dx| = 0.00135 = 0.27 cells <= 3)
  [PASS] toro4_two_shock:muscl_rk3:N200 RightShock at x = 0.83090 vs exact 0.82878 (|dx| = 0.00213 = 0.43 cells <= 3)
  [PASS] toro4_two_shock:muscl_rk3:N400 LeftShock at x = 0.42809 vs exact 0.42764 (|dx| = 0.00045 = 0.18 cells <= 3)
  [PASS] toro4_two_shock:muscl_rk3:N400 RightShock at x = 0.82994 vs exact 0.82878 (|dx| = 0.00116 = 0.46 cells <= 3)
  [PASS] toro4_two_shock:muscl_rk3:N800 LeftShock at x = 0.42787 vs exact 0.42764 (|dx| = 0.00023 = 0.18 cells <= 3)
  [PASS] toro4_two_shock:muscl_rk3:N800 RightShock at x = 0.82938 vs exact 0.82878 (|dx| = 0.00060 = 0.48 cells <= 3)

--- Cost (recorded, not gated) ---
  [ -- ] 40 cases, 28.89 s of CPU in total, on host(s) {"linux-x86_64"}
  [ -- ] lax:hllc1:N100: 188 steps, 0.013 s, 69.7 us/step, 0.6973 us/cell-step [linux-x86_64]
  [ -- ] lax:hllc1:N200: 377 steps, 0.054 s, 143.3 us/step, 0.7166 us/cell-step [linux-x86_64]
  [ -- ] lax:hllc1:N400: 753 steps, 0.211 s, 280.7 us/step, 0.7018 us/cell-step [linux-x86_64]
  [ -- ] lax:hllc1:N800: 1505 steps, 0.796 s, 528.7 us/step, 0.6608 us/cell-step [linux-x86_64]
  [ -- ] lax:muscl_rk3:N100: 189 steps, 0.065 s, 344.3 us/step, 3.4433 us/cell-step [linux-x86_64]
  [ -- ] lax:muscl_rk3:N200: 377 steps, 0.239 s, 634.1 us/step, 3.1703 us/cell-step [linux-x86_64]
  [ -- ] lax:muscl_rk3:N400: 753 steps, 0.932 s, 1237.6 us/step, 3.0939 us/cell-step [linux-x86_64]
  [ -- ] lax:muscl_rk3:N800: 1505 steps, 3.538 s, 2350.8 us/step, 2.9385 us/cell-step [linux-x86_64]
  [ -- ] sod:hllc1:N100: 108 steps, 0.007 s, 64.1 us/step, 0.6406 us/cell-step [linux-x86_64]
  [ -- ] sod:hllc1:N200: 217 steps, 0.028 s, 129.9 us/step, 0.6493 us/cell-step [linux-x86_64]
  [ -- ] sod:hllc1:N400: 436 steps, 0.081 s, 186.1 us/step, 0.4651 us/cell-step [linux-x86_64]
  [ -- ] sod:hllc1:N800: 875 steps, 0.457 s, 522.2 us/step, 0.6528 us/cell-step [linux-x86_64]
  [ -- ] sod:muscl_rk3:N100: 108 steps, 0.036 s, 337.5 us/step, 3.3747 us/cell-step [linux-x86_64]
  [ -- ] sod:muscl_rk3:N200: 217 steps, 0.138 s, 636.3 us/step, 3.1813 us/cell-step [linux-x86_64]
  [ -- ] sod:muscl_rk3:N400: 437 steps, 0.546 s, 1248.9 us/step, 3.1223 us/cell-step [linux-x86_64]
  [ -- ] sod:muscl_rk3:N800: 875 steps, 2.166 s, 2475.0 us/step, 3.0938 us/cell-step [linux-x86_64]
  [ -- ] toro2_123:hllc1:N100: 104 steps, 0.007 s, 69.9 us/step, 0.6993 us/cell-step [linux-x86_64]
  [ -- ] toro2_123:hllc1:N200: 207 steps, 0.027 s, 130.2 us/step, 0.6512 us/cell-step [linux-x86_64]
  [ -- ] toro2_123:hllc1:N400: 413 steps, 0.124 s, 299.2 us/step, 0.7481 us/cell-step [linux-x86_64]
  [ -- ] toro2_123:hllc1:N800: 825 steps, 0.495 s, 600.4 us/step, 0.7505 us/cell-step [linux-x86_64]
  [ -- ] toro2_123:muscl_rk3:N100: 104 steps, 0.037 s, 354.8 us/step, 3.5478 us/cell-step [linux-x86_64]
  [ -- ] toro2_123:muscl_rk3:N200: 207 steps, 0.151 s, 729.6 us/step, 3.6482 us/cell-step [linux-x86_64]
  [ -- ] toro2_123:muscl_rk3:N400: 413 steps, 0.571 s, 1383.7 us/step, 3.4591 us/cell-step [linux-x86_64]
  [ -- ] toro2_123:muscl_rk3:N800: 825 steps, 2.232 s, 2705.8 us/step, 3.3822 us/cell-step [linux-x86_64]
  [ -- ] toro3_strong_shock:hllc1:N100: 159 steps, 0.011 s, 68.4 us/step, 0.6845 us/cell-step [linux-x86_64]
  [ -- ] toro3_strong_shock:hllc1:N200: 320 steps, 0.045 s, 140.5 us/step, 0.7023 us/cell-step [linux-x86_64]
  [ -- ] toro3_strong_shock:hllc1:N400: 641 steps, 0.173 s, 270.3 us/step, 0.6757 us/cell-step [linux-x86_64]
  [ -- ] toro3_strong_shock:hllc1:N800: 1282 steps, 0.711 s, 554.9 us/step, 0.6937 us/cell-step [linux-x86_64]
  [ -- ] toro3_strong_shock:muscl_rk3:N100: 160 steps, 0.055 s, 343.5 us/step, 3.4353 us/cell-step [linux-x86_64]
  [ -- ] toro3_strong_shock:muscl_rk3:N200: 321 steps, 0.203 s, 632.0 us/step, 3.1601 us/cell-step [linux-x86_64]
  [ -- ] toro3_strong_shock:muscl_rk3:N400: 642 steps, 0.850 s, 1324.5 us/step, 3.3113 us/cell-step [linux-x86_64]
  [ -- ] toro3_strong_shock:muscl_rk3:N800: 1284 steps, 3.482 s, 2711.6 us/step, 3.3895 us/cell-step [linux-x86_64]
  [ -- ] toro4_two_shock:hllc1:N100: 263 steps, 0.027 s, 103.5 us/step, 1.0346 us/cell-step [linux-x86_64]
  [ -- ] toro4_two_shock:hllc1:N200: 525 steps, 0.066 s, 126.3 us/step, 0.6315 us/cell-step [linux-x86_64]
  [ -- ] toro4_two_shock:hllc1:N400: 1049 steps, 0.241 s, 230.1 us/step, 0.5752 us/cell-step [linux-x86_64]
  [ -- ] toro4_two_shock:hllc1:N800: 2098 steps, 1.134 s, 540.7 us/step, 0.6758 us/cell-step [linux-x86_64]
  [ -- ] toro4_two_shock:muscl_rk3:N100: 263 steps, 0.080 s, 302.4 us/step, 3.0244 us/cell-step [linux-x86_64]
  [ -- ] toro4_two_shock:muscl_rk3:N200: 525 steps, 0.346 s, 659.2 us/step, 3.2958 us/cell-step [linux-x86_64]
  [ -- ] toro4_two_shock:muscl_rk3:N400: 1049 steps, 1.421 s, 1354.7 us/step, 3.3868 us/cell-step [linux-x86_64]
  [ -- ] toro4_two_shock:muscl_rk3:N800: 2098 steps, 7.096 s, 3382.3 us/step, 4.2279 us/cell-step [linux-x86_64]

RESULT: FAIL — 15 declared band(s) broken:
  - lax:hllc1:N100: eps = 4.241835e-2 <= band 2.878548e-2 (= 0.3 x Dr 0.95952 x N^-0.5) 
  - lax:hllc1:N200: eps = 3.118720e-2 <= band 2.035441e-2 (= 0.3 x Dr 0.95952 x N^-0.5) 
  - lax:hllc1:N400: eps = 2.050751e-2 <= band 1.439274e-2 (= 0.3 x Dr 0.95952 x N^-0.5) 
  - lax:hllc1:N800: eps = 1.390190e-2 <= band 1.017720e-2 (= 0.3 x Dr 0.95952 x N^-0.5) 
  - toro2_123:hllc1:N100: eps = 3.194436e-2 <= band 2.934444e-2 (= 0.3 x Dr 0.97815 x N^-0.5) 
  - toro2_123:hllc1:N200: eps = 2.191100e-2 <= band 2.074965e-2 (= 0.3 x Dr 0.97815 x N^-0.5) 
  - toro2_123:hllc1:N400: eps = 1.524263e-2 <= band 1.467222e-2 (= 0.3 x Dr 0.97815 x N^-0.5) 
  - toro3_strong_shock:hllc1:N100: eps = 2.185291e-1 <= band 1.627254e-1 (= 0.3 x Dr 5.42418 x N^-0.5) 
  - toro3_strong_shock:hllc1:N200: eps = 1.742230e-1 <= band 1.150642e-1 (= 0.3 x Dr 5.42418 x N^-0.5) 
  - toro3_strong_shock:hllc1:N400: eps = 1.215667e-1 <= band 8.136268e-2 (= 0.3 x Dr 5.42418 x N^-0.5) 
  - toro3_strong_shock:hllc1:N800: eps = 8.153625e-2 <= band 5.753210e-2 (= 0.3 x Dr 5.42418 x N^-0.5) 
  - toro4_two_shock:hllc1:N100: eps = 8.443555e-1 <= band 7.515054e-1 (= 0.3 x Dr 25.05018 x N^-0.5) 
  - toro4_two_shock:hllc1:N200: eps = 5.868200e-1 <= band 5.313946e-1 (= 0.3 x Dr 25.05018 x N^-0.5) 
  - toro4_two_shock:hllc1:N400: eps = 3.952793e-1 <= band 3.757527e-1 (= 0.3 x Dr 25.05018 x N^-0.5) 
  - toro4_two_shock:hllc1:N800: eps = 2.764131e-1 <= band 2.656973e-1 (= 0.3 x Dr 25.05018 x N^-0.5)
```

</details>
