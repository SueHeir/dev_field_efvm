| M | Billig Δ/R | R/Δx=10 | R/Δx=20 | R/Δx=40 | R/Δx=80 | p (coarse/fine) | Richardson Δ/R | GCI | finest err | Richardson err | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.5168 | 0.7475 | 0.6601 | 0.7143 | 0.6901 | nan / nan | nan | nan% | +33.53% | +nan% | **WITHHELD** |
| 6 | 0.4395 | 0.6369 | 0.5532 | 0.6067 | 0.5827 | nan / nan | nan | nan% | +32.58% | +nan% | **WITHHELD** |
| 8 | 0.4152 | 0.6307 | 0.5767 | 0.5626 | 0.5392 | 1.94 / -0.74 | 0.5979 | -13.6% | +29.85% | +43.98% | **WITHHELD** |

Steadiness and carbuncle diagnostics on the finest grid (R/Δx = 80). The roughness threshold is **not** a constant and **not** an estimate: it is 5 x each case's own measured locator quantisation floor, where the floor is the same reduction evaluated on a synthetic front that is smooth by construction and carries that case's own measured standoff, curvature, jump and captured thickness.

| M | steady | stop | flow-throughs | ptp | drift | osc | rough [cells] | floor [cells] | rough/floor | derived tol | asym [cells] | front width [cells] | steps | wall [s] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | False | `wall_cap` | 9.3 | 4.9e-03 | 5.3e-03 | 2.9e-03 | 0.849 | 0.127 | 6.67x | 0.636 | 4.454 | 1.37 | 25652 | 3600 |
| 6 | False | `wall_cap` | 9.9 | 1.6e-03 | 2.0e-03 | 5.6e-04 | 4.151 | 0.128 | 32.49x | 0.639 | 7.016 | 1.41 | 25964 | 3600 |
| 8 | False | `wall_cap` | 10.1 | 3.0e-03 | 3.4e-03 | 2.1e-03 | 4.247 | 0.130 | 32.67x | 0.650 | 7.803 | 1.37 | 25702 | 3600 |

Every row above, and every row of every table in this file, was measured on **Elizabeths-Mac-Mini-2** (`aarch64-macos`) in one `mac-run` job. `sweep.py graph` refuses to emit this file at all if the case rows disagree about the host.

Carbuncle diagnostics on **every** rung, which is where the interesting behaviour is. `rough/floor` is the row-to-row roughness divided by THAT CASE's own measured locator quantisation floor, so it is a signal-to-noise ratio and is comparable across resolutions; the flag fires at 5x. `asym` is the front's `+y` against its exact mirror row, flagged above 0.5 cell, and it has no quantisation floor to subtract because the two rows are located identically:

| M | R/Δx | cells/D | rough [cells] | floor [cells] | rough/floor | derived tol | asym [cells] | front width [cells] | CARBUNCLE |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 10 | 20 | 0.097 | 0.079 | **1.24x** | 0.393 | **0.000** | 1.17 | **CLEAN** |
| 4 | 20 | 40 | 0.241 | 0.108 | **2.24x** | 0.538 | **0.000** | 1.19 | **CLEAN** |
| 4 | 40 | 80 | 0.734 | 0.124 | **5.90x** | 0.622 | **1.820** | 1.25 | **SUSPECT** |
| 4 | 80 | 160 | 0.849 | 0.127 | **6.67x** | 0.636 | **4.454** | 1.37 | **SUSPECT** |
| 6 | 10 | 20 | 0.107 | 0.085 | **1.27x** | 0.424 | **0.000** | 1.17 | **CLEAN** |
| 6 | 20 | 40 | 0.465 | 0.129 | **3.61x** | 0.643 | **0.043** | 1.19 | **CLEAN** |
| 6 | 40 | 80 | 0.577 | 0.136 | **4.26x** | 0.678 | **2.762** | 1.28 | **SUSPECT** |
| 6 | 80 | 160 | 4.151 | 0.128 | **32.49x** | 0.639 | **7.016** | 1.41 | **SUSPECT** |
| 8 | 10 | 20 | 0.338 | 0.114 | **2.98x** | 0.568 | **0.173** | 1.16 | **CLEAN** |
| 8 | 20 | 40 | 0.480 | 0.129 | **3.73x** | 0.643 | **0.867** | 1.20 | **SUSPECT** |
| 8 | 40 | 80 | 0.513 | 0.134 | **3.83x** | 0.670 | **2.717** | 1.25 | **SUSPECT** |
| 8 | 80 | 160 | 4.247 | 0.130 | **32.67x** | 0.650 | **7.803** | 1.37 | **SUSPECT** |

Full per-grid steadiness ladder (all four grids, primary scheme):

| M | R/Δx=10 | R/Δx=20 | R/Δx=40 | R/Δx=80 |
|---|---|---|---|---|
| 4 | STEADY `plateau` 12 ft, ptp 1.5e-03 | STEADY `plateau` 13 ft, ptp 1.4e-03 | STEADY `plateau` 13 ft, ptp 1.4e-03 | UNSTEADY `wall_cap` 9 ft, ptp 4.9e-03 |
| 6 | STEADY `plateau` 10 ft, ptp 1.5e-03 | STEADY `plateau` 13 ft, ptp 1.5e-03 | STEADY `plateau` 18 ft, ptp 1.4e-03 | UNSTEADY `wall_cap` 10 ft, ptp 1.6e-03 |
| 8 | STEADY `plateau` 17 ft, ptp 1.4e-03 | STEADY `plateau` 97 ft, ptp 1.5e-03 | STEADY `plateau` 17 ft, ptp 1.4e-03 | UNSTEADY `wall_cap` 10 ft, ptp 3.0e-03 |

Settling, measured per rung. `plateau ft` is where the peak-to-peak gate was first met past the 10-flow-through floor; the two ratios compare the median over the second half of the post-floor record to the median over the first half, so a value near or above 0.7 means the quantity is **not decaying**. `CUT-SHORT` means the case stopped at or before the floor, so there is no post-floor record and the ratios are undefined -- that is 'unknown', not 'will never settle':

| M | R/Δx | stop | ft run | plateau ft | osc ratio | resid ratio | osc e-fold [ft] | projected ft | classification |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 10 | `plateau` | 12.0 | 12.0 | 0.62 | 0.49 | 2 | — | **PLATEAU** |
| 4 | 20 | `plateau` | 13.0 | 13.0 | 0.39 | 0.52 | 2 | — | **PLATEAU** |
| 4 | 40 | `plateau` | 13.2 | 13.2 | 0.82 | 0.28 | 8 | — | **PLATEAU** |
| 4 | 80 | `wall_cap` | 9.3 | — | — | — | — | — | **CUT-SHORT** |
| 6 | 10 | `plateau` | 10.5 | 10.5 | — | — | — | — | **PLATEAU** |
| 6 | 20 | `plateau` | 12.6 | 12.6 | 0.42 | 0.62 | 1 | — | **PLATEAU** |
| 6 | 40 | `plateau` | 18.2 | 18.2 | 0.13 | 0.19 | 2 | — | **PLATEAU** |
| 6 | 80 | `wall_cap` | 9.9 | — | — | — | — | — | **CUT-SHORT** |
| 8 | 10 | `plateau` | 16.7 | 16.7 | 0.41 | 0.11 | 4 | — | **PLATEAU** |
| 8 | 20 | `plateau` | 96.9 | 96.9 | 0.26 | 0.27 | 32 | — | **PLATEAU** |
| 8 | 40 | `plateau` | 17.3 | 17.3 | 0.19 | 0.25 | 2 | — | **PLATEAU** |
| 8 | 80 | `wall_cap` | 10.1 | — | — | — | — | — | **CUT-SHORT** |

Scheme cross-check at R/Δx = 40 (`Δ_meas/Δ_Billig − 1`). The cross-checks run at **M = 6 only**, not at every Mach number of the ladder: four more R/Δx = 40 processes would compete for memory bandwidth with the R/Δx = 80 rungs that are already the cases at risk of their hard wall cap. The Mach numbers with no column here were not cross-checked, which is different from being cross-checked and failing:

| scheme | M = 6 |
|---|---|
| `hllc_fo` | +38.06% ⚠ |
| `rusanov_fo` | +39.74% |
| `hllc_muscl` | **NONPHYSICAL  (negative or non-finite state)** |

A cross-check with no number did **not** go unrun: it produced no case row because the run ended before writing one, and the reason above is that run's own last status line. `data/crosschecks.csv` carries the same rows.

This table is the no-slip sweep of 2026-12-05. `hllc_muscl` was run again on 2026-12-31 with limited second-order slopes and a free-slip wall: it stays physical but does not settle. See "The second-order cross-check, run again 2026-12-31" in the README.
