# bench_oblique_shock — STATUS

Written **before the first build of this attempt** (2026-12-05), and updated in place as
each stage lands, so that a silent death leaves the state of the attempt on disk rather
than nothing. Three previous attempts at this gate
(`cfd-efvm-oblique-shock-wedge`, `-retry`, `-retry2`) ended with no status line.

## What this attempt is

Goal `cfd-efvm-oblique-shock-one-point`: the fourth and **deliberately smallest**
decomposition. Exactly **one** gated case, one coarse grid, one fixed step budget:

| | |
|---|---|
| case | `onepoint_m3_t20_n64` |
| M₁ | 3 |
| θ (wedge half-angle) | 20° |
| grid | n_x = 64 (one coarse resolution, unrefined) |
| step budget | **fixed, 8000 RK3 steps** — no residual-target search, no bisection |
| gated quantities | β from the density gradient; p₂/p₁, ρ₂/ρ₁, M₂ behind the shock |
| reference | exact θ–β–M + normal-shock relations, Anderson, *Modern Compressible Flow*, 3rd ed. (2003) / *Fundamentals of Aerodynamics* 2006-era printings, by equation number |
| evidence tier | Analytical |

Explicitly **out of scope** for this attempt, and deliberately deleted from the
code inherited from `-retry2`: the Mach–θ matrix, the grid ladder, the
near-detachment point, the residual-convergence stopping test, and the
wall-clock cap.

If the fixed budget does not reach a steady shock, the residual history, the
measured β drift and "not converged in N steps" **is** the deliverable.

## Stage log

Checked only once the stage has actually happened. Anything still unchecked when
this file is read is, by construction, what did not happen.

- [x] **S0** STATUS.md written, before any build of this attempt.
- [x] **S1** inherited `-retry2` code fast-forwarded onto this branch (commit `3d5769c`).
- [ ] **S2** reduce to one case; delete matrix / ladder / residual-search machinery.
- [ ] **S3** bands and relations fixed in README.md, with citations, **before** the run.
- [ ] **S4** release build on a Mac mini via `mac-run`.
- [ ] **S5** the one case run; per-case JSON written the moment the run ended.
- [ ] **S6** `sweep.py` regenerates plots and emits PASS/FAIL into RESULTS.md.
- [ ] **S7** committed and pushed.

## Outcome

Not yet known. This line is rewritten by the final commit of the attempt with
the measured result, PASS or FAIL or not-converged, whichever it turns out to be.
