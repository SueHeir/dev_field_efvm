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
- [x] **S2** reduced to one case; matrix / ladder / residual-search machinery deleted.
- [x] **S3** bands and relations fixed in README.md §3 and §5, with Anderson2006
      equation numbers, and committed (`0808878`) **before** the run.
- [x] **S4** release build + 12 unit tests on mini-1 / mini-2 via `mac-run`.
- [x] **S5** the one case run on mini-1; per-case JSON written the moment the run ended.
- [x] **S6** `sweep.py` regenerated `plots/validation.png` and `RESULTS.md`: 8/8 bands PASS.
- [x] **S7** committed and pushed.

## Outcome

**PASS — 8/8 bands, one gated case.** M₁ = 3, θ = 20°, n_x = 64, 8000 fixed RK3
steps, 7.9 s wall on mini-1.

| | measured | exact (Anderson2006) | error |
|---|---|---|---|
| β | 37.7864° | 37.7636° (Eq. 2.16) | **+0.0228°** |
| p₂/p₁ | 3.77150 | 3.77126 (Eq. 2.1) | +0.006 % |
| ρ₂/ρ₁ | 2.41898 | 2.41807 (Eq. 2.3) | +0.038 % |
| M₂ | 1.99470 | 1.99413 (Eqs. 2.6/2.8) | +0.029 % |

**The shock did steady inside the fixed budget**, so the "not converged in N
steps" branch of the goal did not fire. β moved by 1.49e-05° over the last
quarter of the run — four orders below the 0.175° spread of the extraction
itself. The density residual separately floored at 2.633e-04 of its first-step
value at step 1836 and never reached a 1e-4 drop, which is reported and
deliberately not gated: the run had no residual target.

Two things worth carrying forward:

* **The honest bar on β is 0.175°, not 0.0228°** — the detector's own spread
  over its settings exceeds the error being quoted. Said in RESULTS.md and
  README §6.3, and it is why band B1 was sized to the detector.
* **Δβ = +0.0228° reproduces `-retry2`'s `grid_n64` to four decimals** (+0.0228°),
  and the residual floor reproduces to 2.633e-04 at step 1836, on a different
  stopping rule and a 19× shorter run. The third attempt's numbers were real;
  only its report was missing.

See [RESULTS.md](RESULTS.md) for the full table and [README.md](README.md) §6
for what this does **not** show — above all that one unrefined grid supports no
grid-convergence claim whatsoever.
