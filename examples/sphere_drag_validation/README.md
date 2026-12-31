# Sphere Drag Re=20

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** empirical correlation (Schiller & Naumann 1935; cross-checked against Clift, Grace & Weber 1978 = 2.735)

![validation comparison](plots/validation.png)

**The gate PASSES at 13100 RK substeps.** Run 2026-12-26 (x86_64 Linux, one core of a busy machine, 15742 s): Cd 2.5123 vs 2.6095, 3.73% error (tolerance 5.0%), and a Cd peak-to-peak of **0.81% (steady gate 3.0%)**. Only the run length changed; the bands did not. At 9000 substeps the gate failed on steadiness on 2026-12-25: Cd 2.5269 (3.16%), peak-to-peak 3.04%. The start-up ripple has now decayed, and the settled drag is further from the correlation than the unsettled mean was. The longer run became necessary with `995ab9be`, which added the missing conduction term to the diffusive time-step limit, so that a fixed number of substeps covers less physical time. A study of gas crossing immersed curved walls is under way and may move this result.

A live 3-D Navier-Stokes solve past a `field_efvm_ibm::Sphere` at Re = 20 on a D/dx = 12 grid, with the marker-integrated drag averaged over a converged window. Re-run 2026-12-05 under the full Newtonian viscous stress (macos-arm64-a, aarch64-apple-darwin, 2983 s). Measured **Cd 2.5413 vs the Schiller-Naumann correlation 2.6095, 2.61% error (tolerance 5.0%), and a Cd peak-to-peak of 2.57% over the averaging window (steady gate 3.0%) — PASS**, plus a reported-but-not-gated steady-state density residual of 1.31 orders of RMS d(rho) reduction over 59 samples (1.8254e-3 at step 100 -> 8.8677e-5 at step 3000) — the same 1.31 `main`'s index row already quoted, so unlike the cylinder's residual this one had not gone stale. An independent run on `main` reported exactly these three drag digits (2.5413 / 2.61% / 2.57%) before this one and asked for whoever re-ran the `full` set next to land them with evidence; this is that evidence, and it means the value is reproduced rather than single-sourced. The previous operator `tau_ij = mu du_i/dx_j` gave Cd 2.5402 / 2.66% / ptp 2.65% against the same reference and the same bands, so the stress model moved this gate by **+0.0011 in Cd (+0.04%)** — one sixtieth of its own 2.57% window ripple. On this case the number is therefore unchanged *within the gate's own steadiness*, and this run is not evidence that the operator change is invisible, only that this gate cannot see something that small.

## Pass band

`tol_rel = 5%` on Cd against 2.6095, and `steady_ptp_tol = 3%` on the Cd peak-to-peak over the last 20% of the run (the anti-transient gate). Both in `[validation]` in `config.toml`.

## Where this is weak

A first-order staircase/ghost-cell IBM: Cd converges toward the correlation monotonically FROM BELOW with resolution (2.154 at D/dx = 8, 2.316 at 10, 2.540 at 12, 2.600 at 14 — the ladder is in the config header), so the committed D/dx = 12 point is on a converging-but-unconverged grid. The reference is an empirical fit, not an experiment. The settled Cd at D/dx = 12 is 2.512; the ladder was measured before the time-step and stress changes and was not re-run. Heavy: 13100 RK substeps on 144x72x72.

Three further weaknesses, named by the 2026-12-05 viscous revalidation:

1. **The 2.57% window ripple of that run was coarser than the effect under test.** The stress change moved Cd by 0.04%. Any conclusion about the viscous operator drawn from THIS gate is therefore below its own noise floor; a sharper test needs a longer or better-absorbed plateau, not a tighter tolerance on the same run.
2. **The drag integrand is not the solver's stress tensor.** `field_efvm_ibm::compute_marker_loadings` uses `mu * u_tangential / sample_offset * A`, a one-sided wall-shear estimate from one trilinear probe a cell off the wall. It never forms `tau . n`, so neither the transpose nor the `-2/3 mu div(u)` term appears in the force; they enter only through the flow field.
3. **Serial only.** This gate runs on one rank; no multi-rank Cd is established here.

## Run it

```bash
cargo run --release -p dev_field_efvm --example sphere_drag_validation -- \
  examples/sphere_drag_validation/config.toml
```

Membership, references and bands for the whole set are declared in [`validation/manifest.toml`](../../validation/manifest.toml); [`examples/VALIDATION.md`](../VALIDATION.md) is the index.
