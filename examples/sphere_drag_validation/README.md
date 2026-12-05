# Sphere Drag Re=20

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** empirical correlation (Schiller & Naumann 1935; cross-checked against Clift, Grace & Weber 1978 = 2.735)

![validation comparison](plots/validation.png)

A live 3-D Navier-Stokes solve past a `cfd_ibm::Sphere` at Re = 20 on a D/dx = 12 grid, with the marker-integrated drag averaged over a converged window. Measured **Cd 2.5402 vs the Schiller-Naumann correlation 2.6095, 2.66% error (tolerance 5.0%), and a Cd peak-to-peak of 2.65% over the averaging window (steady gate 3.0%) — PASS**.

## Pass band

`tol_rel = 5%` on Cd against 2.6095, and `steady_ptp_tol = 3%` on the Cd peak-to-peak over the last 20% of the run (the anti-transient gate). Both in `[validation]` in `config.toml`.

## Convergence evidence (reported, not gated)

The Cd peak-to-peak gate establishes that the *force* stopped moving, not that
the *field* did. This case now also reports `cfd_output`'s steady-state density
residual — the RMS of `Δρ` over fluid cells between samples — as orders of
reduction:

```
# density residual (reported, not gated): 1.31 orders of RMS d(rho) reduction over 59 samples, every 50 completed steps
#   first 1.8307e-3 at step 100  ->  last 9.0392e-5 at step 3000
```

**1.31 orders**, against the three that Kitamura & Shima's steady-state
criterion asks for, and on a case whose drag peak-to-peak (2.65 %) is already
inside its 3 % gate by only a tenth of a percent. Taken together these say the
same thing the Cd ladder in `config.toml` says: at D/dx = 12 this point is
converging but not converged, and it is a weaker steady state than the
cylinder's (1.88 orders at a 0.19 % plateau). The residual is reported and not
gated — a staircased ghost-cell IBM puts a geometry-induced floor under the
global residual that cannot be separated from the physics on this case alone,
and a band invented without that separation would be a number dressed as
evidence.

Adding the probe does not touch `CfdState`, and the gated numbers are unchanged
by it: on the tree this branch forked from, the probe build reproduced Cd
2.5402 / 2.66 % / ptp 2.65 % exactly, the values recorded above.

**The numbers above have since moved, for an unrelated reason, and are left as
they are rather than re-baselined.** `cfd_solver` on today's main now assembles
the shear work and the Fourier conduction flux into one conservative viscous
energy flux (landed 2026-12-05, after this branch forked). Re-running this case
on the rebased tree gives **Cd 2.5413 (2.61 %), ptp 2.57 %, density residual
1.31 orders — PASS, no band touched**; the per-step staircase force moves in
the fourth digit from the very first step (11.4663 -> 11.4555 at step 0), which
is that change and not this probe. Whoever next re-runs the `full` validation
set should update the headline numbers with their own evidence.

## Where this is weak

A first-order staircase/ghost-cell IBM: Cd converges toward the correlation monotonically FROM BELOW with resolution (2.154 at D/dx = 8, 2.316 at 10, 2.540 at 12, 2.600 at 14 — the ladder is in the config header), so the committed D/dx = 12 point is on a converging-but-unconverged grid. The reference is an empirical fit, not an experiment. Heavy: ~9000 explicit steps on 144x72x72.

## Run it

```bash
cargo run --release -p dev_field_efvm --example sphere_drag_validation -- \
  examples/sphere_drag_validation/config.toml
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
