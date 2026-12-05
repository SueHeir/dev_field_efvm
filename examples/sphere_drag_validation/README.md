# Sphere Drag Re=20

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** empirical correlation (Schiller & Naumann 1935; cross-checked against Clift, Grace & Weber 1978 = 2.735)

![validation comparison](plots/validation.png)

A live 3-D Navier-Stokes solve past a `cfd_ibm::Sphere` at Re = 20 on a D/dx = 12 grid, with the marker-integrated drag averaged over a converged window. Measured **Cd 2.5402 vs the Schiller-Naumann correlation 2.6095, 2.66% error (tolerance 5.0%), and a Cd peak-to-peak of 2.65% over the averaging window (steady gate 3.0%) — PASS**.

## Pass band

`tol_rel = 5%` on Cd against 2.6095, and `steady_ptp_tol = 3%` on the Cd peak-to-peak over the last 20% of the run (the anti-transient gate). Both in `[validation]` in `config.toml`.

## Where this is weak

A first-order staircase/ghost-cell IBM: Cd converges toward the correlation monotonically FROM BELOW with resolution (2.154 at D/dx = 8, 2.316 at 10, 2.540 at 12, 2.600 at 14 — the ladder is in the config header), so the committed D/dx = 12 point is on a converging-but-unconverged grid. The reference is an empirical fit, not an experiment. Heavy: ~9000 explicit steps on 144x72x72.

## Run it

```bash
cargo run --release -p dev_field_efvm --example sphere_drag_validation -- \
  examples/sphere_drag_validation/config.toml
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
