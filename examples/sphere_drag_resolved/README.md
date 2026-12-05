# Sphere Surface-Load Handoff

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** analytical (exact sphere volume, Archimedes' principle)

![validation comparison](plots/validation.png)

The cut-cell embedded-boundary integrator turns an analytic pressure field into the net force on a `cfd_ibm::Sphere`, checked against two closed-form answers at D/dx = 16. Measured **solid volume error 0.10%, uniform-pressure null-force residual 4.3e-12, Archimedes buoyancy error 0.58% — all PASS**. Re-run 2026-12-05 under the full Newtonian viscous stress (mini-1, aarch64-apple-darwin, 0.22 s) and **every digit reproduced**: this case performs no flow solve, so the momentum stress model cannot reach it, and the re-run is the evidence for that rather than an argument for it.

## Pass band

`tol_volume = 2%`, `tol_uniform_ratio = 2.0e-2`, `tol_buoyancy = 5%` (`[validation]` in `config.toml`), set from the 8^3-quadrature cut-cell metrics at D/dx = 16.

## Where this is weak

No flow solve: this gates geometry, quadrature and the pressure-to-force handoff on static analytic fields. The Cd(Re) line it prints is explicitly informational and is NOT gated here — the live 3-D drag gate is `sphere_drag_validation`.

Said the other way round, which is the way that matters: because this case never calls `assemble_viscous`, it gives the viscous operator **zero coverage**. Its immunity to the 2026-12-05 stress fix is a statement about its coverage, not about the fix being safe.

## Run it

```bash
cargo run --release -p dev_field_efvm --example sphere_drag_resolved -- \
  examples/sphere_drag_resolved/config.toml
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
