# Cylinder Drag Re=20

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** published benchmark (Schaefer & Turek DFG 2D-1)

![validation comparison](plots/validation.png)

Schaefer-Turek DFG 2D-1 flow around a cylinder at Re = 20, ghost-cell IBM, marker-integrated drag. Measured **Cd 5.6312 vs reference 5.5795, 0.93% error, PASS** (carried over from the previously committed run).

## Pass band

Relative Cd error and a flat steady plateau, with lift as a diagnostic; see `[validation]` in `config.toml` for the numbers. The binary waits for the drag to plateau — a transient pass-through value is not accepted.

## Where this is weak

One steady, low-Re, 2-D immersed-boundary drag point with a first-order staircase/ghost-cell geometry error. It does not prove moving-body FSI, high-Re shedding, wall modelling, or general industrial IBM accuracy.

## Run it

```bash
cargo run --release -p dev_field_efvm --bin cylinder_drag_validation -- \
  examples/cylinder_drag_validation/config.toml
```

Membership, references and bands for the whole set are declared in [`validation/manifest.toml`](../../validation/manifest.toml); [`examples/VALIDATION.md`](../VALIDATION.md) is the index.
