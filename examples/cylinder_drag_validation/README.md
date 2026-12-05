# Cylinder Drag Re=20

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** published benchmark (Schaefer & Turek DFG 2D-1)

![validation comparison](plots/validation.png)

Schaefer-Turek DFG 2D-1 flow around a cylinder at Re = 20, ghost-cell IBM, marker-integrated drag. Measured **Cd 5.6312 vs reference 5.5795, 0.93% error, peak-to-peak 0.19% over the averaging window, PASS**.

## Pass band

Relative Cd error `<= 5%` against `cd_ref = 5.5795` and Cd peak-to-peak over the averaging window `<= 2%` (`tol_rel` / `steady_ptp_tol` in `config.toml`). Both must hold or the binary exits non-zero; the binary waits for the drag to plateau, so a transient pass-through value is not accepted. The lift coefficient is printed against the DFG `cl_ref = 0.0106` but is **not** gated — the published 2D-1 lift series is not a converged reference at this resolution.

## Where this is weak

One steady, low-Re, 2-D immersed-boundary drag point with a first-order staircase/ghost-cell geometry error. It does not prove moving-body FSI, high-Re shedding, wall modelling, or general industrial IBM accuracy.

## Run it

```bash
cargo run --release -p dev_field_efvm --example cylinder_drag_validation -- \
  examples/cylinder_drag_validation/config.toml
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
