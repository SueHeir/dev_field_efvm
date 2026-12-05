# Cylinder Drag Re=20

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** published benchmark (Schaefer & Turek DFG 2D-1)

![validation comparison](plots/validation.png)

Schaefer-Turek DFG 2D-1 flow around a cylinder at Re = 20, ghost-cell IBM, marker-integrated drag. Measured **Cd 5.6312 vs reference 5.5795, 0.93% error, peak-to-peak 0.19% over the averaging window, PASS**.

## Pass band

Relative Cd error `<= 5%` against `cd_ref = 5.5795` and Cd peak-to-peak over the averaging window `<= 2%` (`tol_rel` / `steady_ptp_tol` in `config.toml`). Both must hold or the binary exits non-zero; the binary waits for the drag to plateau, so a transient pass-through value is not accepted. The lift coefficient is printed against the DFG `cl_ref = 0.0106` but is **not** gated — the published 2D-1 lift series is not a converged reference at this resolution.

## Convergence evidence (reported, not gated)

The Cd peak-to-peak gate says the *force* stopped moving. It does not say the
*field* did, and those are different claims — a drag coefficient can sit flat
while a wake is still filling in. This case now also reports
`cfd_output`'s steady-state density residual, the RMS of `Δρ` over fluid cells
between samples, as orders of reduction:

```
# density residual (reported, not gated): 1.88 orders of RMS d(rho) reduction over 145 samples, every 100 completed steps
#   first 1.1169e-2 at step 200  ->  last 1.4701e-4 at step 14600
```

**1.88 orders is not three**, and that is worth saying out loud: Kitamura &
Shima's steady-state criterion (used by `bench_carbuncle`) wants at least three
orders of density-residual reduction, and this case, which the gate calls
steady on a 0.19 % drag plateau, delivers under two. The residual is **not**
gated here, for the same reason it is not gated in `bench_carbuncle`: a
staircased Cartesian ghost-cell IBM changes its solid↔fluid stencil
discontinuously along the surface, which puts a geometry-induced floor under
the global residual that has nothing to do with whether the wake converged.
Attaching a band to this number would require separating that floor from the
physics, which this case cannot do. So it is reported as evidence a reviewer
can weigh, and the honest reading is that the drag plateau is the stronger of
the two pieces of evidence here and the residual is the weaker.

Adding the probe does not touch `CfdState`, and the gated numbers are
unchanged by it (Cd 5.6312, 0.93 %, ptp 0.19 % — identical to the values
recorded above and in [`examples/VALIDATION.md`](../VALIDATION.md)).

## Where this is weak

One steady, low-Re, 2-D immersed-boundary drag point with a first-order staircase/ghost-cell geometry error. It does not prove moving-body FSI, high-Re shedding, wall modelling, or general industrial IBM accuracy.

## Run it

```bash
cargo run --release -p dev_field_efvm --example cylinder_drag_validation -- \
  examples/cylinder_drag_validation/config.toml
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
