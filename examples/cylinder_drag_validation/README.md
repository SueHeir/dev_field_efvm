# Cylinder Drag Re=20

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** published benchmark (Schaefer & Turek DFG 2D-1)

![validation comparison](plots/validation.png)

Schaefer-Turek DFG 2D-1 flow around a cylinder at Re = 20, ghost-cell IBM, marker-integrated drag. Re-run 2026-12-05 under the full Newtonian viscous stress (mini-2, aarch64-apple-darwin, 725 s). Measured **Cd 5.6564 vs reference 5.5795, 1.38% error, peak-to-peak 0.16% over the averaging window, PASS**, plus a reported-but-not-gated steady-state density residual of 1.77 orders of RMS d(rho) reduction over 145 samples (1.1076e-2 at step 200 -> 1.8828e-4 at step 14600). That residual diagnostic landed on `main` while this revalidation was running, quoting 1.88 orders beside the pre-fix Cd; re-measuring it under the current stress gives 1.77, so it was stale for the same reason the drag numbers were. The previous operator `tau_ij = mu du_i/dx_j` gave Cd 5.6312 / 0.93% / ptp 0.19% against the same benchmark value and the same bands, so the full stress moved Cd by **+0.0252 (+0.45%)** and the error away from the benchmark, from 0.93% to 1.38% of a 5% band. That move is about 2.8x the plateau ripple (0.16% of 5.65 = 0.009), so unlike the sphere it is resolved by this gate rather than buried in it. The non-gated lift diagnostic moved with it, 0.0124 -> 0.0129 against `cl_ref = 0.0106`.

## Pass band

Relative Cd error `<= 5%` against `cd_ref = 5.5795` and Cd peak-to-peak over the averaging window `<= 2%` (`tol_rel` / `steady_ptp_tol` in `config.toml`). Both must hold or the binary exits non-zero; the binary waits for the drag to plateau, so a transient pass-through value is not accepted. The lift coefficient is printed against the DFG `cl_ref = 0.0106` but is **not** gated — the published 2D-1 lift series is not a converged reference at this resolution.

## Convergence evidence (reported, not gated)

The Cd peak-to-peak gate says the *force* stopped moving. It does not say the
*field* did, and those are different claims — a drag coefficient can sit flat
while a wake is still filling in. This case also reports `cfd_output`'s
steady-state density residual, the RMS of `Δρ` over fluid cells between
samples, as orders of reduction. Under the full Newtonian stress:

```
# density residual (reported, not gated): 1.77 orders of RMS d(rho) reduction over 145 samples, every 100 completed steps
#   first 1.1076e-2 at step 200  ->  last 1.8828e-4 at step 14600
```

**1.77 orders is not three**, and that is worth saying out loud — more loudly
than before, because the re-measurement moved this number the *wrong* way.
Kitamura & Shima's steady-state criterion (used by `bench_carbuncle`) wants at
least three orders of density-residual reduction, and this case, which the gate
calls steady on a 0.16 % drag plateau, delivers under two: 1.88 orders under the
old operator, 1.77 under the new one. So the one piece of evidence here that
speaks to whether the *field* converged got slightly weaker at the same time as
the drag error grew, and both moves are invisible to the two gates that decide
PASS.

The residual is **not** gated here, for the same reason it is not gated in
`bench_carbuncle`: a staircased Cartesian ghost-cell IBM changes its
solid↔fluid stencil discontinuously along the surface, which puts a
geometry-induced floor under the global residual that has nothing to do with
whether the wake converged. Attaching a band to this number would require
separating that floor from the physics, which this case cannot do. So it is
reported as evidence a reviewer can weigh, and the honest reading is that the
drag plateau is the stronger of the two pieces of evidence here and the
residual is the weaker.

## Where this is weak

One steady, low-Re, 2-D immersed-boundary drag point with a first-order staircase/ghost-cell geometry error. It does not prove moving-body FSI, high-Re shedding, wall modelling, or general industrial IBM accuracy.

Two weaknesses the 2026-12-05 viscous revalidation exposed, neither of them new to this run:

1. **The gate does not test the new stress tensor on the surface it integrates.** `cfd_ibm::compute_marker_loadings` builds the viscous traction as `mu * u_tangential / sample_offset * A` — a one-sided wall-shear estimate from a single trilinear probe one cell out along the normal. It never forms `tau . n` and so never sees the transpose or the `-2/3 mu div(u)` term. The stress model reaches Cd only indirectly, through the flow field, which is part of why the move here is sub-percent. A gate that integrated the solver's own face stresses would be a sharper test of the operator and is not what this is.
2. **Serial only, and the operator is no longer bitwise rank-count invariant.** `assemble_viscous` takes a face's tangential velocity gradients one-sided wherever a side is a ghost, because FIELD's halo moves only the six axis-face slabs and the tangential neighbours of a ghost are corner ghosts. At a physical wall that is decomposition-independent; at a subdomain boundary it is not. This case runs on one rank, so it cannot detect that, and a multi-rank Cd for this geometry is not established anywhere in this repo.

## Run it

```bash
cargo run --release -p dev_field_efvm --bin cylinder_drag_validation -- \
  examples/cylinder_drag_validation/config.toml
```

Membership, references and bands for the whole set are declared in [`validation/manifest.toml`](../../validation/manifest.toml); [`examples/VALIDATION.md`](../VALIDATION.md) is the index.
