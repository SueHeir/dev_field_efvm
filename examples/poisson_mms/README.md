# Poisson MMS

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** analytical (closed-form manufactured solution)

![validation comparison](plots/validation.png)

FIELD's global solve (PCG + geometric-multigrid preconditioner) against the manufactured solution `u = sin(pi x/L) sin(pi y/L)`, for which `-lap u = 2 (pi/L)^2 u` exactly. Measured L2 error 1.609e-3 / 4.018e-4 / 1.004e-4 at N = 16 / 32 / 64, **fitted order 2.001, finest L2 1.004e-4, PASS**.

## Pass band

Monotone error decrease, fitted order inside `2.0 +/- 0.2`, and finest-grid L2 `<= 2.0e-4` (`[convergence]` in `config.toml`).

## Where this is weak

Scalar Poisson on a square with homogeneous Dirichlet data. It verifies the elliptic solve and its multigrid preconditioner, not the compressible CFD path, and not curved or non-trivial boundary data.

## Run it

```bash
cargo run --release -p dev_field_efvm --example poisson_mms -- \
  examples/poisson_mms/config.toml
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
