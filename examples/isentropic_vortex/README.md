# Isentropic Vortex Order

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** analytical (Shu, ICASE Report 97-65, 1998, sec. 4.1)

![validation comparison](plots/validation.png)

The smooth Shu vortex is an exact solution of the 2-D compressible Euler equations that simply advects with the mean flow, so the discretization error is known pointwise. Measured L1 density error 5.024e-3 / 2.766e-3 / 1.466e-3 / 7.574e-4 at N = 40 / 80 / 160 / 320, **fitted order 0.910, PASS** (run on 2026-12-31, [`2026-12-31.log`](runs/2026-12-31.log); same digits as recorded by hand on 2026-12-05). The first-order HLLC/Godunov path is the one under test here.

## Pass band

Monotone error decrease under refinement, and fitted order inside `1.0 +/- 0.2` (`design_order` / `order_tol` in `config.toml`). The binary exits non-zero otherwise.

## Where this is weak

Smooth, inviscid, serial, uniform mesh. It gates reconstruction and flux wiring in the smooth regime only — it says nothing about shocks (see the `sod_exact_convergence` test), turbulence, or viscous walls. Runs ~2 min, so it is a `full`-mode gate; the same physics is covered in `smoke` by `cargo test -p field_efvm_solver --test isentropic_vortex_convergence`.

## Run it

```bash
cargo run --release -p dev_field_efvm --example isentropic_vortex -- \
  examples/isentropic_vortex/config.toml
```

Membership, references and bands for the whole set are declared in [`validation/manifest.toml`](../../validation/manifest.toml); [`examples/VALIDATION.md`](../VALIDATION.md) is the index.
