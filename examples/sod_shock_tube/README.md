# Sod Shock Tube (demo)

**Status:** DEMO — not a validation

Runs the classic Sod shock tube end to end on the FIELD substrate, prints a sampled 1-D density/velocity/pressure profile, and writes `sod_shock_tube.vtk`. It computes **no exact Riemann solution and prints no PASS/FAIL verdict** — `main.rs` says so on its first line, and nothing here may be cited as validation.

The real exact-Riemann gate for this same initial state is a cargo test:

```bash
cargo test -p cfd_solver --test sod_exact_convergence -- --nocapture
```

It compares L1 density against a self-contained exact Riemann solution (Newton solve for the star state + self-similar sampling, Toro Ch. 4), requires every grid under `0.25/sqrt(N)`, and carries a wrong-gamma negative control that must fail the same bound without converging away. An earlier version of this README claimed that gate for this example; it did not have one.

## Run it

```bash
cargo run --release -p dev_field_efvm --example sod_shock_tube
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
