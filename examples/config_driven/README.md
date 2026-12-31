# Config-Driven Sod Case (demo)

**Status:** DEMO — not a validation

The same Sod state, but with the grid, solver settings and run length read from TOML through `grass_io`'s `InputPlugin` / `RunPlugin`. It demonstrates the declarative input path and writes `config_driven.vtk`. It compares against **nothing** and prints **no PASS/FAIL verdict**.

An earlier version of this README claimed it "resolves to the same exact-Riemann validation family" with a finest-grid error below a gate. There is no such comparison in this binary. The exact-Riemann gate is `cargo test -p field_efvm_solver --test sod_exact_convergence`.

## Run it

```bash
cargo run --release -p dev_field_efvm --example config_driven -- \
  examples/config_driven/config.toml
```

Membership, references and bands for the whole set are declared in [`validation/manifest.toml`](../../validation/manifest.toml); [`examples/VALIDATION.md`](../VALIDATION.md) is the index.
