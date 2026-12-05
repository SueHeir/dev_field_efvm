# Drafting-Kissing-Tumbling

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** qualitative (phase sequence of Glowinski et al. 2001 / Feng & Michaelides 2004; experiment Fortes, Joseph & Lundgren 1987)

![validation comparison](plots/validation.png)

Two circular particles settling in a viscous fluid, resolved by the sharp-interface ghost-cell IBM at D/dx = 10, with the published dimensionless groups (density ratio 1.5, Galileo number 40). Measured: **drafting closes 50.6% of the maximum approach gap (gate >= 40%) with the trailing particle catching up; kissing reaches a minimum gap of 0.353d = 3.53 cells (gate <= 5.0) at t.u_g/d = 10.24; tumbling reaches 5.463d of post-kiss lateral separation (gate >= 0.50d) with the trailing particle overtaking; maximum Mach 0.269 (gate <= 0.30) — PASS**. These four numbers moved from 51.7 / 3.47 / 5.754 / 0.286, recorded 2026-11-28, because of two solver changes that landed on `main` on 2026-12-05 (the conservative viscous energy flux and the CFL unification) and not because of anything in this example; see the note above `DKT_VALUES` in `examples/make_validation_plots.py`.

## Pass band

`draft_close_frac = 0.4`, `kiss_gap_cells = 5.0` (= 0.5d at D/dx = 10), `tumble_lateral_d = 0.5`, `max_mach = 0.30` (`[validation]` in `config.toml`).

## Where this is weak

QUALITATIVE. The gate checks that the three DKT phases occur, in order, at the published density ratio (1.5) and Galileo number (40). It does NOT compare trajectories, settling velocities or kiss timing against the cited references, and the four thresholds are repo-chosen scales documented in the config, not bands quoted from a paper. Without a sub-grid lubrication model the approach halts near 0.35d, so the 0.5d kissing threshold is the near-contact film scale rather than true contact. Longest case in the set: 62000 steps on 120x390.

## Run it

```bash
cargo run --release -p dev_field_efvm --example dkt_sedimentation -- \
  examples/dkt_sedimentation/config.toml
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
