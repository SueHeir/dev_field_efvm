# Drafting-Kissing-Tumbling

**Status:** VALIDATION — gated against an independent reference  
**Evidence tier:** qualitative (phase sequence of Glowinski et al. 2001 / Feng & Michaelides 2004; experiment Fortes, Joseph & Lundgren 1987)

![validation comparison](plots/validation.png)

Two circular particles settling in a viscous fluid, resolved by the sharp-interface ghost-cell IBM at D/dx = 10, with the published dimensionless groups (density ratio 1.5, Galileo number 40). Measured 2026-12-05 on mini-2 (aarch64-apple-darwin, 1164 s) in the viscous revalidation and independently reproduced on mini-1 (1245 s, 62000/62000 steps, stop_reason = reached_t_out): **drafting closes 50.6% of the maximum approach gap (gate >= 40%) with the trailing particle catching up; kissing reaches a minimum gap of 0.353d = 3.53 cells (gate <= 5.0) at t.u_g/d = 10.24; tumbling reaches 5.463d of post-kiss lateral separation (gate >= 0.50d) with the trailing particle overtaking; maximum Mach 0.269 (gate <= 0.30) — PASS**. These four numbers moved from 51.7% / 3.47 cells / 5.754d / Mach 0.286, recorded 2026-11-28, against the same four thresholds, none of which was touched. Every phase still occurs in order; the kiss is 0.06 cells looser and 2% later in `t.u_g/d`, and the tumble separation is 5% smaller, which is the largest relative move of the four cases the revalidation re-ran. **Two** solver changes landed on `main` between the old row and this one — the momentum operator's full Newtonian stress `tau_ij = mu (du_i/dx_j + du_j/dx_i) - (2/3) mu div(u) delta_ij` with its conservative viscous energy flux, and the CFL unification, which changes `dt` — and neither run bisected between them, so the move is the pair's and not the stress fix's alone. See [`examples/VISCOUS-REVALIDATION-2026-12-05.md`](../VISCOUS-REVALIDATION-2026-12-05.md).

## Pass band

`draft_close_frac = 0.4`, `kiss_gap_cells = 5.0` (= 0.5d at D/dx = 10), `tumble_lateral_d = 0.5`, `max_mach = 0.30` (`[validation]` in `config.toml`).

## Where this is weak

QUALITATIVE. The gate checks that the three DKT phases occur, in order, at the published density ratio (1.5) and Galileo number (40). It does NOT compare trajectories, settling velocities or kiss timing against the cited references, and the four thresholds are repo-chosen scales documented in the config, not bands quoted from a paper. Without a sub-grid lubrication model the approach halts near 0.35d, so the 0.5d kissing threshold is the near-contact film scale rather than true contact. Longest case in the set: 62000 steps on 120x390 (1164 s on mini-2).

Two further weaknesses, named by the 2026-12-05 viscous revalidation:

1. **The thresholds are loose enough to hide the physics they are supposed to sense.** The stress change moved tumbling separation from 5.754d to 5.463d against a `>= 0.50d` gate, and the kiss gap from 3.47 to 3.53 cells against a `<= 5.0` gate. Both margins are an order of magnitude wider than the move, so this gate would have passed identically under either operator. It gates the phase SEQUENCE, which is what the qualitative evidence tier claims, and nothing about the quantitative trajectory — and that is precisely the gap a trajectory comparison against Feng & Michaelides would close.
2. **The two-way coupling inherits the same traction model as the drag cases.** `compute_marker_loadings_per_body` builds each particle's viscous load from `mu * u_tangential / sample_offset`, not from the solver's `tau . n`, so the new stress tensor reaches the particle motion only through the fluid field.

## Run it

```bash
cargo run --release -p dev_field_efvm --example dkt_sedimentation -- \
  examples/dkt_sedimentation/config.toml
```

This case's reference, band, measured value and known weakness are declared in its own `manifest.toml`, next to this README; the kinds, modes and membership rules for the set are in [`validation/manifest.toml`](../../validation/manifest.toml), and [`examples/VALIDATION.md`](../VALIDATION.md) is the index generated from every fragment.
