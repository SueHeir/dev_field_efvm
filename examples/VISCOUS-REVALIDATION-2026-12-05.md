# Viscous-stress revalidation of the four viscous examples (2026-12-05)

`examples/VALIDATION.md` is generated from the per-example `bench.toml`
fragments by `tools/registry.py index`, so this record lives in its own file
rather than as an appendix there. The four cases are
[cylinder_drag_validation](cylinder_drag_validation/README.md),
[sphere_drag_validation](sphere_drag_validation/README.md),
[dkt_sedimentation](dkt_sedimentation/README.md) and
[sphere_drag_resolved](sphere_drag_resolved/README.md); their references, bands
and weaknesses are in [`validation/manifest.toml`](../validation/manifest.toml).

## What was re-measured, against what, and what moved

| case | reference | band | before | after | verdict |
|---|---|---|---|---|---|
| cylinder_drag_validation | Schaefer-Turek DFG 2D-1, Cd = 5.5795 | 5% on Cd, 2% plateau ptp | Cd 5.6312 (0.93%), ptp 0.19%, Cl 0.0124, residual 1.88 orders | Cd 5.6564 (1.38%), ptp 0.16%, Cl 0.0129, residual 1.77 orders | PASS |
| sphere_drag_validation | Schiller-Naumann correlation, Cd = 2.6095 | 5% on Cd, 3% plateau ptp | Cd 2.5402 (2.66%), ptp 2.65% | Cd 2.5413 (2.61%), ptp 2.57%, residual 1.31 orders | PASS |
| dkt_sedimentation | qualitative DKT phase sequence at rho_p/rho_f = 1.5, Ga = 40 | draft >= 40%, kiss <= 5.0 cells, tumble >= 0.50d + overtake, Mach <= 0.30 | 51.7% / 3.47 cells / 5.754d / 0.286 | 50.6% / 3.53 cells at t.u_g/d 10.24 / 5.463d / 0.269 | PASS |
| sphere_drag_resolved | analytic sphere volume and Archimedes | 2% volume, 2e-2 uniform-pressure null force, 5% buoyancy | 0.10% / 4.3e-12 / 0.58% | 0.10% / 4.35e-12 / 0.58% | PASS, every digit identical |

**Not one band was widened and not one reference was swapped.** Every "after"
column above is compared against the same published value and the same
tolerance as the "before" column. Poiseuille, Couette and plane shear were left
alone on purpose: `div(u) = 0` and no tangential derivative survives the
divergence there, so they are provably unchanged by the operator change.

## Attribution: the move belongs to a pair of changes, not to one

The "before" values were recorded on 2026-11-28. **Two** `cfd_solver` changes
landed on `main` on 2026-12-05 between then and these runs:

* the momentum operator's full Newtonian stress,
  `tau_ij = mu (du_i/dx_j + du_j/dx_i) - (2/3) mu div(u) delta_ij`, replacing
  `tau_ij = mu du_i/dx_j`, together with the conservative viscous energy flux
  (`eabf27d`), scoped to unit tests and touching no example -- which is why
  these four had to be re-run at all; and
* the CFL unification (`d81ac36`), which changes `dt`.

Neither this revalidation nor the independent re-run that landed the DKT
numbers on `main` bisected between the two. So the moves above are attributable
to the **pair**, not to the stress fix alone, and the per-case notes say so.
Separating them needs a run with only one change applied, and is named as a
follow-up rather than guessed at here.

## Post-merge re-verification

The four rows `cylinder_drag_validation`, `sphere_drag_validation`,
`dkt_sedimentation` and `sphere_drag_resolved` were re-measured after commit
`eabf27d` gave the momentum operator the full Newtonian stress
`tau_ij = mu (du_i/dx_j + du_j/dx_i) - (2/3) mu div(u) delta_ij`. Those
measurements were taken on this branch before it was merged with
`origin/main @ 3e393b6`, so each one was re-run a final time on the **merged**
tree (merge commit `c94af8a`) to establish that the merge did not move them.
All four logs reproduced **byte-for-byte**, on `mini-2`
(`aarch64-apple-darwin`, release):

| case | merged-tree re-run | wall on mini-2 | outcome |
|---|---|---|---|
| cylinder_drag_validation | Cd 5.6564, ptp 0.16%, Cl 0.0129, residual 1.77 orders | 553 s | log byte-identical |
| dkt_sedimentation | draft 50.6%, kiss 3.53 cells at t.u_g/d 10.24, tumble 5.463d, Mach 0.269 | 917 s | log byte-identical |
| sphere_drag_resolved | volume 0.10%, uniform residual 4.35e-12, buoyancy 0.58% | < 1 s | log byte-identical |
| sphere_drag_validation | Cd 2.5413, ptp 2.57%, residual 1.31 orders | 2711 s | log byte-identical |

**Those wall clocks are not the cases' runtimes** and must not be compared
against the per-case numbers in `validation/manifest.toml`: all four Mac slots
were occupied by other fleet jobs throughout, so the cylinder finished in 553 s
here against 725 s and 663 s on quieter runs of the same binary. Only the
physics digits are claimed reproducible; the wall clocks are not.

Why the merge could not have moved them, independently of the re-runs: between
the commit each value was measured at and `c94af8a`, the only change anywhere in
these four binaries' dependency closure is a purely additive
`cfd_output::movie` module (`pub mod movie;` plus its re-exports in
`crates/cfd_output/src/lib.rs`). `cfd_solver`, `cfd_ibm`, `cfd_state`,
`cfd_eos`, `cfd_riemann`, `cfd_boundary`, `cfd_output::residual` and all four
example `main.rs` files are untouched, and the `field` / `grass` pins in
`Cargo.lock` are unchanged. The re-runs are the evidence; this is the reason to
have expected it.

The committed plots are reproducible: running
`examples/make_validation_plots.py` on the merged tree regenerates all four
`plots/validation.png` **byte-identically** and leaves `VALIDATION.md`
unchanged, including the rows other benchmarks own.
