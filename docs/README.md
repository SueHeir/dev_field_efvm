# dev_field_efvm documentation

Conceptual and reference documentation for the compressible-CFD physics tier
(`dev_field_efvm`) that rides the FIELD mesh substrate. Design/plan documents
live at the repo root (`PLAN*.md`); this directory holds reference material for
the core types and numerics.

## Reference

- [Conserved variables (`ConsVar`)](reference/conserved-variables.md) — the
  five-component conserved-variable state vector `{rho, rho_u, rho_v, rho_w,
  rho_e}`, its units and formulation, and how it flows through the solver.
- [The `.cfdmovie` snapshot stream](reference/movie-format.md) — the compact
  per-frame format `cfd_output`'s `MovieWriterPlugin` writes, why it is not VTK,
  what it cannot represent, and the two gates that keep recording a run from
  changing it.
</content>
