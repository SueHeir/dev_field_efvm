# `field_efvm_surface` — what is the gas doing to the wall?

Given a flow field, `field_efvm_surface` reports at every point of a wall
discretisation the wall shear stress `τ_w`, the wall pressure `p_w` and — when
the wall temperature is known — the wall heat flux `q_w`, as a GRASS resource
other plugins read. It exists because wall shear is the bridge from CFD to
granular mechanics: the engineering plume–surface-interaction models that matter
here (Metzger, Lane & Immer 2008, NTRS 20130012034; MSFC's DIGGEM, Shurtz et al.
2023, NTRS 20230015629) all take exactly this input.

The crate-level API docs in `src/lib.rs` are the reference. The hand-off
contract a consumer depends on — the record, the sign conventions, the CSV, and
the honest limits — is in the `field_efvm_surface` crate rustdocs (`crates/field_efvm_surface/src/lib.rs`).

## Verification

| what | where | result |
|---|---|---|
| the probe itself, against an exact viscous wall solution (Hiemenz), on a grid ladder | `examples/bench_surface_loads/` | see that README; §4.1 observed order 1.0 and 2.9 for 1- and 2-sample fits on the exact field |
| the **cross-rank gather**, at 1, 2 and 4 ranks on a wall crossing a subdomain seam | `examples/bench_surface_loads_ranks/` | **PASS**, 204/204 gates on the MPI leg, the strong gate at 0 ulp |
| the unit level: the gather, the exactly-once ownership rule, the seam instrument, the wire format | `src/gather.rs` `#[cfg(test)]` | 24 tests pass (`cargo test -p field_efvm_surface`) |

## Under MPI, in one paragraph

`SurfaceLoads` and **every method on it** is rank-local, and deliberately still
is. The global integrals come from `gather_surface_totals(&loads, origin,
comm)`, which returns the same `SurfaceTotals` on every rank and records in
`n_ranks` how many it reduced over; the global station *set* comes from
`gather_surface_loads(&loads, comm)`, which returns `Some(..)` on rank 0 only
and in a canonical order that does not depend on the rank count.
`stations_from_boundary` is rank-aware — a rank that does not reach that side of
the domain gets no stations — and a **replicated** list (an immersed body's
markers) must go through `stations_owned_by_rank` before it is gathered, or the
body's force is multiplied by the rank count.

On an axisymmetric mesh a boundary station stands for a whole ring, with its area
`2πrL`. A cone mesh has coordinates of its own: use `stations_from_mapped_boundary`
there, and give the plugin the way back with `with_mesh_coordinates`.

The gather-and-re-integrate path is bitwise rank-invariant whenever the
per-station loads are, and the benchmark measures that at 0 ulp.
`gather_surface_totals` goes through `MPI_Allreduce` and so agrees to round-off
instead. Against a *solver* field the loads are as rank-invariant as the solver.
For an immersed body that crosses a rank seam that is round-off
(`tests/immersed_loads_rank_seam.rs`, 1, 2 and 4 ranks); a decomposition that cannot
give it is refused (see `field_efvm_ibm::GhostCellIbmPluginFor`). The
benchmark records its deviation as a diagnostic rather than claiming a band for it.

## What this is not

Not a wall model and not a wall function: `τ_w = μ_w ∂u_t/∂n|₀` assumes the
near-wall samples resolve the viscous sublayer. On an under-resolved wall it
under-reads, exactly as a laminar gradient estimate must, and it does not warn.
