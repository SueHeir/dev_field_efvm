//! # `field_efvm_axisym` — the axisymmetric (r–z) formulation
//!
//! Almost every plume–surface and atmospheric-entry benchmark in the literature
//! is axisymmetric: the Crist (1966) / Addy (1981) Mach-disk correlations, the
//! Lamont & Hunt (1980) and Rodrigues et al. (2024) impinging jets, Billig
//! spheres, the Mach-8 double cone, Fire II, arc-jet hemispheres. Running those
//! as a 3-D quarter domain costs roughly the transverse cell count more than an
//! r–z run of the same resolution, which puts the fine grids the correlations
//! need out of reach. This crate adds the r–z formulation so they are reachable.
//!
//! ## The split, and why it is where it is
//!
//! | piece | where it lives | why |
//! |---|---|---|
//! | cylindrical cell volumes and face areas | [`mesh`] | **mesh metrics** — what `cell_volume` and `Face::area_normal` already mean. Generic: see the note below. |
//! | hoop-pressure source `+p/r` | [`source`] | CFD physics: a term of the Euler equations |
//! | axis boundary condition at `r = 0` | [`axis_bc`] | CFD physics: a boundary condition |
//! | axisymmetric CFL | [`source`] | CFD physics: a wave-speed estimate |
//!
//! All four are in `dev_field_efvm`, as plugins, and **nothing in FIELD was
//! changed**. The metric half is generic enough to belong in FIELD, which takes
//! code that is useful to this solver and to at least one other: a conduction /
//! material-response tier solving `ρc ∂T/∂t = (1/r) ∂(r k ∂T/∂r)/∂r + ∂(k ∂T/∂z)/∂z`
//! on a heat-shield cross-section needs the identical `2π r̄` volumes and areas,
//! and so would an axisymmetric FEM tier. It is implemented here rather than
//! there because it turned out to need **no FIELD change at all** — the whole
//! r–z metric is expressible as a wrapper type that implements `FvMesh`,
//! `StructuredMesh` and `CartesianMesh` by delegation — and a benchmark PR that
//! also moves a cross-repo pinned dependency is two changes, not one. Promoting
//! [`mesh::AxisymmetricMesh`] to `field_core` is recorded as a follow-up rather
//! than done here.
//!
//! ## Conventions
//!
//! Logical `x` is the axial coordinate `z`; logical `y` is the radial coordinate
//! `r`; logical `z` is the azimuthal direction and must be one cell thick. The
//! conserved momentum components `(ρu, ρv, ρw)` are `(ρu_z, ρu_r, ρu_θ)`.
//!
//! ## Verified by
//!
//! `examples/bench_axisymmetric/` — free-stream and quiescent preservation to
//! round-off including the axis row, the Taylor–Maccoll cone (surface pressure
//! and shock angle at `M ∈ {2,4,8} × θ_c ∈ {10°,20°,30°}` with a grid ladder),
//! a radial-source-flow order ladder against the exact area–Mach relation, and
//! an r–z vs 3-D-quarter-domain cross-check of under-expanded-jet Mach-disk
//! standoff. Pass bands and honest weaknesses are in that directory's README.

#![warn(missing_docs)]

pub mod axis_bc;
pub mod mesh;
pub mod plugin;
pub mod rotated;
pub mod source;

pub use axis_bc::{AxisSymmetry, SlipWallOriented};
pub use mesh::{AxisymmetricMesh, AxisymmetricMetrics};
pub use plugin::{
    AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMeshPlugin, AxisymmetricSolverPlugin,
};
pub use rotated::RotatedFlux;
pub use source::{
    axisym_transport_system, cfl_axisym_system, hoop_pressure_system, AxisymCflTransport,
    HoopSourceEnabled,
};

#[cfg(test)]
mod tests;
