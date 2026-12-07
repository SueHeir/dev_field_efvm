//! What is the gas doing to the wall?
//!
//! `cfd_surface` is the CFD tier's **surface-load probe**: given a converged (or
//! in-progress) flow field it reports, at every point of a wall discretisation,
//! the wall shear stress `τ_w`, the wall pressure `p_w`, and — when the wall
//! temperature is known — the wall heat flux `q_w`, as a GRASS resource other
//! plugins read.
//!
//! It exists because wall shear is the bridge from CFD to granular mechanics.
//! The engineering plume–surface-interaction models that matter here all take
//! exactly this input: Metzger, Lane & Immer 2008 (NTRS 20130012034) modify
//! Roberts' excess-shear erosion theory and drive it with CFD surface shear and
//! pressure, and MSFC's DIGGEM (Shurtz et al. 2023, NTRS 20230015629) states
//! plainly that it "uses the instantaneous shear stress on the surface mesh to
//! determine the required local displacement of the surface". So `τ_w` on a plate
//! under a plume is the deliverable, and `cfd_erosion` is the consumer.
//!
//! # The three pieces
//!
//! * [`WallStations`] — **where** to measure. One [`WallStation`] per surface
//!   element: position, outward normal, area, wall velocity, optional wall
//!   temperature. Built from a domain boundary with
//!   [`stations_from_boundary`], or from an immersed body's analytic surface
//!   markers with [`stations_from_markers`]. The same probe serves both, which is
//!   the reason this type exists at all.
//!
//! * [`probe_surface`] — **the measurement**. Samples the fluid at one or more
//!   wall-normal offsets ([`WallGradient`]) and fits a polynomial in the
//!   wall-normal coordinate that *vanishes at the wall*, so no-slip is structure
//!   rather than an extra sample: one off-wall sample gives a first-order `τ_w`,
//!   two give second order. Written against a [`FlowSampler`] trait, so it can be
//!   driven by a mesh ([`MeshSampler`]) or by an analytic field — which is how
//!   the Hiemenz verification separates probe error from solver error.
//!
//! * [`SurfaceLoads`] — **the result**, as a GRASS resource and as a documented
//!   CSV ([`write_surface_loads_csv`]) for an out-of-process consumer. See
//!   `docs/SURFACE_LOAD_HANDOFF.md`.
//!
//! * [`SurfaceTotals`] and [`gather_surface_totals`] — **the whole body**, under
//!   domain decomposition. `SurfaceLoads` and every method on it is rank-local;
//!   on more than one rank the gather is what turns a rank's share of the wall
//!   into the body's force, moment, area and heat load. See the `gather` module
//!   docs for why a station set is exactly-once before it is summed, and
//!   `examples/bench_surface_loads_ranks` for the 1/2/4-rank gate.
//!
//! # Conventions, once
//!
//! * `normal` always points **out of the wall and into the fluid**.
//! * `shear` is the traction the fluid exerts **on** the wall, so it points along
//!   the fluid's motion over the wall — the direction grains are dragged.
//! * `heat_flux` is positive **into** the wall, and is `None`, never `0.0`, when
//!   the wall temperature is unknown. A measurement and an absence of
//!   measurement must not look alike.
//! * Nothing here mutates the flow. The probe is a diagnostic: it reads `CfdState`
//!   and writes only its own resource.
//!
//! # What this is not
//!
//! It is not a wall model and not a wall function: `τ_w = μ_w ∂u_t/∂n|₀` assumes
//! the near-wall samples resolve the viscous layer. On an under-resolved wall it
//! will under-read, exactly as a laminar gradient estimate must; the grid ladder
//! in `examples/bench_surface_loads` is what makes that quantitative rather than
//! a matter of opinion.

// Re-exported so a consumer can name `CommBackend` / `CommResource` /
// `SingleProcessComm` for [`gather_surface_totals`] without declaring its own
// `grass_mpi` dependency. `examples/bench_surface_loads_ranks` needs exactly
// that: the top-level package takes `grass_mpi` as an *optional* dependency
// behind the MPI features, so a non-MPI build of that benchmark could not name
// the trait its own gather signature requires.
pub use grass_mpi;

mod gather;
mod plugin;
mod probe;
mod station;
mod writer;

pub use gather::{
    gather_surface_loads, gather_surface_totals, owning_cell, seam_adjacent_stations,
    station_is_owned, stations_owned_by_rank, SurfaceTotals,
};
pub use plugin::{surface_load_system, SurfaceLoadProbePlugin};
pub use probe::{
    probe_station, probe_surface, wall_derivative, FlowSampler, MeshSampler, PressureRule,
    ProbeConfig, SurfaceLoad, SurfaceLoads, ThermalModel, WallGradient, WallTransportTemperature,
};
pub use station::{
    cell_centre_offsets, stations_from_boundary, stations_from_markers, WallStation, WallStations,
};
pub use writer::{
    read_surface_loads_csv, write_surface_loads_csv, write_surface_loads_to, HANDOFF_VERSION,
};
