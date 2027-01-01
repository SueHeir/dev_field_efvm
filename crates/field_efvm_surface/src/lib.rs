//! What is the gas doing to the wall?
//!
//! `field_efvm_surface` is the CFD tier's **surface-load probe**: given a converged (or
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
//! under a plume is the deliverable, and `field_efvm_erosion` is the consumer.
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
//!   CSV ([`write_surface_loads_csv`]) for an out-of-process consumer. See the
//!   Surface-Load Hand-Off Specification below.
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
//!   the fluid's motion over the wall — the direction grains are dragged. Force
//!   on the wall from one station is `(-p_w n̂ + τ_w) A`.
//! * `heat_flux` is positive **into** the wall (`q_w > 0` means the gas is
//!   heating the wall), and is `None` (CSV: empty field), never `0.0`, when the
//!   wall temperature is unknown. A measurement and an absence of measurement
//!   must not look alike.
//! * Nothing here mutates the flow. The probe is a diagnostic: it reads `CfdState`
//!   and writes only its own resource.
//!
//! # Surface-Load Hand-Off Specification (v1, CFD -> DEM)
//!
//! Producer: `field_efvm_surface` (this crate). Intended consumer: a DEM coupler (e.g.
//! `dev_couple_dem_cfd`). One record per **wall station** — a point on an
//! impinged surface with the surface element it represents (`patch`, `position`,
//! `normal`, `area`, `pressure` `p_w`, `shear` `τ_w`, `shear_magnitude` `|τ_w|`,
//! `heat_flux` `q_w`, plus local near-wall gas state `density`, `temperature`,
//! `gas_speed` `|u - u_wall|`, `mu`, and `n_samples`).
//!
//! ## In-process hand-off
//!
//! `SurfaceLoads` is a GRASS resource refreshed every `Output` phase by
//! [`SurfaceLoadProbePlugin`]. Register any coupler **after**
//! `SurfaceLoadProbePlugin` so it reads the current step's loads rather than
//! the previous step's. Methods on `SurfaceLoads` (`area()`, `peak_shear()`,
//! `mean_shear()`, `pressure_force()`, `viscous_force()`, `heat_load()`,
//! `moment(origin)`, `totals(origin)`) are **rank-local**; on multi-rank runs,
//! call [`gather_surface_totals`] or [`gather_surface_loads`].
//!
//! ## Out-of-process hand-off (CSV)
//!
//! Written by [`write_surface_loads_csv`] and read by [`read_surface_loads_csv`]
//! (example committed at `examples/bench_surface_loads/out/handoff_example.csv`).
//!
//! 1. **Columns are addressed by name, never by position** (enforced by
//!    `reader_resolves_columns_by_name_not_position`).
//! 2. **`#` lines are comments**, except `n_missed=<n>` which is data.
//! 3. **Absent `q_w` is an empty field**, never `0.0`.
//! 4. **No topology, no time, no automatic MPI assembly**: stations are points
//!    with areas at one instant; call [`gather_surface_loads`] before writing
//!    on rank 0.
//!
//! ## Missing data
//!
//! A station the probe could not measure produces no record and increments
//! `SurfaceLoads::n_missed` (CSV: `n_missed=`). Consumers computing total loads
//! **must check `n_missed == 0`**. A station with `n_samples` below the
//! configured count silently fell back to a lower-order gradient fit.
//!
//! ## Honest limits of this contract
//!
//! 1. **Laminar wall gradient, no wall model.** `τ_w = μ_w ∂u_t/∂n|₀` assumes
//!    near-wall samples resolve the viscous sublayer; under-resolved, it
//!    under-reads without warning (`examples/bench_surface_loads` §§4.1, 4.4).
//! 2. **More samples is not currently more accuracy against this repo's solver.**
//!    On exact fields `k = 1, 2` deliver orders 1.0 and 2.9, but against the
//!    solver's field `k = 2` converges at 0.93 with 4–7x the error of `k = 1`
//!    (`examples/bench_surface_loads` §4.3). Use `ProbeConfig::first_order` on
//!    solver output until the near-wall viscous-momentum discretisation is
//!    diagnosed.
//! 3. **On an immersed curved wall the whole probe is first order, whatever `k`
//!    is.** `MeshSampler`'s `O(h_cell²)` trilinear error divided by `O(h)`
//!    offset leaves `O(h)` gradient error (`examples/bench_surface_loads` §4.4
//!    arm B: `k = 2` order 0.578 vs 1.879 without interpolation). Refine the
//!    mesh, not the stencil.
//! 4. **On a curved wall, use `PressureRule::LinearExtrapolate`.** Against
//!    Stokes' exact `2πμRU` form drag, default `NearestSample` has 7.8e-3 error
//!    vs 9.0e-5 with linear extrapolation (86x improvement).
//! 5. **Multi-rank gather must be called explicitly.** `stations_from_boundary`
//!    is rank-aware (no interior-seam fabrication); for replicated immersed
//!    markers, filter through [`stations_owned_by_rank`] first.
//!    `gather_surface_loads` + canonical sort + re-integration is 0-ulp
//!    rank-invariant on exact fields (`examples/bench_surface_loads_ranks`);
//!    `gather_surface_totals` agrees to round-off (`MPI_Allreduce`). Against a
//!    solver field the loads are only as rank-invariant as the solver (see the
//!    `gather` module).
//! 6. **No ejecta, no particle-size distribution, one-way only.** `field_efvm_erosion`
//!    maps loads to mass flux / recession rate (DIGGEM loosely-coupled regime);
//!    ejecta trajectories and wall deformation belong in the coupler.
//! 7. **`gas_speed` is near-wall gas speed.** Roberts' balance leaves the
//!    velocity location unspecified; `field_efvm_erosion::erode_with` allows choosing a
//!    different reference velocity.
//! 8. **Nothing is verified against a solver on an immersed wall.** §4.4 imposes
//!    exact fields; §4.3 runs the solver on a flat boundary wall.
//!
//! ## Worked consumer sketch
//!
//! ```ignore
//! use field_efvm_erosion::{erode, ErosionLaw, Regolith, CraterDepth};
//! use field_efvm_surface::read_surface_loads_csv;
//!
//! let loads = read_surface_loads_csv("loads.csv")?;
//! assert_eq!(loads.n_missed, 0, "surface has unmeasured holes");
//!
//! // Calibration constants are REQUIRED inputs: neither NASA source publishes them.
//! let law = ErosionLaw::DiggemPowerLaw { c: C_CAL, n: N_CAL, tau_threshold: TAU0_CAL };
//! let field = erode(&loads, &law, &Regolith::new(1500.0));
//!
//! let mut crater = CraterDepth::new(&field);
//! crater.accumulate(&field, dt);
//! ```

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
pub use plugin::{
    surface_load_system, MeshCoordinates, ProbeTransport, SurfaceLoadProbePlugin,
};
pub use probe::{
    probe_station, probe_surface, wall_derivative, FlowSampler, MeshSampler, PressureRule,
    ProbeConfig, SurfaceLoad, SurfaceLoads, ThermalModel, WallGradient, WallTransportTemperature,
};
pub use station::{
    cell_centre_offsets, stations_from_boundary, stations_from_mapped_boundary,
    stations_from_markers, WallStation, WallStations,
};
pub use writer::{
    read_surface_loads_csv, write_surface_loads_csv, write_surface_loads_to, HANDOFF_VERSION,
};
