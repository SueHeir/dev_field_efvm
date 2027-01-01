//! GRASS plugins: install the r–z mesh, and wire the axisymmetric solver core
//! into [`MeshScheduleSet`].

use field_efvm_riemann::{Hllc, RiemannFlux, Rusanov};
use field_efvm_solver::{
    add_guarded_muscl_systems, add_muscl_systems, flux_system, halo_system, refuse_two_gases,
    update_system, zero_rhs_system, ReconstructionConfig,
    RiemannFluxResource, SlopeLimiter, SolverConfig,
};
use field_efvm_state::{CfdState, ConsVar};
use field_core::{
    resize_fields, CartesianMesh, FieldRegistry, MeshScheduleSet, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::Res;
use std::marker::PhantomData;
use std::sync::Arc;

use crate::mesh::{AxisymmetricMesh, AxisymmetricMetrics};
use crate::rotated::RotatedFlux;
use crate::source::{
    axisym_transport_system, cfl_axisym_system, hoop_pressure_system, AxisymCflTransport,
    HoopSourceEnabled,
};

/// Installs an [`AxisymmetricMesh`] resource built from a logical grid
/// configuration and a shear, in place of FIELD's `UniformMeshPlugin`.
///
/// Compose it with `CommPlugin` and `FieldRegistryPlugin` (i.e. use these three
/// instead of `FieldDefaultPlugins`, which would install a `UniformMesh`).
pub struct AxisymmetricMeshPlugin {
    /// Logical grid: `nx` axial cells, `ny` radial cells, `nz` **must** be 1.
    pub config: UniformMeshConfig,
    /// `dr/dz` of the logical `y = const` lines; `0` for a plain r–z grid,
    /// `tan(θ_c)` for a grid body-fitted to a cone of half-angle `θ_c`.
    pub shear: f64,
}

impl AxisymmetricMeshPlugin {
    /// A plain r–z grid (no shear).
    pub fn rz(config: UniformMeshConfig) -> Self {
        Self { config, shear: 0.0 }
    }
    /// A grid whose logical `y = 0` line is the surface of a cone of half-angle
    /// `theta` (radians) with its apex at the origin.
    pub fn cone(config: UniformMeshConfig, theta: f64) -> Self {
        Self { config, shear: theta.tan() }
    }
}

impl Plugin for AxisymmetricMeshPlugin {
    fn build(&self, app: &mut App) {
        app.add_resource(AxisymmetricMesh::new(&self.config, self.shear));
        app.add_setup_system(refuse_decomposition, ScheduleSetupSet::PreSetup);
        app.add_setup_system(resize_fields::<AxisymmetricMesh>, ScheduleSetupSet::Setup);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["mesh", "structured_mesh"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_registry", "comm"]
    }
}

/// `PreSetup`: fail loudly on more than one rank rather than running metrics
/// that have not been verified under partition. See [`crate::mesh`] on scope.
fn refuse_decomposition(comm: Res<CommResource>) {
    assert!(
        comm.size() <= 1,
        "AxisymmetricMeshPlugin is serial-only (its cylindrical metrics are not yet \
         verified under domain decomposition), but this run has {} ranks. An r-z grid \
         is ~100x cheaper than the 3-D quarter domain it replaces; run the sweep as \
         independent serial cases instead.",
        comm.size(),
    );
}

/// The axisymmetric counterpart of [`field_efvm_solver::SolverPlugin`]: CFL in `Setup`,
/// halo in `Halo`, RHS reset in `PreFlux`, the **hoop-pressure source** in
/// `Flux`, and the state update in `Update`.
///
/// Differences from `SolverPlugin`, both forced by the r–z metric:
/// * the CFL is [`cfl_axisym_system`] (face-area based, no azimuthal term), and
/// * the `Flux` phase gains [`hoop_pressure_system`].
///
/// Pair it with a flux plugin (`FluxPlugin::<AxisymmetricMesh>` or
/// `MusclPlugin::<AxisymmetricMesh>`), `IdealGasPlugin`, `IntegratorPlugin` and
/// `BoundaryPlugin::<AxisymmetricMesh>`, exactly as for the Cartesian solver.
/// An r–z run is inviscid Euler unless [`field_efvm_solver::AxisymViscousPlugin`] is
/// added, which has the cylindrical viscous terms; the time step then includes them.
pub struct AxisymmetricSolverPlugin<M: AxisymmetricMetrics> {
    config: SolverConfig,
    hoop: bool,
    _marker: PhantomData<fn() -> M>,
}

impl<M: AxisymmetricMetrics> AxisymmetricSolverPlugin<M> {
    /// Build from a solver configuration. Panics if `viscous` is set (see the
    /// type docs: the axisymmetric viscous stress terms are not implemented).
    pub fn new(config: SolverConfig) -> Self {
        assert!(
            !config.viscous,
            "field_efvm_axisym does not implement the axisymmetric viscous stress terms \
             (the u_r/r^2 contributions); SolverConfig.viscous must be false",
        );
        Self { config, hoop: true, _marker: PhantomData }
    }

    /// Disable the hoop-pressure source. **Not a physics option** — the
    /// resulting run solves the wrong equations. It exists so a benchmark can
    /// show, on the same grid and the same scheme, how much of its agreement
    /// with the axisymmetric reference the `p/r` term is responsible for.
    pub fn without_hoop_source(mut self) -> Self {
        self.hoop = false;
        self
    }
}

impl<M: AxisymmetricMetrics> Plugin for AxisymmetricSolverPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
        app.add_resource(HoopSourceEnabled(self.hoop));
        app.add_update_system(refuse_two_gases, MeshScheduleSet::Setup);
        // Systems of one set run in the order they were added.
        app.add_resource(AxisymCflTransport::default());
        app.add_update_system(axisym_transport_system, MeshScheduleSet::Setup);
        app.add_update_system(cfl_axisym_system::<M>, MeshScheduleSet::Setup);
        app.add_update_system(halo_system::<M>, MeshScheduleSet::Halo);
        app.add_update_system(zero_rhs_system::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(hoop_pressure_system::<M>, MeshScheduleSet::Flux);
        app.add_update_system(update_system, MeshScheduleSet::Update);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["solver"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "riemann_flux", "time_integrator", "mesh", "boundary_conditions"]
    }
}

/// Registers [`CfdState`] and fills it from an initial-condition closure of the
/// **physical** `(z, r)` position.
///
/// `field_efvm_solver::CfdStatePlugin` cannot be used on an axisymmetric app: it
/// hard-codes its fill system to `UniformMesh`, which an r–z app does not have.
/// Beyond that, this plugin converts the mesh's *logical* centroid into the
/// physical `(z, r)` point before calling the closure — see [`crate::mesh`] on
/// why the two differ under shear — so an initial condition is written in the
/// coordinates its physics is stated in, not in grid coordinates.
pub struct AxisymStatePlugin<M: AxisymmetricMetrics> {
    init: Arc<dyn Fn(Vec3) -> ConsVar + Send + Sync>,
    _marker: PhantomData<fn() -> M>,
}

impl<M: AxisymmetricMetrics> AxisymStatePlugin<M> {
    /// From a closure mapping a physical `(z, r, 0)` point to its conserved state.
    pub fn new(init: impl Fn(Vec3) -> ConsVar + Send + Sync + 'static) -> Self {
        Self { init: Arc::new(init), _marker: PhantomData }
    }
}

/// Initial-condition closure, keyed on the physical point.
struct AxisymInit(Arc<dyn Fn(Vec3) -> ConsVar + Send + Sync>);

fn axisym_init_system<M: AxisymmetricMetrics>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    init: Res<AxisymInit>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for c in 0..mesh.n_cells_total() {
        let p = mesh.physical_point(mesh.cell_centroid(c));
        state.u[c] = (init.0)(p);
    }
}

impl<M: AxisymmetricMetrics> Plugin for AxisymStatePlugin<M> {
    fn build(&self, app: &mut App) {
        field_core::register_field_data!(app, CfdState::default());
        app.add_resource(AxisymInit(self.init.clone()));
        app.add_setup_system(axisym_init_system::<M>, ScheduleSetupSet::PostSetup);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["field_efvm_state"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_registry", "mesh"]
    }
}

/// The flux plugin for an r–z app: the chosen Riemann solver wrapped in
/// [`RotatedFlux`], plus either the 1st-order sweep or MUSCL reconstruction.
///
/// `field_efvm_solver::FluxPlugin` / `MusclPlugin` would serve, except that they build
/// their `Arc<dyn RiemannFlux>` internally and expose no way to wrap it — and an
/// unwrapped scheme panics on the sheared grid's non-axis-aligned faces. The systems
/// scheduled here are `field_efvm_solver`'s own, unchanged.
pub struct AxisymFluxPlugin<M: CartesianMesh> {
    flux: Arc<dyn RiemannFlux>,
    muscl: Option<SlopeLimiter>,
    recon: ReconstructionConfig,
    guard: bool,
    _marker: PhantomData<fn() -> M>,
}

impl<M: CartesianMesh> AxisymFluxPlugin<M> {
    /// Rusanov (local Lax–Friedrichs), 1st order.
    pub fn rusanov() -> Self {
        Self { flux: Arc::new(RotatedFlux(Rusanov)), muscl: None, recon: ReconstructionConfig::default(), guard: false, _marker: PhantomData }
    }
    /// HLLC, 1st order.
    pub fn hllc() -> Self {
        Self { flux: Arc::new(RotatedFlux(Hllc)), muscl: None, recon: ReconstructionConfig::default(), guard: false, _marker: PhantomData }
    }
    /// Add 2nd-order MUSCL reconstruction with the given limiter.
    ///
    /// Note the reconstruction is in **logical** half-cells, which is why
    /// [`crate::mesh::AxisymmetricMesh`] reports logical centroids; under shear
    /// the physical offset of a face from its owner's centroid has a radial
    /// component that the existing `reconstruct_to_face` would otherwise read as
    /// a radial half-cell step.
    pub fn with_muscl(mut self, limiter: SlopeLimiter) -> Self {
        self.muscl = Some(limiter);
        self
    }

    /// The reconstruction that [`with_muscl`](Self::with_muscl) uses. The default is that of
    /// `field_efvm_solver::MusclPlugin`.
    pub fn with_reconstruction(mut self, recon: ReconstructionConfig) -> Self {
        self.recon = recon;
        self
    }

    /// Limit the slopes of [`with_muscl`](Self::with_muscl) with the older slope guard, as
    /// `field_efvm_solver::MusclPlugin::with_slope_guard` does.
    pub fn with_slope_guard(mut self) -> Self {
        self.guard = true;
        self
    }
}

impl<M: CartesianMesh> Plugin for AxisymFluxPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(RiemannFluxResource(self.flux.clone()));
        match self.muscl {
            Some(limiter) => {
                app.add_resource(limiter);
                if self.guard {
                    add_guarded_muscl_systems::<M>(app, self.recon);
                } else {
                    add_muscl_systems::<M>(app, self.recon);
                }
            }
            None => {
                assert!(!self.guard, "the slope guard needs with_muscl");
                app.add_update_system(flux_system::<M>, MeshScheduleSet::Flux);
            }
        }
    }
    fn provides(&self) -> Vec<&str> {
        vec!["riemann_flux"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh"]
    }
}
