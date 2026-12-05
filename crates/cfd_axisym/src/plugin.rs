//! GRASS plugins: install the r–z mesh, and wire the axisymmetric solver core
//! into [`MeshScheduleSet`].

use cfd_solver::{halo_system, update_system, zero_rhs_system, SolverConfig};
use field_core::{resize_fields, MeshScheduleSet, UniformMeshConfig};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::Res;
use std::marker::PhantomData;

use crate::mesh::{AxisymmetricMesh, AxisymmetricMetrics};
use crate::source::{cfl_axisym_system, hoop_pressure_system};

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

/// The axisymmetric counterpart of [`cfd_solver::SolverPlugin`]: CFL in `Setup`,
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
/// The viscous terms are **not** wired: the axisymmetric viscous stress tensor
/// has its own `(u_r/r²)` terms which this crate does not yet implement, so an
/// r–z run here is inviscid Euler.
pub struct AxisymmetricSolverPlugin<M: AxisymmetricMetrics> {
    config: SolverConfig,
    _marker: PhantomData<fn() -> M>,
}

impl<M: AxisymmetricMetrics> AxisymmetricSolverPlugin<M> {
    /// Build from a solver configuration. Panics if `viscous` is set (see the
    /// type docs: the axisymmetric viscous stress terms are not implemented).
    pub fn new(config: SolverConfig) -> Self {
        assert!(
            !config.viscous,
            "cfd_axisym does not implement the axisymmetric viscous stress terms \
             (the u_r/r^2 contributions); SolverConfig.viscous must be false",
        );
        Self { config, _marker: PhantomData }
    }
}

impl<M: AxisymmetricMetrics> Plugin for AxisymmetricSolverPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.config);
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
        vec!["cfd_state", "eos", "riemann_flux", "time_integrator", "mesh", "boundary_conditions"]
    }
}
