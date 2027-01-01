//! `field_efvm_turbulence` — Generic RANS turbulence modeling plugins for the
//! compressible FIELD finite-volume tier (`dev_field_efvm`).
//!
//! Currently provides the **Menter $k$–$\omega$ Shear-Stress Transport (SST)**
//! two-equation eddy-viscosity model ([`SstPlugin`]):
//!
//! - **Exact primary definitions & variants** ([`SstVariant`]):
//!   - [`SstVariant::SstVm`] *(default)* — Menter (1994, *AIAA J.* 32(8):1598–1605)
//!     with Menter (1992, NASA TM 103975) vorticity production $P = \mu_t \Omega^2$
//!     and Menter (1993, AIAA 93-2906) $k$-production limiter $20 \beta^* \rho \omega k$,
//!     matching the exact NASA Turbulence Modeling Resource (TMR) `SST-Vm`
//!     specification (`https://tmbwg.github.io/turbmodels/sst.html`) used for the
//!     published 2-D flat plate verification solutions (`flatplate_sst.html`).
//!   - [`SstVariant::Sst2003m`] — Menter, Kuntz & Langtry (2003, *THMT-4*,
//!     pp. 625–632) strain-rate variant with $10 \beta^* \rho \omega k$ limiter in
//!     both equations, $CD_{k\omega}$ floor $10^{-10}$, $\gamma_1 = 5/9$, $\gamma_2 = 0.44$.
//! - **Near-wall treatments** ([`WallTreatment`]):
//!   - [`WallTreatment::IntegrateToWall`] *(default, $y^+ \sim 1$)* — Menter (1994)
//!     Dirichlet wall conditions $k_w = 0$, $\omega_w = 60 \nu_w / (\beta_1 d_1^2)$, $\mu_{t,w} = 0$.
//!   - [`WallTreatment::WallFunction`] — Documented automatic $y^+$-insensitive wall
//!     function combining Spalding (1961) law of the wall and Menter & Esch (2001)
//!     $\omega$ blending.
//! - **Compressible extensions** ([`CompressibleExtensions`]): **off by default**
//!   (`dilatation_dissipation = false`, `isotropic_normal_stress = false`).
//! - **Laminar default unchanged bit-for-bit:** if [`SstPlugin`] is not added to
//!   the GRASS `App`, [`field_efvm_state::EddyViscosity`] is never registered and
//!   `field_efvm_solver` / `field_efvm_steady` execute their untouched laminar code paths.

use std::marker::PhantomData;
use std::ops::{Add, AddAssign, Mul, Sub, SubAssign};
use std::sync::Arc;

use field_efvm_solver::AxisymAxes;
use field_efvm_state::{EddyViscosity, TurbulentNormalStress, TurbulentPrandtl, TurbulentTransport};
use field_core::{MeshScheduleSet, StructuredMesh, Vec3};
use grass_app::prelude::*;

pub mod model;
pub mod systems;
pub mod wall;

pub use model::{
    evaluate_sst_point, evaluate_sst_point_with_pope, pope_beta2_effective,
    pope_vortex_stretching_invariant, strain_and_vorticity, CompressibleExtensions, SstConstants,
    SstPointInput, SstPointOutput, SstVariant, POPE_C_EPS3,
};
pub use systems::{
    assemble_sst_rhs, assemble_sst_rhs_with_workspace, cell_grad_u_axisym, init_sst_system,
    sst_flux_source_system, sst_prepare_system, sst_update_system, InitSst, SstBc, SstBlend,
    SstBoundaryRegistry, SstIntegratorStage, SstWorkspace, WallDistance, WallDistanceSpec,
};
pub use wall::{
    evaluate_wall_function, omega_wall_menter, spalding_u_plus, WallFunctionResult, WallTreatment,
};

// ─── Conserved turbulence state ──────────────────────────────────────────────

/// Conserved SST variables per cell: `(\rho k, \rho \omega)`.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SstVar {
    pub rho_k: f64,
    pub rho_omega: f64,
}

impl SstVar {
    pub const ZERO: Self = Self { rho_k: 0.0, rho_omega: 0.0 };

    #[inline]
    pub fn new(rho_k: f64, rho_omega: f64) -> Self {
        Self { rho_k, rho_omega }
    }
}

impl field_core::Component for SstVar {
    const WIDTH: usize = 2;
    #[inline]
    fn write(&self, buf: &mut Vec<f64>) {
        buf.extend_from_slice(&[self.rho_k, self.rho_omega]);
    }
    #[inline]
    fn read(buf: &[f64]) -> Self {
        Self { rho_k: buf[0], rho_omega: buf[1] }
    }
    #[inline]
    fn add_from(&mut self, buf: &[f64]) {
        self.rho_k += buf[0];
        self.rho_omega += buf[1];
    }
    #[inline]
    fn zero() -> Self {
        Self::ZERO
    }
}

impl Add for SstVar {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self { rho_k: self.rho_k + rhs.rho_k, rho_omega: self.rho_omega + rhs.rho_omega }
    }
}

impl Sub for SstVar {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self { rho_k: self.rho_k - rhs.rho_k, rho_omega: self.rho_omega - rhs.rho_omega }
    }
}

impl Mul<f64> for SstVar {
    type Output = Self;
    #[inline]
    fn mul(self, s: f64) -> Self {
        Self { rho_k: self.rho_k * s, rho_omega: self.rho_omega * s }
    }
}

impl AddAssign for SstVar {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        self.rho_k += rhs.rho_k;
        self.rho_omega += rhs.rho_omega;
    }
}

impl SubAssign for SstVar {
    #[inline]
    fn sub_assign(&mut self, rhs: Self) {
        self.rho_k -= rhs.rho_k;
        self.rho_omega -= rhs.rho_omega;
    }
}

/// Registered per-cell SST turbulence state store.
#[derive(field_core::FieldData, Default)]
pub struct SstState {
    /// Conserved `(\rho k, \rho \omega)`. `#[forward]` for MPI halo exchange.
    #[forward]
    pub q: Vec<SstVar>,
    /// Explicit RHS accumulator (advection + diffusion + positive sources).
    /// `#[zero]` resets it each substage alongside `CfdState::rhs`.
    #[zero]
    pub rhs: Vec<SstVar>,
    /// RK3 stage backup (untagged: resized with mesh, not exchanged or zeroed).
    pub q0: Vec<SstVar>,
    /// Point-implicit non-negative destruction rate for $\rho k$ [1/s].
    pub d_rate_k: Vec<f64>,
    /// Point-implicit non-negative destruction rate for $\rho \omega$ [1/s].
    pub d_rate_w: Vec<f64>,
}

impl SstState {
    pub fn save_state(&mut self) {
        self.q0.copy_from_slice(&self.q);
    }
}

// ─── Configuration & Plugin ──────────────────────────────────────────────────

/// Configuration for [`SstPlugin`].
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct SstConfig {
    /// Exact NASA TMR Menter SST variant (default: [`SstVariant::SstVm`]).
    pub variant: SstVariant,
    /// Near-wall treatment (default: [`WallTreatment::IntegrateToWall`]).
    pub wall_treatment: WallTreatment,
    /// Compressible extensions (both `false` by default).
    pub compressible: CompressibleExtensions,
    /// Opt-in Pope (1978) / Wilcox (2006) vortex-stretching round-jet correction
    /// on the outer $\beta_2$ coefficient (`false` by default so existing NASA
    /// TMR wall-bounded SST benchmarks remain bitwise unchanged).
    pub pope_round_jet: bool,
    /// Optional explicit axisymmetric `(r, z)` axis mapping. When `None` (default),
    /// [`SstPlugin`] automatically activates axisymmetric cylindrical SST transport
    /// and hoop-strain $u_r/r$ whenever [`field_efvm_solver::AxisymAxes`] is
    /// registered in the app (e.g. by [`field_efvm_solver::AxisymViscousPlugin`]),
    /// and remains on the untouched Cartesian path otherwise.
    pub axisym: Option<AxisymAxes>,
    /// Turbulent Prandtl number $\mathrm{Pr}_t$ (default `0.90`, NASA TMR).
    pub pr_t: f64,
    /// Strict positivity floor for $k$ [m²/s²].
    pub k_min: f64,
    /// Strict positivity floor for $\omega$ [1/s].
    pub omega_min: f64,
}

impl Default for SstConfig {
    fn default() -> Self {
        Self {
            variant: SstVariant::SstVm,
            wall_treatment: WallTreatment::IntegrateToWall,
            compressible: CompressibleExtensions::default(),
            pope_round_jet: false,
            axisym: None,
            pr_t: TurbulentPrandtl::AIR.0,
            k_min: 1.0e-14,
            omega_min: 1.0e-10,
        }
    }
}

/// GRASS plugin adding Menter $k$–$\omega$ SST RANS turbulence modeling to any
/// [`StructuredMesh`] compressible Navier–Stokes app.
///
/// Registers [`SstState`] and [`EddyViscosity`] in [`field_core::FieldRegistry`],
/// installs [`TurbulentPrandtl`] and [`TurbulentNormalStress`] resources, and
/// wires the SST setup, ghost/eddy-viscosity preparation (`PreFlux`), transport
/// & source assembly (`Flux`), and point-implicit update (`PostUpdate`) systems.
pub struct SstPlugin<M: StructuredMesh = field_core::UniformMesh> {
    config: SstConfig,
    init: Arc<dyn Fn(Vec3) -> (f64, f64) + Send + Sync>,
    bcs: SstBoundaryRegistry,
    wall_distance: WallDistanceSpec,
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> SstPlugin<M> {
    /// Create an SST plugin with uniform initial `(k_init, omega_init)` everywhere.
    pub fn new(
        config: SstConfig,
        k_init: f64,
        omega_init: f64,
        bcs: SstBoundaryRegistry,
    ) -> Self {
        Self {
            config,
            init: Arc::new(move |_| (k_init, omega_init)),
            bcs,
            wall_distance: WallDistanceSpec::FromBoundaries,
            _marker: PhantomData,
        }
    }

    /// Create an SST plugin with a spatially varying `(k, omega)` initial condition.
    pub fn with_init_fn(
        config: SstConfig,
        init: impl Fn(Vec3) -> (f64, f64) + Send + Sync + 'static,
        bcs: SstBoundaryRegistry,
    ) -> Self {
        Self {
            config,
            init: Arc::new(init),
            bcs,
            wall_distance: WallDistanceSpec::FromBoundaries,
            _marker: PhantomData,
        }
    }

    /// Override how wall distance $d(\mathbf{x})$ is computed (default:
    /// [`WallDistanceSpec::FromBoundaries`]). Use [`WallDistanceSpec::None`] for
    /// wall-free shear flows (mixing layers, jets, wakes).
    pub fn with_wall_distance(mut self, spec: WallDistanceSpec) -> Self {
        self.wall_distance = spec;
        self
    }
}

impl<M: StructuredMesh> Plugin for SstPlugin<M> {
    fn build(&self, app: &mut App) {
        field_core::register_field_data!(app, SstState::default());
        field_core::register_field_data!(app, EddyViscosity::default());
        app.add_resource(self.config);
        app.add_resource(InitSst(self.init.clone()));
        app.add_resource(self.bcs.clone());
        app.add_resource(self.wall_distance.clone());
        app.add_resource(WallDistance::default());
        app.add_resource(SstIntegratorStage::default());
        app.add_resource(SstWorkspace::default());
        app.add_resource(TurbulentPrandtl(self.config.pr_t));
        app.add_resource(TurbulentNormalStress(
            self.config.compressible.isotropic_normal_stress,
        ));
        app.add_resource(TurbulentTransport {
            pr_t: TurbulentPrandtl(self.config.pr_t),
            normal_stress: self.config.compressible.isotropic_normal_stress,
        });

        // Init runs in PostSetup (after FieldDefaultPlugins' resize and CfdStatePlugin's init).
        app.add_setup_system(init_sst_system::<M>, ScheduleSetupSet::PostSetup);
        // PreFlux: fill turbulence ghosts & compute EddyViscosity::mu_t before viscous_system.
        app.add_update_system(sst_prepare_system::<M>, MeshScheduleSet::PreFlux);
        // Flux: assemble advection + diffusion + SST source terms into SstState::rhs.
        app.add_update_system(sst_flux_source_system::<M>, MeshScheduleSet::Flux);
        // PostUpdate: point-implicit RK3/Euler update of SstState::q with strict positivity.
        app.add_update_system(sst_update_system::<M>, MeshScheduleSet::PostUpdate);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["turbulence"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "riemann_flux", "time_integrator", "mesh", "solver"]
    }
}

#[cfg(test)]
mod tests;
