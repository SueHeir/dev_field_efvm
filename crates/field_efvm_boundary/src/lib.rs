//! Boundary conditions: trait, registry, stock implementations, and the
//! `Boundary`-phase plugin.
//!
//! Ported from toy-cfd's `field_efvm_boundary`, re-expressed against FIELD's `Face`
//! model. toy-cfd identified a face by `(dim, is_lo)` and reached into a `Grid`;
//! here a physical-boundary [`Face`](field_core::Face) already carries its
//! [`BoundarySide`], and the BC only needs the interior owner state. So the trait
//! shrinks to **owner-only**: `ghost(interior, side, eos) -> ConsVar`. Adding a BC
//! is still just one struct impl — no central enum, no framework edit.
//!
//! Periodic faces are served one of two ways, and which one is in force is a
//! property of the *mesh*, not of this crate:
//!
//! 1. **FIELD's halo wraps the axis.** The mesh was built with a
//!    [`field_core::HaloPeriodicity`] covering that axis, so its
//!    [`field_core::HaloPlan`] already owns the ghost band — across a rank link
//!    when the process grid splits the axis, as a self-owned local copy when it
//!    does not. The `Halo` phase has filled those ghosts correctly by the time
//!    the `Boundary` phase runs, and this crate must leave them alone.
//! 2. **Nothing wraps the axis, and the mesh is undecomposed.** Then the
//!    opposite *owned* slab really is the global periodic neighbour, and
//!    [`periodic_wrap_system`] copies it into the ghost slab through FIELD's
//!    forward pack/unpack path before the owner-only physical BC fill runs.
//!
//! What is rejected — by [`validate_periodic_mesh`], at setup — is the third
//! combination: a periodic BC on an axis that FIELD's halo plan does **not**
//! wrap, on a mesh that has halo links. There a rank-local slab copy would
//! masquerade as a global periodic boundary, so the run would silently evolve a
//! different problem. Build the mesh with the wrap instead.

use field_efvm_eos::{
    thermal_conductivity_cp, Eos, EosResource, Prandtl, TransportModel, Viscosity,
};
pub use field_efvm_eos::{
    solve_radiative_equilibrium_detailed, solve_radiative_equilibrium_from_guess,
    solve_radiative_equilibrium_temperature, RadiativeEqSolveResult, STEFAN_BOLTZMANN,
};
use field_efvm_riemann::{Hllc, RiemannFlux};
use field_efvm_state::{
    CfdState, ConsVar, InflowMisfit, InflowMisfits, PrimVar, WallFaceTemperatures,
};
use field_core::{BoundarySide, FieldRegistry, FvMesh, StructuredMesh};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};
use std::sync::Arc;

// ─── BoundaryCondition trait ─────────────────────────────────────────────────

/// Optional simulation time resource read by [`boundary_system`] to populate
/// [`BoundaryFaceContext::time`]. Defaults to `0.0` when absent.
#[derive(Debug, Clone, Copy, Default)]
pub struct BoundaryTime(pub f64);

/// Face-level geometric, temporal, and transport context passed to
/// [`BoundaryCondition::ghost_with_context`] by [`boundary_system`].
#[derive(Debug, Clone, Copy)]
pub struct BoundaryFaceContext {
    /// Normal distance from the interior cell centroid to the boundary face (m).
    pub dn_wall: f64,
    /// Fluid thermal conductivity `k` [W/(m·K)] at the interior cell, when gas
    /// and transport resources are registered.
    pub kappa: Option<f64>,
    /// Physical coordinates `[x, y, z]` of the boundary face centroid (m).
    pub face_centroid: [f64; 3],
    /// Current simulation time (s), from [`BoundaryTime`] when registered (else `0.0`).
    pub time: f64,
}

/// Closure-backed face-centroid- and time-aware boundary condition.
///
/// Always opts into [`BoundaryCondition::needs_face_context`] so `boundary_system`
/// passes [`BoundaryFaceContext`] (including `face_centroid` and `time`).
pub struct FunctionalBc<F>
where
    F: Fn(&ConsVar, BoundarySide, &dyn Eos, &BoundaryFaceContext) -> ConsVar + Send + Sync,
{
    name: &'static str,
    func: F,
}

impl<F> FunctionalBc<F>
where
    F: Fn(&ConsVar, BoundarySide, &dyn Eos, &BoundaryFaceContext) -> ConsVar + Send + Sync,
{
    pub fn new(name: &'static str, func: F) -> Self {
        Self { name, func }
    }
}

impl<F> BoundaryCondition for FunctionalBc<F>
where
    F: Fn(&ConsVar, BoundarySide, &dyn Eos, &BoundaryFaceContext) -> ConsVar + Send + Sync,
{
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        let ctx = BoundaryFaceContext {
            dn_wall: 0.0,
            kappa: None,
            face_centroid: [0.0; 3],
            time: 0.0,
        };
        (self.func)(interior, side, eos, &ctx)
    }

    fn ghost_with_context(
        &self,
        interior: &ConsVar,
        side: BoundarySide,
        eos: &dyn Eos,
        ctx: &BoundaryFaceContext,
    ) -> ConsVar {
        (self.func)(interior, side, eos, ctx)
    }

    fn needs_face_context(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        self.name
    }
}

/// A rule for the ghost state on one physical-boundary face, given the interior
/// owner state, which [`BoundarySide`] the face lies on, and the EOS.
pub trait BoundaryCondition: Send + Sync {
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, eos: &dyn Eos) -> ConsVar;
    /// Context-aware ghost fill used by [`boundary_system`] for flux-coupled
    /// boundary conditions such as [`RadiativeEquilibriumWall`]. Defaults to
    /// calling [`Self::ghost`].
    fn ghost_with_context(
        &self,
        interior: &ConsVar,
        side: BoundarySide,
        eos: &dyn Eos,
        _ctx: &BoundaryFaceContext,
    ) -> ConsVar {
        self.ghost(interior, side, eos)
    }
    /// Fill the ghost and return any prescribed or solved face temperature in kelvin.
    fn ghost_and_wall_temperature(
        &self,
        interior: &ConsVar,
        side: BoundarySide,
        eos: &dyn Eos,
        ctx: Option<&BoundaryFaceContext>,
    ) -> (ConsVar, Option<f64>) {
        let ghost = match ctx {
            Some(ctx) => self.ghost_with_context(interior, side, eos, ctx),
            None => self.ghost(interior, side, eos),
        };
        (ghost, None)
    }
    /// Whether this BC needs [`BoundaryFaceContext`] computed by [`boundary_system`].
    fn needs_face_context(&self) -> bool {
        false
    }
    fn is_periodic(&self) -> bool {
        false
    }
    /// The total-state inflow that this condition applies, whose misfits are then counted in
    /// [`InflowMisfits`].
    fn total_state_inflow(&self) -> Option<&TotalStateInflow> {
        None
    }
    /// Whether the faces of this condition are inflow faces to be counted in [`InflowMisfits`].
    fn is_watched_inflow(&self) -> bool {
        self.total_state_inflow().is_some()
    }
    /// Why this inflow does not fit the gas `interior`, or `None` if it does.
    fn inflow_misfit(
        &self,
        interior: &ConsVar,
        side: BoundarySide,
        eos: &dyn Eos,
    ) -> Option<InflowMisfit> {
        self.total_state_inflow()?.misfit(interior, side, eos)
    }
    fn name(&self) -> &'static str {
        "<unnamed>"
    }
}

// ─── Stock boundary conditions ───────────────────────────────────────────────

/// Supersonic outflow / zero-gradient: copy the interior state into the ghost.
pub struct SupersonicOutflow;
impl BoundaryCondition for SupersonicOutflow {
    fn ghost(&self, interior: &ConsVar, _side: BoundarySide, _eos: &dyn Eos) -> ConsVar {
        *interior
    }
    fn name(&self) -> &'static str {
        "SupersonicOutflow"
    }
}

/// Periodic side marker.
///
/// Unlike owner-only physical BCs, this does not synthesize a state from the
/// adjacent owner cell. Use [`StructuredBoundaryPlugin`] (or call
/// [`periodic_wrap_system`] before [`boundary_system`]) so the opposite owned slab
/// is copied through FIELD's forward pack/unpack path into the ghost slab.
pub struct Periodic;
impl BoundaryCondition for Periodic {
    fn ghost(&self, interior: &ConsVar, _side: BoundarySide, _eos: &dyn Eos) -> ConsVar {
        *interior
    }
    fn is_periodic(&self) -> bool {
        true
    }
    fn name(&self) -> &'static str {
        "Periodic"
    }
}

/// Supersonic inflow: prescribed `(ρ, u, v, w, p)`. Temperature derived via
/// `T = p / (ρ R)` (air).
pub struct SupersonicInflow {
    pub rho: f64,
    pub u: f64,
    pub v: f64,
    pub w: f64,
    pub p: f64,
}
impl BoundaryCondition for SupersonicInflow {
    fn ghost(&self, _interior: &ConsVar, _side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        let t = eos.temperature_from_p_rho(self.p, self.rho);
        eos.prim_to_cons(&PrimVar::new(self.rho, self.u, self.v, self.w, self.p, t))
    }
    fn name(&self) -> &'static str {
        "SupersonicInflow"
    }
}

/// Inviscid slip wall: reflect the wall-normal momentum, copy everything else.
pub struct SlipWall;
impl BoundaryCondition for SlipWall {
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, _eos: &dyn Eos) -> ConsVar {
        let mut state = *interior;
        match side.axis() {
            0 => state.rho_u = -state.rho_u,
            1 => state.rho_v = -state.rho_v,
            2 => state.rho_w = -state.rho_w,
            _ => unreachable!(),
        }
        state
    }
    fn name(&self) -> &'static str {
        "SlipWall"
    }
}

/// Viscous no-slip adiabatic wall: reflect *all* momentum so the wall-interpolated
/// velocity is zero (no-slip), keeping density and total energy (adiabatic).
pub struct NoSlipWall;
impl BoundaryCondition for NoSlipWall {
    fn ghost(&self, interior: &ConsVar, _side: BoundarySide, _eos: &dyn Eos) -> ConsVar {
        let mut state = *interior;
        state.rho_u = -state.rho_u;
        state.rho_v = -state.rho_v;
        state.rho_w = -state.rho_w;
        state
    }
    fn name(&self) -> &'static str {
        "NoSlipWall"
    }
}

/// Viscous no-slip isothermal wall with prescribed wall temperature `t_wall` (K)
/// and optional tangential wall velocity `wall_velocity` (m/s) (default zero).
///
/// The ghost cell is set by linear reflection across the wall face so the face
/// midpoint satisfies `u_face = wall_velocity`, `T_face = t_wall`, and zero
/// normal pressure gradient (`p_ghost = p_interior`):
///
/// ```text
///   u_ghost   = 2 * wall_velocity - u_interior
///   T_ghost   = max(2 * t_wall - T_interior, 0.1 * t_wall)
///   p_ghost   = p_interior
///   rho_ghost = rho_interior * (T_interior / T_ghost)
/// ```
///
/// Computing `rho_ghost = rho_interior * T_interior / T_ghost` preserves
/// `p_ghost = p_interior` and recovers `T_ghost` exactly through any ideal-gas
/// `Eos` without hardcoding `R`. The `0.1 * t_wall` floor prevents non-positive
/// ghost temperature when the first cell is hot; it acts from `T_interior > 1.9 t_wall`.
///
/// The heat flux of `field_efvm_solver::viscous_system` and of
/// `field_efvm_solver::axisym_viscous_system` is not limited by that floor: they use
/// `t_wall` itself, through [`WallFaceTemperatures`]. A wall whose ghost is changed after
/// the boundary step still takes the ghost temperature, and its heat flux is too small
/// where the floor acts.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IsothermalWall {
    /// Prescribed wall temperature (K) (strictly positive).
    pub t_wall: f64,
    /// Prescribed wall velocity `[u, v, w]` (m/s) (`[0.0; 3]` for a stationary wall).
    pub wall_velocity: [f64; 3],
}

impl IsothermalWall {
    /// Stationary no-slip isothermal wall at `t_wall` (K).
    pub fn stationary(t_wall: f64) -> Self {
        assert!(
            t_wall > 0.0 && t_wall.is_finite(),
            "IsothermalWall temperature must be positive and finite, got {t_wall}"
        );
        Self {
            t_wall,
            wall_velocity: [0.0; 3],
        }
    }

    /// Moving no-slip isothermal wall at `t_wall` (K) and `wall_velocity` (m/s).
    pub fn moving(t_wall: f64, wall_velocity: [f64; 3]) -> Self {
        assert!(
            t_wall > 0.0 && t_wall.is_finite(),
            "IsothermalWall temperature must be positive and finite, got {t_wall}"
        );
        Self {
            t_wall,
            wall_velocity,
        }
    }
}

impl BoundaryCondition for IsothermalWall {
    fn ghost(&self, interior: &ConsVar, _side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        let prim = eos.cons_to_prim(interior);
        let t_ghost = (2.0 * self.t_wall - prim.t).max(0.1 * self.t_wall);
        let rho_ghost = eos.isothermal_wall_ghost_density(prim.rho, prim.p, prim.t, t_ghost);
        let mirrored = PrimVar::new(
            rho_ghost,
            2.0 * self.wall_velocity[0] - prim.u,
            2.0 * self.wall_velocity[1] - prim.v,
            2.0 * self.wall_velocity[2] - prim.w,
            prim.p,
            t_ghost,
        );
        eos.prim_to_cons(&mirrored)
    }
    fn ghost_and_wall_temperature(
        &self,
        interior: &ConsVar,
        side: BoundarySide,
        eos: &dyn Eos,
        _ctx: Option<&BoundaryFaceContext>,
    ) -> (ConsVar, Option<f64>) {
        (self.ghost(interior, side, eos), Some(self.t_wall))
    }
    fn name(&self) -> &'static str {
        "IsothermalWall"
    }
}

/// Viscous no-slip radiative-equilibrium wall enforcing the surface energy
/// balance `q_conv = emissivity * sigma * (T_w^4 - t_ambient^4)`.
///
/// At each boundary face, the equilibrium surface temperature `T_w` is solved
/// via damped Newton iteration ([`solve_radiative_equilibrium_temperature`]):
///
/// ```text
///   (k / dn_wall) * (T_interior - T_w) = emissivity * sigma * (T_w^4 - t_ambient^4)
/// ```
///
/// where `dn_wall` is the wall-normal distance from the interior cell centroid
/// to the boundary face and `k` is the fluid thermal conductivity. Once `T_w`
/// is determined, the ghost cell is populated by linear reflection about `T_w`
/// at zero normal pressure gradient (matching [`IsothermalWall`]):
///
/// ```text
///   u_ghost   = 2 * wall_velocity - u_interior
///   T_ghost   = max(2 * T_w - T_interior, 0.1 * T_w)
///   p_ghost   = p_interior
///   rho_ghost = rho_interior * (T_interior / T_ghost)
/// ```
///
/// Setting `emissivity = 0.0` recovers an adiabatic no-slip wall (`T_w = T_interior`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RadiativeEquilibriumWall {
    /// Surface hemispherical emissivity `ε ∈ [0, 1]`.
    pub emissivity: f64,
    /// Far-field radiative sink / ambient temperature `T_amb ≥ 0` (K) (`0.0` for deep space).
    pub t_ambient: f64,
    /// Prescribed wall velocity `[u, v, w]` (m/s) (`[0.0; 3]` for a stationary wall).
    pub wall_velocity: [f64; 3],
    /// Optional fallback conductivity `k` (W/(m·K)) when called without mesh transport context.
    pub fallback_kappa: Option<f64>,
    /// Optional fallback wall-normal distance `dn_wall` (m) when called outside [`boundary_system`].
    pub fallback_dn_wall: Option<f64>,
}

impl RadiativeEquilibriumWall {
    /// Stationary radiative-equilibrium wall with surface `emissivity` (`ε ∈ [0, 1]`)
    /// radiating to deep space (`t_ambient = 0.0` K).
    pub fn new(emissivity: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&emissivity) && emissivity.is_finite(),
            "RadiativeEquilibriumWall emissivity must be in [0, 1], got {emissivity}"
        );
        Self {
            emissivity,
            t_ambient: 0.0,
            wall_velocity: [0.0; 3],
            fallback_kappa: None,
            fallback_dn_wall: None,
        }
    }

    /// Set the far-field radiative sink / ambient temperature `t_ambient` (K) (`>= 0.0`).
    pub fn with_ambient(mut self, t_ambient: f64) -> Self {
        assert!(
            t_ambient >= 0.0 && t_ambient.is_finite(),
            "RadiativeEquilibriumWall t_ambient must be non-negative and finite, got {t_ambient}"
        );
        self.t_ambient = t_ambient;
        self
    }

    /// Set the prescribed wall velocity `[u, v, w]` (m/s).
    pub fn with_wall_velocity(mut self, wall_velocity: [f64; 3]) -> Self {
        self.wall_velocity = wall_velocity;
        self
    }

    /// Provide fallback `(kappa, dn_wall)` for direct [`BoundaryCondition::ghost`]
    /// calls outside [`boundary_system`].
    pub fn with_fallback_geometry(mut self, kappa: f64, dn_wall: f64) -> Self {
        assert!(
            kappa > 0.0 && kappa.is_finite(),
            "RadiativeEquilibriumWall fallback kappa must be positive and finite, got {kappa}"
        );
        assert!(
            dn_wall > 0.0 && dn_wall.is_finite(),
            "RadiativeEquilibriumWall fallback dn_wall must be positive and finite, got {dn_wall}"
        );
        self.fallback_kappa = Some(kappa);
        self.fallback_dn_wall = Some(dn_wall);
        self
    }

    /// Solve the equilibrium surface temperature `T_w` (K) for an adjacent fluid
    /// temperature `t_interior` (K), conductivity `kappa` (W/(m·K)), and
    /// wall-normal distance `dn_wall` (m).
    #[inline]
    pub fn surface_temperature(&self, t_interior: f64, kappa: f64, dn_wall: f64) -> f64 {
        solve_radiative_equilibrium_temperature(
            t_interior,
            kappa,
            dn_wall,
            self.emissivity,
            self.t_ambient,
        )
    }

    fn reflect_for_wall_temp(&self, prim: &PrimVar, t_wall: f64, eos: &dyn Eos) -> ConsVar {
        let t_ghost = (2.0 * t_wall - prim.t).max(0.1 * t_wall);
        let rho_ghost = prim.rho * (prim.t / t_ghost);
        let mirrored = PrimVar::new(
            rho_ghost,
            2.0 * self.wall_velocity[0] - prim.u,
            2.0 * self.wall_velocity[1] - prim.v,
            2.0 * self.wall_velocity[2] - prim.w,
            prim.p,
            t_ghost,
        );
        eos.prim_to_cons(&mirrored)
    }
}

impl BoundaryCondition for RadiativeEquilibriumWall {
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        self.ghost_and_wall_temperature(interior, side, eos, None).0
    }

    fn ghost_with_context(
        &self,
        interior: &ConsVar,
        side: BoundarySide,
        eos: &dyn Eos,
        ctx: &BoundaryFaceContext,
    ) -> ConsVar {
        self.ghost_and_wall_temperature(interior, side, eos, Some(ctx)).0
    }

    fn ghost_and_wall_temperature(
        &self,
        interior: &ConsVar,
        _side: BoundarySide,
        eos: &dyn Eos,
        ctx: Option<&BoundaryFaceContext>,
    ) -> (ConsVar, Option<f64>) {
        let prim = eos.cons_to_prim(interior);
        let kappa = ctx.and_then(|c| c.kappa).or(self.fallback_kappa);
        let dn_wall = ctx
            .map(|c| c.dn_wall)
            .filter(|dn| *dn > 0.0 && dn.is_finite())
            .or(self.fallback_dn_wall);
        let t_wall = match (kappa, dn_wall) {
            (Some(k), Some(dn)) => Some(self.surface_temperature(prim.t, k, dn)),
            _ => None,
        };
        (self.reflect_for_wall_temp(&prim, t_wall.unwrap_or(prim.t), eos), t_wall)
    }

    fn needs_face_context(&self) -> bool {
        true
    }

    fn name(&self) -> &'static str {
        "RadiativeEquilibriumWall"
    }
}

/// Symmetry plane: identical to [`SlipWall`] for the Euler equations.
pub struct Symmetry;
impl BoundaryCondition for Symmetry {
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        SlipWall.ghost(interior, side, eos)
    }
    fn name(&self) -> &'static str {
        "Symmetry"
    }
}

/// Subsonic inflow with prescribed density and velocity; the pressure comes from the cell inside.
///
/// **It does not hold a temperature.** Density and pressure fix it, for a perfect gas `T = p / (ρ R)`
/// with the pressure `p` inside. The gas is at the intended temperature only while the pressure inside
/// is the one for which `rho` was chosen; if that doubles, the gas comes in twice as hot. The mass flow
/// `ρ u` does hold. Use [`MassFlowInflow`] where the temperature matters and the pressure can change.
pub struct SubsonicInflow {
    pub rho: f64,
    pub u: f64,
    pub v: f64,
    pub w: f64,
    /// **Without effect**: the stock gas laws take the energy from density and pressure.
    pub t: f64,
}
impl BoundaryCondition for SubsonicInflow {
    fn ghost(&self, interior: &ConsVar, _side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        let p_interior = eos.pressure(interior);
        eos.prim_to_cons(&PrimVar::new(self.rho, self.u, self.v, self.w, p_interior, self.t))
    }
    fn name(&self) -> &'static str {
        "SubsonicInflow"
    }
}

/// Subsonic inflow with prescribed mass flow per area of the side, temperature and direction.
///
/// The pressure comes from the cell inside, the density from the gas law at that pressure and the
/// prescribed temperature, the speed from the mass flow. So neither mass flow nor temperature depends on
/// how the pressure inside develops. Any [`Eos`] works that solves
/// [`isothermal_wall_ghost_density`](Eos::isothermal_wall_ghost_density), as the stock ones do. Species
/// that a program carries beside [`CfdState`] need their own inflow value.
///
/// - **Near Mach 1.** If the pressure inside is too low for the mass flow, the normal speed stays at that
///   of sound and the inflow has the higher pressure of sonic flow, like a choked nozzle. Mass flow and
///   temperature still hold. Supersonic inflow needs [`SupersonicInflow`].
/// - **Backflow.** The state at the side always flows inwards. The flux follows from it and from the gas
///   inside, as at every face, so gas that runs against the inflow, for example behind a strong wave,
///   lowers the mass that enters or leaves through the side until the pressure inside has risen. In a
///   steady flow the prescribed mass enters.
/// - **Fast filling at very low speed.** Small differences in pressure then change the flux much. With a
///   second-order flux, a duct filled at about Mach 0.02 to several times its pressure took up to 4 % too
///   much mass.
/// - **Sound** is reflected. A pulse that arrives at Mach number `M` comes back with
///   `(1 - γ M) / (1 + γ M)` of its pressure: always weaker, and with the same sign only below
///   `M = 1 / γ`, about 0.7.
///
/// Faces that are choked or let gas out are counted in [`InflowMisfits`], with a warning the first time.
/// Whether gas leaves is taken from the first-order [`Hllc`] flux at the side. With HLLC in the solver the
/// tests miss no outflow above a hundredth of `flow`, with gas inside at a third to three times `t`.
/// Another flux can change its sign elsewhere, mainly if the temperatures differ much and the inflow is
/// fast. The count needs [`BoundaryPlugin`] or [`StructuredBoundaryPlugin`] and the `IntegratorPlugin` of
/// the solver.
///
/// The side must be normal to a coordinate axis, or the mass flow counts per area normal to that axis.
#[derive(Clone, Copy, Debug)]
pub struct MassFlowInflow {
    flow: f64,
    t: f64,
    direction: [f64; 3],
}

impl MassFlowInflow {
    /// Inflow of `flow` (kg/(m² s)) through the side, at the static temperature `t` (K), along
    /// `direction`, of any length. `flow` counts per area of the side, also for an oblique direction.
    ///
    /// # Panics
    /// If `flow` or `t` is not positive and finite, or `direction` has no length.
    pub fn new(flow: f64, t: f64, direction: [f64; 3]) -> Self {
        let [x, y, z] = direction;
        let length = x.hypot(y).hypot(z);
        assert!(
            [flow, t, length].iter().all(|x| x.is_finite() && *x > 0.0),
            "MassFlowInflow needs a positive mass flow and temperature and a direction, \
             not {flow} kg/(m² s), {t} K and {direction:?}"
        );
        Self { flow, t, direction: direction.map(|d| d / length) }
    }

    /// The state at the side, and whether the inflow is choked.
    fn state(&self, interior: &ConsVar, side: BoundarySide, eos: &dyn Eos) -> (ConsVar, bool) {
        let inward = self.direction[side.axis()] * if (side as usize).is_multiple_of(2) { 1.0 } else { -1.0 };
        assert!(
            inward > 0.0,
            "the direction {:?} of MassFlowInflow at {side:?} must point into the domain",
            self.direction
        );
        let inside = eos.cons_to_prim(interior);
        let state = |p: f64| {
            let rho = eos.isothermal_wall_ghost_density(inside.rho * (p / inside.p), p, inside.t, self.t);
            let [u, v, w] = self.direction.map(|d| d * self.flow / (rho * inward));
            let ghost = eos.prim_to_cons(&PrimVar::new(rho, u, v, w, p, self.t));
            (ghost, self.flow / (rho * eos.sound_speed(&ghost)))
        };
        let mut p = inside.p;
        let (mut ghost, mut mach) = state(p);
        let choked = mach > 1.0;
        if choked {
            // The normal Mach number goes with 1 / p, exactly so if the speed of sound depends on
            // temperature alone. For others a few steps are enough.
            for _ in 0..30 {
                p *= mach;
                (ghost, mach) = state(p);
                if (mach - 1.0).abs() < 1e-9 {
                    break;
                }
            }
            assert!((mach - 1.0).abs() < 1e-2, "{self:?} finds no sonic state for {inside:?}");
        }
        // A state that is not finite is handed on, for the checks of the solver.
        (ghost, choked)
    }
}

impl BoundaryCondition for MassFlowInflow {
    /// # Panics
    /// If the direction does not point into the domain, or the gas law finds no density for the
    /// temperature.
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        self.state(interior, side, eos).0
    }

    fn is_watched_inflow(&self) -> bool {
        true
    }

    /// Gas leaves where the HLLC flux between the state at the side and the gas inside points outwards.
    fn inflow_misfit(
        &self,
        interior: &ConsVar,
        side: BoundarySide,
        eos: &dyn Eos,
    ) -> Option<InflowMisfit> {
        let (ghost, choked) = self.state(interior, side, eos);
        let axis = side.axis();
        let leaves = if self.direction[axis] > 0.0 {
            Hllc.flux(&ghost, interior, eos, axis).rho < 0.0
        } else {
            Hllc.flux(interior, &ghost, eos, axis).rho > 0.0
        };
        if leaves {
            Some(InflowMisfit::Stopped)
        } else if choked {
            Some(InflowMisfit::Choked)
        } else {
            None
        }
    }

    fn name(&self) -> &'static str {
        "MassFlowInflow"
    }
}

/// Subsonic inflow with prescribed total pressure, total temperature and direction; it reflects sound.
///
/// The outgoing invariant `u_n + 2 a / (γ - 1)` of the gas inside sets the speed. Behind the face that gas
/// has the pressure and normal velocity of the inflow, but it keeps its own temperature, so the two gases
/// meet in a contact: gas at rest with the pressure `p0` stays at rest, cold or hot. The gas must be
/// calorically perfect.
///
/// A pulse of sound that arrives at Mach number `M` through gas of the inflow's temperature comes back with
/// `-(1 - M) / (1 + M)` of its pressure. In gas of another temperature, `M` in this is the speed of the inflow
/// times its density, over the density times the speed of sound of the gas inside. Above 1 the sign changes.
///
/// For some gas inside no such inflow exists. The outgoing invariant is then given up, the total state
/// is kept, and the face is counted in [`InflowMisfits`]:
/// - If the gas inside asks for flow out of the inflow, as in the start-up or if its pressure is too high,
///   the face has gas at rest with the total pressure and temperature. It is no wall: gas that runs back
///   leaves, and the flux follows from the two states at the face.
/// - If it asks for more than the normal speed of sound, the face has that speed. Supersonic inflow
///   needs [`SupersonicInflow`].
///
/// Such faces in the final steps mean that the prescribed state does not fit the flow.
///
/// The count and its warning need [`BoundaryPlugin`] or [`StructuredBoundaryPlugin`] and the
/// `IntegratorPlugin` of the solver. An app that registers [`boundary_system`] or the integrator by hand
/// gets the same ghost states, but no count and no warning.
///
/// The side must be normal to a coordinate axis. The boundary plugins refuse others, such as the sheared
/// side of an axisymmetric mesh.
#[derive(Clone, Copy, Debug)]
pub struct TotalStateInflow {
    p0: f64,
    t0: f64,
    direction: [f64; 3],
}

impl TotalStateInflow {
    /// Inflow with total pressure `p0` (Pa) and total temperature `t0` (K) along `direction`, of any
    /// length.
    ///
    /// # Panics
    /// If `p0` or `t0` is not positive and finite, or `direction` has no length.
    pub fn new(p0: f64, t0: f64, direction: [f64; 3]) -> Self {
        let [x, y, z] = direction;
        let length = x.hypot(y).hypot(z);
        assert!(
            [p0, t0, length].iter().all(|x| x.is_finite() && *x > 0.0),
            "TotalStateInflow needs a positive total pressure and temperature and a direction, \
             not {p0} Pa, {t0} K and {direction:?}"
        );
        Self { p0, t0, direction: direction.map(|d| d / length) }
    }

    /// Why no inflow fits the state `interior`, or `None` if one does.
    pub fn misfit(
        &self,
        interior: &ConsVar,
        side: BoundarySide,
        eos: &dyn Eos,
    ) -> Option<InflowMisfit> {
        self.speed(interior, side, eos).1
    }

    /// Speed along the direction, and whether it had to be limited.
    ///
    /// With `b = (γ - 1) / 2`, the outward velocity `u_n` and the part `m` of the direction along the
    /// inward normal, the invariant `k = a_i + b u_n` of the gas inside gives `a_c = k + b m V` for the sound
    /// speed `a_c` of that gas at the face. It gets there without heat, so `a_c` goes with `p^(b / γ)`, as the
    /// sound speed `a` of the inflow does. So `a_c = s a`, with the ratio `s` of the two at the pressure `p0`.
    /// With the total temperature, `a² + b V² = a0²`, that gives `(s² + b m²) V² + 2 k m V = c` with
    /// `b c = (s a0)² - k²`. Gas inside with the entropy of the inflow has `s = 1`.
    ///
    /// A strong shock into the gas inside is not free of heat. The speed is then too low: with a tenth of `p0`
    /// inside by up to 4 % for gas at rest down to a quarter of `t0`, by 10 % for very cold gas, and by more
    /// against strong backflow.
    fn speed(
        &self,
        interior: &ConsVar,
        side: BoundarySide,
        eos: &dyn Eos,
    ) -> (f64, Option<InflowMisfit>) {
        assert!(
            eos.is_calorically_perfect(),
            "TotalStateInflow needs a calorically perfect gas, such as IdealGas"
        );
        let axis = side.axis();
        let outward = match side {
            BoundarySide::XLo | BoundarySide::YLo | BoundarySide::ZLo => -1.0,
            BoundarySide::XHi | BoundarySide::YHi | BoundarySide::ZHi => 1.0,
        };
        let m = -outward * self.direction[axis];
        assert!(
            m > 0.0,
            "the direction {:?} of TotalStateInflow at {side:?} must point into the domain",
            self.direction
        );
        let gamma = eos.gamma(self.t0);
        let b = 0.5 * (gamma - 1.0);
        let a0_sq = gamma * eos.r_gas() * self.t0;
        let a_inside = eos.sound_speed(interior);
        let p = eos.pressure(interior);
        let back = b * outward * interior.velocity()[axis];
        // At low speed `s a0` and `k` are almost equal. Their difference comes from that of the pressures.
        let rise = a_inside * (b / gamma * ((self.p0 - p) / p).ln_1p()).exp_m1();
        let k = a_inside + back;
        let s = (a_inside + rise) / a0_sq.sqrt();
        // `k` falls from s a0 at rest to (s - b) m V where the normal speed m V is that of sound.
        let sonic = (a0_sq / (b + m * m)).sqrt();
        if rise <= back {
            (0.0, Some(InflowMisfit::Stopped))
        } else if k <= (s - b) * m * sonic {
            (sonic, Some(InflowMisfit::Choked))
        } else {
            // The positive root, also in a form without cancellation.
            let c = (rise - back) * (a_inside + rise + k) / b;
            let h = k * m;
            (c / (h + (h * h + (s * s + b * m * m) * c).sqrt()), None)
        }
    }
}

impl BoundaryCondition for TotalStateInflow {
    fn ghost(&self, interior: &ConsVar, side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        let (speed, _) = self.speed(interior, side, eos);
        let (gamma, r) = (eos.gamma(self.t0), eos.r_gas());
        let ratio = 1.0 - 0.5 * (gamma - 1.0) * speed * speed / (gamma * r * self.t0);
        let t = self.t0 * ratio;
        let p = self.p0 * ratio.powf(gamma / (gamma - 1.0));
        let [u, v, w] = self.direction.map(|d| d * speed);
        eos.prim_to_cons(&PrimVar::new(p / (r * t), u, v, w, p, t))
    }

    fn total_state_inflow(&self) -> Option<&TotalStateInflow> {
        Some(self)
    }

    fn name(&self) -> &'static str {
        "TotalStateInflow"
    }
}

/// Subsonic pressure outlet: prescribed back pressure; ρ and velocity
/// extrapolated from the interior; T recomputed for consistency.
pub struct PressureOutlet {
    pub p: f64,
}
impl BoundaryCondition for PressureOutlet {
    fn ghost(&self, interior: &ConsVar, _side: BoundarySide, eos: &dyn Eos) -> ConsVar {
        let mut prim = eos.cons_to_prim(interior);
        prim.p = self.p;
        prim.t = eos.temperature_from_p_rho(self.p, prim.rho);
        eos.prim_to_cons(&prim)
    }
    fn name(&self) -> &'static str {
        "PressureOutlet"
    }
}

// ─── BoundaryRegistry ────────────────────────────────────────────────────────

/// Per-side boundary conditions, indexed by [`BoundarySide`] (`0..6`).
#[derive(Clone)]
pub struct BoundaryRegistry {
    sides: [Arc<dyn BoundaryCondition>; 6],
}

impl Default for BoundaryRegistry {
    /// All six sides default to [`SupersonicOutflow`] (zero-gradient).
    fn default() -> Self {
        Self {
            sides: std::array::from_fn(|_| Arc::new(SupersonicOutflow) as Arc<dyn BoundaryCondition>),
        }
    }
}

impl BoundaryRegistry {
    /// Set the BC on one side.
    pub fn set<B: BoundaryCondition + 'static>(&mut self, side: BoundarySide, bc: B) -> &mut Self {
        self.sides[side as usize] = Arc::new(bc);
        self
    }

    /// Builder form of [`set`](Self::set).
    pub fn with<B: BoundaryCondition + 'static>(mut self, side: BoundarySide, bc: B) -> Self {
        self.set(side, bc);
        self
    }

    /// Set both sides of an axis (0=x, 1=y, 2=z) to the same BC.
    pub fn with_axis<B: BoundaryCondition + 'static>(mut self, axis: usize, bc: B) -> Self {
        let arc: Arc<dyn BoundaryCondition> = Arc::new(bc);
        self.sides[2 * axis] = Arc::clone(&arc);
        self.sides[2 * axis + 1] = arc;
        self
    }

    pub fn get(&self, side: BoundarySide) -> &dyn BoundaryCondition {
        &*self.sides[side as usize]
    }

    pub fn is_periodic(&self, side: BoundarySide) -> bool {
        self.get(side).is_periodic()
    }

    /// Reject a half-periodic axis before a solver can step it.
    ///
    /// A periodic boundary is a paired topological identification: setting it
    /// on only one side would wrap one ghost slab and leave the opposite side
    /// to an unrelated physical BC. [`with_axis`](Self::with_axis) configures
    /// a valid pair atomically; this check makes the more general
    /// [`with`](Self::with)/[`set`](Self::set) API fail clearly when it is used
    /// to build an invalid pair.
    pub fn validate_periodic_pairs(&self) -> Result<(), String> {
        for axis in 0..3 {
            let lo = BoundarySide::from_index((2 * axis) as u32).expect("valid boundary side");
            let hi = BoundarySide::from_index((2 * axis + 1) as u32).expect("valid boundary side");
            if self.is_periodic(lo) != self.is_periodic(hi) {
                return Err(format!(
                    "periodic boundary on axis {axis} requires both {lo:?} and {hi:?}; use BoundaryRegistry::with_axis(axis, Periodic)"
                ));
            }
        }
        Ok(())
    }
}

// ─── Plugin + system ─────────────────────────────────────────────────────────

/// Installs the [`BoundaryRegistry`] and the `Boundary`-phase ghost-fill system.
///
/// Generic over the mesh, defaulting to `UniformMesh` so `BoundaryPlugin::new(..)`
/// keeps working unchanged; a forest app uses `BoundaryPlugin::<ForestMesh>::new(..)`.
pub struct BoundaryPlugin<M: field_core::FvMesh = field_core::UniformMesh> {
    registry: BoundaryRegistry,
    _marker: std::marker::PhantomData<fn() -> M>,
}

impl<M: field_core::FvMesh> Default for BoundaryPlugin<M> {
    fn default() -> Self {
        Self { registry: BoundaryRegistry::default(), _marker: std::marker::PhantomData }
    }
}

impl<M: field_core::FvMesh> BoundaryPlugin<M> {
    pub fn new(registry: BoundaryRegistry) -> Self {
        Self { registry, _marker: std::marker::PhantomData }
    }
}

impl<M: field_core::FvMesh> Plugin for BoundaryPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.registry.clone());
        app.add_resource(WallFaceTemperatures::default());
        app.add_resource(InflowMisfits::default());
        app.add_update_system(boundary_system::<M>, field_core::MeshScheduleSet::Boundary);
        app.add_update_system(inflow_misfit_system::<M>, field_core::MeshScheduleSet::Boundary);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["boundary_conditions"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh"]
    }
}

/// Structured-grid boundary plugin that supports [`Periodic`] sides on a
/// serial mesh.
///
/// It first fills periodic ghost slabs by wrapping all forward-registered FIELD
/// data on any periodic axis FIELD's halo plan does *not* wrap, then applies the
/// owner-only BC fill on non-periodic physical sides. An axis the halo plan does
/// wrap is left exactly as the `Halo` phase left it. A periodic axis that is
/// neither wrapped by the plan nor safe to wrap rank-locally (because the mesh
/// has halo links) fails at setup rather than silently wrapping rank-local
/// data — see [`validate_periodic_mesh`].
pub struct StructuredBoundaryPlugin<M: field_core::StructuredMesh = field_core::UniformMesh> {
    registry: BoundaryRegistry,
    _marker: std::marker::PhantomData<fn() -> M>,
}

impl<M: field_core::StructuredMesh> Default for StructuredBoundaryPlugin<M> {
    fn default() -> Self {
        Self { registry: BoundaryRegistry::default(), _marker: std::marker::PhantomData }
    }
}

impl<M: field_core::StructuredMesh> StructuredBoundaryPlugin<M> {
    pub fn new(registry: BoundaryRegistry) -> Self {
        Self { registry, _marker: std::marker::PhantomData }
    }
}

impl<M: field_core::StructuredMesh> Plugin for StructuredBoundaryPlugin<M> {
    fn build(&self, app: &mut App) {
        self.registry
            .validate_periodic_pairs()
            .unwrap_or_else(|message| panic!("invalid periodic boundary configuration: {message}"));
        app.add_resource(self.registry.clone());
        app.add_resource(WallFaceTemperatures::default());
        app.add_resource(InflowMisfits::default());
        app.add_update_system(periodic_wrap_system::<M>, field_core::MeshScheduleSet::Boundary);
        app.add_update_system(boundary_system::<M>, field_core::MeshScheduleSet::Boundary);
        app.add_update_system(inflow_misfit_system::<M>, field_core::MeshScheduleSet::Boundary);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["boundary_conditions"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh"]
    }
}

/// Wrap periodic structured ghost slabs using FIELD's forward pack/unpack
/// semantics. Only side slabs are filled; face-based FVM fluxes and Cartesian
/// reconstruction read these axis ghosts, while corners stay outside the current
/// FIELD face-halo contract.
///
/// An axis that FIELD's own halo plan wraps
/// ([`field_core::HaloPlan::periodicity`]) is **skipped**: the `Halo` phase ran
/// before this one and has already written those ghosts from their true owner,
/// which under a rank split is a different rank's data than the rank-local
/// opposite slab. Overwriting it here is precisely the silent corruption
/// [`validate_periodic_mesh`] exists to prevent.
pub fn periodic_wrap_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    bcs: Res<BoundaryRegistry>,
) {
    validate_periodic_mesh(&*mesh, &bcs)
        .unwrap_or_else(|message| panic!("unsupported periodic boundary configuration: {message}"));
    if reg.forward_size() == 0 {
        return;
    }

    let wrapped_by_halo = mesh.halo_plan().periodicity();
    let dims = mesh.dims();
    let totals = mesh.total_dims();
    let ng = mesh.n_ghost();
    for axis in 0..3 {
        if dims[axis] == 0 || wrapped_by_halo.axis(axis) {
            continue;
        }
        let lo = BoundarySide::from_index((2 * axis) as u32).expect("valid boundary side");
        let hi = BoundarySide::from_index((2 * axis + 1) as u32).expect("valid boundary side");
        if bcs.is_periodic(lo) {
            wrap_side(&*mesh, &reg, axis, false, dims, totals, ng);
        }
        if bcs.is_periodic(hi) {
            wrap_side(&*mesh, &reg, axis, true, dims, totals, ng);
        }
    }
}

/// Validate that a periodic registry can be applied to `mesh` without making a
/// rank-local wrap masquerade as a global periodic boundary.
///
/// Per periodic axis, exactly one of two things must supply the ghost band:
///
/// * **FIELD's halo plan**, when [`field_core::HaloPlan::periodicity`] covers
///   that axis. The plan then owns the band outright — a cross-rank link where
///   the process grid splits the axis, a self-owned
///   [`field_core::HaloLocalCopy`] where it does not — and
///   [`periodic_wrap_system`] leaves the axis alone. This is accepted on any
///   number of ranks.
/// * **[`periodic_wrap_system`]'s rank-local slab copy**, when the plan does not
///   wrap the axis. That copy reads this rank's own opposite *owned* slab, which
///   is the true global periodic neighbour only when the mesh has no halo links
///   at all, so it is accepted only on an undecomposed mesh.
///
/// The rejected case is a periodic BC on an unwrapped axis of a mesh that *does*
/// have halo links: the periodic partner may live on a non-adjacent rank that
/// this crate does not exchange with, and copying the local slab instead would
/// evolve a different, silently non-periodic problem. The error names the axis
/// and how to build the mesh so the wrap exists.
///
/// Note that a *periodic* single-rank mesh is deliberately **not**
/// [`field_core::HaloPlan::is_serial`] under FIELD's contract — it has local
/// copies that must run — so it reaches this function by the first route, not
/// the second.
pub fn validate_periodic_mesh<M: FvMesh>(mesh: &M, bcs: &BoundaryRegistry) -> Result<(), String> {
    let plan = mesh.halo_plan();
    if plan.is_serial() {
        // No halo links and no self-owned periodic blocks: every ghost band is
        // this rank's to fill, and the opposite owned slab is the global
        // periodic neighbour. The rank-local wrap is exact.
        return Ok(());
    }
    let wrapped = plan.periodicity();
    let unwrapped: Vec<usize> = (0..3)
        .filter(|&axis| {
            let lo = BoundarySide::from_index((2 * axis) as u32).expect("valid boundary side");
            let hi = BoundarySide::from_index((2 * axis + 1) as u32).expect("valid boundary side");
            (bcs.is_periodic(lo) || bcs.is_periodic(hi)) && !wrapped.axis(axis)
        })
        .collect();
    if !unwrapped.is_empty() {
        return Err(format!(
            "periodic boundary on axis {unwrapped:?} is not carried by this mesh's halo plan \
             (the plan wraps {:?}), and the mesh has halo links, so the opposite owned slab is \
             not the global periodic neighbour. Build the mesh with the wrap — \
             UniformMeshPlugin::new(cfg).with_halo_periodicity(HaloPeriodicity::on([..])) or \
             UniformMesh::try_from_config_decomposed_periodic(.., HaloPeriodicity::on([..])) \
             — or run undecomposed on one rank.",
            wrapped.axes
        ));
    }
    Ok(())
}

fn wrap_side<M: StructuredMesh>(
    mesh: &M,
    reg: &FieldRegistry,
    axis: usize,
    high_side: bool,
    dims: [usize; 3],
    totals: [usize; 3],
    ng: usize,
) {
    let other_a = (axis + 1) % 3;
    let other_b = (axis + 2) % 3;
    let per = reg.forward_size();
    let mut raw = [0usize; 3];
    let mut src_raw = [0usize; 3];
    let mut buf = Vec::with_capacity(per);
    for g in 0..ng {
        if high_side {
            raw[axis] = ng + dims[axis] + g;
            src_raw[axis] = ng + (g % dims[axis]);
        } else {
            raw[axis] = g;
            src_raw[axis] = ng + ((dims[axis] + g).wrapping_sub(ng) % dims[axis]);
        }
        for a in ng..totals[other_a] - ng {
            raw[other_a] = a;
            src_raw[other_a] = a;
            for b in ng..totals[other_b] - ng {
                raw[other_b] = b;
                src_raw[other_b] = b;
                let src = mesh.idx_raw(src_raw[0], src_raw[1], src_raw[2]);
                let dst = mesh.idx_raw(raw[0], raw[1], raw[2]);
                buf.clear();
                reg.pack_forward_all(src, &mut buf);
                let consumed = reg.unpack_forward_all(dst, &buf);
                debug_assert_eq!(consumed, per, "periodic wrap size mismatch");
            }
        }
    }
}

/// Fill physical ghosts and refresh [`WallFaceTemperatures`] when registered by a plugin or caller.
#[allow(clippy::too_many_arguments)]
pub fn boundary_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    bcs: Res<BoundaryRegistry>,
    eos: Res<EosResource>,
    transport: Option<Res<TransportModel>>,
    visc: Option<Res<Viscosity>>,
    pr: Option<Res<Prandtl>>,
    btime: Option<Res<BoundaryTime>>,
    mut walls: Option<ResMut<WallFaceTemperatures>>,
) {
    if let Some(field) = walls.as_deref_mut() {
        field.clear();
    }
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let transport_ref = transport.as_deref().copied();
    let visc_ref = visc.as_deref().copied();
    let pr_val = pr.as_deref().copied().unwrap_or(Prandtl::AIR);
    let time = btime.as_deref().map_or(0.0, |t| t.0);
    mesh.for_each_face(&mut |f| {
        if let Some(p) = f.patch {
            let side = BoundarySide::from_index(p).expect("valid boundary side");
            if bcs.is_periodic(side) {
                return;
            }
            let bc = bcs.get(side);
            let interior = state.u[f.owner];
            let ctx = if bc.needs_face_context() {
                let cc = mesh.cell_centroid(f.owner);
                let fc = f.centroid;
                let an = f.area_normal;
                let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
                let dn_wall = if area > 0.0 {
                    ((fc[0] - cc[0]) * an[0] + (fc[1] - cc[1]) * an[1] + (fc[2] - cc[2]) * an[2])
                        .abs()
                        / area
                } else {
                    ((fc[0] - cc[0]).powi(2) + (fc[1] - cc[1]).powi(2) + (fc[2] - cc[2]).powi(2))
                        .sqrt()
                };
                let kappa = if let Some(tm) = transport_ref {
                    let t_int = eos.cons_to_prim(&interior).t;
                    Some(tm.kappa(t_int, eos.cp(t_int)))
                } else if let Some(v) = visc_ref {
                    let t_int = eos.cons_to_prim(&interior).t;
                    Some(thermal_conductivity_cp(v.mu(t_int), eos.cp(t_int), pr_val))
                } else {
                    None
                };
                Some(BoundaryFaceContext {
                    dn_wall,
                    kappa,
                    face_centroid: fc,
                    time,
                })
            } else {
                None
            };
            let (ghost, temperature) = bc.ghost_and_wall_temperature(&interior, side, eos, ctx.as_ref());
            state.u[f.other] = ghost;
            if let (Some(field), Some(t)) = (walls.as_deref_mut(), temperature) {
                field.insert(f.owner, f.other, ghost, t);
            }
        }
    });
}

/// Mark the faces where a watched inflow does not fit the gas inside; nothing without one. Refuse faces of
/// a [`TotalStateInflow`] that are not normal to an axis.
///
/// It reads only the cells inside, which [`boundary_system`] does not change.
fn inflow_misfit_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    bcs: Res<BoundaryRegistry>,
    eos: Res<EosResource>,
    mut misfits: ResMut<InflowMisfits>,
) {
    if !bcs.sides.iter().any(|bc| bc.is_watched_inflow()) {
        return;
    }
    let mut faces = 0;
    let state = reg.expect::<CfdState>("CfdState not registered");
    mesh.for_each_face(&mut |f| {
        let Some(side) = f.patch.and_then(BoundarySide::from_index) else {
            return;
        };
        let inflow = bcs.get(side);
        if !inflow.is_watched_inflow() {
            return;
        }
        let (normal, axis) = (f.area_normal, side.axis());
        assert!(
            inflow.total_state_inflow().is_none()
                || (0..3).all(|k| k == axis || normal[k].abs() <= 1e-12 * normal[axis].abs()),
            "TotalStateInflow needs a side along an axis, but {side:?} has the face normal {normal:?}"
        );
        faces += 1;
        if let Some(misfit) = inflow.inflow_misfit(&state.u[f.owner], side, &*eos.0) {
            misfits.mark(f.owner, f.other, misfit);
        }
    });
    misfits.watch(faces);
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_efvm_eos::{thermal_conductivity_pr, IdealGas};

    #[test]
    fn wall_temperatures_survive_ghost_clamping() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::{FieldDefaultPlugins, UniformMesh, UniformMeshConfig};

        let gas = IdealGas::air();
        let iso = IsothermalWall::stationary(300.0);
        let rad = RadiativeEquilibriumWall::new(0.85);
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins {
            mesh: UniformMeshConfig {
                nx: 4,
                ny: 2,
                nz: 1,
                ng: 1,
                bounds_lo: [0.0; 3],
                bounds_hi: [1.0, 0.5, 0.25],
                x_edges: None,
                y_edges: None,
                z_edges: None,
            },
        });
        app.add_resource(EosResource(Arc::new(gas)));
        app.add_resource(Viscosity::Constant(1e-5));
        app.add_resource(BoundaryRegistry::default().with(BoundarySide::XLo, iso));
        app.add_resource(WallFaceTemperatures::default());
        app.add_update_system(boundary_system::<UniformMesh>, field_core::MeshScheduleSet::Boundary);
        field_core::register_field_data!(&mut app, CfdState::default());
        app.prepare();
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut st = reg.expect_mut::<CfdState>("CfdState");
            for (i, t) in [500.0, 900.0, 1500.0, 3000.0].into_iter().enumerate() {
                for j in 0..2 {
                    st.u[mesh.idx(i, j, 0)] = gas.prim_to_cons(&PrimVar::new(
                        1.0, 1.0, 2.0, 3.0, gas.r_gas * t, t,
                    ));
                }
            }
        }
        app.run();
        // A face that becomes outflow must lose its previous wall temperature.
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let st = reg.expect::<CfdState>("CfdState");
            let walls = app.get_resource_ref::<WallFaceTemperatures>().unwrap();
            mesh.for_each_face(&mut |f| {
                if f.patch == Some(BoundarySide::XLo as u32) {
                    assert_eq!(walls.get(f.owner, f.other, &st.u[f.other]), Some(300.0));
                }
            });
        }
        app.add_resource(
            BoundaryRegistry::default()
                .with(BoundarySide::YLo, iso)
                .with(BoundarySide::YHi, rad),
        );
        app.run();
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let st = reg.expect::<CfdState>("CfdState");
        let walls = app.get_resource_ref::<WallFaceTemperatures>().unwrap();
        let mut counts = [0; 2];
        mesh.for_each_face(&mut |f| {
            let interior = st.u[f.owner];
            let (expected, ghost) = match f.patch.map(|p| BoundarySide::from_index(p).unwrap()) {
                Some(BoundarySide::YLo) => {
                    counts[0] += 1;
                    (Some(300.0), iso.ghost(&interior, BoundarySide::YLo, &gas))
                }
                Some(BoundarySide::YHi) => {
                    counts[1] += 1;
                    let prim = gas.cons_to_prim(&interior);
                    let k = thermal_conductivity_cp(1e-5, gas.cp(prim.t), Prandtl::AIR);
                    let tw = solve_radiative_equilibrium_temperature(prim.t, k, 0.125, 0.85, 0.0);
                    (Some(tw), rad.reflect_for_wall_temp(&prim, tw, &gas))
                }
                _ => (None, interior),
            };
            assert_eq!(walls.get(f.owner, f.other, &st.u[f.other]), expected);
            if f.patch.is_some() {
                let bits = |u: ConsVar| [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e].map(f64::to_bits);
                assert_eq!(bits(st.u[f.other]), bits(ghost));
            }
        });
        assert_eq!(counts, [4, 4]);
    }

    #[test]
    fn outflow_copies_interior() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let interior = eos.prim_to_cons(&PrimVar::new(1.2, 100.0, 0.0, 0.0, 101325.0, 288.0));
        let g = SupersonicOutflow.ghost(&interior, BoundarySide::XLo, &eos);
        assert_eq!(g, interior);
    }

    #[test]
    fn slip_wall_reflects_only_normal_momentum() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let interior = eos.prim_to_cons(&PrimVar::new(1.2, 100.0, 50.0, 25.0, 101325.0, 288.0));
        let gx = SlipWall.ghost(&interior, BoundarySide::XHi, &eos);
        assert!((gx.rho_u + interior.rho_u).abs() < 1e-12); // x-momentum flipped
        assert_eq!(gx.rho_v, interior.rho_v); // tangential preserved
        assert_eq!(gx.rho_w, interior.rho_w);
        assert_eq!(gx.rho, interior.rho);
        let gy = SlipWall.ghost(&interior, BoundarySide::YLo, &eos);
        assert!((gy.rho_v + interior.rho_v).abs() < 1e-12); // y-momentum flipped
        assert_eq!(gy.rho_u, interior.rho_u);
    }

    #[test]
    fn supersonic_inflow_is_prescribed() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let interior = eos.prim_to_cons(&PrimVar::new(0.1, 0.0, 0.0, 0.0, 1000.0, 200.0));
        let bc = SupersonicInflow { rho: 1.0, u: 500.0, v: 0.0, w: 0.0, p: 2e5 };
        let g = bc.ghost(&interior, BoundarySide::XLo, &eos);
        let prim = eos.cons_to_prim(&g);
        assert!((prim.rho - 1.0).abs() < 1e-9);
        assert!((prim.u - 500.0).abs() < 1e-6);
        assert!((prim.p - 2e5).abs() < 1.0);
    }

    #[test]
    fn registry_dispatches_per_side() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let reg = BoundaryRegistry::default()
            .with(BoundarySide::XLo, SlipWall)
            .with_axis(1, Symmetry);
        assert_eq!(reg.get(BoundarySide::XLo).name(), "SlipWall");
        assert_eq!(reg.get(BoundarySide::XHi).name(), "SupersonicOutflow");
        assert_eq!(reg.get(BoundarySide::YLo).name(), "Symmetry");
        assert_eq!(reg.get(BoundarySide::YHi).name(), "Symmetry");
    }

    #[test]
    fn periodic_is_a_registry_marker() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let reg = BoundaryRegistry::default().with_axis(0, Periodic);
        assert!(reg.is_periodic(BoundarySide::XLo));
        assert!(reg.is_periodic(BoundarySide::XHi));
        assert_eq!(reg.get(BoundarySide::XLo).name(), "Periodic");
        assert!(!reg.is_periodic(BoundarySide::YLo));
    }

    #[test]
    fn periodic_xlo_without_xhi_is_rejected() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let reg = BoundaryRegistry::default().with(BoundarySide::XLo, Periodic);
        let err = reg.validate_periodic_pairs().unwrap_err();
        assert!(err.contains("XLo"));
        assert!(err.contains("XHi"));
    }

    #[test]
    fn periodic_xhi_without_xlo_is_rejected() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let reg = BoundaryRegistry::default().with(BoundarySide::XHi, Periodic);
        let err = reg.validate_periodic_pairs().unwrap_err();
        assert!(err.contains("XLo"));
        assert!(err.contains("XHi"));
    }

    #[test]
    #[should_panic(expected = "invalid periodic boundary configuration")]
    fn structured_plugin_rejects_xlo_only_before_stepping() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mut app = App::new();
        app.add_plugins(StructuredBoundaryPlugin::<field_core::UniformMesh>::new(
            BoundaryRegistry::default().with(BoundarySide::XLo, Periodic),
        ));
    }

    #[test]
    fn periodic_wrap_copies_opposite_owned_slab_through_registry() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::{StructuredMesh, UniformMesh, UniformMeshConfig};

        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx: 4,
            ny: 1,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        });
        let mut registry = FieldRegistry::new();
        registry.register(CfdState::default());
        registry.resize_all(mesh.n_cells_total());
        {
            let mut state = registry.get_mut::<CfdState>().unwrap();
            for i in 0..4 {
                let c = mesh.idx(i, 0, 0);
                state.u[c] = ConsVar::new((10 + i) as f64, 0.0, 0.0, 0.0, 0.0);
            }
        }

        let dims = mesh.dims();
        let totals = mesh.total_dims();
        let ng = mesh.n_ghost();
        wrap_side(&mesh, &registry, 0, false, dims, totals, ng);
        wrap_side(&mesh, &registry, 0, true, dims, totals, ng);

        let state = registry.get::<CfdState>().unwrap();
        let j = ng;
        let k = ng;
        assert_eq!(state.u[mesh.idx_raw(0, j, k)].rho, 12.0);
        assert_eq!(state.u[mesh.idx_raw(1, j, k)].rho, 13.0);
        assert_eq!(state.u[mesh.idx_raw(6, j, k)].rho, 10.0);
        assert_eq!(state.u[mesh.idx_raw(7, j, k)].rho, 11.0);
    }

    fn cfg_8x8x8() -> field_core::UniformMeshConfig {
        field_core::UniformMeshConfig {
            nx: 8,
            ny: 8,
            nz: 8,
            ng: 2,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }
    }

    /// The case that used to be rejected and now is not. A mesh built with
    /// FIELD's periodic wrap on the axis the BC marks periodic is accepted on a
    /// rank split, because the halo plan — not this crate — owns that ghost band.
    #[test]
    fn a_decomposed_mesh_whose_halo_wraps_the_periodic_axis_is_accepted() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::{FvMesh, HaloPeriodicity, UniformMesh};

        let mesh = UniformMesh::try_from_config_decomposed_periodic(
            &cfg_8x8x8(),
            [2, 1, 1],
            [0, 0, 0],
            field_core::HaloTopology::FaceOnly,
            HaloPeriodicity::only(0),
        )
        .expect("8 cells over 2 ranks with ng = 2 is a legal partition");
        assert!(
            !mesh.halo_plan().is_serial(),
            "test fixture must model a rank partition"
        );
        assert!(mesh.halo_plan().periodicity().axis(0));
        validate_periodic_mesh(&mesh, &BoundaryRegistry::default().with_axis(0, Periodic))
            .expect("a wrapped axis on a decomposed mesh is exactly what FIELD now supports");
    }

    /// A *serial* mesh built with the wrap is also accepted. FIELD reports it as
    /// non-serial (it has self-owned local copies), so the predicate must not
    /// reach for `is_serial` alone.
    #[test]
    fn a_single_rank_mesh_built_with_the_wrap_is_accepted_though_its_plan_is_not_serial() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::{FvMesh, HaloPeriodicity, UniformMesh};

        let mesh = UniformMesh::from_config_periodic(
            &cfg_8x8x8(),
            field_core::HaloTopology::FaceOnly,
            HaloPeriodicity::ALL,
        );
        assert!(
            !mesh.halo_plan().is_serial(),
            "a periodic single-rank plan carries local copies, so it is not serial"
        );
        for axis in 0..3 {
            validate_periodic_mesh(&mesh, &BoundaryRegistry::default().with_axis(axis, Periodic))
                .expect("every axis is wrapped");
        }
    }

    /// The still-rejected case: halo links exist, but not on the axis the BC
    /// marks periodic. Here the rank-local opposite slab is not the global
    /// periodic neighbour, so accepting it would evolve a different problem.
    #[test]
    fn a_periodic_axis_the_halo_plan_does_not_wrap_is_rejected_on_a_decomposed_mesh() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::{HaloPeriodicity, UniformMesh};

        // Split on x and wrap x; ask for periodic *y*, which nothing wraps.
        let mesh = UniformMesh::try_from_config_decomposed_periodic(
            &cfg_8x8x8(),
            [2, 1, 1],
            [0, 0, 0],
            field_core::HaloTopology::FaceOnly,
            HaloPeriodicity::only(0),
        )
        .expect("legal partition");
        let err = validate_periodic_mesh(&mesh, &BoundaryRegistry::default().with_axis(1, Periodic))
            .unwrap_err();
        assert!(err.contains("axis [1]"), "error must name the axis: {err}");
        assert!(err.contains("halo_periodicity"), "error must say how to fix it: {err}");
    }

    /// The historical configuration, unchanged: no wrap anywhere, a rank split,
    /// a periodic BC. Still refused, and still before any wrap runs.
    #[test]
    fn periodic_wrap_still_rejects_an_unwrapped_decomposed_mesh() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::{FvMesh, UniformMesh};

        let mesh = UniformMesh::from_config_decomposed(&cfg_8x8x8(), [2, 1, 1], [0, 0, 0]);
        assert!(!mesh.halo_plan().is_serial());
        assert!(!mesh.halo_plan().periodicity().any());
        let err =
            validate_periodic_mesh(&mesh, &BoundaryRegistry::default().with_axis(0, Periodic))
                .unwrap_err();
        assert!(err.contains("axis [0]"), "{err}");
    }

    /// And the other historical configuration, also unchanged: an undecomposed
    /// mesh with no wrap is accepted, because `periodic_wrap_system`'s
    /// rank-local slab copy is exact there.
    #[test]
    fn an_undecomposed_unwrapped_mesh_is_still_accepted() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::{FvMesh, UniformMesh};

        let mesh = UniformMesh::from_config(&cfg_8x8x8());
        assert!(mesh.halo_plan().is_serial());
        validate_periodic_mesh(&mesh, &BoundaryRegistry::default().with_axis(0, Periodic))
            .expect("the serial rank-local wrap is the global wrap");
    }

    /// A mesh with no periodic BC at all is never refused, however decomposed.
    #[test]
    fn no_periodic_bc_means_no_constraint() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::UniformMesh;
        let mesh = UniformMesh::from_config_decomposed(&cfg_8x8x8(), [2, 2, 2], [1, 0, 1]);
        validate_periodic_mesh(&mesh, &BoundaryRegistry::default()).expect("no periodic side");
    }

    #[test]
    fn isothermal_wall_stationary_reflects_temperature_and_velocity() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let t_int = 320.0;
        let p_int = 101325.0;
        let rho_int = p_int / (eos.r_gas * t_int);
        let interior = eos.prim_to_cons(&PrimVar::new(rho_int, 15.0, -4.0, 2.0, p_int, t_int));
        let bc = IsothermalWall::stationary(300.0);
        let g = bc.ghost(&interior, BoundarySide::YLo, &eos);
        let gp = eos.cons_to_prim(&g);
        // Face midpoint temperature equals T_wall; midpoint velocity equals 0; dp/dn = 0.
        assert!((0.5 * (t_int + gp.t) - 300.0).abs() < 1e-12);
        assert!((0.5 * (15.0 + gp.u)).abs() < 1e-12);
        assert!((0.5 * (-4.0 + gp.v)).abs() < 1e-12);
        assert!((0.5 * (2.0 + gp.w)).abs() < 1e-12);
        assert!((gp.p - p_int).abs() < 1e-9);
        assert_eq!(bc.name(), "IsothermalWall");
    }

    #[test]
    fn isothermal_wall_moving_sets_wall_velocity_and_temperature() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let t_int = 310.0;
        let p_int = 101325.0;
        let rho_int = p_int / (eos.r_gas * t_int);
        let interior = eos.prim_to_cons(&PrimVar::new(rho_int, 40.0, 1.0, 0.0, p_int, t_int));
        let bc = IsothermalWall::moving(350.0, [100.0, 0.0, 0.0]);
        let g = bc.ghost(&interior, BoundarySide::YHi, &eos);
        let gp = eos.cons_to_prim(&g);
        assert!((0.5 * (t_int + gp.t) - 350.0).abs() < 1e-12);
        assert!((0.5 * (40.0 + gp.u) - 100.0).abs() < 1e-12);
        assert!((0.5 * (1.0 + gp.v)).abs() < 1e-12);
        assert!((gp.p - p_int).abs() < 1e-9);
    }

    #[test]
    fn isothermal_wall_matches_noslip_when_t_equals_t_wall() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let t = 300.0;
        let p = 101325.0;
        let rho = p / (eos.r_gas * t);
        let interior = eos.prim_to_cons(&PrimVar::new(rho, 12.0, -3.0, 5.0, p, t));
        let g_iso = IsothermalWall::stationary(t).ghost(&interior, BoundarySide::YLo, &eos);
        let g_adi = NoSlipWall.ghost(&interior, BoundarySide::YLo, &eos);
        assert!((g_iso.rho - g_adi.rho).abs() < 1e-12);
        assert!((g_iso.rho_u - g_adi.rho_u).abs() < 1e-12);
        assert!((g_iso.rho_v - g_adi.rho_v).abs() < 1e-12);
        assert!((g_iso.rho_w - g_adi.rho_w).abs() < 1e-12);
        assert!((g_iso.rho_e - g_adi.rho_e).abs() < 1e-9);
    }

    #[test]
    fn isothermal_wall_clamps_ghost_temperature_positive_for_hot_interior() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let t_int = 1000.0; // > 2 * t_wall
        let p_int = 101325.0;
        let rho_int = p_int / (eos.r_gas * t_int);
        let interior = eos.prim_to_cons(&PrimVar::new(rho_int, 10.0, 0.0, 0.0, p_int, t_int));
        let bc = IsothermalWall::stationary(300.0);
        let g = bc.ghost(&interior, BoundarySide::YLo, &eos);
        let gp = eos.cons_to_prim(&g);
        assert!((gp.t - 30.0).abs() < 1e-12); // 0.1 * 300 K floor
        assert!(gp.rho > 0.0 && gp.rho.is_finite());
        assert!((gp.p - p_int).abs() < 1e-8);
    }

    #[test]
    fn radiative_eq_wall_enforces_exact_convection_radiation_balance() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let t_int = 1800.0;
        let p_int = 101325.0;
        let rho_int = p_int / (eos.r_gas * t_int);
        let interior = eos.prim_to_cons(&PrimVar::new(rho_int, 25.0, -3.0, 1.0, p_int, t_int));
        let eps = 0.85;
        let kappa = 280.0;
        let dn_wall = 0.025;
        let bc = RadiativeEquilibriumWall::new(eps);
        let ctx = BoundaryFaceContext {
            dn_wall,
            kappa: Some(kappa),
            face_centroid: [0.0; 3],
            time: 0.0,
        };
        let g = bc.ghost_with_context(&interior, BoundarySide::YLo, &eos, &ctx);
        let gp = eos.cons_to_prim(&g);

        let t_wall = 0.5 * (t_int + gp.t);
        assert!(t_wall > 0.0 && t_wall < t_int);
        // Check exact balance q_conv = k (T_int - T_g) / (2 dn_wall) = eps * sigma * T_w^4
        let q_conv = kappa * (t_int - gp.t) / (2.0 * dn_wall);
        let q_rad = eps * STEFAN_BOLTZMANN * t_wall.powi(4);
        assert!(
            (q_conv - q_rad).abs() / q_rad < 1e-12,
            "q_conv={q_conv:.6e} vs q_rad={q_rad:.6e}"
        );
        // No-slip velocity and zero normal pressure gradient.
        assert!((0.5 * (25.0 + gp.u)).abs() < 1e-12);
        assert!((0.5 * (-3.0 + gp.v)).abs() < 1e-12);
        assert!((0.5 * (1.0 + gp.w)).abs() < 1e-12);
        assert!((gp.p - p_int).abs() < 1e-8);
        assert_eq!(bc.name(), "RadiativeEquilibriumWall");
    }

    #[test]
    fn radiative_eq_wall_zero_emissivity_matches_noslip_adiabatic() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let eos = IdealGas::air();
        let t_int = 1500.0;
        let p_int = 101325.0;
        let rho_int = p_int / (eos.r_gas * t_int);
        let interior = eos.prim_to_cons(&PrimVar::new(rho_int, 10.0, -2.0, 4.0, p_int, t_int));
        let bc = RadiativeEquilibriumWall::new(0.0);
        let ctx = BoundaryFaceContext {
            dn_wall: 0.01,
            kappa: Some(100.0),
            face_centroid: [0.0; 3],
            time: 0.0,
        };
        let g_rad = bc.ghost_with_context(&interior, BoundarySide::YLo, &eos, &ctx);
        let g_adi = NoSlipWall.ghost(&interior, BoundarySide::YLo, &eos);
        assert!((g_rad.rho - g_adi.rho).abs() < 1e-12);
        assert!((g_rad.rho_u - g_adi.rho_u).abs() < 1e-12);
        assert!((g_rad.rho_v - g_adi.rho_v).abs() < 1e-12);
        assert!((g_rad.rho_w - g_adi.rho_w).abs() < 1e-12);
        assert!((g_rad.rho_e - g_adi.rho_e).abs() < 1e-8);
    }

    #[test]
    fn radiative_eq_wall_boundary_system_wires_mesh_dn_and_transport() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::{FieldDefaultPlugins, UniformMesh, UniformMeshConfig};

        let gas = IdealGas::air();
        let visc = Viscosity::Constant(0.2);
        let pr = Prandtl(0.71);
        let eps = 0.85;
        let t_int = 1900.0;
        let p0 = 101325.0;
        let rho0 = p0 / (gas.r_gas * t_int);
        let u0 = gas.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t_int));

        let cfg = UniformMeshConfig {
            nx: 2,
            ny: 4,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.5, 1.0, 0.25],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let bcs = BoundaryRegistry::default()
            .with(BoundarySide::YLo, RadiativeEquilibriumWall::new(eps))
            .with(BoundarySide::YHi, IsothermalWall::stationary(2000.0));

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg });
        app.add_resource(gas);
        app.add_resource(EosResource(Arc::new(gas)));
        app.add_resource(visc);
        app.add_resource(pr);
        app.add_resource(bcs);
        app.add_update_system(boundary_system::<UniformMesh>, field_core::MeshScheduleSet::Boundary);
        field_core::register_field_data!(&mut app, CfdState::default());
        app.prepare();
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut st = reg.expect_mut::<CfdState>("CfdState");
            st.u.fill(u0);
        }
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let st = reg.expect::<CfdState>("CfdState");
        let ng = mesh.n_ghost();
        let c_ghost = mesh.idx_raw(ng, ng - 1, ng);
        let c_fluid = mesh.idx_raw(ng, ng, ng);
        let tg = gas.cons_to_prim(&st.u[c_ghost]).t;
        let tf = gas.cons_to_prim(&st.u[c_fluid]).t;
        let tw = 0.5 * (tg + tf);
        let dy = 1.0 / 4.0;
        let dn_wall = 0.5 * dy;
        let kappa = thermal_conductivity_pr(visc.mu(tf), gas.gamma, gas.r_gas, pr);
        let tw_expected = solve_radiative_equilibrium_temperature(tf, kappa, dn_wall, eps, 0.0);
        assert!((tw - tw_expected).abs() / tw_expected < 1e-12);
    }

    #[test]
    fn radiative_eq_wall_boundary_system_supports_transport_model_and_thermally_perfect_eos() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_efvm_eos::ThermallyPerfectGas;
        use field_core::{FieldDefaultPlugins, UniformMesh, UniformMeshConfig};

        let eos = ThermallyPerfectGas::air();
        let tm = TransportModel::sutherland_air_white();
        let eps = 0.85;
        let t_int = 2200.0;
        let p0 = 101325.0;
        let rho0 = p0 / (eos.r_gas() * t_int);
        let u0 = eos.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t_int));

        let cfg = UniformMeshConfig {
            nx: 2,
            ny: 4,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [0.5, 4e-4, 0.25],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let bcs = BoundaryRegistry::default()
            .with(BoundarySide::YLo, RadiativeEquilibriumWall::new(eps))
            .with(BoundarySide::YHi, IsothermalWall::stationary(2500.0));

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg });
        app.add_resource(EosResource(Arc::new(eos.clone())));
        app.add_resource(tm);
        app.add_resource(bcs);
        app.add_update_system(boundary_system::<UniformMesh>, field_core::MeshScheduleSet::Boundary);
        field_core::register_field_data!(&mut app, CfdState::default());
        app.prepare();
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut st = reg.expect_mut::<CfdState>("CfdState");
            st.u.fill(u0);
        }
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let st = reg.expect::<CfdState>("CfdState");
        let ng = mesh.n_ghost();
        let c_ghost = mesh.idx_raw(ng, ng - 1, ng);
        let c_fluid = mesh.idx_raw(ng, ng, ng);
        let tg = eos.cons_to_prim(&st.u[c_ghost]).t;
        let tf = eos.cons_to_prim(&st.u[c_fluid]).t;
        let tw = 0.5 * (tg + tf);
        let dy = 4e-4 / 4.0;
        let dn_wall = 0.5 * dy;
        let kappa = tm.kappa(tf, eos.cp(tf));
        let tw_expected = solve_radiative_equilibrium_temperature(tf, kappa, dn_wall, eps, 0.0);
        assert!(
            (tw - tw_expected).abs() / tw_expected < 1e-12,
            "tw={tw} vs tw_expected={tw_expected} (tg={tg}, tf={tf})"
        );
    }

    #[test]
    fn functional_bc_receives_face_centroid_and_boundary_time() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_core::{FieldDefaultPlugins, UniformMesh, UniformMeshConfig};
        use grass_app::App;

        let eos = IdealGas::air();
        let u0 = eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 1e5, 300.0));

        // Direct trait checks.
        let bc = FunctionalBc::new("TestFunctional", |_u, _side, eos, ctx| {
            let rho = 1.0 + ctx.face_centroid[0] + 0.1 * ctx.time;
            eos.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, 1e5, 300.0))
        });
        assert!(bc.needs_face_context());
        assert_eq!(bc.name(), "TestFunctional");
        let g_plain = bc.ghost(&u0, BoundarySide::XLo, &eos);
        assert!((g_plain.rho - 1.0).abs() < 1e-12);

        let cfg = UniformMeshConfig {
            nx: 4,
            ny: 2,
            nz: 1,
            ng: 1,
            bounds_lo: [1.0, 0.0, 0.0],
            bounds_hi: [5.0, 2.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let bcs = BoundaryRegistry::default().with(BoundarySide::XHi, bc);

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg });
        app.add_resource(EosResource(Arc::new(eos)));
        app.add_resource(bcs);
        app.add_resource(BoundaryTime(2.5));
        app.add_update_system(
            boundary_system::<UniformMesh>,
            field_core::MeshScheduleSet::Boundary,
        );
        field_core::register_field_data!(&mut app, CfdState::default());
        app.prepare();
        {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut st = reg.expect_mut::<CfdState>("CfdState");
            st.u.fill(u0);
        }
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let st = reg.expect::<CfdState>("CfdState");
        let ng = mesh.n_ghost();
        let [ni, _, _] = mesh.dims();
        // XHi ghost cell at i = ng + ni; face centroid lies on x = 5.0, time = 2.5 -> rho = 1 + 5 + 0.25 = 6.25.
        let c_ghost = mesh.idx_raw(ng + ni, ng, ng);
        assert!(
            (st.u[c_ghost].rho - 6.25).abs() < 1e-12,
            "expected rho=6.25 from face_centroid[0]=5.0 and time=2.5, got {}",
            st.u[c_ghost].rho
        );
    }
}
