//! Conserved/primitive variables and the registered per-cell CFD state.
//!
//! This is the `field_efvm_state` of toy-cfd minus the parts FIELD now owns: the
//! `FieldData`/`FieldRegistry` definitions are gone (they live in `field_core`),
//! and storage is no longer a hand-rolled `FlowField`. Instead [`ConsVar`]
//! implements [`field_core::Component`] (`WIDTH = 5`) so a `Vec<ConsVar>` halo-
//! exchanges directly across MPI ranks with no hand-written packing, and
//! [`CfdState`] derives `FieldData` so the substrate moves/resets it
//! generically.
//!
//! This crate is the mesh-agnostic, EOS-agnostic core: just the variable types
//! and their algebra. It is the `dev_field_efvm` analog of DIRT's `dirt_atom`
//! (which defines `DemAtom` over SOIL's `Atom`).
//!
//! # Why conserved variables?
//!
//! The solver integrates the compressible Euler / Navier–Stokes equations in
//! conservation (divergence) form: `∂U/∂t + ∇·F(U) = 0`, where
//! `U = (rho, rho*u, rho*v, rho*w, rho*E)^T`.
//!
//! * **Discrete conservation:** updating cell averages solely via face fluxes
//!   (`dU_i/dt = -(1/V_i) sum_f F_hat(U_L, U_R; n_f) A_f`) conserves total mass,
//!   momentum, and energy to machine precision (Lax–Wendroff theorem; LeVeque
//!   2002, §12.1).
//! * **Correct weak solutions:** conservation form is required for the
//!   Rankine–Hugoniot jump conditions and correct shock speeds (Toro 2009,
//!   §2.4.2).
//!
//! # Components and SI units
//!
//! | Field   | Symbol  | Quantity                     | SI units              |
//! |---------|---------|------------------------------|-----------------------|
//! | `rho`   | `ρ`     | mass density                 | `kg m^-3`             |
//! | `rho_u` | `ρ u`   | x-momentum density           | `kg m^-2 s^-1`        |
//! | `rho_v` | `ρ v`   | y-momentum density           | `kg m^-2 s^-1`        |
//! | `rho_w` | `ρ w`   | z-momentum density           | `kg m^-2 s^-1`        |
//! | `rho_e` | `ρ E`   | total energy per unit volume | `J m^-3 = kg m^-1 s^-2` |
//!
//! **Naming note:** `rho_e` holds **total** energy density
//! `ρE = ρe + 0.5 * ρ * |u|^2` (internal + kinetic), not internal energy `ρe`.
//! [`ConsVar::kinetic_energy`] returns `0.5 * ρ * |u|^2`; `field_efvm_eos::IdealGas`
//! closes the system via `p = (γ - 1)(ρE - 0.5 ρ |u|^2)`, `T = p / (ρ R)`,
//! `a = sqrt(γ p / ρ)`.
//!
//! # Flow through one time step (`MeshScheduleSet`)
//!
//! [`CfdState`] stores three `ConsVar` columns per cell: `u` (`#[forward]`
//! halo-exchanged state), `rhs` (`#[zero]` flux-divergence accumulator), and
//! `u0` (Runge–Kutta stage backup). Each step flows through:
//! `Setup` (CFL) -> `PreHalo` (immersed bodies move) -> `Halo` (owner->ghost exchange of `u`) ->
//! `Boundary` (physical ghost cells) -> `PreFlux` (zero `rhs`, cells of immersed walls) ->
//! `Flux` (MUSCL limited slopes, inviscid Riemann flux, optional viscous/conductive flux) ->
//! `Update` (Forward Euler or SSP-RK3) -> `Output` (primitive conversion).
//!
//! # References
//!
//! 1. E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*,
//!    3rd ed., Springer, 2009 (§1.1, §1.2.3, §2.4.2, §3.1, §6.3.2, ch. 10, §16.1).
//! 2. R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*, Cambridge
//!    University Press, 2002 (§1.1, §12.1, §14.3, §19.1).
//! 3. C. Hirsch, *Numerical Computation of Internal and External Flows*, Vol. 1,
//!    2nd ed., Butterworth-Heinemann, 2007 (§1.2).
//! 4. J. D. Anderson, *Computational Fluid Dynamics: The Basics with
//!    Applications*, McGraw-Hill, 1995 (§2.3, §2.5).
//! 5. S. Gottlieb & C.-W. Shu, "Total Variation Diminishing Runge–Kutta
//!    Schemes," *Math. Comp.*, 67(221):73–85, 1998 (SSP-RK3, eq. 4.2).
//! 6. C.-W. Shu & S. Osher, "Efficient Implementation of Essentially
//!    Non-oscillatory Shock-Capturing Schemes," *JCP*, 77(2):439–471, 1988.
//! 7. B. Thornber et al., "An improved reconstruction method for compressible
//!    flows with low Mach number features," *JCP*, 227(10):4873–4894, 2008.

use std::ops::{Add, AddAssign, Mul, Sub, SubAssign};

/// Conservative variables: density, momentum (3), total energy per unit volume.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ConsVar {
    pub rho: f64,
    pub rho_u: f64,
    pub rho_v: f64,
    pub rho_w: f64,
    pub rho_e: f64,
}

impl ConsVar {
    pub const ZERO: ConsVar = ConsVar {
        rho: 0.0,
        rho_u: 0.0,
        rho_v: 0.0,
        rho_w: 0.0,
        rho_e: 0.0,
    };

    pub fn new(rho: f64, rho_u: f64, rho_v: f64, rho_w: f64, rho_e: f64) -> Self {
        ConsVar { rho, rho_u, rho_v, rho_w, rho_e }
    }

    /// Velocity components `(u, v, w)`.
    pub fn velocity(&self) -> [f64; 3] {
        let inv_rho = 1.0 / self.rho;
        [self.rho_u * inv_rho, self.rho_v * inv_rho, self.rho_w * inv_rho]
    }

    /// Kinetic energy per unit volume: `0.5 * rho * |u|^2`.
    pub fn kinetic_energy(&self) -> f64 {
        0.5 * (self.rho_u * self.rho_u + self.rho_v * self.rho_v + self.rho_w * self.rho_w)
            / self.rho
    }
}

/// `ConsVar` is the per-cell state component: it serializes to its 5 `f64`s, so
/// `#[forward] u: Vec<ConsVar>` halo-exchanges with no hand-written packing.
impl field_core::Component for ConsVar {
    const WIDTH: usize = 5;
    #[inline]
    fn write(&self, buf: &mut Vec<f64>) {
        buf.extend_from_slice(&[self.rho, self.rho_u, self.rho_v, self.rho_w, self.rho_e]);
    }
    #[inline]
    fn read(buf: &[f64]) -> Self {
        ConsVar { rho: buf[0], rho_u: buf[1], rho_v: buf[2], rho_w: buf[3], rho_e: buf[4] }
    }
    #[inline]
    fn add_from(&mut self, buf: &[f64]) {
        self.rho += buf[0];
        self.rho_u += buf[1];
        self.rho_v += buf[2];
        self.rho_w += buf[3];
        self.rho_e += buf[4];
    }
    #[inline]
    fn zero() -> Self {
        ConsVar::ZERO
    }
}

impl Add for ConsVar {
    type Output = ConsVar;
    #[inline(always)]
    fn add(self, rhs: ConsVar) -> ConsVar {
        ConsVar {
            rho: self.rho + rhs.rho,
            rho_u: self.rho_u + rhs.rho_u,
            rho_v: self.rho_v + rhs.rho_v,
            rho_w: self.rho_w + rhs.rho_w,
            rho_e: self.rho_e + rhs.rho_e,
        }
    }
}

impl Sub for ConsVar {
    type Output = ConsVar;
    #[inline(always)]
    fn sub(self, rhs: ConsVar) -> ConsVar {
        ConsVar {
            rho: self.rho - rhs.rho,
            rho_u: self.rho_u - rhs.rho_u,
            rho_v: self.rho_v - rhs.rho_v,
            rho_w: self.rho_w - rhs.rho_w,
            rho_e: self.rho_e - rhs.rho_e,
        }
    }
}

impl Mul<f64> for ConsVar {
    type Output = ConsVar;
    #[inline(always)]
    fn mul(self, s: f64) -> ConsVar {
        ConsVar {
            rho: self.rho * s,
            rho_u: self.rho_u * s,
            rho_v: self.rho_v * s,
            rho_w: self.rho_w * s,
            rho_e: self.rho_e * s,
        }
    }
}

impl Mul<ConsVar> for f64 {
    type Output = ConsVar;
    #[inline(always)]
    fn mul(self, rhs: ConsVar) -> ConsVar {
        rhs * self
    }
}

impl AddAssign for ConsVar {
    #[inline(always)]
    fn add_assign(&mut self, rhs: ConsVar) {
        self.rho += rhs.rho;
        self.rho_u += rhs.rho_u;
        self.rho_v += rhs.rho_v;
        self.rho_w += rhs.rho_w;
        self.rho_e += rhs.rho_e;
    }
}

impl SubAssign for ConsVar {
    #[inline(always)]
    fn sub_assign(&mut self, rhs: ConsVar) {
        self.rho -= rhs.rho;
        self.rho_u -= rhs.rho_u;
        self.rho_v -= rhs.rho_v;
        self.rho_w -= rhs.rho_w;
        self.rho_e -= rhs.rho_e;
    }
}

/// Primitive variables: density, velocity (3), pressure, temperature.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PrimVar {
    pub rho: f64,
    pub u: f64,
    pub v: f64,
    pub w: f64,
    pub p: f64,
    pub t: f64,
}

impl PrimVar {
    pub fn new(rho: f64, u: f64, v: f64, w: f64, p: f64, t: f64) -> Self {
        PrimVar { rho, u, v, w, p, t }
    }

    pub fn velocity_magnitude(&self) -> f64 {
        (self.u * self.u + self.v * self.v + self.w * self.w).sqrt()
    }
}

/// The registered per-cell CFD state store.
///
/// - `u`  — conserved state. `#[forward]`: copied owner→ghost each substage so
///   boundary fluxes see neighbor state.
/// - `rhs` — flux-divergence accumulator. `#[zero]`: reset to `ConsVar::ZERO`
///   each substage by the registry before flux assembly.
/// - `u0` — RK stage backup. *Untagged*: resized with the mesh but never
///   exchanged or zeroed (the "lives on the cell" row of the `FieldData`
///   contract). Written once per full step by [`CfdState::save_state`].
#[derive(field_core::FieldData, Default)]
pub struct CfdState {
    #[forward]
    pub u: Vec<ConsVar>,
    #[zero]
    pub rhs: Vec<ConsVar>,
    pub u0: Vec<ConsVar>,
}

impl CfdState {
    /// Snapshot `u → u0` for multi-stage integration. Call once at the start of a
    /// full step (the `Setup` phase), before any RK substage runs.
    pub fn save_state(&mut self) {
        self.u0.copy_from_slice(&self.u);
    }
}

/// Why a prescribed inflow does not fit the gas inside.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InflowMisfit {
    /// The gas inside asks for flow out of the inflow. With a prescribed total state the face has gas at
    /// rest instead; against a prescribed mass flow the gas runs out.
    Stopped,
    /// The gas inside asks for more than the normal speed of sound. The face has just that.
    Choked,
}

/// Counts of the inflow faces that did not fit the gas inside, in the last time step and before.
///
/// The boundary step marks the faces of this rank in every stage. The time integrator sums them over
/// all ranks at the end of a step and prints the first step with any. Some at the start of a run are
/// normal, and so are faces at rest beside a wall hotter than the reservoir. Others in the final steps
/// mean that the prescribed inflow does not fit the flow.
///
/// Apps that register the boundary system or the integrator by hand get no count.
#[derive(Clone, Debug, Default)]
pub struct InflowMisfits {
    /// Faces of the last step that had gas at rest or running out in any stage, on all ranks.
    pub stopped: usize,
    /// Faces of the last step that were choked in any stage, on all ranks.
    pub choked: usize,
    /// All faces of watched inflows, on all ranks.
    pub faces: usize,
    /// Last step with a stopped or choked face.
    pub last_step: Option<u64>,
    /// Number of steps with a stopped or choked face.
    pub steps: u64,
    /// Inflow faces of this rank.
    own_faces: usize,
    /// Marked faces of this rank by kind, or nothing if no inflow is watched.
    marked: Option<[std::collections::HashSet<(usize, usize)>; 2]>,
}

impl InflowMisfits {
    /// Say that the run has an inflow to watch, with `faces` faces on this rank. Every rank must call it,
    /// also without a face of its own.
    pub fn watch(&mut self, faces: usize) {
        self.own_faces = faces;
        self.marked.get_or_insert_with(Default::default);
    }

    /// Mark the face between the cells `owner` and `other`; a second mark in the same step changes nothing.
    pub fn mark(&mut self, owner: usize, other: usize, misfit: InflowMisfit) {
        let marked = self.marked.get_or_insert_with(Default::default);
        marked[misfit as usize].insert((owner, other));
    }

    /// End time step `step`, where `sum` adds a number over all ranks. Without an inflow to watch it is
    /// not called. Returns whether this is the first step with a misfit.
    pub fn finish_step(&mut self, step: u64, mut sum: impl FnMut(f64) -> f64) -> bool {
        let Some(marked) = &mut self.marked else {
            return false;
        };
        let [stopped, choked] = marked.each_mut().map(|faces| {
            let count = sum(faces.len() as f64) as usize;
            faces.clear();
            count
        });
        (self.stopped, self.choked) = (stopped, choked);
        self.faces = sum(self.own_faces as f64) as usize;
        if stopped + choked == 0 {
            return false;
        }
        self.last_step = Some(step);
        self.steps += 1;
        self.steps == 1
    }
}

/// Rank-local wall temperatures (K) keyed by the boundary face's owner and ghost cells.
///
/// The boundary step stores every temperature with the ghost state that it wrote. When the
/// viscous flux is evaluated, [`Self::apply`] keeps a temperature only if the ghost cell still
/// holds exactly that state. A system that overwrites the ghost in between, for example to
/// replace part of a wall by a symmetry plane, therefore drops the wall temperature without
/// having to know about this resource. The overwritten ghost then decides the flux, as on any
/// other face.
#[derive(Debug, Default)]
pub struct WallFaceTemperatures {
    values: std::collections::HashMap<(usize, usize), (ConsVar, f64)>,
    applied: bool,
}

impl WallFaceTemperatures {
    /// Return the prescribed or solved temperature of the face between `owner` and
    /// `other`. `ghost` is the present state of cell `other`.
    ///
    /// `None` for a face without a wall temperature, and for a ghost that was changed after
    /// [`Self::insert`]. A Runge-Kutta stage also changes the ghosts, so read the temperatures
    /// of a finished step from [`Self::applied`].
    pub fn get(&self, owner: usize, other: usize, ghost: &ConsVar) -> Option<f64> {
        let (written, temperature) = self.values.get(&(owner, other))?;
        (written == ghost).then_some(*temperature)
    }

    /// Called by the viscous operator with the state `u` of its fluxes: drop every temperature
    /// whose ghost was overwritten, and mark the others as applied.
    ///
    /// This gives no message, because it cannot tell a wall that was replaced on purpose from
    /// a ghost that was changed by mistake. In the second case the heat flux follows from the
    /// ghost temperature, which is limited and gives too little flux at a cold wall, and the
    /// wall-flux diagnostics report that same flux. If a wall takes
    /// less heat than expected, compare the number of [`Self::applied`] faces with the number of wall faces.
    pub fn apply(&mut self, u: &[ConsVar]) {
        self.values.retain(|&(_, other), (written, _)| u.get(other) == Some(written));
        self.applied = true;
    }

    /// All `((owner, other), temperature)` that the last viscous flux used, in no particular
    /// order. Empty if no viscous operator has used them since the last boundary step; the
    /// ghosts alone then decide the flux.
    pub fn applied(&self) -> impl Iterator<Item = ((usize, usize), f64)> + '_ {
        let used = self.applied.then_some(&self.values);
        used.into_iter().flatten().map(|(&face, &(_, temperature))| (face, temperature))
    }

    /// Discard the previous fill, including faces removed by mesh changes.
    pub fn clear(&mut self) {
        self.values.clear();
        self.applied = false;
    }

    /// Record a wall temperature before ghost reflection and clamping, together with the
    /// state `ghost` that the boundary step writes into cell `other`.
    pub fn insert(&mut self, owner: usize, other: usize, ghost: ConsVar, temperature: f64) {
        self.values.insert((owner, other), (ghost, temperature));
    }
}

/// Per-cell solid flag for immersed boundaries. `#[forward]` so a rank's halo
/// learns which neighbor-rank cells are solid (image-point samples must skip
/// another rank's solids). Lives here, with the other registered per-cell state,
/// so both `field_efvm_ibm` and the viscous solver can read it without depending on
/// each other.
#[derive(field_core::FieldData, Default)]
pub struct SolidMask {
    #[forward]
    pub solid: Vec<bool>,
}

/// Thermal boundary condition for immersed-boundary solid walls.
///
/// Lives in `field_efvm_state` (alongside [`SolidMask`]) so both `field_efvm_ibm` (which
/// writes the mirrored ghost state) and `field_efvm_solver` (which evaluates the
/// viscous/conductive flux across fluid↔solid faces) share one source of truth
/// without depending on each other.
#[derive(Debug, Clone, Default, PartialEq)]
pub enum SolidWallThermal {
    /// Zero wall-normal temperature gradient (`q_wall = 0`), the default.
    /// Preserves all existing stationary adiabatic IBM runs bit-for-bit.
    #[default]
    Adiabatic,
    /// Adiabatic moving immersed wall: zero conductive heat flux (`T_wall = T_fluid`),
    /// while the viscous operator reads the mirrored moving-wall velocity from the
    /// solid ghost cell (`neighbour.vel`, reflecting `2 * v_wall - u_image`).
    MovingAdiabatic,
    /// Uniform fixed wall temperature `t_wall` (K). `field_efvm_ibm` reflects
    /// `T_ghost = 2 * t_wall - T_image` into the solid ghost cell (at zero
    /// normal pressure gradient, `rho_ghost = rho_image * T_image / T_ghost`),
    /// and `field_efvm_solver`'s viscous operator reads the mirrored solid ghost state
    /// instead of overwriting it with an adiabatic wall.
    Isothermal(f64),
    /// Radiative-equilibrium wall enforcing the surface energy balance
    /// `q_conv = emissivity * sigma * (T_w^4 - t_ambient^4)`.
    ///
    /// `field_efvm_ibm` solves the local quartic balance via damped Newton at each
    /// ghost cell using the image-point temperature, wall-normal distance, and
    /// gas thermal conductivity, then reflects `T_ghost = max(2 * T_w - T_image,
    /// 0.1 * T_w)` into the solid ghost cell at zero normal pressure gradient.
    /// `field_efvm_solver`'s viscous operator reads the mirrored solid ghost state
    /// just like [`SolidWallThermal::Isothermal`].
    RadiativeEquilibrium {
        /// Surface hemispherical emissivity `ε ∈ [0, 1]` (`0` reduces to adiabatic).
        emissivity: f64,
        /// Far-field radiative sink / ambient temperature `T_amb ≥ 0` (K) (`0.0` for deep space).
        t_ambient: f64,
    },
    /// Spatially varying wall temperature `T_w(x)` (K), indexed by mesh cell
    /// index `c` (same length as `CfdState::u` and `SolidMask::solid`, i.e.
    /// `mesh.n_cells_total()`).
    ///
    /// For each active solid ghost cell `c`, `field_efvm_ibm` reads `t_wall = field[c]`
    /// and applies the exact same image-point reflection as
    /// [`SolidWallThermal::Isothermal`]. When every solid ghost entry holds the
    /// same uniform `t_wall`, results are bit-for-bit identical to
    /// `SolidWallThermal::Isothermal(t_wall)`.
    Field(Vec<f64>),
}

impl SolidWallThermal {
    /// Construct a uniform [`SolidWallThermal::Field`] of length
    /// `n_cells_total`, initialized to `t_wall` (K).
    ///
    /// Panics if `t_wall` is not finite and strictly positive.
    pub fn uniform_field(n_cells_total: usize, t_wall: f64) -> Self {
        assert!(
            t_wall > 0.0 && t_wall.is_finite(),
            "SolidWallThermal::uniform_field temperature must be positive and finite, got {t_wall}"
        );
        Self::Field(vec![t_wall; n_cells_total])
    }

    /// Returns the prescribed wall temperature (K) at mesh cell `cell_idx`, or
    /// `None` for [`SolidWallThermal::Adiabatic`] and
    /// [`SolidWallThermal::RadiativeEquilibrium`].
    ///
    /// For [`SolidWallThermal::Field`], panics if `cell_idx` is out of bounds.
    #[inline]
    pub fn wall_temperature(&self, cell_idx: usize) -> Option<f64> {
        match self {
            Self::Adiabatic | Self::MovingAdiabatic | Self::RadiativeEquilibrium { .. } => None,
            Self::Isothermal(t_wall) => Some(*t_wall),
            Self::Field(field) => Some(*field.get(cell_idx).unwrap_or_else(|| {
                panic!(
                    "SolidWallThermal::Field index {cell_idx} out of bounds (len {})",
                    field.len()
                )
            })),
        }
    }

    /// Returns `true` when the wall enforces a prescribed temperature
    /// ([`SolidWallThermal::Isothermal`] or [`SolidWallThermal::Field`]).
    #[inline]
    pub fn is_prescribed_temperature(&self) -> bool {
        matches!(self, Self::Isothermal(_) | Self::Field(_))
    }

    /// Borrow the underlying per-cell temperature slice if this is
    /// [`SolidWallThermal::Field`].
    #[inline]
    pub fn as_field(&self) -> Option<&[f64]> {
        match self {
            Self::Field(field) => Some(field.as_slice()),
            _ => None,
        }
    }

    /// Mutably borrow the underlying per-cell temperature vector if this is
    /// [`SolidWallThermal::Field`].
    #[inline]
    pub fn as_field_mut(&mut self) -> Option<&mut Vec<f64>> {
        match self {
            Self::Field(field) => Some(field),
            _ => None,
        }
    }
}

/// Per-cell eddy viscosity and turbulent kinetic energy for RANS closures.
///
/// Lives in `field_efvm_state` (alongside [`SolidMask`]) so `field_efvm_turbulence` (which
/// writes `mu_t` and `k`) and `field_efvm_solver` / `field_efvm_steady` (which read `mu_t`
/// for effective viscous/conductive transport and diffusive CFL) share one
/// source of truth without depending on each other.
///
/// **Laminar default:** when no turbulence plugin is installed, `EddyViscosity`
/// is not registered in [`field_core::FieldRegistry`]; `field_efvm_solver` and
/// `field_efvm_steady` take their untouched laminar paths bit-for-bit.
#[derive(field_core::FieldData, Default)]
pub struct EddyViscosity {
    /// Dynamic eddy viscosity `mu_t` [Pa·s]. `#[forward]` so MPI halo exchange
    /// moves it across subdomain boundaries automatically.
    #[forward]
    pub mu_t: Vec<f64>,
    /// Turbulent kinetic energy `k` [m²/s²]. `#[forward]` for optional
    /// isotropic turbulent normal stress `-2/3 rho k delta_ij` when enabled.
    #[forward]
    pub k: Vec<f64>,
}

/// Turbulent Prandtl number `Pr_t` for turbulent heat flux
/// `q_t = -(cp * mu_t / Pr_t) grad T`.
///
/// Defaults to `0.90` (NASA Turbulence Modeling Resource standard for air).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TurbulentPrandtl(pub f64);

impl TurbulentPrandtl {
    pub const AIR: Self = Self(0.90);
}

impl Default for TurbulentPrandtl {
    fn default() -> Self {
        Self::AIR
    }
}

/// Whether to include the isotropic turbulent normal stress `-2/3 rho k delta_ij`
/// in the momentum and total-energy viscous flux.
///
/// Off (`false`) by default, matching NASA TMR `SST-Vm` / `SST-2003m` and
/// preserving the compressible-extensions-off-by-default contract.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct TurbulentNormalStress(pub bool);

/// Combined turbulent transport parameters injected into `field_efvm_solver`'s viscous
/// and CFL systems as a single optional resource (keeping `viscous_system`
/// within `grass_scheduler`'s 10-parameter limit).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TurbulentTransport {
    pub pr_t: TurbulentPrandtl,
    pub normal_stress: bool,
}

impl Default for TurbulentTransport {
    fn default() -> Self {
        Self {
            pr_t: TurbulentPrandtl::AIR,
            normal_stress: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_core::{Component, FieldRegistry};

    #[test]
    fn wall_temperature_belongs_to_the_ghost_it_was_stored_with() {
        let ghost = ConsVar::new(1.0, 2.0, 3.0, 4.0, 5.0);
        let changed = ConsVar { rho_e: f64::from_bits(5.0f64.to_bits() + 1), ..ghost };
        let mut walls = WallFaceTemperatures::default();
        walls.insert(0, 1, ghost, 300.0);
        walls.insert(0, 2, ghost, 400.0);
        // Beyond the state, as after a change of the mesh.
        walls.insert(0, 3, ghost, 500.0);
        assert_eq!(walls.get(0, 1, &ghost), Some(300.0));
        assert_eq!(walls.get(0, 1, &changed), None);
        assert_eq!(walls.get(1, 0, &ghost), None);
        assert_eq!(walls.applied().count(), 0, "no flux has used them yet");
        // Cell 2 was overwritten after the boundary step, by the smallest possible change.
        walls.apply(&[ConsVar::ZERO, ghost, changed]);
        assert_eq!(walls.applied().collect::<Vec<_>>(), [((0, 1), 300.0)]);
        walls.clear();
        walls.insert(0, 1, ghost, 300.0);
        assert_eq!(walls.applied().count(), 0, "a new boundary step starts again");
    }

    #[test]
    fn cons_var_arithmetic() {
        let a = ConsVar::new(1.0, 2.0, 3.0, 4.0, 5.0);
        let b = ConsVar::new(0.5, 1.0, 1.5, 2.0, 2.5);
        assert_eq!((a + b).rho_e, 7.5);
        assert_eq!((a - b).rho, 0.5);
        assert_eq!((a * 2.0).rho_e, 10.0);
        assert_eq!((3.0 * b).rho, 1.5);
    }

    #[test]
    fn cons_var_velocity_and_ke() {
        let u = ConsVar::new(2.0, 4.0, 6.0, 8.0, 100.0);
        assert_eq!(u.velocity(), [2.0, 3.0, 4.0]);
        // 0.5 * (16+36+64)/2 = 0.5 * 116/2 = 29
        assert!((u.kinetic_energy() - 29.0).abs() < 1e-12);
    }

    #[test]
    fn consvar_component_round_trip() {
        let c = ConsVar::new(1.0, -2.0, 3.0, -4.0, 5.0);
        let mut buf = Vec::new();
        c.write(&mut buf);
        assert_eq!(buf, vec![1.0, -2.0, 3.0, -4.0, 5.0]);
        assert_eq!(ConsVar::read(&buf), c);
        assert_eq!(<ConsVar as Component>::WIDTH, 5);
    }

    #[test]
    fn cfdstate_columns_behave() {
        let mut reg = FieldRegistry::new();
        reg.register(CfdState::default());
        reg.resize_all(4);
        // u is forward (5 f64/cell); rhs is zero-only; u0 untagged → no exchange.
        assert_eq!(reg.forward_size(), 5);
        {
            let mut s = reg.get_mut::<CfdState>().unwrap();
            s.u[0] = ConsVar::new(1.0, 0.0, 0.0, 0.0, 2.0);
            s.rhs[0] = ConsVar::new(9.0, 9.0, 9.0, 9.0, 9.0);
            assert_eq!(s.u0.len(), 4); // untagged column still resized
            s.save_state();
            assert_eq!(s.u0[0], s.u[0]);
        }
        // forward pack moves exactly u's 5 components.
        let mut buf = Vec::new();
        reg.pack_forward_all(0, &mut buf);
        assert_eq!(buf, vec![1.0, 0.0, 0.0, 0.0, 2.0]);
        // zero resets rhs only.
        reg.zero_all(4);
        assert_eq!(reg.get::<CfdState>().unwrap().rhs[0], ConsVar::ZERO);
    }

    #[test]
    fn solid_wall_thermal_variants_and_helpers() {
        let adi = SolidWallThermal::Adiabatic;
        assert!(!adi.is_prescribed_temperature());
        assert_eq!(adi.wall_temperature(0), None);
        assert!(adi.as_field().is_none());

        let iso = SolidWallThermal::Isothermal(350.0);
        assert!(iso.is_prescribed_temperature());
        assert_eq!(iso.wall_temperature(0), Some(350.0));
        assert_eq!(iso.wall_temperature(99), Some(350.0));
        assert!(iso.as_field().is_none());

        let rad = SolidWallThermal::RadiativeEquilibrium {
            emissivity: 0.85,
            t_ambient: 300.0,
        };
        assert!(!rad.is_prescribed_temperature());
        assert_eq!(rad.wall_temperature(0), None);
        assert!(rad.as_field().is_none());

        let mut field = SolidWallThermal::uniform_field(4, 300.0);
        assert!(field.is_prescribed_temperature());
        assert_eq!(field.as_field(), Some(&[300.0, 300.0, 300.0, 300.0][..]));
        field.as_field_mut().unwrap()[2] = 425.0;
        assert_eq!(field.wall_temperature(0), Some(300.0));
        assert_eq!(field.wall_temperature(2), Some(425.0));
    }

    #[test]
    #[should_panic(expected = "out of bounds")]
    fn solid_wall_thermal_field_out_of_bounds_panics() {
        let field = SolidWallThermal::Field(vec![300.0; 2]);
        let _ = field.wall_temperature(2);
    }
}
