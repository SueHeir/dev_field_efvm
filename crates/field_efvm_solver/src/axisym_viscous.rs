//! 2-D axisymmetric `(r, z)` viscous stress and heat-conduction operator with
//! cylindrical hoop-stress source terms.
//!
//! # Continuum formulation (cylindrical coordinates `(r, z, θ)`, `∂/∂θ ≡ 0`)
//!
//! For velocity `u = (u_r, u_z, u_θ)`, dynamic viscosity `μ(T)` (e.g.
//! Sutherland's law), thermal conductivity `k(T) = μ(T) c_p / Pr`, and Stokes'
//! hypothesis `λ = −(2/3) μ`:
//!
//! ```text
//!   ∇·u = ∂u_r/∂r + u_r/r + ∂u_z/∂z
//!
//!   τ_rr = 2 μ ∂u_r/∂r − (2/3) μ (∇·u)
//!   τ_zz = 2 μ ∂u_z/∂z − (2/3) μ (∇·u)
//!   τ_θθ = 2 μ (u_r/r) − (2/3) μ (∇·u)
//!   τ_rz = τ_zr = μ (∂u_r/∂z + ∂u_z/∂r)
//!   τ_rθ = τ_θr = μ (∂u_θ/∂r − u_θ/r)
//!   τ_zθ = τ_θz = μ ∂u_θ/∂z
//!
//!   q_r = −k ∂T/∂r ,   q_z = −k ∂T/∂z
//!   G_r = τ_rr u_r + τ_zr u_z + τ_θr u_θ − q_r
//!   G_z = τ_rz u_r + τ_zz u_z + τ_θz u_θ − q_z
//! ```
//!
//! The viscous + conductive right-hand sides are:
//!
//! ```text
//!   R_{ρ u_r} = (1/r) ∂(r τ_rr)/∂r + ∂τ_rz/∂z − τ_θθ / r
//!   R_{ρ u_z} = (1/r) ∂(r τ_rz)/∂r + ∂τ_zz/∂z
//!   R_{ρ u_θ} = (1/r) ∂(r τ_rθ)/∂r + ∂τ_zθ/∂z + τ_rθ / r
//!   R_{ρ E}   = (1/r) ∂(r G_r)/∂r  + ∂G_z/∂z
//! ```
//!
//! # Finite-volume discretisation & `r = 0` regularity
//!
//! Over a cylindrical cell `[r_−, r_+] × [z_−, z_+]` with midpoint
//! `r_m = (r_− + r_+)/2` and volume per radian `V_cyl = r_m Δr Δz`, the radial
//! divergence is discretised as `(r_+ F_{r,+} − r_− F_{r,−}) / (r_m Δr)`.
//!
//! - Shared radial faces use the exact same face radius `r_f` and face flux
//!   `F_r`, so `Σ_c V_cyl R_{ρ u_z}` and `Σ_c V_cyl R_{ρ E}` telescope
//!   conservatively to domain-boundary fluxes.
//! - At the symmetry axis `r_− = 0`, the face area factor `r_− = 0` vanishes
//!   identically, and `axisym_radial_face_flux` applies L'Hôpital's limit
//!   (`u_r/r → ∂u_r/∂r`, `u_θ/r → ∂u_θ/∂r`) at `r_f = 0`, eliminating `0/0`
//!   singularities.
//! - Face values and tangential gradients use distance-weighted linear
//!   interpolation to `r_f` / `z_f`, preserving 2nd-order accuracy on smoothly
//!   stretched boundary-layer meshes as well as uniform meshes.
//!
//! # Isothermal and radiative domain walls
//!
//! As in [`crate::viscous_system`], the heat flux and the transport coefficients at these
//! walls follow from [`field_efvm_state::WallFaceTemperatures`] and not from the ghost
//! temperature, which is limited and would give too little heat as soon as the first cell
//! is hotter than `1.9 T_w`. A wall whose ghost was changed after the boundary step, and
//! immersed radiative walls, still read the ghost.
//!
//! # GPU-ready design
//!
//! All intermediate per-cell quantities live in contiguous Structure-of-Arrays
//! (SoA) `Vec<f64>` columns inside [`AxisymViscousWorkspace`]. After the first
//! call sizes the workspace, repeated calls to
//! [`assemble_axisym_viscous_with_workspace`] perform **zero heap allocations**
//! and use cell-centric writes (each cell writes only its own slot, requiring
//! no floating-point atomics).

use std::borrow::Borrow;
use std::collections::HashMap;
use std::marker::PhantomData;

use field_efvm_eos::{thermal_conductivity_cp, Eos, EosResource, Prandtl, TransportModel, Viscosity};
use field_efvm_state::{
    CfdState, ConsVar, EddyViscosity, SolidMask, SolidWallThermal, TurbulentTransport,
    WallFaceTemperatures,
};
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

use crate::{apply_wall_temperature, ViscousCellState};

/// Coordinate-axis mapping for a 2-D axisymmetric `(r, z)` mesh embedded in
/// FIELD's 3-D [`StructuredMesh`].
///
/// The third axis (`3 - radial_axis - axial_axis`) is the passive azimuthal
/// `θ` slab (`∂/∂θ ≡ 0`, typically 1 cell thick).
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct AxisymAxes {
    /// Mesh axis index (`0`, `1`, or `2`) representing the radial coordinate `r >= 0`.
    pub radial_axis: usize,
    /// Mesh axis index (`0`, `1`, or `2`, `!= radial_axis`) representing the axial coordinate `z`.
    pub axial_axis: usize,
}

impl AxisymAxes {
    /// `(r, z, θ) = (x, y, z_mesh)`: radial along axis 0, axial along axis 1.
    pub const RZ_XY: Self = Self { radial_axis: 0, axial_axis: 1 };

    /// `(z, r, θ) = (x, y, z_mesh)`: axial along axis 0 (freestream `+x`),
    /// radial along axis 1 (`y >= 0`, symmetry axis at `y = 0`).
    ///
    /// This is the default convention for aerospace blunt-body stagnation cases.
    pub const ZR_XY: Self = Self { radial_axis: 1, axial_axis: 0 };

    /// Construct a validated axis mapping.
    ///
    /// # Panics
    /// Panics if either axis is `>= 3` or if `radial_axis == axial_axis`.
    pub fn new(radial_axis: usize, axial_axis: usize) -> Self {
        assert!(radial_axis < 3, "radial_axis must be 0, 1, or 2");
        assert!(axial_axis < 3, "axial_axis must be 0, 1, or 2");
        assert!(radial_axis != axial_axis, "radial_axis and axial_axis must differ");
        Self { radial_axis, axial_axis }
    }

    /// The passive azimuthal axis (`0`, `1`, or `2`).
    #[inline]
    pub const fn azimuthal_axis(self) -> usize {
        3 - self.radial_axis - self.axial_axis
    }
}

impl Default for AxisymAxes {
    fn default() -> Self {
        Self::ZR_XY
    }
}

/// Scalar per-cell sample unpacked from [`AxisymViscousWorkspace`] for face
/// flux and hoop-source evaluation. Plain stack value (`Copy`), zero allocation.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AxisymCellSample {
    pub u_r: f64,
    pub u_z: f64,
    pub u_theta: f64,
    pub temp: f64,
    pub mu: f64,
    pub kappa: f64,
    /// Isotropic turbulent kinetic energy density `rho * k` (zero unless
    /// `TurbulentTransport::normal_stress` is enabled).
    pub rho_k: f64,
    pub du_r_dr: f64,
    pub du_r_dz: f64,
    pub du_z_dr: f64,
    pub du_z_dz: f64,
    pub du_t_dr: f64,
    pub du_t_dz: f64,
    pub has_grad: bool,
}

/// Axisymmetric viscous + conductive flux through one face (radial `+r` or
/// axial `+z`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AxisymFaceFlux {
    /// Radial momentum viscous stress on the face (`τ_rr` on `+r`, `τ_rz` on `+z`).
    pub tau_r: f64,
    /// Axial momentum viscous stress on the face (`τ_zr` on `+r`, `τ_zz` on `+z`).
    pub tau_z: f64,
    /// Azimuthal momentum viscous stress on the face (`τ_θr` on `+r`, `τ_θz` on `+z`).
    pub tau_theta: f64,
    /// Fourier heat flux `q_n = −k ∂T/∂n` through the face.
    pub heat: f64,
    /// Total viscous energy flux `G_n = τ_rn u_r + τ_zn u_z + τ_θn u_θ − q_n`.
    pub energy: f64,
}

/// Decomposed axisymmetric viscous + conductive RHS contribution at one cell.
///
/// Splits the energy RHS into shear work (`∇·(τ·u)`) and Fourier conduction
/// (`−∇·q`), and exposes the radial/azimuthal hoop-stress source terms
/// explicitly so verification harnesses can gate each physical term separately
/// while matching `state.rhs` bit-for-bit.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AxisymCellContribution {
    /// Total radial viscous momentum RHS: `(1/r)∂_r(r τ_rr) + ∂_z τ_rz − τ_θθ/r`.
    pub div_tau_r: f64,
    /// Total axial viscous momentum RHS: `(1/r)∂_r(r τ_rz) + ∂_z τ_zz`.
    pub div_tau_z: f64,
    /// Total azimuthal viscous momentum RHS: `(1/r)∂_r(r τ_rθ) + ∂_z τ_zθ + τ_rθ/r`.
    pub div_tau_theta: f64,
    /// Radial hoop-stress source term alone: `−τ_θθ / r`.
    pub hoop_r: f64,
    /// Azimuthal hoop-stress source term alone: `+τ_rθ / r`.
    pub hoop_theta: f64,
    /// Viscous shear-work divergence alone: `∇·(τ·u)`.
    pub work: f64,
    /// Fourier heat-conduction divergence alone: `−∇·q = ∇·(k ∇T)`.
    pub conduction: f64,
    /// Total viscous energy RHS: `∇·(τ·u − q)` (computed directly from face `energy`).
    pub energy: f64,
}

/// Reusable Structure-of-Arrays (SoA) scratch workspace for the 2-D
/// axisymmetric viscous + conductive operator.
///
/// Pre-sized once to the mesh dimensions so every subsequent assembly call is
/// strictly allocation-free.
#[derive(Clone, Debug, Default)]
pub struct AxisymViscousWorkspace {
    // Per-cell primitive & transport SoA columns (len = n_cells_total)
    pub u_r: Vec<f64>,
    pub u_z: Vec<f64>,
    pub u_theta: Vec<f64>,
    pub temp: Vec<f64>,
    pub mu: Vec<f64>,
    pub kappa: Vec<f64>,
    /// Per-cell `rho * k` when `normal_stress` is enabled (len = n_cells_total).
    pub rho_k: Vec<f64>,
    /// Whether isotropic turbulent normal stress `-(2/3) rho k delta_ij` is active.
    pub normal_stress: bool,
    // Per-cell centred velocity gradients in (r, z) (len = n_cells_total)
    pub du_r_dr: Vec<f64>,
    pub du_r_dz: Vec<f64>,
    pub du_z_dr: Vec<f64>,
    pub du_z_dz: Vec<f64>,
    pub du_t_dr: Vec<f64>,
    pub du_t_dz: Vec<f64>,
    /// `1` if cell has populated centred gradients (owned fluid cell), `0` otherwise.
    pub has_grad: Vec<u8>,
    // Per-axis cell-centre coordinates (len = total_dims[axis])
    pub coord_r: Vec<f64>,
    pub coord_z: Vec<f64>,
    // Per-axis interior face coordinates (len = dims[axis] + 1)
    pub face_r: Vec<f64>,
    pub face_z: Vec<f64>,
    /// Domain walls with a temperature: `(cell, ghost) -> (t_wall, (mu, kappa) at the wall)`.
    wall_faces: HashMap<(usize, usize), (f64, (f64, f64))>,
    /// Transport of the run, from [`axisym_viscous_transport_system`].
    transport: Option<TransportModel>,
}

impl AxisymViscousWorkspace {
    /// Ensure all SoA buffers match the given mesh sizes. Does not allocate
    /// once lengths are already equal.
    pub fn ensure_size(
        &mut self,
        n_cells: usize,
        n_r_total: usize,
        n_z_total: usize,
        n_r_int: usize,
        n_z_int: usize,
    ) {
        resize_zero_f64(&mut self.u_r, n_cells);
        resize_zero_f64(&mut self.u_z, n_cells);
        resize_zero_f64(&mut self.u_theta, n_cells);
        resize_zero_f64(&mut self.temp, n_cells);
        resize_zero_f64(&mut self.mu, n_cells);
        resize_zero_f64(&mut self.kappa, n_cells);
        resize_zero_f64(&mut self.rho_k, n_cells);
        resize_zero_f64(&mut self.du_r_dr, n_cells);
        resize_zero_f64(&mut self.du_r_dz, n_cells);
        resize_zero_f64(&mut self.du_z_dr, n_cells);
        resize_zero_f64(&mut self.du_z_dz, n_cells);
        resize_zero_f64(&mut self.du_t_dr, n_cells);
        resize_zero_f64(&mut self.du_t_dz, n_cells);
        if self.has_grad.len() != n_cells {
            self.has_grad.resize(n_cells, 0);
        }
        resize_zero_f64(&mut self.coord_r, n_r_total);
        resize_zero_f64(&mut self.coord_z, n_z_total);
        resize_zero_f64(&mut self.face_r, n_r_int + 1);
        resize_zero_f64(&mut self.face_z, n_z_int + 1);
    }

    /// Read cell `c`'s sample from the SoA columns.
    #[inline]
    pub fn sample(&self, c: usize) -> AxisymCellSample {
        AxisymCellSample {
            u_r: self.u_r[c],
            u_z: self.u_z[c],
            u_theta: self.u_theta[c],
            temp: self.temp[c],
            mu: self.mu[c],
            kappa: self.kappa[c],
            rho_k: self.rho_k[c],
            du_r_dr: self.du_r_dr[c],
            du_r_dz: self.du_r_dz[c],
            du_z_dr: self.du_z_dr[c],
            du_z_dz: self.du_z_dz[c],
            du_t_dr: self.du_t_dr[c],
            du_t_dz: self.du_t_dz[c],
            has_grad: self.has_grad[c] != 0,
        }
    }
}

#[inline]
fn resize_zero_f64(v: &mut Vec<f64>, n: usize) {
    if v.len() != n {
        v.resize(n, 0.0);
    }
}

/// Blend a tangential derivative across a face using distance weights
/// `(w_lo, w_hi)` when both sides carry centred gradients, or one-sided when
/// one side is a ghost or solid cell.
#[inline]
fn blend_tangential(
    g_lo: f64,
    has_lo: bool,
    g_hi: f64,
    has_hi: bool,
    w_lo: f64,
    w_hi: f64,
) -> f64 {
    match (has_lo, has_hi) {
        (true, true) => w_lo * g_lo + w_hi * g_hi,
        (true, false) => g_lo,
        (false, true) => g_hi,
        (false, false) => 0.0,
    }
}

/// Apply immersed-boundary solid-neighbour policy to a neighbour sample.
///
/// Accepts either an owned [`SolidWallThermal`] or `&SolidWallThermal` via
/// [`Borrow`] so callers holding a [`SolidWallThermal::Field`] never clone its
/// backing storage.
///
/// - [`SolidWallThermal::Adiabatic`]: zero velocity, `temp = asker.temp`,
///   `mu = asker.mu`, `kappa = asker.kappa` (zero conductive flux).
/// - [`SolidWallThermal::Isothermal`]: keeps `neighbour`'s mirrored no-slip
///   velocity and synthesizes `temp = 2 * t_wall - asker.temp` so the face
///   midpoint satisfies `T_face = t_wall` identically, even for cold hypersonic
///   walls (`asker.temp > 2 * t_wall`) where `state.u[solid]` holds the
///   density-symmetric inviscid reflection (`rho_g = rho_i, T_g = T_i`).
/// - [`SolidWallThermal::Field`]: use [`axisym_neighbour_thermal_at`] when the
///   solid neighbour cell index is known; calling this cell-index-free helper
///   with `Field` reads `neighbour.temp` as-is.
/// - [`SolidWallThermal::RadiativeEquilibrium`]: reads the mirrored ghost state
///   written by `field_efvm_ibm` (`neighbour.temp`, `neighbour.mu`, `neighbour.kappa`).
#[inline]
pub fn axisym_neighbour_thermal(
    asker: &AxisymCellSample,
    neighbour: &AxisymCellSample,
    neighbour_is_solid: bool,
    solid_thermal: impl Borrow<SolidWallThermal>,
) -> AxisymCellSample {
    if !neighbour_is_solid {
        return *neighbour;
    }
    match solid_thermal.borrow() {
        SolidWallThermal::Adiabatic => AxisymCellSample {
            u_r: 0.0,
            u_z: 0.0,
            u_theta: 0.0,
            temp: asker.temp,
            mu: asker.mu,
            kappa: asker.kappa,
            rho_k: 0.0,
            du_r_dr: 0.0,
            du_r_dz: 0.0,
            du_z_dr: 0.0,
            du_z_dz: 0.0,
            du_t_dr: 0.0,
            du_t_dz: 0.0,
            has_grad: false,
        },
        SolidWallThermal::MovingAdiabatic => AxisymCellSample {
            u_r: neighbour.u_r,
            u_z: neighbour.u_z,
            u_theta: neighbour.u_theta,
            temp: asker.temp,
            mu: asker.mu,
            kappa: asker.kappa,
            rho_k: 0.0,
            du_r_dr: 0.0,
            du_r_dz: 0.0,
            du_z_dr: 0.0,
            du_z_dz: 0.0,
            du_t_dr: 0.0,
            du_t_dz: 0.0,
            has_grad: false,
        },
        SolidWallThermal::Isothermal(t_wall) => AxisymCellSample {
            u_r: neighbour.u_r,
            u_z: neighbour.u_z,
            u_theta: neighbour.u_theta,
            temp: 2.0 * *t_wall - asker.temp,
            mu: neighbour.mu,
            kappa: neighbour.kappa,
            rho_k: 0.0,
            du_r_dr: 0.0,
            du_r_dz: 0.0,
            du_z_dr: 0.0,
            du_z_dz: 0.0,
            du_t_dr: 0.0,
            du_t_dz: 0.0,
            has_grad: false,
        },
        SolidWallThermal::RadiativeEquilibrium { .. } | SolidWallThermal::Field(_) => {
            AxisymCellSample {
                u_r: neighbour.u_r,
                u_z: neighbour.u_z,
                u_theta: neighbour.u_theta,
                temp: neighbour.temp,
                mu: neighbour.mu,
                kappa: neighbour.kappa,
                rho_k: 0.0,
                du_r_dr: 0.0,
                du_r_dz: 0.0,
                du_z_dr: 0.0,
                du_z_dz: 0.0,
                du_t_dr: 0.0,
                du_t_dz: 0.0,
                has_grad: false,
            }
        }
    }
}

/// Like [`axisym_neighbour_thermal`], also resolving [`SolidWallThermal::Field`]
/// at the solid neighbour's mesh cell index `neighbour_cell_idx`.
#[inline]
pub fn axisym_neighbour_thermal_at(
    asker: &AxisymCellSample,
    neighbour: &AxisymCellSample,
    neighbour_is_solid: bool,
    neighbour_cell_idx: usize,
    solid_thermal: impl Borrow<SolidWallThermal>,
) -> AxisymCellSample {
    if !neighbour_is_solid {
        return *neighbour;
    }
    let solid_thermal = solid_thermal.borrow();
    match solid_thermal {
        SolidWallThermal::Adiabatic => AxisymCellSample {
            u_r: 0.0,
            u_z: 0.0,
            u_theta: 0.0,
            temp: asker.temp,
            mu: asker.mu,
            kappa: asker.kappa,
            rho_k: 0.0,
            du_r_dr: 0.0,
            du_r_dz: 0.0,
            du_z_dr: 0.0,
            du_z_dz: 0.0,
            du_t_dr: 0.0,
            du_t_dz: 0.0,
            has_grad: false,
        },
        SolidWallThermal::MovingAdiabatic => AxisymCellSample {
            u_r: neighbour.u_r,
            u_z: neighbour.u_z,
            u_theta: neighbour.u_theta,
            temp: asker.temp,
            mu: asker.mu,
            kappa: asker.kappa,
            rho_k: 0.0,
            du_r_dr: 0.0,
            du_r_dz: 0.0,
            du_z_dr: 0.0,
            du_z_dz: 0.0,
            du_t_dr: 0.0,
            du_t_dz: 0.0,
            has_grad: false,
        },
        SolidWallThermal::Isothermal(_) | SolidWallThermal::Field(_) => {
            let t_wall = solid_thermal.wall_temperature(neighbour_cell_idx).unwrap();
            AxisymCellSample {
                u_r: neighbour.u_r,
                u_z: neighbour.u_z,
                u_theta: neighbour.u_theta,
                temp: 2.0 * t_wall - asker.temp,
                mu: neighbour.mu,
                kappa: neighbour.kappa,
                rho_k: 0.0,
                du_r_dr: 0.0,
                du_r_dz: 0.0,
                du_z_dr: 0.0,
                du_z_dz: 0.0,
                du_t_dr: 0.0,
                du_t_dz: 0.0,
                has_grad: false,
            }
        }
        SolidWallThermal::RadiativeEquilibrium { .. } => AxisymCellSample {
            u_r: neighbour.u_r,
            u_z: neighbour.u_z,
            u_theta: neighbour.u_theta,
            temp: neighbour.temp,
            mu: neighbour.mu,
            kappa: neighbour.kappa,
            rho_k: 0.0,
            du_r_dr: 0.0,
            du_r_dz: 0.0,
            du_z_dr: 0.0,
            du_z_dz: 0.0,
            du_t_dr: 0.0,
            du_t_dz: 0.0,
            has_grad: false,
        },
    }
}

/// Viscous + conductive flux through a **radial** (`+r`) face at radius `r_f`
/// between `lo` and `hi` separated by centre-to-centre distance `h_r`, with
/// linear face-interpolation weight `w_hi = (r_f − r_lo) / h_r` (`w_lo = 1 − w_hi`).
///
/// At `r_f <= 0` (the symmetry axis `r = 0`), applies L'Hôpital's limit
/// `u_r/r → ∂u_r/∂r` and `u_θ/r → ∂u_θ/∂r` so the returned stress is finite
/// and exact on the axis without `0/0` NaNs.
#[inline]
pub fn axisym_radial_face_flux(
    lo: &AxisymCellSample,
    hi: &AxisymCellSample,
    h_r: f64,
    w_hi: f64,
    r_f: f64,
) -> AxisymFaceFlux {
    let w_lo = 1.0 - w_hi;
    let inv_h = 1.0 / h_r;

    // Normal (radial) derivatives from two-point difference across the face.
    let du_r_dr = (hi.u_r - lo.u_r) * inv_h;
    let du_z_dr = (hi.u_z - lo.u_z) * inv_h;
    let du_t_dr = (hi.u_theta - lo.u_theta) * inv_h;
    let dt_dr = (hi.temp - lo.temp) * inv_h;

    // Tangential (axial) derivatives blended from adjacent centred gradients.
    let du_r_dz = blend_tangential(lo.du_r_dz, lo.has_grad, hi.du_r_dz, hi.has_grad, w_lo, w_hi);
    let du_z_dz = blend_tangential(lo.du_z_dz, lo.has_grad, hi.du_z_dz, hi.has_grad, w_lo, w_hi);

    // Distance-weighted face velocity and transport properties.
    let u_r_f = w_lo * lo.u_r + w_hi * hi.u_r;
    let u_z_f = w_lo * lo.u_z + w_hi * hi.u_z;
    let u_t_f = w_lo * lo.u_theta + w_hi * hi.u_theta;
    let mu_f = w_lo * lo.mu + w_hi * hi.mu;
    let kappa_f = w_lo * lo.kappa + w_hi * hi.kappa;

    // Axis-regular cylindrical 1/r terms.
    let (u_r_over_r, u_t_over_r) = if r_f > 0.0 {
        let inv_r = 1.0 / r_f;
        (u_r_f * inv_r, u_t_f * inv_r)
    } else {
        (du_r_dr, du_t_dr)
    };

    let div_u = du_r_dr + u_r_over_r + du_z_dz;

    let tau_r = mu_f * (2.0 * du_r_dr - (2.0 / 3.0) * div_u);
    let tau_z = mu_f * (du_r_dz + du_z_dr);
    let tau_theta = mu_f * (du_t_dr - u_t_over_r);

    let heat = -kappa_f * dt_dr;
    let energy = tau_r * u_r_f + tau_z * u_z_f + tau_theta * u_t_f - heat;

    AxisymFaceFlux { tau_r, tau_z, tau_theta, heat, energy }
}

/// Viscous + conductive flux through an **axial** (`+z`) face at radial
/// midpoint `r_m > 0` between `lo` and `hi` separated by centre-to-centre
/// distance `h_z`, with linear face-interpolation weight
/// `w_hi = (z_f − z_lo) / h_z` (`w_lo = 1 − w_hi`).
#[inline]
pub fn axisym_axial_face_flux(
    lo: &AxisymCellSample,
    hi: &AxisymCellSample,
    h_z: f64,
    w_hi: f64,
    r_m: f64,
) -> AxisymFaceFlux {
    let w_lo = 1.0 - w_hi;
    let inv_h = 1.0 / h_z;

    // Normal (axial) derivatives from two-point difference across the face.
    let du_r_dz = (hi.u_r - lo.u_r) * inv_h;
    let du_z_dz = (hi.u_z - lo.u_z) * inv_h;
    let du_t_dz = (hi.u_theta - lo.u_theta) * inv_h;
    let dt_dz = (hi.temp - lo.temp) * inv_h;

    // Tangential (radial) derivatives blended from adjacent centred gradients.
    let du_r_dr = blend_tangential(lo.du_r_dr, lo.has_grad, hi.du_r_dr, hi.has_grad, w_lo, w_hi);
    let du_z_dr = blend_tangential(lo.du_z_dr, lo.has_grad, hi.du_z_dr, hi.has_grad, w_lo, w_hi);

    // Distance-weighted face velocity and transport properties.
    let u_r_f = w_lo * lo.u_r + w_hi * hi.u_r;
    let u_z_f = w_lo * lo.u_z + w_hi * hi.u_z;
    let u_t_f = w_lo * lo.u_theta + w_hi * hi.u_theta;
    let mu_f = w_lo * lo.mu + w_hi * hi.mu;
    let kappa_f = w_lo * lo.kappa + w_hi * hi.kappa;

    let u_r_over_r = u_r_f / r_m;
    let div_u = du_r_dr + u_r_over_r + du_z_dz;

    let tau_r = mu_f * (du_r_dz + du_z_dr);
    let tau_z = mu_f * (2.0 * du_z_dz - (2.0 / 3.0) * div_u);
    let tau_theta = mu_f * du_t_dz;

    let heat = -kappa_f * dt_dz;
    let energy = tau_r * u_r_f + tau_z * u_z_f + tau_theta * u_t_f - heat;

    AxisymFaceFlux { tau_r, tau_z, tau_theta, heat, energy }
}

/// Cell-centred axisymmetric hoop-stress source terms `(−τ_θθ / r_m, +τ_rθ / r_m)`
/// at radial midpoint `r_m > 0`.
#[inline]
pub fn axisym_hoop_source(cell: &AxisymCellSample, r_m: f64) -> (f64, f64) {
    let inv_r = 1.0 / r_m;
    let u_r_over_r = cell.u_r * inv_r;
    let u_t_over_r = cell.u_theta * inv_r;
    let div_u = cell.du_r_dr + u_r_over_r + cell.du_z_dz;
    let tau_theta_theta = cell.mu * (2.0 * u_r_over_r - (2.0 / 3.0) * div_u);
    let tau_r_theta = cell.mu * (cell.du_t_dr - u_t_over_r);
    (-tau_theta_theta * inv_r, tau_r_theta * inv_r)
}

/// Populate the SoA workspace (`ws`) with per-cell primitives, the transport
/// coefficients `μ(T)` and `k(T)`, cell-centre & face coordinates along `(r, z)`,
/// and owned-fluid centred velocity gradients.
///
/// A solid cell of a body with a prescribed temperature gets the transport
/// coefficients at that temperature, for the faces that [`axisym_cell_contribution`]
/// evaluates with the same `solid_thermal`.
///
/// Strictly allocation-free once `ws` has been sized for `mesh`.
#[allow(clippy::too_many_arguments)]
pub fn populate_axisym_workspace<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
    axes: AxisymAxes,
    solid_thermal: impl Borrow<SolidWallThermal>,
    ws: &mut AxisymViscousWorkspace,
) {
    let model = TransportModel::from_resources(*visc, pr);
    populate(mesh, u, mask, None, eos, model, axes, solid_thermal.borrow(), None, ws);
}

/// Turbulent counterpart of [`populate_axisym_workspace`]: populates the SoA
/// workspace with effective turbulent viscosity `μ_eff = μ + μ_t`, effective
/// thermal conductivity `k_eff = c_p (μ/Pr + μ_t/Pr_t)`, and (when
/// `turb.normal_stress` is `true`) isotropic turbulent kinetic energy density
/// `ρ k`.
///
/// Strictly allocation-free once `ws` has been sized for `mesh`.
#[allow(clippy::too_many_arguments)]
pub fn populate_axisym_workspace_turb<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    eddy: &EddyViscosity,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
    turb: TurbulentTransport,
    axes: AxisymAxes,
    solid_thermal: impl Borrow<SolidWallThermal>,
    ws: &mut AxisymViscousWorkspace,
) {
    let model = TransportModel::from_resources(*visc, pr);
    let st = solid_thermal.borrow();
    populate(mesh, u, mask, Some((eddy, turb)), eos, model, axes, st, None, ws);
}

#[allow(clippy::too_many_arguments)]
fn populate<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    eddy: Option<(&EddyViscosity, TurbulentTransport)>,
    eos: &E,
    model: TransportModel,
    axes: AxisymAxes,
    solid_thermal: &SolidWallThermal,
    walls: Option<&WallFaceTemperatures>,
    ws: &mut AxisymViscousWorkspace,
) {
    let dims = mesh.dims();
    let total = mesh.total_dims();
    let r_axis = axes.radial_axis;
    let z_axis = axes.axial_axis;
    let t_axis = axes.azimuthal_axis();
    ws.ensure_size(u.len(), total[r_axis], total[z_axis], dims[r_axis], dims[z_axis]);
    ws.normal_stress = eddy.is_some_and(|(_, turb)| turb.normal_stress);

    populate_axisym_coords(mesh, axes, ws);

    // Pass 1: per-cell primitives and transport coefficients into SoA columns.
    for (c, uc) in u.iter().enumerate() {
        let p = eos.cons_to_prim(uc);
        let vel = [p.u, p.v, p.w];
        let cp = eos.cp_state(uc);
        let (mut mu, mut kappa) = model.eval(p.t, cp);
        let mut rho_k = 0.0;
        if let Some((eddy, turb)) = eddy {
            let mu_t = eddy.mu_t[c];
            mu += mu_t;
            kappa += thermal_conductivity_cp(mu_t, cp, Prandtl(turb.pr_t.0));
            if turb.normal_stress {
                rho_k = uc.rho * eddy.k[c];
            }
        }
        ws.u_r[c] = vel[r_axis];
        ws.u_z[c] = vel[z_axis];
        ws.u_theta[c] = vel[t_axis];
        ws.temp[c] = p.t;
        ws.mu[c] = mu;
        ws.kappa[c] = kappa;
        ws.rho_k[c] = rho_k;
        ws.has_grad[c] = 0;
    }
    if let Some(mask) = mask.filter(|_| solid_thermal.is_prescribed_temperature()) {
        // The specific heat of a real gas is expensive: once for one temperature.
        let mut last = None;
        for c in (0..u.len()).filter(|&c| mask.solid[c]) {
            let t = solid_thermal.wall_temperature(c).unwrap();
            let (mu, kappa) = match last {
                Some((t_last, pair)) if t_last == t => pair,
                _ => model.eval(t, eos.cp(t)),
            };
            last = Some((t, (mu, kappa)));
            (ws.mu[c], ws.kappa[c]) = (mu, kappa);
        }
    }
    ws.wall_faces.clear();
    for ((c, ghost), t) in walls.into_iter().flat_map(WallFaceTemperatures::applied) {
        // Replace only the molecular part, as the Cartesian operator does.
        let (mu_g, kappa_g) = model.eval(ws.temp[ghost], eos.cp_state(&u[ghost]));
        let (mu, kappa) = model.eval(t, eos.cp(t));
        let transport = (mu + (ws.mu[ghost] - mu_g), kappa + (ws.kappa[ghost] - kappa_g));
        ws.wall_faces.insert((c, ghost), (t, transport));
    }

    populate_axisym_gradients(mesh, mask, axes, ws);
}

fn populate_axisym_coords<M: StructuredMesh>(
    mesh: &M,
    axes: AxisymAxes,
    ws: &mut AxisymViscousWorkspace,
) {
    let dims = mesh.dims();
    let total = mesh.total_dims();
    let ng = mesh.n_ghost();
    let r_axis = axes.radial_axis;
    let z_axis = axes.axial_axis;
    let n_r_int = dims[r_axis];
    let n_z_int = dims[z_axis];

    for (rr, slot) in ws.coord_r.iter_mut().enumerate().take(total[r_axis]) {
        let mut raw = [ng, ng, ng];
        raw[r_axis] = rr;
        *slot = mesh.cell_centroid(mesh.idx_raw(raw[0], raw[1], raw[2]))[r_axis];
    }
    for (rz, slot) in ws.coord_z.iter_mut().enumerate().take(total[z_axis]) {
        let mut raw = [ng, ng, ng];
        raw[z_axis] = rz;
        *slot = mesh.cell_centroid(mesh.idx_raw(raw[0], raw[1], raw[2]))[z_axis];
    }

    let dr0 = mesh.spacing(r_axis, 0);
    let mut r_edge = ws.coord_r[ng] - 0.5 * dr0;
    if r_edge.abs() <= 1e-14 * dr0 {
        r_edge = 0.0;
    }
    debug_assert!(
        r_edge >= 0.0,
        "axisymmetric radial domain must have r >= 0, got r_min = {r_edge}"
    );
    ws.face_r[0] = r_edge;
    for ir in 0..n_r_int {
        ws.face_r[ir + 1] = ws.face_r[ir] + mesh.spacing(r_axis, ir);
    }

    let dz0 = mesh.spacing(z_axis, 0);
    ws.face_z[0] = ws.coord_z[ng] - 0.5 * dz0;
    for iz in 0..n_z_int {
        ws.face_z[iz + 1] = ws.face_z[iz] + mesh.spacing(z_axis, iz);
    }
}

fn populate_axisym_gradients<M: StructuredMesh>(
    mesh: &M,
    mask: Option<&SolidMask>,
    axes: AxisymAxes,
    ws: &mut AxisymViscousWorkspace,
) {
    let dims = mesh.dims();
    let ng = mesh.n_ghost();
    let r_axis = axes.radial_axis;
    let z_axis = axes.axial_axis;
    let t_axis = axes.azimuthal_axis();
    let n_r_int = dims[r_axis];
    let n_z_int = dims[z_axis];
    let n_t_int = dims[t_axis];

    // Pass 2: centred velocity gradients in (r, z) for owned fluid cells only.
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);
    for it in 0..n_t_int {
        for iz in 0..n_z_int {
            let rz = iz + ng;
            let inv_span_z = 1.0 / (ws.coord_z[rz + 1] - ws.coord_z[rz - 1]);
            for ir in 0..n_r_int {
                let rr = ir + ng;
                let inv_span_r = 1.0 / (ws.coord_r[rr + 1] - ws.coord_r[rr - 1]);

                let mut raw = [0usize; 3];
                raw[r_axis] = rr;
                raw[z_axis] = rz;
                raw[t_axis] = it + ng;
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    continue;
                }

                let mut r_lo_raw = raw;
                let mut r_hi_raw = raw;
                r_lo_raw[r_axis] -= 1;
                r_hi_raw[r_axis] += 1;
                let c_r_lo = mesh.idx_raw(r_lo_raw[0], r_lo_raw[1], r_lo_raw[2]);
                let c_r_hi = mesh.idx_raw(r_hi_raw[0], r_hi_raw[1], r_hi_raw[2]);

                let mut z_lo_raw = raw;
                let mut z_hi_raw = raw;
                z_lo_raw[z_axis] -= 1;
                z_hi_raw[z_axis] += 1;
                let c_z_lo = mesh.idx_raw(z_lo_raw[0], z_lo_raw[1], z_lo_raw[2]);
                let c_z_hi = mesh.idx_raw(z_hi_raw[0], z_hi_raw[1], z_hi_raw[2]);

                let r_lo_s = is_solid(c_r_lo);
                let r_hi_s = is_solid(c_r_hi);
                let z_lo_s = is_solid(c_z_lo);
                let z_hi_s = is_solid(c_z_hi);

                let ur_r_lo = if r_lo_s { 0.0 } else { ws.u_r[c_r_lo] };
                let ur_r_hi = if r_hi_s { 0.0 } else { ws.u_r[c_r_hi] };
                let uz_r_lo = if r_lo_s { 0.0 } else { ws.u_z[c_r_lo] };
                let uz_r_hi = if r_hi_s { 0.0 } else { ws.u_z[c_r_hi] };
                let ut_r_lo = if r_lo_s { 0.0 } else { ws.u_theta[c_r_lo] };
                let ut_r_hi = if r_hi_s { 0.0 } else { ws.u_theta[c_r_hi] };

                let ur_z_lo = if z_lo_s { 0.0 } else { ws.u_r[c_z_lo] };
                let ur_z_hi = if z_hi_s { 0.0 } else { ws.u_r[c_z_hi] };
                let uz_z_lo = if z_lo_s { 0.0 } else { ws.u_z[c_z_lo] };
                let uz_z_hi = if z_hi_s { 0.0 } else { ws.u_z[c_z_hi] };
                let ut_z_lo = if z_lo_s { 0.0 } else { ws.u_theta[c_z_lo] };
                let ut_z_hi = if z_hi_s { 0.0 } else { ws.u_theta[c_z_hi] };

                ws.du_r_dr[c] = (ur_r_hi - ur_r_lo) * inv_span_r;
                ws.du_z_dr[c] = (uz_r_hi - uz_r_lo) * inv_span_r;
                ws.du_t_dr[c] = (ut_r_hi - ut_r_lo) * inv_span_r;

                ws.du_r_dz[c] = (ur_z_hi - ur_z_lo) * inv_span_z;
                ws.du_z_dz[c] = (uz_z_hi - uz_z_lo) * inv_span_z;
                ws.du_t_dz[c] = (ut_z_hi - ut_z_lo) * inv_span_z;
                ws.has_grad[c] = 1;
            }
        }
    }
}

/// Evaluate the decomposed axisymmetric viscous + conductive RHS contribution
/// for one owned interior cell `(ir, iz, it)` from a populated
/// [`AxisymViscousWorkspace`].
///
/// This is the single cell-kernel shared by [`assemble_axisym_viscous_with_workspace`]
/// and verification harnesses, guaranteeing bitwise agreement.
#[inline]
#[allow(clippy::too_many_arguments)]
pub fn axisym_cell_contribution<M: StructuredMesh>(
    mesh: &M,
    ws: &AxisymViscousWorkspace,
    mask: Option<&SolidMask>,
    axes: AxisymAxes,
    solid_thermal: impl Borrow<SolidWallThermal>,
    ir: usize,
    iz: usize,
    it: usize,
) -> AxisymCellContribution {
    let solid_thermal = solid_thermal.borrow();
    let ng = mesh.n_ghost();
    let r_axis = axes.radial_axis;
    let z_axis = axes.axial_axis;
    let t_axis = axes.azimuthal_axis();

    let rr = ir + ng;
    let rz = iz + ng;
    let mut raw = [0usize; 3];
    raw[r_axis] = rr;
    raw[z_axis] = rz;
    raw[t_axis] = it + ng;
    let c = mesh.idx_raw(raw[0], raw[1], raw[2]);

    let is_solid = |idx: usize| mask.is_some_and(|m| m.solid[idx]);
    if is_solid(c) {
        return AxisymCellContribution::default();
    }

    let sc = ws.sample(c);
    // The neighbour `n` along `axis`, where this cell has the index `i`.
    let apply_nbr = |n: usize, axis: usize, i: usize, upper: bool, h: f64| -> AxisymCellSample {
        let nbr_solid = is_solid(n);
        let mut s = axisym_neighbour_thermal_at(&sc, &ws.sample(n), nbr_solid, n, solid_thermal);
        if !nbr_solid {
            if let Some(&(t_wall, transport)) = ws.wall_faces.get(&(c, n)) {
                let mut wall = ViscousCellState::default();
                let width = mesh.spacing(axis, i);
                apply_wall_temperature(&mut wall, sc.temp, t_wall, h, width, transport);
                (s.temp, s.mu, s.kappa) = (wall.t, wall.mu, wall.kappa);
            }
            return s;
        }
        if let Some(t_wall) = solid_thermal.wall_temperature(n) {
            // A cell outside the domain has the width of the last one inside.
            let w = mesh.spacing(axis, i);
            let inside = if upper { i + 1 < mesh.dims()[axis] } else { i > 0 };
            let w_nbr = match (inside, upper) {
                (false, _) => w,
                (true, true) => mesh.spacing(axis, i + 1),
                (true, false) => mesh.spacing(axis, i - 1),
            };
            // The widths of a uniform grid differ by round-off.
            if (w_nbr - w).abs() > 1e-9 * w {
                // As in `viscous_neighbour_thermal_at_stretched`: the gradient over the
                // centre distance is then (T - t_wall) / (w / 2).
                s.temp = sc.temp - ((w + w_nbr) / w) * (sc.temp - t_wall);
            }
        }
        s
    };

    // Radial neighbours & face fluxes at r_lo_f and r_hi_f.
    let mut r_lo_raw = raw;
    let mut r_hi_raw = raw;
    r_lo_raw[r_axis] -= 1;
    r_hi_raw[r_axis] += 1;
    let c_r_lo = mesh.idx_raw(r_lo_raw[0], r_lo_raw[1], r_lo_raw[2]);
    let c_r_hi = mesh.idx_raw(r_hi_raw[0], r_hi_raw[1], r_hi_raw[2]);

    let r_lo_f = ws.face_r[ir];
    let r_hi_f = ws.face_r[ir + 1];
    let r_m = 0.5 * (r_lo_f + r_hi_f);
    let dr = r_hi_f - r_lo_f;

    let h_r_lo = ws.coord_r[rr] - ws.coord_r[rr - 1];
    let w_r_lo_hi = (r_lo_f - ws.coord_r[rr - 1]) / h_r_lo;
    let h_r_hi = ws.coord_r[rr + 1] - ws.coord_r[rr];
    let w_r_hi_hi = (r_hi_f - ws.coord_r[rr]) / h_r_hi;
    let s_r_lo = apply_nbr(c_r_lo, r_axis, ir, false, h_r_lo);
    let s_r_hi = apply_nbr(c_r_hi, r_axis, ir, true, h_r_hi);

    let mut fr_lo = if r_lo_f > 0.0 {
        axisym_radial_face_flux(&s_r_lo, &sc, h_r_lo, w_r_lo_hi, r_lo_f)
    } else {
        AxisymFaceFlux::default()
    };
    let mut fr_hi = axisym_radial_face_flux(&sc, &s_r_hi, h_r_hi, w_r_hi_hi, r_hi_f);

    // Axial neighbours & face fluxes at z_lo_f and z_hi_f.
    let mut z_lo_raw = raw;
    let mut z_hi_raw = raw;
    z_lo_raw[z_axis] -= 1;
    z_hi_raw[z_axis] += 1;
    let c_z_lo = mesh.idx_raw(z_lo_raw[0], z_lo_raw[1], z_lo_raw[2]);
    let c_z_hi = mesh.idx_raw(z_hi_raw[0], z_hi_raw[1], z_hi_raw[2]);

    let z_lo_f = ws.face_z[iz];
    let z_hi_f = ws.face_z[iz + 1];
    let dz = z_hi_f - z_lo_f;

    let h_z_lo = ws.coord_z[rz] - ws.coord_z[rz - 1];
    let w_z_lo_hi = (z_lo_f - ws.coord_z[rz - 1]) / h_z_lo;
    let h_z_hi = ws.coord_z[rz + 1] - ws.coord_z[rz];
    let w_z_hi_hi = (z_hi_f - ws.coord_z[rz]) / h_z_hi;
    let s_z_lo = apply_nbr(c_z_lo, z_axis, iz, false, h_z_lo);
    let s_z_hi = apply_nbr(c_z_hi, z_axis, iz, true, h_z_hi);

    let mut fz_lo = axisym_axial_face_flux(&s_z_lo, &sc, h_z_lo, w_z_lo_hi, r_m);
    let mut fz_hi = axisym_axial_face_flux(&sc, &s_z_hi, h_z_hi, w_z_hi_hi, r_m);

    // Conservative finite-volume flux divergence + cell-centred hoop sources.
    let inv_rm_dr = 1.0 / (r_m * dr);
    let inv_dz = 1.0 / dz;

    let (mut hoop_r, hoop_theta) = axisym_hoop_source(&sc, r_m);

    // Optional isotropic turbulent normal stress -(2/3) rho k delta_ij.
    if ws.normal_stress {
        if r_lo_f > 0.0 {
            let rk_f = (1.0 - w_r_lo_hi) * s_r_lo.rho_k + w_r_lo_hi * sc.rho_k;
            let tnn = -(2.0 / 3.0) * rk_f;
            let ur_f = (1.0 - w_r_lo_hi) * s_r_lo.u_r + w_r_lo_hi * sc.u_r;
            fr_lo.tau_r += tnn;
            fr_lo.energy += tnn * ur_f;
        }
        {
            let rk_f = (1.0 - w_r_hi_hi) * sc.rho_k + w_r_hi_hi * s_r_hi.rho_k;
            let tnn = -(2.0 / 3.0) * rk_f;
            let ur_f = (1.0 - w_r_hi_hi) * sc.u_r + w_r_hi_hi * s_r_hi.u_r;
            fr_hi.tau_r += tnn;
            fr_hi.energy += tnn * ur_f;
        }
        {
            let rk_f = (1.0 - w_z_lo_hi) * s_z_lo.rho_k + w_z_lo_hi * sc.rho_k;
            let tnn = -(2.0 / 3.0) * rk_f;
            let uz_f = (1.0 - w_z_lo_hi) * s_z_lo.u_z + w_z_lo_hi * sc.u_z;
            fz_lo.tau_z += tnn;
            fz_lo.energy += tnn * uz_f;
        }
        {
            let rk_f = (1.0 - w_z_hi_hi) * sc.rho_k + w_z_hi_hi * s_z_hi.rho_k;
            let tnn = -(2.0 / 3.0) * rk_f;
            let uz_f = (1.0 - w_z_hi_hi) * sc.u_z + w_z_hi_hi * s_z_hi.u_z;
            fz_hi.tau_z += tnn;
            fz_hi.energy += tnn * uz_f;
        }
        // Hoop-stress counterpart of -(2/3) rho k in tau_theta_theta: -tau_theta_theta / r_m.
        hoop_r += (2.0 / 3.0) * sc.rho_k / r_m;
    }

    let div_tau_r = (r_hi_f * fr_hi.tau_r - r_lo_f * fr_lo.tau_r) * inv_rm_dr
        + (fz_hi.tau_r - fz_lo.tau_r) * inv_dz
        + hoop_r;
    let div_tau_z = (r_hi_f * fr_hi.tau_z - r_lo_f * fr_lo.tau_z) * inv_rm_dr
        + (fz_hi.tau_z - fz_lo.tau_z) * inv_dz;
    let div_tau_theta = (r_hi_f * fr_hi.tau_theta - r_lo_f * fr_lo.tau_theta) * inv_rm_dr
        + (fz_hi.tau_theta - fz_lo.tau_theta) * inv_dz
        + hoop_theta;

    let work_r_lo = fr_lo.energy + fr_lo.heat;
    let work_r_hi = fr_hi.energy + fr_hi.heat;
    let work_z_lo = fz_lo.energy + fz_lo.heat;
    let work_z_hi = fz_hi.energy + fz_hi.heat;
    let work = (r_hi_f * work_r_hi - r_lo_f * work_r_lo) * inv_rm_dr
        + (work_z_hi - work_z_lo) * inv_dz;

    let conduction = (r_hi_f * (-fr_hi.heat) - r_lo_f * (-fr_lo.heat)) * inv_rm_dr
        + ((-fz_hi.heat) - (-fz_lo.heat)) * inv_dz;

    let energy = (r_hi_f * fr_hi.energy - r_lo_f * fr_lo.energy) * inv_rm_dr
        + (fz_hi.energy - fz_lo.energy) * inv_dz;

    AxisymCellContribution {
        div_tau_r,
        div_tau_z,
        div_tau_theta,
        hoop_r,
        hoop_theta,
        work,
        conduction,
        energy,
    }
}

/// Accumulate the 2-D axisymmetric `(r, z)` viscous + heat-conduction RHS
/// (including cylindrical hoop-stress source terms) into `state.rhs` using a
/// caller-owned reusable SoA [`AxisymViscousWorkspace`].
///
/// Strictly allocation-free after the first call sizes `ws`.
#[allow(clippy::too_many_arguments)]
pub fn assemble_axisym_viscous_with_workspace<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
    axes: AxisymAxes,
    solid_thermal: impl Borrow<SolidWallThermal>,
    ws: &mut AxisymViscousWorkspace,
) {
    let solid_thermal = solid_thermal.borrow();
    populate_axisym_workspace(mesh, &state.u, mask, eos, visc, pr, axes, solid_thermal, ws);
    accumulate_axisym_viscous_from_workspace(mesh, state, mask, axes, solid_thermal, ws);
}

/// Turbulent counterpart of [`assemble_axisym_viscous_with_workspace`]:
/// accumulates effective turbulent (`μ + μ_t`, `k + c_p μ_t / Pr_t`) axisymmetric
/// viscous + conductive RHS terms into `state.rhs` using a caller-owned reusable
/// SoA [`AxisymViscousWorkspace`].
///
/// Strictly allocation-free after the first call sizes `ws`.
#[allow(clippy::too_many_arguments)]
pub fn assemble_axisym_viscous_with_workspace_turb<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eddy: &EddyViscosity,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
    turb: TurbulentTransport,
    axes: AxisymAxes,
    solid_thermal: impl Borrow<SolidWallThermal>,
    ws: &mut AxisymViscousWorkspace,
) {
    let solid_thermal = solid_thermal.borrow();
    populate_axisym_workspace_turb(
        mesh, &state.u, mask, eddy, eos, visc, pr, turb, axes, solid_thermal, ws,
    );
    accumulate_axisym_viscous_from_workspace(mesh, state, mask, axes, solid_thermal, ws);
}

fn accumulate_axisym_viscous_from_workspace<M: StructuredMesh>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    axes: AxisymAxes,
    solid_thermal: &SolidWallThermal,
    ws: &AxisymViscousWorkspace,
) {
    let dims = mesh.dims();
    let ng = mesh.n_ghost();
    let r_axis = axes.radial_axis;
    let z_axis = axes.axial_axis;
    let t_axis = axes.azimuthal_axis();

    let n_r_int = dims[r_axis];
    let n_z_int = dims[z_axis];
    let n_t_int = dims[t_axis];
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);

    for it in 0..n_t_int {
        for iz in 0..n_z_int {
            for ir in 0..n_r_int {
                let mut raw = [0usize; 3];
                raw[r_axis] = ir + ng;
                raw[z_axis] = iz + ng;
                raw[t_axis] = it + ng;
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    continue;
                }

                let contrib =
                    axisym_cell_contribution(mesh, ws, mask, axes, solid_thermal, ir, iz, it);

                let mut mom = [0.0f64; 3];
                mom[r_axis] = contrib.div_tau_r;
                mom[z_axis] = contrib.div_tau_z;
                mom[t_axis] = contrib.div_tau_theta;

                state.rhs[c].rho_u += mom[0];
                state.rhs[c].rho_v += mom[1];
                state.rhs[c].rho_w += mom[2];
                state.rhs[c].rho_e += contrib.energy;
            }
        }
    }
}

/// Convenience wrapper around [`assemble_axisym_viscous_with_workspace`] that
/// allocates a one-shot workspace (suitable for unit tests and single-call
/// diagnostics). Hot time-stepping loops should use
/// [`assemble_axisym_viscous_with_workspace`] or [`AxisymViscousPlugin`].
#[allow(clippy::too_many_arguments)]
pub fn assemble_axisym_viscous<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &mut CfdState,
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
    axes: AxisymAxes,
    solid_thermal: impl Borrow<SolidWallThermal>,
) {
    let mut ws = AxisymViscousWorkspace::default();
    assemble_axisym_viscous_with_workspace(
        mesh,
        state,
        mask,
        eos,
        visc,
        pr,
        axes,
        solid_thermal,
        &mut ws,
    );
}

/// `Flux`, before [`axisym_viscous_system`]: give it the transport of the run,
/// `Res<TransportModel>` if registered and otherwise [`Viscosity`] with [`Prandtl`] (air's
/// 0.72 when absent), as in [`crate::viscous_system`].
///
/// A system of its own because a system has at most ten parameters.
pub fn axisym_viscous_transport_system(
    visc: Res<Viscosity>,
    prandtl: Option<Res<Prandtl>>,
    transport: Option<Res<TransportModel>>,
    mut ws: ResMut<AxisymViscousWorkspace>,
) {
    ws.transport = Some(transport.as_deref().copied().unwrap_or_else(|| {
        let pr = prandtl.as_deref().copied().unwrap_or(Prandtl::AIR);
        TransportModel::from_resources(*visc, pr)
    }));
}

/// `Flux` system: accumulate the 2-D axisymmetric `(r, z)` viscous stress,
/// heat-conduction, and hoop-stress source terms into `state.rhs`, reusing the
/// registered [`AxisymViscousWorkspace`] without per-step heap allocations.
///
/// The gas is the [`EosResource`], the transport that of [`axisym_viscous_transport_system`].
/// Isothermal and radiative domain walls use [`WallFaceTemperatures`], as in
/// [`crate::viscous_system`].
///
/// When [`EddyViscosity`] is registered in [`FieldRegistry`] by a RANS plugin,
/// effective turbulent viscosity and conductivity (`μ + μ_t`,
/// `k + c_p μ_t / Pr_t`) are included via the allocation-free SoA turbulent
/// path; otherwise the laminar path runs unchanged bit-for-bit.
///
/// # Panics
/// On a mesh with a halo (more than one rank, or a halo-periodic axis), and without
/// [`axisym_viscous_transport_system`] before it; [`AxisymViscousPlugin`] adds both.
#[allow(clippy::too_many_arguments)]
pub fn axisym_viscous_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    solid_thermal: Option<Res<SolidWallThermal>>,
    mut walls: Option<ResMut<WallFaceTemperatures>>,
    turb_transport: Option<Res<TurbulentTransport>>,
    axes: Res<AxisymAxes>,
    mut ws: ResMut<AxisymViscousWorkspace>,
) {
    assert!(
        mesh.halo_plan().is_serial(),
        "axisym_viscous_system does not exchange the gradients that rank-seam and halo-periodic \
         faces need, so it would not conserve momentum or energy there: run it on one rank \
         without a halo-periodic axis",
    );
    let model = ws.transport.take().expect(
        "axisym_viscous_system needs axisym_viscous_transport_system before it: add \
         AxisymViscousPlugin",
    );
    let default_st = SolidWallThermal::Adiabatic;
    let st = solid_thermal.as_deref().unwrap_or(&default_st);
    let mask = reg.get::<SolidMask>();
    let eddy = reg.get::<EddyViscosity>();
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    if let Some(walls) = walls.as_deref_mut() {
        walls.apply(&state.u);
    }
    let walls = walls.as_deref();
    let turb = turb_transport.as_deref().copied().unwrap_or_default();
    let eddy = eddy.as_deref().map(|eddy| (eddy, turb));
    let mask = mask.as_deref();
    populate(&*mesh, &state.u, mask, eddy, &*eos.0, model, *axes, st, walls, &mut ws);
    accumulate_axisym_viscous_from_workspace(&*mesh, &mut state, mask, *axes, st, &ws);
}

/// GRASS plugin registering the 2-D axisymmetric `(r, z)` viscous + conductive
/// operator in [`MeshScheduleSet::Flux`].
///
/// Pair with `SolverConfig { viscous: false, .. }` so the Cartesian
/// `viscous_system` does not also run on the same RHS.
pub struct AxisymViscousPlugin<M: StructuredMesh = field_core::UniformMesh> {
    axes: AxisymAxes,
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> Default for AxisymViscousPlugin<M> {
    fn default() -> Self {
        Self::new(AxisymAxes::default())
    }
}

impl<M: StructuredMesh> AxisymViscousPlugin<M> {
    pub fn new(axes: AxisymAxes) -> Self {
        Self { axes, _marker: PhantomData }
    }
}

impl<M: StructuredMesh> Plugin for AxisymViscousPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(self.axes);
        app.add_resource(AxisymViscousWorkspace::default());
        // Systems of one set run in the order they were added.
        app.add_update_system(axisym_viscous_transport_system, MeshScheduleSet::Flux);
        app.add_update_system(axisym_viscous_system::<M>, MeshScheduleSet::Flux);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["axisym_viscous"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_efvm_eos::{thermal_conductivity_pr, IdealGas};
    use field_efvm_state::PrimVar;
    use field_core::{FvMesh, UniformMesh, UniformMeshConfig};

    #[test]
    fn cold_wall_hypersonic_axisym_isothermal_conduction_decoupled_from_ghost_temp() {
        let gas = IdealGas::air();
        let visc = Viscosity::Sutherland;
        let pr = Prandtl::AIR;
        let t_wall = 294.44_f64;
        let t_fluid = 2263.4_f64; // T_fluid / T_wall = 7.69 > 2
        let p0 = 35_231.8_f64;
        let rho0 = p0 / (gas.r_gas * t_fluid);

        // Axisymmetric ZR_XY mesh: axial z = x in [0, 3], radial r = y in [0, 3], 3x3x1.
        // Solid wall at r < 1.0 (ir = 0 is solid, ir = 1, 2 are fluid).
        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx: 3,
            ny: 3,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [3.0, 3.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        });
        let n = mesh.n_cells_total();
        // Uniform hot fluid everywhere, including solid cells (decoupled inviscid mirror).
        let u_hot = gas.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t_fluid));
        let solid: Vec<bool> = (0..n).map(|c| mesh.cell_centroid(c)[1] < 1.0).collect();
        let mask = SolidMask { solid };
        let mut state = CfdState {
            u: vec![u_hot; n],
            rhs: vec![ConsVar::ZERO; n],
            u0: vec![ConsVar::ZERO; n],
        };

        let mut ws = AxisymViscousWorkspace::default();
        assemble_axisym_viscous_with_workspace(
            &mesh,
            &mut state,
            Some(&mask),
            &gas,
            &visc,
            pr,
            AxisymAxes::ZR_XY,
            SolidWallThermal::Isothermal(t_wall),
            &mut ws,
        );

        // Cell (iz = 1, ir = 1, it = 0) has r_lo = 1.0 (solid wall), r_hi = 2.0 (fluid),
        // r_m = 1.5, dr = 1.0. Axial faces have zero temperature gradient.
        let c_adj = mesh.idx(1, 1, 0);
        let contrib = axisym_cell_contribution(
            &mesh,
            &ws,
            Some(&mask),
            AxisymAxes::ZR_XY,
            SolidWallThermal::Isothermal(t_wall),
            1,
            1,
            0,
        );
        let r_lo_f = 1.0_f64;
        let r_m = 1.5_f64;
        let dr = 1.0_f64;
        let k_w = thermal_conductivity_pr(visc.mu(t_wall), gas.gamma, gas.r_gas, pr);
        let k_f = thermal_conductivity_pr(visc.mu(t_fluid), gas.gamma, gas.r_gas, pr);
        let k_face = 0.5 * (k_w + k_f);
        let q_into_solid = k_face * (t_fluid - t_wall) / (0.5 * dr);
        // R_{rho E} = (r_hi * 0 - r_lo * (-q_into_solid)) / (r_m * dr) = -r_lo * q_into_solid / (r_m * dr)
        let expected_rhs_rho_e = -(r_lo_f * q_into_solid) / (r_m * dr);
        let rel_err = (state.rhs[c_adj].rho_e - expected_rhs_rho_e).abs() / expected_rhs_rho_e.abs();
        assert!(
            rel_err < 1e-12,
            "axisym cold-wall isothermal conduction mismatch: got {}, expected {} (rel_err={rel_err:.3e})",
            state.rhs[c_adj].rho_e,
            expected_rhs_rho_e
        );
        assert_eq!(contrib.energy.to_bits(), state.rhs[c_adj].rho_e.to_bits());
        assert_eq!(contrib.conduction.to_bits(), state.rhs[c_adj].rho_e.to_bits());
        assert_eq!(state.rhs[c_adj].rho, 0.0);

        // Uniform SolidWallThermal::Field must match Isothermal bit-for-bit.
        let field_thermal = SolidWallThermal::uniform_field(n, t_wall);
        let contrib_field = axisym_cell_contribution(
            &mesh,
            &ws,
            Some(&mask),
            AxisymAxes::ZR_XY,
            &field_thermal,
            1,
            1,
            0,
        );
        assert_eq!(contrib_field.energy.to_bits(), contrib.energy.to_bits());
        assert_eq!(
            contrib_field.conduction.to_bits(),
            contrib.conduction.to_bits()
        );
        assert!(state.rhs[c_adj].rho_u.abs() < 1e-12);
        assert!(state.rhs[c_adj].rho_v.abs() < 1e-12);
        assert!(state.rhs[c_adj].rho_w.abs() < 1e-12);
    }
}
