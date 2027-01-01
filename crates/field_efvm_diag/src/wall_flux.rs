//! Solver-consistent boundary wall heat-flux and shear-stress diagnostics.
//!
//! Every quantity here is evaluated directly through [`field_efvm_solver`]'s own
//! [`viscous_cell_states_pr`], [`viscous_face_flux`],
//! [`viscous_neighbour_thermal_at_stretched`], and [`axis_centre_coords`] —
//! never a post-hoc finite difference. A caller reading a boundary heat flux
//! or wall shear stress through this module gets the exact face flux that
//! [`field_efvm_solver::assemble_viscous_pr_thermal`] formed on the same state.
//!
//! On an isothermal or radiative domain wall, [`field_efvm_solver::viscous_system`] takes the
//! wall temperature from [`WallFaceTemperatures`] and not from the ghost, whose temperature
//! is limited to stay positive. Pass the same resource here after a step, and the reported
//! flux is the applied one; without it, the flux follows from the ghost and is too small at a cold wall.
//! Eddy viscosity is not included.
//!
//! # Sign conventions
//!
//! Two frames are exposed so callers never have to guess signs:
//!
//! * **Coordinate frame (`+axis`).** [`WallFaceSample::flux`] is the raw
//!   [`ViscousFaceFlux`] oriented along the positive coordinate axis:
//!   `stress[m] = τ_{m,axis}` and `heat = q_axis = −k ∂T/∂x_axis`.
//! * **Wall-normal frame.** Let `n_out` be the outward unit normal of the fluid
//!   domain (pointing *into* the wall: `−e_axis` on `*Lo` sides, `+e_axis` on
//!   `*Hi` sides), and `n_in = −n_out` be the unit normal pointing *from the
//!   wall into the fluid*:
//!   - [`WallFaceSample::heat_into_wall`] `= q · n_out` (`−q_axis` on `*Lo`,
//!     `+q_axis` on `*Hi`): **positive when heat flows from fluid into the wall**.
//!     Matches `field_efvm_ibm::compute_wall_heat_flux` and thermal-coupling solvers
//!     (e.g. material response).
//!   - [`WallFaceSample::heat_into_fluid`] `= −heat_into_wall`: **positive when
//!     the wall heats the fluid** (standard Nusselt / Stanton convention for a
//!     heated wall).
//!   - [`WallFaceSample::traction_on_wall`] `= τ · n_in` (`+stress` on `*Lo`,
//!     `−stress` on `*Hi`): the viscous traction vector exerted **by the fluid
//!     on the wall**. On a lower wall (`YLo`) beneath Couette flow `u(y) = U y/H`
//!     (`U > 0`), the fluid drags the wall in `+x` (`[+μU/H, 0, 0]`); on the
//!     upper wall (`YHi`), the fluid drags the wall in `−x` (`[−μU/H, 0, 0]`).
//!   - [`WallFaceSample::shear_magnitude`] `= |τ_tan| = (Σ_{m ≠ axis} τ_{m,axis}²)^{1/2}`,
//!     always non-negative.
//!   - [`WallFaceSample::energy_into_wall`] `= +flux.energy` on `*Lo`,
//!     `−flux.energy` on `*Hi`: total viscous energy flux entering the wall
//!     (`heat_into_wall + traction_on_wall · u_wall`). On a stationary wall
//!     (`u_wall = 0`) this equals [`WallFaceSample::heat_into_wall`].
//!
//! # Transverse indexing
//!
//! A [`BoundarySide`] fixes one normal axis (`axis ∈ {0, 1, 2}`); the two
//! remaining axes form the transverse plane in canonical ascending order
//! `(t0, t1)`:
//!
//! | `BoundarySide` | normal `axis` | `(t0, t1)` |
//! |---|---|---|
//! | `XLo`, `XHi` | `0` (`x`) | `(j, k)` (`y`, `z`) |
//! | `YLo`, `YHi` | `1` (`y`) | `(i, k)` (`x`, `z`) |
//! | `ZLo`, `ZHi` | `2` (`z`) | `(i, j)` (`x`, `y`) |
//!
//! # Typical usage
//!
//! Build a [`WallFluxCache`] once per snapshot (computing
//! [`viscous_cell_states_pr`] and [`axis_centre_coords`] a single time), then
//! query any number of boundaries, single faces, IBM faces, or wall-normal
//! columns with zero repeated gradient passes.

use std::borrow::Borrow;
use std::collections::HashMap;

use field_efvm_eos::{Eos, Prandtl, TransportModel, Viscosity};
use field_efvm_solver::{
    apply_wall_temperature, axis_centre_coords, viscous_cell_states_pr, viscous_face_flux,
    viscous_neighbour_thermal_at_stretched, ViscousCellState, ViscousFaceFlux,
};
use field_efvm_state::{ConsVar, SolidMask, SolidWallThermal, WallFaceTemperatures};
use field_core::{BoundarySide, StructuredMesh};

/// Return `(normal_axis, is_lo, t0_axis, t1_axis)` for a [`BoundarySide`].
#[inline]
pub(crate) fn side_axes(side: BoundarySide) -> (usize, bool, usize, usize) {
    match side {
        BoundarySide::XLo => (0, true, 1, 2),
        BoundarySide::XHi => (0, false, 1, 2),
        BoundarySide::YLo => (1, true, 0, 2),
        BoundarySide::YHi => (1, false, 0, 2),
        BoundarySide::ZLo => (2, true, 0, 1),
        BoundarySide::ZHi => (2, false, 0, 1),
    }
}

/// Return the two transverse axes `(t0_axis, t1_axis)` in ascending order for a
/// normal axis `axis ∈ {0, 1, 2}`.
#[inline]
fn transverse_axes(axis: usize) -> (usize, usize) {
    match axis {
        0 => (1, 2),
        1 => (0, 2),
        2 => (0, 1),
        _ => panic!("axis must be 0, 1, or 2, got {axis}"),
    }
}

/// Sign of the inward normal (`n_in = sign * e_axis`, pointing from wall into
/// fluid): `+1.0` on `*Lo` sides, `−1.0` on `*Hi` sides.
#[inline]
fn inward_normal_sign(side: BoundarySide) -> f64 {
    if side_axes(side).1 {
        1.0
    } else {
        -1.0
    }
}

/// Tangential shear magnitude `sqrt(sum_{m != axis} stress[m]^2)`.
#[inline]
fn tangential_shear_mag(axis: usize, stress: [f64; 3]) -> f64 {
    let (a0, a1) = transverse_axes(axis);
    stress[a0].hypot(stress[a1])
}

/// Cell width along `axis` for a raw cell index `raw_axis`, clamping ghost
/// indices to the adjacent boundary interior cell (matching `UniformMesh`
/// ghost-layer extrapolation). Allocation-free.
#[inline]
fn cell_width<M: StructuredMesh>(mesh: &M, axis: usize, raw_axis: usize) -> f64 {
    let ng = mesh.n_ghost();
    let n = mesh.dims()[axis];
    debug_assert!(n > 0);
    let idx = raw_axis.saturating_sub(ng).min(n - 1);
    mesh.spacing(axis, idx)
}

/// Viscous flux and geometry at a single boundary face on a [`BoundarySide`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallFaceSample {
    /// Which domain boundary this face lies on.
    pub side: BoundarySide,
    /// Face-centre coordinates `[x, y, z]`.
    pub position: [f64; 3],
    /// Face area (`ds_t0 * ds_t1`).
    pub area: f64,
    /// Centre-to-centre distance across the face along the normal axis.
    pub spacing_normal: f64,
    /// Raw solver [`ViscousFaceFlux`] oriented along `+axis`.
    pub flux: ViscousFaceFlux,
}

impl WallFaceSample {
    /// Coordinate-oriented Fourier heat flux `q_axis = −k ∂T/∂x_axis` (W/m²).
    #[inline]
    pub fn heat_axis(&self) -> f64 {
        self.flux.heat
    }

    /// Conductive heat flux entering the wall from the fluid, `q · n_out` (W/m²).
    ///
    /// Positive when heat flows from the fluid into the wall (`−q_axis` on
    /// `*Lo`, `+q_axis` on `*Hi`).
    #[inline]
    pub fn heat_into_wall(&self) -> f64 {
        -inward_normal_sign(self.side) * self.flux.heat
    }

    /// Conductive heat flux entering the fluid from the wall (W/m²).
    ///
    /// Positive when the wall heats the fluid (`+q_axis` on `*Lo`, `−q_axis` on
    /// `*Hi`).
    #[inline]
    pub fn heat_into_fluid(&self) -> f64 {
        inward_normal_sign(self.side) * self.flux.heat
    }

    /// Viscous traction vector exerted by the fluid on the wall (Pa).
    ///
    /// Equals `τ · n_in` (`+stress` on `*Lo`, `−stress` on `*Hi`).
    #[inline]
    pub fn traction_on_wall(&self) -> [f64; 3] {
        let s = inward_normal_sign(self.side);
        [
            s * self.flux.stress[0],
            s * self.flux.stress[1],
            s * self.flux.stress[2],
        ]
    }

    /// Tangential component of [`Self::traction_on_wall`] (Pa) (normal
    /// component zeroed).
    #[inline]
    pub fn shear_traction_on_wall(&self) -> [f64; 3] {
        let mut t = self.traction_on_wall();
        t[side_axes(self.side).0] = 0.0;
        t
    }

    /// Magnitude of the tangential wall shear stress `|τ_tan|` (Pa).
    #[inline]
    pub fn shear_magnitude(&self) -> f64 {
        tangential_shear_mag(side_axes(self.side).0, self.flux.stress)
    }

    /// Total viscous energy flux entering the wall (`+flux.energy` on `*Lo`,
    /// `−flux.energy` on `*Hi`) (W/m²).
    ///
    /// Because [`field_efvm_solver::viscous_face_flux`] defines
    /// `flux.energy = Σ τ_{i,axis} ū_i − q_axis` such that
    /// `∂(ρE)/∂t = +∂(flux.energy)/∂x_axis`, the flux entering the fluid is
    /// `−inward_normal_sign(side) * flux.energy`, so the flux leaving the fluid
    /// into the wall is `+inward_normal_sign(side) * flux.energy`. On a
    /// stationary wall (`ū = 0`) this equals [`Self::heat_into_wall`]; on a
    /// moving wall it equals `heat_into_wall + traction_on_wall · u_wall`.
    #[inline]
    pub fn energy_into_wall(&self) -> f64 {
        inward_normal_sign(self.side) * self.flux.energy
    }
}

/// Structure-of-arrays profile of viscous wall fluxes across every face of one
/// domain [`BoundarySide`].
///
/// Faces are stored in `(t0, t1)` order with flat index `t1 * n0 + t0`, where
/// `(t0, t1)` are the two transverse axes in ascending order.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundaryWallFlux {
    /// Domain boundary side.
    pub side: BoundarySide,
    /// Number of faces along the first transverse axis (`t0`).
    pub n0: usize,
    /// Number of faces along the second transverse axis (`t1`).
    pub n1: usize,
    /// Face-centre coordinates `[x, y, z]`, length `n0 * n1`.
    pub positions: Vec<[f64; 3]>,
    /// Face areas, length `n0 * n1`.
    pub areas: Vec<f64>,
    /// Centre-to-centre normal spacings across each face, length `n0 * n1`.
    pub spacings_normal: Vec<f64>,
    /// Raw solver [`ViscousFaceFlux`] oriented along `+axis`, length `n0 * n1`.
    pub fluxes: Vec<ViscousFaceFlux>,
    /// Conductive heat flux entering the wall (`q · n_out`), length `n0 * n1`.
    pub heat_into_wall: Vec<f64>,
    /// Tangential wall shear stress magnitude `|τ_tan|`, length `n0 * n1`.
    pub shear_magnitude: Vec<f64>,
}

impl BoundaryWallFlux {
    /// Number of boundary faces in this profile (`n0 * n1`).
    #[inline]
    pub fn len(&self) -> usize {
        self.fluxes.len()
    }

    /// True if the boundary has zero faces.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.fluxes.is_empty()
    }

    /// Flat index for transverse indices `(t0, t1)`.
    #[inline]
    pub fn index(&self, t0: usize, t1: usize) -> usize {
        debug_assert!(t0 < self.n0 && t1 < self.n1);
        t1 * self.n0 + t0
    }

    /// Reconstruct the [`WallFaceSample`] at transverse indices `(t0, t1)`.
    #[inline]
    pub fn sample(&self, t0: usize, t1: usize) -> WallFaceSample {
        let k = self.index(t0, t1);
        WallFaceSample {
            side: self.side,
            position: self.positions[k],
            area: self.areas[k],
            spacing_normal: self.spacings_normal[k],
            flux: self.fluxes[k],
        }
    }

    /// Total surface area of this boundary (m²).
    pub fn total_area(&self) -> f64 {
        self.areas.iter().sum()
    }

    /// Integrated conductive heat transfer into the wall, `Σ q_into_wall · A` (W).
    pub fn integrated_heat_into_wall(&self) -> f64 {
        self.heat_into_wall
            .iter()
            .zip(self.areas.iter())
            .map(|(&q, &a)| q * a)
            .sum()
    }

    /// Area-weighted mean conductive heat flux into the wall (W/m²).
    ///
    /// Returns `0.0` if [`Self::total_area`] is zero.
    pub fn mean_heat_into_wall(&self) -> f64 {
        let a = self.total_area();
        if a > 0.0 {
            self.integrated_heat_into_wall() / a
        } else {
            0.0
        }
    }

    /// Integrated viscous force exerted by the fluid on the wall (N).
    pub fn integrated_viscous_force_on_wall(&self) -> [f64; 3] {
        let s = inward_normal_sign(self.side);
        let mut f = [0.0; 3];
        for (flux, &a) in self.fluxes.iter().zip(self.areas.iter()) {
            let sa = s * a;
            f[0] += sa * flux.stress[0];
            f[1] += sa * flux.stress[1];
            f[2] += sa * flux.stress[2];
        }
        f
    }

    /// Area-weighted mean tangential wall shear stress magnitude (Pa).
    ///
    /// Returns `0.0` if [`Self::total_area`] is zero.
    pub fn mean_shear_magnitude(&self) -> f64 {
        let a = self.total_area();
        if a > 0.0 {
            let sum: f64 = self
                .shear_magnitude
                .iter()
                .zip(self.areas.iter())
                .map(|(&tau, &area)| tau * area)
                .sum();
            sum / a
        } else {
            0.0
        }
    }
}

/// Viscous face fluxes and cell-wise flux divergences along a full wall-normal
/// column of a [`StructuredMesh`].
///
/// Contains all `n_axis + 1` faces along `axis` (from the low domain boundary
/// face `0` to the high domain boundary face `n_axis`) and the `n_axis`
/// interior cell flux divergences `(F_hi − F_lo) / ds` that
/// [`field_efvm_solver::assemble_viscous_pr_thermal`] contributes along that axis.
#[derive(Clone, Debug, PartialEq)]
pub struct WallNormalColumn {
    /// Coordinate axis along which the column runs (`0`, `1`, or `2`).
    pub axis: usize,
    /// Normal coordinate of each of the `n_axis + 1` faces, lowest first.
    pub face_coords: Vec<f64>,
    /// Solver [`ViscousFaceFlux`] at each of the `n_axis + 1` faces.
    pub face_fluxes: Vec<ViscousFaceFlux>,
    /// Viscous momentum flux divergence `(τ_hi − τ_lo) / ds` for each of the
    /// `n_axis` interior cells.
    pub stress_divergence: Vec<[f64; 3]>,
    /// Viscous energy flux divergence `(E_hi − E_lo) / ds` for each of the
    /// `n_axis` interior cells.
    pub energy_divergence: Vec<f64>,
}

impl WallNormalColumn {
    /// Viscous flux at the low-side domain boundary face (`index 0`).
    #[inline]
    pub fn lo_face(&self) -> ViscousFaceFlux {
        self.face_fluxes[0]
    }

    /// Viscous flux at the high-side domain boundary face (`index n_axis`).
    #[inline]
    pub fn hi_face(&self) -> ViscousFaceFlux {
        *self
            .face_fluxes
            .last()
            .expect("WallNormalColumn has at least one face")
    }
}

/// Precomputed per-cell viscous states and axis coordinates for repeated
/// wall-flux queries on a single snapshot.
///
/// Building this cache runs [`viscous_cell_states_pr`] and
/// [`axis_centre_coords`] once; subsequent [`Self::boundary_face`],
/// [`Self::face_flux`], [`Self::ibm_face_flux`], and
/// [`Self::ibm_face_flux_eos`] calls perform zero heap allocations.
#[derive(Clone, Debug)]
pub struct WallFluxCache {
    cells: Vec<ViscousCellState>,
    coord: Vec<Vec<f64>>,
    model: TransportModel,
    cp_ref: f64,
    walls: HashMap<(usize, usize), WallThermal>,
}

/// Temperature and `(mu, kappa)` of one domain wall face.
#[derive(Clone, Copy, Debug)]
struct WallThermal {
    t: f64,
    transport: (f64, f64),
}

impl WallFluxCache {
    /// Build the cache from conserved state `u` at an explicit Prandtl number.
    ///
    /// Pass `mask = None` on a body-fitted mesh with no immersed boundary, or
    /// `Some(&solid_mask)` when solid cells are present.
    ///
    /// `walls` is the [`WallFaceTemperatures`] resource of the run. Pass `None` only for a
    /// state without isothermal or radiative domain walls, or to compare with an assembly
    /// function that reads the ghosts, such as [`field_efvm_solver::assemble_viscous_pr`].
    pub fn new<M: StructuredMesh, E: Eos + ?Sized>(
        mesh: &M,
        u: &[ConsVar],
        mask: Option<&SolidMask>,
        eos: &E,
        visc: &Viscosity,
        pr: Prandtl,
        walls: Option<&WallFaceTemperatures>,
    ) -> Self {
        let model = TransportModel::from_resources(*visc, pr);
        Self::with_transport(mesh, u, mask, eos, model, walls)
    }

    /// [`Self::new`] for a run with its own [`TransportModel`] resource.
    pub fn with_transport<M: StructuredMesh, E: Eos + ?Sized>(
        mesh: &M,
        u: &[ConsVar],
        mask: Option<&SolidMask>,
        eos: &E,
        model: TransportModel,
        walls: Option<&WallFaceTemperatures>,
    ) -> Self {
        let mut cells =
            viscous_cell_states_pr(mesh, u, mask, eos, &Viscosity::Constant(0.0), model.prandtl);
        for (cell, u) in cells.iter_mut().zip(u) {
            (cell.mu, cell.kappa) = model.eval(cell.t, eos.cp_state(u));
        }
        let walls = walls
            .into_iter()
            .flat_map(|w| w.applied())
            .map(|(face, t)| (face, WallThermal { t, transport: model.eval(t, eos.cp(t)) }))
            .collect();
        Self {
            cells,
            coord: axis_centre_coords(mesh),
            model,
            cp_ref: eos.cp(300.0),
            walls,
        }
    }

    /// Read-only slice of the per-cell [`ViscousCellState`]s (raw indexing).
    #[inline]
    pub fn cells(&self) -> &[ViscousCellState] {
        &self.cells
    }

    /// Per-axis cell-centre coordinates (ghost layers included).
    #[inline]
    pub fn axis_coords(&self) -> &[Vec<f64>] {
        &self.coord
    }

    /// Solver viscous flux across the face between adjacent raw cells `raw_lo`
    /// and `raw_hi` along `axis` (`raw_hi[axis] == raw_lo[axis] + 1`).
    ///
    /// On a domain wall with a known temperature this is the flux at that temperature.
    ///
    /// Allocation-free.
    #[inline]
    pub fn face_flux<M: StructuredMesh>(
        &self,
        mesh: &M,
        axis: usize,
        raw_lo: [usize; 3],
        raw_hi: [usize; 3],
    ) -> ViscousFaceFlux {
        debug_assert!(axis < 3);
        debug_assert_eq!(raw_hi[axis], raw_lo[axis] + 1);
        let c_lo = mesh.idx_raw(raw_lo[0], raw_lo[1], raw_lo[2]);
        let c_hi = mesh.idx_raw(raw_hi[0], raw_hi[1], raw_hi[2]);
        let h = self.coord[axis][raw_hi[axis]] - self.coord[axis][raw_lo[axis]];
        let (mut lo, mut hi) = (self.cells[c_lo], self.cells[c_hi]);
        if let Some(wall) = self.walls.get(&(c_hi, c_lo)) {
            let width = cell_width(mesh, axis, raw_hi[axis]);
            apply_wall_temperature(&mut lo, hi.t, wall.t, h, width, wall.transport);
        } else if let Some(wall) = self.walls.get(&(c_lo, c_hi)) {
            let width = cell_width(mesh, axis, raw_lo[axis]);
            apply_wall_temperature(&mut hi, lo.t, wall.t, h, width, wall.transport);
        }
        viscous_face_flux(axis, &lo, &hi, h)
    }

    /// Solver viscous flux across a face along `axis` where either side may be
    /// an immersed-boundary solid cell, applying
    /// [`viscous_neighbour_thermal_at_stretched`] identically to
    /// [`field_efvm_solver::assemble_viscous_pr_thermal`].
    ///
    /// Allocation-free.
    #[inline]
    pub fn ibm_face_flux<M: StructuredMesh>(
        &self,
        mesh: &M,
        axis: usize,
        raw_lo: [usize; 3],
        raw_hi: [usize; 3],
        mask: &SolidMask,
        solid_thermal: impl Borrow<SolidWallThermal>,
    ) -> ViscousFaceFlux {
        debug_assert!(axis < 3);
        debug_assert_eq!(raw_hi[axis], raw_lo[axis] + 1);
        let c_lo = mesh.idx_raw(raw_lo[0], raw_lo[1], raw_lo[2]);
        let c_hi = mesh.idx_raw(raw_hi[0], raw_hi[1], raw_hi[2]);
        let h = self.coord[axis][raw_hi[axis]] - self.coord[axis][raw_lo[axis]];
        let lo_solid = mask.solid[c_lo];
        let hi_solid = mask.solid[c_hi];
        let solid_thermal = solid_thermal.borrow();
        let eval_wall_transport = |c_solid: usize| -> Option<(f64, f64)> {
            let t_wall = solid_thermal.wall_temperature(c_solid)?;
            Some(self.model.eval(t_wall, self.cp_ref))
        };
        match (lo_solid, hi_solid) {
            (true, false) => {
                let w_fluid = cell_width(mesh, axis, raw_hi[axis]);
                let mut s_lo = viscous_neighbour_thermal_at_stretched(
                    &self.cells[c_hi],
                    &self.cells[c_lo],
                    true,
                    c_lo,
                    solid_thermal,
                    h,
                    w_fluid,
                );
                if let Some((mu_w, kappa_w)) = eval_wall_transport(c_lo) {
                    s_lo.mu = mu_w;
                    s_lo.kappa = kappa_w;
                }
                viscous_face_flux(axis, &s_lo, &self.cells[c_hi], h)
            }
            (false, true) => {
                let w_fluid = cell_width(mesh, axis, raw_lo[axis]);
                let mut s_hi = viscous_neighbour_thermal_at_stretched(
                    &self.cells[c_lo],
                    &self.cells[c_hi],
                    true,
                    c_hi,
                    solid_thermal,
                    h,
                    w_fluid,
                );
                if let Some((mu_w, kappa_w)) = eval_wall_transport(c_hi) {
                    s_hi.mu = mu_w;
                    s_hi.kappa = kappa_w;
                }
                viscous_face_flux(axis, &self.cells[c_lo], &s_hi, h)
            }
            _ => self.face_flux(mesh, axis, raw_lo, raw_hi),
        }
    }

    /// Solver viscous flux across a face along `axis` where either side may be
    /// an immersed-boundary solid cell, evaluating wall-side thermal
    /// conductivity at the prescribed wall temperature `t_wall` via
    /// `eos.cp(t_wall)` for [`SolidWallThermal::Isothermal`] and
    /// [`SolidWallThermal::Field`].
    ///
    /// Unlike [`Self::ibm_face_flux`], which uses `cp_ref = eos.cp(300.0)` for
    /// the wall-side conductivity (which under variable-`c_p(T)` EOS models
    /// such as `ThermallyPerfectGas` or `EquilibriumAir` differs from
    /// `eos.cp(t_wall)` at high wall temperatures), this method evaluates
    /// `k_wall = thermal_conductivity_cp(visc.mu(t_wall), eos.cp(t_wall), pr)`
    /// at the prescribed wall temperature and uses
    /// [`viscous_neighbour_thermal_at_stretched`] so the two-point wall-normal
    /// temperature gradient equals `(T_fluid - t_wall) / (0.5 * w_fluid)` on
    /// both uniform and stretched Cartesian grids (matching
    /// [`field_efvm_solver::assemble_viscous_pr_thermal`]).
    ///
    /// For [`SolidWallThermal::Adiabatic`], [`SolidWallThermal::MovingAdiabatic`],
    /// [`SolidWallThermal::RadiativeEquilibrium`], or non-interface faces, this
    /// behaves identically to [`Self::ibm_face_flux`].
    ///
    /// Allocation-free.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn ibm_face_flux_eos<M: StructuredMesh, E: Eos + ?Sized>(
        &self,
        mesh: &M,
        axis: usize,
        raw_lo: [usize; 3],
        raw_hi: [usize; 3],
        mask: &SolidMask,
        solid_thermal: impl Borrow<SolidWallThermal>,
        eos: &E,
    ) -> ViscousFaceFlux {
        debug_assert!(axis < 3);
        debug_assert_eq!(raw_hi[axis], raw_lo[axis] + 1);
        let solid_thermal = solid_thermal.borrow();
        let c_lo = mesh.idx_raw(raw_lo[0], raw_lo[1], raw_lo[2]);
        let c_hi = mesh.idx_raw(raw_hi[0], raw_hi[1], raw_hi[2]);
        let h = self.coord[axis][raw_hi[axis]] - self.coord[axis][raw_lo[axis]];
        let lo_solid = mask.solid[c_lo];
        let hi_solid = mask.solid[c_hi];
        match (lo_solid, hi_solid) {
            (true, false) => {
                let w_fluid = cell_width(mesh, axis, raw_hi[axis]);
                let mut s_lo = viscous_neighbour_thermal_at_stretched(
                    &self.cells[c_hi],
                    &self.cells[c_lo],
                    true,
                    c_lo,
                    solid_thermal,
                    h,
                    w_fluid,
                );
                if let Some(t_wall) = solid_thermal.wall_temperature(c_lo) {
                    let mut s_hi = self.cells[c_hi];
                    let (mu_w, kappa_w) = self.model.eval(t_wall, eos.cp(t_wall));
                    s_lo.mu = mu_w;
                    s_lo.kappa = kappa_w;
                    s_hi.kappa = kappa_w;
                    viscous_face_flux(axis, &s_lo, &s_hi, h)
                } else {
                    viscous_face_flux(axis, &s_lo, &self.cells[c_hi], h)
                }
            }
            (false, true) => {
                let w_fluid = cell_width(mesh, axis, raw_lo[axis]);
                let mut s_hi = viscous_neighbour_thermal_at_stretched(
                    &self.cells[c_lo],
                    &self.cells[c_hi],
                    true,
                    c_hi,
                    solid_thermal,
                    h,
                    w_fluid,
                );
                if let Some(t_wall) = solid_thermal.wall_temperature(c_hi) {
                    let mut s_lo = self.cells[c_lo];
                    let (mu_w, kappa_w) = self.model.eval(t_wall, eos.cp(t_wall));
                    s_hi.mu = mu_w;
                    s_hi.kappa = kappa_w;
                    s_lo.kappa = kappa_w;
                    viscous_face_flux(axis, &s_lo, &s_hi, h)
                } else {
                    viscous_face_flux(axis, &self.cells[c_lo], &s_hi, h)
                }
            }
            _ => self.face_flux(mesh, axis, raw_lo, raw_hi),
        }
    }

    /// Extract the viscous wall flux at one boundary face on `side` at
    /// transverse interior indices `(t0, t1)`.
    ///
    /// Allocation-free.
    pub fn boundary_face<M: StructuredMesh>(
        &self,
        mesh: &M,
        side: BoundarySide,
        t0: usize,
        t1: usize,
    ) -> WallFaceSample {
        let dims = mesh.dims();
        let ng = mesh.n_ghost();
        let (axis, is_lo, a0, a1) = side_axes(side);
        debug_assert!(t0 < dims[a0] && t1 < dims[a1]);

        let (r_lo, r_hi, r_interior) = if is_lo {
            (ng - 1, ng, ng)
        } else {
            (ng + dims[axis] - 1, ng + dims[axis], ng + dims[axis] - 1)
        };

        let mut raw_lo = [0usize; 3];
        raw_lo[axis] = r_lo;
        raw_lo[a0] = t0 + ng;
        raw_lo[a1] = t1 + ng;

        let mut raw_hi = raw_lo;
        raw_hi[axis] = r_hi;

        let mut raw_int = raw_lo;
        raw_int[axis] = r_interior;

        let c_int = mesh.idx_raw(raw_int[0], raw_int[1], raw_int[2]);
        let mut position = mesh.cell_centroid(c_int);
        position[axis] += if is_lo {
            -0.5 * mesh.spacing(axis, 0)
        } else {
            0.5 * mesh.spacing(axis, dims[axis] - 1)
        };

        let spacing_normal = self.coord[axis][r_hi] - self.coord[axis][r_lo];
        let area = mesh.spacing(a0, t0) * mesh.spacing(a1, t1);
        let flux = self.face_flux(mesh, axis, raw_lo, raw_hi);

        WallFaceSample {
            side,
            position,
            area,
            spacing_normal,
            flux,
        }
    }

    /// Extract the viscous wall flux across every face of domain boundary
    /// `side` into a structure-of-arrays [`BoundaryWallFlux`].
    pub fn boundary_profile<M: StructuredMesh>(
        &self,
        mesh: &M,
        side: BoundarySide,
    ) -> BoundaryWallFlux {
        let dims = mesh.dims();
        let (_, _, a0, a1) = side_axes(side);
        let n0 = dims[a0];
        let n1 = dims[a1];
        let total = n0 * n1;

        let mut positions = Vec::with_capacity(total);
        let mut areas = Vec::with_capacity(total);
        let mut spacings_normal = Vec::with_capacity(total);
        let mut fluxes = Vec::with_capacity(total);
        let mut heat_into_wall = Vec::with_capacity(total);
        let mut shear_magnitude = Vec::with_capacity(total);

        for t1 in 0..n1 {
            for t0 in 0..n0 {
                let s = self.boundary_face(mesh, side, t0, t1);
                positions.push(s.position);
                areas.push(s.area);
                spacings_normal.push(s.spacing_normal);
                fluxes.push(s.flux);
                heat_into_wall.push(s.heat_into_wall());
                shear_magnitude.push(s.shear_magnitude());
            }
        }

        BoundaryWallFlux {
            side,
            n0,
            n1,
            positions,
            areas,
            spacings_normal,
            fluxes,
            heat_into_wall,
            shear_magnitude,
        }
    }

    /// Extract the full wall-normal column of `n_axis + 1` viscous face fluxes
    /// and `n_axis` cell flux divergences along `axis` at fixed transverse
    /// interior indices `(t0, t1)`.
    ///
    /// When `mask` is `Some`, fluid↔solid faces are evaluated with
    /// [`viscous_neighbour_thermal_at_stretched`] using `solid_thermal`, and
    /// solid cells report zero divergence (matching
    /// [`field_efvm_solver::assemble_viscous_pr_thermal`]).
    pub fn normal_column<M: StructuredMesh>(
        &self,
        mesh: &M,
        axis: usize,
        t0: usize,
        t1: usize,
        mask: Option<&SolidMask>,
        solid_thermal: impl Borrow<SolidWallThermal>,
    ) -> WallNormalColumn {
        let solid_thermal = solid_thermal.borrow();
        let dims = mesh.dims();
        let ng = mesh.n_ghost();
        let (a0, a1) = transverse_axes(axis);
        let n = dims[axis];
        debug_assert!(t0 < dims[a0] && t1 < dims[a1]);

        let mut face_coords = Vec::with_capacity(n + 1);
        let mut face_fluxes = Vec::with_capacity(n + 1);

        let mut raw_lo = [0usize; 3];
        raw_lo[a0] = t0 + ng;
        raw_lo[a1] = t1 + ng;
        let mut raw_hi = raw_lo;

        for f in 0..=n {
            let r_lo = f + ng - 1;
            let r_hi = f + ng;
            raw_lo[axis] = r_lo;
            raw_hi[axis] = r_hi;
            let face_coord = if f < n {
                self.coord[axis][r_hi] - 0.5 * mesh.spacing(axis, f)
            } else if n > 0 {
                self.coord[axis][r_lo] + 0.5 * mesh.spacing(axis, n - 1)
            } else {
                0.5 * (self.coord[axis][r_lo] + self.coord[axis][r_hi])
            };
            face_coords.push(face_coord);
            let flux = match mask {
                Some(m) => self.ibm_face_flux(mesh, axis, raw_lo, raw_hi, m, solid_thermal),
                None => self.face_flux(mesh, axis, raw_lo, raw_hi),
            };
            face_fluxes.push(flux);
        }

        let mut stress_divergence = Vec::with_capacity(n);
        let mut energy_divergence = Vec::with_capacity(n);
        let mut raw_c = raw_lo;
        for idx in 0..n {
            raw_c[axis] = idx + ng;
            let c = mesh.idx_raw(raw_c[0], raw_c[1], raw_c[2]);
            if mask.is_some_and(|m| m.solid[c]) {
                stress_divergence.push([0.0; 3]);
                energy_divergence.push(0.0);
                continue;
            }
            let inv_w = 1.0 / mesh.spacing(axis, idx);
            let f_lo = face_fluxes[idx];
            let f_hi = face_fluxes[idx + 1];
            stress_divergence.push([
                (f_hi.stress[0] - f_lo.stress[0]) * inv_w,
                (f_hi.stress[1] - f_lo.stress[1]) * inv_w,
                (f_hi.stress[2] - f_lo.stress[2]) * inv_w,
            ]);
            energy_divergence.push((f_hi.energy - f_lo.energy) * inv_w);
        }

        WallNormalColumn {
            axis,
            face_coords,
            face_fluxes,
            stress_divergence,
            energy_divergence,
        }
    }
}

/// One-shot convenience wrapper: build a [`WallFluxCache`] and extract the full
/// [`BoundaryWallFlux`] profile on `side`.
///
/// If you need more than one boundary or additional column queries on the same
/// snapshot, build [`WallFluxCache::new`] once and call
/// [`WallFluxCache::boundary_profile`] on it instead.
#[allow(clippy::too_many_arguments)]
pub fn extract_boundary_wall_flux<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
    walls: Option<&WallFaceTemperatures>,
    side: BoundarySide,
) -> BoundaryWallFlux {
    WallFluxCache::new(mesh, u, mask, eos, visc, pr, walls).boundary_profile(mesh, side)
}

/// One-shot convenience wrapper: build a [`WallFluxCache`] and extract a
/// [`WallNormalColumn`] along `axis` at transverse indices `(t0, t1)`.
#[allow(clippy::too_many_arguments)]
pub fn extract_wall_normal_column<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    u: &[ConsVar],
    mask: Option<&SolidMask>,
    eos: &E,
    visc: &Viscosity,
    pr: Prandtl,
    walls: Option<&WallFaceTemperatures>,
    solid_thermal: impl Borrow<SolidWallThermal>,
    axis: usize,
    t0: usize,
    t1: usize,
) -> WallNormalColumn {
    WallFluxCache::new(mesh, u, mask, eos, visc, pr, walls)
        .normal_column(mesh, axis, t0, t1, mask, solid_thermal)
}
