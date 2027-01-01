//! Sharp-interface ghost-cell immersed boundary method (Mittal & Iaccarino 2005),
//! ported from `toy_cfd::ibm` onto the FIELD substrate.
//!
//! The solid is represented by a registered [`SolidMask`] (`#[forward] Vec<bool>`,
//! so it halo-exchanges like any other field). Each substep, for every solid cell
//! adjacent to fluid, the fluid state at the **image point** (the reflection of
//! the cell center across the surface) is trilinearly sampled and mirrored back so
//! the wall BC (no-slip, adiabatic, zero-pressure-gradient) holds at the surface
//! midpoint. The regular flux at fluid↔solid faces then reproduces the wall.
//!
//! This is the dev_field_efvm analog of a DIRT wall/contact plugin: pure physics over
//! the substrate's mesh + fields. Geometry is pluggable; an analytic [`Cylinder`]
//! ships here (the `cylinder_drag_validation` case); FSI-coupled spheres from the
//! particle stack are the future `grass_multi` story. Arbitrary closed
//! triangulated surfaces (STL) plug in through [`mesh_body`]: [`MeshBody`] wraps
//! FIELD's `field_geom::MeshSdf` as a [`Body`] for the cut-cell metrics, and
//! [`MeshIbmPlugin`] installs it in the ghost-cell scheme.
//!
//! Scope (this pass): the core ghost-cell mechanism + mask + cylinder geometry.
//! Surface-marker drag integration (toy-cfd's `compute_*_wall_loadings`) is the
//! remaining diagnostic layer.

use std::borrow::Borrow;

use field_efvm_eos::{
    thermal_conductivity_cp, Eos, EosResource, Prandtl, TransportModel, Viscosity,
};
pub use field_efvm_eos::{
    solve_radiative_equilibrium_detailed, solve_radiative_equilibrium_temperature,
    RadiativeEqSolveResult, STEFAN_BOLTZMANN,
};
use field_efvm_boundary::BoundaryRegistry;
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask};
pub use field_efvm_state::SolidWallThermal;
pub use grass_mpi;
use field_core::{
    halo_exchange_forward, register_field_data, FieldRegistry, MeshScheduleSet, StructuredMesh,
    UniformMesh, Vec3,
};
use grass_mpi::{CommBackend, CommResource};
use grass_app::prelude::*;
use grass_scheduler::{Local, Res, ResMut};

mod force_sum;
pub use force_sum::{markers_sampled_by_rank, MarkerError};
use force_sum::{at_domain_edge, markers_sampled_at, sum_vec, within_a_cell, Span};

mod reach;
pub use reach::wrapped_axes;
use reach::{for_each_wall_face, WallFace};
use reach::{refuse_unreachable_samples, wrap_index};

mod seam_fill;
pub use seam_fill::SeamFill;

mod cutcell;
pub use cutcell::{Body, CutCellMetrics, Sphere};

pub mod sphere;
pub use sphere::{sphere_markers, SphereBodies, SphereBody, SphereIbmPlugin, SphereMarkerCfg};

pub mod plane_box;
pub use plane_box::{AxisBox, BoxIbmPlugin, BoxesResource, Plane, PlaneIbmPlugin, PlanesResource};

pub mod mesh_body;
pub use field_geom;
pub use mesh_body::{MeshBodiesResource, MeshBody, MeshBodyError, MeshIbmPlugin};

pub mod coupling;
pub use coupling::{
    beta_gidaspow, cd_clift_grace_weber, cd_schiller_naumann, drag_force_from_beta,
    sphere_drag_force, terminal_velocity, terminal_velocity_stokes, InterphaseForces,
    ParticleKinematics, ParticleSet,
};

pub mod surface_sampler;
pub use surface_sampler::{
    collect_cylinder_staircase_faces, extract_azimuthal_profile,
    extract_azimuthal_profile_with_wall_temp, extract_surface_profile,
    extract_surface_profile_with_wall_temp, find_surface_along_ray,
    sample_cylinder_surface_at_angle, sample_fluid_trilinear, sample_surface_point,
    uniform_angles_rad, AzimuthalPlane, CurvedBodySdf, StaircaseFaceSample, SurfaceProfile,
    SurfaceSample, SurfaceSamplerContext,
};

pub mod moving_body;
pub use moving_body::{
    FreshCellPolicy, IbmBudget, MovingBodies, MovingBodyIbmPlugin, MovingRigidBody,
    PrescribedMotion, RigidBodyShape, RigidPose,
};

pub mod moving_nozzle;
pub use moving_nozzle::{
    annulus_interval_area_fraction, circle_rect_intersection_area, interval_overlap, MovingNozzle,
    MovingNozzleCells, MovingNozzles, NozzleGhostInfo, NozzleStateSpec,
};

pub mod thermal_blowing;
pub use thermal_blowing::{
    build_blowing_surface_cells, build_blowing_surface_cells_from_sdf,
    compute_blowing_area_scale, compute_blowing_source_totals, compute_cfd_mass_balance,
    BlowingCellInfo, BlowingSourceTotals, BlowingSurfaceCells, CfdMassBalance,
    FieldValuedBlowingIbmPlugin, FieldValuedBlowingIbmPluginFor, MassBalanceConfig,
    SurfaceBlowingPatch, SurfacePatchNode, SurfaceThermalBlowingField, SurfaceThermalBlowingState,
};

pub mod sealed_wall;
pub use sealed_wall::{SealedBodyWallPlugin, SealedBodyWalls};

pub mod wall_flux;
pub use wall_flux::{
    correct_solid_wall_inviscid_flux, exact_wall_pressure, impermeable_wall_inviscid_flux,
    SolidWallInviscidFluxPlugin, SolidWallInviscidFluxPluginFor,
};

/// Policy for computing the solid ghost-cell temperature `T_g` from the wall
/// temperature `T_w` and image-point fluid temperature `T_i` for
/// [`SolidWallThermal::RadiativeEquilibrium`].
///
/// Installed as an optional GRASS resource. When absent, `apply_ibm_ghost_bc`
/// defaults to [`GhostTemperatureMirror::Linear`] with `min_ratio = 0.1`.
/// Note that [`SolidWallThermal::Isothermal`] and [`SolidWallThermal::Field`]
/// decouple inviscid ghost reflection (`rho_g = rho_i`, `T_g = T_i`, `p_g = p_i`)
/// from viscous isothermal face conduction (`T_face = T_w` in `field_efvm_solver`),
/// so they do not mirror `T_g` into the inviscid ghost state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GhostTemperatureMirror {
    /// Second-order linear reflection `T_g = max(2 * T_w - T_i, min_ratio * T_w)`.
    Linear { min_ratio: f64 },
    /// First-order clamping `T_g = max(T_w, t_floor)`. Prevents extreme ghost
    /// density spikes (`rho_g = rho_i * T_i / T_g`) on coarse Cartesian IBM
    /// grids when `T_w << T_i`.
    FirstOrder { t_floor: f64 },
}

impl Default for GhostTemperatureMirror {
    fn default() -> Self {
        Self::Linear { min_ratio: 0.1 }
    }
}

impl GhostTemperatureMirror {
    /// Second-order linear reflection with the standard `0.1 * T_w` floor.
    pub const fn linear(min_ratio: f64) -> Self {
        Self::Linear { min_ratio }
    }

    /// First-order ghost temperature `max(T_w, t_floor)`.
    pub const fn first_order(t_floor: f64) -> Self {
        Self::FirstOrder { t_floor }
    }

    /// Compute the mirrored solid ghost-cell temperature `T_g` (K).
    #[inline]
    pub fn ghost_temperature(self, t_wall: f64, t_image: f64) -> f64 {
        match self {
            Self::Linear { min_ratio } => (2.0 * t_wall - t_image).max(min_ratio * t_wall),
            Self::FirstOrder { t_floor } => t_wall.max(t_floor),
        }
    }
}

// ─── Ghost-cell metadata ─────────────────────────────────────────────────────

/// Per-ghost-cell IBM metadata, recomputed when the geometry moves.
#[derive(Debug, Clone, Copy, Default)]
pub struct IbmGhostInfo {
    pub cell_center: Vec3,
    pub image_point: Vec3,
    pub normal: Vec3,
    pub body_id: u32,
    /// Surface velocity (0 for a static body; `u_body + ω×r` for a moving one).
    pub wall_velocity: Vec3,
}

/// Velocity boundary condition enforced by the ghost-cell IBM mirror.
///
/// Default (and when absent) is [`SolidWallVelocity::NoSlip`], reflecting all
/// velocity components (`u_g = 2 u_w - u_i`). For inviscid Euler walls, insert
/// [`SolidWallVelocity::Slip`] to reflect only the normal component
/// (`u_g = u_i - 2 ((u_i - u_w) · n) n`) and preserve tangential velocity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SolidWallVelocity {
    #[default]
    NoSlip,
    Slip,
}

/// The active solid ghost cells: `(cell_index, info)`.
#[derive(Debug, Default, Clone)]
pub struct IbmGhostCells {
    pub cells: Vec<(usize, IbmGhostInfo)>,
}

// ─── Cylinder geometry ───────────────────────────────────────────────────────

/// Z-aligned cylinder; center in the xy-plane, infinite in z (trimmed by the mesh).
#[derive(Clone, Copy, Debug)]
pub struct Cylinder {
    pub center_xy: [f64; 2],
    pub radius: f64,
}

impl Cylinder {
    /// Signed distance to the surface (negative inside).
    #[inline]
    pub fn signed_distance(&self, p: Vec3) -> f64 {
        let dx = p[0] - self.center_xy[0];
        let dy = p[1] - self.center_xy[1];
        (dx * dx + dy * dy).sqrt() - self.radius
    }
    /// Outward unit normal at the surface projection of `p`.
    #[inline]
    pub fn normal(&self, p: Vec3) -> Vec3 {
        let dx = p[0] - self.center_xy[0];
        let dy = p[1] - self.center_xy[1];
        let r = (dx * dx + dy * dy).sqrt();
        if r < 1e-12 {
            [1.0, 0.0, 0.0]
        } else {
            [dx / r, dy / r, 0.0]
        }
    }
}

/// All cylinders in the domain.
#[derive(Clone, Default, Debug)]
pub struct CylindersResource(pub Vec<Cylinder>);

/// The stagnant (zero-velocity) and ambient (freestream) states a cell takes when
/// it flips solid↔fluid.
#[derive(Clone, Copy, Debug)]
pub struct MaskConsts {
    pub stagnant: ConsVar,
    pub ambient: ConsVar,
}

// ─── Image-point sampling ────────────────────────────────────────────────────

/// Trilinear interpolation of primitives at `point` from the 8 bracketing cells,
/// dropping solid / zero-density cells and renormalizing. `None` if the point is
/// off-rank or every bracketing cell is unusable.
fn sample_trilinear<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    point: Vec3,
) -> Option<PrimVar> {
    sample_trilinear_from(mesh, state, mask, eos, point, |[i, j, k]| mesh.idx_raw(i, j, k))
}

/// [`sample_trilinear`] that reads the state of raw cell `ijk` at index `cell(ijk)`.
fn sample_trilinear_from<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    point: Vec3,
    cell: impl Fn([usize; 3]) -> usize,
) -> Option<PrimVar> {
    let mut acc = [0.0f64; 6];
    let mut total_w = 0.0f64;
    for_each_sampled_cell(mesh, state, mask, point, cell, |_, u, w| {
        let p = eos.cons_to_prim(u);
        acc[0] += w * p.rho;
        acc[1] += w * p.u;
        acc[2] += w * p.v;
        acc[3] += w * p.w;
        acc[4] += w * p.p;
        acc[5] += w * p.t;
        total_w += w;
    })?;
    if total_w < 1e-12 {
        return None;
    }
    let inv = 1.0 / total_w;
    Some(PrimVar::new(acc[0] * inv, acc[1] * inv, acc[2] * inv, acc[3] * inv, acc[4] * inv, acc[5] * inv))
}

/// Calls `f` with the raw index, state and weight of each usable cell that
/// [`sample_trilinear_from`] takes for `point`. `None` if the point is off-rank.
fn for_each_sampled_cell<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    point: Vec3,
    cell: impl Fn([usize; 3]) -> usize,
    mut f: impl FnMut([usize; 3], &ConsVar, f64),
) -> Option<()> {
    let (lo, t) = mesh.locate(point)?;
    for di in 0..2 {
        let wx = if di == 0 { 1.0 - t[0] } else { t[0] };
        for dj in 0..2 {
            let wy = if dj == 0 { 1.0 - t[1] } else { t[1] };
            for dk in 0..2 {
                let wz = if dk == 0 { 1.0 - t[2] } else { t[2] };
                let ijk = [lo[0] + di, lo[1] + dj, lo[2] + dk];
                let c = cell(ijk);
                if mask.solid[c] {
                    continue;
                }
                let u = &state.u[c];
                // Skip uninitialized corner-halo cells (ρ=0 → cons_to_prim NaN)
                // and any non-finite state; treat them as solid for sampling.
                if !u.rho.is_finite() || u.rho <= 0.0 {
                    continue;
                }
                f(ijk, u, wx * wy * wz);
            }
        }
    }
    Some(())
}

/// Width of the raw cell `r` on `axis`, also in the ghost layers.
fn raw_width<M: StructuredMesh>(mesh: &M, axis: usize, r: usize) -> f64 {
    let centre = |r: usize| {
        let mut ijk = [mesh.n_ghost(); 3];
        ijk[axis] = r;
        mesh.cell_centroid(mesh.idx_raw(ijk[0], ijk[1], ijk[2]))[axis]
    };
    let (first, last) = (mesh.n_ghost(), mesh.n_ghost() + mesh.dims()[axis] - 1);
    // Cells touch, so two widths give twice the distance of their centres.
    let mut at = r.clamp(first, last);
    let mut width = mesh.spacing(axis, at - first);
    while at != r {
        let next = if r > at { at + 1 } else { at - 1 };
        width = 2.0 * (centre(next) - centre(at)).abs() - width;
        at = next;
    }
    width
}

/// Moves the velocity along the wall of `image`, the gas that [`sample_trilinear`] found at
/// the image point of `info`, to the distance of the image point from the wall.
///
/// Sampling drops solid cells. Where the solid cell is narrower than the gas cells, the image
/// point lies between the wall and the first gas centre, and the sample belongs to that
/// centre, which is too far out: the friction would be too large, by 13 % for widths in the
/// ratio 1.3. The velocity is linear between the wall and the sample, so it is scaled by the
/// ratio of the distances, but never by more than the ratio of the cell widths. A uniform grid
/// therefore keeps its sample bit for bit, and so does a wall whose solid cells are wider.
///
/// An [`SolidWallThermal::Adiabatic`] wall keeps its sample too: its friction does not come from
/// the mirror.
///
/// The velocity normal to the wall stays, because the mirror must cancel the one of the gas
/// cell, or mass would pass the wall.
pub(crate) fn image_at_wall_distance<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    info: &IbmGhostInfo,
    wall_thermal: &SolidWallThermal,
    image: &mut PrimVar,
) {
    if matches!(wall_thermal, SolidWallThermal::Adiabatic) {
        return;
    }
    let Some((lo, t)) = mesh.locate(info.cell_center) else { return };
    let dot = |a: Vec3, b: Vec3| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let n = info.normal;
    let width = |ijk: [usize; 3]| -> f64 {
        (0..3).map(|a| n[a].abs() * raw_width(mesh, a, ijk[a])).sum()
    };
    let (mut total, mut centre, mut width_gas) = (0.0, 0.0, 0.0);
    let index = |[i, j, k]: [usize; 3]| mesh.idx_raw(i, j, k);
    for_each_sampled_cell(mesh, state, mask, info.image_point, index, |ijk, _, w| {
        let x = mesh.cell_centroid(index(ijk));
        let from_image = [0, 1, 2].map(|a| x[a] - info.image_point[a]);
        total += w;
        centre += w * dot(from_image, n);
        width_gas += w * width(ijk);
    });
    if !(total >= 1e-12) {
        return;
    }
    let to_image = [0, 1, 2].map(|a| 0.5 * (info.image_point[a] - info.cell_center[a]));
    let distance = dot(to_image, n);
    let sampled = distance + centre / total;
    if !(distance > 0.0 && sampled > distance) {
        return;
    }
    let own = [0, 1, 2].map(|a| lo[a] + usize::from(t[a] > 0.5));
    let scale = (distance / sampled).max(width(own) * total / width_gas);
    // The widths of a uniform grid differ by round-off.
    if scale > 1.0 - 1e-9 {
        return;
    }
    let uw = info.wall_velocity;
    let slip = [image.u - uw[0], image.v - uw[1], image.w - uw[2]];
    let normal = dot(slip, n);
    let moved = [0, 1, 2].map(|a| uw[a] + normal * n[a] + scale * (slip[a] - normal * n[a]));
    [image.u, image.v, image.w] = moved;
}

// ─── Systems ─────────────────────────────────────────────────────────────────

/// Fallback fluid sampler for a solid ghost cell whose exact image-point
/// trilinear stencil returned `None` (e.g., when a cell center sits within
/// `~1e-12` of the curved surface on a stretched grid so `image_point ≈ cell_center`,
/// or when `image_point` steps across a domain edge).
///
/// First retries trilinear sampling pushed outward by half the local directional
/// cell width along `info.normal`; if that still yields `None`, averages all
/// valid fluid cells in the 8-cell bracket of `info.cell_center`.
fn sample_ghost_fallback<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    info: &IbmGhostInfo,
) -> Option<PrimVar> {
    let (lo, _) = mesh.locate(info.cell_center)?;
    let ng = mesh.n_ghost();
    let dims = mesh.dims();
    let loc_spacing = |axis: usize| -> f64 {
        let idx_int = lo[axis].saturating_sub(ng).min(dims[axis].saturating_sub(1));
        mesh.spacing(axis, idx_int)
    };
    let h_local = info.normal[0].abs() * loc_spacing(0)
        + info.normal[1].abs() * loc_spacing(1)
        + info.normal[2].abs() * loc_spacing(2);
    if h_local > 0.0 {
        let nudged = [
            info.cell_center[0] + 0.5 * h_local * info.normal[0],
            info.cell_center[1] + 0.5 * h_local * info.normal[1],
            info.cell_center[2] + 0.5 * h_local * info.normal[2],
        ];
        if let Some(p) = sample_trilinear(mesh, state, mask, eos, nudged) {
            return Some(p);
        }
    }
    let mut acc = [0.0f64; 6];
    let mut count = 0usize;
    for di in 0..2 {
        for dj in 0..2 {
            for dk in 0..2 {
                let c = mesh.idx_raw(lo[0] + di, lo[1] + dj, lo[2] + dk);
                if mask.solid[c] {
                    continue;
                }
                let u = &state.u[c];
                if !u.rho.is_finite() || u.rho <= 0.0 {
                    continue;
                }
                let p = eos.cons_to_prim(u);
                if !p.p.is_finite() || !p.t.is_finite() {
                    continue;
                }
                acc[0] += p.rho;
                acc[1] += p.u;
                acc[2] += p.v;
                acc[3] += p.w;
                acc[4] += p.p;
                acc[5] += p.t;
                count += 1;
            }
        }
    }
    if count == 0 {
        return None;
    }
    let inv = 1.0 / count as f64;
    Some(PrimVar::new(
        acc[0] * inv,
        acc[1] * inv,
        acc[2] * inv,
        acc[3] * inv,
        acc[4] * inv,
        acc[5] * inv,
    ))
}

/// Calls `f` with each owned cell, or with each cell of the padded box if `halo`.
fn for_each_mask_cell<M: StructuredMesh>(mesh: &M, halo: bool, mut f: impl FnMut(usize)) {
    let (lo, [ni, nj, nk]) = if halo {
        (0, mesh.total_dims())
    } else {
        let ng = mesh.n_ghost();
        (ng, mesh.dims().map(|n| n + ng))
    };
    for k in lo..nk {
        for j in lo..nj {
            for i in lo..ni {
                f(mesh.idx_raw(i, j, k));
            }
        }
    }
}

/// `PostSetup`: marks the cells inside the bodies, so that the first CFL check
/// skips them whatever the plugin order, and gives the halo cells their owners' flags.
/// Leaves the state to [`refresh_mask`], because an initial condition may still be
/// written after this.
pub(crate) fn mark_solid<M: StructuredMesh>(
    mesh: &M,
    reg: &FieldRegistry,
    comm: &CommResource,
    halo: bool,
    inside: impl Fn(Vec3) -> bool,
) {
    let mut mask = reg.expect_mut::<SolidMask>("SolidMask not registered");
    for_each_mask_cell(mesh, halo, |c| mask.solid[c] = inside(mesh.cell_centroid(c)));
    SeamFill::default().fill(mesh, &mut *mask, &*comm.0);
}

/// What a body's mask system keeps between calls.
#[derive(Default)]
pub(crate) struct MaskMemory {
    seeded: bool,
    fill: SeamFill,
}

/// `PreHalo`: updates the mask and gives each cell that flips the stagnant or ambient
/// state. The first call gives every solid cell the stagnant state.
///
/// Not in `Setup`: the time step computed there needs the mask that the state belongs to, and
/// would depend on the order of the plugins.
///
/// Ends with the owners' flags in the halo cells, because the ghost-cell systems
/// that follow treat a solid cell with a fluid neighbour as a wall cell.
pub(crate) fn refresh_mask<M: StructuredMesh>(
    mesh: &M,
    reg: &FieldRegistry,
    comm: &CommResource,
    consts: &MaskConsts,
    memory: &mut MaskMemory,
    halo: bool,
    inside: impl Fn(Vec3) -> bool,
) {
    let mut mask = reg.expect_mut::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for_each_mask_cell(mesh, halo, |c| {
        let solid = inside(mesh.cell_centroid(c));
        let was = mask.solid[c];
        if solid && !(was && memory.seeded) {
            state.u[c] = consts.stagnant;
            state.rhs[c] = ConsVar::ZERO;
        } else if !solid && was {
            state.u[c] = consts.ambient;
            state.rhs[c] = ConsVar::ZERO;
        }
        mask.solid[c] = solid;
    });
    memory.fill.fill(mesh, &mut *mask, &*comm.0);
    memory.seeded = true;
}

fn mark_cylinders<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    cyls: Res<CylindersResource>,
) {
    mark_solid(&*mesh, &reg, &comm, true, |x| cyls.0.iter().any(|cy| cy.signed_distance(x) < 0.0));
}

/// `PreHalo`: [`refresh_mask`] for the cylinders.
///
/// Sweeps the whole padded box (including physical-boundary ghost bands such
/// as the `±z` slabs of a 2-D `nk == 1` mesh or an outflow plane intersecting a
/// forebody cylinder) so buried interior solid cells are not falsely flagged as
/// fluid-adjacent across `±z` ghost faces.
fn refresh_cylinder_mask<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    cyls: Res<CylindersResource>,
    consts: Res<MaskConsts>,
    mut memory: Local<MaskMemory>,
) {
    refresh_mask(&*mesh, &reg, &comm, &consts, &mut memory, true, |x| {
        cyls.0.iter().any(|cy| cy.signed_distance(x) < 0.0)
    });
}

/// `PreHalo`: (re)build the ghost-cell list — solid cells with ≥1 fluid neighbor,
/// with the image point reflected across the nearest cylinder surface.
fn compute_cylinder_ghosts<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    cyls: Res<CylindersResource>,
    mut ghosts: ResMut<IbmGhostCells>,
) {
    ghosts.cells.clear();
    if cyls.0.is_empty() {
        return;
    }
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let ng = mesh.n_ghost();
    let [ni, nj, nk] = mesh.dims();
    for k in 0..nk {
        let kr = k + ng;
        for j in 0..nj {
            let jr = j + ng;
            for i in 0..ni {
                let ir = i + ng;
                let c = mesh.idx_raw(ir, jr, kr);
                if !mask.solid[c] {
                    continue;
                }
                let nbrs = [
                    mesh.idx_raw(ir + 1, jr, kr),
                    mesh.idx_raw(ir - 1, jr, kr),
                    mesh.idx_raw(ir, jr + 1, kr),
                    mesh.idx_raw(ir, jr - 1, kr),
                    mesh.idx_raw(ir, jr, kr + 1),
                    mesh.idx_raw(ir, jr, kr - 1),
                ];
                if !nbrs.iter().any(|&n| !mask.solid[n]) {
                    continue; // fully buried — no ghost needed
                }
                let cc = mesh.cell_centroid(c);
                let mut best_abs = f64::MAX;
                let mut best_signed = 0.0;
                let mut best_normal = [1.0, 0.0, 0.0];
                let mut best_body = 0u32;
                for (bid, cy) in cyls.0.iter().enumerate() {
                    let s = cy.signed_distance(cc);
                    if s.abs() < best_abs {
                        best_abs = s.abs();
                        best_signed = s;
                        best_normal = cy.normal(cc);
                        best_body = bid as u32;
                    }
                }
                let push = 2.0 * (-best_signed); // outward, into the fluid
                let image_point = [
                    cc[0] + push * best_normal[0],
                    cc[1] + push * best_normal[1],
                    cc[2] + push * best_normal[2],
                ];
                ghosts.cells.push((
                    c,
                    IbmGhostInfo {
                        cell_center: cc,
                        image_point,
                        normal: best_normal,
                        body_id: best_body,
                        wall_velocity: [0.0; 3],
                    },
                ));
            }
        }
    }
}

/// `PreFlux`: the per-substep inviscid ghost mirror. For each solid ghost cell,
/// sample the fluid at the image point and write the mirrored state
/// (`u_g = 2 u_wall − u_i`, `rho_g = rho_i`, `p_g = p_i`, `T_g = T_i`).
///
/// Thermal treatment is governed by the optional [`SolidWallThermal`] resource:
/// - `Adiabatic` (or absent): `T_g = T_i`, `rho_g = rho_i`, `p_g = p_i`.
/// - `Isothermal(t_wall)`: also keeps the inviscid ghost state density- and
///   temperature-symmetric (`rho_g = rho_i`, `T_g = T_i`, `p_g = p_i`).
///   Decoupling the inviscid ghost mirror from viscous wall conduction
///   gives zero inviscid mass flux at a flat wall on cell faces (a curved body needs
///   [`SealedBodyWallPlugin`]) and prevents cold hypersonic walls (`T_i > 2 T_w`) from
///   clamping `T_g` and injecting artificial high-density ghost states into
///   the inviscid flux. Isothermal wall heat conduction (`T_face = T_w`) is
///   enforced directly in `field_efvm_solver::viscous_neighbour_thermal` /
///   `assemble_viscous_pr_thermal` (and `axisym_viscous`).
/// - `RadiativeEquilibrium { emissivity, t_ambient }`: solves
///   `(k / dn_wall) (T_i - T_w) = emissivity * sigma * (T_w^4 - t_ambient^4)`
///   via damped Newton (`dn_wall = 0.5 * ||image_point - cell_center||`) and
///   reflects `T_g = max(2 T_w - T_i, 0.1 T_w)` at zero normal pressure gradient.
/// - `Field(t_field)`: same decoupled inviscid reflection as `Isothermal`
///   (`rho_g = rho_i`, `T_g = T_i`, `p_g = p_i`) after validating that each
///   active solid ghost cell's `t_wall = t_field[cell_idx]` is positive and
///   finite; viscous conduction enforces `T_face = t_field[cell_idx]` in
///   `field_efvm_solver`.
#[allow(clippy::too_many_arguments)]
fn apply_ibm_ghost_bc<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    ghosts: Res<IbmGhostCells>,
    eos: Res<EosResource>,
    thermal: Option<Res<SolidWallThermal>>,
    wall_vel: Option<Res<SolidWallVelocity>>,
    mirror: Option<Res<GhostTemperatureMirror>>,
    transport: Option<Res<TransportModel>>,
    visc: Option<Res<Viscosity>>,
    pr: Option<Res<Prandtl>>,
) {
    if ghosts.cells.is_empty() {
        return;
    }
    let eos: &dyn Eos = &*eos.0;
    let default_thermal = SolidWallThermal::Adiabatic;
    let wall_thermal = thermal.as_deref().unwrap_or(&default_thermal);
    let wall_velocity_bc = wall_vel.as_deref().copied().unwrap_or(SolidWallVelocity::NoSlip);
    let mirror_policy = mirror.as_deref().copied().unwrap_or_default();
    let transport_ref = transport.as_deref().copied();
    let visc_ref = visc.as_deref().copied();
    let pr_val = pr.as_deref().copied().unwrap_or(Prandtl::AIR);
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for (idx, info) in &ghosts.cells {
        let sample = sample_trilinear(&*mesh, &state, &mask, eos, info.image_point).map(|mut p| {
            if wall_velocity_bc == SolidWallVelocity::NoSlip {
                image_at_wall_distance(&*mesh, &state, &mask, info, wall_thermal, &mut p);
            }
            p
        });
        let Some(image) =
            sample.or_else(|| sample_ghost_fallback(&*mesh, &state, &mask, eos, info))
        else {
            continue;
        };
        let uw = info.wall_velocity;
        let (rho_g, t_g) = match wall_thermal {
            SolidWallThermal::Adiabatic | SolidWallThermal::MovingAdiabatic => (image.rho, image.t),
            SolidWallThermal::Isothermal(_) | SolidWallThermal::Field(_) => {
                let t_wall = wall_thermal.wall_temperature(*idx).unwrap();
                assert!(
                    t_wall > 0.0 && t_wall.is_finite(),
                    "solid ghost cell {idx} wall temperature must be positive and finite, got {t_wall}"
                );
                (image.rho, image.t)
            }
            SolidWallThermal::RadiativeEquilibrium { emissivity, t_ambient } => {
                let emissivity = *emissivity;
                let t_ambient = *t_ambient;
                let dx = info.image_point[0] - info.cell_center[0];
                let dy = info.image_point[1] - info.cell_center[1];
                let dz = info.image_point[2] - info.cell_center[2];
                let dn_wall = 0.5 * (dx * dx + dy * dy + dz * dz).sqrt();
                let kappa = if dn_wall > 0.0 {
                    if let Some(tm) = transport_ref {
                        Some(tm.kappa(image.t, eos.cp(image.t)))
                    } else {
                        visc_ref.map(|v| {
                            thermal_conductivity_cp(v.mu(image.t), eos.cp(image.t), pr_val)
                        })
                    }
                } else {
                    None
                };
                let t_wall = match kappa {
                    Some(k) => solve_radiative_equilibrium_temperature(
                        image.t,
                        k,
                        dn_wall,
                        emissivity,
                        t_ambient,
                    ),
                    None => image.t,
                };
                let t_g = mirror_policy.ghost_temperature(t_wall, image.t);
                let rho_g = eos.isothermal_wall_ghost_density(image.rho, image.p, image.t, t_g);
                (rho_g, t_g)
            }
        };
        let (ug, vg, wg) = match wall_velocity_bc {
            SolidWallVelocity::NoSlip => (
                2.0 * uw[0] - image.u,
                2.0 * uw[1] - image.v,
                2.0 * uw[2] - image.w,
            ),
            SolidWallVelocity::Slip => {
                let n = info.normal;
                let du_n = (image.u - uw[0]) * n[0]
                    + (image.v - uw[1]) * n[1]
                    + (image.w - uw[2]) * n[2];
                (
                    image.u - 2.0 * du_n * n[0],
                    image.v - 2.0 * du_n * n[1],
                    image.w - 2.0 * du_n * n[2],
                )
            }
        };
        let mirrored = PrimVar::new(rho_g, ug, vg, wg, image.p, t_g);
        state.u[*idx] = eos.prim_to_cons(&mirrored);
    }
}

/// A [`SolidWallThermal::Field`] on its way through a halo exchange.
#[derive(field_core::FieldData, Default)]
struct WallTemperature {
    #[forward]
    t: Vec<f64>,
}

/// `PreFlux`: gives the halo cells their owners' [`SolidWallThermal::Field`]
/// temperature, which the viscous flux reads on the fluid side of a seam face.
pub(crate) fn exchange_wall_temperature<M: StructuredMesh>(
    mesh: Res<M>,
    comm: Res<CommResource>,
    thermal: Option<ResMut<SolidWallThermal>>,
) {
    let Some(mut thermal) = thermal else { return };
    let Some(field) = thermal.as_field_mut() else { return };
    let mut wall = WallTemperature { t: std::mem::take(field) };
    halo_exchange_forward(mesh.halo_plan(), &mut wall, &*comm.0);
    *field = wall.t;
}

/// Before the mirror and before the forces: fills the halo cells a sample point may
/// read that neither `Halo` nor `Boundary` sets.
pub(crate) fn fill_seam_ghosts<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    mut fill: Local<SeamFill>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    fill.fill(&*mesh, &mut *state, &*comm.0);
}

/// `PreFlux`, after [`apply_ibm_ghost_bc`]: copies the mirror states to the halo cells
/// of the neighbouring ranks, which `Halo` filled before the mirror was written.
fn exchange_ibm_ghosts<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
) {
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    halo_exchange_forward(mesh.halo_plan(), &mut *state, &*comm.0);
}

/// `PostFlux`: solid cells never advance — zero their RHS each substep so they
/// hold the mirrored value between applications.
fn zero_solid_rhs(reg: Res<FieldRegistry>) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for c in 0..mask.solid.len() {
        if mask.solid[c] {
            state.rhs[c] = ConsVar::ZERO;
        }
    }
}

// ─── Wall forces / drag ──────────────────────────────────────────────────────

/// Pressure and viscous force on the immersed solid, summed over solid↔fluid
/// faces (the staircase wall-force estimate). Ported from toy-cfd's
/// `compute_wall_forces`. Pressure acts inward (`−p·n̂·A`); viscous wall shear
/// (`μ·u_tang/(½ wall-distance)·A`) acts along the fluid motion. Both read the fluid at
/// the centre of its cell.
///
/// A face on a wall of the domain does not count, so a body flush with a wall gets no
/// pressure on the covered side. `wraps` holds the [`wrapped_axes`].
///
/// Covers only this rank's solid cells, and reads fluid states from its halo.
/// Sum over ranks for the whole body, as [`WallForce`] does.
pub fn compute_wall_forces<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    visc: Viscosity,
    wraps: [bool; 3],
) -> (Vec3, Vec3) {
    let mut f_p = [0.0; 3];
    let mut f_v = [0.0; 3];
    for_each_wall_face(mesh, mask, wraps, |face| {
        let u = &state.u[face.fluid];
        // Pressure acts on the solid along −n̂_out.
        f_p[face.axis] -= eos.pressure(u) * face.sign * face.area;
        // Viscous shear from no-slip gradient ≈ u_tang / (½ dn_fluid).
        let prim = eos.cons_to_prim(u);
        let mu = visc.mu(prim.t);
        let vel = [prim.u, prim.v, prim.w];
        for td in 0..3 {
            if td != face.axis {
                f_v[td] += mu * vel[td] / (0.5 * face.fluid_width()) * face.area;
            }
        }
    });
    (f_p, f_v)
}

/// Latest wall force of the fluid on the immersed body (pressure + viscous), refreshed
/// each `Output` phase by [`GhostCellIbmPlugin`]. Summed over all ranks and the same on
/// each of them: do not reduce it again. A face on a wall of the domain does not count
/// (see [`compute_wall_forces`]).
#[derive(Debug, Clone, Copy, Default)]
pub struct WallForce {
    pub pressure: Vec3,
    pub viscous: Vec3,
}

impl WallForce {
    pub fn total(&self) -> Vec3 {
        [
            self.pressure[0] + self.viscous[0],
            self.pressure[1] + self.viscous[1],
            self.pressure[2] + self.viscous[2],
        ]
    }
}

/// `Output`: refresh the [`WallForce`] diagnostic from the current field.
fn wall_force_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    eos: Res<EosResource>,
    visc: Option<Res<Viscosity>>,
    sides: Option<Res<BoundaryRegistry>>,
    mut force: ResMut<WallForce>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let state = reg.expect::<CfdState>("CfdState not registered");
    let v_model = visc.as_deref().copied().unwrap_or(Viscosity::Constant(0.0));
    let wraps = wrapped_axes(&*mesh, sides.as_deref());
    let (p, v) = compute_wall_forces(&*mesh, &state, &mask, &*eos.0, v_model, wraps);
    force.pressure = sum_vec(&*comm.0, p);
    force.viscous = sum_vec(&*comm.0, v);
}

// ─── Analytic surface markers (refinement-independent drag) ──────────────────

/// One analytic surface marker on a body: a point on the *true* surface with its
/// outward normal and the surface-element area it represents (`Σ area = total`).
#[derive(Debug, Clone, Copy)]
pub struct IbmMarker {
    pub body_id: u32,
    pub position: Vec3,
    pub normal: Vec3,
    pub area: f64,
    /// Rigid-body surface velocity at this marker (`0` for a static body). The
    /// viscous traction uses the *slip* `u_fluid − wall_velocity`, so a moving
    /// wall (settling/tumbling sphere) is handled correctly; a fixed body reduces
    /// to the plain `u_fluid` gradient the cylinder-drag case uses.
    pub wall_velocity: Vec3,
}

/// All surface markers across all bodies, rebuilt per geometry update.
#[derive(Debug, Default, Clone)]
pub struct IbmMarkers {
    pub markers: Vec<IbmMarker>,
}

/// Net wall force from the marker integration (the refinement-independent drag,
/// vs the staircase [`WallForce`]). Refreshed each `Output` phase. Summed over all ranks
/// and the same on each of them: do not reduce it again.
///
/// Like [`WallForce`], the force of the fluid on the surface inside the domain; a body and
/// its periodic images count once. Not a number, with a message, on a [`MarkerError`].
#[derive(Debug, Clone, Copy, Default)]
pub struct MarkerForce {
    pub pressure: Vec3,
    pub viscous: Vec3,
}

impl MarkerForce {
    pub fn total(&self) -> Vec3 {
        [
            self.pressure[0] + self.viscous[0],
            self.pressure[1] + self.viscous[1],
            self.pressure[2] + self.viscous[2],
        ]
    }
}

/// The fluid side of a marker traction integral, grouped into one value so the
/// two integrators below share a single argument list instead of threading six
/// positional parameters each (and so adding a body-wise variant does not push
/// the list past what is readable at a call site).
///
/// All fields are borrows or `Copy` scalars, so this is free to pass by value.
#[derive(Clone, Copy)]
pub struct TractionSample<'a, M: StructuredMesh> {
    /// The mesh the markers are embedded in (supplies the trilinear stencil).
    pub mesh: &'a M,
    /// The fluid state being integrated.
    pub state: &'a CfdState,
    /// Which cells are solid — sampling skips them.
    pub mask: &'a SolidMask,
    /// Equation of state, to recover `p` and `T` from the conserved state.
    pub eos: &'a dyn Eos,
    /// How far out along each marker normal the fluid is sampled (≈ one cell
    /// width). It is also the wall-normal gradient length for `μ·u_t/offset`.
    pub sample_offset: f64,
    /// Transport model turning the sampled temperature into `μ`.
    pub visc: Viscosity,
    /// The periodic axes, from [`wrapped_axes`].
    pub wraps: [bool; 3],
}

impl<M: StructuredMesh> TractionSample<'_, M> {
    /// The fluid `offset` out from `marker`, if this rank can sample it.
    ///
    /// Across a boundary that the halo does not wrap, reads the owned cells themselves:
    /// the ghosts there are one stage old.
    fn fluid_at(&self, marker: &IbmMarker, offset: f64) -> Option<PrimVar> {
        let mesh = self.mesh;
        let x = [0, 1, 2].map(|d| marker.position[d] + offset * marker.normal[d]);
        let by_halo = mesh.halo_plan().periodicity();
        let (ng, dims) = (mesh.n_ghost(), mesh.dims());
        sample_trilinear_from(mesh, self.state, self.mask, self.eos, x, |mut ijk| {
            for a in 0..3 {
                let owned = (ng..ng + dims[a]).contains(&ijk[a]);
                if self.wraps[a] && !by_halo.axis(a) && !owned {
                    ijk[a] = wrap_index(mesh, a, ijk[a]);
                }
            }
            mesh.idx_raw(ijk[0], ijk[1], ijk[2])
        })
    }
}

/// Integrate pressure + viscous traction over the markers. Each marker samples
/// the fluid one [`sample_offset`](TractionSample::sample_offset) (≈ a cell
/// width) out along its normal: pressure traction `−p·n̂·A`, viscous traction
/// `μ·u_tangential/offset·A`. Marker areas are analytic, so the result is
/// insensitive to the staircase mask.
///
/// Covers only the markers this rank can sample. On several ranks, pass the list from
/// [`markers_sampled_by_rank`] and sum the result over ranks.
pub fn compute_marker_loadings<M: StructuredMesh>(
    sample: TractionSample<'_, M>,
    markers: &IbmMarkers,
) -> (Vec3, Vec3) {
    marker_loadings_at(&sample, markers, |_| Some(sample.sample_offset))
}

/// [`compute_marker_loadings`] with the sample `offset(marker)` out.
fn marker_loadings_at<M: StructuredMesh>(
    sample: &TractionSample<'_, M>,
    markers: &IbmMarkers,
    offset: impl Fn(&IbmMarker) -> Option<f64>,
) -> (Vec3, Vec3) {
    let visc = sample.visc;
    let mut fp = [0.0; 3];
    let mut fv = [0.0; 3];
    for m in &markers.markers {
        let Some(offset) = offset(m) else { continue };
        let Some(img) = sample.fluid_at(m, offset) else { continue };
        if ![img.p, img.t, img.u, img.v, img.w].iter().all(|x| x.is_finite()) {
            continue;
        }
        // Slip velocity relative to the (possibly moving) wall.
        let us = [
            img.u - m.wall_velocity[0],
            img.v - m.wall_velocity[1],
            img.w - m.wall_velocity[2],
        ];
        let udotn = us[0] * m.normal[0] + us[1] * m.normal[1] + us[2] * m.normal[2];
        let mu = visc.mu(img.t);
        for d in 0..3 {
            let ut = us[d] - udotn * m.normal[d]; // tangential slip component
            fp[d] += -img.p * m.normal[d] * m.area;
            fv[d] += mu * ut / offset * m.area;
        }
    }
    (fp, fv)
}

/// Net fluid load on one immersed body from the marker integral: pressure force,
/// viscous force, and the torque about the body center (`Σ r×traction`). The
/// [`total`](BodyLoad::total) force is the dynamic load the resolved FSI seam
/// hands to the DEM particle (the reduced-gravity buoyant weight is added by the
/// particle integrator, since a quiescent gas here carries no hydrostatic field).
#[derive(Debug, Clone, Copy, Default)]
pub struct BodyLoad {
    pub pressure: Vec3,
    pub viscous: Vec3,
    pub torque: Vec3,
}

impl BodyLoad {
    pub fn total(&self) -> Vec3 {
        [
            self.pressure[0] + self.viscous[0],
            self.pressure[1] + self.viscous[1],
            self.pressure[2] + self.viscous[2],
        ]
    }
}

/// Per-body marker traction integral: like [`compute_marker_loadings`] but force
/// **and torque** are accumulated separately per `body_id`, returning `loads[b]`
/// for `b` in `0..centers.len()`. Torque is taken about `centers[b]`. This is the
/// FSI handoff for a multi-body run (drafting-kissing-tumbling): each immersed
/// particle needs its *own* net fluid load and torque, not the domain sum.
///
/// Covers only the markers this rank can sample. On several ranks, pass the list from
/// [`markers_sampled_by_rank`] and sum the loads with
/// [`BodyLoad::all_reduce`].
pub fn compute_marker_loadings_per_body<M: StructuredMesh>(
    sample: TractionSample<'_, M>,
    markers: &IbmMarkers,
    centers: &[Vec3],
) -> Vec<BodyLoad> {
    let TractionSample { sample_offset, visc, .. } = sample;
    let n_bodies = centers.len();
    let mut out = vec![BodyLoad::default(); n_bodies];
    for m in &markers.markers {
        let b = m.body_id as usize;
        if b >= n_bodies {
            continue;
        }
        let Some(img) = sample.fluid_at(m, sample_offset) else {
            continue;
        };
        if ![img.p, img.t, img.u, img.v, img.w].iter().all(|x| x.is_finite()) {
            continue;
        }
        let us = [
            img.u - m.wall_velocity[0],
            img.v - m.wall_velocity[1],
            img.w - m.wall_velocity[2],
        ];
        let udotn = us[0] * m.normal[0] + us[1] * m.normal[1] + us[2] * m.normal[2];
        let mu = visc.mu(img.t);
        // Traction·area at this marker (force it contributes to the body).
        let mut df = [0.0; 3];
        for d in 0..3 {
            let ut = us[d] - udotn * m.normal[d];
            let fp_d = -img.p * m.normal[d] * m.area;
            let fv_d = mu * ut / sample_offset * m.area;
            out[b].pressure[d] += fp_d;
            out[b].viscous[d] += fv_d;
            df[d] = fp_d + fv_d;
        }
        // Torque about the body center: r × df, r = marker position − center.
        let c = centers[b];
        let r = [m.position[0] - c[0], m.position[1] - c[1], m.position[2] - c[2]];
        out[b].torque[0] += r[1] * df[2] - r[2] * df[1];
        out[b].torque[1] += r[2] * df[0] - r[0] * df[2];
        out[b].torque[2] += r[0] * df[1] - r[1] * df[0];
    }
    out
}

/// `PreHalo`: place markers uniformly around each cylinder (`n_theta × n_z`) over the
/// whole mesh, with analytic per-marker area `2π r L_z / (n_theta n_z)`.
fn compute_cylinder_markers<M: StructuredMesh>(
    mesh: Res<M>,
    comm: Res<CommResource>,
    cyls: Res<CylindersResource>,
    mut span: Local<Option<Span>>,
    mut markers: ResMut<IbmMarkers>,
) {
    markers.markers.clear();
    if cyls.0.is_empty() {
        return;
    }
    let Span { lo: z_lo, hi: z_hi, cells: nk } =
        *span.get_or_insert_with(|| Span::of_z(&*mesh, &*comm.0));
    let lz = z_hi - z_lo;
    let (n_theta, n_z) = (64usize, nk.max(1));
    for (bid, cy) in cyls.0.iter().enumerate() {
        let area = 2.0 * std::f64::consts::PI * cy.radius * lz / (n_theta * n_z) as f64;
        for it in 0..n_theta {
            let theta = 2.0 * std::f64::consts::PI * (it as f64 + 0.5) / n_theta as f64;
            let (nx, ny) = (theta.cos(), theta.sin());
            for iz in 0..n_z {
                let z = z_lo + (iz as f64 + 0.5) * lz / n_z as f64;
                markers.markers.push(IbmMarker {
                    body_id: bid as u32,
                    position: [cy.center_xy[0] + cy.radius * nx, cy.center_xy[1] + cy.radius * ny, z],
                    normal: [nx, ny, 0.0],
                    area,
                    wall_velocity: [0.0; 3], // static analytic cylinder
                });
            }
        }
    }
}

/// Sets `force` from `markers`, or to not-a-number, which rank 0 reports once. Collective.
pub(crate) fn update_marker_force<M: StructuredMesh>(
    sample: TractionSample<'_, M>,
    comm: &dyn CommBackend,
    markers: &IbmMarkers,
    force: &mut MarkerForce,
) {
    let offset = |m: &IbmMarker| within_a_cell(sample.mesh, m, sample.sample_offset);
    match markers_sampled_at(&sample, comm, markers, offset) {
        Ok(owned) => {
            let (p, v) = marker_loadings_at(&sample, &owned, offset);
            force.pressure = sum_vec(comm, p);
            force.viscous = sum_vec(comm, v);
        }
        Err(why) => {
            if comm.rank() == 0 && !force.pressure[0].is_nan() {
                eprintln!("MarkerForce: {why}");
            }
            *force = MarkerForce { pressure: [f64::NAN; 3], viscous: [f64::NAN; 3] };
        }
    }
}

/// `Output`: refresh the marker-integrated [`MarkerForce`].
#[allow(clippy::too_many_arguments)]
fn marker_force_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    eos: Res<EosResource>,
    markers: Res<IbmMarkers>,
    visc: Option<Res<Viscosity>>,
    sides: Option<Res<BoundaryRegistry>>,
    mut force: ResMut<MarkerForce>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let state = reg.expect::<CfdState>("CfdState not registered");
    // On a uniform-x grid every interior cell has spacing(0, 0); on a stretched
    // grid, pick the smallest local x-spacing at the body markers so the probe
    // stays near the wall instead of using the far-field boundary cell width.
    // The rank that owns that cell decides, as its neighbours see only its ghost.
    let comm = &*comm.0;
    let ng = mesh.n_ghost();
    let ni = mesh.dims()[0];
    let [at_lo, at_hi] = at_domain_edge(comm, 0);
    let mut dx = f64::INFINITY;
    for m in &markers.markers {
        if let Some((lo, _)) = mesh.locate(m.position) {
            let cell = coupling::cell_holding(&*mesh, 0, lo[0], m.position[0]);
            if (cell < ng && !at_lo) || (cell >= ng + ni && !at_hi) {
                continue;
            }
            dx = dx.min(mesh.spacing(0, cell.clamp(ng, ng + ni - 1) - ng));
        }
    }
    dx = comm.all_reduce_min_f64(dx);
    if !dx.is_finite() {
        dx = mesh.spacing(0, 0);
    }
    let sample = TractionSample {
        mesh: &*mesh,
        state: &state,
        mask: &mask,
        eos: &*eos.0,
        sample_offset: dx,
        visc: visc.as_deref().copied().unwrap_or(Viscosity::Constant(0.0)),
        wraps: wrapped_axes(&*mesh, sides.as_deref()),
    };
    update_marker_force(sample, comm, &markers, &mut force);
}

/// The heat (W) that crosses `face` from the fluid into the solid.
fn wall_face_heat<E: Eos + ?Sized>(
    face: &WallFace,
    state: &CfdState,
    eos: &E,
    visc: Viscosity,
    pr: Prandtl,
    solid_thermal: &SolidWallThermal,
) -> f64 {
    let conductivity = |t: f64| thermal_conductivity_cp(visc.mu(t), eos.cp(t), pr);
    let temperature = |cell: usize| eos.cons_to_prim(&state.u[cell]).t;
    let flux = match solid_thermal {
        SolidWallThermal::Adiabatic | SolidWallThermal::MovingAdiabatic => return 0.0,
        SolidWallThermal::Isothermal(_) | SolidWallThermal::Field(_) => {
            let t_wall = solid_thermal.wall_temperature(face.solid).unwrap();
            let t_fluid = temperature(face.fluid);
            let k_face = 0.5 * (conductivity(t_wall) + conductivity(t_fluid));
            if face.spacing == face.solid_width {
                let t_solid = 2.0 * t_wall - t_fluid;
                k_face * (t_fluid - t_solid) / face.solid_width
            } else {
                k_face * (t_fluid - t_wall) / (0.5 * face.fluid_width())
            }
        }
        SolidWallThermal::RadiativeEquilibrium { .. } => {
            let (t_solid, t_fluid) = (temperature(face.solid), temperature(face.fluid));
            let k_face = 0.5 * (conductivity(t_solid) + conductivity(t_fluid));
            k_face * (t_fluid - t_solid) / face.spacing
        }
    };
    flux * face.area
}

/// Total staircase wall heat transfer over the solid↔fluid faces of the whole body.
///
/// Returns `(total_heat_into_solid, total_staircase_area)`, summed over all ranks and the
/// same on each of them: do not reduce them again. Collective.
///
/// Counts the faces of [`compute_wall_forces`], none on a wall of the domain; same `wraps`.
///
/// Positive heat (W) flows *from* the fluid *into* the solid, matching
/// `field_efvm_solver::assemble_viscous_pr_thermal`:
/// - [`SolidWallThermal::Adiabatic`]: zero conductive flux across solid↔fluid faces.
/// - [`SolidWallThermal::Isothermal`] / [`SolidWallThermal::Field`]: the prescribed wall
///   temperature `t_wall` at the face, with `k_face = 0.5 * (k(t_wall) + k(T_fluid))` and
///   `q_into_solid = k_face * (T_fluid - t_wall) / (0.5 * dn_fluid)`.
/// - [`SolidWallThermal::RadiativeEquilibrium`]: uses the solid ghost cell
///   temperature written by `apply_ibm_ghost_bc`, with
///   `k_face = 0.5 * (k(T_solid_ghost) + k(T_fluid))`.
#[allow(clippy::too_many_arguments)]
pub fn compute_wall_heat_flux<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &E,
    visc: Viscosity,
    pr: Prandtl,
    solid_thermal: impl Borrow<SolidWallThermal>,
    wraps: [bool; 3],
    comm: &dyn CommBackend,
) -> (f64, f64) {
    let solid_thermal = solid_thermal.borrow();
    let (mut heat, mut area) = (0.0, 0.0);
    for_each_wall_face(mesh, mask, wraps, |face| {
        heat += wall_face_heat(&face, state, eos, visc, pr, solid_thermal);
        area += face.area;
    });
    (comm.all_reduce_sum_f64(heat), comm.all_reduce_sum_f64(area))
}

/// Per-solid-cell staircase wall heat transfer across solid↔fluid faces.
///
/// Returns a vector of `(solid_cell_idx, q_into_solid_watts, face_area)` for
/// every solid cell of this rank that shares at least one face with a fluid cell
/// inside the domain (in ascending `(k, j, i)` order). `q_into_solid_watts / face_area`
/// gives the local wall heat flux (W/m²) at each surface solid cell — matching the
/// solver's conservative conductive face flux for spatially varying `T_w(x)`.
///
/// Covers this rank only; all ranks together sum to [`compute_wall_heat_flux`].
#[allow(clippy::too_many_arguments)]
pub fn compute_wall_heat_flux_per_cell<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &E,
    visc: Viscosity,
    pr: Prandtl,
    solid_thermal: impl Borrow<SolidWallThermal>,
    wraps: [bool; 3],
) -> Vec<(usize, f64, f64)> {
    let solid_thermal = solid_thermal.borrow();
    let mut cells: Vec<(usize, f64, f64)> = Vec::new();
    for_each_wall_face(mesh, mask, wraps, |face| {
        if cells.last().is_none_or(|cell| cell.0 != face.solid) {
            cells.push((face.solid, 0.0, 0.0));
        }
        let (_, heat, area) = cells.last_mut().expect("just pushed");
        *heat += wall_face_heat(&face, state, eos, visc, pr, solid_thermal);
        *area += face.area;
    });
    cells
}

/// Analytic-marker wall heat transfer integrated over [`IbmMarkers`] for a
/// uniform isothermal wall at `t_wall` (K).
///
/// Each marker samples the fluid at `position + sample_offset * normal` and
/// accumulates `k * (T_sample - t_wall) / sample_offset * area` (positive into
/// the solid). Returns `(total_heat_into_solid, total_marker_area)`.
///
/// Covers this rank: pass the list from [`markers_sampled_by_rank`] and sum over ranks.
pub fn compute_marker_heat_flux<M: StructuredMesh, E: Eos + ?Sized>(
    sample: TractionSample<'_, M>,
    markers: &IbmMarkers,
    eos_cp: &E,
    pr: Prandtl,
    t_wall: f64,
) -> (f64, f64) {
    compute_marker_heat_flux_with(sample, markers, eos_cp, pr, |_, _| t_wall)
}

/// Analytic-marker wall heat transfer integrated over [`IbmMarkers`] for a
/// spatially varying wall temperature supplied by `t_wall_at_marker(idx, marker)`.
///
/// Returns `(total_heat_into_solid, total_marker_area)` where positive heat
/// flows from fluid into solid.
///
/// Covers this rank: pass the list from [`markers_sampled_by_rank`] and sum over ranks.
pub fn compute_marker_heat_flux_with<M: StructuredMesh, E: Eos + ?Sized>(
    sample: TractionSample<'_, M>,
    markers: &IbmMarkers,
    eos_cp: &E,
    pr: Prandtl,
    mut t_wall_at_marker: impl FnMut(usize, &IbmMarker) -> f64,
) -> (f64, f64) {
    let TractionSample { sample_offset, visc, .. } = sample;
    let mut q_total = 0.0;
    let mut area_total = 0.0;
    for (idx, m) in markers.markers.iter().enumerate() {
        let Some(img) = sample.fluid_at(m, sample_offset) else {
            continue;
        };
        if !img.t.is_finite() {
            continue;
        }
        let t_wall = t_wall_at_marker(idx, m);
        let k_wall = thermal_conductivity_cp(visc.mu(t_wall), eos_cp.cp(t_wall), pr);
        let k_img = thermal_conductivity_cp(visc.mu(img.t), eos_cp.cp(img.t), pr);
        let k_eff = 0.5 * (k_wall + k_img);
        q_total += k_eff * (img.t - t_wall) / sample_offset * m.area;
        area_total += m.area;
    }
    (q_total, area_total)
}

/// Per-marker local wall heat flux `q_w` (W/m²) (positive into the solid) over
/// [`IbmMarkers`] for a spatially varying wall temperature supplied by
/// `t_wall_at_marker(idx, marker)`.
///
/// Returns one entry per marker in `markers.markers`; markers whose sample
/// point is off-rank, past the ghost cells or non-finite receive `0.0`.
pub fn compute_marker_heat_flux_profile<M: StructuredMesh, E: Eos + ?Sized>(
    sample: TractionSample<'_, M>,
    markers: &IbmMarkers,
    eos_cp: &E,
    pr: Prandtl,
    mut t_wall_at_marker: impl FnMut(usize, &IbmMarker) -> f64,
) -> Vec<f64> {
    let TractionSample { sample_offset, visc, .. } = sample;
    let mut profile = Vec::with_capacity(markers.markers.len());
    for (idx, m) in markers.markers.iter().enumerate() {
        let Some(img) = sample.fluid_at(m, sample_offset) else {
            profile.push(0.0);
            continue;
        };
        if !img.t.is_finite() {
            profile.push(0.0);
            continue;
        }
        let t_wall = t_wall_at_marker(idx, m);
        let k_wall = thermal_conductivity_cp(visc.mu(t_wall), eos_cp.cp(t_wall), pr);
        let k_img = thermal_conductivity_cp(visc.mu(img.t), eos_cp.cp(img.t), pr);
        let k_eff = 0.5 * (k_wall + k_img);
        profile.push(k_eff * (img.t - t_wall) / sample_offset);
    }
    profile
}

// ─── Plugins ─────────────────────────────────────────────────────────────────

/// Mesh-generic ghost-cell IBM plugin: works on any [`StructuredMesh`] `M`
/// (e.g. `UniformMesh` or `field_efvm_axisym::AxisymmetricMesh`), with configurable
/// [`SolidWallVelocity`] (defaults to [`SolidWallVelocity::NoSlip`]).
///
/// The order of this plugin and a second-order flux plugin does not matter: the wall cells are
/// written in `MeshScheduleSet::PreFlux` and the slopes computed in `Flux`. An app that adds
/// `compute_slopes_system` by hand must put it behind this plugin's systems.
///
/// A body may cross a rank seam under either halo topology. A run on several ranks
/// panics on all of them if a wall cell's image point lies past its rank's halo, which
/// happens with cells much longer on one axis, on very coarse grids, with narrow
/// halos, and to deep solid cells at a domain boundary.
pub struct GhostCellIbmPluginFor<M: StructuredMesh> {
    velocity_bc: SolidWallVelocity,
    _marker: std::marker::PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> Default for GhostCellIbmPluginFor<M> {
    fn default() -> Self {
        Self::new()
    }
}

impl<M: StructuredMesh> GhostCellIbmPluginFor<M> {
    /// Default adiabatic, no-slip ghost-cell IBM on mesh `M`.
    pub fn new() -> Self {
        Self {
            velocity_bc: SolidWallVelocity::NoSlip,
            _marker: std::marker::PhantomData,
        }
    }

    /// Use an inviscid slip-wall reflection instead of no-slip.
    pub fn with_slip(mut self) -> Self {
        self.velocity_bc = SolidWallVelocity::Slip;
        self
    }
}

impl<M: StructuredMesh> Plugin for GhostCellIbmPluginFor<M> {
    fn build(&self, app: &mut App) {
        register_field_data!(app, SolidMask::default());
        app.add_resource(IbmGhostCells::default());
        app.add_resource(IbmMarkers::default());
        app.add_resource(WallForce::default());
        app.add_resource(MarkerForce::default());
        app.add_resource(self.velocity_bc);
        // After `Update` the halo states are one stage old, and the forces read them.
        app.add_update_system(fill_seam_ghosts::<M>, MeshScheduleSet::Output);
        app.add_update_system(marker_force_system::<M>, MeshScheduleSet::Output);
        // PreFlux (after Boundary) so the image point samples domain-edge ghosts
        // that the Boundary phase has already filled this substep — toy-cfd's
        // halo → BC → IBM-mirror → flux order.
        app.add_update_system(refuse_unreachable_samples::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(fill_seam_ghosts::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(apply_ibm_ghost_bc::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(exchange_ibm_ghosts::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(exchange_wall_temperature::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(zero_solid_rhs, MeshScheduleSet::PostFlux);
        app.add_update_system(wall_force_system::<M>, MeshScheduleSet::Output);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "structured_mesh"]
    }
}

/// Registers the [`SolidMask`] + [`IbmGhostCells`] and wires the per-substep
/// mirror (`PreFlux`) and solid-RHS zeroing (`PostFlux`) on [`UniformMesh`].
/// Geometry-agnostic, adiabatic no-slip wall by default. For an isothermal
/// immersed wall, use [`IsothermalGhostCellIbmPlugin`] or insert a
/// [`SolidWallThermal::Isothermal`] resource alongside this plugin. For other
/// [`StructuredMesh`] types (such as `AxisymmetricMesh`) or inviscid slip walls,
/// use [`GhostCellIbmPluginFor`].
pub struct GhostCellIbmPlugin;

impl Plugin for GhostCellIbmPlugin {
    fn build(&self, app: &mut App) {
        GhostCellIbmPluginFor::<UniformMesh>::new().build(app);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "structured_mesh"]
    }
}

/// Isothermal variant of [`GhostCellIbmPlugin`]: installs the same ghost-cell
/// IBM systems (keeping the inviscid ghost reflection density- and
/// temperature-symmetric, `rho_g = rho_i, T_g = T_i`) and sets [`SolidWallThermal::Isothermal`] at `t_wall` (K) so
/// `field_efvm_solver`'s viscous operator enforces `T_face = t_wall` on immersed solid
/// faces without clamping cold hypersonic ghost states.
#[derive(Debug, Clone, Copy)]
pub struct IsothermalGhostCellIbmPlugin {
    /// Prescribed immersed-wall temperature (K) (strictly positive).
    pub t_wall: f64,
}

impl IsothermalGhostCellIbmPlugin {
    pub fn new(t_wall: f64) -> Self {
        assert!(
            t_wall > 0.0 && t_wall.is_finite(),
            "IsothermalGhostCellIbmPlugin temperature must be positive and finite, got {t_wall}"
        );
        Self { t_wall }
    }
}

impl Plugin for IsothermalGhostCellIbmPlugin {
    fn build(&self, app: &mut App) {
        GhostCellIbmPlugin.build(app);
        app.add_resource(SolidWallThermal::Isothermal(self.t_wall));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "structured_mesh"]
    }
}

/// Radiative-equilibrium variant of [`GhostCellIbmPlugin`]: installs the same
/// ghost-cell IBM systems and sets [`SolidWallThermal::RadiativeEquilibrium`]
/// so `field_efvm_ibm`'s image-point mirror solves the local surface energy balance
/// `q_conv = emissivity * sigma * (T_w^4 - t_ambient^4)` via damped Newton and
/// `field_efvm_solver`'s viscous operator reads the mirrored solid ghost state.
#[derive(Debug, Clone, Copy)]
pub struct RadiativeEquilibriumGhostCellIbmPlugin {
    /// Surface hemispherical emissivity `ε ∈ [0, 1]`.
    pub emissivity: f64,
    /// Far-field radiative sink / ambient temperature `T_amb ≥ 0` (K) (`0.0` for deep space).
    pub t_ambient: f64,
}

impl RadiativeEquilibriumGhostCellIbmPlugin {
    /// Radiative-equilibrium immersed wall with surface `emissivity` (`ε ∈ [0, 1]`)
    /// radiating to deep space (`t_ambient = 0.0` K).
    pub fn new(emissivity: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&emissivity) && emissivity.is_finite(),
            "RadiativeEquilibriumGhostCellIbmPlugin emissivity must be in [0, 1], got {emissivity}"
        );
        Self {
            emissivity,
            t_ambient: 0.0,
        }
    }

    /// Set the far-field radiative sink / ambient temperature `t_ambient` (K) (`>= 0.0`).
    pub fn with_ambient(mut self, t_ambient: f64) -> Self {
        assert!(
            t_ambient >= 0.0 && t_ambient.is_finite(),
            "RadiativeEquilibriumGhostCellIbmPlugin t_ambient must be non-negative and finite, got {t_ambient}"
        );
        self.t_ambient = t_ambient;
        self
    }
}

impl Plugin for RadiativeEquilibriumGhostCellIbmPlugin {
    fn build(&self, app: &mut App) {
        GhostCellIbmPlugin.build(app);
        app.add_resource(SolidWallThermal::RadiativeEquilibrium {
            emissivity: self.emissivity,
            t_ambient: self.t_ambient,
        });
    }
    fn provides(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "structured_mesh"]
    }
}

/// Spatially varying wall-temperature variant of [`GhostCellIbmPlugin`]:
/// installs the same ghost-cell IBM systems and sets [`SolidWallThermal::Field`]
/// so both `field_efvm_ibm`'s image-point mirror and `field_efvm_solver`'s viscous operator
/// enforce a per-cell wall temperature `T_w(x)` (K) on immersed solid surfaces.
///
/// The `SolidWallThermal` resource can be replaced between quasi-steady flow
/// re-solves (e.g. via `field_efvm_solver::QuasiSteadyWallDriver`) to feed updated
/// `T_w(s, t)` profiles from a coupled material-response solver without
/// rebuilding the `App`.
#[derive(Debug, Clone)]
pub struct ThermalFieldGhostCellIbmPlugin {
    /// Per-cell prescribed wall temperature (K), indexed by mesh cell index.
    pub t_wall_field: Vec<f64>,
}

impl ThermalFieldGhostCellIbmPlugin {
    /// Create a plugin with an explicit per-cell wall-temperature vector.
    pub fn new(t_wall_field: Vec<f64>) -> Self {
        Self { t_wall_field }
    }

    /// Create a plugin initialized to a uniform wall temperature `t_wall` (K)
    /// across `n_cells_total` mesh cells.
    pub fn uniform(n_cells_total: usize, t_wall: f64) -> Self {
        assert!(
            t_wall > 0.0 && t_wall.is_finite(),
            "ThermalFieldGhostCellIbmPlugin temperature must be positive and finite, got {t_wall}"
        );
        Self { t_wall_field: vec![t_wall; n_cells_total] }
    }
}

impl Plugin for ThermalFieldGhostCellIbmPlugin {
    fn build(&self, app: &mut App) {
        GhostCellIbmPlugin.build(app);
        app.add_resource(SolidWallThermal::Field(self.t_wall_field.clone()));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "structured_mesh"]
    }
}

/// Installs an analytic cylinder (or several) and the mask/ghost refresh systems.
pub struct CylinderIbmPlugin {
    cylinders: Vec<Cylinder>,
    freestream: ConsVar,
}

impl CylinderIbmPlugin {
    /// One cylinder immersed in a `freestream` state (used to seed flipped cells).
    pub fn new(cylinder: Cylinder, freestream: ConsVar) -> Self {
        Self { cylinders: vec![cylinder], freestream }
    }
    pub fn with_cylinders(cylinders: Vec<Cylinder>, freestream: ConsVar) -> Self {
        Self { cylinders, freestream }
    }
}

impl Plugin for CylinderIbmPlugin {
    fn build(&self, app: &mut App) {
        // Stagnant = freestream at rest (same ρ and internal energy, zero momentum).
        let fs = self.freestream;
        let stagnant = ConsVar::new(fs.rho, 0.0, 0.0, 0.0, fs.rho_e - fs.kinetic_energy());
        app.add_resource(CylindersResource(self.cylinders.clone()));
        app.add_resource(MaskConsts { stagnant, ambient: fs });
        app.add_setup_system(mark_cylinders::<UniformMesh>, ScheduleSetupSet::PostSetup);
        app.add_setup_system(compute_cylinder_ghosts::<UniformMesh>, ScheduleSetupSet::PostSetup);
        app.add_setup_system(
            refuse_unreachable_samples::<UniformMesh>,
            ScheduleSetupSet::PostSetup,
        );
        app.add_update_system(refresh_cylinder_mask::<UniformMesh>, MeshScheduleSet::PreHalo);
        app.add_update_system(compute_cylinder_ghosts::<UniformMesh>, MeshScheduleSet::PreHalo);
        app.add_update_system(compute_cylinder_markers::<UniformMesh>, MeshScheduleSet::PreHalo);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["cylinder_ibm"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell", "mesh"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_efvm_eos::{thermal_conductivity_pr, IdealGas};
    use field_core::{FieldDefaultPlugins, FvMesh, UniformMeshConfig};
    use grass_mpi::SingleProcessComm;

    #[test]
    fn wall_heat_of_a_flush_body_counts_no_face_on_a_domain_boundary() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let (gas, visc, pr) = (IdealGas::air(), Viscosity::Constant(0.01), Prandtl(0.71));
        let h = 0.25;
        let mesh = UniformMesh::from_config(&UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0; 3],
            bounds_hi: [4.0 * h, 4.0 * h, h],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        });
        let (t_wall, t_fluid) = (300.0, 400.0);
        let fluid = PrimVar::new(1.0e5 / (gas.r_gas * t_fluid), 0.0, 0.0, 0.0, 1.0e5, t_fluid);
        let u = vec![gas.prim_to_cons(&fluid); mesh.n_cells_total()];
        let state = CfdState { u, ..Default::default() };
        let mut mask = SolidMask { solid: vec![false; mesh.n_cells_total()] };
        // Two by two cells in the corner of the domain, through its full depth.
        for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            mask.solid[mesh.idx(i, j, 0)] = true;
        }
        let wall = SolidWallThermal::Isothermal(t_wall);
        let (heat, area) = compute_wall_heat_flux(
            &mesh, &state, &mask, &gas, visc, pr, &wall, [false; 3], &SingleProcessComm::new(),
        );
        let exact_area = 4.0 * h * h;
        let k = thermal_conductivity_pr(visc.mu(t_wall), gas.gamma, gas.r_gas, pr);
        let exact_heat = k * (t_fluid - t_wall) / (0.5 * h) * exact_area;
        assert!((area - exact_area).abs() < 1e-12, "area {area}, exact {exact_area}");
        assert!((heat / exact_heat - 1.0).abs() < 1e-12, "heat {heat}, exact {exact_heat}");

        let cells = compute_wall_heat_flux_per_cell(
            &mesh, &state, &mask, &gas, visc, pr, &wall, [false; 3],
        );
        let covered = mesh.idx(0, 0, 0);
        assert_eq!(cells.len(), 3);
        assert!(cells.iter().all(|cell| cell.0 != covered));
    }

    #[test]
    fn isothermal_ibm_mirrors_temperature_and_computes_exact_linear_heat_flux() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(0.01);
        let pr = Prandtl(0.71);
        let t_wall = 300.0_f64;
        let dtdy = 50.0_f64; // linear profile T(y) = t_wall + dtdy * (y - y_wall)
        let y_wall = 0.5_f64; // exact face between j=1 (solid, y=0.375) and j=2 (fluid, y=0.625)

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
        let p0 = 101325.0;

        // Run apply_ibm_ghost_bc via a minimal App with IsothermalGhostCellIbmPlugin
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(IsothermalGhostCellIbmPlugin::new(t_wall));
        app.add_resource(visc);
        app.add_resource(pr);
        app.prepare();

        // Populate state, mask, and ghosts inside the app
        let mut ghosts = IbmGhostCells::default();
        {
            let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut mask = world_reg.expect_mut::<SolidMask>("mask");
            let mut state = world_reg.expect_mut::<CfdState>("state");
            let [ni, nj, nk] = world_mesh.dims();
            let ng = world_mesh.n_ghost();
            for k in 0..nk + 2 * ng {
                for j in 0..nj + 2 * ng {
                    for i in 0..ni + 2 * ng {
                        let c = world_mesh.idx_raw(i, j, k);
                        let cc = world_mesh.cell_centroid(c);
                        mask.solid[c] = cc[1] < y_wall;
                        let t = if cc[1] >= y_wall {
                            t_wall + dtdy * (cc[1] - y_wall)
                        } else {
                            // Deliberately wrong initial temperature in solid cells;
                            // apply_ibm_ghost_bc must overwrite it with 2*t_wall - T_image.
                            999.0
                        };
                        let rho = p0 / (gas.r_gas * t);
                        state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p0, t));
                    }
                }
            }
            for i in 0..ni {
                let c = world_mesh.idx(i, 1, 0);
                let cc = world_mesh.cell_centroid(c);
                let dist = y_wall - cc[1];
                ghosts.cells.push((
                    c,
                    IbmGhostInfo {
                        cell_center: cc,
                        image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                        normal: [0.0, 1.0, 0.0],
                        body_id: 0,
                        wall_velocity: [0.0; 3],
                    },
                ));
            }
        }
        app.add_resource(ghosts);
        app.run();

        let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mask = world_reg.expect::<SolidMask>("mask");
        let state = world_reg.expect::<CfdState>("state");

        // Verify inviscid ghost cell is density- and temperature-symmetric with
        // the image point (decoupled from viscous isothermal conduction).
        let c_solid = world_mesh.idx(0, 1, 0);
        let c_fluid = world_mesh.idx(0, 2, 0);
        let p_solid = gas.cons_to_prim(&state.u[c_solid]);
        let p_fluid = gas.cons_to_prim(&state.u[c_fluid]);
        assert!((p_solid.t - p_fluid.t).abs() < 1e-10);
        assert!((p_solid.rho - p_fluid.rho).abs() < 1e-12);
        assert!((p_solid.p - p_fluid.p).abs() < 1e-10);

        // Verify staircase wall heat flux matches k * dT/dy * Area under Isothermal(t_wall)
        // and is identically zero under Adiabatic.
        let k_exact = thermal_conductivity_pr(visc.mu(t_wall), gas.gamma, gas.r_gas, pr);
        let (q_tot, area_tot) = compute_wall_heat_flux(
            &*world_mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            SolidWallThermal::Isothermal(t_wall),
            [false; 3],
            &SingleProcessComm::new(),
        );
        let expected_area = 0.5 * 0.25; // Lx * Lz
        let expected_q = k_exact * dtdy * expected_area;
        assert!((area_tot - expected_area).abs() < 1e-12);
        assert!((q_tot - expected_q).abs() / expected_q.abs() < 1e-10);

        let (q_adi, area_adi) = compute_wall_heat_flux(
            &*world_mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            SolidWallThermal::Adiabatic,
            [false; 3],
            &SingleProcessComm::new(),
        );
        assert!((area_adi - expected_area).abs() < 1e-12);
        assert_eq!(q_adi, 0.0);
    }

    /// Regression test for the cold-wall hypersonic ghost-density defect
    /// (`T_stag / T_w > 2`, Wieting Mach 6.47: `T_i = 2263.4 K`, `T_w = 294.44 K`).
    ///
    /// `apply_ibm_ghost_bc` under `IsothermalGhostCellIbmPlugin` must keep the
    /// solid ghost cell density- and temperature-symmetric (`rho_g = rho_i`,
    /// `T_g = T_i`, `p_g = p_i`, `u_g = -u_i`) with zero clamping, so the
    /// inviscid Riemann flux across the fluid↔solid face has exact zero mass
    /// flux (impermeable wall) across Rusanov, HLLC, and AUSM+-up.
    #[test]
    fn cold_wall_hypersonic_ibm_preserves_inviscid_impermeability() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
        use field_efvm_solver::{CfdStatePlugin, FluxPlugin, IdealGasPlugin};
        use field_core::BoundarySide;

        let gas = IdealGas::air();
        let t_wall = 294.44_f64;
        let t_stag = 2263.4_f64; // T_stag / T_w = 7.69 > 2
        let p_stag = 35_231.8_f64;
        let rho_stag = p_stag / (gas.r_gas * t_stag);
        let v_approach = -120.0_f64; // fluid approaching the solid wall at y = 0.5
        let y_wall = 0.5_f64;

        type FluxBuilder = fn() -> FluxPlugin<UniformMesh>;
        let flux_builders: [(&str, FluxBuilder); 3] = [
            ("rusanov", FluxPlugin::<UniformMesh>::rusanov),
            ("hllc", FluxPlugin::<UniformMesh>::hllc),
            ("ausm_plus_up", || FluxPlugin::<UniformMesh>::ausm_plus_up(1.0)),
        ];

        for (scheme_name, make_flux) in flux_builders {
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

            let u_fluid =
                gas.prim_to_cons(&PrimVar::new(rho_stag, 0.0, v_approach, 0.0, p_stag, t_stag));
            let bcs = BoundaryRegistry::default()
                .with_axis(0, SlipWall)
                .with_axis(2, SlipWall)
                .with(BoundarySide::YLo, SlipWall)
                .with(BoundarySide::YHi, SlipWall);

            let mut app = App::new();
            app.add_plugins(FieldDefaultPlugins { mesh: cfg })
                .add_plugins(CfdStatePlugin::new(move |_| u_fluid))
                .add_plugins(IdealGasPlugin)
                .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
                .add_plugins(IsothermalGhostCellIbmPlugin::new(t_wall))
                .add_plugins(make_flux());
            app.add_resource(Viscosity::Sutherland);
            app.add_resource(Prandtl::AIR);
            app.prepare();

            let mut ghosts = IbmGhostCells::default();
            {
                let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let mut mask = reg.expect_mut::<SolidMask>("mask");
                let mut state = reg.expect_mut::<CfdState>("state");
                let [ni, nj, nk] = mesh.dims();
                let ng = mesh.n_ghost();
                for k in 0..nk + 2 * ng {
                    for j in 0..nj + 2 * ng {
                        for i in 0..ni + 2 * ng {
                            let c = mesh.idx_raw(i, j, k);
                            let cc = mesh.cell_centroid(c);
                            mask.solid[c] = cc[1] < y_wall;
                            // Uniform approaching fluid state on fluid side, stagnant on solid side.
                            state.u[c] = if mask.solid[c] {
                                gas.prim_to_cons(&PrimVar::new(
                                    rho_stag, 0.0, 0.0, 0.0, p_stag, t_stag,
                                ))
                            } else {
                                u_fluid
                            };
                        }
                    }
                }
                for i in 0..ni {
                    let c = mesh.idx(i, 1, 0);
                    let cc = mesh.cell_centroid(c);
                    let dist = y_wall - cc[1];
                    ghosts.cells.push((
                        c,
                        IbmGhostInfo {
                            cell_center: cc,
                            image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                            normal: [0.0, 1.0, 0.0],
                            body_id: 0,
                            wall_velocity: [0.0; 3],
                        },
                    ));
                }
            }
            app.add_resource(ghosts);
            app.run();

            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("state");

            // 1. Ghost cell must NOT clamp T_g or inflate rho_g.
            let c_solid = mesh.idx(0, 1, 0);
            let c_fluid = mesh.idx(0, 2, 0);
            let p_g = gas.cons_to_prim(&state.u[c_solid]);
            let p_f = gas.cons_to_prim(&state.u[c_fluid]);
            assert!(
                (p_g.rho / p_f.rho - 1.0).abs() < 1e-12,
                "{scheme_name}: cold-wall ghost density ratio must be 1.0, got {}",
                p_g.rho / p_f.rho
            );
            assert!(
                (p_g.t - p_f.t).abs() < 1e-10,
                "{scheme_name}: cold-wall ghost T must equal T_image ({}), got {}",
                p_f.t,
                p_g.t
            );
            assert!(
                (p_g.v + p_f.v).abs() < 1e-10,
                "{scheme_name}: ghost normal velocity must mirror (-{}), got {}",
                p_f.v,
                p_g.v
            );

            // 2. Inviscid mass flux across the wall face (j=1 <-> j=2) must be
            //    identically zero: on a uniform fluid column with fluid cell j=2
            //    and j=3 at identical state, the top face (j=2 <-> j=3) carries
            //    flux `rho_stag * v_approach` and the wall face must carry `0`,
            //    so `rhs[c_fluid].rho == -(rho_stag * v_approach - 0) / dy`.
            let dy = mesh.spacing(1, 2);
            let expected_rhs_rho = -(rho_stag * v_approach) / dy;
            let wall_mass_flux =
                (state.rhs[c_fluid].rho - expected_rhs_rho) * dy;
            assert!(
                wall_mass_flux.abs() < 1e-10 * (rho_stag * v_approach.abs()).max(1.0),
                "{scheme_name}: nonzero inviscid wall mass flux = {wall_mass_flux:.3e} kg/(m^2 s)"
            );
        }
    }

    #[test]
    fn radiative_eq_ibm_enforces_exact_surface_balance_and_heat_flux() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(0.2);
        let pr = Prandtl(0.71);
        let eps = 0.85;
        let t_fluid = 1900.0_f64;
        let y_wall = 0.5_f64;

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
        let p0 = 101325.0;

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(RadiativeEquilibriumGhostCellIbmPlugin::new(eps));
        app.add_resource(visc);
        app.add_resource(pr);
        app.prepare();

        let mut ghosts = IbmGhostCells::default();
        {
            let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut mask = world_reg.expect_mut::<SolidMask>("mask");
            let mut state = world_reg.expect_mut::<CfdState>("state");
            let [ni, nj, nk] = world_mesh.dims();
            let ng = world_mesh.n_ghost();
            for k in 0..nk + 2 * ng {
                for j in 0..nj + 2 * ng {
                    for i in 0..ni + 2 * ng {
                        let c = world_mesh.idx_raw(i, j, k);
                        let cc = world_mesh.cell_centroid(c);
                        mask.solid[c] = cc[1] < y_wall;
                        let t = if cc[1] >= y_wall { t_fluid } else { 300.0 };
                        let rho = p0 / (gas.r_gas * t);
                        state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p0, t));
                    }
                }
            }
            for i in 0..ni {
                let c = world_mesh.idx(i, 1, 0);
                let cc = world_mesh.cell_centroid(c);
                let dist = y_wall - cc[1];
                ghosts.cells.push((
                    c,
                    IbmGhostInfo {
                        cell_center: cc,
                        image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                        normal: [0.0, 1.0, 0.0],
                        body_id: 0,
                        wall_velocity: [0.0; 3],
                    },
                ));
            }
        }
        app.add_resource(ghosts);
        app.run();

        let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mask = world_reg.expect::<SolidMask>("mask");
        let state = world_reg.expect::<CfdState>("state");

        let c_solid = world_mesh.idx(0, 1, 0);
        let c_fluid = world_mesh.idx(0, 2, 0);
        let t_solid = gas.cons_to_prim(&state.u[c_solid]).t;
        let t_img = gas.cons_to_prim(&state.u[c_fluid]).t;
        let t_wall = 0.5 * (t_solid + t_img);

        let dn_wall = 0.5 * (1.0 / 4.0);
        let k_exact = thermal_conductivity_pr(visc.mu(t_img), gas.gamma, gas.r_gas, pr);
        let tw_expected = solve_radiative_equilibrium_temperature(t_img, k_exact, dn_wall, eps, 0.0);
        assert!((t_wall - tw_expected).abs() / tw_expected < 1e-12);

        let (q_tot, area_tot) = compute_wall_heat_flux(
            &*world_mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            SolidWallThermal::RadiativeEquilibrium {
                emissivity: eps,
                t_ambient: 0.0,
            },
            [false; 3],
            &SingleProcessComm::new(),
        );
        let expected_area = 0.5 * 0.25;
        let expected_q = eps * STEFAN_BOLTZMANN * t_wall.powi(4) * expected_area;
        assert!((area_tot - expected_area).abs() < 1e-12);
        assert!(
            (q_tot - expected_q).abs() / expected_q.abs() < 1e-10,
            "q_tot={q_tot:.6e} vs expected_q={expected_q:.6e}"
        );
    }

    #[test]
    fn radiative_eq_ibm_zero_emissivity_recovers_adiabatic() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(0.2);
        let pr = Prandtl(0.71);
        let t_fluid = 1500.0_f64;
        let y_wall = 0.5_f64;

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
        let p0 = 101325.0;

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(RadiativeEquilibriumGhostCellIbmPlugin::new(0.0));
        app.add_resource(visc);
        app.add_resource(pr);
        app.prepare();

        let mut ghosts = IbmGhostCells::default();
        {
            let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut mask = world_reg.expect_mut::<SolidMask>("mask");
            let mut state = world_reg.expect_mut::<CfdState>("state");
            let [ni, nj, nk] = world_mesh.dims();
            let ng = world_mesh.n_ghost();
            for k in 0..nk + 2 * ng {
                for j in 0..nj + 2 * ng {
                    for i in 0..ni + 2 * ng {
                        let c = world_mesh.idx_raw(i, j, k);
                        let cc = world_mesh.cell_centroid(c);
                        mask.solid[c] = cc[1] < y_wall;
                        let t = if cc[1] >= y_wall { t_fluid } else { 300.0 };
                        let rho = p0 / (gas.r_gas * t);
                        state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p0, t));
                    }
                }
            }
            for i in 0..ni {
                let c = world_mesh.idx(i, 1, 0);
                let cc = world_mesh.cell_centroid(c);
                let dist = y_wall - cc[1];
                ghosts.cells.push((
                    c,
                    IbmGhostInfo {
                        cell_center: cc,
                        image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                        normal: [0.0, 1.0, 0.0],
                        body_id: 0,
                        wall_velocity: [0.0; 3],
                    },
                ));
            }
        }
        app.add_resource(ghosts);
        app.run();

        let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mask = world_reg.expect::<SolidMask>("mask");
        let state = world_reg.expect::<CfdState>("state");
        let (q_tot, _) = compute_wall_heat_flux(
            &*world_mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            SolidWallThermal::RadiativeEquilibrium {
                emissivity: 0.0,
                t_ambient: 0.0,
            },
            [false; 3],
            &SingleProcessComm::new(),
        );
        assert!(q_tot.abs() < 1e-10, "expected zero heat flux, got {q_tot}");
    }

    #[test]
    fn field_thermal_uniform_matches_isothermal_bit_for_bit() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(0.01);
        let pr = Prandtl(0.71);
        let t_wall = 320.0_f64;
        let dtdy = 60.0_f64;
        let y_wall = 0.5_f64;
        let p0 = 101325.0;

        let cfg = UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 0.25],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let n_cells = UniformMesh::from_config(&cfg).n_cells_total();

        let run_case = |use_field: bool| -> (Vec<ConsVar>, (f64, f64)) {
            let mut app = App::new();
            app.add_plugins(FieldDefaultPlugins { mesh: cfg.clone() })
                .add_plugins(field_efvm_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
                .add_plugins(field_efvm_solver::IdealGasPlugin);
            if use_field {
                app.add_plugins(ThermalFieldGhostCellIbmPlugin::uniform(n_cells, t_wall));
            } else {
                app.add_plugins(IsothermalGhostCellIbmPlugin::new(t_wall));
            }
            app.add_resource(visc);
            app.add_resource(pr);
            app.prepare();

            let mut ghosts = IbmGhostCells::default();
            {
                let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
                let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let mut mask = world_reg.expect_mut::<SolidMask>("mask");
                let mut state = world_reg.expect_mut::<CfdState>("state");
                let [ni, nj, nk] = world_mesh.dims();
                let ng = world_mesh.n_ghost();
                for k in 0..nk + 2 * ng {
                    for j in 0..nj + 2 * ng {
                        for i in 0..ni + 2 * ng {
                            let c = world_mesh.idx_raw(i, j, k);
                            let cc = world_mesh.cell_centroid(c);
                            mask.solid[c] = cc[1] < y_wall;
                            let t = if cc[1] >= y_wall {
                                t_wall + dtdy * (cc[1] - y_wall)
                            } else {
                                999.0
                            };
                            let rho = p0 / (gas.r_gas * t);
                            state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p0, t));
                        }
                    }
                }
                for i in 0..ni {
                    let c = world_mesh.idx(i, 1, 0);
                    let cc = world_mesh.cell_centroid(c);
                    let dist = y_wall - cc[1];
                    ghosts.cells.push((
                        c,
                        IbmGhostInfo {
                            cell_center: cc,
                            image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                            normal: [0.0, 1.0, 0.0],
                            body_id: 0,
                            wall_velocity: [0.0; 3],
                        },
                    ));
                }
            }
            app.add_resource(ghosts);
            app.run();

            let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let thermal = app.get_resource_ref::<SolidWallThermal>().unwrap();
            let mask = world_reg.expect::<SolidMask>("mask");
            let state = world_reg.expect::<CfdState>("state");
            let q = compute_wall_heat_flux(
                &*world_mesh,
                &state,
                &mask,
                &gas,
                visc,
                pr,
                &*thermal,
                [false; 3],
                &SingleProcessComm::new(),
            );
            (state.u.clone(), q)
        };

        let (u_iso, q_iso) = run_case(false);
        let (u_fld, q_fld) = run_case(true);
        assert_eq!(u_fld, u_iso, "uniform SolidWallThermal::Field must match Isothermal bit-for-bit");
        assert_eq!(q_fld, q_iso, "uniform SolidWallThermal::Field heat flux must match Isothermal bit-for-bit");
    }

    #[test]
    fn spatially_varying_wall_temperature_field_heat_flux_accuracy() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(0.01);
        let pr = Prandtl(0.71);
        let k_exact = thermal_conductivity_pr(visc.mu(300.0), gas.gamma, gas.r_gas, pr);
        let y_wall = 0.5_f64;
        let y_top = 1.0_f64;
        let t_top = 600.0_f64;
        let lx = 2.0_f64;
        let lz = 0.25_f64;
        let p0 = 101325.0;

        // Spatially varying wall temperature T_w(x) = 300 + 120 * (x / Lx)
        // and linear-in-y fluid profile T(x, y) = T_w(x) + g(x) * (y - y_wall)
        // with g(x) = (T_top - T_w(x)) / (y_top - y_wall).
        let tw_fn = |x: f64| 300.0 + 120.0 * (x / lx);
        let grad_fn = |x: f64| (t_top - tw_fn(x)) / (y_top - y_wall);

        let cfg = UniformMeshConfig {
            nx: 8,
            ny: 4,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [lx, y_top, lz],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let init_mesh = UniformMesh::from_config(&cfg);
        let n_cells = init_mesh.n_cells_total();
        let mut t_field = vec![300.0; n_cells];
        for (c, slot) in t_field.iter_mut().enumerate() {
            let cc = init_mesh.cell_centroid(c);
            *slot = tw_fn(cc[0]);
        }

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(ThermalFieldGhostCellIbmPlugin::new(t_field));
        app.add_resource(visc);
        app.add_resource(pr);
        app.prepare();

        let mut ghosts = IbmGhostCells::default();
        let mut markers = IbmMarkers::default();
        {
            let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut mask = world_reg.expect_mut::<SolidMask>("mask");
            let mut state = world_reg.expect_mut::<CfdState>("state");
            let [ni, nj, nk] = world_mesh.dims();
            let ng = world_mesh.n_ghost();
            let dx = lx / (ni as f64);
            for k in 0..nk + 2 * ng {
                for j in 0..nj + 2 * ng {
                    for i in 0..ni + 2 * ng {
                        let c = world_mesh.idx_raw(i, j, k);
                        let cc = world_mesh.cell_centroid(c);
                        mask.solid[c] = cc[1] < y_wall;
                        let t = if cc[1] >= y_wall {
                            tw_fn(cc[0]) + grad_fn(cc[0]) * (cc[1] - y_wall)
                        } else {
                            // Deliberately wrong initial temperature; must be overwritten by mirror.
                            999.0
                        };
                        let rho = p0 / (gas.r_gas * t);
                        state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p0, t));
                    }
                }
            }
            for i in 0..ni {
                let c = world_mesh.idx(i, 1, 0);
                let cc = world_mesh.cell_centroid(c);
                let dist = y_wall - cc[1];
                ghosts.cells.push((
                    c,
                    IbmGhostInfo {
                        cell_center: cc,
                        image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                        normal: [0.0, 1.0, 0.0],
                        body_id: 0,
                        wall_velocity: [0.0; 3],
                    },
                ));
                markers.markers.push(IbmMarker {
                    body_id: 0,
                    position: [cc[0], y_wall, cc[2]],
                    normal: [0.0, 1.0, 0.0],
                    area: dx * lz,
                    wall_velocity: [0.0; 3],
                });
            }
        }
        app.add_resource(ghosts);
        app.run();

        let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let thermal = app.get_resource_ref::<SolidWallThermal>().unwrap();
        let mask = world_reg.expect::<SolidMask>("mask");
        let state = world_reg.expect::<CfdState>("state");

        // 1. Verify decoupled inviscid ghost reflection (T_g == T_i, rho_g == rho_i)
        //    and exact prescribed T_w(x_i) in the viscous face state at every x column.
        let [ni, _, _] = world_mesh.dims();
        let dx = lx / (ni as f64);
        let mut expected_q_total = 0.0;
        for i in 0..ni {
            let c_solid = world_mesh.idx(i, 1, 0);
            let c_fluid = world_mesh.idx(i, 2, 0);
            let x = world_mesh.cell_centroid(c_solid)[0];
            let prim_solid = gas.cons_to_prim(&state.u[c_solid]);
            let prim_fluid = gas.cons_to_prim(&state.u[c_fluid]);
            assert!(
                (prim_solid.t - prim_fluid.t).abs() < 1e-10
                    && (prim_solid.rho - prim_fluid.rho).abs() < 1e-10,
                "i={i}: decoupled inviscid ghost must keep T_g=T_i and rho_g=rho_i"
            );
            let tw_expected = tw_fn(x);
            assert!(
                (thermal.wall_temperature(c_solid).unwrap() - tw_expected).abs() < 1e-12,
                "i={i}: field wall_temperature != expected T_w(x)={tw_expected}"
            );
            expected_q_total += k_exact * grad_fn(x) * dx * lz;
        }

        // 2. Verify local per-cell staircase heat flux q_w(x_i) at every x column.
        let per_cell = compute_wall_heat_flux_per_cell(
            &*world_mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            &*thermal,
            [false; 3],
        );
        assert_eq!(per_cell.len(), ni);
        for &(c, q_cell, area_cell) in &per_cell {
            let x = world_mesh.cell_centroid(c)[0];
            let q_flux_local = q_cell / area_cell;
            let q_flux_exact = k_exact * grad_fn(x);
            assert!(
                (q_flux_local - q_flux_exact).abs() / q_flux_exact.abs() < 1e-10,
                "cell {c} (x={x}): local q_w={q_flux_local} != exact {q_flux_exact}"
            );
        }

        // 3. Verify integrated wall heat flux matches exact spatial integral.
        let (q_tot, area_tot) =
            compute_wall_heat_flux(
                &*world_mesh,
                &state,
                &mask,
                &gas,
                visc,
                pr,
                &*thermal,
                [false; 3],
                &SingleProcessComm::new(),
            );
        assert!((area_tot - lx * lz).abs() < 1e-12);
        assert!((q_tot - expected_q_total).abs() / expected_q_total.abs() < 1e-10);

        // 4. Verify spatially varying analytic-marker heat flux profile & integral.
        let make_sample = || TractionSample {
            mesh: &*world_mesh,
            state: &state,
            mask: &mask,
            eos: &gas,
            sample_offset: 0.125, // lands directly on the j=2 fluid cell center (y = 0.625)
            visc,
            wraps: [false; 3],
        };
        let profile = compute_marker_heat_flux_profile(make_sample(), &markers, &gas, pr, |_, m| {
            tw_fn(m.position[0])
        });
        assert_eq!(profile.len(), ni);
        for (idx, &q_m) in profile.iter().enumerate() {
            let x = markers.markers[idx].position[0];
            let q_exact = k_exact * grad_fn(x);
            assert!(
                (q_m - q_exact).abs() / q_exact.abs() < 1e-10,
                "marker {idx} (x={x}): q_m={q_m} != exact {q_exact}"
            );
        }
        let (q_m_tot, area_m_tot) =
            compute_marker_heat_flux_with(make_sample(), &markers, &gas, pr, |_, m| {
                tw_fn(m.position[0])
            });
        assert!((area_m_tot - lx * lz).abs() < 1e-12);
        assert!((q_m_tot - expected_q_total).abs() / expected_q_total.abs() < 1e-10);
    }

    #[test]
    fn quasi_steady_two_way_thermal_feedback_with_spatially_varying_wall() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, IsothermalWall, SlipWall};
        use field_efvm_solver::{
            CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, QuasiSteadyConfig,
            QuasiSteadyWallDriver, SolverConfig, SolverPlugin,
        };
        use field_core::BoundarySide;

        let gas = IdealGas::air();
        // Compact 4x4 domain (H = 0.15 m) with high thermal diffusivity so RK3
        // relaxes each quasi-steady epoch to steady state in ~1000 steps.
        let visc = Viscosity::Constant(0.5);
        let pr = Prandtl(0.71);
        let p0 = 101325.0;
        let t_top = 600.0;
        let y_wall = 0.05; // face between j=0 (solid) and j=1 (fluid) when ny=4, Ly=0.20
        let lx = 0.20;
        let ly = 0.20;
        let lz = 0.05;

        let cfg = UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [lx, ly, lz],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let init_mesh = UniformMesh::from_config(&cfg);
        let n_cells = init_mesh.n_cells_total();

        // Initial spatially varying wall temperature: cooler on left (300 K), warmer on right (420 K).
        let mut tw_field = vec![300.0; n_cells];
        for (c, slot) in tw_field.iter_mut().enumerate() {
            let x = init_mesh.cell_centroid(c)[0];
            *slot = 300.0 + 120.0 * (x / lx);
        }

        let bcs = BoundaryRegistry::default()
            .with_axis(0, SlipWall)
            .with_axis(2, SlipWall)
            .with(BoundarySide::YLo, IsothermalWall::stationary(300.0))
            .with(BoundarySide::YHi, IsothermalWall::stationary(t_top));

        let init_fn = move |cc: Vec3| {
            let tw = 300.0 + 120.0 * (cc[0] / lx);
            let frac = ((cc[1] - y_wall) / (ly - y_wall)).clamp(0.0, 1.0);
            let t = tw + (t_top - tw) * frac;
            let rho = p0 / (gas.r_gas * t);
            gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p0, t))
        };

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(CfdStatePlugin::new(init_fn))
            .add_plugins(IdealGasPlugin)
            .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.4,
                viscous: true,
                fixed_dt: None,
            }))
            .add_plugins(ThermalFieldGhostCellIbmPlugin::new(tw_field.clone()));
        app.add_resource(visc);
        app.add_resource(pr);
        app.prepare();

        // Mark j=0 (and y < y_wall ghost layer) as solid, register IBM ghosts for j=0.
        let mut ghosts = IbmGhostCells::default();
        let mut wall_cells = Vec::new();
        {
            let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut mask = world_reg.expect_mut::<SolidMask>("mask");
            let [ni, nj, nk] = world_mesh.dims();
            let ng = world_mesh.n_ghost();
            for k in 0..nk + 2 * ng {
                for j in 0..nj + 2 * ng {
                    for i in 0..ni + 2 * ng {
                        let c = world_mesh.idx_raw(i, j, k);
                        mask.solid[c] = world_mesh.cell_centroid(c)[1] < y_wall;
                    }
                }
            }
            for i in 0..ni {
                let c = world_mesh.idx(i, 0, 0);
                let cc = world_mesh.cell_centroid(c);
                let dist = y_wall - cc[1];
                ghosts.cells.push((
                    c,
                    IbmGhostInfo {
                        cell_center: cc,
                        image_point: [cc[0], cc[1] + 2.0 * dist, cc[2]],
                        normal: [0.0, 1.0, 0.0],
                        body_id: 0,
                        wall_velocity: [0.0; 3],
                    },
                ));
                wall_cells.push(c);
            }
        }
        app.add_resource(ghosts);

        // Two-way quasi-steady periodic coupling over 4 epochs with lumped solid heating:
        // T_w(x_i, t_{k+1}) = T_w(x_i, t_k) + (dt_couple / C_wall) * q_w(x_i, t_k).
        let coupling_times = QuasiSteadyWallDriver::uniform_coupling_times(0.0, 1.0, 4);
        let c_wall = 25_000.0; // J / (m^2 K) lumped thermal capacitance
        let dt_couple = 1.0;

        let mut driver = QuasiSteadyWallDriver::new(
            QuasiSteadyConfig::new()
                .with_steady_tol(1e-5)
                .with_check_interval(50)
                .with_min_steps(50)
                .with_max_steps(20_000),
        );

        let mut q_total_history = Vec::new();
        let mut tw_left_history = Vec::new();
        let mut tw_right_history = Vec::new();

        let initial_thermal = SolidWallThermal::Field(tw_field.clone());
        let reports = driver.run_periodic::<UniformMesh>(
            &mut app,
            &coupling_times,
            initial_thermal,
            |_report, app| {
                let world_mesh = app.get_resource_ref::<UniformMesh>().unwrap();
                let world_reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let thermal = app.get_resource_ref::<SolidWallThermal>().unwrap();
                let mask = world_reg.expect::<SolidMask>("mask");
                let state = world_reg.expect::<CfdState>("state");

                let per_cell = compute_wall_heat_flux_per_cell(
                    &*world_mesh,
                    &state,
                    &mask,
                    &gas,
                    visc,
                    pr,
                    &*thermal,
                    [false; 3],
                );
                assert_eq!(per_cell.len(), wall_cells.len());

                let (q_tot, _) = compute_wall_heat_flux(
                    &*world_mesh,
                    &state,
                    &mask,
                    &gas,
                    visc,
                    pr,
                    &*thermal,
                    [false; 3],
                    &SingleProcessComm::new(),
                );
                q_total_history.push(q_tot);
                tw_left_history.push(tw_field[wall_cells[0]]);
                tw_right_history.push(tw_field[*wall_cells.last().unwrap()]);

                // Cooler left end must receive strictly higher heat flux than warmer right end.
                let q_left = per_cell[0].1 / per_cell[0].2;
                let q_right = per_cell.last().unwrap().1 / per_cell.last().unwrap().2;
                assert!(
                    q_left > q_right && q_right > 0.0,
                    "expected q_left ({q_left}) > q_right ({q_right}) > 0"
                );

                // Advance mock material-response wall temperature field using local q_w(x).
                for &(c, q_cell, area_cell) in &per_cell {
                    let q_local = q_cell / area_cell;
                    tw_field[c] = (tw_field[c] + (dt_couple / c_wall) * q_local).min(t_top - 1.0);
                }
                Some(SolidWallThermal::Field(tw_field.clone()))
            },
        );

        assert_eq!(reports.len(), 4);
        for r in &reports {
            assert!(
                r.converged(),
                "epoch {} did not converge: stop_reason={:?}, steps={}, rel_change={:.3e}",
                r.epoch,
                r.stop_reason,
                r.steps_taken,
                r.final_rel_change
            );
        }

        // Physical two-way thermal feedback: wall heats up monotonically while
        // total heat flux into the solid drops monotonically.
        for k in 1..reports.len() {
            assert!(
                tw_left_history[k] > tw_left_history[k - 1],
                "left wall temperature should rise: {:?}",
                tw_left_history
            );
            assert!(
                tw_right_history[k] > tw_right_history[k - 1],
                "right wall temperature should rise: {:?}",
                tw_right_history
            );
            assert!(
                q_total_history[k] < q_total_history[k - 1],
                "total heat flux should decrease as wall heats up: {:?}",
                q_total_history
            );
        }
    }

    #[test]
    fn stretched_cartesian_ibm_trilinear_image_projection_and_wall_flux_consistency() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let visc = Viscosity::Sutherland;
        let pr = Prandtl::AIR;
        let t_wall = 294.4444;
        let p0 = 35_000.0;

        // Wall-clustered stretched x_edges and y_edges around a cylinder stagnation zone.
        let x_edges = UniformMeshConfig::geometric_edges(24, -2.0, 0.4, 0.92);
        let y_half_pos = UniformMeshConfig::geometric_edges(12, 0.0, 2.0, 1.15);
        let mut y_edges: Vec<f64> = y_half_pos.iter().skip(1).rev().map(|&y| -y).collect();
        y_edges.extend_from_slice(&y_half_pos);
        let cfg = UniformMeshConfig {
            nx: x_edges.len() - 1,
            ny: y_edges.len() - 1,
            nz: 1,
            ng: 2,
            bounds_lo: [-2.0, -2.0, -0.05],
            bounds_hi: [0.4, 2.0, 0.05],
            x_edges: Some(x_edges),
            y_edges: Some(y_edges),
            z_edges: None,
        };
        let cyl = Cylinder { center_xy: [0.0, 0.0], radius: 1.0 };
        let freestream = gas.prim_to_cons(&PrimVar::new(0.01, 100.0, 0.0, 0.0, p0, 1500.0));

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(move |_| freestream))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(IsothermalGhostCellIbmPlugin::new(t_wall))
            .add_plugins(CylinderIbmPlugin::new(cyl, freestream));
        app.add_resource(visc);
        app.add_resource(pr);
        app.prepare();

        // Populate fluid cells with an exact linear temperature and velocity field:
        // T(x, y) = 1200 + 200*x + 150*y, u(x, y) = 80 + 10*x - 5*y, v = 0.
        app.run();
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mask = reg.expect::<SolidMask>("mask");
            let mut state = reg.expect_mut::<CfdState>("state");
            for c in 0..mesh.n_cells_total() {
                let cc = mesh.cell_centroid(c);
                if !mask.solid[c] {
                    let t = 1200.0 + 200.0 * cc[0] + 150.0 * cc[1];
                    let u = 80.0 + 10.0 * cc[0] - 5.0 * cc[1];
                    let rho = p0 / (gas.r_gas * t);
                    state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p0, t));
                }
            }
            // Verify trilinear sampling on a stretched fluid point reproduces the linear field exactly.
            let probe = [-1.42, 0.37, 0.0];
            let sampled = sample_trilinear(&*mesh, &state, &mask, &gas, probe)
                .expect("fluid probe on stretched mesh must succeed");
            let t_exact = 1200.0 + 200.0 * probe[0] + 150.0 * probe[1];
            let u_exact = 80.0 + 10.0 * probe[0] - 5.0 * probe[1];
            assert!(
                (sampled.t - t_exact).abs() < 1e-10,
                "stretched trilinear T mismatch: got {}, expected {}",
                sampled.t,
                t_exact
            );
            assert!(
                (sampled.u - u_exact).abs() < 1e-10,
                "stretched trilinear u mismatch: got {}, expected {}",
                sampled.u,
                u_exact
            );
        }

        // Run one substep so apply_ibm_ghost_bc mirrors every ghost cell on the stretched grid.
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mask = reg.expect::<SolidMask>("mask");
        let ghosts = app.get_resource_ref::<IbmGhostCells>().unwrap();
        let state = reg.expect::<CfdState>("state");

        assert!(!ghosts.cells.is_empty(), "cylinder must have ghost cells on stretched mesh");
        for &(idx, info) in &ghosts.cells {
            let p_g = gas.cons_to_prim(&state.u[idx]);
            assert!(
                p_g.rho.is_finite() && p_g.rho > 0.0 && p_g.t.is_finite() && p_g.t > 200.0,
                "ghost cell {idx} at {:?} has invalid mirrored state: {p_g:?}",
                info.cell_center
            );
            // Decoupled isothermal IBM must never clamp cold-wall ghost temperatures.
            assert!(
                p_g.t > t_wall,
                "decoupled isothermal ghost temperature should equal image T (> {t_wall}), got {}",
                p_g.t
            );
        }

        // Verify compute_wall_heat_flux matches field_efvm_solver's viscous energy RHS integral
        // over all fluid cells adjacent to the stretched isothermal solid boundary.
        let (q_wall, area_wall) = compute_wall_heat_flux(
            &*mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            SolidWallThermal::Isothermal(t_wall),
            [false; 3],
            &SingleProcessComm::new(),
        );
        let per_cell = compute_wall_heat_flux_per_cell(
            &*mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            SolidWallThermal::Isothermal(t_wall),
            [false; 3],
        );
        let q_sum: f64 = per_cell.iter().map(|&(_, q, _)| q).sum();
        let a_sum: f64 = per_cell.iter().map(|&(_, _, a)| a).sum();
        assert!((q_wall - q_sum).abs() <= 1e-10 * q_wall.abs().max(1.0));
        assert!((area_wall - a_sum).abs() <= 1e-12 * area_wall.max(1.0));
        assert!(q_wall > 0.0 && area_wall > 0.0);

        // Compare directly against field_efvm_solver::assemble_viscous_pr_thermal on a quiescent
        // uniform-temperature stretched fluid field around the same cylinder mask:
        // Σ_{fluid c} V_c * rhs[c].rho_e must equal -q_wall to machine precision.
        let n = mesh.n_cells_total();
        let t_unif = 1500.0;
        let rho_unif = p0 / (gas.r_gas * t_unif);
        let u_unif = vec![gas.prim_to_cons(&PrimVar::new(rho_unif, 0.0, 0.0, 0.0, p0, t_unif)); n];
        let mut s_visc = CfdState { u: u_unif, rhs: vec![ConsVar::ZERO; n], u0: vec![ConsVar::ZERO; n] };
        field_efvm_solver::assemble_viscous_pr_thermal(
            &*mesh,
            &mut s_visc,
            Some(&mask),
            &gas,
            &visc,
            pr,
            SolidWallThermal::Isothermal(t_wall),
        );
        let (q_wall_unif, _) = compute_wall_heat_flux(
            &*mesh,
            &s_visc,
            &mask,
            &gas,
            visc,
            pr,
            SolidWallThermal::Isothermal(t_wall),
            [false; 3],
            &SingleProcessComm::new(),
        );
        let [ni, nj, nk] = mesh.dims();
        let mut solver_heat_loss = 0.0;
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    if !mask.solid[c] {
                        solver_heat_loss -= mesh.cell_volume(c) * s_visc.rhs[c].rho_e;
                    }
                }
            }
        }
        let rel_err = (solver_heat_loss - q_wall_unif).abs() / q_wall_unif.abs();
        assert!(
            rel_err < 1e-12,
            "stretched-grid wall heat flux mismatch between field_efvm_ibm ({q_wall_unif:.6e}) and field_efvm_solver ({solver_heat_loss:.6e}), rel_err={rel_err:.3e}"
        );

        // Verify compute_wall_forces uses fluid-side spacing on stretched shear flow.
        let (fp, fv) = compute_wall_forces(&*mesh, &state, &mask, &gas, visc, [false; 3]);
        assert!(fp.iter().all(|v| v.is_finite()) && fv.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn stretched_cartesian_adiabatic_ghost_plugin_and_surface_sampler() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let visc = Viscosity::Sutherland;
        let pr = Prandtl::AIR;
        let t_wall = 294.4444;
        let p0 = 35_000.0;

        // Non-uniform wall-clustered x_edges and symmetric y_edges around a cylinder.
        let x_edges = UniformMeshConfig::geometric_edges(24, -2.0, 0.4, 0.92);
        let y_half_pos = UniformMeshConfig::geometric_edges(12, 0.0, 2.0, 1.15);
        let mut y_edges: Vec<f64> = y_half_pos.iter().skip(1).rev().map(|&y| -y).collect();
        y_edges.extend_from_slice(&y_half_pos);
        let cfg = UniformMeshConfig {
            nx: x_edges.len() - 1,
            ny: y_edges.len() - 1,
            nz: 1,
            ng: 2,
            bounds_lo: [-2.0, -2.0, -0.05],
            bounds_hi: [0.4, 2.0, 0.05],
            x_edges: Some(x_edges),
            y_edges: Some(y_edges),
            z_edges: None,
        };
        let cyl = Cylinder { center_xy: [0.0, 0.0], radius: 1.0 };
        let freestream = gas.prim_to_cons(&PrimVar::new(0.01, 120.0, 0.0, 0.0, p0, 1800.0));

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(move |_| freestream))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(GhostCellIbmPlugin)
            .add_plugins(CylinderIbmPlugin::new(cyl, freestream));
        app.prepare();

        // Populate fluid cells with a uniform quiescent-pressure, linear-T, constant-u field.
        app.run();
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mask = reg.expect::<SolidMask>("mask");
            let mut state = reg.expect_mut::<CfdState>("state");
            for c in 0..mesh.n_cells_total() {
                let cc = mesh.cell_centroid(c);
                if !mask.solid[c] {
                    let t = 1400.0 + 100.0 * cc[0];
                    let rho = p0 / (gas.r_gas * t);
                    state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 120.0, -30.0, 0.0, p0, t));
                }
            }
        }

        // Run one substep so GhostCellIbmPlugin mirrors every ghost cell on the stretched grid.
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mask = reg.expect::<SolidMask>("mask");
        let ghosts = app.get_resource_ref::<IbmGhostCells>().unwrap();
        let state = reg.expect::<CfdState>("state");

        assert!(!ghosts.cells.is_empty());
        for &(idx, info) in &ghosts.cells {
            let p_g = gas.cons_to_prim(&state.u[idx]);
            assert!(
                p_g.rho.is_finite() && p_g.rho > 0.0 && p_g.t.is_finite() && p_g.p.is_finite(),
                "adiabatic ghost cell {idx} at {:?} invalid: {p_g:?}",
                info.cell_center
            );
            // Adiabatic no-slip mirror must invert constant velocity u_g = -u_i.
            assert!(
                (p_g.u + 120.0).abs() < 1e-8 && (p_g.v - 30.0).abs() < 1e-8,
                "adiabatic stretched ghost velocity mismatch: got ({}, {}), expected (-120, 30)",
                p_g.u,
                p_g.v
            );
        }

        // Verify surface_sampler::sample_cylinder_surface_at_angle on the stretched grid.
        let offset = 0.25;
        let ctx = SurfaceSamplerContext {
            mesh: &*mesh,
            state: &state,
            mask: &mask,
            gas: &gas,
            visc,
            pr,
            sample_offset: offset,
        };
        let s0 = sample_cylinder_surface_at_angle(&ctx, &cyl, 0.0, 0.0, t_wall)
            .expect("stagnation sample on stretched mesh must succeed");
        let t_exact = 1400.0 + 100.0 * (-(cyl.radius + offset));
        assert!((s0.pressure - p0).abs() / p0 < 1e-10);
        assert!((s0.temperature - t_exact).abs() < 1e-9);
        assert!(s0.heat_flux.is_finite() && s0.heat_flux > 0.0);
    }
}
