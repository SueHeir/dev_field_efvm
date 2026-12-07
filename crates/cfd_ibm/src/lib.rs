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
//! particle stack are the future `grass_multi` story.
//!
//! Scope (this pass): the core ghost-cell mechanism + mask + cylinder geometry.
//! Surface-marker drag integration (toy-cfd's `compute_*_wall_loadings`) is the
//! remaining diagnostic layer.

use cfd_eos::{
    thermal_conductivity_cp, Eos, EosResource, Prandtl, TransportModel, Viscosity,
};
pub use cfd_eos::{
    solve_radiative_equilibrium_detailed, solve_radiative_equilibrium_temperature,
    RadiativeEqSolveResult, STEFAN_BOLTZMANN,
};
use cfd_state::{CfdState, ConsVar, PrimVar, SolidMask};
pub use cfd_state::SolidWallThermal;
use field_core::{register_field_data, FieldRegistry, MeshScheduleSet, StructuredMesh, UniformMesh, Vec3};
use grass_app::prelude::*;
use grass_scheduler::{Res, ResMut};

mod cutcell;
pub use cutcell::{Body, CutCellMetrics, Sphere};

pub mod sphere;
pub use sphere::{SphereBodies, SphereBody, SphereIbmPlugin, SphereMarkerCfg};

pub mod coupling;
pub use coupling::{
    beta_gidaspow, cd_clift_grace_weber, cd_schiller_naumann, drag_force_from_beta,
    sphere_drag_force, terminal_velocity, terminal_velocity_stokes, InterphaseForces,
    ParticleKinematics, ParticleSet,
};

pub mod surface_sampler;
pub use surface_sampler::{
    extract_azimuthal_profile, extract_azimuthal_profile_with_wall_temp, extract_surface_profile,
    extract_surface_profile_with_wall_temp, find_surface_along_ray, sample_fluid_trilinear,
    sample_surface_point, uniform_angles_rad, AzimuthalPlane, CurvedBodySdf, SurfaceProfile,
    SurfaceSample, SurfaceSamplerContext,
};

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
    let (lo, t) = mesh.locate(point)?;
    let mut acc = [0.0f64; 6];
    let mut total_w = 0.0f64;
    for di in 0..2 {
        let wx = if di == 0 { 1.0 - t[0] } else { t[0] };
        for dj in 0..2 {
            let wy = if dj == 0 { 1.0 - t[1] } else { t[1] };
            for dk in 0..2 {
                let wz = if dk == 0 { 1.0 - t[2] } else { t[2] };
                let c = mesh.idx_raw(lo[0] + di, lo[1] + dj, lo[2] + dk);
                if mask.solid[c] {
                    continue;
                }
                let u = &state.u[c];
                // Skip uninitialized corner-halo cells (ρ=0 → cons_to_prim NaN)
                // and any non-finite state; treat them as solid for sampling.
                if !u.rho.is_finite() || u.rho <= 0.0 {
                    continue;
                }
                let w = wx * wy * wz;
                let p = eos.cons_to_prim(u);
                acc[0] += w * p.rho;
                acc[1] += w * p.u;
                acc[2] += w * p.v;
                acc[3] += w * p.w;
                acc[4] += w * p.p;
                acc[5] += w * p.t;
                total_w += w;
            }
        }
    }
    if total_w < 1e-12 {
        return None;
    }
    let inv = 1.0 / total_w;
    Some(PrimVar::new(acc[0] * inv, acc[1] * inv, acc[2] * inv, acc[3] * inv, acc[4] * inv, acc[5] * inv))
}

// ─── Systems ─────────────────────────────────────────────────────────────────

/// `Setup`: mark cells inside any cylinder as solid (and flip back any that left),
/// seeding flipped cells with the stagnant/ambient state.
fn refresh_cylinder_mask<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    cyls: Res<CylindersResource>,
    consts: Res<MaskConsts>,
) {
    let mut mask = reg.expect_mut::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let [ni, nj, nk] = mesh.dims();
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                let cc = mesh.cell_centroid(c);
                let inside = cyls.0.iter().any(|cy| cy.signed_distance(cc) < 0.0);
                let was = mask.solid[c];
                if inside && !was {
                    mask.solid[c] = true;
                    state.u[c] = consts.stagnant;
                    state.rhs[c] = ConsVar::ZERO;
                } else if !inside && was {
                    mask.solid[c] = false;
                    state.u[c] = consts.ambient;
                    state.rhs[c] = ConsVar::ZERO;
                }
            }
        }
    }
}

/// `Setup`: (re)build the ghost-cell list — solid cells with ≥1 fluid neighbor,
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

/// `PreFlux`: the per-substep ghost mirror. For each solid ghost cell, sample the
/// fluid at the image point and write the mirrored state (`u_g = 2 u_wall − u_i`).
///
/// Thermal treatment is governed by the optional [`SolidWallThermal`] resource:
/// - `Adiabatic` (or absent): `T_g = T_i`, `rho_g = rho_i`, `p_g = p_i`.
/// - `Isothermal(t_wall)`: `T_g = max(2 t_wall − T_i, 0.1 t_wall)`,
///   `p_g = p_i`, `rho_g = rho_i * (T_i / T_g)` so the ideal-gas EOS recovers
///   `T_g` and the wall-midpoint temperature equals `t_wall`.
/// - `RadiativeEquilibrium { emissivity, t_ambient }`: solves
///   `(k / dn_wall) (T_i - T_w) = emissivity * sigma * (T_w^4 - t_ambient^4)`
///   via damped Newton (`dn_wall = 0.5 * ||image_point - cell_center||`) and
///   reflects `T_g = max(2 T_w - T_i, 0.1 T_w)` at zero normal pressure gradient.
#[allow(clippy::too_many_arguments)]
fn apply_ibm_ghost_bc<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    ghosts: Res<IbmGhostCells>,
    eos: Res<EosResource>,
    thermal: Option<Res<SolidWallThermal>>,
    transport: Option<Res<TransportModel>>,
    visc: Option<Res<Viscosity>>,
    pr: Option<Res<Prandtl>>,
) {
    if ghosts.cells.is_empty() {
        return;
    }
    let eos: &dyn Eos = &*eos.0;
    let wall_thermal = thermal.as_deref().copied().unwrap_or(SolidWallThermal::Adiabatic);
    let transport_ref = transport.as_deref().copied();
    let visc_ref = visc.as_deref().copied();
    let pr_val = pr.as_deref().copied().unwrap_or(Prandtl::AIR);
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    for (idx, info) in &ghosts.cells {
        let Some(image) = sample_trilinear(&*mesh, &state, &mask, eos, info.image_point) else {
            continue;
        };
        let uw = info.wall_velocity;
        let (rho_g, t_g) = match wall_thermal {
            SolidWallThermal::Adiabatic => (image.rho, image.t),
            SolidWallThermal::Isothermal(t_wall) => {
                let t_g = (2.0 * t_wall - image.t).max(0.1 * t_wall);
                let rho_g = image.rho * (image.t / t_g);
                (rho_g, t_g)
            }
            SolidWallThermal::RadiativeEquilibrium { emissivity, t_ambient } => {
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
                let t_g = (2.0 * t_wall - image.t).max(0.1 * t_wall);
                let rho_g = image.rho * (image.t / t_g);
                (rho_g, t_g)
            }
        };
        let mirrored = PrimVar::new(
            rho_g,
            2.0 * uw[0] - image.u,
            2.0 * uw[1] - image.v,
            2.0 * uw[2] - image.w,
            image.p,
            t_g,
        );
        state.u[*idx] = eos.prim_to_cons(&mirrored);
    }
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
/// (`μ·u_tang/(½ wall-distance)·A`) acts along the fluid motion.
pub fn compute_wall_forces<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    visc: Viscosity,
) -> (Vec3, Vec3) {
    let mut f_p = [0.0; 3];
    let mut f_v = [0.0; 3];
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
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
                let (dx, dy, dz) = (mesh.spacing(0, i), mesh.spacing(1, j), mesh.spacing(2, k));
                let face_area = [dy * dz, dx * dz, dx * dy];
                let dn = [dx, dy, dz];
                let nbrs = [
                    (mesh.idx_raw(ir + 1, jr, kr), 0usize, 1.0),
                    (mesh.idx_raw(ir - 1, jr, kr), 0, -1.0),
                    (mesh.idx_raw(ir, jr + 1, kr), 1, 1.0),
                    (mesh.idx_raw(ir, jr - 1, kr), 1, -1.0),
                    (mesh.idx_raw(ir, jr, kr + 1), 2, 1.0),
                    (mesh.idx_raw(ir, jr, kr - 1), 2, -1.0),
                ];
                for (nbr, dim, sign) in nbrs {
                    if mask.solid[nbr] {
                        continue;
                    }
                    let u = &state.u[nbr];
                    // Pressure acts on the solid along −n̂_out.
                    f_p[dim] -= eos.pressure(u) * sign * face_area[dim];
                    // Viscous shear from no-slip gradient ≈ u_tang / (½ dn).
                    let prim = eos.cons_to_prim(u);
                    let mu = visc.mu(prim.t);
                    let vel = [prim.u, prim.v, prim.w];
                    for td in 0..3 {
                        if td != dim {
                            f_v[td] += mu * vel[td] / (0.5 * dn[dim]) * face_area[dim];
                        }
                    }
                }
            }
        }
    }
    (f_p, f_v)
}

/// Latest wall force on the immersed body (pressure + viscous), refreshed each
/// `Output` phase by [`GhostCellIbmPlugin`].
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
    eos: Res<EosResource>,
    visc: Res<Viscosity>,
    mut force: ResMut<WallForce>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let state = reg.expect::<CfdState>("CfdState not registered");
    let (p, v) = compute_wall_forces(&*mesh, &state, &mask, &*eos.0, *visc);
    force.pressure = p;
    force.viscous = v;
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
/// vs the staircase [`WallForce`]). Refreshed each `Output` phase.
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
}

/// Integrate pressure + viscous traction over the markers. Each marker samples
/// the fluid one [`sample_offset`](TractionSample::sample_offset) (≈ a cell
/// width) out along its normal: pressure traction `−p·n̂·A`, viscous traction
/// `μ·u_tangential/offset·A`. Marker areas are analytic, so the result is
/// insensitive to the staircase mask.
pub fn compute_marker_loadings<M: StructuredMesh>(
    sample: TractionSample<'_, M>,
    markers: &IbmMarkers,
) -> (Vec3, Vec3) {
    let TractionSample { mesh, state, mask, eos, sample_offset, visc } = sample;
    let mut fp = [0.0; 3];
    let mut fv = [0.0; 3];
    for m in &markers.markers {
        let sp = [
            m.position[0] + sample_offset * m.normal[0],
            m.position[1] + sample_offset * m.normal[1],
            m.position[2] + sample_offset * m.normal[2],
        ];
        let Some(img) = sample_trilinear(mesh, state, mask, eos, sp) else {
            continue;
        };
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
            fv[d] += mu * ut / sample_offset * m.area;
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
pub fn compute_marker_loadings_per_body<M: StructuredMesh>(
    sample: TractionSample<'_, M>,
    markers: &IbmMarkers,
    centers: &[Vec3],
) -> Vec<BodyLoad> {
    let TractionSample { mesh, state, mask, eos, sample_offset, visc } = sample;
    let n_bodies = centers.len();
    let mut out = vec![BodyLoad::default(); n_bodies];
    for m in &markers.markers {
        let b = m.body_id as usize;
        if b >= n_bodies {
            continue;
        }
        let sp = [
            m.position[0] + sample_offset * m.normal[0],
            m.position[1] + sample_offset * m.normal[1],
            m.position[2] + sample_offset * m.normal[2],
        ];
        let Some(img) = sample_trilinear(mesh, state, mask, eos, sp) else {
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

/// `Setup`: place markers uniformly around each cylinder (`n_theta × n_z`), with
/// analytic per-marker area `2π r L_z / (n_theta n_z)`.
fn compute_cylinder_markers<M: StructuredMesh>(
    mesh: Res<M>,
    cyls: Res<CylindersResource>,
    mut markers: ResMut<IbmMarkers>,
) {
    markers.markers.clear();
    if cyls.0.is_empty() {
        return;
    }
    let [_, _, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let z_lo = mesh.cell_centroid(mesh.idx_raw(ng, ng, ng))[2] - 0.5 * mesh.spacing(2, 0);
    let z_hi = mesh.cell_centroid(mesh.idx_raw(ng, ng, ng + nk - 1))[2] + 0.5 * mesh.spacing(2, nk - 1);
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

/// `Output`: refresh the marker-integrated [`MarkerForce`].
fn marker_force_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    markers: Res<IbmMarkers>,
    visc: Res<Viscosity>,
    mut force: ResMut<MarkerForce>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let state = reg.expect::<CfdState>("CfdState not registered");
    let dx = mesh.spacing(0, 0);
    let sample = TractionSample {
        mesh: &*mesh,
        state: &state,
        mask: &mask,
        eos: &*eos.0,
        sample_offset: dx,
        visc: *visc,
    };
    let (p, v) = compute_marker_loadings(sample, &markers);
    force.pressure = p;
    force.viscous = v;
}

/// Staircase wall heat transfer integrated over solid↔fluid faces.
///
/// Returns `(total_heat_into_solid, total_staircase_area)` where positive
/// `total_heat_into_solid` (W) means heat flows *from* the fluid *into* the
/// solid (`q_into_solid = k * (T_fluid - T_solid_ghost) / dn` summed over faces,
/// matching the solver's conservative conductive face flux).
pub fn compute_wall_heat_flux<M: StructuredMesh, E: Eos + ?Sized>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &E,
    visc: Viscosity,
    pr: Prandtl,
) -> (f64, f64) {
    let mut q_total = 0.0;
    let mut area_total = 0.0;
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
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
                let (dx, dy, dz) = (mesh.spacing(0, i), mesh.spacing(1, j), mesh.spacing(2, k));
                let face_area = [dy * dz, dx * dz, dx * dy];
                let dn = [dx, dy, dz];
                let prim_s = eos.cons_to_prim(&state.u[c]);
                let k_s = thermal_conductivity_cp(visc.mu(prim_s.t), eos.cp(prim_s.t), pr);
                let nbrs = [
                    (mesh.idx_raw(ir + 1, jr, kr), 0usize),
                    (mesh.idx_raw(ir - 1, jr, kr), 0),
                    (mesh.idx_raw(ir, jr + 1, kr), 1),
                    (mesh.idx_raw(ir, jr - 1, kr), 1),
                    (mesh.idx_raw(ir, jr, kr + 1), 2),
                    (mesh.idx_raw(ir, jr, kr - 1), 2),
                ];
                for (nbr, dim) in nbrs {
                    if mask.solid[nbr] {
                        continue;
                    }
                    let prim_f = eos.cons_to_prim(&state.u[nbr]);
                    let k_f = thermal_conductivity_cp(visc.mu(prim_f.t), eos.cp(prim_f.t), pr);
                    let k_face = 0.5 * (k_s + k_f);
                    // Heat flux from fluid into solid across face of spacing dn[dim].
                    q_total += k_face * (prim_f.t - prim_s.t) / dn[dim] * face_area[dim];
                    area_total += face_area[dim];
                }
            }
        }
    }
    (q_total, area_total)
}

/// Analytic-marker wall heat transfer integrated over [`IbmMarkers`] for an
/// isothermal wall at `t_wall` (K).
///
/// Each marker samples the fluid at `position + sample_offset * normal` and
/// accumulates `k * (T_sample - t_wall) / sample_offset * area` (positive into
/// the solid). Returns `(total_heat_into_solid, total_marker_area)`.
pub fn compute_marker_heat_flux<M: StructuredMesh, E: Eos + ?Sized>(
    sample: TractionSample<'_, M>,
    markers: &IbmMarkers,
    eos_cp: &E,
    pr: Prandtl,
    t_wall: f64,
) -> (f64, f64) {
    let TractionSample { mesh, state, mask, eos, sample_offset, visc } = sample;
    let mut q_total = 0.0;
    let mut area_total = 0.0;
    for m in &markers.markers {
        let sp = [
            m.position[0] + sample_offset * m.normal[0],
            m.position[1] + sample_offset * m.normal[1],
            m.position[2] + sample_offset * m.normal[2],
        ];
        let Some(img) = sample_trilinear(mesh, state, mask, eos, sp) else {
            continue;
        };
        if !img.t.is_finite() {
            continue;
        }
        let k_wall = thermal_conductivity_cp(visc.mu(t_wall), eos_cp.cp(t_wall), pr);
        let k_img = thermal_conductivity_cp(visc.mu(img.t), eos_cp.cp(img.t), pr);
        let k_eff = 0.5 * (k_wall + k_img);
        q_total += k_eff * (img.t - t_wall) / sample_offset * m.area;
        area_total += m.area;
    }
    (q_total, area_total)
}

// ─── Plugins ─────────────────────────────────────────────────────────────────

/// Registers the [`SolidMask`] + [`IbmGhostCells`] and wires the per-substep
/// mirror (`PreFlux`) and solid-RHS zeroing (`PostFlux`). Geometry-agnostic,
/// adiabatic wall by default. For an isothermal immersed wall, use
/// [`IsothermalGhostCellIbmPlugin`] or insert a [`SolidWallThermal::Isothermal`]
/// resource alongside this plugin.
pub struct GhostCellIbmPlugin;

impl Plugin for GhostCellIbmPlugin {
    fn build(&self, app: &mut App) {
        register_field_data!(app, SolidMask::default());
        app.add_resource(IbmGhostCells::default());
        app.add_resource(IbmMarkers::default());
        app.add_resource(WallForce::default());
        app.add_resource(MarkerForce::default());
        app.add_update_system(marker_force_system::<UniformMesh>, MeshScheduleSet::Output);
        // PreFlux (after Boundary) so the image point samples domain-edge ghosts
        // that the Boundary phase has already filled this substep — toy-cfd's
        // halo → BC → IBM-mirror → flux order. (PostHalo would read stale ghosts
        // for an immersed body straddling a domain boundary.)
        app.add_update_system(apply_ibm_ghost_bc::<UniformMesh>, MeshScheduleSet::PreFlux);
        app.add_update_system(zero_solid_rhs, MeshScheduleSet::PostFlux);
        app.add_update_system(wall_force_system::<UniformMesh>, MeshScheduleSet::Output);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["cfd_state", "eos", "structured_mesh"]
    }
}

/// Isothermal variant of [`GhostCellIbmPlugin`]: installs the same ghost-cell
/// IBM systems and sets [`SolidWallThermal::Isothermal`] at `t_wall` (K) so
/// both `cfd_ibm`'s image-point mirror and `cfd_solver`'s viscous operator
/// enforce a fixed wall temperature on immersed solid surfaces.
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
        vec!["cfd_state", "eos", "structured_mesh"]
    }
}

/// Radiative-equilibrium variant of [`GhostCellIbmPlugin`]: installs the same
/// ghost-cell IBM systems and sets [`SolidWallThermal::RadiativeEquilibrium`]
/// so `cfd_ibm`'s image-point mirror solves the local surface energy balance
/// `q_conv = emissivity * sigma * (T_w^4 - t_ambient^4)` via damped Newton and
/// `cfd_solver`'s viscous operator reads the mirrored solid ghost state.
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
        vec!["cfd_state", "eos", "structured_mesh"]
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
        app.add_update_system(refresh_cylinder_mask::<UniformMesh>, MeshScheduleSet::Setup);
        app.add_update_system(compute_cylinder_ghosts::<UniformMesh>, MeshScheduleSet::Setup);
        app.add_update_system(compute_cylinder_markers::<UniformMesh>, MeshScheduleSet::Setup);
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
    use cfd_eos::{thermal_conductivity_pr, IdealGas};
    use field_core::{FieldDefaultPlugins, FvMesh, UniformMeshConfig};

    #[test]
    fn isothermal_ibm_mirrors_temperature_and_computes_exact_linear_heat_flux() {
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
            .add_plugins(cfd_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
            .add_plugins(cfd_solver::IdealGasPlugin)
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

        // Verify ghost cell temperature = 2 * t_wall - T_image
        let c_solid = world_mesh.idx(0, 1, 0);
        let c_fluid = world_mesh.idx(0, 2, 0);
        let t_solid = gas.cons_to_prim(&state.u[c_solid]).t;
        let t_fluid = gas.cons_to_prim(&state.u[c_fluid]).t;
        assert!((0.5 * (t_solid + t_fluid) - t_wall).abs() < 1e-10);

        // Verify staircase wall heat flux matches k * dT/dy * Area
        let k_exact = thermal_conductivity_pr(visc.mu(t_wall), gas.gamma, gas.r_gas, pr);
        let (q_tot, area_tot) = compute_wall_heat_flux(&*world_mesh, &state, &mask, &gas, visc, pr);
        let expected_area = 0.5 * 0.25; // Lx * Lz
        let expected_q = k_exact * dtdy * expected_area;
        assert!((area_tot - expected_area).abs() < 1e-12);
        assert!((q_tot - expected_q).abs() / expected_q.abs() < 1e-10);
    }

    #[test]
    fn radiative_eq_ibm_enforces_exact_surface_balance_and_heat_flux() {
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
            .add_plugins(cfd_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
            .add_plugins(cfd_solver::IdealGasPlugin)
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

        let (q_tot, area_tot) = compute_wall_heat_flux(&*world_mesh, &state, &mask, &gas, visc, pr);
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
            .add_plugins(cfd_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
            .add_plugins(cfd_solver::IdealGasPlugin)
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
        let (q_tot, _) = compute_wall_heat_flux(&*world_mesh, &state, &mask, &gas, visc, pr);
        assert!(q_tot.abs() < 1e-10, "expected zero heat flux, got {q_tot}");
    }
}
