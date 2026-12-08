//! Finite-volume transport, boundary-condition, eddy-viscosity, and point-implicit
//! update systems for Menter $k$–$\omega$ SST.

use std::sync::Arc;

use field_efvm_eos::{Eos, EosResource, IdealGas, Viscosity};
use field_efvm_solver::{
    axis_centre_coords, RiemannFluxResource, RkStage, SolverState, TimeIntegratorResource,
};
use field_efvm_state::{CfdState, EddyViscosity, SolidMask};
use field_efvm_steady::LocalTimeStep;
use field_core::{BoundarySide, FieldRegistry, StructuredMesh, Vec3};
use grass_scheduler::{Res, ResMut};

use crate::model::{evaluate_sst_point_with_pope, SstConstants, SstPointInput};
use crate::wall::{evaluate_wall_function, omega_wall_menter, WallTreatment};
use crate::{SstConfig, SstState, SstVar};

// ─── Wall distance ───────────────────────────────────────────────────────────

/// How wall distance $d(\mathbf{x})$ is supplied to the SST blending functions.
#[derive(Clone)]
pub enum WallDistanceSpec {
    /// No walls in the domain ($d = \infty \implies F_1 = 0, F_2 = 0$, pure outer
    /// $k$–$\varepsilon$ mode). Use for free shear layers, wakes, and jets.
    None,
    /// Compute exact Euclidean distance from every cell centroid to all faces
    /// marked as solid walls in [`SstBoundaryRegistry`] (and any [`SolidMask`]
    /// solid cells).
    FromBoundaries,
    /// Analytic wall-distance closure $d(\mathbf{x}) > 0$.
    Custom(Arc<dyn Fn(Vec3) -> f64 + Send + Sync>),
}

/// Cached per-cell wall distance $d$ [m] (length `mesh.n_cells_total()`).
#[derive(Default)]
pub struct WallDistance {
    pub d: Vec<f64>,
}

// ─── Turbulence boundary conditions ──────────────────────────────────────────

/// Boundary condition for $(k, \omega, \mu_t)$ on one physical [`BoundarySide`].
#[derive(Clone)]
pub enum SstBc {
    /// Fixed freestream values `(k, omega)`.
    Freestream { k: f64, omega: f64 },
    /// Spatially varying inflow `(k, omega)` evaluated at the face centroid.
    FreestreamFn(Arc<dyn Fn(Vec3) -> (f64, f64) + Send + Sync>),
    /// Zero normal gradient ($\partial k/\partial n = 0, \partial \omega/\partial n = 0$).
    Outflow,
    /// Symmetry plane (zero normal gradient for scalars).
    Symmetry,
    /// Periodic wrap (copied from opposite owned slab on undecomposed structured mesh;
    /// left untouched when FIELD's halo already wraps the axis).
    Periodic,
    /// Solid no-slip wall (uses [`SstConfig::wall_treatment`]).
    Wall,
    /// Spatially split boundary on one side (e.g. NASA TMR 2DZP flat plate `YLo`:
    /// symmetry for $x < 0$, no-slip wall for $x \ge 0$). Faces where `is_wall(face_centroid)`
    /// is `true` are treated as [`SstBc::Wall`]; all others as [`SstBc::Symmetry`].
    SplitWall {
        is_wall: Arc<dyn Fn(Vec3) -> bool + Send + Sync>,
    },
}

/// Per-side turbulence boundary conditions (6 sides of a structured box).
#[derive(Clone)]
pub struct SstBoundaryRegistry {
    sides: [SstBc; 6],
}

impl Default for SstBoundaryRegistry {
    fn default() -> Self {
        Self {
            sides: [
                SstBc::Outflow,
                SstBc::Outflow,
                SstBc::Outflow,
                SstBc::Outflow,
                SstBc::Symmetry,
                SstBc::Symmetry,
            ],
        }
    }
}

impl SstBoundaryRegistry {
    pub fn with(mut self, side: BoundarySide, bc: SstBc) -> Self {
        self.sides[side_index(side)] = bc;
        self
    }

    pub fn with_axis(mut self, axis: usize, bc: SstBc) -> Self {
        let (lo, hi) = match axis {
            0 => (BoundarySide::XLo, BoundarySide::XHi),
            1 => (BoundarySide::YLo, BoundarySide::YHi),
            2 => (BoundarySide::ZLo, BoundarySide::ZHi),
            _ => panic!("axis must be 0, 1, or 2"),
        };
        self.sides[side_index(lo)] = bc.clone();
        self.sides[side_index(hi)] = bc;
        self
    }

    #[inline]
    pub fn get(&self, side: BoundarySide) -> &SstBc {
        &self.sides[side_index(side)]
    }

    #[inline]
    pub fn is_wall_at(&self, side: BoundarySide, face_pos: Vec3) -> bool {
        match self.get(side) {
            SstBc::Wall => true,
            SstBc::SplitWall { is_wall } => is_wall(face_pos),
            _ => false,
        }
    }
}

#[inline]
fn side_index(side: BoundarySide) -> usize {
    match side {
        BoundarySide::XLo => 0,
        BoundarySide::XHi => 1,
        BoundarySide::YLo => 2,
        BoundarySide::YHi => 3,
        BoundarySide::ZLo => 4,
        BoundarySide::ZHi => 5,
    }
}

#[inline]
fn side_for_axis(axis: usize, is_hi: bool) -> BoundarySide {
    match (axis, is_hi) {
        (0, false) => BoundarySide::XLo,
        (0, true) => BoundarySide::XHi,
        (1, false) => BoundarySide::YLo,
        (1, true) => BoundarySide::YHi,
        (2, false) => BoundarySide::ZLo,
        (2, true) => BoundarySide::ZHi,
        _ => unreachable!(),
    }
}

/// Initial-condition closure for `(k, omega)` given cell centroid.
pub struct InitSst(pub Arc<dyn Fn(Vec3) -> (f64, f64) + Send + Sync>);

/// Lockstep RK stage tracker for `SstState` (runs in `PostUpdate` after `SolverState`
/// has already advanced its own `rk_stage`).
pub struct SstIntegratorStage {
    pub stage: RkStage,
}

impl Default for SstIntegratorStage {
    fn default() -> Self {
        Self { stage: RkStage::First }
    }
}

// ─── Helper geometry ─────────────────────────────────────────────────────────

#[inline]
fn face_midpoint<M: StructuredMesh>(mesh: &M, c_a: usize, c_b: usize) -> Vec3 {
    let a = mesh.cell_centroid(c_a);
    let b = mesh.cell_centroid(c_b);
    [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])]
}

/// Compute velocity gradient `grad_u[m][axis] = d u_m / d x_axis` for an interior cell.
#[inline]
fn cell_grad_u<M: StructuredMesh>(
    mesh: &M,
    u: &[field_efvm_state::ConsVar],
    coord: &[Vec<f64>],
    raw: [usize; 3],
) -> [[f64; 3]; 3] {
    let mut grad = [[0.0f64; 3]; 3];
    for axis in 0..3 {
        let mut lo = raw;
        let mut hi = raw;
        lo[axis] -= 1;
        hi[axis] += 1;
        let v_lo = u[mesh.idx_raw(lo[0], lo[1], lo[2])].velocity();
        let v_hi = u[mesh.idx_raw(hi[0], hi[1], hi[2])].velocity();
        let span = coord[axis][raw[axis] + 1] - coord[axis][raw[axis] - 1];
        for m in 0..3 {
            grad[m][axis] = (v_hi[m] - v_lo[m]) / span;
        }
    }
    grad
}

/// Compute centred gradients `(grad_k, grad_omega)` at an interior cell.
#[inline]
fn cell_grad_kw<M: StructuredMesh>(
    mesh: &M,
    u: &[field_efvm_state::ConsVar],
    q: &[SstVar],
    coord: &[Vec<f64>],
    raw: [usize; 3],
    k_min: f64,
    w_min: f64,
) -> ([f64; 3], [f64; 3]) {
    let mut gk = [0.0f64; 3];
    let mut gw = [0.0f64; 3];
    for axis in 0..3 {
        let mut lo = raw;
        let mut hi = raw;
        lo[axis] -= 1;
        hi[axis] += 1;
        let c_lo = mesh.idx_raw(lo[0], lo[1], lo[2]);
        let c_hi = mesh.idx_raw(hi[0], hi[1], hi[2]);
        let rho_lo = u[c_lo].rho.max(1e-30);
        let rho_hi = u[c_hi].rho.max(1e-30);
        let k_lo = (q[c_lo].rho_k / rho_lo).max(k_min);
        let k_hi = (q[c_hi].rho_k / rho_hi).max(k_min);
        let w_lo = (q[c_lo].rho_omega / rho_lo).max(w_min);
        let w_hi = (q[c_hi].rho_omega / rho_hi).max(w_min);
        let span = coord[axis][raw[axis] + 1] - coord[axis][raw[axis] - 1];
        gk[axis] = (k_hi - k_lo) / span;
        gw[axis] = (w_hi - w_lo) / span;
    }
    (gk, gw)
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Tangential velocity magnitude at a wall face with normal along `axis`.
#[inline]
fn tangential_speed(vel: [f64; 3], axis: usize) -> f64 {
    match axis {
        0 => (vel[1] * vel[1] + vel[2] * vel[2]).sqrt(),
        1 => (vel[0] * vel[0] + vel[2] * vel[2]).sqrt(),
        2 => (vel[0] * vel[0] + vel[1] * vel[1]).sqrt(),
        _ => unreachable!(),
    }
}

// ─── Setup system ────────────────────────────────────────────────────────────

/// `PostSetup` (one-shot): initialize `SstState::q`, `WallDistance`, and initial
/// `EddyViscosity::mu_t` after `CfdState` has been initialized.
#[allow(clippy::too_many_arguments)]
pub fn init_sst_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    init: Res<InitSst>,
    cfg: Res<SstConfig>,
    bcs: Res<SstBoundaryRegistry>,
    wspec: Res<WallDistanceSpec>,
    mut wdist: ResMut<WallDistance>,
) {
    let n_total = mesh.n_cells_total();
    let cfd = reg.expect::<CfdState>("CfdState not registered");
    let mut sst = reg.expect_mut::<SstState>("SstState not registered");
    let mut eddy = reg.expect_mut::<EddyViscosity>("EddyViscosity not registered");

    for c in 0..n_total {
        let pos = mesh.cell_centroid(c);
        let (k0, w0) = (init.0)(pos);
        let k = k0.max(cfg.k_min);
        let w = w0.max(cfg.omega_min);
        let rho = cfd.u[c].rho.max(1e-30);
        sst.q[c] = SstVar { rho_k: rho * k, rho_omega: rho * w };
        sst.q0[c] = sst.q[c];
        eddy.k[c] = k;
        eddy.mu_t[c] = (rho * k / w).max(0.0);
    }

    // Build wall distance vector.
    wdist.d = vec![f64::INFINITY; n_total];
    match &*wspec {
        WallDistanceSpec::None => {}
        WallDistanceSpec::Custom(f) => {
            for (c, d_out) in wdist.d.iter_mut().enumerate() {
                *d_out = f(mesh.cell_centroid(c));
            }
        }
        WallDistanceSpec::FromBoundaries => {
            // Collect wall face centroids from boundary sides + any solid cells.
            let mut wall_pts: Vec<Vec3> = Vec::new();
            let [ni, nj, nk] = mesh.dims();
            let ng = mesh.n_ghost();
            for axis in 0..3 {
                for &is_hi in &[false, true] {
                    let side = side_for_axis(axis, is_hi);
                    if !matches!(bcs.get(side), SstBc::Wall | SstBc::SplitWall { .. }) {
                        continue;
                    }
                    let (a1, a2) = match axis {
                        0 => (1, 2),
                        1 => (0, 2),
                        2 => (0, 1),
                        _ => unreachable!(),
                    };
                    let dims = [ni, nj, nk];
                    for p2 in 0..dims[a2] {
                        for p1 in 0..dims[a1] {
                            let mut raw_in = [0usize; 3];
                            raw_in[a1] = p1 + ng;
                            raw_in[a2] = p2 + ng;
                            raw_in[axis] = if is_hi { dims[axis] + ng - 1 } else { ng };
                            let mut raw_gh = raw_in;
                            raw_gh[axis] = if is_hi { raw_in[axis] + 1 } else { raw_in[axis] - 1 };
                            let c_in = mesh.idx_raw(raw_in[0], raw_in[1], raw_in[2]);
                            let c_gh = mesh.idx_raw(raw_gh[0], raw_gh[1], raw_gh[2]);
                            let fpos = face_midpoint(&*mesh, c_in, c_gh);
                            if bcs.is_wall_at(side, fpos) {
                                wall_pts.push(fpos);
                            }
                        }
                    }
                }
            }
            if let Some(mask) = reg.get::<SolidMask>() {
                for (c, &is_solid) in mask.solid.iter().enumerate().take(n_total) {
                    if is_solid {
                        wall_pts.push(mesh.cell_centroid(c));
                    }
                }
            }
            if !wall_pts.is_empty() {
                for (c, d_out) in wdist.d.iter_mut().enumerate() {
                    let p = mesh.cell_centroid(c);
                    let mut d2_min = f64::INFINITY;
                    for wp in &wall_pts {
                        let dx = p[0] - wp[0];
                        let dy = p[1] - wp[1];
                        let dz = p[2] - wp[2];
                        let d2 = dx * dx + dy * dy + dz * dz;
                        if d2 < d2_min {
                            d2_min = d2;
                        }
                    }
                    *d_out = d2_min.sqrt();
                }
            }
        }
    }
}

// ─── PreFlux: fill turbulence ghosts & compute EddyViscosity ─────────────────

/// Fill physical boundary ghosts for `SstState::q` (all `ng` layers) from `bcs`,
/// then compute `EddyViscosity::mu_t` and `EddyViscosity::k` for all owned cells
/// and boundary ghosts (including wall-function effective wall $\mu_{\text{eff},w}$).
///
/// Runs in `MeshScheduleSet::PreFlux` so `CfdState::u` physical ghosts (including
/// any custom `Boundary`-phase systems) are already finalized before `Flux` runs.
#[allow(clippy::too_many_arguments)]
pub fn sst_prepare_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    gas: Res<IdealGas>,
    visc: Res<Viscosity>,
    cfg: Res<SstConfig>,
    bcs: Res<SstBoundaryRegistry>,
    wdist: Res<WallDistance>,
) {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let dims = [ni, nj, nk];
    let coord = axis_centre_coords(&*mesh);
    let consts = SstConstants::for_variant(cfg.variant);
    let cfd = reg.expect::<CfdState>("CfdState not registered");
    let mask = reg.get::<SolidMask>();
    let mut sst = reg.expect_mut::<SstState>("SstState not registered");
    let mut eddy = reg.expect_mut::<EddyViscosity>("EddyViscosity not registered");

    // Step 1: Fill physical boundary ghosts of SstState::q (and enforce WallFunction omega_1).
    for axis in 0..3 {
        let (a1, a2) = match axis {
            0 => (1, 2),
            1 => (0, 2),
            2 => (0, 1),
            _ => unreachable!(),
        };
        for &is_hi in &[false, true] {
            let side = side_for_axis(axis, is_hi);
            let bc = bcs.get(side);
            if matches!(bc, SstBc::Periodic) {
                // On an undecomposed periodic axis, copy opposite interior slab into ghosts.
                if mesh.halo_plan().links.is_empty() {
                    for p2 in 0..dims[a2] {
                        for p1 in 0..dims[a1] {
                            for g in 0..ng {
                                let mut dst = [0usize; 3];
                                let mut src = [0usize; 3];
                                dst[a1] = p1 + ng;
                                dst[a2] = p2 + ng;
                                src[a1] = p1 + ng;
                                src[a2] = p2 + ng;
                                if is_hi {
                                    dst[axis] = ng + dims[axis] + g;
                                    src[axis] = ng + g;
                                } else {
                                    dst[axis] = ng - 1 - g;
                                    src[axis] = ng + dims[axis] - 1 - g;
                                }
                                let c_dst = mesh.idx_raw(dst[0], dst[1], dst[2]);
                                let c_src = mesh.idx_raw(src[0], src[1], src[2]);
                                sst.q[c_dst] = sst.q[c_src];
                            }
                        }
                    }
                }
                continue;
            }

            for p2 in 0..dims[a2] {
                for p1 in 0..dims[a1] {
                    let mut raw_in = [0usize; 3];
                    raw_in[a1] = p1 + ng;
                    raw_in[a2] = p2 + ng;
                    raw_in[axis] = if is_hi { ng + dims[axis] - 1 } else { ng };
                    let mut raw_gh1 = raw_in;
                    raw_gh1[axis] = if is_hi { raw_in[axis] + 1 } else { raw_in[axis] - 1 };

                    let c_in = mesh.idx_raw(raw_in[0], raw_in[1], raw_in[2]);
                    let c_gh1 = mesh.idx_raw(raw_gh1[0], raw_gh1[1], raw_gh1[2]);
                    let fpos = face_midpoint(&*mesh, c_in, c_gh1);

                    let rho_in = cfd.u[c_in].rho.max(1e-30);
                    let k_in = (sst.q[c_in].rho_k / rho_in).max(cfg.k_min);
                    let w_in = (sst.q[c_in].rho_omega / rho_in).max(cfg.omega_min);

                    let (k_ghost, w_ghost) = match bc {
                        SstBc::Freestream { k, omega } => (*k, *omega),
                        SstBc::FreestreamFn(f) => f(fpos),
                        SstBc::Outflow | SstBc::Symmetry => (k_in, w_in),
                        SstBc::Wall => wall_ghost_kw(
                            &*mesh,
                            &cfd.u[c_in],
                            &gas,
                            &visc,
                            &consts,
                            &cfg,
                            axis,
                            raw_in[axis],
                            k_in,
                            &mut sst.q[c_in],
                        ),
                        SstBc::SplitWall { is_wall } => {
                            if is_wall(fpos) {
                                wall_ghost_kw(
                                    &*mesh,
                                    &cfd.u[c_in],
                                    &gas,
                                    &visc,
                                    &consts,
                                    &cfg,
                                    axis,
                                    raw_in[axis],
                                    k_in,
                                    &mut sst.q[c_in],
                                )
                            } else {
                                (k_in, w_in)
                            }
                        }
                        SstBc::Periodic => unreachable!(),
                    };

                    for g in 0..ng {
                        let mut raw_g = raw_in;
                        raw_g[axis] = if is_hi {
                            ng + dims[axis] + g
                        } else {
                            ng - 1 - g
                        };
                        let c_g = mesh.idx_raw(raw_g[0], raw_g[1], raw_g[2]);
                        let rho_g = cfd.u[c_g].rho.max(1e-30);
                        sst.q[c_g] = SstVar {
                            rho_k: rho_g * k_ghost.max(cfg.k_min),
                            rho_omega: rho_g * w_ghost.max(cfg.omega_min),
                        };
                    }
                }
            }
        }
    }

    // Step 2: Compute EddyViscosity::mu_t and k for all owned interior cells.
    let is_solid = |c: usize| mask.as_ref().is_some_and(|m| m.solid[c]);
    for k_i in 0..nk {
        for j_i in 0..nj {
            for i_i in 0..ni {
                let raw = [i_i + ng, j_i + ng, k_i + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    eddy.mu_t[c] = 0.0;
                    eddy.k[c] = 0.0;
                    continue;
                }
                let u_c = &cfd.u[c];
                let p = gas.cons_to_prim(u_c);
                let rho = p.rho.max(1e-30);
                let mu = visc.mu(p.t);
                let k = (sst.q[c].rho_k / rho).max(cfg.k_min);
                let w = (sst.q[c].rho_omega / rho).max(cfg.omega_min);
                let grad_u = cell_grad_u(&*mesh, &cfd.u, &coord, raw);
                let (gk, gw) = cell_grad_kw(&*mesh, &cfd.u, &sst.q, &coord, raw, cfg.k_min, cfg.omega_min);

                let inp = SstPointInput {
                    rho,
                    mu,
                    sound_speed: gas.sound_speed(u_c),
                    k,
                    omega: w,
                    wall_dist: wdist.d[c],
                    grad_u,
                    grad_k_dot_grad_w: dot3(gk, gw),
                };
                let out = evaluate_sst_point_with_pope(
                    &inp,
                    &consts,
                    &cfg.compressible,
                    cfg.pope_round_jet,
                );
                eddy.mu_t[c] = out.mu_t;
                eddy.k[c] = k;
            }
        }
    }

    // Step 3: Set EddyViscosity::mu_t and k in physical boundary ghosts so `viscous_system`
    // sees exact wall mu_f (molecular mu_w for IntegrateToWall; mu_eff_wall for WallFunction).
    for axis in 0..3 {
        let (a1, a2) = match axis {
            0 => (1, 2),
            1 => (0, 2),
            2 => (0, 1),
            _ => unreachable!(),
        };
        for &is_hi in &[false, true] {
            let side = side_for_axis(axis, is_hi);
            let bc = bcs.get(side);
            if matches!(bc, SstBc::Periodic) {
                if mesh.halo_plan().links.is_empty() {
                    for p2 in 0..dims[a2] {
                        for p1 in 0..dims[a1] {
                            for g in 0..ng {
                                let mut dst = [0usize; 3];
                                let mut src = [0usize; 3];
                                dst[a1] = p1 + ng;
                                dst[a2] = p2 + ng;
                                src[a1] = p1 + ng;
                                src[a2] = p2 + ng;
                                if is_hi {
                                    dst[axis] = ng + dims[axis] + g;
                                    src[axis] = ng + g;
                                } else {
                                    dst[axis] = ng - 1 - g;
                                    src[axis] = ng + dims[axis] - 1 - g;
                                }
                                let c_dst = mesh.idx_raw(dst[0], dst[1], dst[2]);
                                let c_src = mesh.idx_raw(src[0], src[1], src[2]);
                                eddy.mu_t[c_dst] = eddy.mu_t[c_src];
                                eddy.k[c_dst] = eddy.k[c_src];
                            }
                        }
                    }
                }
                continue;
            }

            for p2 in 0..dims[a2] {
                for p1 in 0..dims[a1] {
                    let mut raw_in = [0usize; 3];
                    raw_in[a1] = p1 + ng;
                    raw_in[a2] = p2 + ng;
                    raw_in[axis] = if is_hi { ng + dims[axis] - 1 } else { ng };
                    let mut raw_gh1 = raw_in;
                    raw_gh1[axis] = if is_hi { raw_in[axis] + 1 } else { raw_in[axis] - 1 };

                    let c_in = mesh.idx_raw(raw_in[0], raw_in[1], raw_in[2]);
                    let c_gh1 = mesh.idx_raw(raw_gh1[0], raw_gh1[1], raw_gh1[2]);
                    let fpos = face_midpoint(&*mesh, c_in, c_gh1);

                    let p_in = gas.cons_to_prim(&cfd.u[c_in]);
                    let p_gh = gas.cons_to_prim(&cfd.u[c_gh1]);
                    let mu_lam_in = visc.mu(p_in.t);
                    let mu_lam_gh = visc.mu(p_gh.t);

                    let (mut_g, k_g) = if bcs.is_wall_at(side, fpos) {
                        match cfg.wall_treatment {
                            WallTreatment::IntegrateToWall => {
                                // Face average 0.5*(mu_lam_gh + mut_g + mu_lam_in + mut_in) == 0.5*(mu_lam_gh + mu_lam_in)
                                (-eddy.mu_t[c_in], 0.0)
                            }
                            WallTreatment::WallFunction { b_log } => {
                                let d1 = 0.5 * mesh.spacing(axis, raw_in[axis] - ng);
                                let u_tan = tangential_speed([p_in.u, p_in.v, p_in.w], axis);
                                let wf = evaluate_wall_function(
                                    p_in.rho,
                                    u_tan,
                                    mu_lam_in,
                                    d1,
                                    consts.beta1,
                                    consts.beta_star,
                                    consts.kappa,
                                    b_log,
                                );
                                // Choose mut_g so 0.5 * ((mu_lam_gh + mut_g) + (mu_lam_in + mut_in)) == wf.mu_eff_wall.
                                let mu_in_eff = mu_lam_in + eddy.mu_t[c_in];
                                let mut_ghost = 2.0 * wf.mu_eff_wall - mu_in_eff - mu_lam_gh;
                                (mut_ghost, eddy.k[c_in])
                            }
                        }
                    } else {
                        match bc {
                            SstBc::Freestream { k, omega } => {
                                let rho_g = p_gh.rho.max(1e-30);
                                ((rho_g * k / omega.max(cfg.omega_min)).max(0.0), *k)
                            }
                            SstBc::FreestreamFn(f) => {
                                let (k, omega) = f(fpos);
                                let rho_g = p_gh.rho.max(1e-30);
                                ((rho_g * k / omega.max(cfg.omega_min)).max(0.0), k)
                            }
                            _ => (eddy.mu_t[c_in], eddy.k[c_in]),
                        }
                    };

                    for g in 0..ng {
                        let mut raw_g = raw_in;
                        raw_g[axis] = if is_hi {
                            ng + dims[axis] + g
                        } else {
                            ng - 1 - g
                        };
                        let c_g = mesh.idx_raw(raw_g[0], raw_g[1], raw_g[2]);
                        eddy.mu_t[c_g] = mut_g;
                        eddy.k[c_g] = k_g;
                    }
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn wall_ghost_kw<M: StructuredMesh>(
    mesh: &M,
    u_in: &field_efvm_state::ConsVar,
    gas: &IdealGas,
    visc: &Viscosity,
    consts: &SstConstants,
    cfg: &SstConfig,
    axis: usize,
    raw_axis: usize,
    k_in: f64,
    q_in: &mut SstVar,
) -> (f64, f64) {
    let ng = mesh.n_ghost();
    let d1 = 0.5 * mesh.spacing(axis, raw_axis - ng);
    let p_in = gas.cons_to_prim(u_in);
    let rho = p_in.rho.max(1e-30);
    let mu = visc.mu(p_in.t);
    match cfg.wall_treatment {
        WallTreatment::IntegrateToWall => {
            let w_wall = omega_wall_menter(mu / rho, d1, consts.beta1);
            // Ghost holds wall-face values (k_min, w_wall) for gradient estimation;
            // wall diffusive flux is assembled directly from Dirichlet (0, w_wall) at distance d1.
            (cfg.k_min, w_wall)
        }
        WallTreatment::WallFunction { b_log } => {
            let u_tan = tangential_speed([p_in.u, p_in.v, p_in.w], axis);
            let wf = evaluate_wall_function(
                rho,
                u_tan,
                mu,
                d1,
                consts.beta1,
                consts.beta_star,
                consts.kappa,
                b_log,
            );
            // Menter & Esch (2001): prescribe first-cell omega_1 directly.
            q_in.rho_omega = rho * wf.omega_cell.max(cfg.omega_min);
            (k_in, wf.omega_cell.max(cfg.omega_min))
        }
    }
}

// ─── Flux & source assembly ──────────────────────────────────────────────────

/// Pure-reference core of [`sst_flux_source_system`]: assembles conservative
/// first-order upwind advection, second-order central diffusion, and Menter SST
/// source terms into `sst.rhs`, and stores point-implicit non-negative destruction
/// rates in `sst.d_rate_k` / `sst.d_rate_w`.
///
/// Exposed publicly so MMS and operator verification tests can evaluate the exact
/// discrete residual without running a full `App`.
#[allow(clippy::too_many_arguments)]
pub fn assemble_sst_rhs<M: StructuredMesh>(
    mesh: &M,
    cfd: &CfdState,
    sst: &mut SstState,
    eddy: &EddyViscosity,
    mask: Option<&SolidMask>,
    eos: &dyn field_efvm_eos::Eos,
    gas: &IdealGas,
    visc: &Viscosity,
    flux: &dyn field_efvm_riemann::RiemannFlux,
    cfg: &SstConfig,
    bcs: &SstBoundaryRegistry,
    wdist: &WallDistance,
) {
    let [ni, nj, nk] = mesh.dims();
    let dims = [ni, nj, nk];
    let ng = mesh.n_ghost();
    let n_total = mesh.n_cells_total();
    let coord = axis_centre_coords(mesh);
    let consts = SstConstants::for_variant(cfg.variant);
    let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);

    // Precompute per-cell primitive scalars (k, omega, mu, sigma_k, sigma_w) and
    // point-wise SST source outputs for interior cells.
    let mut k_arr = vec![cfg.k_min; n_total];
    let mut w_arr = vec![cfg.omega_min; n_total];
    let mut mu_arr = vec![0.0f64; n_total];
    let mut mut_arr = vec![0.0f64; n_total];
    let mut sig_k_arr = vec![consts.sigma_k2; n_total];
    let mut sig_w_arr = vec![consts.sigma_w2; n_total];
    let mut p_k_arr = vec![0.0f64; n_total];

    for c in 0..n_total {
        let rho = cfd.u[c].rho.max(1e-30);
        let p = gas.cons_to_prim(&cfd.u[c]);
        k_arr[c] = (sst.q[c].rho_k / rho).max(cfg.k_min);
        w_arr[c] = (sst.q[c].rho_omega / rho).max(cfg.omega_min);
        mu_arr[c] = visc.mu(p.t);
        mut_arr[c] = eddy.mu_t[c].max(0.0);
    }

    // Pass 1: point-wise SST sources & blended diffusivities for owned cells.
    for k_i in 0..nk {
        for j_i in 0..nj {
            for i_i in 0..ni {
                let raw = [i_i + ng, j_i + ng, k_i + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    sst.d_rate_k[c] = 0.0;
                    sst.d_rate_w[c] = 0.0;
                    continue;
                }
                let u_c = &cfd.u[c];
                let rho = u_c.rho.max(1e-30);
                let grad_u = cell_grad_u(mesh, &cfd.u, &coord, raw);
                let (gk, gw) = cell_grad_kw(
                    mesh,
                    &cfd.u,
                    &sst.q,
                    &coord,
                    raw,
                    cfg.k_min,
                    cfg.omega_min,
                );
                let inp = SstPointInput {
                    rho,
                    mu: mu_arr[c],
                    sound_speed: gas.sound_speed(u_c),
                    k: k_arr[c],
                    omega: w_arr[c],
                    wall_dist: wdist.d[c],
                    grad_u,
                    grad_k_dot_grad_w: dot3(gk, gw),
                };
                let out = evaluate_sst_point_with_pope(
                    &inp,
                    &consts,
                    &cfg.compressible,
                    cfg.pope_round_jet,
                );
                sig_k_arr[c] = out.sigma_k;
                sig_w_arr[c] = out.sigma_w;
                mut_arr[c] = out.mu_t;
                p_k_arr[c] = out.p_k;

                sst.rhs[c].rho_k += out.s_k_pos;
                sst.rhs[c].rho_omega += out.s_w_pos;
                sst.d_rate_k[c] = out.d_rate_k;
                sst.d_rate_w[c] = out.d_rate_w;
            }
        }
    }

    // Pass 2: conservative advection (1st-order upwind using Riemann mass flux)
    // and diffusion (2nd-order central) across all 6 faces of each owned cell.
    for k_i in 0..nk {
        for j_i in 0..nj {
            for i_i in 0..ni {
                let interior = [i_i, j_i, k_i];
                let raw = [i_i + ng, j_i + ng, k_i + ng];
                let c = mesh.idx_raw(raw[0], raw[1], raw[2]);
                if is_solid(c) {
                    continue;
                }
                let rho_c = cfd.u[c].rho.max(1e-30);

                for axis in 0..3 {
                    let inv_w = 1.0 / mesh.spacing(axis, interior[axis]);
                    let mut nhat = [0.0f64; 3];
                    nhat[axis] = 1.0;

                    for &is_hi in &[false, true] {
                        let mut nb_raw = raw;
                        if is_hi {
                            nb_raw[axis] += 1;
                        } else {
                            nb_raw[axis] -= 1;
                        }
                        let c_nb = mesh.idx_raw(nb_raw[0], nb_raw[1], nb_raw[2]);

                        // Check if this face is a physical wall face.
                        let is_phys_bnd = if is_hi {
                            interior[axis] == dims[axis] - 1
                        } else {
                            interior[axis] == 0
                        };
                        let side = side_for_axis(axis, is_hi);
                        let is_wall = is_solid(c_nb)
                            || (is_phys_bnd && bcs.is_wall_at(side, face_midpoint(mesh, c, c_nb)));

                        if is_wall {
                            let d1 = 0.5 * mesh.spacing(axis, interior[axis]);
                            let mu_w = mu_arr[c];
                            match cfg.wall_treatment {
                                WallTreatment::IntegrateToWall => {
                                    // Zero advective flux at no-slip wall.
                                    // Implicit Dirichlet treatment of k_w = 0 and omega_w = 60*nu/(beta1*d1^2):
                                    //   -mu_w * k / (d1 * dx)  => d_rate_k += mu_w / (rho * d1 * dx)
                                    //   +mu_w * (w_w - w) / (d1 * dx)
                                    //     => rhs_w += mu_w * w_w / (d1 * dx), d_rate_w += mu_w / (rho * d1 * dx)
                                    let w_wall = omega_wall_menter(mu_w / rho_c, d1, consts.beta1);
                                    let coeff = mu_w * inv_w / d1;
                                    sst.d_rate_k[c] += coeff / rho_c;
                                    sst.rhs[c].rho_omega += coeff * w_wall;
                                    sst.d_rate_w[c] += coeff / rho_c;
                                }
                                WallTreatment::WallFunction { b_log } => {
                                    // Zero advective flux and zero diffusive k flux at wall.
                                    // Blend log-layer wall production into k-equation.
                                    let p_c = gas.cons_to_prim(&cfd.u[c]);
                                    let u_tan = tangential_speed([p_c.u, p_c.v, p_c.w], axis);
                                    let wf = evaluate_wall_function(
                                        rho_c,
                                        u_tan,
                                        mu_w,
                                        d1,
                                        consts.beta1,
                                        consts.beta_star,
                                        consts.kappa,
                                        b_log,
                                    );
                                    // Replace only the Pass 1 resolved production term with the
                                    // wall-function blend when y+ > 11.25, leaving already-accumulated
                                    // advection and diffusion fluxes from all axes untouched.
                                    let blend = 0.5 * (1.0 + ((wf.y_plus - 11.25) / 3.0).tanh());
                                    sst.rhs[c].rho_k += wf.p_k_wall - blend * p_k_arr[c];
                                }
                            }
                            continue;
                        }

                        // Interior or non-wall boundary face:
                        // Canonical (lo, hi) pair along +axis.
                        let (c_lo, c_hi, h_face, sign) = if is_hi {
                            (c, c_nb, coord[axis][raw[axis] + 1] - coord[axis][raw[axis]], 1.0)
                        } else {
                            (c_nb, c, coord[axis][raw[axis]] - coord[axis][raw[axis] - 1], -1.0)
                        };

                        // 1. Advection: 1st-order upwind with Riemann mass flux (exact
                        //    constant-scalar preservation with continuity!).
                        let mdot = flux.flux_normal(&cfd.u[c_lo], &cfd.u[c_hi], eos, nhat).rho;
                        let (k_up, w_up) = if mdot >= 0.0 {
                            (k_arr[c_lo], w_arr[c_lo])
                        } else {
                            (k_arr[c_hi], w_arr[c_hi])
                        };
                        let f_adv_k = mdot * k_up;
                        let f_adv_w = mdot * w_up;

                        // 2. Diffusion: 2nd-order central flux Gamma * (phi_nb - phi_c) / h.
                        //    Split into non-negative neighbor inflow (explicit RHS) and
                        //    point-implicit diagonal sink (d_rate), matching the wall-face
                        //    Dirichlet split, so sharp mu_t jumps across free-shear or
                        //    porous interfaces cannot drive q_fe < 0 while preserving the
                        //    exact discrete residual (rhs - d_rate * q).
                        let gk_lo = mu_arr[c_lo] + sig_k_arr[c_lo] * mut_arr[c_lo];
                        let gk_hi = mu_arr[c_hi] + sig_k_arr[c_hi] * mut_arr[c_hi];
                        let gw_lo = mu_arr[c_lo] + sig_w_arr[c_lo] * mut_arr[c_lo];
                        let gw_hi = mu_arr[c_hi] + sig_w_arr[c_hi] * mut_arr[c_hi];
                        let gamma_k = 0.5 * (gk_lo + gk_hi);
                        let gamma_w = 0.5 * (gw_lo + gw_hi);
                        let diff_k = gamma_k * inv_w / h_face;
                        let diff_w = gamma_w * inv_w / h_face;

                        // RHS += (F_diff_hi - F_diff_lo - (F_adv_hi - F_adv_lo)) / dx
                        // sign = +1 for hi face, -1 for lo face.
                        sst.rhs[c].rho_k += diff_k * k_arr[c_nb] - sign * f_adv_k * inv_w;
                        sst.d_rate_k[c] += diff_k / rho_c;
                        sst.rhs[c].rho_omega += diff_w * w_arr[c_nb] - sign * f_adv_w * inv_w;
                        sst.d_rate_w[c] += diff_w / rho_c;
                    }
                }
            }
        }
    }
}

/// `Flux`: assemble SST advection, diffusion, and source terms into `SstState::rhs`.
#[allow(clippy::too_many_arguments)]
pub fn sst_flux_source_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    gas: Res<IdealGas>,
    visc: Res<Viscosity>,
    flux: Res<RiemannFluxResource>,
    cfg: Res<SstConfig>,
    bcs: Res<SstBoundaryRegistry>,
    wdist: Res<WallDistance>,
) {
    let cfd = reg.expect::<CfdState>("CfdState not registered");
    let eddy = reg.expect::<EddyViscosity>("EddyViscosity not registered");
    let mask = reg.get::<SolidMask>();
    let mut sst = reg.expect_mut::<SstState>("SstState not registered");
    assemble_sst_rhs(
        &*mesh,
        &cfd,
        &mut sst,
        &eddy,
        mask.as_deref(),
        &*eos.0,
        &gas,
        &visc,
        &*flux.0,
        &cfg,
        &bcs,
        &wdist,
    );
}

// ─── PostUpdate: point-implicit RK3/Euler update with strict positivity ──────

/// `PostUpdate`: advance `SstState::q` using the exact same time step (including
/// per-cell [`LocalTimeStep`] ratio when active) and RK stage weights as `CfdState`,
/// treating the stiff destruction terms point-implicitly so $k > 0$ and $\omega > 0$
/// are unconditionally preserved.
#[allow(clippy::too_many_arguments)]
pub fn sst_update_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    integ: Res<TimeIntegratorResource>,
    sstate: Res<SolverState>,
    lts: Option<Res<LocalTimeStep>>,
    cfg: Res<SstConfig>,
    mut stage_res: ResMut<SstIntegratorStage>,
) {
    let dt_ref = sstate.dt;
    let n_sub = integ.integrator().n_substeps();
    let stage = stage_res.stage;
    let cfd = reg.expect::<CfdState>("CfdState not registered");
    let mut sst = reg.expect_mut::<SstState>("SstState not registered");

    if stage == RkStage::First && n_sub > 1 {
        sst.save_state();
    }

    let lts_active = lts.as_deref().is_some_and(|l| l.active);
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();

    for k_i in 0..nk {
        for j_i in 0..nj {
            for i_i in 0..ni {
                let c = mesh.idx_raw(i_i + ng, j_i + ng, k_i + ng);
                let dt_c = if lts_active {
                    dt_ref * lts.as_deref().unwrap().ratio[c]
                } else {
                    dt_ref
                };

                let q = sst.q[c];
                let rhs = sst.rhs[c];
                let d_k = sst.d_rate_k[c].max(0.0);
                let d_w = sst.d_rate_w[c].max(0.0);
                let rho_new = cfd.u[c].rho.max(1e-30);

                // Point-implicit Forward Euler substep with Patankar positivity-preserving
                // linearization: any negative explicit RHS (e.g. stiff outgoing transport
                // or external negative sources) is folded into the point-implicit sink
                // rate d_eff = d_rate + (-rhs) / q_ref, preserving the exact steady-state
                // fixed point (rhs - d_rate * q = 0) while unconditionally preventing
                // collapse to omega_min = 1e-10 (and resulting mu_t/mu blowup).
                let q_k_ref = q.rho_k.max(rho_new * cfg.k_min);
                let q_w_ref = q.rho_omega.max(rho_new * cfg.omega_min);
                let (rhs_k_pos, d_k_eff) = if rhs.rho_k >= 0.0 {
                    (rhs.rho_k, d_k)
                } else {
                    (0.0, d_k + (-rhs.rho_k) / q_k_ref)
                };
                let (rhs_w_pos, d_w_eff) = if rhs.rho_omega >= 0.0 {
                    (rhs.rho_omega, d_w)
                } else {
                    (0.0, d_w + (-rhs.rho_omega) / q_w_ref)
                };

                let q_fe_k = (q.rho_k + dt_c * rhs_k_pos) / (1.0 + dt_c * d_k_eff);
                let q_fe_w = (q.rho_omega + dt_c * rhs_w_pos) / (1.0 + dt_c * d_w_eff);

                let (new_k, new_w) = if n_sub == 1 {
                    (q_fe_k, q_fe_w)
                } else {
                    let q0 = sst.q0[c];
                    match stage {
                        RkStage::First => (q_fe_k, q_fe_w),
                        RkStage::Second => (
                            0.75 * q0.rho_k + 0.25 * q_fe_k,
                            0.75 * q0.rho_omega + 0.25 * q_fe_w,
                        ),
                        RkStage::Third => (
                            (1.0 / 3.0) * q0.rho_k + (2.0 / 3.0) * q_fe_k,
                            (1.0 / 3.0) * q0.rho_omega + (2.0 / 3.0) * q_fe_w,
                        ),
                    }
                };

                sst.q[c] = SstVar {
                    rho_k: new_k.max(rho_new * cfg.k_min),
                    rho_omega: new_w.max(rho_new * cfg.omega_min),
                };
            }
        }
    }

    // Advance our lockstep stage marker.
    stage_res.stage = if n_sub == 1 {
        RkStage::First
    } else {
        match stage {
            RkStage::First => RkStage::Second,
            RkStage::Second => RkStage::Third,
            RkStage::Third => RkStage::First,
        }
    };
}
