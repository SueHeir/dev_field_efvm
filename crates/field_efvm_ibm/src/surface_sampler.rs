//! Generic curved-body signed-distance trait, trilinear fluid sampler, and
//! surface pressure / heat-flux profile extractor for immersed-boundary CFD.
//!
//! This module provides reusable surface-diagnostic and flow-coupling export
//! primitives over any [`StructuredMesh`] and any implicit geometry implementing
//! [`CurvedBodySdf`]:
//!
//! - [`CurvedBodySdf`]: generic signed-distance interface (negative inside
//!   solid, positive in fluid) with outward unit normal and surface projection,
//!   implemented out of the box for [`Cylinder`], [`Sphere`], and [`SphereBody`].
//! - [`sample_fluid_trilinear`]: solid-excluding, finite-checked trilinear
//!   interpolation of primitive fluid state at any point in the mesh.
//! - [`sample_cylinder_surface_at_angle`]: allocation-free, single-angle
//!   surface pressure, temperature, conductive heat-flux, and shear-stress
//!   probe on an axis-aligned [`Cylinder`].
//! - [`extract_surface_profile`] / [`extract_azimuthal_profile`]: wall-normal
//!   surface pressure, temperature, conductive heat-flux, and viscous
//!   shear-stress profile extractors along arbitrary surface point lists or
//!   azimuthal/meridional sweeps on a curved body, with CSV serialization via
//!   [`SurfaceProfile::to_csv`].

use crate::sphere::SphereBody;
use crate::{Cylinder, Sphere};
use field_efvm_eos::{thermal_conductivity_pr, Eos, IdealGas, Prandtl, Viscosity};
use field_efvm_state::{CfdState, PrimVar, SolidMask};
use field_core::{StructuredMesh, Vec3};
use std::fmt::Write as _;

// ─── Generic curved-body SDF trait ───────────────────────────────────────────

/// Generic implicit signed-distance representation of a curved solid body.
///
/// Convention: `signed_distance(p) < 0` inside the solid, `0` on the surface,
/// and `> 0` in the fluid. Outward normals point from solid into fluid
/// (`+∇φ / |∇φ|`).
pub trait CurvedBodySdf: Send + Sync {
    /// Signed distance to the body surface at `p` (negative inside the solid).
    fn signed_distance(&self, p: Vec3) -> f64;

    /// Outward (into-fluid) unit normal at `p`.
    ///
    /// The default implementation uses second-order central finite differences
    /// of [`signed_distance`](Self::signed_distance). Analytic bodies should
    /// override this with the exact closed-form gradient.
    fn surface_normal(&self, p: Vec3) -> Vec3 {
        let h = 1e-6;
        let gx = (self.signed_distance([p[0] + h, p[1], p[2]])
            - self.signed_distance([p[0] - h, p[1], p[2]]))
            / (2.0 * h);
        let gy = (self.signed_distance([p[0], p[1] + h, p[2]])
            - self.signed_distance([p[0], p[1] - h, p[2]]))
            / (2.0 * h);
        let gz = (self.signed_distance([p[0], p[1], p[2] + h])
            - self.signed_distance([p[0], p[1], p[2] - h]))
            / (2.0 * h);
        normalize_or(gx, gy, gz, [1.0, 0.0, 0.0])
    }

    /// Evaluate `(signed_distance, outward_unit_normal)` at `p` in one call.
    fn sdf_and_normal(&self, p: Vec3) -> (f64, Vec3) {
        (self.signed_distance(p), self.surface_normal(p))
    }

    /// Project `p` onto the zero-level-set surface (`p - φ(p) n̂(p)`).
    ///
    /// Exact in one step for Euclidean (1-Lipschitz) SDFs such as spheres and
    /// cylinders.
    fn project_to_surface(&self, p: Vec3) -> Vec3 {
        let (phi, n) = self.sdf_and_normal(p);
        [p[0] - phi * n[0], p[1] - phi * n[1], p[2] - phi * n[2]]
    }
}

#[inline]
fn normalize_or(x: f64, y: f64, z: f64, fallback: Vec3) -> Vec3 {
    let len = (x * x + y * y + z * z).sqrt();
    if len < 1e-15 || !len.is_finite() {
        fallback
    } else {
        [x / len, y / len, z / len]
    }
}

impl CurvedBodySdf for Cylinder {
    #[inline]
    fn signed_distance(&self, p: Vec3) -> f64 {
        Cylinder::signed_distance(self, p)
    }

    #[inline]
    fn surface_normal(&self, p: Vec3) -> Vec3 {
        Cylinder::normal(self, p)
    }

    #[inline]
    fn sdf_and_normal(&self, p: Vec3) -> (f64, Vec3) {
        let dx = p[0] - self.center_xy[0];
        let dy = p[1] - self.center_xy[1];
        let r = (dx * dx + dy * dy).sqrt();
        let n = if r < 1e-12 {
            [1.0, 0.0, 0.0]
        } else {
            [dx / r, dy / r, 0.0]
        };
        (r - self.radius, n)
    }
}

impl CurvedBodySdf for Sphere {
    #[inline]
    fn signed_distance(&self, p: Vec3) -> f64 {
        let dx = p[0] - self.center[0];
        let dy = p[1] - self.center[1];
        let dz = p[2] - self.center[2];
        (dx * dx + dy * dy + dz * dz).sqrt() - self.radius
    }

    #[inline]
    fn surface_normal(&self, p: Vec3) -> Vec3 {
        let dx = p[0] - self.center[0];
        let dy = p[1] - self.center[1];
        let dz = p[2] - self.center[2];
        normalize_or(dx, dy, dz, [1.0, 0.0, 0.0])
    }

    #[inline]
    fn sdf_and_normal(&self, p: Vec3) -> (f64, Vec3) {
        let dx = p[0] - self.center[0];
        let dy = p[1] - self.center[1];
        let dz = p[2] - self.center[2];
        let r = (dx * dx + dy * dy + dz * dz).sqrt();
        let n = if r < 1e-12 {
            [1.0, 0.0, 0.0]
        } else {
            [dx / r, dy / r, dz / r]
        };
        (r - self.radius, n)
    }
}

impl CurvedBodySdf for SphereBody {
    #[inline]
    fn signed_distance(&self, p: Vec3) -> f64 {
        SphereBody::signed_distance(self, p)
    }

    #[inline]
    fn surface_normal(&self, p: Vec3) -> Vec3 {
        SphereBody::normal(self, p)
    }

    #[inline]
    fn sdf_and_normal(&self, p: Vec3) -> (f64, Vec3) {
        let dx = p[0] - self.center[0];
        let dy = p[1] - self.center[1];
        let dz = p[2] - self.center[2];
        let r = (dx * dx + dy * dy + dz * dz).sqrt();
        let n = if r < 1e-12 {
            [1.0, 0.0, 0.0]
        } else {
            [dx / r, dy / r, dz / r]
        };
        (r - self.radius, n)
    }
}

// ─── Trilinear fluid sampler ─────────────────────────────────────────────────

/// Trilinear interpolation of primitive fluid variables at `point` from the 8
/// bracketing cells of `mesh`, excluding solid cells, non-positive densities,
/// and non-finite states, and renormalizing the remaining fluid weights.
///
/// Returns `None` if `point` lies outside the mesh (`mesh.locate(point)` is
/// `None`) or if the sum of valid fluid weights is below `1e-12`.
pub fn sample_fluid_trilinear<M: StructuredMesh>(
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
                if !u.rho.is_finite() || u.rho <= 0.0 {
                    continue;
                }
                let p = eos.cons_to_prim(u);
                if !p.p.is_finite()
                    || !p.t.is_finite()
                    || !p.u.is_finite()
                    || !p.v.is_finite()
                    || !p.w.is_finite()
                {
                    continue;
                }
                let w = wx * wy * wz;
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
    Some(PrimVar::new(
        acc[0] * inv,
        acc[1] * inv,
        acc[2] * inv,
        acc[3] * inv,
        acc[4] * inv,
        acc[5] * inv,
    ))
}

// ─── Surface sampling types ──────────────────────────────────────────────────

/// Fluid field and transport context for surface pressure, heat-flux, and
/// shear-stress extraction.
#[derive(Clone, Copy)]
pub struct SurfaceSamplerContext<'a, M: StructuredMesh> {
    /// Structured mesh hosting the fluid field.
    pub mesh: &'a M,
    /// Conserved fluid state.
    pub state: &'a CfdState,
    /// Solid mask; solid cells are excluded from trilinear sampling stencils.
    pub mask: &'a SolidMask,
    /// Ideal-gas EOS supplying pressure, temperature, `gamma`, and `r_gas`.
    pub gas: &'a IdealGas,
    /// Dynamic viscosity model for thermal conductivity `k(T)` and wall shear.
    pub visc: Viscosity,
    /// Laminar Prandtl number for `k = mu * cp / Pr`.
    pub pr: Prandtl,
    /// Wall-normal probe offset into the fluid (m, strictly positive).
    pub sample_offset: f64,
}

/// A single surface-profile sample extracted at an immersed body station.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceSample {
    /// Surface point coordinates `[x, y, z]` (m).
    pub position: Vec3,
    /// Outward unit normal pointing from solid into fluid.
    pub normal: Vec3,
    /// Fluid probe coordinates `position + sample_offset * normal` (m).
    pub sample_point: Vec3,
    /// Azimuthal or meridional angle (rad; `0.0` for non-angular point lists).
    pub angle_rad: f64,
    /// Cumulative surface arc length (m) along the profile.
    pub arc_length: f64,
    /// Wall temperature used to evaluate the conductive heat flux (K).
    pub t_wall: f64,
    /// Sampled fluid pressure at `sample_point` (Pa).
    pub pressure: f64,
    /// Sampled fluid temperature at `sample_point` (K).
    pub temperature: f64,
    /// Sampled fluid density at `sample_point` (kg/m^3).
    pub density: f64,
    /// Sampled fluid velocity `[u, v, w]` at `sample_point` (m/s).
    pub velocity: Vec3,
    /// Conductive heat flux from fluid into solid (W/m^2):
    /// `q_in = 0.5 * (k(t_wall) + k(T_sample)) * (T_sample - t_wall) / sample_offset`.
    pub heat_flux: f64,
    /// Tangential viscous wall shear stress magnitude (Pa, stationary wall):
    /// `tau_w = 0.5 * (mu(t_wall) + mu(T_sample)) * |u_t| / sample_offset`.
    pub shear_stress: f64,
}

/// Ordered sequence of surface samples along an immersed-body curve or
/// azimuthal sweep.
#[derive(Debug, Clone, Default)]
pub struct SurfaceProfile {
    /// Extracted surface stations in profile order.
    pub samples: Vec<SurfaceSample>,
}

impl SurfaceProfile {
    /// Number of valid sampled stations.
    pub fn len(&self) -> usize {
        self.samples.len()
    }

    /// True if no stations were sampled.
    pub fn is_empty(&self) -> bool {
        self.samples.is_empty()
    }

    /// Maximum sampled surface pressure (Pa), or `None` if empty.
    pub fn peak_pressure(&self) -> Option<f64> {
        self.samples.iter().map(|s| s.pressure).reduce(f64::max)
    }

    /// Maximum sampled heat flux into the solid (W/m^2), or `None` if empty.
    pub fn peak_heat_flux(&self) -> Option<f64> {
        self.samples.iter().map(|s| s.heat_flux).reduce(f64::max)
    }

    /// Arithmetic mean of sampled surface pressure (Pa), or `None` if empty.
    pub fn mean_pressure(&self) -> Option<f64> {
        if self.samples.is_empty() {
            return None;
        }
        Some(self.samples.iter().map(|s| s.pressure).sum::<f64>() / self.samples.len() as f64)
    }

    /// Arithmetic mean of sampled surface heat flux (W/m^2), or `None` if empty.
    pub fn mean_heat_flux(&self) -> Option<f64> {
        if self.samples.is_empty() {
            return None;
        }
        Some(self.samples.iter().map(|s| s.heat_flux).sum::<f64>() / self.samples.len() as f64)
    }

    /// Trapezoidal integral of `heat_flux` over `arc_length` (W/m).
    pub fn integrated_heat_load(&self) -> f64 {
        self.samples
            .windows(2)
            .map(|w| 0.5 * (w[0].heat_flux + w[1].heat_flux) * (w[1].arc_length - w[0].arc_length))
            .sum()
    }

    /// Serialize the profile to CSV with a descriptive header row.
    pub fn to_csv(&self) -> String {
        let mut out = String::from(
            "angle_deg,arc_length,x,y,z,nx,ny,nz,p,t_sample,t_wall,q_in,tau_w\n",
        );
        for s in &self.samples {
            let _ = writeln!(
                out,
                "{:.6},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e}",
                s.angle_rad.to_degrees(),
                s.arc_length,
                s.position[0],
                s.position[1],
                s.position[2],
                s.normal[0],
                s.normal[1],
                s.normal[2],
                s.pressure,
                s.temperature,
                s.t_wall,
                s.heat_flux,
                s.shear_stress,
            );
        }
        out
    }
}

// ─── Azimuthal / meridional plane & ray-surface intersection ─────────────────

/// Orthonormal plane for azimuthal or meridional surface sweeps around a curved
/// body: ray directions are `dir(theta) = cos(theta) * ref_dir + sin(theta) * perp_dir`.
#[derive(Debug, Clone, Copy)]
pub struct AzimuthalPlane {
    /// Ray origin inside the solid body (e.g. cylinder or sphere center).
    pub origin: Vec3,
    /// Unit direction corresponding to `theta = 0`.
    pub ref_dir: Vec3,
    /// Unit direction orthogonal to `ref_dir`, corresponding to `theta = +pi/2`.
    pub perp_dir: Vec3,
}

impl AzimuthalPlane {
    /// Construct an orthonormal plane from `origin`, a primary direction
    /// `ref_dir`, and a second non-collinear direction `perp_hint` via
    /// Gram–Schmidt orthonormalization.
    ///
    /// Returns `None` if `ref_dir` is zero or `perp_hint` is collinear with it.
    pub fn new(origin: Vec3, ref_dir: Vec3, perp_hint: Vec3) -> Option<Self> {
        let r_len = dot3(ref_dir, ref_dir).sqrt();
        if r_len < 1e-15 || !r_len.is_finite() {
            return None;
        }
        let e0 = [ref_dir[0] / r_len, ref_dir[1] / r_len, ref_dir[2] / r_len];
        let proj = dot3(perp_hint, e0);
        let p = [
            perp_hint[0] - proj * e0[0],
            perp_hint[1] - proj * e0[1],
            perp_hint[2] - proj * e0[2],
        ];
        let p_len = dot3(p, p).sqrt();
        if p_len < 1e-15 || !p_len.is_finite() {
            return None;
        }
        let e1 = [p[0] / p_len, p[1] / p_len, p[2] / p_len];
        Some(Self { origin, ref_dir: e0, perp_dir: e1 })
    }

    /// Standard polar plane in `xy`: `theta = 0` along `+x`, `theta = +pi/2` along `+y`.
    pub fn xy(origin: Vec3) -> Self {
        Self { origin, ref_dir: [1.0, 0.0, 0.0], perp_dir: [0.0, 1.0, 0.0] }
    }

    /// Stagnation-angle plane in `xy` for `+x` freestream flow: `theta = 0`
    /// points upstream (`-x`), `theta = +pi/2` points along `+y`.
    pub fn stagnation_xy(origin: Vec3) -> Self {
        Self { origin, ref_dir: [-1.0, 0.0, 0.0], perp_dir: [0.0, 1.0, 0.0] }
    }

    /// Unit ray direction at angle `theta_rad`.
    #[inline]
    pub fn direction(&self, theta_rad: f64) -> Vec3 {
        let (s, c) = theta_rad.sin_cos();
        [
            c * self.ref_dir[0] + s * self.perp_dir[0],
            c * self.ref_dir[1] + s * self.perp_dir[1],
            c * self.ref_dir[2] + s * self.perp_dir[2],
        ]
    }
}

/// Generate `n` uniformly spaced angles in `[start_rad, end_rad]` (inclusive
/// when `n >= 2`; returns `[start_rad]` when `n == 1` and empty when `n == 0`).
pub fn uniform_angles_rad(start_rad: f64, end_rad: f64, n: usize) -> Vec<f64> {
    match n {
        0 => Vec::new(),
        1 => vec![start_rad],
        _ => {
            let denom = (n - 1) as f64;
            (0..n).map(|i| start_rad + (end_rad - start_rad) * (i as f64 / denom)).collect()
        }
    }
}

/// Locate the surface intersection `signed_distance(origin + s * dir) = 0`
/// along a ray starting strictly inside `body` (`signed_distance(origin) < 0`).
///
/// Uses bounded sphere-tracing to bracket the first zero crossing within
/// `[0, max_dist]` followed by bisection to `~1e-12` relative accuracy.
/// Returns `None` if `origin` is not inside the body, `dir` is degenerate, or
/// no crossing is found within `max_dist`.
pub fn find_surface_along_ray<B: CurvedBodySdf + ?Sized>(
    body: &B,
    origin: Vec3,
    dir: Vec3,
    max_dist: f64,
) -> Option<Vec3> {
    if !max_dist.is_finite() || max_dist <= 0.0 {
        return None;
    }
    let d_len = dot3(dir, dir).sqrt();
    if !d_len.is_finite() || d_len < 1e-15 {
        return None;
    }
    let u = [dir[0] / d_len, dir[1] / d_len, dir[2] / d_len];

    let eval = |s: f64| -> Vec3 {
        [origin[0] + s * u[0], origin[1] + s * u[1], origin[2] + s * u[2]]
    };

    let phi0 = body.signed_distance(origin);
    if !phi0.is_finite() || phi0 >= 0.0 {
        return None;
    }

    let min_step = 1e-9 * max_dist;
    let max_step = 0.05 * max_dist;
    let mut s_lo = 0.0;
    let mut s_hi = 0.0;
    let mut phi = phi0;
    let mut bracketed = false;

    for _ in 0..256 {
        let step = (-phi).clamp(min_step, max_step);
        let s_next = (s_lo + step).min(max_dist);
        let phi_next = body.signed_distance(eval(s_next));
        if !phi_next.is_finite() {
            return None;
        }
        if phi_next >= 0.0 {
            s_hi = s_next;
            bracketed = true;
            break;
        }
        if s_next >= max_dist {
            break;
        }
        s_lo = s_next;
        phi = phi_next;
    }

    if !bracketed {
        return None;
    }

    let tol = 1e-12 * max_dist.max(1.0);
    for _ in 0..64 {
        if (s_hi - s_lo) <= tol {
            break;
        }
        let s_mid = 0.5 * (s_lo + s_hi);
        let phi_mid = body.signed_distance(eval(s_mid));
        if phi_mid < 0.0 {
            s_lo = s_mid;
        } else {
            s_hi = s_mid;
        }
    }

    Some(eval(0.5 * (s_lo + s_hi)))
}

// ─── Surface profile extractors ──────────────────────────────────────────────

/// Sample fluid pressure, temperature, conductive heat flux into the solid, and
/// tangential wall shear stress at a single surface point `(position, normal)`.
///
/// Returns `None` if `sample_offset` or `t_wall` is non-positive/non-finite,
/// `normal` is degenerate, or [`sample_fluid_trilinear`] cannot sample the
/// probe point `position + sample_offset * normal`.
pub fn sample_surface_point<M: StructuredMesh>(
    ctx: &SurfaceSamplerContext<'_, M>,
    position: Vec3,
    normal: Vec3,
    t_wall: f64,
    angle_rad: f64,
    arc_length: f64,
) -> Option<SurfaceSample> {
    if !(ctx.sample_offset > 0.0 && ctx.sample_offset.is_finite()) {
        return None;
    }
    if !(t_wall > 0.0 && t_wall.is_finite()) {
        return None;
    }
    let n_len = dot3(normal, normal).sqrt();
    if !(n_len > 1e-12 && n_len.is_finite()) {
        return None;
    }
    let n = [normal[0] / n_len, normal[1] / n_len, normal[2] / n_len];
    let sample_point = [
        position[0] + ctx.sample_offset * n[0],
        position[1] + ctx.sample_offset * n[1],
        position[2] + ctx.sample_offset * n[2],
    ];
    let prim = sample_fluid_trilinear(ctx.mesh, ctx.state, ctx.mask, ctx.gas, sample_point)?;

    let mu_w = ctx.visc.mu(t_wall);
    let mu_s = ctx.visc.mu(prim.t);
    let k_w = thermal_conductivity_pr(mu_w, ctx.gas.gamma, ctx.gas.r_gas, ctx.pr);
    let k_s = thermal_conductivity_pr(mu_s, ctx.gas.gamma, ctx.gas.r_gas, ctx.pr);
    let k_eff = 0.5 * (k_w + k_s);
    let heat_flux = k_eff * (prim.t - t_wall) / ctx.sample_offset;

    let vel = [prim.u, prim.v, prim.w];
    let u_dot_n = dot3(vel, n);
    let ut = [vel[0] - u_dot_n * n[0], vel[1] - u_dot_n * n[1], vel[2] - u_dot_n * n[2]];
    let ut_mag = dot3(ut, ut).sqrt();
    let mu_eff = 0.5 * (mu_w + mu_s);
    let shear_stress = mu_eff * ut_mag / ctx.sample_offset;

    Some(SurfaceSample {
        position,
        normal: n,
        sample_point,
        angle_rad,
        arc_length,
        t_wall,
        pressure: prim.p,
        temperature: prim.t,
        density: prim.rho,
        velocity: vel,
        heat_flux,
        shear_stress,
    })
}

/// Sample surface pressure, temperature, conductive heat flux into the solid,
/// and tangential wall shear stress at a single circumferential angle
/// `theta_rad` on an axis-aligned [`Cylinder`] at spanwise coordinate `z`.
///
/// The angle convention matches [`AzimuthalPlane::stagnation_xy`] (and
/// Wieting 1987 Fig. 10 / Appendix E): `theta_rad = 0` is the upstream
/// stagnation point `(center_xy[0] - radius, center_xy[1], z)` with outward
/// normal `(-1, 0, 0)`, `+theta_rad` rotates toward `+y`, and `-theta_rad`
/// rotates toward `-y`:
///
/// - `normal = [-cos(theta_rad), sin(theta_rad), 0.0]`
/// - `position = [center_xy[0] + radius * normal[0], center_xy[1] + radius * normal[1], z]`
/// - `arc_length = radius * theta_rad` (signed arc length from stagnation)
///
/// Allocation-free and atomic-free: evaluates the analytic cylinder surface
/// point and outward normal directly without ray-marching or heap allocation,
/// making it suitable for in-loop steadiness monitoring as well as angular
/// profile sweeps.
///
/// Returns `None` if `cylinder.radius` is non-positive/non-finite, `z` or
/// `theta_rad` is non-finite, or [`sample_surface_point`] cannot sample the
/// fluid probe point.
pub fn sample_cylinder_surface_at_angle<M: StructuredMesh>(
    ctx: &SurfaceSamplerContext<'_, M>,
    cylinder: &Cylinder,
    z: f64,
    theta_rad: f64,
    t_wall: f64,
) -> Option<SurfaceSample> {
    if !(cylinder.radius > 0.0
        && cylinder.radius.is_finite()
        && z.is_finite()
        && theta_rad.is_finite())
    {
        return None;
    }
    let (sin_th, cos_th) = theta_rad.sin_cos();
    let normal = [-cos_th, sin_th, 0.0];
    let position = [
        cylinder.center_xy[0] + cylinder.radius * normal[0],
        cylinder.center_xy[1] + cylinder.radius * normal[1],
        z,
    ];
    let arc_length = cylinder.radius * theta_rad;
    sample_surface_point(ctx, position, normal, t_wall, theta_rad, arc_length)
}

/// Extract a surface profile along an ordered list of points near or on `body`
/// with a uniform wall temperature `t_wall` (K).
///
/// Each input point is projected onto the zero level set of `body` via
/// [`CurvedBodySdf::project_to_surface`], assigned its outward normal via
/// [`CurvedBodySdf::surface_normal`], and integrated for cumulative chord arc
/// length. Points whose fluid probe falls outside the valid fluid region are
/// skipped.
pub fn extract_surface_profile<M: StructuredMesh, B: CurvedBodySdf + ?Sized>(
    ctx: &SurfaceSamplerContext<'_, M>,
    body: &B,
    surface_points: &[Vec3],
    t_wall: f64,
) -> SurfaceProfile {
    extract_surface_profile_with_wall_temp(ctx, body, surface_points, |_, _| t_wall)
}

/// Extract a surface profile along an ordered list of points near or on `body`
/// with a spatially varying wall temperature callback `t_wall_fn(position, idx)`.
pub fn extract_surface_profile_with_wall_temp<
    M: StructuredMesh,
    B: CurvedBodySdf + ?Sized,
    F: Fn(Vec3, usize) -> f64,
>(
    ctx: &SurfaceSamplerContext<'_, M>,
    body: &B,
    surface_points: &[Vec3],
    t_wall_fn: F,
) -> SurfaceProfile {
    let mut samples = Vec::with_capacity(surface_points.len());
    let mut arc = 0.0;
    let mut prev_pos: Option<Vec3> = None;

    for (idx, &raw_p) in surface_points.iter().enumerate() {
        let pos = body.project_to_surface(raw_p);
        if let Some(prev) = prev_pos {
            arc += dist3(prev, pos);
        }
        prev_pos = Some(pos);
        let normal = body.surface_normal(pos);
        let tw = t_wall_fn(pos, idx);
        if let Some(sample) = sample_surface_point(ctx, pos, normal, tw, 0.0, arc) {
            samples.push(sample);
        }
    }

    SurfaceProfile { samples }
}

/// Extract an azimuthal or meridional surface pressure and heat-flux profile on
/// `body` by casting rays in `plane` at each angle in `angles_rad` with uniform
/// wall temperature `t_wall` (K).
///
/// For each angle, [`find_surface_along_ray`] locates the exact surface
/// intersection within `max_radius`, [`CurvedBodySdf::surface_normal`] supplies
/// the true outward normal (which need not be radial for non-spherical bodies),
/// and [`sample_surface_point`] evaluates pressure, heat flux, and wall shear.
pub fn extract_azimuthal_profile<M: StructuredMesh, B: CurvedBodySdf + ?Sized>(
    ctx: &SurfaceSamplerContext<'_, M>,
    body: &B,
    plane: &AzimuthalPlane,
    angles_rad: &[f64],
    max_radius: f64,
    t_wall: f64,
) -> SurfaceProfile {
    extract_azimuthal_profile_with_wall_temp(
        ctx,
        body,
        plane,
        angles_rad,
        max_radius,
        |_, _, _| t_wall,
    )
}

/// Extract an azimuthal or meridional surface profile on `body` with a
/// spatially varying wall temperature callback `t_wall_fn(position, angle_rad, idx)`.
pub fn extract_azimuthal_profile_with_wall_temp<
    M: StructuredMesh,
    B: CurvedBodySdf + ?Sized,
    F: Fn(Vec3, f64, usize) -> f64,
>(
    ctx: &SurfaceSamplerContext<'_, M>,
    body: &B,
    plane: &AzimuthalPlane,
    angles_rad: &[f64],
    max_radius: f64,
    t_wall_fn: F,
) -> SurfaceProfile {
    let mut samples = Vec::with_capacity(angles_rad.len());
    let mut arc = 0.0;
    let mut prev_pos: Option<Vec3> = None;

    for (idx, &theta) in angles_rad.iter().enumerate() {
        let dir = plane.direction(theta);
        let Some(pos) = find_surface_along_ray(body, plane.origin, dir, max_radius) else {
            continue;
        };
        if let Some(prev) = prev_pos {
            arc += dist3(prev, pos);
        }
        prev_pos = Some(pos);
        let normal = body.surface_normal(pos);
        let tw = t_wall_fn(pos, theta, idx);
        if let Some(sample) = sample_surface_point(ctx, pos, normal, tw, theta, arc) {
            samples.push(sample);
        }
    }

    SurfaceProfile { samples }
}

#[inline]
fn dot3(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn dist3(a: Vec3, b: Vec3) -> f64 {
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let dz = b[2] - a[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

// ─── Unit tests ──────────────────────────────────────────────────────────────

/// One solid-fluid staircase face sample on a cylinder forebody.
#[derive(Debug, Clone, Copy)]
pub struct StaircaseFaceSample {
    /// Azimuthal angle in degrees (`0` = stagnation point `(-R, 0)`, `+` = `+y`).
    pub theta_deg: f64,
    /// Normal axis of the staircase face (`0` = x, `1` = y).
    pub face_dim: usize,
    /// Conservative conductive heat flux `k_face * (T_fluid - T_solid) / dn` \[W/m²\].
    pub q_face_wm2: f64,
    /// Face area \[m²\].
    pub area_m2: f64,
    /// Adjacent fluid cell temperature \[K\].
    pub t_fluid_k: f64,
    /// Adjacent solid ghost cell temperature \[K\].
    pub t_solid_k: f64,
}

/// Enumerate every solid-fluid staircase face on a cylinder centered at
/// `center_xy` within `|theta_deg| <= max_theta_deg` and evaluate the
/// conservative conductive face heat flux
/// `k_face * (T_fluid - T_solid_ghost) / dn`.
#[allow(clippy::too_many_arguments)]
pub fn collect_cylinder_staircase_faces<M: StructuredMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    gas: &IdealGas,
    visc: Viscosity,
    pr: Prandtl,
    center_xy: [f64; 2],
    max_theta_deg: f64,
) -> Vec<StaircaseFaceSample> {
    let mut out = Vec::new();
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
                let face_area = [dy * dz, dx * dz];
                let dn = [dx, dy];
                let cs = mesh.cell_centroid(c);
                let prim_s = gas.cons_to_prim(&state.u[c]);
                let k_s = thermal_conductivity_pr(visc.mu(prim_s.t), gas.gamma, gas.r_gas, pr);
                let nbrs = [
                    (mesh.idx_raw(ir + 1, jr, kr), 0usize, 0.5 * dx, 0.0),
                    (mesh.idx_raw(ir - 1, jr, kr), 0usize, -0.5 * dx, 0.0),
                    (mesh.idx_raw(ir, jr + 1, kr), 1usize, 0.0, 0.5 * dy),
                    (mesh.idx_raw(ir, jr - 1, kr), 1usize, 0.0, -0.5 * dy),
                ];
                for (nbr, dim, ox, oy) in nbrs {
                    if mask.solid[nbr] {
                        continue;
                    }
                    let fx = cs[0] + ox - center_xy[0];
                    let fy = cs[1] + oy - center_xy[1];
                    let theta_deg = fy.atan2(-fx).to_degrees();
                    if theta_deg.abs() > max_theta_deg {
                        continue;
                    }
                    let prim_f = gas.cons_to_prim(&state.u[nbr]);
                    let k_f = thermal_conductivity_pr(visc.mu(prim_f.t), gas.gamma, gas.r_gas, pr);
                    let k_face = 0.5 * (k_s + k_f);
                    let q_face = k_face * (prim_f.t - prim_s.t) / dn[dim];
                    out.push(StaircaseFaceSample {
                        theta_deg,
                        face_dim: dim,
                        q_face_wm2: q_face,
                        area_m2: face_area[dim],
                        t_fluid_k: prim_f.t,
                        t_solid_k: prim_s.t,
                    });
                }
            }
        }
    }
    out.sort_by(|a, b| a.theta_deg.total_cmp(&b.theta_deg));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_efvm_state::ConsVar;
    use field_core::{FieldData, FvMesh, UniformMesh, UniformMeshConfig};
    use std::f64::consts::{FRAC_PI_2, PI};

    /// Simple custom ellipsoid SDF that only implements `signed_distance` to
    /// exercise the default central-difference `surface_normal` and
    /// `find_surface_along_ray` on a non-spherical curved body.
    struct Ellipsoid {
        center: Vec3,
        semi_axes: Vec3,
    }

    impl CurvedBodySdf for Ellipsoid {
        fn signed_distance(&self, p: Vec3) -> f64 {
            let q = [
                (p[0] - self.center[0]) / self.semi_axes[0],
                (p[1] - self.center[1]) / self.semi_axes[1],
                (p[2] - self.center[2]) / self.semi_axes[2],
            ];
            let k0 = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt();
            if k0 < 1e-15 {
                return -self.semi_axes[0].min(self.semi_axes[1]).min(self.semi_axes[2]);
            }
            let r = [
                q[0] / self.semi_axes[0],
                q[1] / self.semi_axes[1],
                q[2] / self.semi_axes[2],
            ];
            let k1 = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
            k0 * (k0 - 1.0) / k1
        }
    }

    fn build_mesh_and_fields(
        cfg: UniformMeshConfig,
    ) -> (UniformMesh, CfdState, SolidMask) {
        let mesh = UniformMesh::from_config(&cfg);
        let n_total = mesh.n_cells_total();
        let mut state = CfdState::default();
        state.resize(n_total);
        let mut mask = SolidMask::default();
        mask.resize(n_total);
        (mesh, state, mask)
    }

    #[test]
    fn curved_body_sdf_cylinder_sphere_and_custom_ellipsoid() {
        let cyl = Cylinder { center_xy: [0.2, -0.3], radius: 0.5 };
        let (phi, n) = cyl.sdf_and_normal([0.2 + 0.8, -0.3, 1.7]);
        assert!((phi - 0.3).abs() < 1e-12);
        assert!((n[0] - 1.0).abs() < 1e-12 && n[1].abs() < 1e-12 && n[2].abs() < 1e-12);
        let proj = cyl.project_to_surface([0.2 + 0.8, -0.3, 1.7]);
        assert!((proj[0] - 0.7).abs() < 1e-12 && (proj[1] + 0.3).abs() < 1e-12);
        assert!((proj[2] - 1.7).abs() < 1e-12);

        let sph = Sphere { center: [1.0, -2.0, 0.5], radius: 0.4 };
        let body = SphereBody::fixed([1.0, -2.0, 0.5], 0.4);
        let probe = [1.0, -2.0 + 0.6, 0.5 + 0.8]; // r = 1.0
        let (phi_s, n_s) = sph.sdf_and_normal(probe);
        let (phi_b, n_b) = body.sdf_and_normal(probe);
        assert!((phi_s - 0.6).abs() < 1e-12);
        assert!((phi_s - phi_b).abs() < 1e-12);
        for d in 0..3 {
            assert!((n_s[d] - n_b[d]).abs() < 1e-12);
        }
        assert!((n_s[1] - 0.6).abs() < 1e-12 && (n_s[2] - 0.8).abs() < 1e-12);

        // Custom ellipsoid: ray intersection and default central-difference normal
        let ell = Ellipsoid { center: [0.0, 0.0, 0.0], semi_axes: [0.6, 0.3, 0.3] };
        let dir = [-0.6_f64, 0.8, 0.0];
        let hit = find_surface_along_ray(&ell, [0.0, 0.0, 0.0], dir, 2.0)
            .expect("ellipsoid ray intersection");
        // Verify point lies on (x/a)^2 + (y/b)^2 + (z/c)^2 = 1
        let quad = (hit[0] / 0.6).powi(2) + (hit[1] / 0.3).powi(2) + (hit[2] / 0.3).powi(2);
        assert!((quad - 1.0).abs() < 1e-10, "quad={quad}");
        // Analytic outward normal is proportional to (x/a^2, y/b^2, z/c^2)
        let n_fd = ell.surface_normal(hit);
        let n_exact = normalize_or(
            hit[0] / (0.6 * 0.6),
            hit[1] / (0.3 * 0.3),
            hit[2] / (0.3 * 0.3),
            [1.0, 0.0, 0.0],
        );
        for d in 0..3 {
            assert!(
                (n_fd[d] - n_exact[d]).abs() < 1e-6,
                "ellipsoid normal[{d}]: fd={} vs exact={}",
                n_fd[d],
                n_exact[d]
            );
        }
    }

    #[test]
    fn trilinear_sampler_recovers_linear_field_and_skips_solid_cells() {
        let gas = IdealGas::air();
        let cfg = UniformMeshConfig {
            nx: 8,
            ny: 8,
            nz: 8,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let (mesh, mut state, mut mask) = build_mesh_and_fields(cfg);

        // Fill a linear primitive field: p, T, u, v, w are affine functions of (x, y, z).
        let p_fn = |x: Vec3| 100_000.0 + 5_000.0 * x[0] - 3_000.0 * x[1] + 2_000.0 * x[2];
        let t_fn = |x: Vec3| 300.0 + 40.0 * x[0] + 25.0 * x[1] - 15.0 * x[2];
        let u_fn = |x: Vec3| 10.0 + 4.0 * x[0] - 2.0 * x[1] + 1.0 * x[2];

        for (c, cell_u) in state.u.iter_mut().enumerate().take(mesh.n_cells_total()) {
            let cc = mesh.cell_centroid(c);
            let p = p_fn(cc);
            let t = t_fn(cc);
            let rho = p / (gas.r_gas * t);
            *cell_u = gas.prim_to_cons(&PrimVar::new(rho, u_fn(cc), -0.5 * u_fn(cc), 2.0, p, t));
        }

        // Sample an interior off-center point: trilinear interpolation must be exact for affine fields.
        let pt = [0.37, 0.61, 0.44];
        let s = sample_fluid_trilinear(&mesh, &state, &mask, &gas, pt).expect("fluid sample");
        assert!((s.p - p_fn(pt)).abs() < 1e-8, "p={} vs {}", s.p, p_fn(pt));
        assert!((s.t - t_fn(pt)).abs() < 1e-8, "t={} vs {}", s.t, t_fn(pt));
        assert!((s.u - u_fn(pt)).abs() < 1e-8, "u={} vs {}", s.u, u_fn(pt));
        assert!((s.w - 2.0).abs() < 1e-10);

        // Mark one corner of the bracketing stencil as solid with bogus state, and another with rho=0:
        // sampler must skip both and still return a finite, reasonable state.
        let (lo, _) = mesh.locate(pt).unwrap();
        let c_solid = mesh.idx_raw(lo[0], lo[1], lo[2]);
        mask.solid[c_solid] = true;
        state.u[c_solid] = ConsVar::new(1.0, 0.0, 0.0, 0.0, 1e12);
        let c_zero = mesh.idx_raw(lo[0] + 1, lo[1], lo[2]);
        state.u[c_zero] = ConsVar::ZERO;

        let s_masked =
            sample_fluid_trilinear(&mesh, &state, &mask, &gas, pt).expect("masked sample");
        assert!(s_masked.p.is_finite() && s_masked.t.is_finite());
        assert!((s_masked.p - p_fn(pt)).abs() / p_fn(pt) < 0.02);
        assert!((s_masked.t - t_fn(pt)).abs() / t_fn(pt) < 0.02);

        // Out-of-bounds point returns None.
        assert!(sample_fluid_trilinear(&mesh, &state, &mask, &gas, [2.5, 0.5, 0.5]).is_none());

        // All-solid stencil returns None.
        for di in 0..2 {
            for dj in 0..2 {
                for dk in 0..2 {
                    mask.solid[mesh.idx_raw(lo[0] + di, lo[1] + dj, lo[2] + dk)] = true;
                }
            }
        }
        assert!(sample_fluid_trilinear(&mesh, &state, &mask, &gas, pt).is_none());
    }

    #[test]
    fn cylinder_analytical_azimuthal_pressure_and_heat_flux_profile() {
        let gas = IdealGas::air();
        let mu = 1.8e-5;
        let visc = Viscosity::Constant(mu);
        let pr = Prandtl(0.71);
        let k_exact = thermal_conductivity_pr(mu, gas.gamma, gas.r_gas, pr);

        let cyl = Cylinder { center_xy: [0.0, 0.0], radius: 0.25 };
        let t_wall = 300.0;
        let p_base = 50_000.0;
        let dp_stag = 20_000.0;
        let q_stag_exact = 250.0; // W/m^2 at theta = 0
        let shear_rate = 100.0; // 1/s -> tau_w = mu * shear_rate

        let cfg = UniformMeshConfig {
            nx: 96,
            ny: 96,
            nz: 1,
            ng: 2,
            bounds_lo: [-0.6, -0.6, -0.05],
            bounds_hi: [0.6, 0.6, 0.05],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let (mesh, mut state, mut mask) = build_mesh_and_fields(cfg);
        let dx = mesh.spacing(0, 0);

        for c in 0..mesh.n_cells_total() {
            let cc = mesh.cell_centroid(c);
            let phi = cyl.signed_distance(cc);
            if phi < 0.0 {
                mask.solid[c] = true;
                // Deliberately extreme solid state to verify zero contamination.
                let rho_s = 100.0;
                state.u[c] = gas.prim_to_cons(&PrimVar::new(rho_s, 0.0, 0.0, 0.0, 1e8, 9999.0));
            } else {
                // Stagnation angle: theta = 0 at (-R, 0), cos(theta) = -x / r.
                let r = (cc[0] * cc[0] + cc[1] * cc[1]).sqrt();
                let cos_th = -cc[0] / r;
                let p = p_base + dp_stag * cos_th.max(0.0);
                let q_local = q_stag_exact * (0.5 + 0.5 * cos_th);
                let t = t_wall + (q_local / k_exact) * phi;
                let rho = p / (gas.r_gas * t);
                // Purely tangential velocity field with uniform wall-normal shear rate.
                let ut_mag = shear_rate * phi;
                let tx = -cc[1] / r;
                let ty = cc[0] / r;
                state.u[c] = gas.prim_to_cons(&PrimVar::new(
                    rho,
                    ut_mag * tx,
                    ut_mag * ty,
                    0.0,
                    p,
                    t,
                ));
            }
        }

        let ctx = SurfaceSamplerContext {
            mesh: &mesh,
            state: &state,
            mask: &mask,
            gas: &gas,
            visc,
            pr,
            sample_offset: 1.5 * dx,
        };
        let plane = AzimuthalPlane::stagnation_xy([0.0, 0.0, 0.0]);
        let angles = uniform_angles_rad(-FRAC_PI_2, FRAC_PI_2, 37);
        let profile = extract_azimuthal_profile(&ctx, &cyl, &plane, &angles, 1.0, t_wall);

        assert_eq!(profile.len(), angles.len());
        let expected_arc = cyl.radius * PI;
        let last_arc = profile.samples.last().unwrap().arc_length;
        assert!(
            (last_arc - expected_arc).abs() / expected_arc < 2e-3,
            "arc_length={last_arc} vs exact={expected_arc}"
        );

        let tau_exact = mu * shear_rate;
        let mut max_p_rel = 0.0_f64;
        let mut max_q_rel = 0.0_f64;
        let mut max_tau_rel = 0.0_f64;

        for s in &profile.samples {
            let cos_th = s.angle_rad.cos();
            let p_exact = p_base + dp_stag * cos_th.max(0.0);
            let q_exact = q_stag_exact * (0.5 + 0.5 * cos_th);
            max_p_rel = max_p_rel.max((s.pressure - p_exact).abs() / p_exact);
            max_q_rel = max_q_rel.max((s.heat_flux - q_exact).abs() / q_exact);
            max_tau_rel = max_tau_rel.max((s.shear_stress - tau_exact).abs() / tau_exact);

            // Surface point lies on the cylinder and normal is outward radial.
            let r_s = (s.position[0].powi(2) + s.position[1].powi(2)).sqrt();
            assert!((r_s - cyl.radius).abs() < 1e-11);
            assert!((s.normal[0] + cos_th).abs() < 1e-11);
            assert!((s.normal[1] - s.angle_rad.sin()).abs() < 1e-11);
        }

        assert!(max_p_rel < 5e-3, "max_p_rel={max_p_rel}");
        assert!(max_q_rel < 2e-2, "max_q_rel={max_q_rel}");
        assert!(max_tau_rel < 2e-2, "max_tau_rel={max_tau_rel}");

        // Stagnation peaks match analytic maximums.
        let p_peak = profile.peak_pressure().unwrap();
        let q_peak = profile.peak_heat_flux().unwrap();
        assert!((p_peak - (p_base + dp_stag)).abs() / (p_base + dp_stag) < 5e-3);
        assert!((q_peak - q_stag_exact).abs() / q_stag_exact < 2e-2);

        // Integrated heat load over [-pi/2, pi/2]:
        // integral_{-pi/2}^{pi/2} q_stag * (0.5 + 0.5 cos(theta)) R dtheta = q_stag * R * (pi/2 + 1).
        let q_int_exact = q_stag_exact * cyl.radius * (0.5 * PI + 1.0);
        let q_int = profile.integrated_heat_load();
        assert!(
            (q_int - q_int_exact).abs() / q_int_exact < 2e-2,
            "q_int={q_int} vs exact={q_int_exact}"
        );

        // CSV output contains header + all sample rows.
        let csv = profile.to_csv();
        assert_eq!(csv.lines().count(), angles.len() + 1);
        assert!(csv.starts_with("angle_deg,arc_length,x,y,z,nx,ny,nz,p,t_sample,t_wall,q_in,tau_w"));
    }

    #[test]
    fn sphere_analytical_meridional_pressure_and_heat_flux_profile() {
        let gas = IdealGas::air();
        let mu = 2.0e-5;
        let visc = Viscosity::Constant(mu);
        let pr = Prandtl(0.72);
        let k_exact = thermal_conductivity_pr(mu, gas.gamma, gas.r_gas, pr);

        let sphere = Sphere { center: [0.0, 0.0, 0.0], radius: 0.30 };
        let t_wall = 350.0;
        let p_base = 80_000.0;
        let dp_stag = 30_000.0;
        let grad_t = 400.0; // K/m uniform radial gradient -> q_exact = k_exact * grad_t
        let q_exact = k_exact * grad_t;

        let cfg = UniformMeshConfig {
            nx: 48,
            ny: 48,
            nz: 48,
            ng: 2,
            bounds_lo: [-0.6, -0.6, -0.6],
            bounds_hi: [0.6, 0.6, 0.6],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let (mesh, mut state, mut mask) = build_mesh_and_fields(cfg);
        let dx = mesh.spacing(0, 0);

        for c in 0..mesh.n_cells_total() {
            let cc = mesh.cell_centroid(c);
            let phi = sphere.signed_distance(cc);
            if phi < 0.0 {
                mask.solid[c] = true;
                state.u[c] = gas.prim_to_cons(&PrimVar::new(50.0, 0.0, 0.0, 0.0, 1e7, 8000.0));
            } else {
                let r = (cc[0] * cc[0] + cc[1] * cc[1] + cc[2] * cc[2]).sqrt();
                let cos_th = -cc[0] / r;
                let p = p_base + dp_stag * cos_th;
                let t = t_wall + grad_t * phi;
                let rho = p / (gas.r_gas * t);
                state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, t));
            }
        }

        let ctx = SurfaceSamplerContext {
            mesh: &mesh,
            state: &state,
            mask: &mask,
            gas: &gas,
            visc,
            pr,
            sample_offset: 1.5 * dx,
        };

        // Test both the xy meridian and a tilted 3D meridian (45 deg between +y and +z).
        let planes = [
            AzimuthalPlane::stagnation_xy([0.0, 0.0, 0.0]),
            AzimuthalPlane::new([0.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 1.0]).unwrap(),
        ];
        let angles = uniform_angles_rad(0.0, FRAC_PI_2, 19);

        for plane in &planes {
            let profile = extract_azimuthal_profile(&ctx, &sphere, plane, &angles, 1.0, t_wall);
            assert_eq!(profile.len(), angles.len());
            for s in &profile.samples {
                let p_exact = p_base + dp_stag * s.angle_rad.cos();
                let p_rel = (s.pressure - p_exact).abs() / p_exact;
                let q_rel = (s.heat_flux - q_exact).abs() / q_exact;
                assert!(p_rel < 1e-2, "sphere p_rel={p_rel} at theta={}", s.angle_rad.to_degrees());
                assert!(q_rel < 3e-2, "sphere q_rel={q_rel} at theta={}", s.angle_rad.to_degrees());
                assert!(s.shear_stress.abs() < 1e-12);
            }
        }

        // Also test spatially varying wall temperature via extract_surface_profile_with_wall_temp
        // on a SphereBody (verifying its CurvedBodySdf impl as well).
        let sphere_body = SphereBody::fixed([0.0, 0.0, 0.0], 0.30);
        let pts: Vec<Vec3> = angles
            .iter()
            .map(|&th| [-0.30 * th.cos(), 0.30 * th.sin(), 0.0])
            .collect();
        let var_profile = extract_surface_profile_with_wall_temp(
            &ctx,
            &sphere_body,
            &pts,
            |pos, _| 300.0 + 50.0 * (pos[0] / 0.30 + 1.0),
        );
        assert_eq!(var_profile.len(), pts.len());
        for s in &var_profile.samples {
            let expected_tw = 300.0 + 50.0 * (s.position[0] / 0.30 + 1.0);
            assert!((s.t_wall - expected_tw).abs() < 1e-10);
            let expected_q = k_exact * (s.temperature - expected_tw) / ctx.sample_offset;
            assert!((s.heat_flux - expected_q).abs() < 1e-10);
        }
    }

    #[test]
    fn cylinder_single_angle_probe_matches_azimuthal_profile_and_rejects_invalid() {
        let gas = IdealGas::air();
        let mu = 1.8e-5;
        let visc = Viscosity::Constant(mu);
        let pr = Prandtl(0.72);
        let k_exact = thermal_conductivity_pr(mu, gas.gamma, gas.r_gas, pr);

        let cyl = Cylinder { center_xy: [0.05, -0.04], radius: 0.20 };
        let t_wall = 294.44;
        let p_base = 35_000.0;
        let dp_stag = 15_000.0;
        let q_stag = 400.0;

        let cfg = UniformMeshConfig {
            nx: 80,
            ny: 80,
            nz: 1,
            ng: 2,
            bounds_lo: [-0.55, -0.64, -0.05],
            bounds_hi: [0.65, 0.56, 0.05],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let (mesh, mut state, mut mask) = build_mesh_and_fields(cfg);
        let dx = mesh.spacing(0, 0);

        for c in 0..mesh.n_cells_total() {
            let cc = mesh.cell_centroid(c);
            let phi = cyl.signed_distance(cc);
            if phi < 0.0 {
                mask.solid[c] = true;
                state.u[c] = gas.prim_to_cons(&PrimVar::new(10.0, 0.0, 0.0, 0.0, 1e7, 9000.0));
            } else {
                let rx = cc[0] - cyl.center_xy[0];
                let ry = cc[1] - cyl.center_xy[1];
                let r = (rx * rx + ry * ry).sqrt();
                let cos_th = -rx / r;
                let p = p_base + dp_stag * cos_th.max(0.0);
                let q_local = q_stag * (0.5 + 0.5 * cos_th);
                let t = t_wall + (q_local / k_exact) * phi;
                let rho = p / (gas.r_gas * t);
                state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, t));
            }
        }

        let ctx = SurfaceSamplerContext {
            mesh: &mesh,
            state: &state,
            mask: &mask,
            gas: &gas,
            visc,
            pr,
            sample_offset: 1.5 * dx,
        };

        let plane = AzimuthalPlane::stagnation_xy([cyl.center_xy[0], cyl.center_xy[1], 0.0]);
        let angles_deg = [-90.0_f64, -45.0, -15.0, 0.0, 15.0, 45.0, 90.0];
        let angles_rad: Vec<f64> = angles_deg.iter().map(|d| d.to_radians()).collect();
        let profile = extract_azimuthal_profile(&ctx, &cyl, &plane, &angles_rad, 1.0, t_wall);
        assert_eq!(profile.len(), angles_rad.len());

        for (s_ray, &th) in profile.samples.iter().zip(&angles_rad) {
            let s_direct = sample_cylinder_surface_at_angle(&ctx, &cyl, 0.0, th, t_wall)
                .expect("direct cylinder angle sample");
            assert!((s_direct.pressure - s_ray.pressure).abs() / s_ray.pressure < 1e-10);
            assert!((s_direct.heat_flux - s_ray.heat_flux).abs() / s_ray.heat_flux.abs().max(1.0) < 1e-10);
            assert!((s_direct.temperature - s_ray.temperature).abs() / s_ray.temperature < 1e-10);
            assert!((s_direct.angle_rad - th).abs() < 1e-15);
            assert!((s_direct.arc_length - cyl.radius * th).abs() < 1e-15);
            for d in 0..3 {
                assert!((s_direct.position[d] - s_ray.position[d]).abs() < 1e-11);
                assert!((s_direct.normal[d] - s_ray.normal[d]).abs() < 1e-11);
            }
        }

        // Symmetry check at +/-45 deg for symmetric analytical field.
        let s_pos = sample_cylinder_surface_at_angle(&ctx, &cyl, 0.0, 45.0_f64.to_radians(), t_wall)
            .unwrap();
        let s_neg = sample_cylinder_surface_at_angle(&ctx, &cyl, 0.0, -45.0_f64.to_radians(), t_wall)
            .unwrap();
        assert!((s_pos.pressure - s_neg.pressure).abs() / s_pos.pressure < 1e-12);
        assert!((s_pos.heat_flux - s_neg.heat_flux).abs() / s_pos.heat_flux < 1e-12);

        // Invalid inputs return None.
        let bad_cyl = Cylinder { center_xy: [0.0, 0.0], radius: 0.0 };
        assert!(sample_cylinder_surface_at_angle(&ctx, &bad_cyl, 0.0, 0.0, t_wall).is_none());
        let nan_cyl = Cylinder { center_xy: [0.0, 0.0], radius: f64::NAN };
        assert!(sample_cylinder_surface_at_angle(&ctx, &nan_cyl, 0.0, 0.0, t_wall).is_none());
        assert!(sample_cylinder_surface_at_angle(&ctx, &cyl, f64::NAN, 0.0, t_wall).is_none());
        assert!(sample_cylinder_surface_at_angle(&ctx, &cyl, 0.0, f64::INFINITY, t_wall).is_none());
        assert!(sample_cylinder_surface_at_angle(&ctx, &cyl, 0.0, 0.0, -10.0).is_none());
        assert!(sample_cylinder_surface_at_angle(&ctx, &cyl, 10.0, 0.0, t_wall).is_none());
    }

    #[test]
    fn collect_cylinder_staircase_faces_computes_flux_and_filters_by_angle() {
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(1.8e-5);
        let pr = Prandtl(0.71);
        let cfg = UniformMeshConfig {
            nx: 12,
            ny: 12,
            nz: 1,
            ng: 1,
            bounds_lo: [-1.2, -1.2, -0.5],
            bounds_hi: [1.2, 1.2, 0.5],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let (mesh, mut state, mut mask) = build_mesh_and_fields(cfg);
        let center = [0.0, 0.0];
        let radius = 0.45;
        let t_fluid = 600.0;
        let t_solid = 300.0;
        let p = 1e5;
        let u_fluid = gas.prim_to_cons(&PrimVar::new(
            p / (gas.r_gas * t_fluid),
            0.0,
            0.0,
            0.0,
            p,
            t_fluid,
        ));
        let u_solid = gas.prim_to_cons(&PrimVar::new(
            p / (gas.r_gas * t_solid),
            0.0,
            0.0,
            0.0,
            p,
            t_solid,
        ));

        for c in 0..mesh.n_cells_total() {
            let x = mesh.cell_centroid(c);
            let r = (x[0] * x[0] + x[1] * x[1]).sqrt();
            if r <= radius {
                mask.solid[c] = true;
                state.u[c] = u_solid;
            } else {
                state.u[c] = u_fluid;
            }
        }

        let max_theta_deg = 80.0;
        let samples = collect_cylinder_staircase_faces(
            &mesh,
            &state,
            &mask,
            &gas,
            visc,
            pr,
            center,
            max_theta_deg,
        );
        assert!(!samples.is_empty(), "expected forebody staircase faces");
        // Sorted by theta_deg and filtered by |theta_deg| <= max_theta_deg.
        for w in samples.windows(2) {
            assert!(w[0].theta_deg <= w[1].theta_deg);
        }
        let k_expected = thermal_conductivity_pr(1.8e-5, gas.gamma, gas.r_gas, pr);
        let dx = 2.4 / 12.0;
        let q_expected = k_expected * (t_fluid - t_solid) / dx;
        for s in &samples {
            assert!(s.theta_deg.abs() <= max_theta_deg);
            assert!(s.face_dim == 0 || s.face_dim == 1);
            assert!((s.area_m2 - dx * 1.0).abs() < 1e-12);
            assert!((s.t_fluid_k - t_fluid).abs() < 1e-9);
            assert!((s.t_solid_k - t_solid).abs() < 1e-9);
            assert!(
                (s.q_face_wm2 - q_expected).abs() / q_expected < 1e-12,
                "q_face={} vs q_expected={}",
                s.q_face_wm2,
                q_expected
            );
        }
    }
}
