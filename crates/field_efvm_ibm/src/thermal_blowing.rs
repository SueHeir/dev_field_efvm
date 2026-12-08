//! Generalized field-valued thermal wall and conservative surface-blowing
//! immersed-boundary (IBM) module for arbitrary 2-D, axisymmetric, and 3-D
//! surface-mesh patches.
//!
//! This module extends `field_efvm_ibm`'s sharp-interface ghost-cell IBM with:
//!
//! 1. **Multi-patch surface thermal and blowing state**
//!    ([`SurfaceThermalBlowingField`], [`SurfaceBlowingPatch`]):
//!    represents spatially varying wall temperature `T_w(x)`, outward surface
//!    blowing mass flux `mdot_w(x)` \[kg/(m²·s)\], and optional injected-gas
//!    specific static enthalpy `h_g(x)` \[J/kg\] over arbitrary 2-D polylines,
//!    axisymmetric profiles, point clouds, [`IbmMarkers`], or triangulated
//!    3-D surface meshes, sampled via allocation-free inverse-distance
//!    weighting (IDW).
//! 2. **Unified thermal-wall treatment** ([`FieldValuedBlowingIbmPluginFor`],
//!    [`FieldValuedBlowingIbmPlugin`]):
//!    reuses [`GhostCellIbmPluginFor`], [`SolidWallThermal::Field`], and
//!    [`SolidWallThermal::RadiativeEquilibrium`] without duplicating ghost-cell
//!    mirroring logic on any [`StructuredMesh`] (including `UniformMesh` and
//!    `AxisymmetricMesh`). When [`SolidWallThermal::Field`] is active, patch
//!    wall temperatures are synchronized onto per-cell ghost entries every
//!    substep before mirroring; when [`SolidWallThermal::RadiativeEquilibrium`]
//!    is active, both ghost-cell mirroring and blowing-gas wall temperature
//!    solve the local convective–radiative surface energy balance
//!    `q_conv = ε σ (T_w⁴ − T_amb⁴)`.
//! 3. **Conservative Gauss-projected blowing injection**
//!    ([`BlowingSurfaceCells`], [`build_blowing_surface_cells`]):
//!    identifies the first layer of fluid cells adjacent to immersed solid
//!    surfaces over any [`FvMesh`] (2-D, axisymmetric, or 3-D), projects
//!    staircase face areas onto the smooth outward normal
//!    (`A_gauss = Σ max(0, n_face · n_surf) A_face`), and injects mass, normal
//!    momentum, and total enthalpy into `CfdState::rhs` during
//!    [`MeshScheduleSet::PostFlux`] with zero heap allocations in the hot loop.
//! 4. **Mesh- and MPI-general global mass/energy balance diagnostic**
//!    ([`compute_cfd_mass_balance`], [`CfdMassBalance`]):
//!    integrates fluid mass, fluid total energy, domain-boundary inflow/outflow
//!    fluxes via [`FvMesh::for_each_face`], and exact blowing mass/energy
//!    injection rates across all MPI ranks with configurable symmetry factor.

use crate::{
    CurvedBodySdf, GhostCellIbmPluginFor, GhostTemperatureMirror, IbmGhostCells, IbmMarker,
    IbmMarkers, SolidWallVelocity,
};
use field_efvm_eos::{
    solve_radiative_equilibrium_temperature, thermal_conductivity_cp, Eos, EosResource, Prandtl,
    TransportModel, Viscosity,
};
use field_efvm_state::{CfdState, SolidMask, SolidWallThermal};
use field_core::{FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh, UniformMesh, Vec3};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::{Res, ResMut};

const MAX_IDW_NEIGHBORS: usize = 4;

// ─── Surface-mesh patch thermal & blowing field ──────────────────────────────

/// Local wall thermal and surface-blowing state at a point on an immersed
/// surface patch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceThermalBlowingState {
    /// Local wall temperature `T_w` \[K\] (strictly positive).
    pub t_wall_k: f64,
    /// Local outward blowing mass flux `mdot_w` \[kg/(m²·s)\] (`>= 0`).
    pub mdot_blow_kgm2s: f64,
    /// Optional prescribed injected-gas specific static enthalpy `h_g` \[J/kg\].
    ///
    /// When `None`, the blowing source computes `h_g = eos.enthalpy(T_w)` from
    /// the active fluid [`Eos`] (and always adds kinetic energy `0.5 * v_blow²`).
    pub h_blow_jkg: Option<f64>,
}

impl SurfaceThermalBlowingState {
    /// Construct a thermal-only (zero-blowing) surface state at `t_wall_k` \[K\].
    #[inline]
    pub const fn isothermal(t_wall_k: f64) -> Self {
        Self {
            t_wall_k,
            mdot_blow_kgm2s: 0.0,
            h_blow_jkg: None,
        }
    }

    /// Construct a blowing surface state using the fluid EOS enthalpy at `t_wall_k`.
    #[inline]
    pub const fn blowing(t_wall_k: f64, mdot_blow_kgm2s: f64) -> Self {
        Self {
            t_wall_k,
            mdot_blow_kgm2s,
            h_blow_jkg: None,
        }
    }

    /// Construct a blowing surface state with an explicit injected-gas static
    /// enthalpy `h_blow_jkg` \[J/kg\].
    #[inline]
    pub const fn blowing_with_enthalpy(
        t_wall_k: f64,
        mdot_blow_kgm2s: f64,
        h_blow_jkg: f64,
    ) -> Self {
        Self {
            t_wall_k,
            mdot_blow_kgm2s,
            h_blow_jkg: Some(h_blow_jkg),
        }
    }
}

/// One discrete node (vertex, triangle centroid, or surface marker) on an
/// arbitrary 3-D immersed surface-mesh patch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfacePatchNode {
    /// 3-D surface position \[m\].
    pub position: Vec3,
    /// Outward unit normal (solid → fluid), or `[0.0; 3]` if unspecified.
    pub normal: Vec3,
    /// Surface area associated with this node \[m²\].
    pub area: f64,
    /// Local wall thermal and blowing state.
    pub state: SurfaceThermalBlowingState,
}

impl SurfacePatchNode {
    /// Construct a surface patch node.
    #[inline]
    pub const fn new(
        position: Vec3,
        normal: Vec3,
        area: f64,
        state: SurfaceThermalBlowingState,
    ) -> Self {
        Self {
            position,
            normal,
            area,
            state,
        }
    }
}

/// One surface-mesh patch carrying spatially varying wall temperature and
/// blowing state over an arbitrary 3-D point cloud, [`IbmMarkers`] set, or
/// triangulated surface mesh.
#[derive(Debug, Clone)]
pub struct SurfaceBlowingPatch {
    /// User-assigned patch identifier (matches `IbmMarker::body_id` and
    /// [`BlowingCellInfo::patch_id`]).
    pub patch_id: u32,
    /// Discrete surface nodes belonging to this patch.
    pub nodes: Vec<SurfacePatchNode>,
    /// Per-patch area scale factor (default `1.0`), multiplied with
    /// [`SurfaceThermalBlowingField::blow_area_scale`] so injected mass rate
    /// matches an exact target surface area.
    pub area_scale: f64,
    /// Whether blowing source injection is enabled on this patch (default `true`).
    /// Setting `false` allows a patch to participate in wall-temperature
    /// mirroring without injecting mass.
    pub blowing_enabled: bool,
    /// Number of nearest nodes (`1..=4`) used for inverse-distance weighted
    /// interpolation (default `4`; `1` selects nearest-node lookup).
    pub idw_neighbors: usize,
    /// Inverse-distance weighting exponent `p > 0` (default `2.0`).
    pub idw_power: f64,
}

impl SurfaceBlowingPatch {
    /// Create a spatially uniform patch with constant wall temperature and
    /// blowing flux.
    pub fn uniform(patch_id: u32, t_wall_k: f64, mdot_blow_kgm2s: f64) -> Self {
        assert!(
            t_wall_k > 0.0 && t_wall_k.is_finite(),
            "SurfaceBlowingPatch::uniform t_wall_k must be positive and finite, got {t_wall_k}"
        );
        assert!(
            mdot_blow_kgm2s >= 0.0 && mdot_blow_kgm2s.is_finite(),
            "SurfaceBlowingPatch::uniform mdot_blow_kgm2s must be non-negative and finite, got {mdot_blow_kgm2s}"
        );
        Self {
            patch_id,
            nodes: vec![SurfacePatchNode::new(
                [0.0; 3],
                [0.0; 3],
                0.0,
                SurfaceThermalBlowingState::blowing(t_wall_k, mdot_blow_kgm2s),
            )],
            area_scale: 1.0,
            blowing_enabled: true,
            idw_neighbors: 1,
            idw_power: 2.0,
        }
    }

    /// Create a patch from an explicit list of [`SurfacePatchNode`]s.
    pub fn from_nodes(patch_id: u32, nodes: Vec<SurfacePatchNode>) -> Self {
        Self {
            patch_id,
            nodes,
            area_scale: 1.0,
            blowing_enabled: true,
            idw_neighbors: MAX_IDW_NEIGHBORS,
            idw_power: 2.0,
        }
    }

    /// Build a patch from [`IbmMarkers`] whose `body_id == patch_id`.
    pub fn from_markers(
        patch_id: u32,
        markers: &IbmMarkers,
        mut eval: impl FnMut(usize, &IbmMarker) -> SurfaceThermalBlowingState,
    ) -> Self {
        let nodes = markers
            .markers
            .iter()
            .enumerate()
            .filter(|(_, m)| m.body_id == patch_id)
            .map(|(idx, m)| SurfacePatchNode::new(m.position, m.normal, m.area, eval(idx, m)))
            .collect();
        Self::from_nodes(patch_id, nodes)
    }

    /// Build a patch from all [`IbmMarkers`] regardless of `body_id`.
    pub fn from_all_markers(
        patch_id: u32,
        markers: &IbmMarkers,
        mut eval: impl FnMut(usize, &IbmMarker) -> SurfaceThermalBlowingState,
    ) -> Self {
        let nodes = markers
            .markers
            .iter()
            .enumerate()
            .map(|(idx, m)| SurfacePatchNode::new(m.position, m.normal, m.area, eval(idx, m)))
            .collect();
        Self::from_nodes(patch_id, nodes)
    }

    /// Build a patch from an arbitrary 3-D triangulated surface mesh
    /// `(vertices, triangles)`.
    ///
    /// Each non-degenerate triangle produces one [`SurfacePatchNode`] at its
    /// centroid with unit outward normal `(v1 - v0) × (v2 - v0)` and area
    /// `0.5 * |(v1 - v0) × (v2 - v0)|`. `eval` receives
    /// `(tri_idx, centroid, unit_normal, area)`.
    pub fn from_triangle_mesh(
        patch_id: u32,
        vertices: &[Vec3],
        triangles: &[[usize; 3]],
        mut eval: impl FnMut(usize, Vec3, Vec3, f64) -> SurfaceThermalBlowingState,
    ) -> Self {
        let mut nodes = Vec::with_capacity(triangles.len());
        for (tri_idx, &[i0, i1, i2]) in triangles.iter().enumerate() {
            let v0 = vertices[i0];
            let v1 = vertices[i1];
            let v2 = vertices[i2];
            let e1 = [v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2]];
            let e2 = [v2[0] - v0[0], v2[1] - v0[1], v2[2] - v0[2]];
            let cross = [
                e1[1] * e2[2] - e1[2] * e2[1],
                e1[2] * e2[0] - e1[0] * e2[2],
                e1[0] * e2[1] - e1[1] * e2[0],
            ];
            let cross_norm =
                (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
            let area = 0.5 * cross_norm;
            if area <= 1e-18 || !area.is_finite() {
                continue;
            }
            let normal = [
                cross[0] / cross_norm,
                cross[1] / cross_norm,
                cross[2] / cross_norm,
            ];
            let centroid = [
                (v0[0] + v1[0] + v2[0]) / 3.0,
                (v0[1] + v1[1] + v2[1]) / 3.0,
                (v0[2] + v1[2] + v2[2]) / 3.0,
            ];
            let state = eval(tri_idx, centroid, normal, area);
            nodes.push(SurfacePatchNode::new(centroid, normal, area, state));
        }
        Self::from_nodes(patch_id, nodes)
    }

    /// Build a patch from a 2-D `(x, y)` polyline extruded over `depth_z` \[m\]
    /// centered at `z_mid` \[m\].
    ///
    /// Each non-degenerate segment `(v_i, v_{i+1})` produces one
    /// [`SurfacePatchNode`] at its midpoint with area `length * depth_z` and
    /// right-hand unit normal `(dy, -dx, 0) / length` (pointing outward when
    /// vertices are ordered counter-clockwise around the solid, or negated if
    /// clockwise). `eval` receives `(seg_idx, midpoint, unit_normal, area)`.
    pub fn from_polyline_2d(
        patch_id: u32,
        vertices_xy: &[[f64; 2]],
        z_mid: f64,
        depth_z: f64,
        mut eval: impl FnMut(usize, Vec3, Vec3, f64) -> SurfaceThermalBlowingState,
    ) -> Self {
        assert!(
            depth_z > 0.0 && depth_z.is_finite(),
            "SurfaceBlowingPatch::from_polyline_2d depth_z must be positive and finite, got {depth_z}"
        );
        let mut nodes = Vec::with_capacity(vertices_xy.len().saturating_sub(1));
        for (seg_idx, seg) in vertices_xy.windows(2).enumerate() {
            let [x0, y0] = seg[0];
            let [x1, y1] = seg[1];
            let dx = x1 - x0;
            let dy = y1 - y0;
            let len = (dx * dx + dy * dy).sqrt();
            if len <= 1e-15 || !len.is_finite() {
                continue;
            }
            let area = len * depth_z;
            let normal = [dy / len, -dx / len, 0.0];
            let mid = [0.5 * (x0 + x1), 0.5 * (y0 + y1), z_mid];
            let state = eval(seg_idx, mid, normal, area);
            nodes.push(SurfacePatchNode::new(mid, normal, area, state));
        }
        Self::from_nodes(patch_id, nodes)
    }

    /// Build a patch from an axisymmetric `(z, r)` profile polyline (`r >= 0`),
    /// revolved by `2π` about the `r = 0` symmetry axis (`z` along axis 0,
    /// `r` along axis 1).
    ///
    /// Each non-degenerate segment `(v_i, v_{i+1})` produces one
    /// [`SurfacePatchNode`] at its midpoint `[z_mid, r_mid, z_plane]` with
    /// revolved frustum area `2π * r_mid * length` and right-hand unit normal
    /// `(dr, -dz, 0) / length`. `eval` receives
    /// `(seg_idx, midpoint, unit_normal, area)`.
    pub fn from_axisym_polyline(
        patch_id: u32,
        vertices_zr: &[[f64; 2]],
        z_plane: f64,
        mut eval: impl FnMut(usize, Vec3, Vec3, f64) -> SurfaceThermalBlowingState,
    ) -> Self {
        let mut nodes = Vec::with_capacity(vertices_zr.len().saturating_sub(1));
        for (seg_idx, seg) in vertices_zr.windows(2).enumerate() {
            let [z0, r0] = seg[0];
            let [z1, r1] = seg[1];
            let dz = z1 - z0;
            let dr = r1 - r0;
            let len = (dz * dz + dr * dr).sqrt();
            let r_mid = 0.5 * (r0 + r1);
            if len <= 1e-15 || !len.is_finite() || r_mid < 0.0 || !r_mid.is_finite() {
                continue;
            }
            let area = 2.0 * std::f64::consts::PI * r_mid * len;
            let normal = [dr / len, -dz / len, 0.0];
            let mid = [0.5 * (z0 + z1), r_mid, z_plane];
            let state = eval(seg_idx, mid, normal, area);
            nodes.push(SurfacePatchNode::new(mid, normal, area, state));
        }
        Self::from_nodes(patch_id, nodes)
    }

    /// Set the per-patch area scale factor (must be finite and `>= 0`).
    pub fn with_area_scale(mut self, area_scale: f64) -> Self {
        assert!(
            area_scale >= 0.0 && area_scale.is_finite(),
            "SurfaceBlowingPatch area_scale must be non-negative and finite, got {area_scale}"
        );
        self.area_scale = area_scale;
        self
    }

    /// Enable or disable blowing mass injection on this patch.
    pub fn with_blowing_enabled(mut self, enabled: bool) -> Self {
        self.blowing_enabled = enabled;
        self
    }

    /// Configure inverse-distance weighted interpolation (`k` clamped to `1..=4`,
    /// `power > 0`).
    pub fn with_idw(mut self, k_neighbors: usize, power: f64) -> Self {
        assert!(
            power > 0.0 && power.is_finite(),
            "SurfaceBlowingPatch idw_power must be positive and finite, got {power}"
        );
        self.idw_neighbors = k_neighbors.clamp(1, MAX_IDW_NEIGHBORS);
        self.idw_power = power;
        self
    }

    /// Sum of node areas on this patch \[m²\].
    pub fn total_area(&self) -> f64 {
        self.nodes.iter().map(|n| n.area).sum()
    }

    /// Squared Euclidean distance from `point` to the nearest node on this patch.
    #[inline]
    pub fn nearest_dist_sq(&self, point: Vec3) -> Option<f64> {
        let mut best = f64::INFINITY;
        for n in &self.nodes {
            let d2 = dist_sq(point, n.position);
            if d2 < best {
                best = d2;
            }
        }
        if best.is_finite() {
            Some(best)
        } else {
            None
        }
    }

    /// Sample the local [`SurfaceThermalBlowingState`] at 3-D point `point`
    /// using allocation-free IDW over the nearest `idw_neighbors` nodes.
    ///
    /// Returns `None` if the patch has no nodes.
    #[inline]
    pub fn sample(&self, point: Vec3) -> Option<SurfaceThermalBlowingState> {
        let n_nodes = self.nodes.len();
        if n_nodes == 0 {
            return None;
        }
        if n_nodes == 1 {
            let mut s = self.nodes[0].state;
            s.mdot_blow_kgm2s = s.mdot_blow_kgm2s.max(0.0);
            return Some(s);
        }

        let k = self.idw_neighbors.clamp(1, MAX_IDW_NEIGHBORS).min(n_nodes);
        let mut best_d2 = [f64::INFINITY; MAX_IDW_NEIGHBORS];
        let mut best_idx = [0usize; MAX_IDW_NEIGHBORS];

        for (idx, node) in self.nodes.iter().enumerate() {
            let d2 = dist_sq(point, node.position);
            if d2 <= 1e-24 {
                let mut s = node.state;
                s.mdot_blow_kgm2s = s.mdot_blow_kgm2s.max(0.0);
                return Some(s);
            }
            if d2 < best_d2[k - 1] {
                let mut pos = k - 1;
                while pos > 0 && d2 < best_d2[pos - 1] {
                    best_d2[pos] = best_d2[pos - 1];
                    best_idx[pos] = best_idx[pos - 1];
                    pos -= 1;
                }
                best_d2[pos] = d2;
                best_idx[pos] = idx;
            }
        }

        if k == 1 {
            let mut s = self.nodes[best_idx[0]].state;
            s.mdot_blow_kgm2s = s.mdot_blow_kgm2s.max(0.0);
            return Some(s);
        }

        let half_p = 0.5 * self.idw_power;
        let mut w_sum = 0.0_f64;
        let mut tw_sum = 0.0_f64;
        let mut mdot_sum = 0.0_f64;
        let mut h_sum = 0.0_f64;
        let mut h_w_sum = 0.0_f64;
        let mut all_have_h = true;

        for m in 0..k {
            let d2 = best_d2[m];
            if !d2.is_finite() {
                continue;
            }
            let w = if (self.idw_power - 2.0).abs() < 1e-12 {
                1.0 / d2
            } else {
                d2.powf(-half_p)
            };
            let st = self.nodes[best_idx[m]].state;
            w_sum += w;
            tw_sum += w * st.t_wall_k;
            mdot_sum += w * st.mdot_blow_kgm2s.max(0.0);
            match st.h_blow_jkg {
                Some(h) => {
                    h_sum += w * h;
                    h_w_sum += w;
                }
                None => all_have_h = false,
            }
        }

        if w_sum <= 0.0 || !w_sum.is_finite() {
            let mut s = self.nodes[best_idx[0]].state;
            s.mdot_blow_kgm2s = s.mdot_blow_kgm2s.max(0.0);
            return Some(s);
        }

        let inv_w = 1.0 / w_sum;
        let h_blow_jkg = if all_have_h && h_w_sum > 0.0 {
            Some(h_sum / h_w_sum)
        } else {
            None
        };
        Some(SurfaceThermalBlowingState {
            t_wall_k: tw_sum * inv_w,
            mdot_blow_kgm2s: (mdot_sum * inv_w).max(0.0),
            h_blow_jkg,
        })
    }
}

/// GRASS resource holding spatially varying wall temperature and surface
/// blowing distributions across arbitrary 3-D surface-mesh patches.
#[derive(Debug, Clone)]
pub struct SurfaceThermalBlowingField {
    /// Surface-mesh patches carrying `(T_w, mdot_blow, h_blow)`.
    pub patches: Vec<SurfaceBlowingPatch>,
    /// Global area scale factor (default `1.0`) multiplied with each patch's
    /// `area_scale`.
    pub blow_area_scale: f64,
    /// Master switch for conservative blowing source injection.
    pub blowing_enabled: bool,
    /// Fallback wall temperature \[K\] used if a query point has no matching patch.
    pub fallback_t_wall_k: f64,
    /// Minimum temperature floor \[K\] applied when computing blowing gas density
    /// and sound speed (default `50.0` K).
    pub min_blowing_temp_k: f64,
    /// Maximum blowing Mach number clamp `v_blow <= max_blowing_mach * a_w`
    /// (default `0.25`).
    pub max_blowing_mach: f64,
}

impl SurfaceThermalBlowingField {
    /// Create a spatially uniform cold-wall, zero-blowing field on patch `0`.
    pub fn uniform_cold(t_wall_k: f64) -> Self {
        assert!(
            t_wall_k > 0.0 && t_wall_k.is_finite(),
            "SurfaceThermalBlowingField::uniform_cold t_wall_k must be positive and finite, got {t_wall_k}"
        );
        Self {
            patches: vec![SurfaceBlowingPatch::uniform(0, t_wall_k, 0.0)],
            blow_area_scale: 1.0,
            blowing_enabled: false,
            fallback_t_wall_k: t_wall_k,
            min_blowing_temp_k: 50.0,
            max_blowing_mach: 0.25,
        }
    }

    /// Create a spatially uniform thermal and blowing field on patch `0`.
    pub fn uniform(t_wall_k: f64, mdot_blow_kgm2s: f64) -> Self {
        assert!(
            t_wall_k > 0.0 && t_wall_k.is_finite(),
            "SurfaceThermalBlowingField::uniform t_wall_k must be positive and finite, got {t_wall_k}"
        );
        assert!(
            mdot_blow_kgm2s >= 0.0 && mdot_blow_kgm2s.is_finite(),
            "SurfaceThermalBlowingField::uniform mdot_blow_kgm2s must be non-negative and finite, got {mdot_blow_kgm2s}"
        );
        Self {
            patches: vec![SurfaceBlowingPatch::uniform(0, t_wall_k, mdot_blow_kgm2s)],
            blow_area_scale: 1.0,
            blowing_enabled: mdot_blow_kgm2s > 0.0,
            fallback_t_wall_k: t_wall_k,
            min_blowing_temp_k: 50.0,
            max_blowing_mach: 0.25,
        }
    }

    /// Create a multi-patch field from explicit [`SurfaceBlowingPatch`]es.
    ///
    /// `blowing_enabled` defaults to `true`.
    pub fn from_patches(patches: Vec<SurfaceBlowingPatch>, fallback_t_wall_k: f64) -> Self {
        assert!(
            fallback_t_wall_k > 0.0 && fallback_t_wall_k.is_finite(),
            "SurfaceThermalBlowingField fallback_t_wall_k must be positive and finite, got {fallback_t_wall_k}"
        );
        Self {
            patches,
            blow_area_scale: 1.0,
            blowing_enabled: true,
            fallback_t_wall_k,
            min_blowing_temp_k: 50.0,
            max_blowing_mach: 0.25,
        }
    }

    /// Enable or disable global blowing source injection.
    pub fn with_blowing_enabled(mut self, enabled: bool) -> Self {
        self.blowing_enabled = enabled;
        self
    }

    /// Set the global blowing area scale factor (`>= 0`).
    pub fn with_blow_area_scale(mut self, scale: f64) -> Self {
        assert!(
            scale >= 0.0 && scale.is_finite(),
            "SurfaceThermalBlowingField blow_area_scale must be non-negative and finite, got {scale}"
        );
        self.blow_area_scale = scale;
        self
    }

    /// Set the minimum blowing temperature floor \[K\] (`> 0`).
    pub fn with_min_blowing_temp(mut self, t_min: f64) -> Self {
        assert!(
            t_min > 0.0 && t_min.is_finite(),
            "SurfaceThermalBlowingField min_blowing_temp_k must be positive and finite, got {t_min}"
        );
        self.min_blowing_temp_k = t_min;
        self
    }

    /// Set the maximum blowing Mach number clamp (`> 0`).
    pub fn with_max_blowing_mach(mut self, max_mach: f64) -> Self {
        assert!(
            max_mach > 0.0 && max_mach.is_finite(),
            "SurfaceThermalBlowingField max_blowing_mach must be positive and finite, got {max_mach}"
        );
        self.max_blowing_mach = max_mach;
        self
    }

    /// Look up a patch by `patch_id`.
    #[inline]
    pub fn patch(&self, patch_id: u32) -> Option<&SurfaceBlowingPatch> {
        self.patches.iter().find(|p| p.patch_id == patch_id)
    }

    /// Mutably look up a patch by `patch_id`.
    #[inline]
    pub fn patch_mut(&mut self, patch_id: u32) -> Option<&mut SurfaceBlowingPatch> {
        self.patches.iter_mut().find(|p| p.patch_id == patch_id)
    }

    /// Insert or replace a patch matching `patch.patch_id`.
    pub fn upsert_patch(&mut self, patch: SurfaceBlowingPatch) {
        if let Some(existing) = self.patch_mut(patch.patch_id) {
            *existing = patch;
        } else {
            self.patches.push(patch);
        }
    }

    /// Sample `(state, effective_area_scale)` on `patch_id` at 3-D point `point`.
    ///
    /// If `patch_id` is not present, falls back to the patch whose nearest node
    /// is closest to `point`, or to `fallback_t_wall_k` with zero blowing if no
    /// non-empty patches exist. Zeroes `mdot_blow_kgm2s` whenever either global
    /// `self.blowing_enabled` or the matched patch's `blowing_enabled` is `false`.
    #[inline]
    pub fn sample_patch(
        &self,
        patch_id: u32,
        point: Vec3,
    ) -> (SurfaceThermalBlowingState, f64) {
        let patch_opt = self.patch(patch_id).or_else(|| self.nearest_patch(point));
        let Some(patch) = patch_opt else {
            return (
                SurfaceThermalBlowingState::isothermal(self.fallback_t_wall_k),
                0.0,
            );
        };
        let Some(mut state) = patch.sample(point) else {
            return (
                SurfaceThermalBlowingState::isothermal(self.fallback_t_wall_k),
                0.0,
            );
        };
        if !self.blowing_enabled || !patch.blowing_enabled {
            state.mdot_blow_kgm2s = 0.0;
        }
        (state, self.blow_area_scale * patch.area_scale)
    }

    /// Sample `(t_wall_k, mdot_blow_kgm2s, h_blow_jkg)` at a 3-D point by
    /// selecting the patch with the nearest surface node.
    #[inline]
    pub fn sample_at_point(&self, point: Vec3) -> SurfaceThermalBlowingState {
        let Some(patch) = self.nearest_patch(point) else {
            return SurfaceThermalBlowingState::isothermal(self.fallback_t_wall_k);
        };
        let Some(mut state) = patch.sample(point) else {
            return SurfaceThermalBlowingState::isothermal(self.fallback_t_wall_k);
        };
        if !self.blowing_enabled || !patch.blowing_enabled {
            state.mdot_blow_kgm2s = 0.0;
        }
        state
    }

    #[inline]
    fn nearest_patch(&self, point: Vec3) -> Option<&SurfaceBlowingPatch> {
        if self.patches.len() == 1 {
            return self.patches.first();
        }
        let mut best_patch = None;
        let mut best_d2 = f64::INFINITY;
        for p in &self.patches {
            if let Some(d2) = p.nearest_dist_sq(point) {
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_patch = Some(p);
                }
            }
        }
        best_patch
    }

    /// Project this field's patch wall temperatures onto a
    /// [`SolidWallThermal::Field`] for every active solid ghost cell in `ghosts`.
    ///
    /// For each ghost cell `(idx, info)`, evaluates the patch matching
    /// `info.body_id` (falling back to nearest patch) at the wall surface
    /// midpoint `0.5 * (info.cell_center + info.image_point)`.
    ///
    /// No-op if `thermal` is not [`SolidWallThermal::Field`] (e.g.
    /// [`SolidWallThermal::RadiativeEquilibrium`], `Isothermal`, or `Adiabatic`).
    pub fn sync_solid_wall_thermal(
        &self,
        ghosts: &IbmGhostCells,
        thermal: &mut SolidWallThermal,
    ) {
        let Some(t_field) = thermal.as_field_mut() else {
            return;
        };
        for &(cell_idx, info) in &ghosts.cells {
            if cell_idx >= t_field.len() {
                continue;
            }
            let surf_pt = [
                0.5 * (info.cell_center[0] + info.image_point[0]),
                0.5 * (info.cell_center[1] + info.image_point[1]),
                0.5 * (info.cell_center[2] + info.image_point[2]),
            ];
            let (st, _) = self.sample_patch(info.body_id, surf_pt);
            t_field[cell_idx] = st.t_wall_k;
        }
    }

    /// Build a fresh [`SolidWallThermal::Field`] of length `n_cells_total`
    /// populated from this surface field on all active ghost cells.
    pub fn build_solid_wall_thermal_field(
        &self,
        ghosts: &IbmGhostCells,
        n_cells_total: usize,
    ) -> SolidWallThermal {
        let mut thermal = SolidWallThermal::uniform_field(n_cells_total, self.fallback_t_wall_k);
        self.sync_solid_wall_thermal(ghosts, &mut thermal);
        thermal
    }
}

// ─── Blowing surface cells ───────────────────────────────────────────────────

/// One fluid cell adjacent to an immersed solid surface that receives
/// conservative surface-blowing mass, normal momentum, and energy sources.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BlowingCellInfo {
    /// Mesh cell index of this surface-adjacent fluid cell.
    pub cell: usize,
    /// Projected point on the immersed surface associated with this fluid cell.
    pub surface_point: Vec3,
    /// Outward unit normal (solid → fluid) at the surface.
    pub normal: Vec3,
    /// Gauss-projected smooth surface area
    /// `Σ_{solid nbrs} max(0, n_face · n_surf) * A_face` \[m²\].
    pub gauss_area: f64,
    /// Fluid cell volume from [`FvMesh::cell_volume`] \[m³\].
    pub volume: f64,
    /// Wall-normal distance from cell centroid to the immersed surface \[m\].
    pub wall_distance: f64,
    /// Surface patch identifier matching [`SurfaceBlowingPatch::patch_id`].
    pub patch_id: u32,
}

/// GRASS resource listing all rank-local surface-adjacent fluid cells for
/// conservative blowing injection.
#[derive(Debug, Default, Clone)]
pub struct BlowingSurfaceCells {
    pub cells: Vec<BlowingCellInfo>,
}

impl BlowingSurfaceCells {
    /// Total rank-local Gauss-projected surface area across all blowing cells \[m²\].
    pub fn total_gauss_area(&self) -> f64 {
        self.cells.iter().map(|c| c.gauss_area).sum()
    }

    /// Rank-local Gauss-projected surface area on a specific `patch_id` \[m²\].
    pub fn patch_gauss_area(&self, patch_id: u32) -> f64 {
        self.cells
            .iter()
            .filter(|c| c.patch_id == patch_id)
            .map(|c| c.gauss_area)
            .sum()
    }

    /// Number of rank-local blowing cells.
    #[inline]
    pub fn len(&self) -> usize {
        self.cells.len()
    }

    /// Returns `true` if there are no blowing cells on this rank.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }
}

/// Build the rank-local [`BlowingSurfaceCells`] table for an arbitrary immersed
/// geometry on any [`FvMesh`] (2-D, axisymmetric, or 3-D), returning
/// `(cells, local_gauss_area)`.
///
/// Face areas and cell volumes are read directly from [`FvMesh::for_each_face`]
/// and [`FvMesh::cell_volume`], so stretched Cartesian grids and revolved
/// axisymmetric meshes (`AxisymmetricMesh`, whose face areas and volumes carry
/// the exact `2π r` metric) produce consistent volumetric blowing sources
/// without special-case geometry code.
///
/// Under MPI, `mask.solid` must already be populated (or halo-exchanged) on
/// halo ghost cells so that local fluid cells bordering a solid cell across an
/// MPI subdomain seam are included identically to a single-rank run.
///
/// - `sdf_and_normal(p)` returns `(signed_distance, outward_unit_normal)` at
///   fluid cell centroid `p` (positive signed distance in fluid, normal
///   pointing from solid into fluid).
/// - `patch_classifier(surface_point, outward_normal)` returns `Some(patch_id)`
///   to include the cell on that surface patch, or `None` to exclude it (e.g.
///   for non-blowing supports or adiabatic regions).
pub fn build_blowing_surface_cells<M, F, P>(
    mesh: &M,
    mask: &SolidMask,
    sdf_and_normal: F,
    mut patch_classifier: P,
) -> (BlowingSurfaceCells, f64)
where
    M: FvMesh,
    F: Fn(Vec3) -> (f64, Vec3),
    P: FnMut(Vec3, Vec3) -> Option<u32>,
{
    let n_total = mesh.n_cells_total();
    // Accumulate Gauss-projected solid-wall area per local fluid cell via
    // FvMesh::for_each_face so 2-D, axisymmetric (2π r), stretched, and 3-D
    // meshes all use exact finite-volume face area vectors.
    let mut g_area = vec![0.0_f64; n_total];
    let mut cached_sdf: Vec<Option<(f64, Vec3)>> = vec![None; n_total];

    mesh.for_each_face(&mut |f| {
        if f.patch.is_some() {
            return;
        }
        let owner_solid = mask.solid[f.owner];
        let other_solid = mask.solid[f.other];
        if owner_solid == other_solid {
            return;
        }
        let an = f.area_normal;
        if an[0] == 0.0 && an[1] == 0.0 && an[2] == 0.0 {
            return;
        }

        // Identify the local fluid cell and the face area vector pointing from
        // solid into fluid.
        let (fluid_cell, out_area_vec) = if !owner_solid {
            // `f.owner` is always local; `an` points owner(fluid) -> other(solid).
            (f.owner, [-an[0], -an[1], -an[2]])
        } else if mesh.is_local_cell(f.other) {
            // `f.other` is local fluid; `an` points owner(solid) -> other(fluid).
            (f.other, an)
        } else {
            return;
        };

        let (_, normal) = *cached_sdf[fluid_cell].get_or_insert_with(|| {
            let cc = mesh.cell_centroid(fluid_cell);
            let (phi, raw_n) = sdf_and_normal(cc);
            (phi, normalize_or(raw_n, [1.0, 0.0, 0.0]))
        });

        let dot = out_area_vec[0] * normal[0]
            + out_area_vec[1] * normal[1]
            + out_area_vec[2] * normal[2];
        if dot > 0.0 {
            g_area[fluid_cell] += dot;
        }
    });

    let mut cells = Vec::new();
    let mut local_area = 0.0_f64;

    for c in 0..n_total {
        let ga = g_area[c];
        if ga <= 0.0 {
            continue;
        }
        let Some((phi, normal)) = cached_sdf[c] else {
            continue;
        };
        let cc = mesh.cell_centroid(c);
        let surface_point = [
            cc[0] - phi * normal[0],
            cc[1] - phi * normal[1],
            cc[2] - phi * normal[2],
        ];
        let Some(patch_id) = patch_classifier(surface_point, normal) else {
            continue;
        };
        let volume = mesh.cell_volume(c);
        let h_fallback = if volume > 0.0 && ga > 0.0 {
            0.5 * (volume / ga)
        } else {
            1e-6
        };
        let wall_distance = if phi.is_finite() && phi > 1e-12 * h_fallback {
            phi
        } else {
            h_fallback
        };
        cells.push(BlowingCellInfo {
            cell: c,
            surface_point,
            normal,
            gauss_area: ga,
            volume,
            wall_distance,
            patch_id,
        });
        local_area += ga;
    }

    (BlowingSurfaceCells { cells }, local_area)
}

/// Convenience wrapper around [`build_blowing_surface_cells`] for any geometry
/// implementing [`CurvedBodySdf`].
pub fn build_blowing_surface_cells_from_sdf<M, S, P>(
    mesh: &M,
    mask: &SolidMask,
    body: &S,
    patch_classifier: P,
) -> (BlowingSurfaceCells, f64)
where
    M: FvMesh,
    S: CurvedBodySdf + ?Sized,
    P: FnMut(Vec3, Vec3) -> Option<u32>,
{
    build_blowing_surface_cells(mesh, mask, |p| body.sdf_and_normal(p), patch_classifier)
}

/// Compute the MPI-global area scale factor `target_surface_area / global_gauss_area`
/// so that conservative blowing matches an exact reference surface area.
///
/// Returns `1.0` if `global_gauss_area <= 0.0`.
pub fn compute_blowing_area_scale(
    target_surface_area: f64,
    local_gauss_area: f64,
    comm: &CommResource,
) -> f64 {
    let global_gauss = comm.all_reduce_sum_f64(local_gauss_area);
    if global_gauss > 0.0 && target_surface_area.is_finite() {
        target_surface_area / global_gauss
    } else {
        1.0
    }
}

// ─── Blowing source evaluation & totals ──────────────────────────────────────

/// Integrated blowing source rates across a set of [`BlowingSurfaceCells`].
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct BlowingSourceTotals {
    /// Total mass injection rate \[kg/s\].
    pub mdot_kgs: f64,
    /// Total enthalpy/energy injection rate \[W\].
    pub edot_w: f64,
    /// Total normal momentum injection rate \[N\].
    pub momentum_n: Vec3,
    /// Total effective blowing surface area \[m²\].
    pub total_area_m2: f64,
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn eval_blowing_cell_source(
    bc: &BlowingCellInfo,
    state: &CfdState,
    eos: &dyn Eos,
    field: &SurfaceThermalBlowingField,
    wall_thermal: Option<&SolidWallThermal>,
    transport: Option<TransportModel>,
    visc: Option<Viscosity>,
    pr: Prandtl,
) -> Option<(f64, Vec3, f64, f64)> {
    let (surf_state, area_scale) = field.sample_patch(bc.patch_id, bc.surface_point);
    if surf_state.mdot_blow_kgm2s <= 0.0 || area_scale <= 0.0 {
        return None;
    }

    let prim_c = eos.cons_to_prim(&state.u[bc.cell]);
    let t_w_raw = match wall_thermal {
        Some(SolidWallThermal::RadiativeEquilibrium {
            emissivity,
            t_ambient,
        }) => {
            let kappa = if let Some(tm) = transport {
                Some(tm.kappa(prim_c.t, eos.cp(prim_c.t)))
            } else {
                visc.map(|v| thermal_conductivity_cp(v.mu(prim_c.t), eos.cp(prim_c.t), pr))
            };
            match kappa {
                Some(k) if bc.wall_distance > 0.0 => solve_radiative_equilibrium_temperature(
                    prim_c.t,
                    k,
                    bc.wall_distance,
                    *emissivity,
                    *t_ambient,
                ),
                _ => surf_state.t_wall_k,
            }
        }
        Some(SolidWallThermal::Isothermal(tw)) => *tw,
        _ => surf_state.t_wall_k,
    };
    let t_w = t_w_raw.max(field.min_blowing_temp_k);

    let a_eff = bc.gauss_area * area_scale;
    let m_dot = surf_state.mdot_blow_kgm2s * a_eff;
    let r_gas = eos.r_gas();
    let gamma_w = eos.gamma(t_w);
    let p_c = prim_c.p.max(10.0);
    let rho_w = (p_c / (r_gas * t_w)).max(1e-6);
    let a_w = (gamma_w * r_gas * t_w).sqrt();
    let v_blow = (surf_state.mdot_blow_kgm2s / rho_w).min(field.max_blowing_mach * a_w);
    let h_static = surf_state
        .h_blow_jkg
        .unwrap_or_else(|| eos.enthalpy(t_w));
    let h_blow = h_static + 0.5 * v_blow * v_blow;
    let mom_dot = [
        m_dot * v_blow * bc.normal[0],
        m_dot * v_blow * bc.normal[1],
        m_dot * v_blow * bc.normal[2],
    ];
    let e_dot = m_dot * h_blow;
    Some((m_dot, mom_dot, e_dot, a_eff))
}

/// Compute rank-local integrated blowing mass, momentum, and energy source
/// rates using the exact same formula as the `PostFlux` blowing source system.
#[allow(clippy::too_many_arguments)]
pub fn compute_blowing_source_totals(
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    field: &SurfaceThermalBlowingField,
    blow_cells: &BlowingSurfaceCells,
    wall_thermal: Option<&SolidWallThermal>,
    transport: Option<TransportModel>,
    visc: Option<Viscosity>,
    pr: Prandtl,
) -> BlowingSourceTotals {
    if !field.blowing_enabled || blow_cells.cells.is_empty() {
        return BlowingSourceTotals::default();
    }
    let mut totals = BlowingSourceTotals::default();
    for bc in &blow_cells.cells {
        if mask.solid[bc.cell] {
            continue;
        }
        if let Some((m_dot, mom_dot, e_dot, a_eff)) = eval_blowing_cell_source(
            bc,
            state,
            eos,
            field,
            wall_thermal,
            transport,
            visc,
            pr,
        ) {
            totals.mdot_kgs += m_dot;
            totals.edot_w += e_dot;
            totals.momentum_n[0] += mom_dot[0];
            totals.momentum_n[1] += mom_dot[1];
            totals.momentum_n[2] += mom_dot[2];
            totals.total_area_m2 += a_eff;
        }
    }
    totals
}

// ─── GRASS systems & plugin ──────────────────────────────────────────────────

/// `PreFlux` system (registered before `apply_ibm_ghost_bc`): synchronizes
/// [`SurfaceThermalBlowingField`] onto [`SolidWallThermal::Field`] for all
/// active solid ghost cells. Leaves `RadiativeEquilibrium`, `Isothermal`, and
/// `Adiabatic` untouched.
fn sync_surface_thermal_field_system<M: StructuredMesh>(
    mesh: Res<M>,
    ghosts: Res<IbmGhostCells>,
    field: Res<SurfaceThermalBlowingField>,
    thermal: Option<ResMut<SolidWallThermal>>,
) {
    let Some(mut thermal_res) = thermal else {
        return;
    };
    if let Some(t_field) = thermal_res.as_field_mut() {
        let n_tot = mesh.n_cells_total();
        if t_field.len() != n_tot {
            t_field.resize(n_tot, field.fallback_t_wall_k);
        }
    } else {
        return;
    }
    if !ghosts.cells.is_empty() {
        field.sync_solid_wall_thermal(&ghosts, &mut thermal_res);
    }
}

/// `PostFlux` system: injects conservative blowing mass, normal momentum, and
/// total enthalpy sources into surface-adjacent fluid cells listed in
/// [`BlowingSurfaceCells`].
#[allow(clippy::too_many_arguments)]
fn apply_blowing_source(
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    field: Res<SurfaceThermalBlowingField>,
    blow_cells: Res<BlowingSurfaceCells>,
    thermal: Option<Res<SolidWallThermal>>,
    transport: Option<Res<TransportModel>>,
    visc: Option<Res<Viscosity>>,
    pr: Option<Res<Prandtl>>,
) {
    if !field.blowing_enabled || blow_cells.cells.is_empty() {
        return;
    }
    let eos_ref: &dyn Eos = &*eos.0;
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let thermal_ref = thermal.as_deref();
    let transport_ref = transport.as_deref().copied();
    let visc_ref = visc.as_deref().copied();
    let pr_val = pr.as_deref().copied().unwrap_or(Prandtl::AIR);

    for bc in &blow_cells.cells {
        if mask.solid[bc.cell] {
            continue;
        }
        let Some((m_dot, mom_dot, e_dot, _)) = eval_blowing_cell_source(
            bc,
            &state,
            eos_ref,
            &field,
            thermal_ref,
            transport_ref,
            visc_ref,
            pr_val,
        ) else {
            continue;
        };
        let inv_vol = 1.0 / bc.volume;
        let rhs = &mut state.rhs[bc.cell];
        rhs.rho += m_dot * inv_vol;
        rhs.rho_u += mom_dot[0] * inv_vol;
        rhs.rho_v += mom_dot[1] * inv_vol;
        rhs.rho_w += mom_dot[2] * inv_vol;
        rhs.rho_e += e_dot * inv_vol;
    }
}

/// Mesh-generic plugin installing field-valued or radiative-equilibrium
/// ghost-cell IBM mirroring together with conservative surface-blowing source
/// injection for arbitrary 2-D, axisymmetric, or 3-D surface-mesh patches on
/// any [`StructuredMesh`] `M` (e.g. `UniformMesh` or `AxisymmetricMesh`).
///
/// Unifies with [`GhostCellIbmPluginFor`], [`SolidWallThermal::Field`], and
/// [`SolidWallThermal::RadiativeEquilibrium`]:
/// - [`FieldValuedBlowingIbmPluginFor::new`] installs
///   [`SolidWallThermal::Field`] synced from [`SurfaceThermalBlowingField`]
///   before ghost mirroring each substep.
/// - [`FieldValuedBlowingIbmPluginFor::with_field`] initializes with an
///   explicit multi-patch [`SurfaceThermalBlowingField`].
/// - [`FieldValuedBlowingIbmPluginFor::radiative_equilibrium`]
///   installs [`SolidWallThermal::RadiativeEquilibrium`] so both ghost-cell
///   mirroring and blowing-gas wall temperature solve the local convective–
///   radiative surface energy balance.
#[derive(Debug, Clone)]
pub struct FieldValuedBlowingIbmPluginFor<M: StructuredMesh> {
    pub initial_thermal: SolidWallThermal,
    pub initial_field: SurfaceThermalBlowingField,
    pub ghost_mirror: GhostTemperatureMirror,
    pub velocity_bc: SolidWallVelocity,
    _marker: std::marker::PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> FieldValuedBlowingIbmPluginFor<M> {
    /// Field-valued thermal + blowing IBM plugin initialized to a uniform
    /// cold wall at `initial_t_wall` \[K\] with blowing disabled until enabled
    /// on [`SurfaceThermalBlowingField`].
    pub fn new(initial_t_wall: f64) -> Self {
        assert!(
            initial_t_wall > 0.0 && initial_t_wall.is_finite(),
            "FieldValuedBlowingIbmPluginFor initial_t_wall must be positive and finite, got {initial_t_wall}"
        );
        Self {
            initial_thermal: SolidWallThermal::Field(Vec::new()),
            initial_field: SurfaceThermalBlowingField::uniform_cold(initial_t_wall),
            ghost_mirror: GhostTemperatureMirror::default(),
            velocity_bc: SolidWallVelocity::NoSlip,
            _marker: std::marker::PhantomData,
        }
    }

    /// Field-valued thermal + blowing IBM plugin initialized with a pre-built
    /// multi-patch [`SurfaceThermalBlowingField`].
    pub fn with_field(field: SurfaceThermalBlowingField) -> Self {
        Self {
            initial_thermal: SolidWallThermal::Field(Vec::new()),
            initial_field: field,
            ghost_mirror: GhostTemperatureMirror::default(),
            velocity_bc: SolidWallVelocity::NoSlip,
            _marker: std::marker::PhantomData,
        }
    }

    /// Radiative-equilibrium blowing IBM plugin with hemispherical surface
    /// `emissivity` (`ε ∈ [0, 1]`) radiating to deep space (`t_ambient = 0.0` K).
    pub fn radiative_equilibrium(emissivity: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&emissivity) && emissivity.is_finite(),
            "FieldValuedBlowingIbmPluginFor emissivity must be in [0, 1], got {emissivity}"
        );
        Self {
            initial_thermal: SolidWallThermal::RadiativeEquilibrium {
                emissivity,
                t_ambient: 0.0,
            },
            initial_field: SurfaceThermalBlowingField::uniform_cold(300.0),
            ghost_mirror: GhostTemperatureMirror::default(),
            velocity_bc: SolidWallVelocity::NoSlip,
            _marker: std::marker::PhantomData,
        }
    }

    /// Set the far-field radiative sink temperature `t_ambient` \[K\] (`>= 0`)
    /// when configured in radiative-equilibrium mode.
    pub fn with_ambient(mut self, t_ambient: f64) -> Self {
        assert!(
            t_ambient >= 0.0 && t_ambient.is_finite(),
            "FieldValuedBlowingIbmPluginFor t_ambient must be non-negative and finite, got {t_ambient}"
        );
        if let SolidWallThermal::RadiativeEquilibrium {
            t_ambient: ref mut amb,
            ..
        } = self.initial_thermal
        {
            *amb = t_ambient;
        }
        self
    }

    /// Attach an explicit [`SurfaceThermalBlowingField`] (useful when pairing
    /// radiative-equilibrium thermal walls with a prescribed blowing mass-flux
    /// patch distribution).
    pub fn with_blowing_field(mut self, field: SurfaceThermalBlowingField) -> Self {
        self.initial_field = field;
        self
    }

    /// Select the [`GhostTemperatureMirror`] policy used by ghost-cell
    /// mirroring.
    pub fn with_ghost_mirror(mut self, policy: GhostTemperatureMirror) -> Self {
        self.ghost_mirror = policy;
        self
    }

    /// Use first-order ghost temperature mirroring `T_g = max(T_w, t_floor)`.
    pub fn with_first_order_mirror(mut self, t_floor: f64) -> Self {
        assert!(
            t_floor > 0.0 && t_floor.is_finite(),
            "FieldValuedBlowingIbmPluginFor t_floor must be positive and finite, got {t_floor}"
        );
        self.ghost_mirror = GhostTemperatureMirror::FirstOrder { t_floor };
        self
    }

    /// Use an inviscid slip-wall reflection instead of no-slip.
    pub fn with_slip(mut self) -> Self {
        self.velocity_bc = SolidWallVelocity::Slip;
        self
    }
}

impl<M: StructuredMesh> Plugin for FieldValuedBlowingIbmPluginFor<M> {
    fn build(&self, app: &mut App) {
        // Register thermal-field sync BEFORE GhostCellIbmPluginFor so
        // SolidWallThermal::Field is freshly synced before apply_ibm_ghost_bc.
        app.add_update_system(
            sync_surface_thermal_field_system::<M>,
            MeshScheduleSet::PreFlux,
        );
        let ghost_plugin = match self.velocity_bc {
            SolidWallVelocity::NoSlip => GhostCellIbmPluginFor::<M>::new(),
            SolidWallVelocity::Slip => GhostCellIbmPluginFor::<M>::new().with_slip(),
        };
        ghost_plugin.build(app);

        app.add_resource(self.initial_thermal.clone());
        app.add_resource(self.initial_field.clone());
        app.add_resource(BlowingSurfaceCells::default());
        app.add_resource(self.ghost_mirror);

        app.add_update_system(apply_blowing_source, MeshScheduleSet::PostFlux);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell", "ibm_thermal_blowing"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "structured_mesh"]
    }
}

/// Plugin installing field-valued or radiative-equilibrium ghost-cell IBM
/// mirroring together with conservative surface-blowing source injection for
/// arbitrary surface-mesh patches on `UniformMesh`.
///
/// For other [`StructuredMesh`] types (such as `AxisymmetricMesh`), use
/// [`FieldValuedBlowingIbmPluginFor`].
#[derive(Debug, Clone)]
pub struct FieldValuedBlowingIbmPlugin {
    pub initial_thermal: SolidWallThermal,
    pub initial_field: SurfaceThermalBlowingField,
    pub ghost_mirror: GhostTemperatureMirror,
}

impl FieldValuedBlowingIbmPlugin {
    /// Field-valued thermal + blowing IBM plugin initialized to a uniform
    /// cold wall at `initial_t_wall` \[K\] with blowing disabled until enabled on
    /// [`SurfaceThermalBlowingField`].
    pub fn new(initial_t_wall: f64) -> Self {
        assert!(
            initial_t_wall > 0.0 && initial_t_wall.is_finite(),
            "FieldValuedBlowingIbmPlugin initial_t_wall must be positive and finite, got {initial_t_wall}"
        );
        Self {
            initial_thermal: SolidWallThermal::Field(Vec::new()),
            initial_field: SurfaceThermalBlowingField::uniform_cold(initial_t_wall),
            ghost_mirror: GhostTemperatureMirror::default(),
        }
    }

    /// Field-valued thermal + blowing IBM plugin initialized with a pre-built
    /// multi-patch [`SurfaceThermalBlowingField`].
    pub fn with_field(field: SurfaceThermalBlowingField) -> Self {
        Self {
            initial_thermal: SolidWallThermal::Field(Vec::new()),
            initial_field: field,
            ghost_mirror: GhostTemperatureMirror::default(),
        }
    }

    /// Radiative-equilibrium blowing IBM plugin with hemispherical surface
    /// `emissivity` (`ε ∈ [0, 1]`) radiating to deep space (`t_ambient = 0.0` K).
    pub fn radiative_equilibrium(emissivity: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&emissivity) && emissivity.is_finite(),
            "FieldValuedBlowingIbmPlugin emissivity must be in [0, 1], got {emissivity}"
        );
        Self {
            initial_thermal: SolidWallThermal::RadiativeEquilibrium {
                emissivity,
                t_ambient: 0.0,
            },
            initial_field: SurfaceThermalBlowingField::uniform_cold(300.0),
            ghost_mirror: GhostTemperatureMirror::default(),
        }
    }

    /// Set the far-field radiative sink temperature `t_ambient` \[K\] (`>= 0`)
    /// when configured in radiative-equilibrium mode.
    pub fn with_ambient(mut self, t_ambient: f64) -> Self {
        assert!(
            t_ambient >= 0.0 && t_ambient.is_finite(),
            "FieldValuedBlowingIbmPlugin t_ambient must be non-negative and finite, got {t_ambient}"
        );
        if let SolidWallThermal::RadiativeEquilibrium {
            t_ambient: ref mut amb,
            ..
        } = self.initial_thermal
        {
            *amb = t_ambient;
        }
        self
    }

    /// Attach an explicit [`SurfaceThermalBlowingField`] (useful when pairing
    /// radiative-equilibrium thermal walls with a prescribed blowing mass-flux
    /// patch distribution).
    pub fn with_blowing_field(mut self, field: SurfaceThermalBlowingField) -> Self {
        self.initial_field = field;
        self
    }

    /// Select the [`GhostTemperatureMirror`] policy used by ghost-cell
    /// mirroring.
    pub fn with_ghost_mirror(mut self, policy: GhostTemperatureMirror) -> Self {
        self.ghost_mirror = policy;
        self
    }

    /// Use first-order ghost temperature mirroring `T_g = max(T_w, t_floor)`.
    pub fn with_first_order_mirror(mut self, t_floor: f64) -> Self {
        assert!(
            t_floor > 0.0 && t_floor.is_finite(),
            "FieldValuedBlowingIbmPlugin t_floor must be positive and finite, got {t_floor}"
        );
        self.ghost_mirror = GhostTemperatureMirror::FirstOrder { t_floor };
        self
    }
}

impl Plugin for FieldValuedBlowingIbmPlugin {
    fn build(&self, app: &mut App) {
        FieldValuedBlowingIbmPluginFor::<UniformMesh> {
            initial_thermal: self.initial_thermal.clone(),
            initial_field: self.initial_field.clone(),
            ghost_mirror: self.ghost_mirror,
            velocity_bc: SolidWallVelocity::NoSlip,
            _marker: std::marker::PhantomData,
        }
        .build(app);
    }

    fn provides(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell", "ibm_thermal_blowing"]
    }

    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "structured_mesh"]
    }
}

// ─── Global CFD mass & energy balance diagnostic ─────────────────────────────

/// Configuration for [`compute_cfd_mass_balance`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MassBalanceConfig {
    /// Symmetry multiplier applied to all integrated quantities (`1.0` for a
    /// full 3-D domain, `2.0` for half-symmetry, `4.0` for quarter-symmetry).
    pub symmetry_factor: f64,
}

impl Default for MassBalanceConfig {
    fn default() -> Self {
        Self {
            symmetry_factor: 1.0,
        }
    }
}

impl MassBalanceConfig {
    /// Full-domain mass balance (`symmetry_factor = 1.0`).
    pub const fn full_domain() -> Self {
        Self {
            symmetry_factor: 1.0,
        }
    }

    /// Symmetric-sector mass balance with explicit `symmetry_factor > 0`.
    pub fn with_symmetry_factor(symmetry_factor: f64) -> Self {
        assert!(
            symmetry_factor > 0.0 && symmetry_factor.is_finite(),
            "MassBalanceConfig symmetry_factor must be positive and finite, got {symmetry_factor}"
        );
        Self { symmetry_factor }
    }
}

/// Global MPI-reduced CFD mass and energy balance snapshot.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct CfdMassBalance {
    /// Total fluid mass in the domain (scaled by `symmetry_factor`) \[kg\].
    pub m_fluid_kg: f64,
    /// Total fluid energy `∫ ρE dV` (scaled by `symmetry_factor`) \[J\].
    pub e_fluid_j: f64,
    /// Total mass inflow rate across all physical domain boundaries \[kg/s\].
    pub mdot_in_kgs: f64,
    /// Total mass outflow rate across all physical domain boundaries \[kg/s\].
    pub mdot_out_kgs: f64,
    /// Exact surface-blowing mass injection rate from [`BlowingSurfaceCells`] \[kg/s\].
    pub mdot_blow_src_kgs: f64,
    /// Total convective enthalpy/energy inflow rate across domain boundaries \[W\].
    pub edot_in_w: f64,
    /// Total convective enthalpy/energy outflow rate across domain boundaries \[W\].
    pub edot_out_w: f64,
    /// Exact surface-blowing energy injection rate from [`BlowingSurfaceCells`] \[W\].
    pub edot_blow_src_w: f64,
    /// Relative steady-state global mass residual:
    /// `|mdot_out - (mdot_in + mdot_blow_src)| / max(|mdot_in + mdot_blow_src|, 1e-12)`.
    pub rel_steady_err: f64,
    /// Relative steady-state global convective+blowing energy residual:
    /// `|edot_out - (edot_in + edot_blow_src)| / max(|edot_in + edot_blow_src|, 1e-12)`.
    pub rel_energy_steady_err: f64,
}

/// Compute the MPI-global CFD mass and energy balance over any [`FvMesh`].
///
/// Physical domain-boundary inflow and outflow fluxes are integrated via
/// [`FvMesh::for_each_face`] over all faces with `f.patch.is_some()` and
/// `!mask.solid[f.owner]`, automatically excluding MPI interior subdomain seams
/// and symmetry/no-slip walls (where face-averaged normal momentum vanishes).
#[allow(clippy::too_many_arguments)]
pub fn compute_cfd_mass_balance<M: FvMesh>(
    mesh: &M,
    state: &CfdState,
    mask: &SolidMask,
    eos: &dyn Eos,
    field: &SurfaceThermalBlowingField,
    blow_cells: &BlowingSurfaceCells,
    wall_thermal: Option<&SolidWallThermal>,
    transport: Option<TransportModel>,
    visc: Option<Viscosity>,
    pr: Prandtl,
    comm: &CommResource,
    config: MassBalanceConfig,
) -> CfdMassBalance {
    let mut loc_m = 0.0_f64;
    let mut loc_e = 0.0_f64;

    for c in 0..mesh.n_cells_total() {
        if mesh.is_local_cell(c) && !mask.solid[c] {
            let vol = mesh.cell_volume(c);
            loc_m += state.u[c].rho * vol;
            loc_e += state.u[c].rho_e * vol;
        }
    }

    let mut loc_in = 0.0_f64;
    let mut loc_out = 0.0_f64;
    let mut loc_e_in = 0.0_f64;
    let mut loc_e_out = 0.0_f64;

    mesh.for_each_face(&mut |f| {
        if f.patch.is_none() || mask.solid[f.owner] {
            return;
        }
        let u_o = state.u[f.owner];
        if !u_o.rho.is_finite() || u_o.rho <= 0.0 {
            return;
        }
        let u_g = state.u[f.other];
        let use_avg = u_g.rho.is_finite() && u_g.rho > 0.0;

        let (rho_u, rho_v, rho_w, h_tot) = if use_avg {
            let p_o = eos.pressure(&u_o);
            let p_g = eos.pressure(&u_g);
            let h_o = (u_o.rho_e + p_o) / u_o.rho;
            let h_g = (u_g.rho_e + p_g) / u_g.rho;
            (
                0.5 * (u_o.rho_u + u_g.rho_u),
                0.5 * (u_o.rho_v + u_g.rho_v),
                0.5 * (u_o.rho_w + u_g.rho_w),
                0.5 * (h_o + h_g),
            )
        } else {
            let p_o = eos.pressure(&u_o);
            (
                u_o.rho_u,
                u_o.rho_v,
                u_o.rho_w,
                (u_o.rho_e + p_o) / u_o.rho,
            )
        };

        let an = f.area_normal;
        let mdot_out_face = rho_u * an[0] + rho_v * an[1] + rho_w * an[2];
        if mdot_out_face < 0.0 {
            let m_in = -mdot_out_face;
            loc_in += m_in;
            loc_e_in += m_in * h_tot;
        } else if mdot_out_face > 0.0 {
            loc_out += mdot_out_face;
            loc_e_out += mdot_out_face * h_tot;
        }
    });

    let blow_tot = compute_blowing_source_totals(
        state,
        mask,
        eos,
        field,
        blow_cells,
        wall_thermal,
        transport,
        visc,
        pr,
    );

    let sym = config.symmetry_factor;
    let m_fluid_kg = sym * comm.all_reduce_sum_f64(loc_m);
    let e_fluid_j = sym * comm.all_reduce_sum_f64(loc_e);
    let mdot_in_kgs = sym * comm.all_reduce_sum_f64(loc_in);
    let mdot_out_kgs = sym * comm.all_reduce_sum_f64(loc_out);
    let mdot_blow_src_kgs = sym * comm.all_reduce_sum_f64(blow_tot.mdot_kgs);
    let edot_in_w = sym * comm.all_reduce_sum_f64(loc_e_in);
    let edot_out_w = sym * comm.all_reduce_sum_f64(loc_e_out);
    let edot_blow_src_w = sym * comm.all_reduce_sum_f64(blow_tot.edot_w);

    let m_denom = (mdot_in_kgs + mdot_blow_src_kgs).abs().max(1e-12);
    let rel_steady_err = (mdot_out_kgs - (mdot_in_kgs + mdot_blow_src_kgs)).abs() / m_denom;

    let e_denom = (edot_in_w + edot_blow_src_w).abs().max(1e-12);
    let rel_energy_steady_err = (edot_out_w - (edot_in_w + edot_blow_src_w)).abs() / e_denom;

    CfdMassBalance {
        m_fluid_kg,
        e_fluid_j,
        mdot_in_kgs,
        mdot_out_kgs,
        mdot_blow_src_kgs,
        edot_in_w,
        edot_out_w,
        edot_blow_src_w,
        rel_steady_err,
        rel_energy_steady_err,
    }
}

#[inline]
fn dist_sq(a: Vec3, b: Vec3) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    dx * dx + dy * dy + dz * dz
}

#[inline]
fn normalize_or(v: Vec3, fallback: Vec3) -> Vec3 {
    let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if len < 1e-15 || !len.is_finite() {
        fallback
    } else {
        [v[0] / len, v[1] / len, v[2] / len]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cylinder, IbmGhostInfo};
    use field_efvm_eos::{thermal_conductivity_pr, IdealGas, STEFAN_BOLTZMANN};
    use field_efvm_state::{ConsVar, PrimVar};
    use field_core::{FieldDefaultPlugins, UniformMeshConfig};

    #[test]
    fn surface_patch_triangle_mesh_and_idw_sampling() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let vertices = [
            [0.0, 0.0, 0.5],
            [1.0, 0.0, 0.5],
            [1.0, 1.0, 0.5],
            [0.0, 1.0, 0.5],
        ];
        let triangles = [[0, 1, 2], [0, 2, 3]];

        let patch = SurfaceBlowingPatch::from_triangle_mesh(
            7,
            &vertices,
            &triangles,
            |_idx, c, _n, _area| {
                // Linear T_w(x) = 400 + 600*x, mdot(x) = 0.01 + 0.02*x, h = 1e6 * (1 + x)
                SurfaceThermalBlowingState::blowing_with_enthalpy(
                    400.0 + 600.0 * c[0],
                    0.01 + 0.02 * c[0],
                    1.0e6 * (1.0 + c[0]),
                )
            },
        );

        assert_eq!(patch.patch_id, 7);
        assert_eq!(patch.nodes.len(), 2);
        assert!((patch.total_area() - 1.0).abs() < 1e-12);
        for n in &patch.nodes {
            assert!((n.normal[2] - 1.0).abs() < 1e-12);
        }

        // Exact hit at triangle 0 centroid (2/3, 1/3, 0.5)
        let c0 = patch.nodes[0].position;
        let s0 = patch.sample(c0).unwrap();
        assert!((s0.t_wall_k - (400.0 + 600.0 * c0[0])).abs() < 1e-12);
        assert!((s0.mdot_blow_kgm2s - (0.01 + 0.02 * c0[0])).abs() < 1e-12);
        assert!((s0.h_blow_jkg.unwrap() - 1.0e6 * (1.0 + c0[0])).abs() < 1e-6);

        // Midpoint between the two centroids is equidistant -> exact average
        let mid = [0.5, 0.5, 0.5];
        let sm = patch.sample(mid).unwrap();
        assert!((sm.t_wall_k - 700.0).abs() < 1e-12);
        assert!((sm.mdot_blow_kgm2s - 0.02).abs() < 1e-12);
        assert!((sm.h_blow_jkg.unwrap() - 1.5e6).abs() < 1e-6);

        // Disabling blowing on the patch zeroes mdot_blow while preserving T_w
        let field = SurfaceThermalBlowingField::from_patches(
            vec![patch.with_blowing_enabled(false)],
            300.0,
        );
        let (st_disabled, _) = field.sample_patch(7, mid);
        assert!((st_disabled.t_wall_k - 700.0).abs() < 1e-12);
        assert_eq!(st_disabled.mdot_blow_kgm2s, 0.0);
    }

    #[test]
    fn multi_patch_field_and_solid_wall_thermal_sync() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let p0 = SurfaceBlowingPatch::uniform(0, 900.0, 0.05).with_area_scale(1.1);
        let p1 = SurfaceBlowingPatch::uniform(1, 350.0, 0.02)
            .with_blowing_enabled(false)
            .with_area_scale(1.0);
        let mut field =
            SurfaceThermalBlowingField::from_patches(vec![p0, p1], 300.0).with_blow_area_scale(2.0);

        let (s0, scale0) = field.sample_patch(0, [0.1, 0.2, 0.3]);
        assert!((s0.t_wall_k - 900.0).abs() < 1e-12);
        assert!((s0.mdot_blow_kgm2s - 0.05).abs() < 1e-12);
        assert!((scale0 - 2.2).abs() < 1e-12);

        let (s1, _) = field.sample_patch(1, [0.1, 0.2, 0.3]);
        assert!((s1.t_wall_k - 350.0).abs() < 1e-12);
        assert_eq!(s1.mdot_blow_kgm2s, 0.0);

        // Upsert patch 1 with updated temperature
        field.upsert_patch(SurfaceBlowingPatch::uniform(1, 420.0, 0.0));
        assert!((field.sample_patch(1, [0.0; 3]).0.t_wall_k - 420.0).abs() < 1e-12);

        let ghosts = IbmGhostCells {
            cells: vec![
                (
                    2,
                    IbmGhostInfo {
                        cell_center: [0.0, 0.0, 0.0],
                        image_point: [0.0, 0.2, 0.0],
                        normal: [0.0, 1.0, 0.0],
                        body_id: 0,
                        wall_velocity: [0.0; 3],
                    },
                ),
                (
                    5,
                    IbmGhostInfo {
                        cell_center: [1.0, 0.0, 0.0],
                        image_point: [1.0, 0.2, 0.0],
                        normal: [0.0, 1.0, 0.0],
                        body_id: 1,
                        wall_velocity: [0.0; 3],
                    },
                ),
            ],
        };

        let thermal = field.build_solid_wall_thermal_field(&ghosts, 8);
        assert_eq!(thermal.wall_temperature(0), Some(300.0));
        assert_eq!(thermal.wall_temperature(2), Some(900.0));
        assert_eq!(thermal.wall_temperature(5), Some(420.0));

        // RadiativeEquilibrium must not be modified by sync_solid_wall_thermal
        let mut rad = SolidWallThermal::RadiativeEquilibrium {
            emissivity: 0.85,
            t_ambient: 300.0,
        };
        field.sync_solid_wall_thermal(&ghosts, &mut rad);
        assert_eq!(
            rad,
            SolidWallThermal::RadiativeEquilibrium {
                emissivity: 0.85,
                t_ambient: 300.0,
            }
        );
    }

    #[test]
    fn blowing_surface_cells_gauss_area_on_cylinder_patches() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let cfg = UniformMeshConfig {
            nx: 40,
            ny: 40,
            nz: 1,
            ng: 1,
            bounds_lo: [-1.0, -1.0, 0.0],
            bounds_hi: [1.0, 1.0, 0.25],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let mesh = UniformMesh::from_config(&cfg);
        let cyl = Cylinder {
            center_xy: [0.0, 0.0],
            radius: 0.4,
        };
        let mut mask = SolidMask {
            solid: vec![false; mesh.n_cells_total()],
        };
        for (c, solid) in mask.solid.iter_mut().enumerate() {
            *solid = cyl.signed_distance(mesh.cell_centroid(c)) < 0.0;
        }

        // Split into windward (patch 0: nx < 0) and leeward (patch 1: nx >= 0)
        let (cells, total_area) = build_blowing_surface_cells_from_sdf(&mesh, &mask, &cyl, |_p, n| {
            if n[0] < 0.0 {
                Some(0)
            } else {
                Some(1)
            }
        });
        assert!(!cells.is_empty());
        let exact_area = 2.0 * std::f64::consts::PI * cyl.radius * 0.25;
        let rel_err = (total_area - exact_area).abs() / exact_area;
        assert!(
            rel_err < 0.05,
            "Gauss-projected cylinder area {total_area:.6} vs exact {exact_area:.6} (rel_err={rel_err:.4})"
        );
        let a0 = cells.patch_gauss_area(0);
        let a1 = cells.patch_gauss_area(1);
        assert!((a0 + a1 - total_area).abs() < 1e-12);
        assert!(
            (a0 - a1).abs() / total_area < 1e-10,
            "symmetric cylinder patches should have equal area: a0={a0}, a1={a1}"
        );

        // Exclusion filter: only windward patch
        let (windward_only, windward_area) =
            build_blowing_surface_cells_from_sdf(&mesh, &mask, &cyl, |_p, n| {
                if n[0] < 0.0 {
                    Some(0)
                } else {
                    None
                }
            });
        assert!((windward_area - a0).abs() < 1e-12);
        assert!(windward_only.cells.iter().all(|c| c.patch_id == 0));
    }

    #[test]
    fn field_valued_blowing_plugin_syncs_field_mirror_and_source() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let p0 = 101_325.0;
        let t_fluid = 1000.0;
        let y_wall = 0.5;

        let cfg = UniformMeshConfig {
            nx: 2,
            ny: 4,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 0.25],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };

        // Two patches with different temperatures and blowing rates
        let field = SurfaceThermalBlowingField::from_patches(
            vec![
                SurfaceBlowingPatch::uniform(0, 600.0, 0.02),
                SurfaceBlowingPatch::uniform(1, 800.0, 0.04),
            ],
            300.0,
        );

        for use_first_order in [false, true] {
            let mut plugin = FieldValuedBlowingIbmPlugin::with_field(field.clone());
            if use_first_order {
                plugin = plugin.with_first_order_mirror(200.0);
            }

            let mut app = App::new();
            app.add_plugins(FieldDefaultPlugins { mesh: cfg.clone() })
                .add_plugins(field_efvm_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
                .add_plugins(field_efvm_solver::IdealGasPlugin)
                .add_plugins(plugin);
            app.prepare();

            let mut ghosts = IbmGhostCells::default();
            let blow_cells = {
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
                            let t = if cc[1] >= y_wall { t_fluid } else { 300.0 };
                            let rho = p0 / (gas.r_gas * t);
                            state.u[c] =
                                gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p0, t));
                            state.rhs[c] = ConsVar::ZERO;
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
                            body_id: i as u32,
                            wall_velocity: [0.0; 3],
                        },
                    ));
                }
                let (bc, _area) = build_blowing_surface_cells(
                    &*mesh,
                    &mask,
                    |p| (p[1] - y_wall, [0.0, 1.0, 0.0]),
                    |sp, _| Some(if sp[0] < 0.5 { 0 } else { 1 }),
                );
                bc
            };

            app.add_resource(ghosts);
            app.add_resource(blow_cells);
            app.run();

            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("state");
            let mask = reg.expect::<SolidMask>("mask");
            let thermal = app.get_resource_ref::<SolidWallThermal>().unwrap();

            // Verify SolidWallThermal::Field was synced per patch
            let g0 = mesh.idx(0, 1, 0);
            let g1 = mesh.idx(1, 1, 0);
            assert_eq!(thermal.wall_temperature(g0), Some(600.0));
            assert_eq!(thermal.wall_temperature(g1), Some(800.0));

            // Verify inviscid ghost state is decoupled (T_g = T_fluid, rho_g = rho_fluid)
            // while SolidWallThermal::Field carries the per-patch wall temperatures for
            // viscous conduction.
            let pg0 = gas.cons_to_prim(&state.u[g0]);
            let pg1 = gas.cons_to_prim(&state.u[g1]);
            let expected_rho = p0 / (gas.r_gas * t_fluid);
            assert!((pg0.t - t_fluid).abs() < 1e-10, "tg0={} vs {t_fluid}", pg0.t);
            assert!((pg1.t - t_fluid).abs() < 1e-10, "tg1={} vs {t_fluid}", pg1.t);
            assert!(
                (pg0.rho - expected_rho).abs() < 1e-12,
                "rhog0={} vs {expected_rho}",
                pg0.rho
            );
            assert!(
                (pg1.rho - expected_rho).abs() < 1e-12,
                "rhog1={} vs {expected_rho}",
                pg1.rho
            );

            // Verify solid cells have zero RHS
            assert_eq!(state.rhs[g0], ConsVar::ZERO);
            assert_eq!(state.rhs[g1], ConsVar::ZERO);

            // Verify blowing mass and energy RHS match compute_blowing_source_totals
            let f0 = mesh.idx(0, 2, 0);
            let f1 = mesh.idx(1, 2, 0);
            let vol = mesh.cell_volume(f0);
            let rhs_mdot = (state.rhs[f0].rho + state.rhs[f1].rho) * vol;
            let rhs_edot = (state.rhs[f0].rho_e + state.rhs[f1].rho_e) * vol;
            let bc = app.get_resource_ref::<BlowingSurfaceCells>().unwrap();
            let tot = compute_blowing_source_totals(
                &state,
                &mask,
                &gas,
                &field,
                &bc,
                Some(&*thermal),
                None,
                None,
                Prandtl::AIR,
            );
            assert!((rhs_mdot - tot.mdot_kgs).abs() < 1e-14);
            assert!((rhs_edot - tot.edot_w).abs() < 1e-10);
            // Exact expected mass rate: 0.02 * (0.5*0.25) + 0.04 * (0.5*0.25) = 0.0075 kg/s
            assert!((rhs_mdot - 0.0075).abs() < 1e-14);
        }
    }

    #[test]
    fn field_valued_blowing_plugin_unifies_radiative_equilibrium_wall() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let visc = Viscosity::Constant(0.2);
        let pr = Prandtl(0.71);
        let eps = 0.85;
        let t_amb = 300.0;
        let t_fluid = 1900.0;
        let p0 = 101_325.0;
        let y_wall = 0.5;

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

        let blow_field = SurfaceThermalBlowingField::uniform(300.0, 0.03);
        let plugin = FieldValuedBlowingIbmPlugin::radiative_equilibrium(eps)
            .with_ambient(t_amb)
            .with_blowing_field(blow_field.clone());

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(|_| ConsVar::ZERO))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(plugin);
        app.add_resource(visc);
        app.add_resource(pr);
        app.prepare();

        let mut ghosts = IbmGhostCells::default();
        let blow_cells = {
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
                        let t = if cc[1] >= y_wall { t_fluid } else { 300.0 };
                        let rho = p0 / (gas.r_gas * t);
                        state.u[c] = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p0, t));
                        state.rhs[c] = ConsVar::ZERO;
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
            build_blowing_surface_cells(
                &*mesh,
                &mask,
                |p| (p[1] - y_wall, [0.0, 1.0, 0.0]),
                |_, _| Some(0),
            )
            .0
        };
        app.add_resource(ghosts);
        app.add_resource(blow_cells);
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("state");
        let thermal = app.get_resource_ref::<SolidWallThermal>().unwrap();

        assert!(matches!(
            *thermal,
            SolidWallThermal::RadiativeEquilibrium { .. }
        ));

        let c_solid = mesh.idx(0, 1, 0);
        let c_fluid = mesh.idx(0, 2, 0);
        let t_solid = gas.cons_to_prim(&state.u[c_solid]).t;
        let t_img = gas.cons_to_prim(&state.u[c_fluid]).t;
        let t_wall = 0.5 * (t_solid + t_img);

        let dn_wall = 0.5 * (1.0 / 4.0);
        let k_exact = thermal_conductivity_pr(visc.mu(t_img), gas.gamma, gas.r_gas, pr);
        let tw_expected =
            solve_radiative_equilibrium_temperature(t_img, k_exact, dn_wall, eps, t_amb);
        assert!(
            (t_wall - tw_expected).abs() / tw_expected < 1e-12,
            "t_wall={t_wall} vs expected {tw_expected}"
        );
        // Radiative balance check
        let q_conv = k_exact * (t_img - t_wall) / dn_wall;
        let q_rad = eps * STEFAN_BOLTZMANN * (t_wall.powi(4) - t_amb.powi(4));
        assert!((q_conv - q_rad).abs() / q_rad < 1e-10);

        // Verify blowing energy RHS uses radiative-equilibrium T_w (NOT the 300 K fallback!)
        let vol = mesh.cell_volume(c_fluid);
        let area_cell = 0.25 * 0.25;
        let mdot_cell = 0.03 * area_cell;
        let rho_w = p0 / (gas.r_gas * tw_expected);
        let v_blow = 0.03 / rho_w;
        let expected_edot_cell = mdot_cell * (gas.enthalpy(tw_expected) + 0.5 * v_blow * v_blow);
        let actual_edot_cell = state.rhs[c_fluid].rho_e * vol;
        assert!(
            (actual_edot_cell - expected_edot_cell).abs() / expected_edot_cell < 1e-11,
            "blowing edot={actual_edot_cell:.6e} vs radiative-eq expected {expected_edot_cell:.6e}"
        );
    }

    #[test]
    fn compute_cfd_mass_balance_uniform_flow_and_symmetry() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let cfg = UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 2,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [2.0, 1.0, 0.5],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let mesh = UniformMesh::from_config(&cfg);
        let comm = CommResource(Box::new(grass_mpi::SingleProcessComm::new()));
        let prim = PrimVar::new(1.2, 50.0, 0.0, 0.0, 101_325.0, 101_325.0 / (1.2 * gas.r_gas));
        let u0 = gas.prim_to_cons(&prim);
        let state = CfdState {
            u: vec![u0; mesh.n_cells_total()],
            rhs: vec![ConsVar::ZERO; mesh.n_cells_total()],
            u0: vec![u0; mesh.n_cells_total()],
        };
        let mask = SolidMask {
            solid: vec![false; mesh.n_cells_total()],
        };
        let field = SurfaceThermalBlowingField::uniform_cold(300.0);
        let blow_cells = BlowingSurfaceCells::default();

        let bal1 = compute_cfd_mass_balance(
            &mesh,
            &state,
            &mask,
            &gas,
            &field,
            &blow_cells,
            None,
            None,
            None,
            Prandtl::AIR,
            &comm,
            MassBalanceConfig::full_domain(),
        );
        let vol_tot = 2.0 * 1.0 * 0.5;
        let area_yz = 1.0 * 0.5;
        let expected_mdot = prim.rho * prim.u * area_yz;
        let expected_edot = expected_mdot * (u0.rho_e + prim.p) / prim.rho;

        assert!((bal1.m_fluid_kg - prim.rho * vol_tot).abs() < 1e-12);
        assert!((bal1.e_fluid_j - u0.rho_e * vol_tot).abs() < 1e-8);
        assert!((bal1.mdot_in_kgs - expected_mdot).abs() < 1e-12);
        assert!((bal1.mdot_out_kgs - expected_mdot).abs() < 1e-12);
        assert!((bal1.edot_in_w - expected_edot).abs() / expected_edot < 1e-12);
        assert!((bal1.edot_out_w - expected_edot).abs() / expected_edot < 1e-12);
        assert!(bal1.rel_steady_err < 1e-14);
        assert!(bal1.rel_energy_steady_err < 1e-14);

        let bal4 = compute_cfd_mass_balance(
            &mesh,
            &state,
            &mask,
            &gas,
            &field,
            &blow_cells,
            None,
            None,
            None,
            Prandtl::AIR,
            &comm,
            MassBalanceConfig::with_symmetry_factor(4.0),
        );
        assert!((bal4.m_fluid_kg - 4.0 * bal1.m_fluid_kg).abs() < 1e-12);
        assert!((bal4.mdot_in_kgs - 4.0 * bal1.mdot_in_kgs).abs() < 1e-12);
        assert!(bal4.rel_steady_err < 1e-14);
    }

    #[test]
    fn polyline_2d_and_axisym_profile_patches() {
        let _mpi = cfd_test_harness::serialize_mpi();

        // 2-D polyline along y = 0.25 from x = 0.0 to x = 2.0 (2 segments), depth_z = 0.5
        let verts_2d = [[0.0, 0.25], [1.0, 0.25], [2.0, 0.25]];
        let p2d = SurfaceBlowingPatch::from_polyline_2d(
            3,
            &verts_2d,
            0.25,
            0.5,
            |_i, mid, _n, _a| {
                SurfaceThermalBlowingState::blowing(400.0 + 100.0 * mid[0], 0.01 * (1.0 + mid[0]))
            },
        );
        assert_eq!(p2d.nodes.len(), 2);
        assert!((p2d.total_area() - 1.0).abs() < 1e-12);
        // Equidistant midpoint x = 1.0 averages segment midpoints x = 0.5 and x = 1.5
        let s_mid = p2d.sample([1.0, 0.25, 0.25]).unwrap();
        assert!((s_mid.t_wall_k - 500.0).abs() < 1e-12);
        assert!((s_mid.mdot_blow_kgm2s - 0.02).abs() < 1e-12);

        // Axisymmetric (z, r) polyline: cylinder r = 0.5 for z in [0, 1] + frustum to r = 1.0 at z = 2
        let verts_zr = [[0.0, 0.5], [1.0, 0.5], [2.0, 1.0]];
        let p_ax = SurfaceBlowingPatch::from_axisym_polyline(
            4,
            &verts_zr,
            0.0,
            |_i, mid, _n, _a| SurfaceThermalBlowingState::blowing(500.0 + 50.0 * mid[0], 0.05),
        );
        assert_eq!(p_ax.nodes.len(), 2);
        let cyl_area = 2.0 * std::f64::consts::PI * 0.5 * 1.0;
        let frustum_len = (1.0_f64 + 0.25_f64).sqrt();
        let frustum_area = 2.0 * std::f64::consts::PI * 0.75 * frustum_len;
        assert!(
            (p_ax.total_area() - (cyl_area + frustum_area)).abs() < 1e-12,
            "axisym polyline area {} vs exact {}",
            p_ax.total_area(),
            cyl_area + frustum_area
        );
    }

    #[test]
    fn blowing_surface_cells_3d_box_exact_area() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let cfg = UniformMeshConfig {
            nx: 12,
            ny: 12,
            nz: 12,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.2, 1.2, 1.2],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let mesh = UniformMesh::from_config(&cfg);
        let b = crate::AxisBox::new([0.3, 0.3, 0.3], [0.9, 0.9, 0.9]);
        let mut mask = SolidMask {
            solid: vec![false; mesh.n_cells_total()],
        };
        for (c, solid) in mask.solid.iter_mut().enumerate() {
            *solid = b.signed_distance(mesh.cell_centroid(c)) < 0.0;
        }
        let (cells, area) = build_blowing_surface_cells(
            &mesh,
            &mask,
            |p| (b.signed_distance(p), b.normal(p)),
            |_, _| Some(0),
        );
        let exact_area = 6.0 * 0.6 * 0.6;
        assert!(!cells.is_empty());
        assert!(
            (area - exact_area).abs() < 1e-12,
            "3-D box Gauss-projected area {area} vs exact {exact_area}"
        );
    }

    #[test]
    fn axisymmetric_blowing_surface_cells_and_plugin_conservation() {
        let _mpi = cfd_test_harness::serialize_mpi();
        use field_efvm_axisym::{
            AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh,
            AxisymmetricMeshPlugin, AxisymmetricSolverPlugin,
        };
        use field_efvm_boundary::{BoundaryRegistry, SlipWall, StructuredBoundaryPlugin};
        use field_efvm_solver::{IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverState};
        use field_core::{BoundarySide, CommPlugin, FieldRegistryPlugin};

        let gas = IdealGas::air();
        let p0 = 101_325.0;
        let t0 = 300.0;
        let rho0 = p0 / (gas.r_gas * t0);
        let u_init = gas.prim_to_cons(&PrimVar::new(rho0, 0.0, 0.0, 0.0, p0, t0));

        // Axisymmetric (z, r) closed cavity: z in [0, 1], r in [0, 1], immersed cylinder r < 0.25
        let r_wall = 0.25;
        let cfg = UniformMeshConfig {
            nx: 6,
            ny: 8,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 1.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };

        let mdot_w = 0.15;
        let h_inj = gas.enthalpy(420.0);
        let patch = SurfaceBlowingPatch::from_axisym_polyline(
            0,
            &[[0.0, r_wall], [0.5, r_wall], [1.0, r_wall]],
            0.5,
            |_i, _mid, _n, _a| SurfaceThermalBlowingState::blowing_with_enthalpy(t0, mdot_w, h_inj),
        );
        let exact_cyl_area = 2.0 * std::f64::consts::PI * r_wall * 1.0;
        assert!((patch.total_area() - exact_cyl_area).abs() < 1e-12);
        let field = SurfaceThermalBlowingField::from_patches(vec![patch], t0);

        let bcs = BoundaryRegistry::default()
            .with(BoundarySide::XLo, SlipWall)
            .with(BoundarySide::XHi, SlipWall)
            .with(BoundarySide::YLo, AxisSymmetry)
            .with(BoundarySide::YHi, SlipWall)
            .with(BoundarySide::ZLo, SlipWall)
            .with(BoundarySide::ZHi, SlipWall);

        let mut plugin = FieldValuedBlowingIbmPluginFor::<AxisymmetricMesh>::with_field(field);
        plugin.initial_thermal = SolidWallThermal::Adiabatic;

        let mut app = App::new();
        app.add_plugins(CommPlugin)
            .add_plugins(FieldRegistryPlugin)
            .add_plugins(AxisymmetricMeshPlugin::rz(cfg))
            .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_| u_init))
            .add_plugins(IdealGasPlugin)
            .add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc())
            .add_plugins(IntegratorPlugin::euler())
            .add_plugins(StructuredBoundaryPlugin::<AxisymmetricMesh>::new(bcs))
            .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(SolverConfig {
                cfl: 0.25,
                ..SolverConfig::default()
            }))
            .add_plugins(plugin);
        app.prepare();

        let mut ghosts = IbmGhostCells::default();
        let (blow_cells, local_area) = {
            let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let mut mask = reg.expect_mut::<SolidMask>("SolidMask");
            let mut state = reg.expect_mut::<CfdState>("CfdState");
            let [ni, nj, nk] = mesh.dims();
            let ng = mesh.n_ghost();
            for c in 0..mesh.n_cells_total() {
                let cc = mesh.cell_centroid(c);
                mask.solid[c] = cc[1] < r_wall;
                state.u[c] = u_init;
                state.rhs[c] = ConsVar::ZERO;
            }
            for k in 0..nk {
                for j in 0..nj {
                    for i in 0..ni {
                        let c = mesh.idx(i, j, k);
                        if !mask.solid[c] {
                            continue;
                        }
                        let c_up = mesh.idx_raw(i + ng, j + ng + 1, k + ng);
                        if mask.solid[c_up] {
                            continue;
                        }
                        let cc = mesh.cell_centroid(c);
                        let dist = r_wall - cc[1];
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
            }
            build_blowing_surface_cells(
                &*mesh,
                &mask,
                |p| (p[1] - r_wall, [0.0, 1.0, 0.0]),
                |_, _| Some(0),
            )
        };
        assert!(
            (local_area - exact_cyl_area).abs() < 1e-12,
            "axisymmetric Gauss-projected cylinder area {local_area} vs exact {exact_cyl_area}"
        );
        app.add_resource(ghosts);
        app.add_resource(blow_cells);

        let comm = CommResource(Box::new(grass_mpi::SingleProcessComm::new()));
        let sample_bal = |app: &App| {
            let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("state");
            let mask = reg.expect::<SolidMask>("mask");
            let field_res = app.get_resource_ref::<SurfaceThermalBlowingField>().unwrap();
            let bc = app.get_resource_ref::<BlowingSurfaceCells>().unwrap();
            let th = app.get_resource_ref::<SolidWallThermal>().unwrap();
            compute_cfd_mass_balance(
                &*mesh,
                &state,
                &mask,
                &gas,
                &field_res,
                &bc,
                Some(&*th),
                None,
                None,
                Prandtl::AIR,
                &comm,
                MassBalanceConfig::full_domain(),
            )
        };

        let bal0 = sample_bal(&app);
        let expected_vol = std::f64::consts::PI * (1.0_f64 - r_wall * r_wall) * 1.0;
        assert!(
            (bal0.m_fluid_kg - rho0 * expected_vol).abs() / (rho0 * expected_vol) < 1e-12,
            "initial axisymmetric fluid mass {} vs exact {}",
            bal0.m_fluid_kg,
            rho0 * expected_vol
        );

        let mut expected_dm = 0.0_f64;
        let mut expected_de = 0.0_f64;
        for _ in 0..20 {
            let pre_tot = {
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let state = reg.expect::<CfdState>("state");
                let mask = reg.expect::<SolidMask>("mask");
                let field_res = app.get_resource_ref::<SurfaceThermalBlowingField>().unwrap();
                let bc = app.get_resource_ref::<BlowingSurfaceCells>().unwrap();
                let th = app.get_resource_ref::<SolidWallThermal>().unwrap();
                compute_blowing_source_totals(
                    &state,
                    &mask,
                    &gas,
                    &field_res,
                    &bc,
                    Some(&*th),
                    None,
                    None,
                    Prandtl::AIR,
                )
            };
            app.run();
            let dt = app.get_resource_ref::<SolverState>().unwrap().dt;
            expected_dm += dt * pre_tot.mdot_kgs;
            expected_de += dt * pre_tot.edot_w;
        }

        let bal1 = sample_bal(&app);
        let actual_dm = bal1.m_fluid_kg - bal0.m_fluid_kg;
        let actual_de = bal1.e_fluid_j - bal0.e_fluid_j;
        assert!(expected_dm > 1e-5 && actual_dm > 1e-5);
        assert!(
            (actual_dm - expected_dm).abs() / expected_dm < 1e-10,
            "axisymmetric blowing mass conservation failed: actual={actual_dm:.10e}, expected={expected_dm:.10e}"
        );
        assert!(
            (actual_de - expected_de).abs() / expected_de < 1e-10,
            "axisymmetric blowing energy conservation failed: actual={actual_de:.10e}, expected={expected_de:.10e}"
        );
    }
}
