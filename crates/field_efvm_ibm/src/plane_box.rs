//! Analytic planar half-space ([`Plane`]) and axis-aligned box ([`AxisBox`])
//! immersed-boundary geometries.
//!
//! These complement [`crate::Cylinder`] and [`crate::Sphere`] / [`crate::SphereBody`]
//! with flat-surface signed-distance bodies implementing [`crate::Body`] and
//! mesh-generic ghost-cell IBM plugins ([`PlaneIbmPlugin`], [`BoxIbmPlugin`])
//! that work on any [`StructuredMesh`] (including `UniformMesh` and
//! `field_efvm_axisym::AxisymmetricMesh`).

use crate::{
    mark_solid, refresh_mask, refuse_unreachable_samples, Body, IbmGhostCells, IbmGhostInfo,
    MaskConsts, MaskMemory,
};
use field_efvm_state::{ConsVar, SolidMask};
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh, Vec3};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::{Local, Res, ResMut};
use std::marker::PhantomData;

// ─── Plane (half-space) ──────────────────────────────────────────────────────

/// Infinite half-space bounded by a flat plane.
///
/// `point` is any point on the plane and `normal` is the unit outward normal
/// pointing **into the fluid** (`signed_distance > 0` in the fluid, `< 0`
/// inside the solid).
#[derive(Clone, Copy, Debug)]
pub struct Plane {
    pub point: Vec3,
    pub normal: Vec3,
}

impl Plane {
    /// Construct a plane passing through `point` with outward (into-fluid)
    /// normal `normal` (automatically normalized).
    ///
    /// # Panics
    ///
    /// Panics if `normal` has near-zero or non-finite length.
    pub fn new(point: Vec3, normal: Vec3) -> Self {
        let len = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
        assert!(
            len.is_finite() && len > 1e-15,
            "Plane normal must be finite and non-zero, got {normal:?}"
        );
        Self {
            point,
            normal: [normal[0] / len, normal[1] / len, normal[2] / len],
        }
    }

    /// Signed distance to the plane (negative inside the solid, positive in the fluid).
    #[inline]
    pub fn signed_distance(&self, p: Vec3) -> f64 {
        (p[0] - self.point[0]) * self.normal[0]
            + (p[1] - self.point[1]) * self.normal[1]
            + (p[2] - self.point[2]) * self.normal[2]
    }

    /// Outward (into-fluid) unit normal.
    #[inline]
    pub fn normal(&self, _p: Vec3) -> Vec3 {
        self.normal
    }
}

impl Body for Plane {
    #[inline]
    fn signed_distance(&self, p: Vec3) -> f64 {
        Plane::signed_distance(self, p)
    }

    #[inline]
    fn surface_normal(&self, _p: Vec3) -> Vec3 {
        self.normal
    }
}

/// All immersed planes in the domain.
#[derive(Clone, Default, Debug)]
pub struct PlanesResource(pub Vec<Plane>);

// ─── AxisBox (axis-aligned box) ──────────────────────────────────────────────

/// Axis-aligned solid box spanning `[min[d], max[d]]` along each axis `d ∈ {0, 1, 2}`.
///
/// Exact Euclidean signed distance: negative inside the box, zero on its
/// surface, positive outside (exact distance to faces, edges, and corners).
#[derive(Clone, Copy, Debug)]
pub struct AxisBox {
    pub min: Vec3,
    pub max: Vec3,
}

impl AxisBox {
    /// Construct an axis-aligned box with opposite corners `min` and `max`.
    ///
    /// # Panics
    ///
    /// Panics if `min[d] >= max[d]` or any coordinate is non-finite.
    pub fn new(min: Vec3, max: Vec3) -> Self {
        for d in 0..3 {
            assert!(
                min[d].is_finite() && max[d].is_finite() && min[d] < max[d],
                "AxisBox requires finite min[d] < max[d] on axis {d}, got min={min:?}, max={max:?}"
            );
        }
        Self { min, max }
    }

    /// Signed distance to the box surface (negative inside, positive outside).
    #[inline]
    pub fn signed_distance(&self, p: Vec3) -> f64 {
        let mut q = [0.0; 3];
        for d in 0..3 {
            let c = 0.5 * (self.min[d] + self.max[d]);
            let h = 0.5 * (self.max[d] - self.min[d]);
            q[d] = (p[d] - c).abs() - h;
        }
        let ox = q[0].max(0.0);
        let oy = q[1].max(0.0);
        let oz = q[2].max(0.0);
        let outside = (ox * ox + oy * oy + oz * oz).sqrt();
        let inside = q[0].max(q[1]).max(q[2]).min(0.0);
        outside + inside
    }

    /// Outward (into-fluid) unit normal at the surface projection of `p`.
    #[inline]
    pub fn normal(&self, p: Vec3) -> Vec3 {
        let mut rel = [0.0; 3];
        let mut q = [0.0; 3];
        for d in 0..3 {
            let c = 0.5 * (self.min[d] + self.max[d]);
            let h = 0.5 * (self.max[d] - self.min[d]);
            rel[d] = p[d] - c;
            q[d] = rel[d].abs() - h;
        }
        let ox = q[0].max(0.0);
        let oy = q[1].max(0.0);
        let oz = q[2].max(0.0);
        let out_len = (ox * ox + oy * oy + oz * oz).sqrt();
        if out_len > 1e-15 {
            let sx = if rel[0] >= 0.0 { 1.0 } else { -1.0 };
            let sy = if rel[1] >= 0.0 { 1.0 } else { -1.0 };
            let sz = if rel[2] >= 0.0 { 1.0 } else { -1.0 };
            return [sx * ox / out_len, sy * oy / out_len, sz * oz / out_len];
        }
        // Inside or on a face: outward normal of the nearest face (largest q[d]).
        let mut best_d = 0usize;
        if q[1] > q[best_d] {
            best_d = 1;
        }
        if q[2] > q[best_d] {
            best_d = 2;
        }
        let mut n = [0.0; 3];
        n[best_d] = if rel[best_d] >= 0.0 { 1.0 } else { -1.0 };
        n
    }
}

impl Body for AxisBox {
    #[inline]
    fn signed_distance(&self, p: Vec3) -> f64 {
        AxisBox::signed_distance(self, p)
    }

    #[inline]
    fn surface_normal(&self, p: Vec3) -> Vec3 {
        AxisBox::normal(self, p)
    }
}

/// All immersed axis-aligned boxes in the domain.
#[derive(Clone, Default, Debug)]
pub struct BoxesResource(pub Vec<AxisBox>);

// ─── Generic mask & ghost systems ────────────────────────────────────────────

/// Whether `x` is inside any of `bodies`.
pub(crate) fn inside_any<B: Body>(bodies: &[B], x: Vec3) -> bool {
    bodies.iter().any(|b| b.signed_distance(x) < 0.0)
}

pub(crate) fn compute_body_ghosts<M: StructuredMesh, B: Body>(
    mesh: &M,
    reg: &FieldRegistry,
    bodies: &[B],
    ghosts: &mut IbmGhostCells,
) {
    ghosts.cells.clear();
    if bodies.is_empty() {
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
                    continue;
                }
                let cc = mesh.cell_centroid(c);
                let mut best_abs = f64::MAX;
                let mut best_signed = 0.0;
                let mut best_normal = [1.0, 0.0, 0.0];
                let mut best_body = 0u32;
                for (bid, body) in bodies.iter().enumerate() {
                    let s = body.signed_distance(cc);
                    if s.abs() < best_abs {
                        best_abs = s.abs();
                        best_signed = s;
                        best_normal = body.surface_normal(cc);
                        best_body = bid as u32;
                    }
                }
                let push = 2.0 * (-best_signed);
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

fn mark_planes<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    planes: Res<PlanesResource>,
) {
    mark_solid(&*mesh, &reg, &comm, false, |x| inside_any(&planes.0, x));
}

/// `PreHalo`: [`refresh_mask`] for owned cells only. Physical-boundary ghosts stay
/// fluid, so on a one-cell-thick mesh every solid cell is a ghost cell.
fn refresh_plane_mask<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    planes: Res<PlanesResource>,
    consts: Res<MaskConsts>,
    mut memory: Local<MaskMemory>,
) {
    refresh_mask(&*mesh, &reg, &comm, &consts, &mut memory, false, |x| inside_any(&planes.0, x));
}

fn compute_plane_ghosts<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    planes: Res<PlanesResource>,
    mut ghosts: ResMut<IbmGhostCells>,
) {
    compute_body_ghosts(&*mesh, &reg, &planes.0, &mut ghosts);
}

fn mark_boxes<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    boxes: Res<BoxesResource>,
) {
    mark_solid(&*mesh, &reg, &comm, false, |x| inside_any(&boxes.0, x));
}

/// `PreHalo`: [`refresh_mask`] for owned cells only. Physical-boundary ghosts stay
/// fluid, so on a one-cell-thick mesh every solid cell is a ghost cell.
fn refresh_box_mask<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    boxes: Res<BoxesResource>,
    consts: Res<MaskConsts>,
    mut memory: Local<MaskMemory>,
) {
    refresh_mask(&*mesh, &reg, &comm, &consts, &mut memory, false, |x| inside_any(&boxes.0, x));
}

fn compute_box_ghosts<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    boxes: Res<BoxesResource>,
    mut ghosts: ResMut<IbmGhostCells>,
) {
    compute_body_ghosts(&*mesh, &reg, &boxes.0, &mut ghosts);
}

// ─── Plugins ─────────────────────────────────────────────────────────────────

/// Installs one or more immersed [`Plane`] half-spaces and their mask/ghost
/// refresh systems on any [`StructuredMesh`] `M`.
///
/// # Several ranks
/// Solid cells in the layer next to a domain boundary are mirrored however deep they
/// lie, and those mirrors enter the MUSCL slopes at the wall and the CFL step. If the
/// image point of one is past its rank's halo, the run panics at setup rather than
/// give a result that depends on the rank count. On a mesh one cell thick every solid
/// cell is in that layer. At a fixed step only the mirrors next to a wall cell matter,
/// and only to MUSCL.
pub struct PlaneIbmPlugin<M: StructuredMesh> {
    planes: Vec<Plane>,
    freestream: ConsVar,
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> PlaneIbmPlugin<M> {
    /// One immersed plane in a `freestream` state.
    pub fn new(plane: Plane, freestream: ConsVar) -> Self {
        Self {
            planes: vec![plane],
            freestream,
            _marker: PhantomData,
        }
    }

    /// Multiple immersed planes in a `freestream` state.
    pub fn with_planes(planes: Vec<Plane>, freestream: ConsVar) -> Self {
        Self {
            planes,
            freestream,
            _marker: PhantomData,
        }
    }
}

impl<M: StructuredMesh> Plugin for PlaneIbmPlugin<M> {
    fn build(&self, app: &mut App) {
        let fs = self.freestream;
        let stagnant = ConsVar::new(fs.rho, 0.0, 0.0, 0.0, fs.rho_e - fs.kinetic_energy());
        app.add_resource(PlanesResource(self.planes.clone()));
        app.add_resource(MaskConsts { stagnant, ambient: fs });
        app.add_setup_system(mark_planes::<M>, ScheduleSetupSet::PostSetup);
        app.add_setup_system(compute_plane_ghosts::<M>, ScheduleSetupSet::PostSetup);
        app.add_setup_system(refuse_unreachable_samples::<M>, ScheduleSetupSet::PostSetup);
        app.add_update_system(refresh_plane_mask::<M>, MeshScheduleSet::PreHalo);
        app.add_update_system(compute_plane_ghosts::<M>, MeshScheduleSet::PreHalo);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["plane_ibm"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell", "mesh"]
    }
}

/// Installs one or more immersed [`AxisBox`] bodies and their mask/ghost
/// refresh systems on any [`StructuredMesh`] `M`.
///
/// On several ranks, a box that reaches a domain boundary has the limitation
/// described at [`PlaneIbmPlugin`]. The same box as a [`MeshIbmPlugin`](crate::MeshIbmPlugin)
/// body mirrors no deep cells.
pub struct BoxIbmPlugin<M: StructuredMesh> {
    boxes: Vec<AxisBox>,
    freestream: ConsVar,
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> BoxIbmPlugin<M> {
    /// One immersed axis-aligned box in a `freestream` state.
    pub fn new(b: AxisBox, freestream: ConsVar) -> Self {
        Self {
            boxes: vec![b],
            freestream,
            _marker: PhantomData,
        }
    }

    /// Multiple immersed axis-aligned boxes in a `freestream` state.
    pub fn with_boxes(boxes: Vec<AxisBox>, freestream: ConsVar) -> Self {
        Self {
            boxes,
            freestream,
            _marker: PhantomData,
        }
    }
}

impl<M: StructuredMesh> Plugin for BoxIbmPlugin<M> {
    fn build(&self, app: &mut App) {
        let fs = self.freestream;
        let stagnant = ConsVar::new(fs.rho, 0.0, 0.0, 0.0, fs.rho_e - fs.kinetic_energy());
        app.add_resource(BoxesResource(self.boxes.clone()));
        app.add_resource(MaskConsts { stagnant, ambient: fs });
        app.add_setup_system(mark_boxes::<M>, ScheduleSetupSet::PostSetup);
        app.add_setup_system(compute_box_ghosts::<M>, ScheduleSetupSet::PostSetup);
        app.add_setup_system(refuse_unreachable_samples::<M>, ScheduleSetupSet::PostSetup);
        app.add_update_system(refresh_box_mask::<M>, MeshScheduleSet::PreHalo);
        app.add_update_system(compute_box_ghosts::<M>, MeshScheduleSet::PreHalo);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["box_ibm"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell", "mesh"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CutCellMetrics, GhostCellIbmPluginFor, SolidWallVelocity};
    use field_efvm_eos::{Eos, IdealGas};
    use field_efvm_state::{CfdState, PrimVar};
    use field_core::{FieldDefaultPlugins, UniformMesh, UniformMeshConfig};

    #[test]
    fn plane_signed_distance_and_normal() {
        let _mpi = cfd_test_harness::serialize_mpi();
        // Plate at x = 2.0, fluid in x < 2.0 -> outward normal is (-1, 0, 0).
        let p = Plane::new([2.0, 0.0, 0.0], [-3.0, 0.0, 0.0]);
        assert!((p.normal([0.0, 0.0, 0.0])[0] + 1.0).abs() < 1e-14);
        assert!((p.signed_distance([1.25, 5.0, -2.0]) - 0.75).abs() < 1e-14);
        assert!(p.signed_distance([2.0, 1.0, 1.0]).abs() < 1e-14);
        assert!((p.signed_distance([2.5, -3.0, 4.0]) + 0.5).abs() < 1e-14);

        // Tilted plane through origin with normal (1, 1, 0) / sqrt(2).
        let tilted = Plane::new([0.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
        let inv_s2 = std::f64::consts::FRAC_1_SQRT_2;
        assert!((tilted.signed_distance([1.0, 1.0, 0.0]) - 2.0_f64.sqrt()).abs() < 1e-14);
        assert!((tilted.surface_normal([5.0, 0.0, 0.0])[0] - inv_s2).abs() < 1e-14);
    }

    #[test]
    fn axis_box_signed_distance_and_normal_every_region() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let b = AxisBox::new([1.0, -2.0, 0.0], [3.0, 2.0, 4.0]);
        // Center: half-extents are (1, 2, 2), nearest faces are x = 1 and x = 3 -> phi = -1.
        assert!((b.signed_distance([2.0, 0.0, 2.0]) + 1.0).abs() < 1e-14);
        // Inside near +x face:
        assert!((b.signed_distance([2.8, 0.0, 2.0]) + 0.2).abs() < 1e-14);
        assert_eq!(b.normal([2.8, 0.0, 2.0]), [1.0, 0.0, 0.0]);
        // Inside near -y face:
        assert!((b.signed_distance([2.0, -1.75, 2.0]) + 0.25).abs() < 1e-14);
        assert_eq!(b.normal([2.0, -1.75, 2.0]), [0.0, -1.0, 0.0]);
        // On +z face:
        assert!(b.signed_distance([2.0, 0.0, 4.0]).abs() < 1e-14);
        // Outside face-adjacent (+x):
        assert!((b.signed_distance([4.5, 0.0, 2.0]) - 1.5).abs() < 1e-14);
        assert_eq!(b.normal([4.5, 0.0, 2.0]), [1.0, 0.0, 0.0]);
        // Outside edge-adjacent (+x, +y):
        let d_edge = b.signed_distance([6.0, 6.0, 2.0]);
        assert!((d_edge - 5.0).abs() < 1e-14);
        let n_edge = b.normal([6.0, 6.0, 2.0]);
        assert!((n_edge[0] - 0.6).abs() < 1e-14 && (n_edge[1] - 0.8).abs() < 1e-14 && n_edge[2] == 0.0);
        // Outside corner-adjacent (-x, -y, -z):
        let d_corner = b.signed_distance([0.0, -4.0, -2.0]);
        assert!((d_corner - 3.0).abs() < 1e-14);
    }

    #[test]
    fn plane_and_box_work_with_cutcell_metrics() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let plane = Plane::new([0.5, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        let geom = vec![([0.25, 0.5, 0.5], [0.5, 1.0, 1.0]), ([0.75, 0.5, 0.5], [0.5, 1.0, 1.0])];
        let m = CutCellMetrics::compute(&geom, &plane);
        assert!((m.alpha_v[0] - 1.0).abs() < 1e-12);
        assert!(m.alpha_v[1].abs() < 1e-12);

        let b = AxisBox::new([0.5, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let mb = CutCellMetrics::compute(&geom, &b);
        assert!((mb.alpha_v[0] - 1.0).abs() < 1e-12);
        assert!(mb.alpha_v[1].abs() < 1e-12);
    }

    #[test]
    fn plane_ibm_slip_wall_reflects_only_normal_velocity() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let cfg = UniformMeshConfig {
            nx: 4,
            ny: 2,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.0, 0.5, 0.25],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        // Fluid in x < 0.5 (i = 0, 1), solid plate in x >= 0.5 (i = 2, 3).
        let plate = Plane::new([0.5, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        let p0 = 101325.0;
        let t0 = 300.0;
        let rho0 = p0 / (gas.r_gas * t0);
        let init_prim = PrimVar::new(rho0, 120.0, 45.0, -10.0, p0, t0);
        let init_cons = gas.prim_to_cons(&init_prim);

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(move |_| init_cons))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(GhostCellIbmPluginFor::<UniformMesh>::new().with_slip())
            .add_plugins(PlaneIbmPlugin::<UniformMesh>::new(plate, init_cons));
        app.prepare();
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mask = reg.expect::<SolidMask>("SolidMask");
        let state = reg.expect::<CfdState>("CfdState");
        assert!(!mask.solid[mesh.idx(1, 0, 0)]);
        assert!(mask.solid[mesh.idx(2, 0, 0)]);
        assert!(mask.solid[mesh.idx(3, 0, 0)]);

        let ghost_prim = gas.cons_to_prim(&state.u[mesh.idx(2, 0, 0)]);
        // Slip wall at x = 0.5 with normal (-1, 0, 0): u_x negated, u_y and u_z preserved!
        assert!((ghost_prim.u + 120.0).abs() < 1e-9, "expected u=-120, got {}", ghost_prim.u);
        assert!((ghost_prim.v - 45.0).abs() < 1e-9, "expected v=45, got {}", ghost_prim.v);
        assert!((ghost_prim.w + 10.0).abs() < 1e-9, "expected w=-10, got {}", ghost_prim.w);
        assert!((ghost_prim.p - p0).abs() < 1e-6);
        assert!((ghost_prim.rho - rho0).abs() < 1e-9);
        assert_eq!(*app.get_resource_ref::<SolidWallVelocity>().unwrap(), SolidWallVelocity::Slip);
    }

    #[test]
    fn box_ibm_masks_cells_and_builds_ghosts() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let gas = IdealGas::air();
        let cfg = UniformMeshConfig {
            nx: 6,
            ny: 6,
            nz: 1,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [6.0, 6.0, 1.0],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let b = AxisBox::new([2.0, 2.0, -1.0], [4.0, 4.0, 2.0]);
        let p0 = 101325.0;
        let t0 = 300.0;
        let rho0 = p0 / (gas.r_gas * t0);
        let fs = gas.prim_to_cons(&PrimVar::new(rho0, 10.0, 0.0, 0.0, p0, t0));

        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(move |_| fs))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(GhostCellIbmPluginFor::<UniformMesh>::new())
            .add_plugins(BoxIbmPlugin::<UniformMesh>::new(b, fs));
        app.prepare();
        app.run();

        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mask = reg.expect::<SolidMask>("SolidMask");
        let ghosts = app.get_resource_ref::<IbmGhostCells>().unwrap();
        // 2x2 interior cells (i,j in {2,3}) lie inside [2,4]x[2,4]; all 4 are adjacent to fluid.
        let mut solid_count = 0usize;
        for j in 0..6 {
            for i in 0..6 {
                if mask.solid[mesh.idx(i, j, 0)] {
                    solid_count += 1;
                }
            }
        }
        assert_eq!(solid_count, 4);
        assert_eq!(ghosts.cells.len(), 4);
    }
}
