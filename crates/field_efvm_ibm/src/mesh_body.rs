//! Arbitrary closed triangulated surfaces (STL) as immersed bodies.
//!
//! [`field_geom::MeshSdf`] is FIELD's BVH-accelerated exact signed-distance
//! evaluator for a watertight triangle mesh (Bærentzen & Aanæs 2005
//! angle-weighted pseudonormal sign, Ericson 2005 §5.1.5 closest point). It uses
//! the same sign convention as [`Body`] (negative inside the solid, positive in
//! the fluid) and plain `[f64; 3]` points, so this module only has to:
//!
//! - implement [`Body`] for [`MeshSdf`] — which makes any closed STL usable by
//!   the cut-cell metrics ([`crate::CutCellMetrics::compute`]) with no change to
//!   that code. The surface normal is taken from the SDF query (the exact
//!   gradient `(p − c)/|p − c|`, pseudonormal on the surface) instead of the
//!   trait's finite-difference default, which would cost four BVH queries and be
//!   ill-conditioned across mesh edges;
//! - wrap it in a cheap-to-clone [`MeshBody`] that refuses meshes the
//!   pseudonormal sign test is not valid for (open, non-manifold, or
//!   inside-out), and loads STL files;
//! - provide [`MeshIbmPlugin`], the sharp-interface ghost-cell counterpart of
//!   [`crate::BoxIbmPlugin`] on any [`StructuredMesh`], built on the same
//!   generic mask/ghost systems the analytic plane and box bodies use. Unlike
//!   plane/box it also classifies halo cells from the geometry (as
//!   `CylinderIbmPlugin` does), so on a one-cell-thick 2-D mesh a buried solid
//!   cell is not mistaken for a ghost cell because its z-halo neighbour was
//!   left fluid.
//!
//! Because `MeshSdf` is an exact Euclidean (1-Lipschitz) distance, the
//! `|φ| ≥ half-diagonal` uniform-cell early-out in
//! [`crate::CutCellMetrics::compute`] stays exact for mesh bodies.
//!
//! Parity with the analytic bodies is checked in this module's tests against
//! rigorous, mesh-derived bounds: a faceted sphere/cylinder lies inside the
//! analytic one within a sagitta `δ`, so `|φ_mesh − φ_analytic| ≤ δ` everywhere,
//! and every cut-cell / ghost-cell difference must be explained by points
//! within `δ` of the analytic surface.

use crate::plane_box::{compute_body_ghosts, inside_any};
use crate::{
    mark_solid, refresh_mask, refuse_unreachable_samples, Body, IbmGhostCells, MaskConsts,
    MaskMemory,
};
use field_core::{FieldRegistry, MeshScheduleSet, StructuredMesh, Vec3};
use field_efvm_state::ConsVar;
use field_geom::{MeshSdf, SignedDistanceField, StlError, TopologyReport, TriangleMesh};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::{Local, Res, ResMut};
use std::marker::PhantomData;
use std::path::Path;
use std::sync::Arc;

impl Body for MeshSdf {
    #[inline]
    fn signed_distance(&self, p: Vec3) -> f64 {
        SignedDistanceField::signed_distance(self, p)
    }

    /// Exact SDF gradient from the closest-point query (pseudonormal on the
    /// surface), not the trait's finite-difference default.
    #[inline]
    fn surface_normal(&self, p: Vec3) -> Vec3 {
        self.query(p).normal
    }
}

/// Why a triangle mesh was rejected as an immersed body.
#[derive(Debug)]
pub enum MeshBodyError {
    /// The STL file could not be read or parsed.
    Stl(StlError),
    /// The mesh has no triangles.
    Empty,
    /// The mesh is not a closed, consistently oriented 2-manifold, so the
    /// pseudonormal inside/outside test is not valid. Carries the diagnostics.
    NotWatertight(TopologyReport),
    /// The mesh is closed but its signed volume is not positive: the triangle
    /// winding is inward, which would put the fluid inside the body.
    InsideOut(TopologyReport),
}

impl std::fmt::Display for MeshBodyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            MeshBodyError::Stl(e) => write!(f, "STL read failed: {e}"),
            MeshBodyError::Empty => write!(f, "immersed-body mesh has no triangles"),
            MeshBodyError::NotWatertight(r) => write!(
                f,
                "immersed-body mesh is not watertight: {} boundary edges, {} non-manifold edges, \
                 {} flipped edges, {} degenerate triangles",
                r.boundary_edges, r.non_manifold_edges, r.flipped_edges, r.degenerate_triangles
            ),
            MeshBodyError::InsideOut(r) => write!(
                f,
                "immersed-body mesh is inside-out (signed volume {} <= 0); flip its winding",
                r.signed_volume
            ),
        }
    }
}

impl std::error::Error for MeshBodyError {}

impl From<StlError> for MeshBodyError {
    fn from(e: StlError) -> Self {
        MeshBodyError::Stl(e)
    }
}

/// A closed triangulated solid body: a shared, validated [`MeshSdf`].
///
/// Cloning is an `Arc` bump, so the BVH is built once and shared between the
/// ghost-cell resource and any cut-cell / diagnostic consumer.
#[derive(Clone, Debug)]
pub struct MeshBody {
    sdf: Arc<MeshSdf>,
}

impl MeshBody {
    /// Validate `mesh` (watertight, outward-oriented) and build its BVH SDF.
    pub fn from_mesh(mesh: &TriangleMesh) -> Result<Self, MeshBodyError> {
        if mesh.triangle_count() == 0 {
            return Err(MeshBodyError::Empty);
        }
        let report = mesh.topology_report();
        if !report.is_watertight() {
            return Err(MeshBodyError::NotWatertight(report));
        }
        if report.signed_volume <= 0.0 {
            return Err(MeshBodyError::InsideOut(report));
        }
        let sdf = MeshSdf::from_mesh(mesh).map_err(|_| MeshBodyError::Empty)?;
        Ok(Self { sdf: Arc::new(sdf) })
    }

    /// Load a binary or ASCII STL file (format auto-detected) as a body.
    pub fn from_stl_file(path: impl AsRef<Path>) -> Result<Self, MeshBodyError> {
        Self::from_mesh(&field_geom::read_stl_file(path)?)
    }

    /// Parse in-memory binary or ASCII STL bytes as a body.
    pub fn from_stl_bytes(bytes: &[u8]) -> Result<Self, MeshBodyError> {
        Self::from_mesh(&field_geom::read_stl_bytes(bytes)?)
    }

    /// The underlying signed-distance evaluator.
    pub fn sdf(&self) -> &MeshSdf {
        &self.sdf
    }

    /// Enclosed volume of the triangulated solid (divergence theorem).
    pub fn volume(&self) -> f64 {
        self.sdf.topology().signed_volume
    }
}

impl Body for MeshBody {
    #[inline]
    fn signed_distance(&self, p: Vec3) -> f64 {
        SignedDistanceField::signed_distance(&*self.sdf, p)
    }

    #[inline]
    fn surface_normal(&self, p: Vec3) -> Vec3 {
        self.sdf.query(p).normal
    }
}

/// All immersed triangulated bodies in the domain.
#[derive(Clone, Default, Debug)]
pub struct MeshBodiesResource(pub Vec<MeshBody>);

fn mark_meshes<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    bodies: Res<MeshBodiesResource>,
) {
    mark_solid(&*mesh, &reg, &comm, true, |x| inside_any(&bodies.0, x));
}

fn refresh_mesh_mask<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    bodies: Res<MeshBodiesResource>,
    consts: Res<MaskConsts>,
    mut memory: Local<MaskMemory>,
) {
    refresh_mask(&*mesh, &reg, &comm, &consts, &mut memory, true, |x| inside_any(&bodies.0, x));
}

fn compute_mesh_ghosts<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    bodies: Res<MeshBodiesResource>,
    mut ghosts: ResMut<IbmGhostCells>,
) {
    compute_body_ghosts(&*mesh, &reg, &bodies.0, &mut ghosts);
}

/// Installs one or more static triangulated [`MeshBody`] solids and their
/// ghost-cell mask/ghost refresh systems on any [`StructuredMesh`] `M`.
///
/// Requires a ghost-cell IBM plugin (e.g. [`crate::GhostCellIbmPluginFor`]),
/// exactly like [`crate::BoxIbmPlugin`]. Bodies are stationary (zero wall
/// velocity).
pub struct MeshIbmPlugin<M: StructuredMesh> {
    bodies: Vec<MeshBody>,
    freestream: ConsVar,
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> MeshIbmPlugin<M> {
    /// One immersed triangulated body in a `freestream` state.
    pub fn new(body: MeshBody, freestream: ConsVar) -> Self {
        Self::with_bodies(vec![body], freestream)
    }

    /// Multiple immersed triangulated bodies in a `freestream` state.
    pub fn with_bodies(bodies: Vec<MeshBody>, freestream: ConsVar) -> Self {
        Self { bodies, freestream, _marker: PhantomData }
    }
}

impl<M: StructuredMesh> Plugin for MeshIbmPlugin<M> {
    fn build(&self, app: &mut App) {
        let fs = self.freestream;
        let stagnant = ConsVar::new(fs.rho, 0.0, 0.0, 0.0, fs.rho_e - fs.kinetic_energy());
        app.add_resource(MeshBodiesResource(self.bodies.clone()));
        app.add_resource(MaskConsts { stagnant, ambient: fs });
        app.add_setup_system(mark_meshes::<M>, ScheduleSetupSet::PostSetup);
        app.add_setup_system(compute_mesh_ghosts::<M>, ScheduleSetupSet::PostSetup);
        app.add_setup_system(refuse_unreachable_samples::<M>, ScheduleSetupSet::PostSetup);
        app.add_update_system(refresh_mesh_mask::<M>, MeshScheduleSet::PreHalo);
        app.add_update_system(compute_mesh_ghosts::<M>, MeshScheduleSet::PreHalo);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["mesh_ibm"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["ibm_ghost_cell", "mesh"]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        AxisBox, BoxIbmPlugin, CutCellMetrics, Cylinder, CylinderIbmPlugin, GhostCellIbmPluginFor,
        IbmGhostInfo, Sphere, SphereBody, SphereIbmPlugin,
    };
    use field_core::{FieldDefaultPlugins, FvMesh, UniformMesh, UniformMeshConfig};
    use field_efvm_eos::{Eos, IdealGas};
    use field_efvm_state::{PrimVar, SolidMask};
    use field_geom::{box_mesh, cylinder_mesh, icosphere_mesh};
    use std::collections::HashMap;

    // ── helpers ──────────────────────────────────────────────────────────────

    /// Interior cells as (index, centroid, solid?) plus the ghost-cell list.
    type IbmSnapshot = (Vec<(usize, Vec3, bool)>, HashMap<usize, IbmGhostInfo>);

    /// Deterministic LCG in [0,1) so the sample cloud is reproducible.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
        fn point(&mut self, lo: Vec3, hi: Vec3) -> Vec3 {
            [
                lo[0] + (hi[0] - lo[0]) * self.next(),
                lo[1] + (hi[1] - lo[1]) * self.next(),
                lo[2] + (hi[2] - lo[2]) * self.next(),
            ]
        }
    }

    fn sub(a: Vec3, b: Vec3) -> Vec3 {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }
    fn dot(a: Vec3, b: Vec3) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }
    fn norm(a: Vec3) -> f64 {
        dot(a, a).sqrt()
    }
    fn cross(a: Vec3, b: Vec3) -> Vec3 {
        [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    }

    /// Sagitta of an inscribed triangulation: `R − min_t dist(O, plane_t)`.
    /// For a mesh whose vertices lie on a sphere of radius `R` about `O` (and
    /// whose faces contain their circumcentre, true for the icosphere), the
    /// mesh lies in the shell `[R − δ, R]`, so its Hausdorff distance to the
    /// sphere is `≤ δ` and `|φ_mesh − φ_sphere| ≤ δ` pointwise.
    fn sphere_sagitta(mesh: &TriangleMesh, o: Vec3, r: f64) -> f64 {
        let mut min_d = f64::MAX;
        for t in 0..mesh.triangle_count() {
            let [a, b, c] = mesh.triangle_vertices(t);
            for v in [a, b, c] {
                assert!((norm(sub(v, o)) - r).abs() < 1e-12 * r, "vertex not on sphere");
            }
            let n = cross(sub(b, a), sub(c, a));
            let d = dot(n, sub(a, o)).abs() / norm(n);
            min_d = min_d.min(d);
        }
        r - min_d
    }

    /// Rigorous bound on the angle between the mesh SDF gradient and the
    /// analytic radial normal at a point a distance `a` from the centre/axis,
    /// for an inscribed mesh in the shell `[R − δ, R]` (law of cosines in the
    /// triangle centre / p / closest mesh point; see module docs). Returns the
    /// bound on `|n_mesh − n_analytic|` (chord of that angle, ≤ 2).
    fn normal_chord_bound(r: f64, delta: f64, a: f64, phi_mesh: f64) -> f64 {
        let b = phi_mesh.abs();
        let cos = if a > r {
            // outside: |c_m − O| ≤ R
            (a * a + b * b - r * r) / (2.0 * a * b)
        } else {
            // inside: |c_m − O| ≥ R − δ
            ((r - delta) * (r - delta) - a * a - b * b) / (2.0 * a * b)
        };
        let cos = cos.clamp(-1.0, 1.0);
        (2.0 * (1.0 - cos)).sqrt()
    }

    fn air_fs() -> (IdealGas, ConsVar) {
        let gas = IdealGas::air();
        let p0 = 101325.0;
        let t0 = 300.0;
        let rho0 = p0 / (gas.r_gas * t0);
        let fs = gas.prim_to_cons(&PrimVar::new(rho0, 10.0, 0.0, 0.0, p0, t0));
        (gas, fs)
    }

    /// Run setup once and return (interior-cell centroid, solid?) and the ghost list.
    fn run_ibm(
        cfg: UniformMeshConfig,
        fs: ConsVar,
        install: impl FnOnce(&mut App),
    ) -> IbmSnapshot {
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins { mesh: cfg })
            .add_plugins(field_efvm_solver::CfdStatePlugin::new(move |_| fs))
            .add_plugins(field_efvm_solver::IdealGasPlugin)
            .add_plugins(GhostCellIbmPluginFor::<UniformMesh>::new());
        install(&mut app);
        app.prepare();
        app.run();
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mask = reg.expect::<SolidMask>("SolidMask");
        let [ni, nj, nk] = mesh.dims();
        let mut cells = Vec::new();
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    cells.push((c, mesh.cell_centroid(c), mask.solid[c]));
                }
            }
        }
        let ghosts = app.get_resource_ref::<IbmGhostCells>().unwrap();
        let map = ghosts.cells.iter().copied().collect();
        (cells, map)
    }

    /// Compare two ghost-cell IBM setups for an inscribed faceted body.
    /// `phi_a(p)` is the analytic SDF, `radial(p)` the distance from the
    /// centre/axis, `h` the largest cell diagonal half-width to a face neighbour.
    #[allow(clippy::too_many_arguments)]
    fn assert_ghost_parity(
        name: &str,
        analytic: &IbmSnapshot,
        faceted: &IbmSnapshot,
        phi_a: &dyn Fn(Vec3) -> f64,
        radial: &dyn Fn(Vec3) -> f64,
        r: f64,
        delta: f64,
        h: f64,
    ) {
        let mut n_solid = 0usize;
        let mut mask_diff = 0usize;
        for (&(ca, cc, sa), &(cm, _, sm)) in analytic.0.iter().zip(&faceted.0) {
            assert_eq!(ca, cm);
            n_solid += sa as usize;
            if sa != sm {
                mask_diff += 1;
                // A sign flip of the cell centre needs |φ_a| ≤ |φ_m − φ_a| ≤ δ.
                assert!(
                    phi_a(cc).abs() <= delta * (1.0 + 1e-9),
                    "{name}: mask differs at {cc:?} with |phi_a| = {} > delta = {delta}",
                    phi_a(cc).abs()
                );
            }
        }
        assert!(n_solid > 0, "{name}: body masked no cells");

        let mut common = 0usize;
        let mut max_img = 0.0f64;
        for (c, ga) in &analytic.1 {
            match faceted.1.get(c) {
                Some(gm) => {
                    common += 1;
                    // image = cc − 2 φ n, so |Δimage| ≤ 2(|Δφ| + |φ_a||Δn|).
                    let cc = ga.cell_center;
                    let pa = phi_a(cc);
                    // φ_m recovered from the mesh ghost's own image point.
                    let phi_m = -0.5 * dot(sub(gm.image_point, cc), gm.normal);
                    let chord = normal_chord_bound(r, delta, radial(cc), phi_m);
                    let bound = 2.0 * ((phi_m - pa).abs() + pa.abs() * chord);
                    let d = norm(sub(gm.image_point, ga.image_point));
                    max_img = max_img.max(d);
                    assert!(
                        (phi_m - pa).abs() <= delta * (1.0 + 1e-9) + 1e-12,
                        "{name}: ghost phi mismatch {} > delta {delta}",
                        (phi_m - pa).abs()
                    );
                    assert!(
                        d <= bound * (1.0 + 1e-9) + 1e-12,
                        "{name}: image point differs by {d} > bound {bound} at {cc:?}"
                    );
                }
                None => {
                    // Ghost status depends on the cell and its face neighbours'
                    // masks; one of them flipped, so |φ_a(cc)| ≤ δ + h.
                    assert!(
                        phi_a(ga.cell_center).abs() <= delta + h,
                        "{name}: analytic-only ghost far from surface at {:?}",
                        ga.cell_center
                    );
                }
            }
        }
        for (c, gm) in &faceted.1 {
            if !analytic.1.contains_key(c) {
                assert!(
                    phi_a(gm.cell_center).abs() <= delta + h,
                    "{name}: mesh-only ghost far from surface at {:?}",
                    gm.cell_center
                );
            }
        }
        assert!(common > 0);
        let n_ghost_a = analytic.1.len();
        let n_ghost_m = faceted.1.len();
        eprintln!(
            "{name}: delta={delta:.3e} solid={n_solid} mask_diff={mask_diff} ghosts analytic={n_ghost_a} \
             mesh={n_ghost_m} common={common} max|d image|={max_img:.3e}"
        );
    }

    // ── tests ────────────────────────────────────────────────────────────────

    #[test]
    fn mesh_body_rejects_open_and_inside_out_meshes() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let closed = icosphere_mesh([0.0; 3], 1.0, 1);
        assert!(MeshBody::from_mesh(&closed).is_ok());

        let mut flipped = closed.clone();
        flipped.flip_winding();
        assert!(matches!(MeshBody::from_mesh(&flipped), Err(MeshBodyError::InsideOut(_))));

        let mut tris: Vec<[Vec3; 3]> =
            (0..closed.triangle_count()).map(|t| closed.triangle_vertices(t)).collect();
        tris.pop();
        let open = TriangleMesh::from_triangles(&tris);
        assert!(matches!(MeshBody::from_mesh(&open), Err(MeshBodyError::NotWatertight(_))));

        assert!(matches!(MeshBody::from_stl_bytes(b""), Err(MeshBodyError::Stl(_))));
    }

    #[test]
    fn stl_round_trip_gives_identical_sdf() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let mesh = icosphere_mesh([0.3, -0.2, 0.1], 0.7, 3);
        let direct = MeshBody::from_mesh(&mesh).unwrap();
        let bin = MeshBody::from_stl_bytes(&field_geom::to_binary_stl(&mesh, "ibm")).unwrap();
        let asc = MeshBody::from_stl_bytes(field_geom::to_ascii_stl(&mesh, "ibm").as_bytes()).unwrap();
        let mut rng = Lcg(7);
        for _ in 0..2000 {
            let p = rng.point([-1.0; 3], [1.5; 3]);
            let d = Body::signed_distance(&direct, p);
            // Binary STL stores f32, so its SDF differs by O(f32 eps · |x|).
            assert!((Body::signed_distance(&bin, p) - d).abs() < 1e-6);
            assert!((Body::signed_distance(&asc, p) - d).abs() < 1e-6);
        }
        // Also via a real file on disk.
        let dir = std::env::var_os("CARGO_TARGET_TMPDIR")
            .map(std::path::PathBuf::from)
            .unwrap_or_else(std::env::temp_dir);
        let path = dir.join("field_efvm_ibm_mesh_body_roundtrip.stl");
        field_geom::write_binary_stl(&mesh, "ibm", &mut std::fs::File::create(&path).unwrap()).unwrap();
        let file = MeshBody::from_stl_file(&path).unwrap();
        assert!((file.volume() - direct.volume()).abs() < 1e-6);
        let _ = std::fs::remove_file(&path);
    }

    /// Box: a 12-triangle mesh is the exact box, so the mesh SDF must match the
    /// analytic `AxisBox` SDF to round-off everywhere (inside, faces, edges, corners).
    #[test]
    fn box_mesh_sdf_matches_axis_box_to_roundoff() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let (lo, hi) = ([0.2, -0.4, 0.1], [1.3, 0.5, 0.75]);
        let analytic = AxisBox::new(lo, hi);
        let body = MeshBody::from_mesh(&box_mesh(lo, hi)).unwrap();
        assert!((body.volume() - 1.1 * 0.9 * 0.65).abs() < 1e-12);
        let mut rng = Lcg(11);
        let mut max_err = 0.0f64;
        for _ in 0..20_000 {
            let p = rng.point([-0.5, -1.0, -0.5], [2.0, 1.2, 1.4]);
            let e = (Body::signed_distance(&body, p) - analytic.signed_distance(p)).abs();
            max_err = max_err.max(e);
            // Normals agree wherever the nearest feature is unambiguous: outside,
            // or inside with a unique nearest face (ties are a measure-zero set
            // where either face normal is a valid subgradient).
            let phi = analytic.signed_distance(p);
            let mut q: Vec<f64> = (0..3)
                .map(|d| (p[d] - 0.5 * (lo[d] + hi[d])).abs() - 0.5 * (hi[d] - lo[d]))
                .collect();
            q.sort_by(|a, b| b.partial_cmp(a).unwrap());
            if phi > 1e-9 || q[0] - q[1] > 1e-6 {
                let nm = Body::surface_normal(&body, p);
                let na = analytic.normal(p);
                assert!(norm(sub(nm, na)) < 1e-9, "normal mismatch at {p:?}: {nm:?} vs {na:?}");
            }
        }
        assert!(max_err < 1e-12, "box mesh SDF error {max_err}");
    }

    /// Sphere: icosphere (5120 triangles) against the analytic `Sphere` SDF,
    /// within the mesh's own sagitta δ, and normals within the law-of-cosines bound.
    #[test]
    fn icosphere_sdf_parity_with_analytic_sphere() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let (o, r) = ([0.1, -0.2, 0.3], 0.8);
        let mesh = icosphere_mesh(o, r, 4);
        let delta = sphere_sagitta(&mesh, o, r);
        assert!(delta > 0.0 && delta < 2e-3 * r, "unexpected sagitta {delta}");
        let body = MeshBody::from_mesh(&mesh).unwrap();
        let analytic = Sphere { center: o, radius: r };
        let mut rng = Lcg(3);
        let mut max_err = 0.0f64;
        for _ in 0..20_000 {
            let p = rng.point([-1.2, -1.5, -1.0], [1.4, 1.1, 1.6]);
            let pm = Body::signed_distance(&body, p);
            let pa = Body::signed_distance(&analytic, p);
            max_err = max_err.max((pm - pa).abs());
            assert!((pm - pa).abs() <= delta * (1.0 + 1e-9), "sphere SDF error {} > {delta}", (pm - pa).abs());
            let a = norm(sub(p, o));
            if a > 1e-6 && pm.abs() > 1e-6 {
                let nm = Body::surface_normal(&body, p);
                let na = Body::surface_normal(&SphereBodyAsBody(SphereBody::fixed(o, r)), p);
                let chord = norm(sub(nm, na));
                let bound = normal_chord_bound(r, delta, a, pm);
                assert!(chord <= bound + 1e-9, "normal chord {chord} > bound {bound} at {p:?}");
            }
        }
        eprintln!("icosphere: delta={delta:.3e}, max|dphi|={max_err:.3e}");
        // Enclosed volume of an inscribed polyhedron is below the ball, above the
        // ball of radius R − δ.
        let v = body.volume();
        let vb = |rr: f64| 4.0 / 3.0 * std::f64::consts::PI * rr * rr * rr;
        assert!(v < vb(r) && v > vb(r - delta));
    }

    struct SphereBodyAsBody(SphereBody);
    impl Body for SphereBodyAsBody {
        fn signed_distance(&self, p: Vec3) -> f64 {
            self.0.signed_distance(p)
        }
        fn surface_normal(&self, p: Vec3) -> Vec3 {
            self.0.normal(p)
        }
    }

    /// Cylinder: 256-gon prism against the analytic (infinite-z) `Cylinder` SDF
    /// away from the caps. Inscribed polygon sagitta δ = R(1 − cos(π/n)).
    #[test]
    fn cylinder_mesh_sdf_parity_with_analytic_cylinder() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let (cx, cy, r, n) = (0.25, -0.1, 0.6, 256usize);
        let hh = 10.0;
        let body = MeshBody::from_mesh(&cylinder_mesh([cx, cy, 0.0], r, hh, n)).unwrap();
        let mut max_cpz = 0.0f64;
        let analytic = Cylinder { center_xy: [cx, cy], radius: r };
        let delta = r * (1.0 - (std::f64::consts::PI / n as f64).cos());
        let mut rng = Lcg(5);
        let mut max_err = 0.0f64;
        for _ in 0..20_000 {
            // |z| ≤ 2, radial ≤ ~1.6: the side is always nearer than a cap.
            let p = rng.point([cx - 1.1, cy - 1.1, -2.0], [cx + 1.1, cy + 1.1, 2.0]);
            let pm = Body::signed_distance(&body, p);
            let pa = Body::signed_distance(&analytic, p);
            max_err = max_err.max((pm - pa).abs());
            assert!((pm - pa).abs() <= delta * (1.0 + 1e-9) + 1e-15, "cyl SDF error {} > {delta}", (pm - pa).abs());
            let a = ((p[0] - cx).powi(2) + (p[1] - cy).powi(2)).sqrt();
            // (p − c)/|p − c| loses ~eps·|p|/|φ| to cancellation, so only
            // check normals a resolvable distance off the surface.
            if a > 1e-6 && pm.abs() > 1e-6 {
                let nm = Body::surface_normal(&body, p);
                let na = analytic.normal(p);
                // The side triangles are 20 long and 0.0147 wide (~1360:1), and
                // field_geom's point-triangle projection loses digits on such
                // slivers: the closest point's z is observed off from p's by
                // ~1e-9 (≈5e-11 of the triangle length). This is a precision
                // property of the projection, not a sagitta effect; bound it at
                // 1e-8 (still 3.5 orders below δ) and let it propagate to the
                // normal as 1e-8/|φ|.
                let cp = body.sdf().query(p).closest_point;
                max_cpz = max_cpz.max((cp[2] - p[2]).abs());
                assert!((cp[2] - p[2]).abs() < 1e-8, "side closest point z off by {}", cp[2] - p[2]);
                let roundoff = 2e-8 / pm.abs();
                assert!(nm[2].abs() < roundoff, "side normal has z component {} > {roundoff}", nm[2]);
                let chord = norm(sub(nm, na));
                let bound = normal_chord_bound(r, delta, a, pm);
                assert!(chord <= bound + roundoff, "normal chord {chord} > bound {bound} at {p:?}");
            }
        }
        eprintln!("cylinder: delta={delta:.3e}, max|dphi|={max_err:.3e}, max|closest z - z|={max_cpz:.3e}");
    }

    /// Fraction of an `n³` midpoint quadrature (the one `CutCellMetrics` uses)
    /// whose points lie within `δ` of the analytic surface — the only samples a
    /// faceted body may classify differently.
    fn shell_volume_fraction(phi_a: &dyn Fn(Vec3) -> f64, c: Vec3, s: Vec3, n: usize, delta: f64) -> f64 {
        let mut k = 0usize;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let p = [
                        c[0] - 0.5 * s[0] + (ix as f64 + 0.5) / n as f64 * s[0],
                        c[1] - 0.5 * s[1] + (iy as f64 + 0.5) / n as f64 * s[1],
                        c[2] - 0.5 * s[2] + (iz as f64 + 0.5) / n as f64 * s[2],
                    ];
                    if phi_a(p).abs() <= delta * (1.0 + 1e-9) {
                        k += 1;
                    }
                }
            }
        }
        k as f64 / (n * n * n) as f64
    }

    fn shell_face_fraction(phi_a: &dyn Fn(Vec3) -> f64, c: Vec3, s: Vec3, face: usize, n: usize, delta: f64) -> f64 {
        let axis = face / 2;
        let sign = if face % 2 == 1 { 1.0 } else { -1.0 };
        let mut fc = c;
        fc[axis] += 0.5 * sign * s[axis];
        let (ta, tb) = match axis {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        let mut k = 0usize;
        for ia in 0..n {
            for ib in 0..n {
                let mut p = fc;
                p[ta] += (-0.5 + (ia as f64 + 0.5) / n as f64) * s[ta];
                p[tb] += (-0.5 + (ib as f64 + 0.5) / n as f64) * s[tb];
                if phi_a(p).abs() <= delta * (1.0 + 1e-9) {
                    k += 1;
                }
            }
        }
        k as f64 / (n * n) as f64
    }

    fn cube_grid(lo: Vec3, hi: Vec3, n: [usize; 3]) -> Vec<(Vec3, Vec3)> {
        let s = [(hi[0] - lo[0]) / n[0] as f64, (hi[1] - lo[1]) / n[1] as f64, (hi[2] - lo[2]) / n[2] as f64];
        let mut g = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    g.push((
                        [
                            lo[0] + (i as f64 + 0.5) * s[0],
                            lo[1] + (j as f64 + 0.5) * s[1],
                            lo[2] + (k as f64 + 0.5) * s[2],
                        ],
                        s,
                    ));
                }
            }
        }
        g
    }

    fn assert_cutcell_parity(name: &str, geom: &[(Vec3, Vec3)], analytic: &dyn Body, mesh: &MeshBody, delta: f64) {
        let ma = CutCellMetrics::compute(geom, analytic);
        let mm = CutCellMetrics::compute(geom, mesh);
        let n = CutCellMetrics::SAMPLES;
        let phi_a = |p: Vec3| analytic.signed_distance(p);
        let mut max_dav = 0.0f64;
        let mut n_cut = 0usize;
        let mut n_branch_flip = 0usize;
        let uniform = |av: f64| av <= 0.0 || av >= 1.0;
        for (i, &(c, s)) in geom.iter().enumerate() {
            let dav = (ma.alpha_v[i] - mm.alpha_v[i]).abs();
            max_dav = max_dav.max(dav);
            n_cut += !uniform(ma.alpha_v[i]) as usize;
            let vol_shell = shell_volume_fraction(&phi_a, c, s, n, delta);
            if dav > 0.0 {
                assert!(dav <= vol_shell + 1e-12, "{name}: |d alpha_v| {dav} > shell fraction {vol_shell} at {c:?}");
            }
            if uniform(ma.alpha_v[i]) != uniform(mm.alpha_v[i]) {
                // One body judged the cell uniform from its volume samples and
                // set all α_f to 0/1 without sampling the faces; the other
                // sampled them. That branch flip is itself only possible if a
                // volume sample lies in the δ-shell; the faces are then not
                // comparable sample-by-sample.
                n_branch_flip += 1;
                assert!(vol_shell > 0.0, "{name}: uniform/cut branch flip with no shell sample at {c:?}");
                continue;
            }
            for f in 0..6 {
                let daf = (ma.alpha_f[i][f] - mm.alpha_f[i][f]).abs();
                if daf > 0.0 {
                    let allowed = shell_face_fraction(&phi_a, c, s, f, n, delta);
                    assert!(daf <= allowed + 1e-12, "{name}: |d alpha_f| {daf} > shell fraction {allowed} at {c:?}");
                }
            }
        }
        let va = ma.solid_volume(geom);
        let vm = mm.solid_volume(geom);
        let shell: f64 = geom
            .iter()
            .map(|&(c, s)| shell_volume_fraction(&phi_a, c, s, n, delta) * s[0] * s[1] * s[2])
            .sum();
        assert!((va - vm).abs() <= shell + 1e-12, "{name}: solid volume {va} vs {vm}, shell {shell}");
        assert!(n_cut > 0);
        eprintln!(
            "{name}: cut cells={n_cut} branch flips={n_branch_flip} max|d alpha_v|={max_dav:.3e} solid V analytic={va:.6e} mesh={vm:.6e} \
             (shell bound {shell:.3e}) mesh exact V={:.6e}",
            mesh.volume()
        );
    }

    #[test]
    fn cutcell_metrics_parity_sphere() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let (o, r) = ([0.03, -0.02, 0.01], 0.6);
        let mesh = icosphere_mesh(o, r, 4);
        let delta = sphere_sagitta(&mesh, o, r);
        let body = MeshBody::from_mesh(&mesh).unwrap();
        let geom = cube_grid([-1.0; 3], [1.0; 3], [20, 20, 20]);
        assert_cutcell_parity("cutcell sphere", &geom, &Sphere { center: o, radius: r }, &body, delta);
        // MeshSdf also works as a bare `Body` (no MeshBody wrapper).
        let bare = CutCellMetrics::compute(&geom, body.sdf());
        let wrapped = CutCellMetrics::compute(&geom, &body);
        assert_eq!(bare.alpha_v, wrapped.alpha_v);
    }

    #[test]
    fn cutcell_metrics_parity_cylinder() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let (cx, cy, r, n) = (0.05, -0.03, 0.55, 256usize);
        let body = MeshBody::from_mesh(&cylinder_mesh([cx, cy, 0.0], r, 10.0, n)).unwrap();
        let delta = r * (1.0 - (std::f64::consts::PI / n as f64).cos());
        let geom = cube_grid([-1.0, -1.0, -0.25], [1.0, 1.0, 0.25], [24, 24, 3]);
        assert_cutcell_parity("cutcell cylinder", &geom, &Cylinder { center_xy: [cx, cy], radius: r }, &body, delta);
    }

    #[test]
    fn ghost_cell_parity_box_exact() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let (_, fs) = air_fs();
        let cfg = || UniformMeshConfig {
            nx: 12,
            ny: 10,
            nz: 8,
            ng: 1,
            bounds_lo: [0.0, 0.0, 0.0],
            bounds_hi: [1.2, 1.0, 0.8],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        // Off-grid, off-symmetry box so no centroid is equidistant from two faces.
        let (lo, hi) = ([0.33, 0.27, 0.21], [0.87, 0.71, 0.58]);
        let a = run_ibm(cfg(), fs, |app| {
            app.add_plugins(BoxIbmPlugin::<UniformMesh>::new(AxisBox::new(lo, hi), fs));
        });
        let body = MeshBody::from_mesh(&box_mesh(lo, hi)).unwrap();
        let m = run_ibm(cfg(), fs, |app| {
            app.add_plugins(MeshIbmPlugin::<UniformMesh>::new(body, fs));
        });
        for (x, y) in a.0.iter().zip(&m.0) {
            assert_eq!(x.2, y.2, "mask differs at {:?}", x.1);
        }
        assert_eq!(a.1.len(), m.1.len());
        assert!(!a.1.is_empty());
        for (c, ga) in &a.1 {
            let gm = m.1[c];
            assert!(norm(sub(ga.image_point, gm.image_point)) < 1e-12);
            assert!(norm(sub(ga.normal, gm.normal)) < 1e-12);
        }
    }

    #[test]
    fn ghost_cell_parity_sphere() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let (_, fs) = air_fs();
        let n = 24usize;
        let cfg = || UniformMeshConfig {
            nx: n,
            ny: n,
            nz: n,
            ng: 2,
            bounds_lo: [-1.0; 3],
            bounds_hi: [1.0; 3],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let (o, r) = ([0.04, -0.03, 0.02], 0.55);
        let a = run_ibm(cfg(), fs, |app| {
            app.add_plugins(SphereIbmPlugin::new(vec![SphereBody::fixed(o, r)], fs));
        });
        let mesh = icosphere_mesh(o, r, 4);
        let delta = sphere_sagitta(&mesh, o, r);
        let m = run_ibm(cfg(), fs, |app| {
            app.add_plugins(MeshIbmPlugin::<UniformMesh>::new(MeshBody::from_mesh(&mesh).unwrap(), fs));
        });
        let sph = Sphere { center: o, radius: r };
        let h = 2.0 / n as f64;
        assert_ghost_parity(
            "ghost sphere",
            &a,
            &m,
            &|p| Body::signed_distance(&sph, p),
            &|p| norm(sub(p, o)),
            r,
            delta,
            h,
        );
    }

    #[test]
    fn ghost_cell_parity_cylinder() {
        let _mpi = cfd_test_harness::serialize_mpi();
        let (_, fs) = air_fs();
        let n = 40usize;
        let cfg = || UniformMeshConfig {
            nx: n,
            ny: n,
            nz: 1,
            ng: 2,
            bounds_lo: [-1.0, -1.0, -0.05],
            bounds_hi: [1.0, 1.0, 0.05],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        };
        let (cx, cy, r, nr) = (0.03, -0.02, 0.5, 256usize);
        let cyl = Cylinder { center_xy: [cx, cy], radius: r };
        let a = run_ibm(cfg(), fs, |app| {
            app.add_plugins(CylinderIbmPlugin::new(Cylinder { center_xy: [cx, cy], radius: r }, fs));
        });
        let body = MeshBody::from_mesh(&cylinder_mesh([cx, cy, 0.0], r, 10.0, nr)).unwrap();
        let m = run_ibm(cfg(), fs, |app| {
            app.add_plugins(MeshIbmPlugin::<UniformMesh>::new(body, fs));
        });
        let delta = r * (1.0 - (std::f64::consts::PI / nr as f64).cos());
        let h = 2.0 / n as f64;
        assert_ghost_parity(
            "ghost cylinder",
            &a,
            &m,
            &|p| cyl.signed_distance(p),
            &|p| ((p[0] - cx).powi(2) + (p[1] - cy).powi(2)).sqrt(),
            r,
            delta,
            h,
        );
    }
}
