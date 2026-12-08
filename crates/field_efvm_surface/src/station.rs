//! Where the probe measures: the wall discretisation.
//!
//! A [`WallStation`] is one point on a wall with everything the probe needs to
//! turn nearby fluid state into a surface load: the outward normal, the surface
//! area the point represents, the wall's own velocity, and — if the wall
//! temperature is known — that too. Stations come from two places, which is the
//! whole point of the abstraction:
//!
//! * [`stations_from_boundary`] — a domain-boundary wall of a structured mesh
//!   (`BoundarySide::YLo` and friends). One station per boundary face.
//! * [`stations_from_markers`] — an **immersed** wall, from `field_efvm_ibm`'s analytic
//!   surface markers. Marker areas are analytic, so the resulting loads are not
//!   quantised by the staircase solid mask.

use field_efvm_ibm::IbmMarkers;
use field_core::{BoundarySide, FvMesh, StructuredMesh, Vec3};

/// One measurement point on a wall.
///
/// `normal` is a **unit** vector pointing *out of the wall and into the fluid*:
/// the probe walks along `+normal` to find fluid. `area` is the surface element
/// the station represents, so `Σ area` is the wetted area of the patch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallStation {
    /// Which wall patch this station belongs to. For a boundary wall this is the
    /// [`BoundarySide`] index; for an immersed wall it is `IbmMarker::body_id`.
    pub patch: u32,
    /// Station position on the wall surface.
    pub position: Vec3,
    /// Unit outward normal (wall → fluid).
    pub normal: Vec3,
    /// Surface area this station represents [m²].
    pub area: f64,
    /// Velocity of the wall itself [m/s] (zero for a static wall). The probe
    /// differentiates the *slip* velocity `u_fluid − wall_velocity`, so a moving
    /// or rotating wall is handled without a special case.
    pub wall_velocity: Vec3,
    /// Wall temperature [K] when the wall is isothermal with a known
    /// temperature. `None` on an adiabatic wall (or when it simply is not known),
    /// and then the probe reports `heat_flux: None` rather than a guess — see
    /// [`crate::SurfaceLoad::heat_flux`].
    pub wall_temperature: Option<f64>,
}

impl WallStation {
    /// A static, adiabatic station — the common case.
    pub fn new(patch: u32, position: Vec3, normal: Vec3, area: f64) -> Self {
        WallStation {
            patch,
            position,
            normal: unit(normal),
            area,
            wall_velocity: [0.0; 3],
            wall_temperature: None,
        }
    }
    /// Make this station isothermal at `t_wall` [K], enabling the heat-flux
    /// output.
    pub fn with_wall_temperature(mut self, t_wall: f64) -> Self {
        self.wall_temperature = Some(t_wall);
        self
    }
    /// Give the wall its own velocity [m/s].
    pub fn with_wall_velocity(mut self, v: Vec3) -> Self {
        self.wall_velocity = v;
        self
    }
}

fn unit(v: Vec3) -> Vec3 {
    let m = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if m < 1e-300 {
        [0.0; 3]
    } else {
        [v[0] / m, v[1] / m, v[2] / m]
    }
}

/// The wall discretisation as a GRASS resource. A geometry plugin fills it; the
/// probe plugin reads it. Rebuilt whenever the geometry moves.
#[derive(Debug, Default, Clone)]
pub struct WallStations {
    pub stations: Vec<WallStation>,
}

impl WallStations {
    pub fn new(stations: Vec<WallStation>) -> Self {
        WallStations { stations }
    }
    /// Total wetted area `Σ area` [m²].
    pub fn area(&self) -> f64 {
        self.stations.iter().map(|s| s.area).sum()
    }
    pub fn len(&self) -> usize {
        self.stations.len()
    }
    pub fn is_empty(&self) -> bool {
        self.stations.is_empty()
    }
}

/// Does this rank's subdomain carry any face on `side` that is a *physical*
/// domain boundary?
///
/// Asked of the mesh rather than of the communicator, because the mesh is the
/// thing that knows: [`FvMesh::for_each_face`] tags a face with
/// `patch == Some(side)` exactly when it is a physical boundary face, and
/// deliberately does **not** tag a subdomain face that has an MPI neighbour.
/// One pass over the faces, at wall-construction time only.
fn owns_boundary<M: FvMesh>(mesh: &M, side: BoundarySide) -> bool {
    let want = side as u32;
    let mut found = false;
    mesh.for_each_face(&mut |f| {
        if f.patch == Some(want) {
            found = true;
        }
    });
    found
}

/// One station per **physical-boundary** face on `side` within this rank's
/// subdomain — and none at all if this rank's subdomain does not reach that
/// side of the domain.
///
/// The station sits on the boundary face centre, with the normal pointing into
/// the domain (`+y` for `YLo`, `−y` for `YHi`, …) because that is where the fluid
/// is. Area is the face area from the mesh spacings, so `Σ area` is the exact
/// patch area on a stretched mesh too.
///
/// # Rank ownership
///
/// `mesh.dims()` is the **local** subdomain extent, so a plane-indexed loop over
/// it returns a full station plane on every rank — including ranks whose
/// `fixed = 0` plane is an interior *seam* and not the wall at all. That is not
/// a partial integral, it is fabricated wall, and it was this builder's defect:
/// on four ranks cut across the wall normal, three of them invented a wall in
/// the middle of the fluid.
///
/// The ownership question is decided the way FIELD itself defines it:
/// [`FvMesh::for_each_face`] marks a face `patch == Some(side)` only on a
/// physical domain boundary, and documents that "a subdomain face that has an
/// MPI neighbor is *not* a boundary face". So this builder asks the mesh whether
/// it has any face on `side` at all, and returns an empty set when it has none.
/// Over the whole communicator the result is then a partition of the wall: every
/// surface element on exactly one rank, which is the precondition
/// [`crate::gather_surface_totals`] needs. On one rank the station list — its
/// order included — is bitwise what it always was.
pub fn stations_from_boundary<M: StructuredMesh + FvMesh>(
    mesh: &M,
    side: BoundarySide,
) -> WallStations {
    if !owns_boundary(mesh, side) {
        return WallStations::new(Vec::new());
    }
    let [ni, nj, nk] = mesh.dims();
    let axis = side.axis();
    let hi = side.is_high();
    // Normal points into the domain: −axis on a high side, +axis on a low side.
    let mut normal = [0.0; 3];
    normal[axis] = if hi { -1.0 } else { 1.0 };
    // The two in-plane axes.
    let (ta, tb) = match axis {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let n_along = [ni, nj, nk];
    let fixed = if hi { n_along[axis] - 1 } else { 0 };

    let mut out = Vec::with_capacity(n_along[ta] * n_along[tb]);
    for a in 0..n_along[ta] {
        for b in 0..n_along[tb] {
            let mut ijk = [0usize; 3];
            ijk[axis] = fixed;
            ijk[ta] = a;
            ijk[tb] = b;
            let c = mesh.idx(ijk[0], ijk[1], ijk[2]);
            let mut p = mesh.cell_centroid(c);
            let h = mesh.spacing(axis, fixed);
            // Slide from the cell centre onto the boundary face.
            p[axis] += if hi { 0.5 * h } else { -0.5 * h };
            let area = mesh.spacing(ta, a) * mesh.spacing(tb, b);
            out.push(WallStation::new(side as u32, p, normal, area));
        }
    }
    WallStations::new(out)
}

/// Stations from `field_efvm_ibm`'s analytic surface markers — the immersed-wall source.
///
/// Field-for-field: marker position/normal/area/wall-velocity *are* a wall
/// station, and `body_id` becomes the patch. `wall_temperature` is taken from
/// `t_wall` (pass `None` for the adiabatic ghost-cell wall `field_efvm_ibm` actually
/// imposes, which is the honest default).
pub fn stations_from_markers(markers: &IbmMarkers, t_wall: Option<f64>) -> WallStations {
    WallStations::new(
        markers
            .markers
            .iter()
            .map(|m| WallStation {
                patch: m.body_id,
                position: m.position,
                normal: unit(m.normal),
                area: m.area,
                wall_velocity: m.wall_velocity,
                wall_temperature: t_wall,
            })
            .collect(),
    )
}

/// Wall-normal sample offsets that land exactly on the first `count` cell centres
/// along `axis`, counted from a boundary wall on the low (`hi = false`) or high
/// (`hi = true`) side.
///
/// Landing on cell centres is not cosmetic: the mesh sampler is trilinear, so a
/// sample at a cell centre returns that cell's stored value *exactly*, and the
/// measured wall-gradient order is then the order of the polynomial fit rather
/// than the order of the fit convolved with an interpolation error. For a
/// stretched mesh the offsets are the cumulative spacings, so they stay on cell
/// centres.
pub fn cell_centre_offsets<M: StructuredMesh>(mesh: &M, axis: usize, hi: bool, count: usize) -> Vec<f64> {
    let n = mesh.dims()[axis];
    let mut acc = 0.0;
    let mut out = Vec::with_capacity(count);
    for m in 0..count.min(n) {
        let idx = if hi { n - 1 - m } else { m };
        let h = mesh.spacing(axis, idx);
        out.push(acc + 0.5 * h);
        acc += h;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use field_core::{UniformMesh, UniformMeshConfig};

    fn mesh(ny: usize) -> UniformMesh {
        UniformMesh::from_config(&UniformMeshConfig {
            nx: 4,
            ny,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [2.0, 1.0, 0.5],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        })
    }

    #[test]
    fn boundary_stations_tile_the_patch_with_inward_normals() {
        let m = mesh(8);
        let s = stations_from_boundary(&m, BoundarySide::YLo);
        // 4 cells along x, 1 along z on the YLo face of `mesh(8)`.
        assert_eq!(s.len(), 4);
        // Patch area = Lx * Lz.
        assert!((s.area() - 2.0 * 0.5).abs() < 1e-12, "area {}", s.area());
        for st in &s.stations {
            assert_eq!(st.normal, [0.0, 1.0, 0.0]);
            assert!(st.position[1].abs() < 1e-12, "not on y=0: {:?}", st.position);
            assert_eq!(st.patch, BoundarySide::YLo as u32);
        }
        // Opposite side: normal flips, stations sit on y = 1.
        let t = stations_from_boundary(&m, BoundarySide::YHi);
        assert_eq!(t.stations[0].normal, [0.0, -1.0, 0.0]);
        assert!((t.stations[0].position[1] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn cell_centre_offsets_are_half_cell_then_full_cells() {
        let m = mesh(8); // dy = 1/8
        let o = cell_centre_offsets(&m, 1, false, 3);
        assert!((o[0] - 0.0625).abs() < 1e-14);
        assert!((o[1] - 0.1875).abs() < 1e-14);
        assert!((o[2] - 0.3125).abs() < 1e-14);
    }
}
