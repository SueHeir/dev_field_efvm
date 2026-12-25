//! Body forces that count each contribution on exactly one rank.

use field_core::{StructuredMesh, Vec3};
use grass_mpi::CommBackend;

use crate::{BodyLoad, IbmMarkers};

/// The markers whose sample point, `sample_offset` out along the normal, this rank
/// owns. Every marker of a list all ranks hold is on exactly one rank; one that no
/// rank can sample is on none.
///
/// Sum over ranks what the marker integrals, such as
/// [`compute_marker_loadings`](crate::compute_marker_loadings), return for these.
/// The full list counts a marker near a rank seam more than once.
pub fn markers_sampled_by_rank<M: StructuredMesh>(
    mesh: &M,
    comm: &dyn CommBackend,
    markers: &IbmMarkers,
    sample_offset: f64,
) -> IbmMarkers {
    let owned = |x: Vec3, n: Vec3| {
        owns_point(mesh, comm, [0, 1, 2].map(|d| x[d] + sample_offset * n[d]))
    };
    IbmMarkers {
        markers: markers.markers.iter().filter(|m| owned(m.position, m.normal)).copied().collect(),
    }
}

/// Whether this rank owns the cell nearest to `x`; a point past the edge of the domain
/// belongs to the rank at that edge. Always true on one rank.
///
/// Cell centres are the same numbers on every rank, so ranks cannot disagree.
fn owns_point<M: StructuredMesh>(mesh: &M, comm: &dyn CommBackend, x: Vec3) -> bool {
    if comm.size() == 1 {
        return true;
    }
    let Some((lo, _)) = mesh.locate(x) else { return false };
    let (ng, dims) = (mesh.n_ghost(), mesh.dims());
    let below = mesh.cell_centroid(mesh.idx_raw(lo[0], lo[1], lo[2]));
    let above = mesh.cell_centroid(mesh.idx_raw(lo[0] + 1, lo[1] + 1, lo[2] + 1));
    (0..3).all(|a| {
        let cell = lo[a] + usize::from(above[a] - x[a] < x[a] - below[a]);
        let [first, last] = at_domain_edge(comm, a);
        (cell >= ng || first) && (cell < ng + dims[a] || last)
    })
}

/// Whether this rank is the first and whether it is the last along `axis`.
pub(crate) fn at_domain_edge(comm: &dyn CommBackend, axis: usize) -> [bool; 2] {
    // One MPI rank reports a process grid of zeros.
    let (ranks, position) = (comm.processor_decomposition(), comm.processor_position());
    [position[axis] == 0, position[axis] + 1 >= ranks[axis]]
}

/// `v` summed over all ranks. Collective.
pub(crate) fn sum_vec(comm: &dyn CommBackend, v: Vec3) -> Vec3 {
    v.map(|c| comm.all_reduce_sum_f64(c))
}

impl BodyLoad {
    /// This load summed over all ranks. Collective.
    pub fn all_reduce(&self, comm: &dyn CommBackend) -> Self {
        Self {
            pressure: sum_vec(comm, self.pressure),
            viscous: sum_vec(comm, self.viscous),
            torque: sum_vec(comm, self.torque),
        }
    }
}

/// The mesh's extent along z and its number of cells there, over all ranks.
#[derive(Clone, Copy)]
pub(crate) struct Span {
    pub lo: f64,
    pub hi: f64,
    pub cells: usize,
}

impl Span {
    /// Collective.
    pub fn of_z<M: StructuredMesh>(mesh: &M, comm: &dyn CommBackend) -> Self {
        let (ng, nk) = (mesh.n_ghost(), mesh.dims()[2]);
        let centre = |k| mesh.cell_centroid(mesh.idx_raw(ng, ng, k))[2];
        let lo = centre(ng) - 0.5 * mesh.spacing(2, 0);
        let hi = centre(ng + nk - 1) + 0.5 * mesh.spacing(2, nk - 1);
        // Every column of ranks along z holds all of its cells once.
        let columns = comm.processor_decomposition()[..2].iter().product::<i32>().max(1);
        let cells = comm.all_reduce_sum_f64(nk as f64) / f64::from(columns);
        Self {
            lo: comm.all_reduce_min_f64(lo),
            hi: -comm.all_reduce_min_f64(-hi),
            cells: cells.round() as usize,
        }
    }
}
