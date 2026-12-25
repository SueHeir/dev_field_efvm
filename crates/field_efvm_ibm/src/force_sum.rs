//! Body forces that count each contribution on exactly one rank.

use std::collections::HashSet;

use field_core::{StructuredMesh, Vec3};
use grass_mpi::CommBackend;

use crate::{BodyLoad, IbmMarker, IbmMarkers, TractionSample};

/// Why an integral over the markers of a body is not defined.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MarkerError {
    /// The body crosses a periodic boundary and has no image one period away, so the fluid
    /// does not see the part beyond the boundary, where the marker at `position` is.
    MissingImage { body_id: u32, position: Vec3 },
    /// The fluid sample of the marker at `position` lies past the ghost cells of every rank.
    SamplePastGhosts { body_id: u32, position: Vec3 },
}

impl std::fmt::Display for MarkerError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::MissingImage { body_id, position } => write!(
                f,
                "body {body_id} crosses a periodic boundary at x = {position:?} and has no image \
                 there, so its marker integral is not defined. Add a copy of the body one period \
                 away."
            ),
            Self::SamplePastGhosts { body_id, position } => write!(
                f,
                "the marker of body {body_id} at x = {position:?} samples the fluid past the \
                 ghost cells, so its marker integral is not defined. Use a shorter sample offset \
                 or more ghost layers."
            ),
        }
    }
}

impl std::error::Error for MarkerError {}

/// The markers that touch fluid and whose sample point this rank owns. Collective.
///
/// Sum over ranks what the marker integrals, such as
/// [`compute_marker_loadings`](crate::compute_marker_loadings), return for these; the
/// full list counts a marker near a rank seam more than once. A marker past a wall of the
/// domain, or on the wall and facing it, is on no rank. Of a body and its periodic images
/// together, each point is on one rank once. Fails if a marker that touches fluid is on no
/// rank.
pub fn markers_sampled_by_rank<M: StructuredMesh>(
    sample: &TractionSample<'_, M>,
    comm: &dyn CommBackend,
    markers: &IbmMarkers,
) -> Result<IbmMarkers, MarkerError> {
    markers_sampled_at(sample, comm, markers, |_| Some(sample.sample_offset))
}

/// [`markers_sampled_by_rank`] with the sample `offset(marker)` out, or on no point of this
/// rank if that is `None`. Collective.
pub(crate) fn markers_sampled_at<M: StructuredMesh>(
    sample: &TractionSample<'_, M>,
    comm: &dyn CommBackend,
    markers: &IbmMarkers,
    offset: impl Fn(&IbmMarker) -> Option<f64>,
) -> Result<IbmMarkers, MarkerError> {
    let bounds = domain_bounds(sample.mesh, comm);
    let wetted = wetted_markers(markers, bounds, sample.wraps)?.markers;
    let owns = |m: &IbmMarker| {
        offset(m).is_some_and(|offset| {
            let x = [0, 1, 2].map(|d| m.position[d] + offset * m.normal[d]);
            owns_point(sample.mesh, comm, x)
        })
    };
    let owned: Vec<bool> = wetted.iter().map(owns).collect();
    // How many of the first `n` markers are on no rank.
    let missing = |n: usize| {
        let here = owned[..n].iter().filter(|&&o| o).count();
        n as f64 - comm.all_reduce_sum_f64(here as f64)
    };
    if missing(wetted.len()) > 0.0 {
        let (mut none, mut some) = (0, wetted.len());
        while some - none > 1 {
            let middle = (none + some) / 2;
            if missing(middle) > 0.0 { some = middle } else { none = middle }
        }
        let IbmMarker { body_id, position, .. } = wetted[none];
        return Err(MarkerError::SamplePastGhosts { body_id, position });
    }
    let owned = wetted.into_iter().zip(owned).filter_map(|(m, o)| o.then_some(m));
    Ok(IbmMarkers { markers: owned.collect() })
}

/// The sample offset of `marker`: `offset`, or less if that would be more than one cell away
/// along an axis. `None` if the marker is outside this rank's cells and ghosts.
pub(crate) fn within_a_cell<M: StructuredMesh>(
    mesh: &M,
    marker: &IbmMarker,
    offset: f64,
) -> Option<f64> {
    let (lo, _) = mesh.locate(marker.position)?;
    let below = mesh.cell_centroid(mesh.idx_raw(lo[0], lo[1], lo[2]));
    let above = mesh.cell_centroid(mesh.idx_raw(lo[0] + 1, lo[1] + 1, lo[2] + 1));
    Some((0..3).fold(offset, |offset, a| {
        let (cell, slope) = (above[a] - below[a], marker.normal[a].abs());
        // Cubes keep the offset itself, whatever the round-off.
        if offset * slope > cell * (1.0 + 1.0e-9) { cell / slope } else { offset }
    }))
}

/// Cosine above which a normal counts as pointing straight at a wall.
const FACING: f64 = 1.0 - 1.0e-9;

/// The markers on the part of the bodies' surface that touches fluid, each periodic
/// point once.
fn wetted_markers(
    markers: &IbmMarkers,
    bounds: [[f64; 2]; 3],
    wraps: [bool; 3],
) -> Result<IbmMarkers, MarkerError> {
    let length = bounds.map(|[lo, hi]| hi - lo);
    let near = length.map(|l| 1.0e-9 * l);
    let covered = |x: Vec3, n: Vec3| {
        (0..3).filter(|&a| !wraps[a]).any(|a| {
            let [lo, hi] = bounds[a];
            let (below, above) = (x[a] - lo, x[a] - hi);
            below < -near[a]
                || above > near[a]
                || below <= near[a] && n[a] < -FACING
                || above >= -near[a] && n[a] > FACING
        })
    };
    // Which side of the period [lo, hi) a marker is on: in it, at its end, or outside.
    let past = |x: Vec3, by: f64| {
        (0..3).any(|a| wraps[a] && {
            let [lo, hi] = bounds[a];
            x[a] < lo - near[a] || x[a] > hi + by * near[a]
        })
    };
    let mut kept = Vec::with_capacity(markers.markers.len());
    let (mut at_end, mut outside) = (Vec::new(), Vec::new());
    for m in markers.markers.iter().filter(|m| !covered(m.position, m.normal)) {
        if past(m.position, 1.0) {
            outside.push(*m);
        } else if past(m.position, -1.0) {
            at_end.push(*m);
        } else {
            kept.push(*m);
        }
    }
    if at_end.is_empty() && outside.is_empty() {
        return Ok(IbmMarkers { markers: kept });
    }

    // Two markers a whole number of periods apart have a cell in common below, whatever
    // the round-off.
    let cell = |x: Vec3| {
        [0, 1, 2].map(|a| {
            let from_lo = x[a] - bounds[a][0];
            let from_lo = if wraps[a] { from_lo.rem_euclid(length[a]) } else { from_lo };
            (from_lo / (1.0e3 * near[a])).floor() as i64
        })
    };
    let mut seen: HashSet<[i64; 3]> = kept.iter().map(|m| cell(m.position)).collect();
    let repeats = |seen: &HashSet<[i64; 3]>, x: Vec3| {
        (0..8).any(|corner| {
            let shift = |a: usize| if corner >> a & 1 == 0 { -near[a] } else { near[a] };
            seen.contains(&cell([0, 1, 2].map(|a| x[a] + shift(a))))
        })
    };
    for m in at_end {
        if !repeats(&seen, m.position) {
            seen.insert(cell(m.position));
            kept.push(m);
        }
    }
    match outside.iter().find(|m| !repeats(&seen, m.position)) {
        Some(m) => Err(MarkerError::MissingImage { body_id: m.body_id, position: m.position }),
        None => Ok(IbmMarkers { markers: kept }),
    }
}

/// Whether this rank owns the cell nearest to `x`; a point past the edge of the domain
/// belongs to the rank at that edge, and a point past its ghosts to none.
///
/// Cell centres are the same numbers on every rank, so ranks cannot disagree.
fn owns_point<M: StructuredMesh>(mesh: &M, comm: &dyn CommBackend, x: Vec3) -> bool {
    let Some((lo, _)) = mesh.locate(x) else { return false };
    if comm.size() == 1 {
        return true;
    }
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

/// The first and last face of the whole mesh on each axis. Collective.
fn domain_bounds<M: StructuredMesh>(mesh: &M, comm: &dyn CommBackend) -> [[f64; 2]; 3] {
    let (ng, dims) = (mesh.n_ghost(), mesh.dims());
    let first = mesh.cell_centroid(mesh.idx_raw(ng, ng, ng));
    let last = mesh.cell_centroid(mesh.idx(dims[0] - 1, dims[1] - 1, dims[2] - 1));
    [0, 1, 2].map(|a| {
        let lo = first[a] - 0.5 * mesh.spacing(a, 0);
        let hi = last[a] + 0.5 * mesh.spacing(a, dims[a] - 1);
        [comm.all_reduce_min_f64(lo), -comm.all_reduce_min_f64(-hi)]
    })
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
        let [lo, hi] = domain_bounds(mesh, comm)[2];
        // Every column of ranks along z holds all of its cells once.
        let columns = comm.processor_decomposition()[..2].iter().product::<i32>().max(1);
        let cells = comm.all_reduce_sum_f64(mesh.dims()[2] as f64) / f64::from(columns);
        Self { lo, hi, cells: cells.round() as usize }
    }
}
