//! Faces between a cell and its four finer neighbours.
//!
//! Which neighbour is finer is read from the mesh: `axis_neighbors` returns more than one cell
//! only there. Volumes and coordinates are rounded, so they never decide this. Coordinates only
//! tell on which side of a centre a point lies that is a quarter of a cell away or more.

use field_core::{CartesianMesh, Face, FvMesh, Vec3};
use grass_mpi::CommBackend;

use crate::seam;

/// The sides of each cell that border finer or coarser cells.
///
/// Cells next to such a side need other distances and face points than half a cell width.
/// On a mesh without refinement every cell has an empty mask.
///
/// A slope pass fetches the neighbours of each owned cell anyway. It calls
/// [`begin`](Self::begin), [`note`](Self::note) for each side and [`finish`](Self::finish), and
/// then repeats the cells that are not [regular](Self::is_regular).
#[derive(Clone, Debug, Default)]
pub struct SplitSides {
    /// Bits 0 to 5: the neighbours across side `2 * axis + hi` are finer.
    /// Bits 6 to 11, owned cells only: the neighbour there is coarser.
    /// Empty until a side is found, except where a halo plan needs it.
    mask: Vec<u16>,
    cells: usize,
    /// Whether this rank sees any such side.
    any: bool,
}

#[inline]
fn bit(axis: usize, hi: bool) -> u16 {
    1 << (2 * axis + usize::from(hi))
}

impl SplitSides {
    /// Forget all sides; the mesh has `n` cells.
    pub(crate) fn begin(&mut self, n: usize) {
        if self.any || self.mask.len() != n {
            self.mask.clear();
        }
        self.cells = n;
        self.any = false;
    }

    /// Owned cell `c` has `count` neighbours across this side.
    #[inline]
    pub(crate) fn note(&mut self, c: usize, axis: usize, hi: bool, count: usize) {
        if count > 1 {
            self.mask.resize(self.cells, 0);
            self.mask[c] |= bit(axis, hi);
            self.any = true;
        }
    }

    /// Get the sides of the ghosts from their owners and find the coarser neighbours.
    /// Returns whether any cell is not regular.
    pub(crate) fn finish<M: CartesianMesh>(&mut self, mesh: &M, comm: &dyn CommBackend) -> bool {
        if !mesh.halo_plan().is_serial() {
            self.mask.resize(self.cells, 0);
            seam::exchange_split(self, mesh.halo_plan(), comm);
        }
        self.find_coarser(mesh);
        self.any
    }

    /// The sides as one rank sees them: a coarser neighbour on another rank counts as equal.
    pub(crate) fn of_rank<M: CartesianMesh>(mesh: &M) -> Self {
        let mut sides = Self::default();
        sides.begin(mesh.n_cells_total());
        for c in (0..sides.cells).filter(|&c| mesh.is_local_cell(c)) {
            for side in 0..6 {
                let (axis, hi) = (side / 2, side % 2 == 1);
                sides.note(c, axis, hi, mesh.axis_neighbors(c, axis, hi).len());
            }
        }
        sides.find_coarser(mesh);
        sides
    }

    fn find_coarser<M: CartesianMesh>(&mut self, mesh: &M) {
        if !self.any {
            return;
        }
        for c in (0..self.cells).filter(|&c| mesh.is_local_cell(c)) {
            for side in 0..6 {
                let (axis, hi) = (side / 2, side % 2 == 1);
                if let &[other] = mesh.axis_neighbors(c, axis, hi) {
                    if self.finer(other, axis, !hi) {
                        self.mask[c] |= bit(axis, hi) << 6;
                    }
                }
            }
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.mask.len()
    }

    /// The sides of cell `c` with finer neighbours, as sent to other ranks.
    pub(crate) fn finer_bits(&self, c: usize) -> u16 {
        self.mask.get(c).map_or(0, |m| m & 0x3f)
    }

    pub(crate) fn set_finer_bits(&mut self, c: usize, bits: u16) {
        self.mask[c] = bits;
        self.any |= bits != 0;
    }

    /// Whether all neighbours of `c` have its size.
    #[inline]
    pub(crate) fn is_regular(&self, c: usize) -> bool {
        !self.any || self.mask[c] == 0
    }

    #[inline]
    fn finer(&self, c: usize, axis: usize, hi: bool) -> bool {
        self.mask[c] & bit(axis, hi) != 0
    }

    #[inline]
    fn coarser(&self, c: usize, axis: usize, hi: bool) -> bool {
        self.mask[c] & (bit(axis, hi) << 6) != 0
    }

    /// The offsets of the face centre from the centres of `face.owner` and `face.other`, in widths
    /// of each cell, if the two differ in size.
    #[inline]
    pub(crate) fn face_offsets<M: FvMesh>(&self, mesh: &M, face: &Face) -> Option<[Vec3; 2]> {
        if self.is_regular(face.owner) {
            return None;
        }
        let axis = (0..3).find(|&a| face.area_normal[a] != 0.0)?;
        let hi = face.area_normal[axis] > 0.0;
        let owner_is_coarse = self.finer(face.owner, axis, hi);
        if !owner_is_coarse && !self.coarser(face.owner, axis, hi) {
            return None;
        }
        let step = if hi { 0.5 } else { -0.5 };
        let (mut owner, mut other) = ([0.0; 3], [0.0; 3]);
        (owner[axis], other[axis]) = (step, -step);
        let (coarse, offset) =
            if owner_is_coarse { (face.owner, &mut owner) } else { (face.other, &mut other) };
        let centre = mesh.cell_centroid(coarse);
        for a in (0..3).filter(|&a| a != axis) {
            offset[a] = if face.centroid[a] > centre[a] { 0.25 } else { -0.25 };
        }
        Some([owner, other])
    }

    /// Visits the centres of all faces of cell `c`, as offsets in cell widths, while `visit` is true.
    #[inline]
    pub(crate) fn all_face_offsets(
        &self,
        c: usize,
        mut visit: impl FnMut(usize, f64, Vec3) -> bool,
    ) -> bool {
        let bits = self.finer_bits(c);
        (0..3).all(|axis| {
            [1.0f64, -1.0].into_iter().all(|sign| {
                let mut at = [0.0; 3];
                at[axis] = 0.5 * sign;
                if bits & bit(axis, sign > 0.0) == 0 {
                    return visit(axis, sign, at);
                }
                (0..4).all(|i| {
                    at[(axis + 1) % 3] = if i & 1 == 0 { 0.25 } else { -0.25 };
                    at[(axis + 2) % 3] = if i & 2 == 0 { 0.25 } else { -0.25 };
                    visit(axis, sign, at)
                })
            })
        })
    }

    /// Keep the face values of cell `c` within the range of the cell and its face neighbours.
    ///
    /// The slopes of each component are scaled together, because all three add up at the faces
    /// toward finer cells. The range covers every single neighbour, not the mean of four: then
    /// each face centre lies inside the convex hull of the cell centres, for every mix of sizes,
    /// and a linear field is not changed.
    pub(crate) fn bound<M: CartesianMesh, const K: usize>(
        &self,
        mesh: &M,
        c: usize,
        value: impl Fn(usize) -> [f64; K],
        slopes: &mut [[f64; K]; 3],
    ) {
        let here = value(c);
        let (mut low, mut high) = (here, here);
        for side in 0..6 {
            for &other in mesh.axis_neighbors(c, side / 2, side % 2 == 1) {
                let there = value(other);
                for k in 0..K {
                    low[k] = low[k].min(there[k]);
                    high[k] = high[k].max(there[k]);
                }
            }
        }
        let mut scale = [1.0f64; K];
        self.all_face_offsets(c, |_, _, at| {
            for k in 0..K {
                let change: f64 = (0..3).map(|a| at[a] * slopes[a][k]).sum();
                let room = if change > 0.0 { high[k] - here[k] } else { here[k] - low[k] };
                if change.abs() > room {
                    scale[k] = scale[k].min(room / change.abs());
                }
            }
            true
        });
        for slope in slopes {
            for (s, scale) in slope.iter_mut().zip(scale) {
                *s *= scale;
            }
        }
    }

    /// The forward and backward differences of cell `c` per axis, over one of its widths.
    ///
    /// The mean of four finer neighbours lies 3/4 of a width away. A coarser neighbour lies 3/2
    /// widths away, and half a width to the side on both other axes. That side leads to a cell of
    /// the same parent, and the difference toward it takes the offset out. `None` where a side
    /// has no neighbour.
    pub(crate) fn differences<M: CartesianMesh, const K: usize>(
        &self,
        mesh: &M,
        c: usize,
        value: impl Fn(usize) -> [f64; K],
    ) -> [Option<([f64; K], [f64; K])>; 3] {
        let here = value(c);
        // Mean of the neighbours minus the cell, over `width` cell widths.
        let outward = |axis: usize, hi: bool, width: f64| -> Option<[f64; K]> {
            let cells = mesh.axis_neighbors(c, axis, hi);
            let first = *cells.first()?;
            let mut mean = value(first);
            for &other in &cells[1..] {
                for (m, v) in mean.iter_mut().zip(value(other)) {
                    *m += v;
                }
            }
            let count = cells.len() as f64;
            Some(std::array::from_fn(|k| (mean[k] / count - here[k]) / width))
        };
        let side = |axis: usize, hi: bool| -> Option<[f64; K]> {
            if self.finer(c, axis, hi) {
                return outward(axis, hi, 0.75);
            }
            let mut d = outward(axis, hi, 1.0)?;
            if self.coarser(c, axis, hi) {
                let centre = mesh.cell_centroid(c);
                let coarse = mesh.cell_centroid(mesh.axis_neighbors(c, axis, hi)[0]);
                for a in (0..3).filter(|&a| a != axis) {
                    let up = coarse[a] > centre[a];
                    let width = if self.finer(c, a, up) { 0.75 } else { 1.0 };
                    if let Some(along) = outward(a, up, width) {
                        for (d, along) in d.iter_mut().zip(along) {
                            *d -= 0.5 * along;
                        }
                    }
                }
                d = d.map(|d| d / 1.5);
            }
            Some(d)
        };
        std::array::from_fn(|axis| Some((side(axis, true)?, side(axis, false)?.map(|d| -d))))
    }
}
