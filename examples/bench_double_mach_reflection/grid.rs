//! Mesh-agnostic Cartesian helpers shared by the uniform and AMR runs.
//!
//! Both meshes this benchmark uses (`field_core::UniformMesh` and
//! `field_p4est::ForestMesh`) are *axis-aligned Cartesian* — every cell is a box
//! described by a `(centre, size)` pair, and every cell edge lies on a lattice
//! of the finest spacing. That is enough structure to do three things in O(cells
//! + slots) instead of O(cells x queries):
//!
//! * **[`SlotMap`]** — a dense lattice at the finest spacing, each slot pointing
//!   at the cell that covers it. Built once per mesh state.
//! * **sampling** — read any cell-centred field onto a uniform picture grid, so
//!   an AMR run and a uniform run produce byte-comparable output arrays.
//! * **regrid transfer** — move a conserved field onto a newly adapted mesh by
//!   averaging over the finest-level slots a new cell covers. Because every slot
//!   has the same volume, that average *is* the exact volume average, so the
//!   transfer conserves mass (and every other conserved component) to round-off
//!   in both directions: refine and coarsen.
//!
//! Nothing here knows about the Euler equations, so it is a candidate to move
//! into a shared crate later (see the PROMOTE notes in the benchmark README).

// Several helpers here are only reachable from the feature-gated AMR path.
#![cfg_attr(not(feature = "mpi_backend"), allow(dead_code))]

use field_core::Vec3;

/// Axis-aligned box geometry of one cell: `(centre, full edge lengths)`.
pub type CellBox = (Vec3, Vec3);

/// A dense lattice at the finest cell spacing, mapping each lattice slot to the
/// index of the (local) cell that covers it.
pub struct SlotMap {
    /// Slot counts along x, y, z.
    pub dims: [usize; 3],
    /// Domain lower corner.
    pub lo: Vec3,
    /// Slot edge lengths.
    pub h: Vec3,
    /// `dims[0]*dims[1]*dims[2]` entries; `usize::MAX` where no cell covered it.
    pub cell_of_slot: Vec<usize>,
}

impl SlotMap {
    /// Build the lattice from the geometry of every local cell.
    ///
    /// `dims` must be fine enough that every cell edge falls on a slot edge —
    /// i.e. the lattice spacing is the *finest* cell spacing present.
    pub fn build(cells: &[CellBox], lo: Vec3, hi: Vec3, dims: [usize; 3]) -> Self {
        let h = [
            (hi[0] - lo[0]) / dims[0] as f64,
            (hi[1] - lo[1]) / dims[1] as f64,
            (hi[2] - lo[2]) / dims[2] as f64,
        ];
        let mut cell_of_slot = vec![usize::MAX; dims[0] * dims[1] * dims[2]];
        for (c, (centre, size)) in cells.iter().enumerate() {
            let mut r = [[0usize; 2]; 3];
            for a in 0..3 {
                // Half-slot inset so a cell face that lands exactly on a slot
                // edge is attributed to the cell on the inside of that face.
                let s = ((centre[a] - 0.5 * size[a] - lo[a]) / h[a] + 0.5).floor();
                let e = ((centre[a] + 0.5 * size[a] - lo[a]) / h[a] - 0.5).floor();
                r[a][0] = s.max(0.0) as usize;
                r[a][1] = (e.max(0.0) as usize).min(dims[a].saturating_sub(1));
            }
            for i in r[0][0]..=r[0][1] {
                for j in r[1][0]..=r[1][1] {
                    for k in r[2][0]..=r[2][1] {
                        if i < dims[0] && j < dims[1] && k < dims[2] {
                            cell_of_slot[(i * dims[1] + j) * dims[2] + k] = c;
                        }
                    }
                }
            }
        }
        SlotMap { dims, lo, h, cell_of_slot }
    }

    /// Flat slot index from lattice indices.
    #[inline]
    pub fn slot(&self, i: usize, j: usize, k: usize) -> usize {
        (i * self.dims[1] + j) * self.dims[2] + k
    }

    /// The cell covering `point`, or `None` outside the lattice / uncovered.
    pub fn cell_at(&self, point: Vec3) -> Option<usize> {
        let mut idx = [0usize; 3];
        for a in 0..3 {
            let f = ((point[a] - self.lo[a]) / self.h[a]).floor();
            if f < 0.0 || f >= self.dims[a] as f64 {
                return None;
            }
            idx[a] = f as usize;
        }
        let c = self.cell_of_slot[self.slot(idx[0], idx[1], idx[2])];
        (c != usize::MAX).then_some(c)
    }

    /// The lattice-slot index range `[start, end)` per axis covered by a cell box.
    pub fn slot_range(&self, centre: Vec3, size: Vec3) -> [[usize; 2]; 3] {
        let mut r = [[0usize; 2]; 3];
        for a in 0..3 {
            let s = ((centre[a] - 0.5 * size[a] - self.lo[a]) / self.h[a] + 0.5).floor();
            let e = ((centre[a] + 0.5 * size[a] - self.lo[a]) / self.h[a] + 0.5).floor();
            r[a][0] = s.max(0.0) as usize;
            r[a][1] = (e.max(0.0) as usize).min(self.dims[a]);
        }
        r
    }
}

/// Sample a per-cell scalar onto a uniform `(nx, ny)` picture grid covering
/// `[x0,x1] x [y0,y1]` at the z-plane `z`. Row-major, `out[j*nx + i]`.
///
/// Both the uniform-mesh and AMR runs are written through this, so their output
/// arrays are directly differenceable without any interpolation asymmetry: each
/// pixel takes the value of the cell that contains the pixel centre.
pub fn sample_to_grid(
    slots: &SlotMap,
    values: &[f64],
    nx: usize,
    ny: usize,
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
    z: f64,
) -> Vec<f64> {
    let mut out = vec![f64::NAN; nx * ny];
    for j in 0..ny {
        let y = y0 + (j as f64 + 0.5) * (y1 - y0) / ny as f64;
        for i in 0..nx {
            let x = x0 + (i as f64 + 0.5) * (x1 - x0) / nx as f64;
            if let Some(c) = slots.cell_at([x, y, z]) {
                out[j * nx + i] = values[c];
            }
        }
    }
    out
}

/// Exact volume-average transfer of a per-cell vector quantity onto a new mesh.
///
/// `combine` receives `(accumulated_sum, count)` so the caller controls the
/// arithmetic; every finest-level slot has identical volume, so the sum over the
/// slots a new cell covers, divided by their count, is the exact volume average
/// of the old field over that cell. Refinement (one old cell -> many new) copies
/// the parent value; coarsening (many old -> one new) averages them. Both
/// conserve the volume integral to round-off.
pub fn transfer_cells<T, F>(
    slots: &SlotMap,
    old_values: &[T],
    new_cells: &[CellBox],
    zero: T,
    mut add: F,
    scale: impl Fn(T, f64) -> T,
) -> Vec<T>
where
    T: Copy,
    F: FnMut(T, T) -> T,
{
    let mut out = Vec::with_capacity(new_cells.len());
    for (centre, size) in new_cells {
        let r = slots.slot_range(*centre, *size);
        let mut acc = zero;
        let mut n = 0usize;
        for i in r[0][0]..r[0][1] {
            for j in r[1][0]..r[1][1] {
                for k in r[2][0]..r[2][1] {
                    let c = slots.cell_of_slot[slots.slot(i, j, k)];
                    if c != usize::MAX {
                        acc = add(acc, old_values[c]);
                        n += 1;
                    }
                }
            }
        }
        out.push(if n == 0 {
            // Should not happen on a tiled domain; fall back to the containing cell.
            slots.cell_at(*centre).map(|c| old_values[c]).unwrap_or(zero)
        } else {
            scale(acc, 1.0 / n as f64)
        });
    }
    out
}

/// Write a 2-D `f64` array as a NumPy `.npy` file (v1.0, C order), so `sweep.py`
/// can `np.load` the field without a bespoke parser.
pub fn write_npy(path: &std::path::Path, data: &[f64], nx: usize, ny: usize) -> std::io::Result<()> {
    use std::io::Write;
    assert_eq!(data.len(), nx * ny);
    let dict = format!("{{'descr': '<f8', 'fortran_order': False, 'shape': ({ny}, {nx}), }}");
    // Total header (magic+version+len field+dict+newline) must be 64-byte aligned.
    let base = 6 + 2 + 2 + dict.len() + 1;
    let pad = (64 - base % 64) % 64;
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    f.write_all(b"\x93NUMPY\x01\x00")?;
    f.write_all(&(((dict.len() + 1 + pad) as u16).to_le_bytes()))?;
    f.write_all(dict.as_bytes())?;
    f.write_all(&vec![b' '; pad])?;
    f.write_all(b"\n")?;
    for v in data {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
