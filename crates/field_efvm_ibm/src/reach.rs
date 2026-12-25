//! Which fluid a wall cell touches, and which it can sample: refuses a decomposition in
//! which a wall cell samples past its rank's halo.

use field_core::{BoundarySide, FieldRegistry, StructuredMesh, Vec3};
use field_efvm_boundary::BoundaryRegistry;
use field_efvm_solver::{MusclSlopes, ReconScratch, SolverConfig};
use field_efvm_state::SolidMask;
use grass_mpi::{CommBackend, CommResource};
use grass_scheduler::{Local, Res};

use crate::{IbmGhostCells, MovingBodies};

/// The periodic axes, whether the mesh's halo or `StructuredBoundaryPlugin` wraps them.
pub fn wrapped_axes<M: StructuredMesh>(mesh: &M, sides: Option<&BoundaryRegistry>) -> [bool; 3] {
    let by_halo = mesh.halo_plan().periodicity();
    let periodic = |side: usize| {
        let side = BoundarySide::from_index(side as u32).expect("valid boundary side");
        sides.is_some_and(|s| s.is_periodic(side))
    };
    [0, 1, 2].map(|a| by_halo.axis(a) || periodic(2 * a) && periodic(2 * a + 1))
}

/// The raw index on `axis` of the owned cell that ghost `i` repeats on one rank.
pub(crate) fn wrap_index<M: StructuredMesh>(mesh: &M, axis: usize, i: usize) -> usize {
    let (ng, n) = (mesh.n_ghost(), mesh.dims()[axis]);
    ng + (i + n * ng - ng) % n
}

/// Tells the cells inside the domain, owned or halo, from the boundary ghosts.
///
/// Cells are raw indices on each axis.
pub(crate) struct DomainCells<'a, M> {
    mesh: &'a M,
    /// Whether the domain goes on past the low and the high side of this rank, by the
    /// mesh's halo.
    goes_on: [[bool; 2]; 3],
}

impl<'a, M: StructuredMesh> DomainCells<'a, M> {
    pub fn new(mesh: &'a M) -> Self {
        let plan = mesh.halo_plan();
        let (ng, dims) = (mesh.n_ghost(), mesh.dims());
        let filled = |axis: usize, ghost: usize| {
            let mut ijk = [ng; 3];
            ijk[axis] = ghost;
            let cell = mesh.idx_raw(ijk[0], ijk[1], ijk[2]);
            plan.links.iter().any(|l| l.recv_cells.contains(&cell))
                || plan.local_copies.iter().any(|l| l.dst_cells.contains(&cell))
        };
        let goes_on = [0, 1, 2].map(|a| [filled(a, ng - 1), filled(a, ng + dims[a])]);
        Self { mesh, goes_on }
    }

    fn contains(&self, ijk: [usize; 3]) -> bool {
        let (ng, dims) = (self.mesh.n_ghost(), self.mesh.dims());
        (0..3).all(|a| {
            let [below, above] = self.goes_on[a];
            (ijk[a] >= ng || below) && (ijk[a] < ng + dims[a] || above)
        })
    }

    /// The six cells around `ijk` that this rank stores.
    fn around(&self, ijk: [usize; 3]) -> impl Iterator<Item = [usize; 3]> {
        let total = self.mesh.total_dims();
        (0..6).filter_map(move |face| {
            let (a, mut to) = (face / 2, ijk);
            to[a] = if face % 2 == 0 { ijk[a].checked_sub(1)? } else { ijk[a] + 1 };
            (to[a] < total[a]).then_some(to)
        })
    }

    fn is_solid(&self, mask: &SolidMask, [i, j, k]: [usize; 3]) -> bool {
        mask.solid[self.mesh.idx_raw(i, j, k)]
    }

    /// Whether a cell next to `ijk` is fluid and inside the domain.
    fn touches_fluid(&self, mask: &SolidMask, ijk: [usize; 3]) -> bool {
        self.around(ijk).any(|n| self.contains(n) && !self.is_solid(mask, n))
    }

    /// Whether `ijk` is next to a solid cell that touches fluid, or this rank cannot tell.
    fn touches_wall_cell(&self, mask: &SolidMask, ijk: [usize; 3]) -> bool {
        self.around(ijk).any(|n| {
            self.is_solid(mask, n)
                && (self.touches_fluid(mask, n) || self.around(n).count() < 6)
        })
    }

    /// The cell across the `up` face on `axis` of the owned cell `ijk`, or `None` if the
    /// face lies on a domain boundary. `wraps` holds the [`wrapped_axes`].
    pub fn across(&self, ijk: [usize; 3], axis: usize, up: bool, wraps: [bool; 3]) -> Option<usize> {
        let mut to = ijk;
        to[axis] = if up { ijk[axis] + 1 } else { ijk[axis] - 1 };
        if !self.contains(to) {
            if !wraps[axis] {
                return None;
            }
            to[axis] = wrap_index(self.mesh, axis, to[axis]);
        }
        Some(self.mesh.idx_raw(to[0], to[1], to[2]))
    }
}

/// A face of the wall: an owned solid cell on one side, a fluid cell inside the domain on
/// the other.
pub(crate) struct WallFace {
    pub solid: usize,
    /// The fluid cell. Across a periodic boundary that the halo does not wrap, the owned
    /// cell itself.
    pub fluid: usize,
    pub axis: usize,
    /// `1.0` if the fluid is on the high side, `-1.0` if on the low side.
    pub sign: f64,
    pub area: f64,
    /// Width of the solid cell across the face.
    pub solid_width: f64,
    /// Distance between the two cell centres.
    pub spacing: f64,
}

impl WallFace {
    /// Width of the fluid cell across the face.
    pub fn fluid_width(&self) -> f64 {
        if self.spacing == self.solid_width {
            self.solid_width
        } else {
            (2.0 * self.spacing - self.solid_width).max(1e-30)
        }
    }
}

/// Calls `visit` for every [`WallFace`] of this rank's solid cells, each face on one rank.
///
/// A face on a wall of the domain is not one of them. `wraps` holds the [`wrapped_axes`].
pub(crate) fn for_each_wall_face<M: StructuredMesh>(
    mesh: &M,
    mask: &SolidMask,
    wraps: [bool; 3],
    mut visit: impl FnMut(WallFace),
) {
    let [ni, nj, nk] = mesh.dims();
    let ng = mesh.n_ghost();
    let domain = DomainCells::new(mesh);
    for (k, j, i) in (0..nk).flat_map(|k| (0..nj).flat_map(move |j| (0..ni).map(move |i| (k, j, i))))
    {
        let ijk = [i + ng, j + ng, k + ng];
        let solid = mesh.idx_raw(ijk[0], ijk[1], ijk[2]);
        if !mask.solid[solid] {
            continue;
        }
        let [dx, dy, dz] = [mesh.spacing(0, i), mesh.spacing(1, j), mesh.spacing(2, k)];
        let centre = mesh.cell_centroid(solid);
        for axis in 0..3 {
            for up in [true, false] {
                let across = domain.across(ijk, axis, up, wraps);
                let Some(fluid) = across.filter(|&n| !mask.solid[n]) else { continue };
                let mut beside = ijk;
                beside[axis] = if up { ijk[axis] + 1 } else { ijk[axis] - 1 };
                let beside = mesh.cell_centroid(mesh.idx_raw(beside[0], beside[1], beside[2]));
                visit(WallFace {
                    solid,
                    fluid,
                    axis,
                    sign: if up { 1.0 } else { -1.0 },
                    area: [dy * dz, dx * dz, dx * dy][axis],
                    solid_width: [dx, dy, dz][axis],
                    spacing: (beside[axis] - centre[axis]).abs(),
                });
            }
        }
    }
}

/// The first and last cell centre on each axis, ghosts included.
pub(crate) struct PaddedExtent {
    rank: [[f64; 2]; 3],
    mesh: [[f64; 2]; 3],
}

impl PaddedExtent {
    fn new<M: StructuredMesh>(mesh: &M, comm: &dyn CommBackend) -> Self {
        let [ni, nj, nk] = mesh.total_dims();
        let lo = mesh.cell_centroid(mesh.idx_raw(0, 0, 0));
        let hi = mesh.cell_centroid(mesh.idx_raw(ni - 1, nj - 1, nk - 1));
        let rank = [0, 1, 2].map(|a| [lo[a], hi[a]]);
        let mesh = rank
            .map(|[lo, hi]| [comm.all_reduce_min_f64(lo), -comm.all_reduce_min_f64(-hi)]);
        Self { rank, mesh }
    }

    /// How far `x` lies past this rank's halo on each axis, or `None` if one rank
    /// holding the whole mesh could not sample `x` either.
    fn past_halo(&self, x: Vec3) -> Option<[Option<f64>; 3]> {
        let mut past = [None; 3];
        for a in 0..3 {
            let ([lo, hi], [first, last]) = (self.rank[a], self.mesh[a]);
            let round_off = 1.0e-9 * (last - first);
            if x[a] < first - round_off || x[a] > last + round_off {
                return None;
            }
            if lo > first && x[a] <= lo + round_off {
                past[a] = Some(lo - x[a]);
            } else if hi < last && x[a] >= hi - round_off {
                past[a] = Some(x[a] - hi);
            }
        }
        past.iter().any(Option::is_some).then_some(past)
    }
}

/// Stops every rank if a wall cell of any rank needs a sample point past that rank's
/// halo, where the mirror would be stale and the result depend on the rank count.
///
/// A wall cell whose only fluid neighbours lie outside the domain counts only if its
/// mirror is used: by a CFL time step, or by the MUSCL slopes of a wall cell next to it.
///
/// # Panics
/// On every rank, with the same message.
#[allow(clippy::too_many_arguments)]
pub(crate) fn refuse_unreachable_samples<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    ghosts: Res<IbmGhostCells>,
    config: Option<Res<SolverConfig>>,
    slopes: Option<Res<MusclSlopes>>,
    recon: Option<Res<ReconScratch>>,
    moving: Option<Res<MovingBodies>>,
    mut extent: Local<Option<PaddedExtent>>,
) {
    let comm = &*comm.0;
    if comm.size() == 1 {
        return;
    }
    let extent = extent.get_or_insert_with(|| PaddedExtent::new(&*mesh, comm));
    let cfl_step = config.is_none_or(|c| c.fixed_dt.is_none());
    let slopes = slopes.is_some() || recon.is_some();
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let domain = DomainCells::new(&*mesh);

    let mut first = None;
    let (mut n_cells, mut n_buried) = (0.0, 0.0);
    let mut layers = [0.0f64; 3];
    for (_, info) in &ghosts.cells {
        if mesh.locate(info.image_point).is_some() {
            continue;
        }
        let Some(past) = extent.past_halo(info.image_point) else { continue };
        let (lo, t) = mesh.locate(info.cell_center).expect("an owned cell");
        let cell = [0, 1, 2].map(|a| lo[a] + usize::from(t[a] > 0.5));
        let buried = !domain.touches_fluid(&mask, cell);
        if buried && !cfl_step && !(slopes && domain.touches_wall_cell(&mask, cell)) {
            continue;
        }
        n_cells += 1.0;
        n_buried += f64::from(u8::from(buried));
        for a in 0..3 {
            if let Some(gap) = past[a] {
                let width = mesh.spacing(a, 0).min(mesh.spacing(a, mesh.dims()[a] - 1));
                layers[a] = layers[a].max((gap / width).max(0.0).floor() + 1.0);
            }
        }
        first.get_or_insert((info.cell_center, info.image_point));
    }

    let mine = first.map_or(f64::INFINITY, |_| f64::from(comm.rank()));
    let owner = comm.all_reduce_min_f64(mine);
    if owner.is_infinite() {
        return;
    }
    let (cell, sample) = first.filter(|_| mine == owner).unwrap_or_default();
    let (cell, sample) = (
        cell.map(|v| comm.all_reduce_sum_f64(v)),
        sample.map(|v| comm.all_reduce_sum_f64(v)),
    );
    let n_cells = comm.all_reduce_sum_f64(n_cells);
    let n_buried = comm.all_reduce_sum_f64(n_buried);
    let layers = layers.map(|n| -comm.all_reduce_min_f64(-n));
    let thinnest = mesh.dims().map(|n| comm.all_reduce_min_f64(n as f64));

    let short: Vec<usize> = (0..3).filter(|&a| layers[a] > 0.0).collect();
    let axes = short.iter().map(|&a| ["x", "y", "z"][a]).collect::<Vec<_>>().join(" and ");
    let ng = mesh.n_ghost();
    let halo = ng + layers.iter().fold(0.0f64, |m, &n| m.max(n)) as usize;
    let mut remedies = vec![format!("fewer ranks along {axes}")];
    if short.iter().all(|&a| halo as f64 <= thinnest[a]) {
        remedies.push(format!("a wider halo (at least {halo} ghost layers, now {ng})"));
    }
    if n_buried == n_cells {
        if moving.is_none() {
            remedies.push(
                "a body plugin that also marks solid cells outside the domain \
                 (CylinderIbmPlugin or MeshIbmPlugin)"
                    .into(),
            );
        }
        remedies.push("a first-order flux with a fixed time step".into());
    }
    panic!(
        "{n_cells} immersed wall cells need a sample point past their rank's halo, so the \
         result would depend on the rank count: the cell at x = {cell:?} on rank {owner} \
         samples x = {sample:?}. Use {}.",
        remedies.join(", or ")
    );
}
