//! Which fluid a wall cell touches, and which it can sample: refuses a decomposition in
//! which a wall cell samples past its rank's halo.

use std::cell::OnceCell;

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
pub(crate) struct DomainCells<'a, M> {
    mesh: &'a M,
    halo: OnceCell<Vec<bool>>,
}

impl<'a, M: StructuredMesh> DomainCells<'a, M> {
    pub fn new(mesh: &'a M) -> Self {
        Self { mesh, halo: OnceCell::new() }
    }

    /// Whether any of the cells `near` is fluid and inside the domain.
    pub fn any_fluid(&self, mask: &SolidMask, near: impl IntoIterator<Item = usize>) -> bool {
        near.into_iter().any(|c| {
            !mask.solid[c]
                && (self.mesh.is_local_cell(c) || self.halo.get_or_init(|| self.mark())[c])
        })
    }

    /// The cell across the `up` face on `axis` of the owned cell at raw `ijk`, or `None`
    /// if the face lies on a domain boundary. `wraps` holds the [`wrapped_axes`].
    pub fn across(&self, ijk: [usize; 3], axis: usize, up: bool, wraps: [bool; 3]) -> Option<usize> {
        let mut to = ijk;
        to[axis] = if up { ijk[axis] + 1 } else { ijk[axis] - 1 };
        let cell = self.mesh.idx_raw(to[0], to[1], to[2]);
        if self.mesh.is_local_cell(cell) || self.halo.get_or_init(|| self.mark())[cell] {
            return Some(cell);
        }
        wraps[axis].then(|| {
            to[axis] = wrap_index(self.mesh, axis, to[axis]);
            self.mesh.idx_raw(to[0], to[1], to[2])
        })
    }

    fn mark(&self) -> Vec<bool> {
        let plan = self.mesh.halo_plan();
        let mut halo = vec![false; self.mesh.n_cells_total()];
        let received = plan.links.iter().flat_map(|l| &l.recv_cells);
        for &c in received.chain(plan.local_copies.iter().flat_map(|l| &l.dst_cells)) {
            halo[c] = true;
        }
        halo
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
/// mirror is used: by MUSCL slopes or by a CFL time step.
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
    let every_mirror_is_used =
        slopes.is_some() || recon.is_some() || config.is_none_or(|c| c.fixed_dt.is_none());
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let domain = DomainCells::new(&*mesh);
    let origin = mesh.idx_raw(0, 0, 0);
    let strides = [mesh.idx_raw(1, 0, 0), mesh.idx_raw(0, 1, 0), mesh.idx_raw(0, 0, 1)]
        .map(|c| c - origin);
    let has_fluid_neighbour = |c: usize| {
        domain.any_fluid(&mask, strides.iter().flat_map(|s| [c - s, c + s]))
    };

    let mut first = None;
    let (mut n_cells, mut n_buried) = (0.0, 0.0);
    let mut layers = [0.0f64; 3];
    for (c, info) in &ghosts.cells {
        if mesh.locate(info.image_point).is_some() {
            continue;
        }
        let Some(past) = extent.past_halo(info.image_point) else { continue };
        let buried = !has_fluid_neighbour(*c);
        if buried && !every_mirror_is_used {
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
