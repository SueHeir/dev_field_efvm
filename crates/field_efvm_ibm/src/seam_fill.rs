//! The halo exchange behind image-point and surface sampling.

use field_core::{
    halo_exchange_forward, FieldData, HaloLink, HaloLocalCopy, HaloPlan, StructuredMesh,
};
use grass_mpi::CommBackend;

/// A halo exchange that also fills edge and corner ghosts, for code that samples
/// between cells near a rank seam.
///
/// Exchanges one axis at a time over the full padded cross-section, so each pass
/// carries the ghosts the earlier ones filled. Keep one per system in a `Local`; it
/// builds its plan on first use.
///
/// The mesh's own plan leaves two kinds of ghost unset near a rank seam: diagonal
/// ones under a face-only topology, and those that are also outside the domain,
/// which only the neighbour's boundary conditions can fill.
#[derive(Default)]
pub struct SeamFill {
    passes: Option<Vec<HaloPlan>>,
}

impl SeamFill {
    /// Copies every value of `field` that another rank owns or filled into this
    /// rank's halo cells. Collective.
    pub fn fill<M: StructuredMesh>(
        &mut self,
        mesh: &M,
        field: &mut dyn FieldData,
        comm: &dyn CommBackend,
    ) {
        if mesh.halo_plan().is_serial() {
            return;
        }
        for pass in self.passes.get_or_insert_with(|| (0..3).map(|a| axis_pass(mesh, a)).collect())
        {
            halo_exchange_forward(pass, field, comm);
        }
    }
}

/// The links of the mesh's plan across `axis`, widened to the padded cross-section.
///
/// Keeps the order of the mesh's plan, which pairs two links to the same peer.
fn axis_pass<M: StructuredMesh>(mesh: &M, axis: usize) -> HaloPlan {
    let (ng, n) = (mesh.n_ghost(), mesh.dims()[axis]);
    let total = mesh.total_dims();
    let slab = |start: usize| {
        let mut cells = Vec::new();
        let mut range = [(0, total[0]), (0, total[1]), (0, total[2])];
        range[axis] = (start, start + ng);
        for k in range[2].0..range[2].1 {
            for j in range[1].0..range[1].1 {
                for i in range[0].0..range[0].1 {
                    cells.push(mesh.idx_raw(i, j, k));
                }
            }
        }
        cells
    };
    // The first ghost row on each side identifies the face link that fills it.
    let first_ghost = |start: usize| {
        let mut ijk = [ng; 3];
        ijk[axis] = start;
        mesh.idx_raw(ijk[0], ijk[1], ijk[2])
    };
    let sides = [(0, ng), (ng + n, n)].map(|(ghost, owned)| (first_ghost(ghost), ghost, owned));
    let plan = mesh.halo_plan();
    let mut links = Vec::new();
    for link in &plan.links {
        for (probe, ghost, owned) in sides {
            if link.recv_cells.contains(&probe) {
                links.push(HaloLink {
                    rank: link.rank,
                    send_cells: slab(owned),
                    recv_cells: slab(ghost),
                });
            }
        }
    }
    let mut copies = Vec::new();
    for copy in &plan.local_copies {
        for (probe, ghost, _) in sides {
            if copy.dst_cells.contains(&probe) {
                let opposite = if ghost == 0 { n } else { ng };
                copies
                    .push(HaloLocalCopy { src_cells: slab(opposite), dst_cells: slab(ghost) });
            }
        }
    }
    HaloPlan::new_periodic(links, copies, plan.topology, plan.periodicity())
}
