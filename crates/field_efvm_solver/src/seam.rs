//! Reconstruction data exchanged across rank seams and halo-periodic faces.
//!
//! A seam face is evaluated once from each side. The two fluxes cancel only if
//! both sides use the same left and right states, so a ghost cell needs its
//! owner's limited slopes, clip scale and velocity gradient, not only its state.

use std::any::Any;

use field_core::{halo_exchange_forward, FieldData, FieldRegistry, HaloPlan, StructuredMesh, Vec3};
use field_efvm_eos::{Eos, EosResource};
use field_efvm_state::{CfdState, ConsVar, SolidMask};
use grass_mpi::{CommBackend, CommResource};
use grass_scheduler::{Res, ResMut};

use crate::split::SplitSides;
use crate::{axis_centre_coords, MusclSlopes, ReconScratch, Slope, ViscousCellState};

/// Per-cell values a seam exchange copies from owner to ghost.
pub(crate) trait SeamValues: Default + Send + Sync + 'static {
    const WIDTH: usize;
    fn cells(&self) -> usize;
    fn pack(&self, c: usize, buf: &mut Vec<f64>);
    fn unpack(&mut self, c: usize, buf: &[f64]);
}

/// Adapts a [`SeamValues`] store to FIELD's halo exchange.
struct Seam<S>(S);

impl<S: SeamValues> FieldData for Seam<S> {
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }
    fn len(&self) -> usize {
        self.0.cells()
    }
    fn resize(&mut self, n: usize) {
        assert_eq!(
            n,
            self.0.cells(),
            "a seam store is sized by the system that fills it"
        );
    }
    fn forward_size(&self) -> usize {
        S::WIDTH
    }
    fn pack_forward(&self, c: usize, buf: &mut Vec<f64>) {
        self.0.pack(c, buf);
    }
    fn unpack_forward(&mut self, c: usize, buf: &[f64]) -> usize {
        self.0.unpack(c, buf);
        S::WIDTH
    }
}

pub(crate) fn exchange<S: SeamValues>(store: &mut S, plan: &HaloPlan, comm: &dyn CommBackend) {
    if plan.is_serial() {
        return;
    }
    let mut seam = Seam(std::mem::take(store));
    halo_exchange_forward(plan, &mut seam, comm);
    *store = seam.0;
}

impl SeamValues for SplitSides {
    const WIDTH: usize = 1;
    fn cells(&self) -> usize {
        self.len()
    }
    fn pack(&self, c: usize, buf: &mut Vec<f64>) {
        buf.push(f64::from(self.finer_bits(c)));
    }
    fn unpack(&mut self, c: usize, buf: &[f64]) {
        self.set_finer_bits(c, buf[0] as u16);
    }
}

/// Give each ghost the sides on which its owner sees finer cells.
pub(crate) fn exchange_split(sides: &mut SplitSides, plan: &HaloPlan, comm: &dyn CommBackend) {
    exchange(sides, plan, comm);
}

impl SeamValues for MusclSlopes {
    const WIDTH: usize = 15;
    fn cells(&self) -> usize {
        self.0.len()
    }
    fn pack(&self, c: usize, buf: &mut Vec<f64>) {
        for s in &self.0[c] {
            buf.extend_from_slice(&[s.rho, s.rho_u, s.rho_v, s.rho_w, s.rho_e]);
        }
    }
    fn unpack(&mut self, c: usize, buf: &[f64]) {
        for (s, b) in self.0[c].iter_mut().zip(buf.as_chunks::<5>().0) {
            *s = ConsVar::new(b[0], b[1], b[2], b[3], b[4]);
        }
    }
}

impl MusclSlopes {
    /// Copy each owner's final limited slopes into its ghosts.
    pub fn exchange(&mut self, plan: &HaloPlan, comm: &dyn CommBackend) {
        exchange(self, plan, comm);
    }
}

impl SeamValues for ReconScratch {
    const WIDTH: usize = 19;
    fn cells(&self) -> usize {
        self.slope.len()
    }
    fn pack(&self, c: usize, buf: &mut Vec<f64>) {
        for s in &self.slope[c] {
            buf.extend_from_slice(&s.0);
        }
        buf.push(self.theta[c]);
    }
    fn unpack(&mut self, c: usize, buf: &[f64]) {
        for (s, b) in self.slope[c].iter_mut().zip(buf.as_chunks::<6>().0) {
            *s = Slope(*b);
        }
        self.theta[c] = buf[18];
    }
}

impl ReconScratch {
    /// Copy each owner's final limited slopes and clip scale into its ghosts.
    pub fn exchange(&mut self, plan: &HaloPlan, comm: &dyn CommBackend) {
        exchange(self, plan, comm);
    }
}

/// The point a cell reconstructs toward for its face with outward normal `normal`.
///
/// The offset along the face axis comes from the normal, because a mesh may
/// report a ghost's face centroid on the ghost's far side (a coarse cell facing
/// a finer p4est ghost). The transverse offsets come from the centroid.
#[inline]
pub(crate) fn ghost_face_point(centroid: Vec3, normal: Vec3, cell: Vec3) -> Vec3 {
    let axis = (0..3).fold(0, |a, b| {
        if normal[b].abs() > normal[a].abs() {
            b
        } else {
            a
        }
    });
    let mut point = centroid;
    point[axis] = cell[axis] + normal[axis].signum();
    point
}

/// Owner-computed centred velocity gradients for the ghosts of a halo plan.
///
/// The viscous operator averages the tangential gradients of the two cells at a
/// face. A ghost's own gradient needs edge ghosts that a face-only halo does not
/// fill, so the owner computes it and sends it.
#[derive(Default, Debug)]
pub struct SeamGradients {
    grad: Vec<[[f64; 3]; 3]>,
    has_grad: Vec<bool>,
    sent: Vec<bool>,
    fresh: bool,
}

impl SeamValues for SeamGradients {
    const WIDTH: usize = 10;
    fn cells(&self) -> usize {
        self.grad.len()
    }
    fn pack(&self, c: usize, buf: &mut Vec<f64>) {
        buf.extend_from_slice(self.grad[c].as_flattened());
        buf.push(f64::from(u8::from(self.has_grad[c])));
    }
    fn unpack(&mut self, c: usize, buf: &[f64]) {
        self.grad[c].as_flattened_mut().copy_from_slice(&buf[..9]);
        self.has_grad[c] = buf[9] != 0.0;
    }
}

impl SeamGradients {
    /// Compute the gradients of the cells `mesh`'s halo plan sends, and exchange them.
    pub fn refresh<M: StructuredMesh>(
        &mut self,
        mesh: &M,
        u: &[ConsVar],
        mask: Option<&SolidMask>,
        eos: &dyn Eos,
        comm: &dyn CommBackend,
    ) {
        let plan = mesh.halo_plan();
        self.fresh = true;
        if plan.is_serial() {
            return;
        }
        self.grad.resize(u.len(), [[0.0; 3]; 3]);
        self.has_grad.clear();
        self.has_grad.resize(u.len(), false);
        self.sent.clear();
        self.sent.resize(u.len(), false);
        let link_cells = plan.links.iter().flat_map(|l| &l.send_cells);
        let copy_cells = plan.local_copies.iter().flat_map(|l| &l.src_cells);
        for &c in link_cells.chain(copy_cells) {
            self.sent[c] = true;
        }

        let coord = axis_centre_coords(mesh);
        let is_solid = |c: usize| mask.is_some_and(|m| m.solid[c]);
        let velocity = |c: usize| {
            if is_solid(c) || !(u[c].rho > 0.0) {
                return [0.0; 3];
            }
            let w = eos.cons_to_prim(&u[c]);
            [w.u, w.v, w.w]
        };
        let ng = mesh.n_ghost();
        let [ni, nj, nk] = mesh.dims();
        for k in ng..nk + ng {
            for j in ng..nj + ng {
                for i in ng..ni + ng {
                    let raw = [i, j, k];
                    let c = mesh.idx_raw(i, j, k);
                    if self.sent[c] && !is_solid(c) {
                        self.grad[c] = centred_velocity_gradient(mesh, &coord, raw, velocity);
                        self.has_grad[c] = true;
                    }
                }
            }
        }
        exchange(self, plan, comm);
    }

    /// Refuse to assemble seam faces without gradients exchanged for this stage.
    pub(crate) fn require_fresh(&self, plan: &HaloPlan) {
        assert!(
            self.fresh || plan.is_serial(),
            "the viscous operator needs this stage's neighbour gradients on a mesh with a halo: \
             register seam_gradient_system before viscous_system (SolverPlugin does this)",
        );
    }

    /// Visit every ghost of `plan` whose owner sent a gradient, once per refresh.
    pub(crate) fn drain(&mut self, plan: &HaloPlan, mut f: impl FnMut(usize, &[[f64; 3]; 3])) {
        if !std::mem::take(&mut self.fresh) {
            return;
        }
        let link_cells = plan.links.iter().flat_map(|l| &l.recv_cells);
        let copy_cells = plan.local_copies.iter().flat_map(|l| &l.dst_cells);
        for &c in link_cells.chain(copy_cells) {
            if self.has_grad[c] {
                f(c, &self.grad[c]);
            }
        }
    }

    /// Give each ghost in `cells` its owner's gradient, so seam faces match on both sides.
    ///
    /// # Panics
    /// If `plan` moves data and [`refresh`](Self::refresh) has not run since the last use.
    pub fn apply(&mut self, plan: &HaloPlan, cells: &mut [ViscousCellState]) {
        self.require_fresh(plan);
        self.drain(plan, |c, grad| {
            cells[c].grad = *grad;
            cells[c].has_grad = true;
        });
    }
}

/// Centred velocity gradient `grad[i][j] = ∂u_i/∂x_j` at raw index `raw`.
pub(crate) fn centred_velocity_gradient<M: StructuredMesh>(
    mesh: &M,
    coord: &[Vec<f64>],
    raw: [usize; 3],
    velocity: impl Fn(usize) -> [f64; 3],
) -> [[f64; 3]; 3] {
    let mut grad = [[0.0f64; 3]; 3];
    for axis in 0..3 {
        let (mut lo, mut hi) = (raw, raw);
        lo[axis] -= 1;
        hi[axis] += 1;
        let v_lo = velocity(mesh.idx_raw(lo[0], lo[1], lo[2]));
        let v_hi = velocity(mesh.idx_raw(hi[0], hi[1], hi[2]));
        let span = coord[axis][hi[axis]] - coord[axis][lo[axis]];
        for (m, grad_m) in grad.iter_mut().enumerate() {
            grad_m[axis] = (v_hi[m] - v_lo[m]) / span;
        }
    }
    grad
}

/// `Flux`, before `viscous_system`: exchange the velocity gradients seam faces need.
pub fn seam_gradient_system<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    comm: Res<CommResource>,
    mut scratch: ResMut<crate::ViscousScratch>,
) {
    let state = reg.expect::<CfdState>("CfdState not registered");
    let mask = reg.get::<SolidMask>();
    scratch
        .seam
        .refresh(&*mesh, &state.u, mask.as_deref(), &*eos.0, &*comm.0);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ghost_face_point_uses_the_normal_when_the_centroid_is_on_the_far_side() {
        // A fine ghost at x = 1.25 (width 0.5) on the high side of a coarse cell:
        // p4est reports the face at the ghost's far side, x = 1.5.
        let p = ghost_face_point([1.5, 0.25, 0.25], [-0.25, 0.0, 0.0], [1.25, 0.25, 0.25]);
        assert!(
            p[0] < 1.25,
            "the ghost must reconstruct toward the coarse cell, got {p:?}"
        );
        assert_eq!([p[1], p[2]], [0.25, 0.25]);
    }
}
