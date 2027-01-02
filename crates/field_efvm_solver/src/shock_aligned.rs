//! Extra dissipation on the faces along a strong shock, against the shock instability ("carbuncle").
//!
//! Fluxes that resolve contacts, such as HLLC and AUSM+-up, do not damp differences along a strong shock
//! that lies along the grid. The front then loses its shape, and a false jet can grow on the axis of a
//! blunt body. [`ShockAlignedDissipationPlugin`] blends the chosen flux toward [`Rusanov`] there.
//!
//! # Which faces
//!
//! - **The shock.** Each cell measures the pressure ratio of its two neighbours on each axis, and uses it where
//!   the gas slows down along that axis as the jump conditions of a shock ask for. So an expansion is none, nor is
//!   gas that seeps into a porous body, where drag holds the pressure. The ratio is the interface test of Quirk
//!   (Int. J. Numer. Methods Fluids 18:555, 1994, Eq. 6), taken per cell. Two more cells on both sides of the shock
//!   count too; second-order runs need them.
//! - **The faces along it.** The velocity changes only along the normal of a shock, so its jump gives the direction
//!   of the shock, whatever the shape of the cells. A face is damped if the shock lies along it, fully up to a slope
//!   of 1/4 (14°) and not at all from 1/2 (27°). The rotated schemes (Ren, Comput. Fluids 32:1379, 2003; Nishikawa
//!   and Kitamura, J. Comput. Phys. 227:2560, 2008) use the velocity jump for the direction too. They weigh two
//!   fluxes at every face, also in a boundary layer.
//!
//! The faces across the shock keep the chosen flux, so the shock does not get thicker.
//!
//! # Limits
//!
//! - Faces at a domain boundary and between gas and an immersed body keep the chosen flux.
//! - Where a strong shock meets a boundary layer, the faces along the wall inside the shock are damped. Behind a
//!   shock of Mach 3, with a layer of a few cells, friction and heat changed by up to 7 % within 10 cells, by
//!   2 % up to 60 cells and by 0.4 % at 100.
//! - At the shoulder of an immersed blunt body, beyond 65° from the nose, the pressure jumps from step to step of
//!   the staircase, and a few faces at the wall are damped; with cells four times as long as wide from 45° to 65° on.
//!   **At second order this can change the wall heat there by tens of percent** (up to 58 % at Mach 10), and that of the
//!   whole body by a few percent. Finer cells do not help. Up to 50° it changes nothing. Do not use the heat of the
//!   shoulder with this plugin.
//! - Weak shocks are not damped: none below about Mach 1.3, all fully from about Mach 2.
//! - On a sheared mesh the slope counts from the axes, not from the faces.
//! - Gas that is stopped by a porous body can trigger it a little if it arrives faster than about a sixth of its
//!   speed of sound.
//! - The instability can also show on shocks at other angles, which stay as they are.
//! - All flux plugins of this crate and the axisymmetric one use it. A program with its own loop over the
//!   faces must call [`ShockAlignedDissipation::apply`]. The SST turbulence model carries its quantities with
//!   the undamped mass flux. The two-temperature solver has a blend of its own.

use std::marker::PhantomData;

use field_core::{CartesianMesh, FieldRegistry, HaloPlan, MeshScheduleSet};
use field_efvm_eos::{Eos, EosResource};
use field_efvm_riemann::{try_axis_and_sign, RiemannFlux, RotatedFlux, Rusanov};
use field_efvm_state::{CfdState, ConsVar, SolidMask};
use grass_app::prelude::*;
use grass_mpi::{CommBackend, CommResource};
use grass_scheduler::{Res, ResMut};

use crate::seam::{exchange, SeamValues};
use crate::{RkStage, SolverState};

/// The pressure ratios over two cells between which the damping grows from nothing to full.
const RATIO: [f64; 2] = [1.5, 2.0];
/// The slope of the shock to the grid between which the damping falls from full to nothing.
const SLANT: [f64; 2] = [0.25, 0.5];
/// The jump of the pressure times that of the volume per mass, over the square of the loss of speed. It is 1 for
/// every shock, at rest or moving, and about that in the cells inside a captured one. The damping falls from full
/// to nothing between the two values.
const PUSH: [f64; 2] = [2.0, 4.0];

/// Cells around the shock that count as well.
const BAND: usize = 2;

/// 0 up to the first of `limits`, 1 from the second, and a line in between.
#[inline]
fn rise(x: f64, limits: [f64; 2]) -> f64 {
    ((x - limits[0]) / (limits[1] - limits[0])).clamp(0.0, 1.0)
}

/// Marks wall cells and the ghosts of domain boundaries.
const NO_SENSOR: [f64; 3] = [-1.0; 3];

/// Shock sensor of every cell. Exists only if [`ShockAlignedDissipationPlugin`] was added.
#[derive(Default)]
pub struct ShockAlignedDissipation {
    /// Share of the diffusive flux at the faces of each axis, or [`NO_SENSOR`].
    share: Vec<[f64; 3]>,
    /// Whether any share of the cell is above 0.
    marked: Vec<bool>,
    /// The gas cells of this rank, and those of them beside a ghost.
    gas: Vec<usize>,
    edge: Vec<usize>,
    /// Pressure of the gas cells of this rank, and not a number elsewhere.
    pressure: Vec<f64>,
}

fn mark(marked: &mut Vec<bool>, share: &[[f64; 3]]) {
    marked.clear();
    marked.extend(share.iter().map(|s| s.iter().any(|&s| s > 0.0)));
}

/// The mean of `value` over the cells `near`, or that of `own` without any.
#[inline]
fn mean(near: &[usize], own: usize, mut value: impl FnMut(usize) -> f64) -> f64 {
    match near {
        [] => value(own),
        [n] => value(*n),
        _ => near.iter().map(|&n| value(n)).sum::<f64>() / near.len() as f64,
    }
}

impl SeamValues for ShockAlignedDissipation {
    const WIDTH: usize = 3;
    fn cells(&self) -> usize {
        self.share.len()
    }
    fn pack(&self, c: usize, buf: &mut Vec<f64>) {
        buf.extend_from_slice(&self.share[c]);
    }
    fn unpack(&mut self, c: usize, buf: &[f64]) {
        self.share[c].copy_from_slice(&buf[..3]);
    }
}

impl ShockAlignedDissipation {
    /// Measure the pressure jumps of all cells. The ghosts must hold the states of this stage.
    pub fn refresh<M: CartesianMesh>(
        &mut self,
        mesh: &M,
        u: &[ConsVar],
        mask: Option<&SolidMask>,
        eos: &dyn Eos,
        plan: &HaloPlan,
        comm: &dyn CommBackend,
    ) {
        let solid = |c: usize| mask.is_some_and(|m| m.solid[c]);
        let Self { share, gas, edge, pressure, .. } = self;
        gas.clear();
        gas.extend((0..u.len()).filter(|&c| mesh.is_local_cell(c) && !solid(c)));
        pressure.clear();
        pressure.resize(u.len(), f64::NAN);
        for &c in &*gas {
            pressure[c] = eos.pressure(&u[c]);
        }
        share.clear();
        share.resize(u.len(), NO_SENSOR);
        edge.clear();
        for &c in &*gas {
            let mut beside_ghost = false;
            let mut largest = [0.0f64; 3];
            for axis in 0..3 {
                // A wall or a missing neighbour counts as more of the same gas.
                let sides = [false, true].map(|hi| {
                    let near = mesh.axis_neighbors(c, axis, hi);
                    if near.iter().any(|&n| solid(n)) { &[] } else { near }
                });
                let [lo, hi] = sides.map(|near| {
                    mean(near, c, |n| {
                        if pressure[n].is_nan() {
                            beside_ghost = true;
                            eos.pressure(&u[n])
                        } else {
                            pressure[n]
                        }
                    })
                });
                let (least, most) = (lo.min(hi), lo.max(hi));
                if !(least > 0.0 && most > RATIO[0] * least) {
                    continue;
                }
                let lost: [f64; 3] = std::array::from_fn(|k| {
                    let [lo, hi] = sides.map(|near| mean(near, c, |n| u[n].velocity()[k]));
                    lo - hi
                });
                let volume = sides.map(|near| mean(near, c, |n| 1.0 / u[n].rho));
                let squeezed = if hi > lo { volume[0] - volume[1] } else { volume[1] - volume[0] };
                let push = (most - least) * squeezed / (lost[axis] * lost[axis]);
                if lost[axis] > 0.0 && squeezed > 0.0 && push < PUSH[1] {
                    let strength = rise(most / least, RATIO) * (1.0 - rise(push, PUSH));
                    for k in (0..3).filter(|&k| k != axis) {
                        let slant = 1.0 - rise(lost[k].abs() / lost[axis], SLANT);
                        largest[k] = largest[k].max(strength * slant);
                    }
                }
            }
            share[c] = largest;
            if beside_ghost {
                edge.push(c);
            }
        }
        exchange(self, plan, comm);

        // The cells around those in the shock count as well.
        mark(&mut self.marked, &self.share);
        for _ in 0..BAND {
            let Self { share, marked, gas, edge, .. } = self;
            let sides = |c: usize| (0..6).flat_map(move |s| mesh.axis_neighbors(c, s / 2, s % 2 == 1).iter().copied());
            let inside = gas.iter().filter(|&&c| marked[c]).flat_map(|&c| sides(c).map(move |n| (c, n)));
            let across = edge.iter().flat_map(|&c| sides(c).filter(|&n| marked[n]).map(move |n| (n, c)));
            let wider: Vec<_> = inside.chain(across).map(|(from, to)| (to, share[from])).collect();
            for (to, near) in wider {
                if share[to] != NO_SENSOR {
                    share[to] = std::array::from_fn(|k| share[to][k].max(near[k]));
                }
            }
            exchange(self, plan, comm);
            mark(&mut self.marked, &self.share);
        }
    }

    /// Share of the diffusive flux at the face between the cells `a` and `b` with normal `n`, 0 to 1.
    #[inline]
    pub fn weight(&self, a: usize, b: usize, n: [f64; 3]) -> f64 {
        if !(self.marked[a] || self.marked[b]) {
            return 0.0;
        }
        let (a, b) = (&self.share[a], &self.share[b]);
        if a[0] < 0.0 || b[0] < 0.0 {
            return 0.0;
        }
        let axis = (1..3).fold(0, |m, k| if n[k].abs() > n[m].abs() { k } else { m });
        a[axis].max(b[axis])
    }

    /// The flux `chosen` through the face between the cells `a` and `b`, blended toward [`Rusanov`] if the
    /// face lies along a strong shock. `n` is the unit normal from `a` to `b`.
    ///
    /// The diffusive flux takes the states `u` of the two cells, also if `chosen` is of second order.
    #[inline]
    pub fn apply(
        &self,
        chosen: ConsVar,
        u: &[ConsVar],
        eos: &dyn Eos,
        n: [f64; 3],
        [a, b]: [usize; 2],
        mask: Option<&SolidMask>,
    ) -> ConsVar {
        let w = self.weight(a, b, n);
        if w == 0.0 || mask.is_some_and(|m| m.solid[a] || m.solid[b]) {
            return chosen;
        }
        let (left, right) = (&u[a], &u[b]);
        let diffusive = if try_axis_and_sign(&n).is_ok() {
            Rusanov.flux_normal(left, right, eos, n)
        } else {
            RotatedFlux(Rusanov).flux_normal(left, right, eos, n)
        };
        chosen * (1.0 - w) + diffusive * w
    }
}

/// `PreFlux`: fill [`ShockAlignedDissipation`] in the first stage of each time step. The other stages use the
/// same values: a shock moves by less than the two cells by which the sensor is wider.
pub fn shock_sensor_system<M: CartesianMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    comm: Res<CommResource>,
    step: Option<Res<SolverState>>,
    mut shock: ResMut<ShockAlignedDissipation>,
) {
    let state = reg.expect::<CfdState>("CfdState not registered");
    if step.is_some_and(|s| s.rk_stage != RkStage::First) && shock.share.len() == state.u.len() {
        return;
    }
    let mask = reg.get::<SolidMask>();
    shock.refresh(&*mesh, &state.u, mask.as_deref(), &*eos.0, mesh.halo_plan(), &*comm.0);
}

/// Damps the faces along strong shocks, see the [module documentation](self). Without it nothing changes.
///
/// Add it beside any flux plugin. It has no effect on [`Rusanov`] itself.
pub struct ShockAlignedDissipationPlugin<M: CartesianMesh> {
    _marker: PhantomData<fn() -> M>,
}

impl<M: CartesianMesh> Default for ShockAlignedDissipationPlugin<M> {
    fn default() -> Self {
        Self { _marker: PhantomData }
    }
}

impl<M: CartesianMesh> Plugin for ShockAlignedDissipationPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_resource(ShockAlignedDissipation::default());
        app.add_update_system(shock_sensor_system::<M>, MeshScheduleSet::PreFlux);
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "mesh", "riemann_flux"]
    }
}
