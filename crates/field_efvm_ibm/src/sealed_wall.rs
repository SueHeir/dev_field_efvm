//! Opt-in inviscid wall flux that lets no gas through the staircase faces of a body at rest.
//!
//! The ghost-cell mirror gives a wall cell one state, sampled at its image point. That is
//! not the mirror of the gas cell across each of its faces, so on a curved body the Riemann
//! flux carries mass through the wall. Here each face reflects the gas cell next to it. The
//! viscous flux does not change.
//!
//! Meant for viscous flow around no-slip bodies at rest.
//!
//! Not for inviscid flow: there it acts as a frictionless staircase, whatever the wall setting.
//!
//! With moving bodies only the budget closes: the gas mass still drifts as cells are covered
//! and uncovered (6e-5 for a sphere on 24 cells, against 0.7e-5 without this plugin).

use std::marker::PhantomData;

use field_core::{
    halo_exchange_forward, register_field_data, BoundarySide, FieldRegistry, FvMesh,
    MeshScheduleSet, StructuredMesh, UniformMesh, Vec3,
};
use field_efvm_boundary::BoundaryRegistry;
use field_efvm_eos::{Eos, EosResource};
use field_efvm_riemann::RiemannFlux;
use field_efvm_solver::{muscl_face_states, MusclSlopes, RiemannFluxResource};
use field_efvm_state::{CfdState, ConsVar, SolidMask};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use grass_scheduler::Res;

use crate::moving_body::MOVING_WALL_VELOCITY;
use crate::{IbmGhostCells, MovingBodies, MovingNozzleCells, SolidWallVelocity};

/// The sealed cells, with halo cells and the ghosts across a periodic boundary; once
/// registered it seals the walls.
#[derive(field_core::FieldData, Default)]
pub struct SealedBodyWalls {
    /// Solid cells except full nozzle exits.
    #[forward]
    sealed: Vec<bool>,
    /// Surface velocity of the body at each wall cell.
    #[forward]
    velocity: Vec<[f64; 3]>,
}

impl SealedBodyWalls {
    /// Whether gas next to `cell` meets a sealed wall.
    pub(crate) fn seals(&self, cell: usize) -> bool {
        self.sealed[cell]
    }

    /// Flux along `nhat`, from owner to other, through the face between gas `u_gas` and wall
    /// cell `wall`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn flux(
        &self,
        flux: &dyn RiemannFlux,
        eos: &dyn Eos,
        u_gas: &ConsVar,
        wall: usize,
        velocity_bc: SolidWallVelocity,
        nhat: Vec3,
        gas_is_owner: bool,
    ) -> ConsVar {
        let uw = self.velocity[wall];
        let mut p = eos.cons_to_prim(u_gas);
        let rel = [p.u - uw[0], p.v - uw[1], p.w - uw[2]];
        let back = match velocity_bc {
            SolidWallVelocity::NoSlip => rel,
            SolidWallVelocity::Slip => {
                let n = rel[0] * nhat[0] + rel[1] * nhat[1] + rel[2] * nhat[2];
                nhat.map(|c| n * c)
            }
        };
        p.u -= 2.0 * back[0];
        p.v -= 2.0 * back[1];
        p.w -= 2.0 * back[2];
        let mirror = eos.prim_to_cons(&p);
        if gas_is_owner {
            flux.flux_normal(u_gas, &mirror, eos, nhat)
        } else {
            flux.flux_normal(&mirror, u_gas, eos, nhat)
        }
    }
}

/// `PreFlux`, after the wall cells are listed: marks the sealed cells and their velocity.
fn mark_sealed_walls<M: StructuredMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    comm: Res<CommResource>,
    ghosts: Res<IbmGhostCells>,
    nozzles: Option<Res<MovingNozzleCells>>,
    sides: Option<Res<BoundaryRegistry>>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut walls = reg.expect_mut::<SealedBodyWalls>("SealedBodyWalls not registered");
    let walls = &mut *walls;
    let n = mesh.n_cells_total();
    walls.sealed.clear();
    walls.sealed.resize(n, false);
    walls.velocity.clear();
    walls.velocity.resize(n, [0.0; 3]);
    let exit = |c: usize| {
        nozzles.as_deref().is_some_and(|n| n.is_nozzle_cell.get(c).copied().unwrap_or(false))
    };
    for c in (0..n).filter(|&c| mesh.is_local_cell(c) && mask.solid[c] && !exit(c)) {
        walls.sealed[c] = true;
    }
    for (c, info) in &ghosts.cells {
        walls.velocity[*c] = info.wall_velocity;
    }
    halo_exchange_forward(mesh.halo_plan(), walls, &*comm.0);

    // The halo leaves out the ghosts that `StructuredBoundaryPlugin` wraps on one rank.
    let Some(sides) = sides else { return };
    let dims = mesh.dims();
    mesh.for_each_face(&mut |f| {
        let Some(patch) = f.patch else { return };
        let side = BoundarySide::from_index(patch).expect("valid boundary side");
        if sides.is_periodic(side) {
            let across = dims[patch as usize / 2] - 1;
            let repeats = if f.other > f.owner {
                f.owner - (f.other - f.owner) * across
            } else {
                f.owner + (f.owner - f.other) * across
            };
            walls.sealed[f.other] = walls.sealed[repeats];
            walls.velocity[f.other] = walls.velocity[repeats];
        }
    });
}

/// `PostFlux`: replaces the flux through each body wall face; nozzle exits keep theirs.
#[allow(clippy::too_many_arguments)]
fn seal_wall_faces<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    flux: Res<RiemannFluxResource>,
    slopes: Option<Res<MusclSlopes>>,
    moving: Option<Res<MovingBodies>>,
    velocity_bc: Option<Res<SolidWallVelocity>>,
) {
    let mask = reg.expect::<SolidMask>("SolidMask not registered");
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    let walls = reg.expect::<SealedBodyWalls>("SealedBodyWalls not registered");
    let velocity_bc = if moving.is_some() {
        MOVING_WALL_VELOCITY
    } else {
        velocity_bc.as_deref().copied().unwrap_or_default()
    };
    let eos: &dyn Eos = &*eos.0;
    let flux: &dyn RiemannFlux = &*flux.0;
    let slopes = slopes.as_deref().map(|s| s.0.as_slice()).filter(|s| !s.is_empty());
    mesh.for_each_face(&mut |f| {
        let gas_is_owner = !mask.solid[f.owner];
        let (gas, wall) = if gas_is_owner { (f.owner, f.other) } else { (f.other, f.owner) };
        let an = f.area_normal;
        let area = (an[0] * an[0] + an[1] * an[1] + an[2] * an[2]).sqrt();
        if mask.solid[gas] || !mesh.is_local_cell(gas) || !walls.seals(wall) || area == 0.0 {
            return;
        }
        let nhat = an.map(|c| c / area);
        let (left, right) = match slopes {
            Some(s) => muscl_face_states(&*mesh, &state.u, s, Some(&*mask), f),
            None => (state.u[f.owner], state.u[f.other]),
        };
        let old = flux.flux_normal(&left, &right, eos, nhat);
        let new = walls.flux(flux, eos, &state.u[gas], wall, velocity_bc, nhat, gas_is_owner);
        let sign = if gas_is_owner { 1.0 } else { -1.0 };
        state.rhs[gas] += (old - new) * (sign * area / mesh.cell_volume(gas));
    });
}

/// Seals the walls of immersed bodies against inviscid mass flux. Add it after the body
/// plugin, and not together with [`SolidWallInviscidFluxPlugin`](crate::SolidWallInviscidFluxPlugin).
pub struct SealedBodyWallPlugin<M: StructuredMesh = UniformMesh> {
    _marker: PhantomData<fn() -> M>,
}

impl<M: StructuredMesh> Default for SealedBodyWallPlugin<M> {
    fn default() -> Self {
        Self { _marker: PhantomData }
    }
}

impl<M: StructuredMesh + 'static> Plugin for SealedBodyWallPlugin<M> {
    fn build(&self, app: &mut App) {
        register_field_data!(app, SealedBodyWalls::default());
        app.add_update_system(mark_sealed_walls::<M>, MeshScheduleSet::PreFlux);
        app.add_update_system(seal_wall_faces::<M>, MeshScheduleSet::PostFlux);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["sealed_body_walls"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["field_efvm_state", "eos", "riemann_flux", "ibm_ghost_cell"]
    }
}
