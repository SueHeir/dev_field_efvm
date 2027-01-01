//! A system that overwrites a wall ghost after the boundary step decides the wall flux.

use std::sync::Arc;

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, MeshScheduleSet, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use field_efvm_boundary::{
    boundary_system, BoundaryCondition, BoundaryRegistry, IsothermalWall, RadiativeEquilibriumWall,
    Symmetry,
};
use field_efvm_eos::{Eos, EosResource, IdealGas, Viscosity};
use field_efvm_solver::{IntegratorPlugin, SolverConfig, SolverPlugin};
use field_efvm_state::{CfdState, EddyViscosity, PrimVar, WallFaceTemperatures};
use grass_app::prelude::*;
use grass_scheduler::Res;

const SIDES: [(BoundarySide, usize, usize); 2] =
    [(BoundarySide::XLo, 0, 1), (BoundarySide::XHi, 5, 4)];

/// Replace both walls by a symmetry plane in the lowest row, as a benchmark does upstream of a
/// plate. It knows nothing about [`WallFaceTemperatures`].
fn symmetry_in_lowest_row(mesh: Res<UniformMesh>, reg: Res<FieldRegistry>) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    for (side, ghost, cell) in SIDES {
        let interior = state.u[mesh.idx_raw(cell, 1, 1)];
        state.u[mesh.idx_raw(ghost, 1, 1)] = Symmetry.ghost(&interior, side, &IdealGas::air());
    }
}

#[test]
fn overwritten_wall_ghost() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    for path in ["ideal", "eos", "sst"] {
        for t in [330.0, 900.0] {
            let mut app = App::new();
            app.add_plugins(FieldDefaultPlugins {
                mesh: UniformMeshConfig {
                    nx: 4,
                    ny: 3,
                    nz: 1,
                    ng: 1,
                    bounds_lo: [0.0; 3],
                    bounds_hi: [4.0, 3.0, 1.0],
                    x_edges: None,
                    y_edges: None,
                    z_edges: None,
                },
            });
            app.add_resource(EosResource(Arc::new(gas)));
            if path != "eos" {
                app.add_resource(gas);
            }
            app.add_resource(WallFaceTemperatures::default());
            field_core::register_field_data!(&mut app, CfdState::default());
            if path == "sst" {
                field_core::register_field_data!(&mut app, EddyViscosity::default());
            }
            app.add_update_system(boundary_system::<UniformMesh>, MeshScheduleSet::Boundary);
            app.add_update_system(symmetry_in_lowest_row, MeshScheduleSet::PreFlux);
            IntegratorPlugin::euler().build(&mut app);
            SolverPlugin::<UniformMesh>::new(SolverConfig {
                fixed_dt: Some(1e-6),
                viscous: true,
                ..Default::default()
            })
            .build(&mut app);
            app.add_resource(Viscosity::Sutherland);
            app.add_resource(
                BoundaryRegistry::default()
                    .with(BoundarySide::XLo, IsothermalWall::stationary(300.0))
                    .with(BoundarySide::XHi, RadiativeEquilibriumWall::new(0.8)),
            );
            app.prepare();
            {
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let mut state = reg.expect_mut::<CfdState>("CfdState");
                state.u.fill(gas.prim_to_cons(&PrimVar::new(1.0, 0.0, 2.0, 0.0, gas.r_gas * t, t)));
            }
            app.run();
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            for (side, _, cell) in SIDES {
                // The uniform gas has no gradient at a symmetry plane: no heat and no shear.
                let open = state.rhs[mesh.idx_raw(cell, 1, 1)];
                assert_eq!((open.rho_e, open.rho_v), (0.0, 0.0), "{path} {side:?} T={t}");
                for row in [2, 3] {
                    let wall = state.rhs[mesh.idx_raw(cell, row, 1)];
                    assert!(
                        wall.rho_e < 0.0 && wall.rho_v < 0.0,
                        "{path} {side:?} T={t} row {row}: the wall must cool and slow the gas, got {wall:?}"
                    );
                }
            }
        }
    }
}
