use std::sync::Arc;

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, MeshScheduleSet, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use field_efvm_boundary::{
    boundary_system, BoundaryRegistry, IsothermalWall, RadiativeEquilibriumWall,
};
use field_efvm_eos::{
    thermal_conductivity_cp, Eos, EosResource, IdealGas, Prandtl, Viscosity, STEFAN_BOLTZMANN,
};
use field_efvm_solver::{IntegratorPlugin, SolverConfig, SolverPlugin};
use field_efvm_state::{CfdState, EddyViscosity, PrimVar, WallFaceTemperatures};
use grass_app::prelude::*;

#[test]
fn cold_wall_face_temperature() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let gas = IdealGas::air();
    let tw: f64 = 300.0;
    let h = 1.0;
    let mut failures = Vec::new();
    for path in ["ideal", "eos", "sst"] {
        let mut app = App::new();
        app.add_plugins(FieldDefaultPlugins {
            mesh: UniformMeshConfig {
                nx: 4,
                ny: 3,
                nz: 1,
                ng: 1,
                bounds_lo: [0.0; 3],
                bounds_hi: [4.0 * h, 3.0 * h, h],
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
        // Register the solver's viscous_system without adding an inviscid flux sweep.
        IntegratorPlugin::euler().build(&mut app);
        SolverPlugin::<UniformMesh>::new(SolverConfig {
            fixed_dt: Some(1e-6),
            viscous: true,
            ..Default::default()
        })
        .build(&mut app);

        let constant = Viscosity::Constant(1e-5);
        app.add_resource(constant);
        app.add_resource(BoundaryRegistry::default());
        app.prepare();
        for (t, visc, v) in [
            (500.0, constant, 0.0),
            (570.0, constant, 0.0),
            (900.0, constant, 0.0),
            (1500.0, constant, 0.0),
            (3000.0, constant, 0.0),
            (900.0, Viscosity::Sutherland, 2.0),
        ] {
            let k = |t| thermal_conductivity_cp(visc.mu(t), gas.cp(t), Prandtl::AIR);
            let gradient = (t - tw) / (0.5 * h);
            // The radiative balance uses the interior conductivity and a zero-K sink.
            let epsilon = k(t) * gradient / (STEFAN_BOLTZMANN * tw.powi(4));
            app.add_resource(visc);
            app.add_resource(
                BoundaryRegistry::default()
                    .with(BoundarySide::XLo, IsothermalWall::stationary(tw))
                    .with(BoundarySide::XHi, RadiativeEquilibriumWall::new(epsilon)),
            );
            {
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let mut state = reg.expect_mut::<CfdState>("CfdState");
                state
                    .u
                    .fill(gas.prim_to_cons(&PrimVar::new(1.0, 0.0, v, 0.0, gas.r_gas * t, t)));
                state.rhs.fill(field_efvm_state::ConsVar::ZERO);
            }
            app.run();
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.expect::<CfdState>("CfdState");
            for (wall, i) in [("isothermal", 0), ("radiative", 3)] {
                let rhs = state.rhs[mesh.idx(i, 1, 0)];
                let energy = 0.5 * (k(t) + k(tw)) * gradient / h;
                let shear = 0.5 * (visc.mu(t) + visc.mu(tw)) * v / (0.5 * h) / h;
                for (quantity, got, expected) in
                    [("energy", -rhs.rho_e, energy), ("shear", -rhs.rho_v, shear)]
                {
                    if !got.is_finite() || (got - expected).abs() > 1e-12 * expected.abs() {
                        failures.push(format!(
                            "{path} {wall} {visc:?} T={t} {quantity}: got {got}, expected {expected}"
                        ));
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
