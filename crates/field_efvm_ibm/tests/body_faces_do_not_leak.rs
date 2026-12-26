//! Gas must not cross an immersed body at rest, at either flux order.
//!
//! A wall cell holds the mirror of the gas outside. Reconstructing either side of the face
//! breaks that symmetry and gives the wall a mass flux.
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use field_core::*;
use field_efvm_boundary::{BoundaryRegistry, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::{MovingBodyIbmPlugin, MovingRigidBody, PrescribedMotion, RigidBodyShape};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin,
    ReconstructionConfig, ReconstructVars, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal};
use grass_app::prelude::*;
use grass_mpi::CommResource;

const P: f64 = 1_000.0;
const T: f64 = 250.0;

#[derive(Clone, Copy, Debug)]
enum Order {
    First,
    Second,
    SecondPrimitive,
}

/// Relative change of the gas mass over 100 steps of a 100 m/s wind onto a plate that spans
/// a sealed box, its faces on cell faces.
fn mass_change(order: Order) -> f64 {
    let gas = |u: f64| -> ConsVar {
        IdealGas::air().prim_to_cons(&PrimVar::new(P / (287.05 * T), u, 0.0, 0.0, P, T))
    };
    let mesh = UniformMeshConfig {
        nx: 16,
        ny: 16,
        nz: 16,
        ng: 2,
        bounds_lo: [-0.6; 3],
        bounds_hi: [0.6; 3],
        ..Default::default()
    };
    let mut bcs = BoundaryRegistry::default();
    for side in [
        BoundarySide::XLo,
        BoundarySide::XHi,
        BoundarySide::YLo,
        BoundarySide::YHi,
        BoundarySide::ZLo,
        BoundarySide::ZHi,
    ] {
        bcs.set(side, SlipWall);
    }
    let plate = MovingRigidBody::new(
        0,
        RigidBodyShape::RoundedBox2D { half_extents: [0.15, 5.0], corner_radius: 0.0 },
        PrescribedMotion::Stationary { position: [0.0; 3], angle_z: 0.0 },
    );
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(move |_x: Vec3| gas(100.0)))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3());
    match order {
        Order::First => app.add_plugins(FluxPlugin::<UniformMesh>::hllc()),
        Order::Second => app.add_plugins(MusclPlugin::<UniformMesh>::hllc()),
        Order::SecondPrimitive => app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_reconstruction(
            ReconstructionConfig { vars: ReconstructVars::Primitive, ..Default::default() },
        )),
    };
    app.add_plugins(
        MovingBodyIbmPlugin::new(vec![plate], gas(0.0)).with_wall_thermal(SolidWallThermal::MovingAdiabatic),
    )
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.3,
        fixed_dt: Some(5.0e-6),
        viscous: false,
    }));
    app.prepare();
    let mass = |app: &App| -> f64 {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        let mask = reg.expect::<SolidMask>("SolidMask");
        let owned: f64 = (0..mesh.n_cells_total())
            .filter(|&c| mesh.is_local_cell(c) && !mask.solid[c])
            .map(|c| state.u[c].rho * mesh.cell_volume(c))
            .sum();
        app.get_resource_ref::<CommResource>().unwrap().0.all_reduce_sum_f64(owned)
    };
    let before = mass(&app);
    for _ in 0..3 * 100 {
        app.run();
    }
    (mass(&app) / before - 1.0).abs()
}

#[test]
fn gas_does_not_cross_a_plate_at_rest() {
    let changes = [Order::First, Order::Second, Order::SecondPrimitive].map(|order| {
        let change = mass_change(order);
        println!("{order:?}: gas mass changes by {change:.1e}");
        (order, change)
    });
    for (order, change) in changes {
        assert!(change < 1e-12, "{order:?}: gas mass changes by {change:e}");
    }
}
