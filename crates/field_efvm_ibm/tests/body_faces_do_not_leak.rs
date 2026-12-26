//! Gas must not cross the flat wall of an immersed body at rest, and the budget of a moving
//! body must close, at either flux order and in every reconstruction basis.
//!
//! A wall cell holds the mirror of the gas outside. Reconstructing either side of the face
//! breaks that symmetry and gives the wall a mass flux.
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, UniformMesh, UniformMeshConfig, Vec3,
};
use field_efvm_boundary::{BoundaryRegistry, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::{
    IbmBudget, MovingBodyIbmPlugin, MovingRigidBody, PrescribedMotion, RigidBodyShape,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, ReconstructVars,
    ReconstructionConfig, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal};
use grass_app::prelude::*;
use grass_mpi::CommResource;

const P: f64 = 1_000.0;
const T: f64 = 250.0;

/// `None` is the first-order flux.
type Order = Option<ReconstructVars>;

const ORDERS: [Order; 4] = [
    None,
    Some(ReconstructVars::Conserved),
    Some(ReconstructVars::Primitive),
    Some(ReconstructVars::Characteristic),
];

/// A sealed box with a 100 m/s wind and one body, after 100 steps. The flux plugin comes
/// first, so the body writes its wall cells after the slope pass.
fn run(order: Order, shape: RigidBodyShape, velocity: Vec3) -> App {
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
    let body = MovingRigidBody::new(
        0,
        shape,
        PrescribedMotion::ConstantVelocity { x0: [0.0; 3], velocity, angle_z: 0.0, omega_z: 0.0 },
    );
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(move |_x: Vec3| gas(100.0)))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3());
    match order {
        None => app.add_plugins(FluxPlugin::<UniformMesh>::hllc()),
        Some(vars) => app.add_plugins(
            MusclPlugin::<UniformMesh>::hllc()
                .with_reconstruction(ReconstructionConfig { vars, ..Default::default() }),
        ),
    };
    app.add_plugins(
        MovingBodyIbmPlugin::new(vec![body], gas(0.0))
            .with_wall_thermal(SolidWallThermal::MovingAdiabatic),
    )
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.3,
        fixed_dt: Some(5.0e-6),
        viscous: false,
    }));
    app.prepare();
    for _ in 0..3 * 100 {
        app.run();
    }
    app
}

fn budget(app: &App) -> IbmBudget {
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    app.get_resource_ref::<IbmBudget>().unwrap().all_reduce(&*comm.0)
}

fn gas_mass(app: &App) -> f64 {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    let owned: f64 = (0..mesh.n_cells_total())
        .filter(|&c| mesh.is_local_cell(c) && !mask.solid[c])
        .map(|c| state.u[c].rho * mesh.cell_volume(c))
        .sum();
    app.get_resource_ref::<CommResource>().unwrap().0.all_reduce_sum_f64(owned)
}

#[test]
fn gas_does_not_cross_body_faces() {
    // A plate across the whole box, its faces on cell faces.
    let plate = RigidBodyShape::RoundedBox2D { half_extents: [0.15, 5.0], corner_radius: 0.0 };
    let sphere = RigidBodyShape::Sphere { radius: 0.22 };
    let mut errors = vec![];
    for order in ORDERS {
        let app = run(order, plate, [0.0; 3]);
        let change = (gas_mass(&app) / budget(&app).initial_fluid.rho - 1.0).abs();
        errors.push((format!("{order:?}, plate at rest, gas mass"), change));

        let b = budget(&run(order, sphere, [0.0, 0.0, -180.0]));
        assert!(b.n_covered_total > 0 && b.n_fresh_total > 0);
        let e = b.closure_error();
        let open = (e.rho.abs() / b.initial_fluid.rho).max(e.rho_e.abs() / b.initial_fluid.rho_e);
        errors.push((format!("{order:?}, moving sphere, budget"), open));
    }
    for (what, error) in &errors {
        println!("{what}: {error:.1e}");
    }
    for (what, error) in &errors {
        assert!(*error < 1e-12, "{what} is off by {error:e}");
    }
    grass_mpi::finalize_mpi();
}
