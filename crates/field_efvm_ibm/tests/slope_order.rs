//! Second-order slopes next to an immersed wall use the wall cells of the same Runge-Kutta
//! stage, whether the flux plugin or the body is added first: the flow is the same bit for bit.
//!
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, StructuredMesh,
    UniformMesh, UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_ibm::{
    Cylinder, CylinderIbmPlugin, GhostCellIbmPluginFor, MovingBodyIbmPlugin, MovingRigidBody,
    Plane, PlaneIbmPlugin, PrescribedMotion, RigidBodyShape, SolidWallThermal,
};
use field_efvm_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, PositivityClip, ReconstructVars,
    ReconstructionConfig, SlopeLimiter, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use grass_app::prelude::*;

const STAGES: usize = 30;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Body {
    Still,
    Moving,
    /// A plate in an `(r, z)` flow.
    Axisymmetric,
}

fn gas(x: [f64; 3]) -> ConsVar {
    let bump = (-((x[0] - 0.4).powi(2) + (x[1] - 0.45).powi(2)) / 0.02).exp();
    IdealGas::air().prim_to_cons(&PrimVar::new(
        1.0 + 0.5 * bump,
        120.0,
        45.0 * (std::f64::consts::TAU * x[0]).sin(),
        0.0,
        1.0e5 * (1.0 + 0.8 * bump),
        0.0,
    ))
}

fn flow<M: StructuredMesh>(app: &mut App) -> Vec<[u64; 5]> {
    app.prepare();
    for _ in 0..STAGES {
        app.run();
    }
    let mesh = app.get_resource_ref::<M>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let owned = (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c));
    owned
        .map(|c| state.u[c])
        .map(|u| [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e].map(f64::to_bits))
        .collect()
}

fn run(body: Body, recon: ReconstructionConfig, guard: bool, flux_first: bool) -> Vec<[u64; 5]> {
    let cells = UniformMeshConfig {
        nx: 32,
        ny: 32,
        nz: 1,
        ng: 3,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 1.0, 1.0 / 32.0],
        ..Default::default()
    };
    let limiter = SlopeLimiter::MonotonizedCentral;
    let solver = SolverConfig { cfl: 0.3, fixed_dt: None, viscous: body != Body::Axisymmetric };
    let still = gas([9.0; 3]);
    let walls = (0..3).fold(BoundaryRegistry::default(), |b, axis| b.with_axis(axis, SlipWall));
    let mut app = App::new();
    app.add_plugins(CommPlugin).add_plugins(FieldRegistryPlugin);

    if body == Body::Axisymmetric {
        let plate = Plane::new([0.7, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        app.add_plugins(AxisymmetricMeshPlugin::rz(cells))
            .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(gas))
            .add_plugins(IdealGasPlugin);
        let flux = |app: &mut App| {
            let plugin = AxisymFluxPlugin::<AxisymmetricMesh>::hllc()
                .with_muscl(limiter)
                .with_reconstruction(recon);
            app.add_plugins(if guard { plugin.with_slope_guard() } else { plugin });
        };
        if flux_first {
            flux(&mut app);
        }
        app.add_plugins(GhostCellIbmPluginFor::<AxisymmetricMesh>::new().with_slip())
            .add_plugins(PlaneIbmPlugin::<AxisymmetricMesh>::new(plate, still));
        if !flux_first {
            flux(&mut app);
        }
        app.add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(
            walls.with(BoundarySide::YLo, AxisSymmetry),
        ))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(solver));
        return flow::<AxisymmetricMesh>(&mut app);
    }

    app.add_plugins(UniformMeshPlugin::new(cells))
        .add_plugins(CfdStatePlugin::new(gas))
        .add_plugins(IdealGasPlugin);
    app.add_resource(Viscosity::Constant(0.02));
    let flux = |app: &mut App| {
        let plugin =
            MusclPlugin::<UniformMesh>::hllc().with_limiter(limiter).with_reconstruction(recon);
        app.add_plugins(if guard { plugin.with_slope_guard() } else { plugin });
    };
    if flux_first {
        flux(&mut app);
    }
    let center = [0.53, 0.47];
    if body == Body::Still {
        app.add_plugins(GhostCellIbmPluginFor::<UniformMesh>::new()).add_plugins(
            CylinderIbmPlugin::new(Cylinder { center_xy: center, radius: 0.16 }, still),
        );
        app.add_resource(SolidWallThermal::Isothermal(500.0));
    } else {
        let motion = PrescribedMotion::ConstantVelocity {
            x0: [center[0], center[1], 0.0],
            velocity: [300.0, 200.0, 0.0],
            angle_z: 0.0,
            omega_z: 0.0,
        };
        let shape = RigidBodyShape::Cylinder2D { radius: 0.16 };
        let bodies = vec![MovingRigidBody::new(0, shape, motion)];
        app.add_plugins(MovingBodyIbmPlugin::new(bodies, still));
    }
    if !flux_first {
        flux(&mut app);
    }
    app.add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(walls))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(solver));
    flow::<UniformMesh>(&mut app)
}

fn reconstructions() -> Vec<(&'static str, ReconstructionConfig, bool)> {
    let clip = PositivityClip::default();
    vec![
        ("unlimited", ReconstructionConfig::unlimited(), false),
        ("guarded", ReconstructionConfig::unlimited(), true),
        ("default", ReconstructionConfig::default(), false),
        ("primitive", ReconstructionConfig { vars: ReconstructVars::Primitive, clip }, false),
        (
            "characteristic",
            ReconstructionConfig { vars: ReconstructVars::Characteristic, clip },
            false,
        ),
    ]
}

#[test]
fn slopes_do_not_depend_on_the_plugin_order() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut wrong = Vec::new();
    for body in [Body::Still, Body::Moving, Body::Axisymmetric] {
        // The axisymmetric mesh is for one rank only.
        if body == Body::Axisymmetric && grass_mpi::world_size() > 1 {
            continue;
        }
        for (name, recon, guard) in reconstructions() {
            let (body_first, flux_first) = (run(body, recon, guard, false), run(body, recon, guard, true));
            assert!(body_first.iter().flatten().all(|&b| f64::from_bits(b).is_finite()));
            let differ = body_first.iter().zip(&flux_first).filter(|(a, b)| a != b).count();
            // To compare with another build: a hash of the order that was always right.
            let hash = body_first.iter().flatten().fold(0xcbf29ce484222325u64, |h, b| {
                (h ^ b).wrapping_mul(0x100000001b3)
            });
            println!("FLOW {body:?} {name} {hash:016x}");
            if differ > 0 {
                wrong.push(format!("{body:?} {name}: {differ} of {} cells", body_first.len()));
            }
        }
    }
    assert!(wrong.is_empty(), "the plugin order changes the flow: {wrong:#?}");
    grass_mpi::finalize_mpi();
}
