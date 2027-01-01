//! The CFL time step, and with it the flow, does not depend on the order in which the plugins of
//! the solver and of the immersed body are added.
//!
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, StructuredMesh, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_ibm::field_geom::box_mesh;
use field_efvm_ibm::{
    AxisBox, BoxIbmPlugin, Cylinder, CylinderIbmPlugin, GhostCellIbmPluginFor, MeshBody,
    MeshIbmPlugin, MovingBodyIbmPlugin, MovingNozzle, MovingRigidBody, NozzleStateSpec, Plane,
    PlaneIbmPlugin, PrescribedMotion, RigidBodyShape, SphereBody, SphereIbmPlugin,
};
use field_efvm_solver::{
    CfdCorePlugin, CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SolverConfig,
    SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use field_efvm_steady::LocalTimeSteppingPlugin;
use grass_app::prelude::*;

const STEPS: usize = 12;
const ORDERS: u64 = 8;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Body {
    Cylinder,
    Sphere,
    Box,
    Mesh,
    Moving,
    MovingNozzle,
    /// A plate in an `(r, z)` flow.
    AxisymmetricPlate,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Solver {
    Inviscid,
    Generic,
    Viscous,
    LocalSteps,
}

/// Fastest and hottest where the bodies are, so that the cells inside them set the limit.
fn gas(x: [f64; 3]) -> ConsVar {
    let bump = (-((x[0] - 0.53).powi(2) + (x[1] - 0.47).powi(2)) / 0.02).exp();
    let u = 120.0 + 400.0 * bump;
    let p = 1.0e5 * (1.0 + 0.8 * bump);
    IdealGas::air().prim_to_cons(&PrimVar::new(1.0, u, 40.0 * x[0], 0.0, p, 0.0))
}

type Add = Box<dyn Fn(&mut App)>;

/// Time steps and final state of the owned cells. Order 0 adds the solver first.
fn flow(body: Body, solver: Solver, order: u64) -> Vec<u64> {
    let still = gas([9.0, 0.0, 0.0]);
    let config = SolverConfig { cfl: 0.3, fixed_dt: None, viscous: solver == Solver::Viscous };
    let axisymmetric = body == Body::AxisymmetricPlate;
    let walls = (0..3).fold(BoundaryRegistry::default(), |b, axis| b.with_axis(axis, SlipWall));
    let mut plugins: Vec<Add> = if axisymmetric {
        let walls = walls.with(BoundarySide::YLo, AxisSymmetry);
        vec![
            Box::new(move |app| {
                let plugin = AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(config);
                app.add_plugins(plugin).add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc());
            }),
            Box::new(|app| {
                app.add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(gas));
            }),
            Box::new(move |app| {
                app.add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(walls.clone()));
            }),
            Box::new(|app| {
                app.add_plugins(GhostCellIbmPluginFor::<AxisymmetricMesh>::new().with_slip());
            }),
        ]
    } else {
        vec![
            // Viscous and inviscid flux add to the same sum, so their order stays.
            Box::new(move |app| {
                if solver == Solver::Generic {
                    app.add_plugins(CfdCorePlugin::<UniformMesh>::new(config, gas));
                } else {
                    app.add_plugins(SolverPlugin::<UniformMesh>::new(config));
                    app.add_plugins(CfdStatePlugin::new(gas));
                }
                app.add_plugins(MusclPlugin::<UniformMesh>::hllc());
            }),
            Box::new(move |app| {
                app.add_plugins(BoundaryPlugin::<UniformMesh>::new(walls.clone()));
            }),
        ]
    };
    plugins.extend([
        Box::new(|app: &mut App| {
            app.add_plugins(IdealGasPlugin);
            app.add_resource(Viscosity::Constant(0.02));
        }) as Add,
        Box::new(|app| {
            app.add_plugins(IntegratorPlugin::rk3());
        }),
    ]);
    if solver == Solver::LocalSteps {
        plugins.push(Box::new(|app| {
            app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::enabled());
        }));
    }
    let moving = matches!(body, Body::Moving | Body::MovingNozzle);
    if !axisymmetric && !moving {
        plugins.push(Box::new(|app| {
            app.add_plugins(GhostCellIbmPluginFor::<UniformMesh>::new());
        }));
    }
    plugins.push(Box::new(move |app| {
        // Thin, so that no wall cell samples gas past the halo of its rank.
        let (lo, hi) = ([0.5, 0.3, -1.0], [0.59, 0.6, 1.0]);
        match body {
            Body::Cylinder => {
                let cylinder = Cylinder { center_xy: [0.53, 0.47], radius: 0.16 };
                app.add_plugins(CylinderIbmPlugin::new(cylinder, still));
            }
            Body::Sphere => {
                let sphere = SphereBody::fixed([0.53, 0.47, 0.0], 0.16);
                app.add_plugins(SphereIbmPlugin::new(vec![sphere], still));
            }
            Body::Box => {
                let shape = AxisBox { min: lo, max: hi };
                app.add_plugins(BoxIbmPlugin::<UniformMesh>::new(shape, still));
            }
            Body::Mesh => {
                let shape = MeshBody::from_mesh(&box_mesh(lo, hi)).unwrap();
                app.add_plugins(MeshIbmPlugin::<UniformMesh>::new(shape, still));
            }
            Body::AxisymmetricPlate => {
                let plate = Plane::new([0.45, 0.0, 0.0], [-1.0, 0.0, 0.0]);
                app.add_plugins(PlaneIbmPlugin::<AxisymmetricMesh>::new(plate, still));
            }
            Body::Moving | Body::MovingNozzle => {
                let motion = PrescribedMotion::ConstantVelocity {
                    x0: [0.4, 0.5, 0.0],
                    velocity: [600.0, -100.0, 0.0],
                    angle_z: 0.0,
                    omega_z: 0.0,
                };
                let shape = RigidBodyShape::Cylinder2D { radius: 0.16 };
                let plugin = MovingBodyIbmPlugin::<UniformMesh>::new(
                    vec![MovingRigidBody::new(0, shape, motion)],
                    still,
                );
                let spec =
                    NozzleStateSpec::TotalConditions { p0: 2.0e6, t0: 1500.0, mach_exit: 2.0 };
                let nozzle =
                    MovingNozzle::new(0, [0.0, -0.15, 0.0], [0.0, -1.0, 0.0], 0.06, spec);
                let nozzles = if body == Body::Moving { vec![] } else { vec![nozzle] };
                app.add_plugins(plugin.with_nozzles(nozzles));
            }
        }
    }));
    // A shuffle that is the same on every rank.
    let mut random = order;
    for i in (1..plugins.len()).rev().filter(|_| order > 0) {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        plugins.swap(i, (random >> 33) as usize % (i + 1));
    }

    let cells = UniformMeshConfig {
        nx: 32,
        ny: 32,
        nz: 1,
        ng: 3,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 1.0, 1.0 / 32.0],
        ..Default::default()
    };
    let mut app = App::new();
    app.add_plugins(CommPlugin).add_plugins(FieldRegistryPlugin);
    if axisymmetric {
        app.add_plugins(AxisymmetricMeshPlugin::rz(cells));
    } else {
        app.add_plugins(UniformMeshPlugin::new(cells));
    }
    plugins.iter().for_each(|add| add(&mut app));
    app.prepare();
    let mut out = Vec::new();
    for _ in 0..STEPS {
        for _ in 0..3 {
            app.run();
        }
        out.push(app.get_resource_ref::<SolverState>().unwrap().dt.to_bits());
    }
    fn states<M: StructuredMesh>(app: &App, out: &mut Vec<u64>) {
        let mesh = app.get_resource_ref::<M>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        for c in (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c)) {
            let u = state.u[c];
            out.extend([u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e].map(f64::to_bits));
        }
    }
    if axisymmetric {
        states::<AxisymmetricMesh>(&app, &mut out);
    } else {
        states::<UniformMesh>(&app, &mut out);
    }
    out
}

#[test]
fn the_time_step_does_not_depend_on_the_plugin_order() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut cases = vec![(Body::AxisymmetricPlate, Solver::Inviscid)];
    // The axisymmetric mesh is for one rank only.
    cases.retain(|_| grass_mpi::world_size() == 1);
    for body in [
        Body::Cylinder,
        Body::Sphere,
        Body::Box,
        Body::Mesh,
        Body::Moving,
        Body::MovingNozzle,
    ] {
        for solver in [Solver::Inviscid, Solver::Generic, Solver::Viscous, Solver::LocalSteps] {
            cases.push((body, solver));
        }
    }
    let mut wrong = Vec::new();
    for (body, solver) in cases {
        let right = flow(body, solver, 0);
        assert!(right.iter().all(|&b| f64::from_bits(b).is_finite()), "{body:?} {solver:?}");
        // To compare with another build: a hash of the run with the solver first.
        let hash = right.iter().fold(0xcbf29ce484222325u64, |h, b| {
            (h ^ b).wrapping_mul(0x100000001b3)
        });
        println!("FLOW {body:?} {solver:?} {hash:016x}");
        let runs = (1..=ORDERS).map(|order| flow(body, solver, order));
        let (mut steps, mut flows) = (0, 0);
        for other in runs {
            steps += usize::from(other[..STEPS] != right[..STEPS]);
            flows += usize::from(other != right);
        }
        if flows > 0 {
            wrong.push(format!("{body:?} {solver:?}: {flows} flows, {steps} with other time steps"));
        }
    }
    assert!(wrong.is_empty(), "of {ORDERS} plugin orders, these differ: {wrong:#?}");
    grass_mpi::finalize_mpi();
}
