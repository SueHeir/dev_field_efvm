//! A nozzle on a sphere blows its specified flow and thrust at any grid and position, and a
//! one tilted along a grid axis, on a sphere or a flat wall, blows them to 2 %.
//! Run with `mpirun -np 1`, `2` and `4` as well: a rank seam then cuts the nozzle rim.

use field_core::{
    BoundarySide, CommPlugin, FieldRegistryPlugin, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{BoundaryRegistry, SlipWall, StructuredBoundaryPlugin, SupersonicOutflow};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::{
    IbmBudget, MovingBodyIbmPlugin, MovingNozzle, MovingNozzleCells, MovingRigidBody,
    NozzleStateSpec, PrescribedMotion, RigidBodyShape,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use field_efvm_state::{ConsVar, PrimVar};
use grass_app::prelude::*;
use grass_mpi::{CommResource, SingleProcessComm};

const R_BODY: f64 = 0.35;
const R_NOZZLE: f64 = 0.14;
const SPEC: NozzleStateSpec = NozzleStateSpec::TotalConditions {
    p0: 5.0e5,
    t0: 1500.0,
    mach_exit: 1.5,
};

/// Quiescent air at 1 bar and 300 K.
fn ambient() -> ConsVar {
    let gas = IdealGas::air();
    let rho = 1.0e5 / (gas.r_gas * 300.0);
    gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, 1.0e5, 300.0))
}

/// Motion from `x0` at `speed` in the direction of the jet, `-axis`.
fn descent(axis: usize, x0: [f64; 3], speed: f64) -> PrescribedMotion {
    let mut velocity = [0.0; 3];
    velocity[axis] = -speed;
    PrescribedMotion::ConstantVelocity {
        x0,
        velocity,
        angle_z: 0.0,
        omega_z: 0.0,
    }
}

/// Nozzle at the lowest point of the sphere along `axis`.
fn nozzle(axis: usize) -> MovingNozzle {
    let (mut center, mut normal) = ([0.0; 3], [0.0; 3]);
    center[axis] = -R_BODY;
    normal[axis] = -1.0;
    MovingNozzle::new(0, center, normal, R_NOZZLE, SPEC)
}

/// The nozzle side of the sphere in the axisymmetric plane, with cells of `1 / (30 k)` m.
fn axisymmetric(k: usize, offset: f64, speed: f64) -> App {
    let cfg = UniformMeshConfig {
        nx: 30 * k,
        ny: 18 * k,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 0.6, 0.05],
        ..Default::default()
    };
    let h = 1.0 / (30 * k) as f64;
    let bcs = BoundaryRegistry::default()
        .with_axis(0, SupersonicOutflow)
        .with(BoundarySide::YLo, AxisSymmetry)
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with_axis(2, SlipWall);
    let shape = RigidBodyShape::Cylinder2D { radius: R_BODY };
    let body = MovingRigidBody::new(0, shape, descent(0, [0.8 + offset * h, 0.0, 0.0], speed));
    let solver = SolverConfig {
        cfl: 0.35,
        viscous: false,
        fixed_dt: None,
    };
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(cfg))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(|_| ambient()))
        .add_plugins(IdealGasPlugin)
        .add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(StructuredBoundaryPlugin::<AxisymmetricMesh>::new(bcs))
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(solver))
        .add_plugins(
            MovingBodyIbmPlugin::<AxisymmetricMesh>::for_mesh(vec![body], ambient())
                .with_axisymmetric(true)
                .with_nozzles(vec![nozzle(0)]),
        );
    app
}

/// Runs an app on this rank alone.
struct ThisRankAlone;

impl Plugin for ThisRankAlone {
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

/// Unit vector `tilt` degrees from `-axis`, towards the axis before it.
fn tilted(axis: usize, tilt: f64) -> [f64; 3] {
    let (sin, cos) = tilt.to_radians().sin_cos();
    let mut jet = [0.0; 3];
    jet[axis] = -cos;
    jet[axis - 1] = sin;
    jet
}

/// The sphere in a box of `n * n * n` cells, with a nozzle that blows along `jet`.
fn sphere_3d(n: usize, offset: f64, jet: [f64; 3], speed: f64, alone: bool) -> App {
    let cfg = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: n,
        ng: 2,
        bounds_lo: [-0.5, -0.5, 0.0],
        bounds_hi: [0.5, 0.5, 1.0],
        ..Default::default()
    };
    let h = 1.0 / n as f64;
    let bcs = BoundaryRegistry::default()
        .with_axis(0, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SupersonicOutflow);
    let shape = RigidBodyShape::Sphere { radius: R_BODY };
    let motion = PrescribedMotion::ConstantVelocity {
        x0: [0.1, 0.0, 0.62 + offset * h],
        velocity: jet.map(|c| c * speed),
        angle_z: 0.0,
        omega_z: 0.0,
    };
    let body = MovingRigidBody::new(0, shape, motion);
    let nozzle = MovingNozzle::new(0, jet.map(|c| c * R_BODY), jet, R_NOZZLE, SPEC).into_3d();
    cartesian(cfg, bcs, body, nozzle, alone)
}

/// Depth of the slit cases [m].
const DEPTH: f64 = 0.05;

/// A slit nozzle in the flat side of a box that is turned by `tilt` degrees, on `n * n` cells.
fn slit(n: usize, tilt: f64, alone: bool) -> App {
    let cfg = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [2.0, 2.0, DEPTH],
        ..Default::default()
    };
    let bcs = BoundaryRegistry::default()
        .with_axis(0, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SlipWall);
    let shape = RigidBodyShape::RoundedBox2D {
        half_extents: [0.4, 0.3],
        corner_radius: 0.05,
    };
    let motion = PrescribedMotion::Stationary {
        position: [1.03, 1.2, 0.5 * DEPTH],
        angle_z: tilt.to_radians(),
    };
    let body = MovingRigidBody::new(0, shape, motion);
    let nozzle = MovingNozzle::new(0, [0.0, -0.3, 0.0], [0.0, -1.0, 0.0], R_NOZZLE, SPEC);
    cartesian(cfg, bcs, body, nozzle, alone)
}

/// A body with a nozzle on a Cartesian mesh, on all ranks or on this rank `alone`.
fn cartesian(
    cfg: UniformMeshConfig,
    bcs: BoundaryRegistry,
    body: MovingRigidBody,
    nozzle: MovingNozzle,
    alone: bool,
) -> App {
    let mut app = App::new();
    if alone {
        app.add_plugins(ThisRankAlone);
    } else {
        app.add_plugins(CommPlugin);
    }
    app.add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(cfg))
        .add_plugins(CfdStatePlugin::new(|_| ambient()))
        .add_plugins(IdealGasPlugin)
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            viscous: false,
            fixed_dt: None,
        }))
        .add_plugins(
            MovingBodyIbmPlugin::new(vec![body], ambient())
                .with_nozzles(vec![nozzle]),
        );
    app
}

/// Exit area, flow and thrust relative to the specified nozzle, budget error, and the
/// momentum of all gas along `jet` [kg m/s]. The body moves at `speed` along `jet`.
fn measure(mut app: App, area: f64, jet: [f64; 3], speed: f64) -> [f64; 5] {
    app.prepare();
    let gas = IdealGas::air();
    let (rho, p, _, v_rel) = SPEC.evaluate(&gas);
    let v = v_rel + speed;
    let along = |c: ConsVar| jet[0] * c.rho_u + jet[1] * c.rho_v + jet[2] * c.rho_w;
    let global = |app: &App| {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        let budget = app.get_resource_ref::<IbmBudget>().unwrap().all_reduce(&*comm.0);
        (app.get_resource_ref::<SolverState>().unwrap().time, budget)
    };
    let run_to = |app: &mut App, t_end: f64| {
        while app.get_resource_ref::<SolverState>().unwrap().time < t_end {
            for _ in 0..3 {
                app.run();
            }
        }
    };
    let exit_area = {
        let comm = app.get_resource_ref::<CommResource>().unwrap();
        let cells = app.get_resource_ref::<MovingNozzleCells>().unwrap();
        comm.all_reduce_sum_f64(cells.effective_area)
    };
    run_to(&mut app, 9.0e-4);
    let (t1, b1) = global(&app);
    let gained = b1.nozzle_flux * (1.0 / t1);
    let thrust = along(gained);
    let err = b1.closure_error();
    let scale = b1.initial_fluid.rho;
    let momentum = err.rho_u.abs().max(err.rho_v.abs()).max(err.rho_w.abs());
    let closure = (err.rho.abs() / scale)
        .max(momentum / (scale * 300.0))
        .max(err.rho_e.abs() / b1.initial_fluid.rho_e);
    [
        exit_area / area,
        gained.rho / (rho * v * area),
        thrust / ((rho * v * v + p) * area),
        closure,
        along(b1.current_fluid),
    ]
}

#[test]
fn nozzle_on_a_sphere_blows_the_specified_flow_and_thrust() {
    #[cfg(feature = "mpi_backend")]
    let serial = grass_mpi::world_size() == 1;
    #[cfg(not(feature = "mpi_backend"))]
    let serial = true;
    // The fine grids take minutes without optimisation.
    let debug = cfg!(debug_assertions);
    let mut wrong = Vec::new();
    let mut check = |name: String, tol: f64, [area, flow, thrust, closure, _]: [f64; 5]| {
        println!("{name}: area {area:.4} flow {flow:.9} thrust {thrust:.9} budget {closure:.1e}");
        let near = |x: f64| (x - 1.0).abs() <= tol;
        // The area is that of the first position, not a mean.
        if !((area - 1.0).abs() <= 1.5 * tol && near(flow) && near(thrust) && closure < 1e-11) {
            wrong.push(name);
        }
    };
    let circle = std::f64::consts::PI * R_NOZZLE * R_NOZZLE;
    let down = tilted(2, 0.0);
    for speed in [0.0, 60.0] {
        for offset in [0.0, 0.3] {
            // The axisymmetric mesh runs on one rank only.
            for k in (1..=if debug { 2 } else { 3 }).filter(|_| serial) {
                let app = axisymmetric(k, offset, speed);
                let result = measure(app, circle, [-1.0, 0.0, 0.0], speed);
                check(format!("axisymmetric {k}x, offset {offset}, {speed} m/s"), 1e-9, result);
            }
            for &n in if debug { &[16][..] } else { &[16, 22, 28] } {
                let app = sphere_3d(n, offset, down, speed, false);
                let result = measure(app, circle, down, speed);
                check(format!("3-D {n} cells, offset {offset}, {speed} m/s"), 1e-9, result);
            }
        }
    }
    let slit_area = 2.0 * R_NOZZLE * DEPTH;
    for tilt in [5.0, 15.0, 29.0] {
        for &n in if debug { &[48][..] } else { &[48, 96] } {
            let result = measure(slit(n, tilt, false), slit_area, tilted(1, tilt), 0.0);
            check(format!("slit {n} cells, tilted {tilt} degrees"), 0.02, result);
        }
        for &(n, speed) in if debug { &[(16, 0.0)][..] } else { &[(16, 0.0), (28, 0.0), (22, 60.0)] } {
            let jet = tilted(2, tilt);
            let result = measure(sphere_3d(n, 0.3, jet, speed, false), circle, jet, speed);
            check(format!("3-D {n} cells, tilted {tilt} degrees, {speed} m/s"), 0.02, result);
        }
    }
    assert!(wrong.is_empty(), "wrong nozzles: {wrong:#?}");
    if !serial {
        let straight = |alone| measure(sphere_3d(16, 0.0, down, 60.0, alone), circle, down, 60.0);
        let jet = tilted(2, 29.0);
        let sideways = |alone| measure(sphere_3d(16, 0.3, jet, 60.0, alone), circle, jet, 60.0);
        let turned = |alone| measure(slit(48, 29.0, alone), slit_area, tilted(1, 29.0), 0.0);
        for [together, alone] in [
            [straight(false), straight(true)],
            [sideways(false), sideways(true)],
            [turned(false), turned(true)],
        ] {
            let gas = together[4] / alone[4] - 1.0;
            assert!(gas.abs() < 1e-11, "{together:?} on all ranks, {alone:?} on one");
        }
    }
    #[cfg(feature = "mpi_backend")]
    grass_mpi::finalize_mpi();
}
