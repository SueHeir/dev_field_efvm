//! A solid cell never stops the first CFL step, whatever the plugin order.
//!
//! `.github/scripts/rank-seam-tests.sh` also runs this under `mpirun`.

use std::panic::{catch_unwind, AssertUnwindSafe};

use field_core::{
    CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, UniformMesh, UniformMeshConfig,
    UniformMeshPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::field_geom::box_mesh;
use field_efvm_ibm::{
    AxisBox, BoxIbmPlugin, Cylinder, CylinderIbmPlugin, GhostCellIbmPlugin, IbmBudget,
    MeshBody, MeshIbmPlugin, MovingBodyIbmPlugin, MovingRigidBody, Plane, PlaneIbmPlugin, PrescribedMotion,
    RigidBodyShape, SphereBody, SphereIbmPlugin,
};
use field_efvm_solver::{
    CfdCorePlugin, CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SolverConfig,
    SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask};
use grass_app::prelude::*;
use grass_mpi::CommResource;

const N: usize = 16;
const LO: [f64; 3] = [0.3, 0.3, -1.0];
const HI: [f64; 3] = [0.7, 0.7, 2.0];

#[derive(Clone, Copy, Debug, PartialEq)]
enum Body {
    Cylinder,
    Sphere,
    Plane,
    Box,
    Mesh,
    Moving,
}

fn good() -> ConsVar {
    IdealGas::air().prim_to_cons(&PrimVar::new(1.2, 50.0, 0.0, 0.0, 1.0e5, 0.0))
}

fn inside(body: Body, x: [f64; 3]) -> bool {
    let r2 = (x[0] - 0.5).powi(2) + (x[1] - 0.5).powi(2);
    match body {
        Body::Cylinder | Body::Moving => r2 < 0.04,
        Body::Sphere => r2 + x[2].powi(2) < 0.04,
        Body::Plane => x[0] > 0.7,
        Body::Box | Body::Mesh => (0..3).all(|a| x[a] > LO[a] && x[a] < HI[a]),
    }
}

fn add_body(app: &mut App, body: Body) {
    let axis_box = AxisBox { min: LO, max: HI };
    match body {
        Body::Cylinder => {
            let c = Cylinder { center_xy: [0.5, 0.5], radius: 0.2 };
            app.add_plugins(CylinderIbmPlugin::new(c, good()));
        }
        Body::Sphere => {
            let s = SphereBody::fixed([0.5, 0.5, 0.0], 0.2);
            app.add_plugins(SphereIbmPlugin::new(vec![s], good()));
        }
        Body::Plane => {
            let p = Plane::new([0.7, 0.0, 0.0], [-1.0, 0.0, 0.0]);
            app.add_plugins(PlaneIbmPlugin::<UniformMesh>::new(p, good()));
        }
        Body::Box => {
            app.add_plugins(BoxIbmPlugin::<UniformMesh>::new(axis_box, good()));
        }
        Body::Mesh => {
            let m = MeshBody::from_mesh(&box_mesh(LO, HI)).unwrap();
            app.add_plugins(MeshIbmPlugin::<UniformMesh>::new(m, good()));
        }
        Body::Moving => {
            let b = MovingRigidBody::new(
                0,
                RigidBodyShape::Cylinder2D { radius: 0.2 },
                PrescribedMotion::Stationary { position: [0.5, 0.5, 0.0], angle_z: 0.0 },
            );
            app.add_plugins(MovingBodyIbmPlugin::new(vec![b], good()));
        }
    }
}

/// Runs four steps with the body interior set to `fill`; returns the failure, if any.
fn run(body: Body, fill: ConsVar, body_first: bool, generic: bool) -> Option<String> {
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(UniformMeshConfig {
            nx: N,
            ny: N,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 1.0, 1.0 / N as f64],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }))
        .add_plugins(IdealGasPlugin);
    let init = move |x: [f64; 3]| if inside(body, x) { fill } else { good() };
    let config = SolverConfig { cfl: 0.3, fixed_dt: None, viscous: false };
    let solver = |app: &mut App| {
        if generic {
            app.add_plugins(CfdCorePlugin::<UniformMesh>::new(config, init));
        } else {
            app.add_plugins(CfdStatePlugin::new(init));
            app.add_plugins(SolverPlugin::<UniformMesh>::new(config));
        }
    };
    if !body_first {
        solver(&mut app);
    }
    if body != Body::Moving {
        app.add_plugins(GhostCellIbmPlugin);
    }
    add_body(&mut app, body);
    if body_first {
        solver(&mut app);
    }
    app.add_plugins(MusclPlugin::<UniformMesh>::hllc())
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(BoundaryRegistry::default()))
        .add_plugins(IntegratorPlugin::rk3());
    let stopped = catch_unwind(AssertUnwindSafe(|| {
        app.prepare();
        for _ in 0..12 {
            app.run();
        }
    }))
    .err()
    .map(|e| e.downcast_ref::<String>().cloned().unwrap_or_else(|| "panic".into()));
    if stopped.is_some() {
        return stopped;
    }
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let count = |f: &dyn Fn(usize) -> bool| {
        let n = (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c) && f(c)).count();
        comm.all_reduce_sum_f64(n as f64)
    };
    let solid = count(&|c| mask.solid[c]);
    let bad = count(&|c| {
        let u = &state.u[c];
        !(u.rho > 0.0 && IdealGas::air().pressure(u) > 0.0)
    });
    if let Some(budget) = app.get_resource_ref::<IbmBudget>() {
        let mass = comm.all_reduce_sum_f64(budget.initial_fluid.rho);
        let expected = 1.2 * (1.0 - solid / (N * N) as f64) / N as f64;
        if (mass - expected).abs() > 1.0e-12 {
            return Some(format!("initial fluid mass {mass}, expected {expected}"));
        }
    }
    let step = app.get_resource_ref::<SolverState>().unwrap().step;
    (solid == 0.0 || bad > 0.0 || step != 4)
        .then(|| format!("{solid} solid cells, {bad} unusable cells, step {step}"))
}

#[test]
fn a_solid_interior_never_stops_the_first_step() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let nan = ConsVar::new(f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    let mut failed = Vec::new();
    for body in
        [Body::Cylinder, Body::Sphere, Body::Plane, Body::Box, Body::Mesh, Body::Moving]
    {
        for (name, fill) in [("zero", ConsVar::ZERO), ("NaN", nan)] {
            for body_first in [true, false] {
                for generic in [false, true] {
                    if let Some(e) = run(body, fill, body_first, generic) {
                        failed.push(format!(
                            "{body:?}, {name} interior, body_first={body_first}, \
                             generic={generic}: {e}"
                        ));
                    }
                }
            }
        }
    }
    grass_mpi::finalize_mpi();
    assert!(failed.is_empty(), "{} failed:\n{}", failed.len(), failed.join("\n"));
}
