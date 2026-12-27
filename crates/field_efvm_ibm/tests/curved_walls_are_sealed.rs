//! `SealedBodyWallPlugin` keeps the gas mass around a curved body at rest, lets nothing but
//! the jet through a body with a nozzle, and keeps the budget of a moving body.
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use field_core::*;
use field_efvm_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::*;
use field_efvm_solver::*;
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask, SolidWallThermal};
use grass_app::prelude::*;
use grass_mpi::CommResource;

const P: f64 = 1_000.0;
const T: f64 = 250.0;

fn gas(u: f64) -> ConsVar {
    IdealGas::air().prim_to_cons(&PrimVar::new(P / (287.05 * T), u, 0.0, 0.0, P, T))
}

/// `None` is first order.
type Order = Option<ReconstructVars>;
const ORDERS: [Order; 4] = [
    None,
    Some(ReconstructVars::Conserved),
    Some(ReconstructVars::Primitive),
    Some(ReconstructVars::Characteristic),
];

#[derive(Clone, Copy)]
struct Case {
    shape: RigidBodyShape,
    order: Order,
    sealed: bool,
    /// Velocity along x.
    speed: f64,
    /// Exit radius of a nozzle that blows along x.
    nozzle: Option<f64>,
    slip_setting: bool,
    periodic: Wrap,
}

/// What wraps the x axis, with a body lying across its boundary.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Wrap {
    None,
    BoundaryPlugin,
    Halo,
}

const SPHERE: Case = Case {
    shape: RigidBodyShape::Sphere { radius: 0.25 },
    order: None,
    sealed: true,
    speed: 0.0,
    nozzle: None,
    slip_setting: false,
    periodic: Wrap::None,
};

/// A 100 m/s wind onto the body in a closed box, after 20 steps.
fn run(case: Case) -> App {
    let mesh = UniformMeshConfig {
        nx: 16,
        ny: 16,
        nz: 16,
        ng: 2,
        bounds_lo: [-0.6; 3],
        bounds_hi: [0.6; 3],
        ..Default::default()
    };
    let walls = BoundaryRegistry::default().with_axis(1, SlipWall).with_axis(2, SlipWall);
    let walls = if case.periodic == Wrap::None {
        walls.with_axis(0, SlipWall)
    } else {
        walls.with_axis(0, Periodic)
    };
    let mesh = UniformMeshPlugin::new(mesh)
        .with_halo_periodicity(HaloPeriodicity::on([case.periodic == Wrap::Halo, false, false]));
    // Off centre, so that no symmetry hides a leak.
    let starts = if case.periodic == Wrap::None { vec![0.013] } else { vec![-0.55, 0.65] };
    let bodies = starts.into_iter().enumerate().map(|(id, x)| {
        let motion = PrescribedMotion::ConstantVelocity {
            x0: [x, -0.021, 0.008],
            velocity: [case.speed, 0.0, 0.0],
            angle_z: 0.0,
            omega_z: 0.0,
        };
        MovingRigidBody::new(id as u32, case.shape, motion)
    });
    let mut body = MovingBodyIbmPlugin::new(bodies.collect(), gas(0.0))
        .with_wall_thermal(SolidWallThermal::MovingAdiabatic);
    if let Some(radius) = case.nozzle {
        let jet = NozzleStateSpec::ExitState {
            rho: 3.0 * P / (287.05 * 300.0),
            p: 3.0 * P,
            t: 300.0,
            exit_speed_rel: 500.0,
        };
        let nozzle = MovingNozzle::new(0, [0.25, 0.0, 0.0], [1.0, 0.0, 0.0], radius, jet).into_3d();
        body = body.with_nozzles(vec![nozzle]);
    }
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(mesh)
        .add_plugins(CfdStatePlugin::new(move |_x: Vec3| gas(100.0)))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(walls))
        .add_plugins(IntegratorPlugin::rk3());
    match case.order {
        None => app.add_plugins(FluxPlugin::<UniformMesh>::hllc()),
        Some(vars) => app.add_plugins(
            MusclPlugin::<UniformMesh>::hllc()
                .with_reconstruction(ReconstructionConfig { vars, ..Default::default() }),
        ),
    };
    app.add_plugins(body);
    if case.sealed {
        app.add_plugins(SealedBodyWallPlugin::<UniformMesh>::default());
    }
    if case.slip_setting {
        app.add_resource(SolidWallVelocity::Slip);
    }
    app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.3,
        fixed_dt: Some(1.0e-5),
        viscous: false,
    }));
    app.prepare();
    for _ in 0..3 * 20 {
        app.run();
    }
    app
}

fn budget(app: &App) -> IbmBudget {
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    app.get_resource_ref::<IbmBudget>().unwrap().all_reduce(&*comm.0)
}

/// Relative change of the gas mass.
fn mass_change(app: &App) -> f64 {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    let owned: f64 = (0..mesh.n_cells_total())
        .filter(|&c| mesh.is_local_cell(c) && !mask.solid[c])
        .map(|c| state.u[c].rho * mesh.cell_volume(c))
        .sum();
    let mass = app.get_resource_ref::<CommResource>().unwrap().0.all_reduce_sum_f64(owned);
    (mass / budget(app).initial_fluid.rho - 1.0).abs()
}

/// Largest relative error of the mass and energy budgets.
fn budget_error(app: &App) -> f64 {
    let b = budget(app);
    let e = b.closure_error();
    (e.rho.abs() / b.initial_fluid.rho).max(e.rho_e.abs() / b.initial_fluid.rho_e)
}

/// Number of faces between gas and a fully covered nozzle cell that the jet, along x, does not
/// leave through.
fn side_faces(app: &App) -> f64 {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let mask = reg.expect::<SolidMask>("SolidMask");
    let cells = app.get_resource_ref::<MovingNozzleCells>().unwrap();
    let mut n = 0.0;
    mesh.for_each_face(&mut |f| {
        let solid = if mask.solid[f.owner] { f.owner } else { f.other };
        let wall = f.patch.is_none() && mask.solid[f.owner] != mask.solid[f.other];
        if wall && f.area_normal[0] == 0.0 && cells.is_nozzle_cell[solid] {
            n += 1.0;
        }
    });
    app.get_resource_ref::<CommResource>().unwrap().0.all_reduce_sum_f64(n)
}

#[test]
fn sealed_walls_conserve() {
    let cylinder = RigidBodyShape::Cylinder2D { radius: 0.25 };
    let mut errors = vec![];
    for shape in [SPHERE.shape, cylinder] {
        let open = mass_change(&run(Case { shape, sealed: false, ..SPHERE }));
        println!("{shape:?} at rest, not sealed: {open:.1e}");
        assert!(open > 1e-6, "the image-point mirror no longer leaks: {open:e}");
        for order in ORDERS {
            let app = run(Case { shape, order, ..SPHERE });
            errors.push((format!("{shape:?} at rest, {order:?}, gas mass"), mass_change(&app)));
        }
    }
    for order in ORDERS {
        for slip_setting in [false, true] {
            let app = run(Case { order, speed: 180.0, nozzle: Some(0.09), slip_setting, ..SPHERE });
            let b = budget(&app);
            assert!(b.nozzle_flux.rho > 0.0 && b.n_covered_total > 0 && b.n_fresh_total > 0);
            let what = format!("moving with a nozzle, {order:?}, slip={slip_setting}, budget");
            errors.push((what, budget_error(&app)));
        }
    }
    // The budget closes even if gas crosses the wall, so check the wall flux itself. Only the
    // wide nozzle has cells that it covers in full and that also touch gas sideways.
    for (radius, wide) in [(0.09, false), (0.17, true)] {
        for order in ORDERS {
            let app = run(Case { order, nozzle: Some(radius), ..SPHERE });
            assert_eq!(side_faces(&app) > 0.0, wide, "radius {radius}");
            let b = budget(&app);
            assert!(b.nozzle_flux.rho > 0.0);
            let through_wall = (b.ibm_wall_flux.rho / b.nozzle_flux.rho).abs();
            let what = format!("at rest with a nozzle of radius {radius}, {order:?}");
            errors.push((format!("{what}, wall flux / jet"), through_wall));
            errors.push((format!("{what}, budget"), budget_error(&app)));
        }
    }
    let ranks = run(SPHERE).get_resource_ref::<CommResource>().unwrap().0.size();
    for periodic in [Wrap::BoundaryPlugin, Wrap::Halo] {
        // The boundary plugin wraps only a mesh that one rank holds.
        if periodic == Wrap::BoundaryPlugin && ranks > 1 {
            continue;
        }
        for order in ORDERS {
            let case = Case { order, periodic, ..SPHERE };
            let what = format!("across a periodic boundary, {periodic:?}, {order:?}");
            errors.push((format!("{what}, gas mass"), mass_change(&run(case))));
            let moving = run(Case { speed: 180.0, nozzle: Some(0.09), ..case });
            errors.push((format!("{what}, moving, budget"), budget_error(&moving)));
        }
    }
    for (what, error) in &errors {
        println!("{what}: {error:.1e}");
    }
    let failed: Vec<_> = errors.iter().filter(|(_, e)| *e >= 1e-12).collect();
    assert!(failed.is_empty(), "not conserved: {failed:#?}");
    grass_mpi::finalize_mpi();
}
