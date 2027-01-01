//! A moving nozzle blows the gas of the run: exit state, flux and budget belong to one gas.
//!
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::Arc;

use field_core::{
    CommPlugin, FieldRegistry, FieldRegistryPlugin, UniformMesh, UniformMeshConfig,
    UniformMeshPlugin,
};
use field_efvm_boundary::{
    BoundaryRegistry, IsothermalWall, NoSlipWall, SlipWall, StructuredBoundaryPlugin,
};
use field_efvm_eos::{
    Eos, EosResource, IdealGas, Prandtl, SutherlandParams, ThermallyPerfectGas, TransportModel,
};
use field_efvm_ibm::{
    IbmBudget, MovingBodyIbmPlugin, MovingNozzle, MovingNozzleCells, MovingRigidBody,
    NozzleStateSpec, PrescribedMotion, RigidBodyShape, SolidWallThermal,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState, ThermallyPerfectGasPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use grass_app::prelude::*;
use grass_mpi::CommResource;

const HALF_WIDTH: f64 = 0.08;
const DEPTH: f64 = 0.05;
const P: f64 = 1000.0;
const T: f64 = 300.0;
/// Supersonic, so the gas outside does not change it. The exit has 1000 K.
const SPEC: NozzleStateSpec =
    NozzleStateSpec::TotalConditions { p0: 9_500.0, t0: 1_800.0, mach_exit: 2.0 };

/// A box of slip walls with a block as its ceiling, and a slit nozzle in the block.
///
/// `wall` and `body` are temperatures of isothermal walls; without them the walls are adiabatic.
fn sealed(
    eos: Arc<dyn Eos + Send + Sync>,
    install: impl Fn(&mut App),
    blows: bool,
    viscous: bool,
    [wall, body]: [Option<f64>; 2],
) -> App {
    let gas = move |x: [f64; 3]| {
        let u = if viscous { 40.0 * (3.0 * x[1]).sin() } else { 0.0 };
        eos.prim_to_cons(&PrimVar::new(P / (eos.r_gas() * T), u, 0.0, 0.0, P, T))
    };
    let still = gas([0.0; 3]);
    let shape = RigidBodyShape::RoundedBox2D { half_extents: [2.0, 0.60], corner_radius: 0.0 };
    let at_rest = PrescribedMotion::Stationary { position: [1.0, 1.7, 0.5 * DEPTH], angle_z: 0.0 };
    let mut plugin = MovingBodyIbmPlugin::new(vec![MovingRigidBody::new(0, shape, at_rest)], still);
    if let Some(t) = body {
        plugin = plugin.with_wall_thermal(SolidWallThermal::Isothermal(t));
    }
    let nozzle = MovingNozzle::new(0, [0.0, -0.60, 0.0], [0.0, -1.0, 0.0], HALF_WIDTH, SPEC);
    let sides = BoundaryRegistry::default().with_axis(2, SlipWall);
    let sides = if let Some(t) = wall {
        let wall = IsothermalWall::stationary(t);
        sides.with_axis(0, wall).with_axis(1, wall)
    } else if viscous {
        sides.with_axis(0, NoSlipWall).with_axis(1, NoSlipWall)
    } else {
        sides.with_axis(0, SlipWall).with_axis(1, SlipWall)
    };
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(UniformMeshConfig {
            nx: 40,
            ny: 40,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [2.0, 2.0, DEPTH],
            ..Default::default()
        }))
        .add_plugins(CfdStatePlugin::new(gas));
    install(&mut app);
    app.add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(sides))
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.35,
            viscous,
            // Small enough for helium. A CFL step would read wall cells deep in the block, whose
            // samples lie too far away on four ranks.
            fixed_dt: Some(2e-6),
        }))
        .add_plugins(if blows { plugin.with_nozzles(vec![nozzle]) } else { plugin });
    app.prepare();
    app
}

fn steps(app: &mut App, n: usize) {
    for _ in 0..3 * n {
        app.run();
    }
}

fn budget(app: &App) -> (f64, IbmBudget) {
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let time = app.get_resource_ref::<SolverState>().unwrap().time;
    (time, app.get_resource_ref::<IbmBudget>().unwrap().all_reduce(&*comm.0))
}

/// Flux through the exit and gain of the gas, as parts of the one-dimensional nozzle of `gas`;
/// and the state in the cells behind the exit.
fn check_flux(app: &mut App, gas: &IdealGas, name: &str) {
    let (t0, b0) = budget(app);
    steps(app, 60);
    let (t1, b1) = budget(app);
    let per_time = 1.0 / (t1 - t0);
    let flux = (b1.nozzle_flux - b0.nozzle_flux) * per_time;
    let gain = (b1.current_fluid - b0.current_fluid) * per_time;
    let area = 2.0 * HALF_WIDTH * DEPTH;
    let (flow, thrust, power) = (
        SPEC.analytic_mass_flow(gas, area),
        SPEC.analytic_gross_thrust(gas, area),
        SPEC.analytic_energy_flux_rel(gas, area),
    );
    for (what, got, want) in [
        ("mass flow", flux.rho, flow),
        ("thrust", -flux.rho_v, thrust),
        ("energy flow", flux.rho_e, power),
        ("gain of mass", gain.rho, flow),
        ("gain of energy", gain.rho_e, power),
    ] {
        assert!((got / want - 1.0).abs() < 1e-9, "{name}: {what} {got}, not {want}");
    }
    let (rho, p, t, speed) = SPEC.evaluate(gas);
    let fields = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = fields.expect::<CfdState>("CfdState");
    let cells = app.get_resource_ref::<MovingNozzleCells>().unwrap();
    for (c, _) in cells.cells.iter().filter(|(_, info)| info.area_fraction >= 1.0) {
        let q = gas.cons_to_prim(&state.u[*c]);
        for (what, got, want) in
            [("density", q.rho, rho), ("pressure", q.p, p), ("temperature", q.t, t), ("speed", -q.v, speed)]
        {
            assert!((got / want - 1.0).abs() < 1e-12, "{name}: {what} behind the exit {got}, not {want}");
        }
    }
}

fn ideal(gas: IdealGas) -> impl Fn(&mut App) {
    move |app| {
        app.add_plugins(IdealGasPlugin);
        app.add_resource(gas);
        app.add_resource(EosResource(Arc::new(gas)));
    }
}

/// The same gas as a user's own equation of state, without an `IdealGas` resource.
struct Own(IdealGas);

impl Eos for Own {
    fn cons_to_prim(&self, u: &ConsVar) -> PrimVar {
        self.0.cons_to_prim(u)
    }
    fn prim_to_cons(&self, p: &PrimVar) -> ConsVar {
        self.0.prim_to_cons(p)
    }
    fn pressure(&self, u: &ConsVar) -> f64 {
        self.0.pressure(u)
    }
    fn sound_speed(&self, u: &ConsVar) -> f64 {
        self.0.sound_speed(u)
    }
    fn r_gas(&self) -> f64 {
        self.0.r_gas
    }
    fn is_calorically_perfect(&self) -> bool {
        true
    }
    fn cp(&self, t: f64) -> f64 {
        self.0.cp(t)
    }
    fn enthalpy(&self, t: f64) -> f64 {
        self.0.enthalpy(t)
    }
}

const HELIUM: IdealGas = IdealGas { gamma: 5.0 / 3.0, r_gas: 2077.1 };
const NITROGEN: IdealGas = IdealGas { gamma: 1.4, r_gas: 296.803 };

#[test]
fn a_nozzle_blows_the_gas_of_the_run() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut wrong: Vec<String> = Vec::new();
    let mut case = |name: &str, run: &mut dyn FnMut()| {
        if let Err(e) = catch_unwind(AssertUnwindSafe(run)) {
            let text = e.downcast_ref::<String>().cloned();
            let text = text.or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string()));
            wrong.push(format!("{name}: {}", text.unwrap_or_default()));
        }
    };
    for (name, gas) in [("air", IdealGas::air()), ("nitrogen", NITROGEN), ("helium", HELIUM)] {
        case(name, &mut || {
            check_flux(&mut sealed(Arc::new(gas), ideal(gas), true, false, [None; 2]), &gas, name);
        });
    }
    case("an own equation of state", &mut || {
        let install = |app: &mut App| {
            app.add_plugins(ThermallyPerfectGasPlugin::air());
            app.add_resource(EosResource(Arc::new(Own(HELIUM))));
        };
        check_flux(&mut sealed(Arc::new(HELIUM), install, true, false, [None; 2]), &HELIUM, "own");
    });
    // The relations at the exit are those of a calorically perfect gas.
    case("a thermally perfect gas with a nozzle", &mut || {
        let air = Arc::new(ThermallyPerfectGas::air());
        let install = |app: &mut App| {
            app.add_plugins(ThermallyPerfectGasPlugin::air());
        };
        let refused = catch_unwind(AssertUnwindSafe(|| sealed(air.clone(), install, true, false, [None; 2])));
        let error = refused.err().expect("must be refused at the start");
        let text = error.downcast_ref::<&str>().map(|s| s.to_string());
        let text = text.or_else(|| error.downcast_ref::<String>().cloned()).unwrap_or_default();
        assert!(text.contains("calorically perfect"), "refused with another message: {text}");
    });
    // Without a nozzle the body takes any gas, and the viscous budget uses what the viscous
    // operator uses.
    type Install = Box<dyn Fn(&mut App)>;
    /// Name, gas, what to install, and the temperatures of the domain walls and of the body.
    type ViscousCase = (&'static str, Arc<dyn Eos + Send + Sync>, Install, [Option<f64>; 2]);
    let air = IdealGas::air();
    let tp: Install = Box::new(|app| {
        app.add_plugins(ThermallyPerfectGasPlugin::air());
    });
    let own_transport: Install = Box::new(move |app| {
        ideal(air)(app);
        app.add_resource(TransportModel::sutherland(SutherlandParams::AIR_WHITE, Prandtl(0.6)));
    });
    let cases: [ViscousCase; 6] = [
        ("thermally perfect", Arc::new(ThermallyPerfectGas::air()), tp, [None; 2]),
        ("helium", Arc::new(HELIUM), Box::new(ideal(HELIUM)), [None; 2]),
        ("warm walls", Arc::new(air), Box::new(ideal(air)), [Some(400.0), None]),
        // The first cell is hotter than 1.9 times the wall.
        ("cold walls", Arc::new(air), Box::new(ideal(air)), [Some(100.0), None]),
        ("warm body", Arc::new(air), Box::new(ideal(air)), [None, Some(400.0)]),
        ("own transport", Arc::new(air), own_transport, [Some(400.0), None]),
    ];
    for (name, eos, install, temperatures) in cases {
        case(&format!("viscous budget, {name}"), &mut || {
            let mut app = sealed(eos.clone(), &*install, false, true, temperatures);
            steps(&mut app, 60);
            let b = budget(&app).1;
            let error = b.closure_error();
            let scale = b.domain_boundary_flux.rho_u.abs();
            assert!(scale > 0.0 && error.rho_u.abs() < 1e-10 * scale, "x momentum {error:?}, {scale}");
            let energy = error.rho_e / b.current_fluid.rho_e;
            assert!(energy.abs() < 1e-12, "energy {energy}");
        });
    }
    grass_mpi::finalize_mpi();
    assert!(wrong.is_empty(), "{wrong:#?}");
}
