//! Ducts fed with a mass flow at a stated temperature, while their pressure rises or falls.

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use field_efvm_boundary::{
    BoundaryCondition, BoundaryPlugin, BoundaryRegistry, MassFlowInflow, PressureOutlet, SlipWall,
    SubsonicInflow, SupersonicOutflow,
};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{
    inflow_misfit_summary, CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, RkStage,
    SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, InflowMisfits, PrimVar};
use grass_app::prelude::*;

const P: f64 = 1e5;
const T: f64 = 300.0;
/// Mass flow per area; 34 m/s, Mach 0.1, at `P` and `T`.
const FLOW: f64 = 40.0;

/// A duct of length 1 and cross-section 1 with `n` cells, filled with gas at rest.
fn duct<I: BoundaryCondition + 'static, O: BoundaryCondition + 'static>(
    n: usize,
    inflow: I,
    end: O,
    (p, t): (f64, f64),
) -> App {
    duct_from(n, inflow, end, move |_| (p, t, 0.0))
}

/// The same duct, filled with gas of pressure, temperature and speed `start(x)`.
fn duct_from<I: BoundaryCondition + 'static, O: BoundaryCondition + 'static>(
    n: usize,
    inflow: I,
    end: O,
    start: impl Fn(f64) -> (f64, f64, f64) + Send + Sync + 'static,
) -> App {
    let air = IdealGas::air();
    let start = move |x: f64| {
        let (p, t, u) = start(x);
        air.prim_to_cons(&PrimVar::new(p / (air.r_gas * t), u, 0.0, 0.0, p, t))
    };
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: n,
            ny: 1,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0; 3],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(move |x| start(x[0])))
    .add_plugins(IdealGasPlugin)
    .add_plugins(MusclPlugin::<UniformMesh>::hllc())
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(
        BoundaryRegistry::default()
            .with_axis(1, SlipWall)
            .with_axis(2, SlipWall)
            .with(BoundarySide::XLo, inflow)
            .with(BoundarySide::XHi, end),
    ))
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.5,
        fixed_dt: None,
        viscous: false,
    }));
    app.prepare();
    app
}

fn time(app: &App) -> f64 {
    app.get_resource_ref::<SolverState>().unwrap().time
}

fn run_until(app: &mut App, end: f64) {
    while time(app) < end || app.get_resource_ref::<SolverState>().unwrap().rk_stage != RkStage::First {
        app.run();
    }
}

fn cells(app: &App) -> Vec<PrimVar> {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    (0..mesh.dims()[0]).map(|i| IdealGas::air().cons_to_prim(&state.u[mesh.idx(i, 0, 0)])).collect()
}

/// Mass and energy in the duct.
fn contents(app: &App) -> [f64; 2] {
    let (air, cells) = (IdealGas::air(), cells(app));
    let sum = |f: &dyn Fn(&PrimVar) -> f64| cells.iter().map(f).sum::<f64>() / cells.len() as f64;
    [sum(&|q| q.rho), sum(&|q| air.prim_to_cons(q).rho_e)]
}

fn misfits(app: &App) -> InflowMisfits {
    app.get_resource_ref::<InflowMisfits>().unwrap().clone()
}

fn mass_flow() -> MassFlowInflow {
    MassFlowInflow::new(FLOW, T, [1.0, 0.0, 0.0])
}

/// The inflow that states a density as well, for gas at `P` and `T`.
fn density_and_speed() -> SubsonicInflow {
    let rho = P / (IdealGas::air().r_gas * T);
    SubsonicInflow { rho, u: FLOW / rho, v: 0.0, w: 0.0, t: T }
}

/// Filling a closed duct triples its pressure. Energy comes in with the mass as `c_p T` of the stated
/// temperature. An inflow that fixes the density lets in gas that is hotter by the rise in pressure.
#[test]
fn a_closed_duct_fills_with_gas_of_the_stated_temperature() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let air = IdealGas::air();
    let fill = |mut app: App| {
        let [mass, energy] = contents(&app);
        run_until(&mut app, 0.05);
        let [mass_now, energy_now] = contents(&app);
        let p = cells(&app)[0].p;
        let gained = mass_now - mass;
        (gained / (FLOW * time(&app)), (energy_now - energy) / gained / air.cp_const(), p)
    };
    let (flow, t_in, p) = fill(duct(100, mass_flow(), SlipWall, (P, T)));
    println!("mass flow {flow:.4} of the stated one, {t_in:.1} K, end at {p:.3e} Pa");
    assert!(p > 2.5 * P, "the pressure must rise, not {p} Pa");
    assert!((flow - 1.0).abs() < 0.01, "{flow} of the mass flow");
    // The kinetic energy of the inflow adds less than 1 K.
    assert!((t_in - T).abs() < 2.0, "gas comes in at {t_in} K");

    let (flow, t_in, p) = fill(duct(100, density_and_speed(), SlipWall, (P, T)));
    println!("density and speed: mass flow {flow:.4}, {t_in:.1} K, end at {p:.3e} Pa");
    assert!((flow - 1.0).abs() < 0.01 && t_in > 1.7 * T, "{flow}, {t_in} K");
}

/// Against an outlet at 2.7 times the pressure, first filled with hot gas at the lower one, the flow
/// settles at the stated mass flow and temperature.
#[test]
fn a_raised_outlet_pressure_changes_neither_flow_nor_temperature() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let p_out = 2.7 * P;
    let settled = |mut app: App| {
        run_until(&mut app, 0.6);
        let cells = cells(&app);
        let mean = |f: &dyn Fn(&PrimVar) -> f64| cells.iter().map(f).sum::<f64>() / cells.len() as f64;
        [mean(&|q| q.t), mean(&|q| q.rho * q.u), mean(&|q| q.p)]
    };
    let [t, flow, p] = settled(duct(40, mass_flow(), PressureOutlet { p: p_out }, (P, 500.0)));
    println!("{t:.2} K, {flow:.3} kg/(m2 s), {p:.4e} Pa");
    assert!((p / p_out - 1.0).abs() < 0.01, "{p} Pa");
    assert!((t / T - 1.0).abs() < 0.01, "{t} K, not {T}");
    assert!((flow / FLOW - 1.0).abs() < 0.01, "{flow}, not {FLOW}");

    let [t, _, _] = settled(duct(40, density_and_speed(), PressureOutlet { p: p_out }, (P, 500.0)));
    println!("density and speed: {t:.2} K");
    assert!((t / (2.7 * T) - 1.0).abs() < 0.02, "{t} K, not {}", 2.7 * T);
}

/// More mass than the gas in front of it can take below the speed of sound: the inflow raises its
/// pressure to that of sonic flow. In a straight duct the gas behind it ends near Mach 1, with the stated
/// mass flow and temperature.
#[test]
fn a_choked_inflow_keeps_flow_and_temperature() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let air = IdealGas::air();
    let flow = 600.0;
    let sonic = flow * (air.r_gas * T / air.gamma).sqrt();
    let inflow = MassFlowInflow::new(flow, T, [1.0, 0.0, 0.0]);
    let mut app = duct(50, inflow, SupersonicOutflow, (0.3 * sonic, T));
    let first = air.cons_to_prim(&inflow.ghost(&air.prim_to_cons(&cells(&app)[0]), BoundarySide::XLo, &air));
    assert!((first.p / sonic - 1.0).abs() < 1e-9, "the start must choke the inflow: {first:?}");
    run_until(&mut app, 1e-12);
    let now = misfits(&app);
    assert_eq!((now.stopped, now.choked, now.last_step), (0, 1, Some(1)), "{now:?}");
    run_until(&mut app, 0.05);
    for q in cells(&app) {
        assert!((q.rho * q.u / flow - 1.0).abs() < 1e-3, "{q:?}");
        // Waves against the flow hardly move near Mach 1, so the last of the start-up is still inside.
        assert!((q.t / T - 1.0).abs() < 1e-2, "{q:?}");
        let mach = q.u / (air.gamma * air.r_gas * q.t).sqrt();
        // The open end copies the gas in front of it, so it fixes no pressure and no exact Mach number.
        assert!((mach - 1.0).abs() < 0.1, "Mach {mach}");
    }
}

/// A wave that runs against the inflow pushes gas out through it if it is strong enough. Steps with outflow
/// are counted. So is a step with outflow in one of its stages only, in which a little mass can enter.
#[test]
fn a_strong_wave_against_the_inflow_is_counted() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let rho = P / (IdealGas::air().r_gas * T);
    for strength in [1.5, 3.0, 10.0] {
        let wave = move |x: f64| if x > 0.5 { (strength * P, T, 0.0) } else { (P, T, FLOW / rho) };
        let mut app = duct_from(200, mass_flow(), SlipWall, wave);
        let (mut outward, mut counted) = (0, 0_u64);
        let (mut missed, mut inward) = (0.0_f64, 0.0_f64);
        let mut mass = contents(&app)[0];
        while time(&app) < 0.02 {
            let start = time(&app);
            run_until(&mut app, start + 1e-12);
            let now = contents(&app)[0];
            let flow = (now - mass) / (time(&app) - start) / FLOW;
            let misfits = misfits(&app);
            assert_eq!((misfits.choked, misfits.faces), (0, 1));
            let marked = misfits.stopped == 1;
            if marked {
                inward = inward.max(flow);
            } else {
                missed = missed.max(-flow);
            }
            outward += (flow < 0.0) as usize;
            counted += marked as u64;
            mass = now;
        }
        println!("{strength} times the pressure: {outward} steps with outflow, {counted} counted; missed up to {missed:.3}, \
             counted in spite of inflow up to {inward:.3} of the mass flow");
        assert!(missed < 0.01 && inward < 0.15, "{missed} {inward}");
        if strength < 2.0 {
            assert_eq!((outward, counted), (0, 0));
        } else {
            assert!(outward > 5 && counted > 5, "{outward} {counted}");
            assert_eq!(misfits(&app).steps, counted);
            let summary = inflow_misfit_summary(&app).unwrap();
            assert!(summary.starts_with("the prescribed inflow did not fit the gas inside"), "{summary}");
        }
    }
}

/// Gas of another temperature in front of the inflow: colder, as where hot gas is blown into cold, and
/// hotter. Mass leaves in a step where the face is counted, and enters where it is not.
#[test]
fn backflow_is_counted_at_any_temperature_inside() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let air = IdealGas::air();
    for ratio in [1.0 / 3.0, 2.0 / 3.0, 1.0, 3.0] {
        let t = ratio * T;
        let rho = P / (air.r_gas * t);
        let (mut counted, mut wrong) = (0, 0.0_f64);
        for k in 0..60 {
            // From inflow to outflow at up to six times the speed of the inflow.
            let speed = (1.0 - 7.0 * k as f64 / 59.0) * FLOW * air.r_gas * T / P;
            let mut app = duct_from(20, mass_flow(), SupersonicOutflow, move |_| (P, t, speed));
            let mass = contents(&app)[0];
            run_until(&mut app, 1e-12);
            // The gas at the far end still has the speed of the start.
            let flow = ((contents(&app)[0] - mass) / time(&app) + rho * speed) / FLOW;
            let marked = misfits(&app).stopped == 1;
            counted += marked as usize;
            if marked == (flow > 0.0) {
                wrong = wrong.max(flow.abs());
            }
        }
        println!("{ratio:.2} of the temperature: {counted} of 60 counted, wrong up to {wrong:.3} of the mass flow");
        assert!(counted > 10 && wrong < 0.01, "{ratio}: {counted}, {wrong}");
    }
}
