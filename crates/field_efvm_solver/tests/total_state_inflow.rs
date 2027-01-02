//! Ducts with a total-state inflow: reflection of sound, start-up, gas of another temperature, a reservoir
//! that never fits, and a heated wall.

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use field_efvm_boundary::{
    BoundaryPlugin, BoundaryRegistry, IsothermalWall, PressureOutlet, SlipWall, SupersonicOutflow,
    TotalStateInflow,
};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_solver::{
    inflow_misfit_summary, CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, RkStage,
    SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, ConsVar, InflowMisfits, PrimVar};
use grass_app::prelude::*;

const P: f64 = 1e5;
const T: f64 = 300.0;

fn state(p: f64, t: f64, u: f64) -> ConsVar {
    let air = IdealGas::air();
    air.prim_to_cons(&PrimVar::new(p / (air.r_gas * t), u, 0.0, 0.0, p, t))
}

/// Inflow with the total state of gas at `P`, `T` and Mach number `mach`.
fn reservoir(mach: f64) -> TotalStateInflow {
    let factor = 1.0 + 0.2 * mach * mach;
    TotalStateInflow::new(P * factor.powf(3.5), T * factor, [1.0, 0.0, 0.0])
}

fn sound() -> f64 {
    let air = IdealGas::air();
    (air.gamma * air.r_gas * T).sqrt()
}

/// A duct of length 1 with `n` cells and the inflow at its low side.
fn duct(
    n: usize,
    inflow: TotalStateInflow,
    outlet: Option<f64>,
    start: impl Fn(f64) -> ConsVar + Send + Sync + 'static,
) -> App {
    let mut sides =
        BoundaryRegistry::default().with_axis(1, SlipWall).with_axis(2, SlipWall).with(BoundarySide::XLo, inflow);
    match outlet {
        Some(p) => sides.set(BoundarySide::XHi, PressureOutlet { p }),
        None => sides.set(BoundarySide::XHi, SupersonicOutflow),
    };
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: n,
            ny: 1,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 0.1, 0.1],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(move |x| start(x[0])))
    .add_plugins(IdealGasPlugin)
    .add_plugins(MusclPlugin::<UniformMesh>::hllc())
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(sides))
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.5,
        fixed_dt: None,
        viscous: false,
    }));
    app.prepare();
    app
}

fn step(app: &mut App) {
    app.run();
    while app.get_resource_ref::<SolverState>().unwrap().rk_stage != RkStage::First {
        app.run();
    }
}

fn cells(app: &App) -> Vec<PrimVar> {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    (0..mesh.dims()[0]).map(|i| IdealGas::air().cons_to_prim(&state.u[mesh.idx(i, 0, 0)])).collect()
}

fn misfits(app: &App) -> InflowMisfits {
    app.get_resource_ref::<InflowMisfits>().unwrap().clone()
}

/// A pulse that runs up the duct comes back from the inflow with `-(1 - M) / (1 + M)` of its pressure.
///
/// The coefficient follows from the pressure summed over the pulse, which the limiter does not clip as
/// it does the peak. The pulse that comes back is longer by `(1 + M) / (1 - M)`.
#[test]
fn a_pulse_is_reflected() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for mach in [0.1, 0.5] {
        let (a, u) = (sound(), mach * sound());
        let size = 1e-3;
        // An isentropic wave that runs against the flow, in the middle of the duct.
        let pulse = move |x: f64| {
            let r = 1.0 + size * (-((x - 0.5) / 0.05).powi(2)).exp();
            let t = T * r.powf(2.0 / 7.0);
            state(P * r, t, u - 5.0 * a * (r.powf(1.0 / 7.0) - 1.0))
        };
        let mut app = duct(400, reservoir(mach), None, pulse);
        let sum = |app: &App| cells(app).iter().map(|q| q.p - P).sum::<f64>();
        let sent = sum(&app);
        // It reaches the inflow at 0.5 / (a - u) and is then at 0.4 on its way back.
        let end = 0.5 / (a - u) + 0.4 / (a + u);
        while app.get_resource_ref::<SolverState>().unwrap().time < end {
            step(&mut app);
        }
        let expected = -(1.0 - mach) / (1.0 + mach);
        let back = -expected * sum(&app) / sent;
        println!("Mach {mach}: a pulse comes back with {back:.4} of its pressure, theory {expected:.4}");
        assert!((back / expected - 1.0).abs() < 0.01, "{back}, not {expected}");
        assert_eq!(misfits(&app).last_step, None);
        assert_eq!(inflow_misfit_summary(&app), None);
    }
}

/// Hot gas that runs back stops the inflow in the first steps. Then the duct takes the flow between
/// reservoir and outlet pressure, and the count says when the last face was stopped.
#[test]
fn start_up_with_backflow_ends_in_the_prescribed_flow() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut app = duct(50, reservoir(0.4), Some(P), |_| state(P, 400.0, -60.0));
    step(&mut app);
    assert_eq!((misfits(&app).stopped, misfits(&app).choked), (1, 0));
    for _ in 0..8000 {
        step(&mut app);
    }
    let now = misfits(&app);
    let last = now.last_step.expect("the start does not fit");
    println!("{:?}", inflow_misfit_summary(&app));
    assert!(last < 1000 && now.steps <= last && now.stopped + now.choked == 0, "{now:?}");
    let summary = inflow_misfit_summary(&app).unwrap();
    assert!(summary.ends_with(&format!("last in step {last}")), "{summary}");
    for q in cells(&app) {
        assert!((q.u / (0.4 * sound()) - 1.0).abs() < 2e-3, "{q:?}");
        assert!((q.p / P - 1.0).abs() < 2e-3 && (q.t / T - 1.0).abs() < 2e-3, "{q:?}");
    }
}

/// Cold or hot gas at rest with the pressure of the reservoir stays where it is.
#[test]
fn a_contact_at_equal_pressure_stays_at_rest() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for t in [75.0, 150.0, 600.0] {
        let mut app = duct(50, reservoir(0.0), Some(P), move |_| state(P, t, 0.0));
        (0..200).for_each(|_| step(&mut app));
        let fastest = cells(&app).iter().fold(0.0f64, |m, q| m.max(q.u.abs()));
        assert!(fastest < 1e-6, "{t} K inside: {fastest} m/s");
    }
}

/// An outlet above the total pressure pushes gas back for good, and the summary says so.
#[test]
fn a_reservoir_that_never_fits_is_named() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let mut app = duct(20, reservoir(0.1), Some(1.05 * P), |_| state(P, T, 0.0));
    for _ in 0..500 {
        step(&mut app);
    }
    let now = misfits(&app);
    assert_eq!((now.stopped, now.last_step), (1, Some(500)));
    let summary = inflow_misfit_summary(&app).unwrap();
    println!("{summary}");
    assert!(summary.contains("in the last step 1 of 1 inflow faces have gas at rest"), "{summary}");
    assert!(cells(&app).iter().all(|q| q.u < 0.0 && q.p.is_finite()));
}

/// Gas that a wall heats at the inflow does not stop the faces beside it.
#[test]
fn gas_flows_in_beside_a_heated_wall() {
    let _mpi = cfd_test_harness::serialize_mpi();
    const NX: usize = 20;
    const NY: usize = 16;
    let p = 1e4;
    let factor: f64 = 1.0 + 0.2 * 0.2 * 0.2;
    let sides = BoundaryRegistry::default()
        .with_axis(1, IsothermalWall::stationary(600.0))
        .with_axis(2, SlipWall)
        .with(BoundarySide::XLo, TotalStateInflow::new(p * factor.powf(3.5), T, [1.0, 0.0, 0.0]))
        .with(BoundarySide::XHi, PressureOutlet { p });
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: NX,
            ny: NY,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [0.025, 0.01, 0.01],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(move |_| state(p, T, 60.0)))
    .add_plugins(IdealGasPlugin)
    .add_plugins(MusclPlugin::<UniformMesh>::hllc())
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(sides))
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        fixed_dt: None,
        viscous: true,
    }));
    app.add_resource(Viscosity::Constant(1e-4));
    app.prepare();
    let column = |app: &App| -> Vec<f64> {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        (0..NY).map(|j| state.u[mesh.idx(0, j, 0)].rho_u).collect()
    };
    (0..4000).for_each(|_| step(&mut app));
    let before = column(&app);
    for _ in 0..1000 {
        step(&mut app);
        let now = misfits(&app);
        assert_eq!((now.stopped, now.choked, now.faces), (0, 0, NY));
    }
    let change = column(&app).iter().zip(&before).map(|(a, b)| (a / b - 1.0).abs()).fold(0.0, f64::max);
    println!("first column {before:.2?}, largest change {change:.1e}");
    assert!(before.iter().all(|&flow| flow > 0.0) && change < 1e-3, "{change}");
    // A chosen limit: 73 % of the flow in the middle enters beside the wall. Were the gas inside taken to have
    // the entropy of the inflow, it would be about 43 %.
    assert!(before[0] > 0.6 * before[NY / 2], "the wall stops the inflow: {before:?}");
    assert_eq!(inflow_misfit_summary(&app), None);
}
