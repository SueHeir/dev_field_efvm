//! `ErosionPlugin` adds each completed step to the crater exactly once.

use std::panic::{catch_unwind, AssertUnwindSafe};

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, UniformMesh, UniformMeshConfig,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_erosion::{CraterDepth, ErosionField, ErosionLaw, ErosionPlugin, Regolith};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState, TimeTargetPlugin,
};
use field_efvm_state::{CfdState, PrimVar};
use field_efvm_steady::LocalTimeSteppingPlugin;
use field_efvm_surface::{stations_from_boundary, ProbeConfig, SurfaceLoadProbePlugin};
use grass_app::prelude::*;

#[derive(Clone, Copy)]
struct Setup {
    rk3: bool,
    fixed_dt: Option<f64>,
    t_end: Option<f64>,
    local_steps: bool,
}

const FIXED: Setup = Setup {
    rk3: true,
    fixed_dt: Some(1.0e-7),
    t_end: None,
    local_steps: false,
};

fn build(setup: Setup) -> App {
    let config = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 1.0, 0.125],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let wall = stations_from_boundary(&UniformMesh::from_config(&config), BoundarySide::YLo);
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: config })
        .add_plugins(IdealGasPlugin)
        .add_plugins(CfdStatePlugin::new(|x| {
            let p = 1000.0 * (1.0 + 0.2 * (6.0 * x[0]).sin());
            let rho = 1000.0 / (287.058 * 300.0);
            IdealGas::air().prim_to_cons(&PrimVar::new(rho, 100.0 * x[1], 0.0, 0.0, p, 300.0))
        }))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(
            BoundaryRegistry::default(),
        ))
        .add_plugins(if setup.rk3 {
            IntegratorPlugin::rk3()
        } else {
            IntegratorPlugin::euler()
        })
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: setup.fixed_dt,
            viscous: false,
        }));
    if let Some(t_end) = setup.t_end {
        app.add_plugins(TimeTargetPlugin::new(t_end));
    }
    if setup.local_steps {
        app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::enabled());
    }
    let probe = ProbeConfig::first_order(1.0 / 16.0, Viscosity::Sutherland);
    let law = ErosionLaw::DiggemPowerLaw {
        c: 1.0,
        n: 1.0,
        tau_threshold: 0.0,
    };
    app.add_plugins(SurfaceLoadProbePlugin::<UniformMesh>::new(probe).with_stations(wall))
        .add_plugins(ErosionPlugin::new(law, Regolith::new(1500.0)));
    app.prepare();
    app
}

fn solver(app: &App) -> (u64, f64, f64) {
    let s = app.get_resource_ref::<SolverState>().unwrap();
    (s.step, s.time, s.dt)
}

fn crater(app: &App) -> (f64, f64, f64) {
    let c = app.get_resource_ref::<CraterDepth>().unwrap();
    (c.time, c.mass, c.max_depth())
}

/// Runs `substeps` and returns the mass that one `rate * dt` per completed step gives.
fn run(app: &mut App, substeps: usize) -> f64 {
    let mut mass = 0.0;
    for _ in 0..substeps {
        let before = solver(app).0;
        app.run();
        let (step, _, dt) = solver(app);
        if step > before {
            mass += app
                .get_resource_ref::<ErosionField>()
                .unwrap()
                .total_mass_rate
                * dt;
        }
    }
    mass
}

fn assert_close(got: f64, want: f64, what: &str) {
    let rel = (got - want).abs() / want.abs();
    assert!(
        rel < 1e-12,
        "{what}: got {got:e}, want {want:e} (ratio {})",
        got / want
    );
}

fn each_completed_step_counts_once(setup: Setup, substeps: usize) {
    let mut app = build(setup);
    assert_eq!(
        crater(&app),
        (0.0, 0.0, 0.0),
        "nothing erodes before the first step"
    );
    if setup.rk3 {
        run(&mut app, 2);
        assert_eq!(crater(&app).0, 0.0, "an unfinished step must not erode");
        let mass = run(&mut app, 1);
        assert_close(crater(&app).1, mass, "mass after one RK3 step");
    }
    let start = crater(&app).1;
    let mass = run(&mut app, substeps);
    let (time, got, depth) = crater(&app);
    assert_close(time, solver(&app).1, "crater time");
    assert_close(got, start + mass, "crater mass");
    assert!(depth > 0.0);
}

fn restart_continues_the_crater(stop_after: usize) {
    let total = 30;
    let mut whole = build(FIXED);
    run(&mut whole, total);

    let mut first = build(FIXED);
    run(&mut first, stop_after);
    let mut second = build(FIXED);
    {
        let s = first.get_resource_ref::<SolverState>().unwrap();
        second.add_resource(SolverState {
            dt: s.dt,
            time: s.time,
            step: s.step,
            rk_stage: s.rk_stage,
            on_unusable: s.on_unusable,
            fixed_check_every: s.fixed_check_every,
        });
        let from = first.get_resource_ref::<FieldRegistry>().unwrap();
        let from = from.expect::<CfdState>("CfdState");
        let to = second.get_resource_ref::<FieldRegistry>().unwrap();
        let mut to = to.expect_mut::<CfdState>("CfdState");
        to.u.clone_from(&from.u);
        to.u0.clone_from(&from.u0);
        to.rhs.clone_from(&from.rhs);
    }
    run(&mut second, total - stop_after);
    let (a, b, want) = (crater(&first), crater(&second), crater(&whole));
    assert_close(a.0 + b.0, want.0, "restarted crater time");
    assert_close(a.1 + b.1, want.1, "restarted crater mass");
}

fn exact_landing_erodes_to_the_target_time() {
    let t_end = 1.0e-3;
    let mut app = build(Setup {
        fixed_dt: None,
        t_end: Some(t_end),
        ..FIXED
    });
    let steps = field_efvm_solver::advance_to_time_target(&mut app);
    assert!(steps > 1);
    assert_close(crater(&app).0, t_end, "crater time at an exact landing");
}

fn local_time_stepping_is_refused() {
    let mut app = build(Setup {
        fixed_dt: None,
        local_steps: true,
        ..FIXED
    });
    let refused = catch_unwind(AssertUnwindSafe(|| run(&mut app, 3))).is_err();
    assert!(
        refused,
        "erosion accumulated a local time step as if it were physical time"
    );
}

// One test: with `mpi_backend` each App holds an MPI communicator, and MPI may
// only be used from one thread.
fn erosion_before_the_probe_is_refused() {
    let law = ErosionLaw::DiggemPowerLaw { c: 1.0, n: 1.0, tau_threshold: 0.0 };
    let error = catch_unwind(|| {
        App::new().add_plugins(ErosionPlugin::new(law, Regolith::new(1500.0)));
    })
    .expect_err("the erosion would use the loads of the stage before");
    let message = error.downcast_ref::<&str>().expect("a message");
    assert!(message.contains("add SurfaceLoadProbePlugin before ErosionPlugin"), "{message}");
}

#[test]
fn erosion_accumulates_each_completed_step_once() {
    let cases: [(&str, fn()); 8] = [
        ("euler", || {
            each_completed_step_counts_once(
                Setup {
                    rk3: false,
                    ..FIXED
                },
                10,
            )
        }),
        ("rk3", || each_completed_step_counts_once(FIXED, 30)),
        ("rk3 at CFL", || {
            each_completed_step_counts_once(
                Setup {
                    fixed_dt: None,
                    ..FIXED
                },
                30,
            )
        }),
        ("exact landing", exact_landing_erodes_to_the_target_time),
        ("restart between steps", || restart_continues_the_crater(15)),
        ("restart inside a step", || restart_continues_the_crater(16)),
        ("local time stepping", local_time_stepping_is_refused),
        ("erosion before the probe", erosion_before_the_probe_is_refused),
    ];
    let failed: Vec<&str> = cases
        .into_iter()
        .filter(|(_, case)| catch_unwind(case).is_err())
        .map(|(name, _)| name)
        .collect();
    assert!(failed.is_empty(), "failed cases: {failed:?}");
}
