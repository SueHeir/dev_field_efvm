//! A run with an [`IdealGas`] resource that is another gas than the installed [`EosResource`]
//! is refused before its first step, on every rank.

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::process::Command;
use std::sync::Arc;

use field_core::{FieldDefaultPlugins, FieldRegistry, UniformMesh, UniformMeshConfig};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, Periodic};
use field_efvm_eos::{Eos, EosResource, EquilibriumAir, IdealGas, ThermallyPerfectGas};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use grass_app::prelude::*;

const AIR: IdealGas = IdealGas { gamma: 1.4, r_gas: 287.058 };
const MESSAGE: &str = "two different gases";

/// The same gas behind another type, as a user's own equation of state could be.
struct Wrapped(IdealGas);

impl Eos for Wrapped {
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
    fn cp(&self, t: f64) -> f64 {
        self.0.cp(t)
    }
    fn enthalpy(&self, t: f64) -> f64 {
        self.0.enthalpy(t)
    }
}

/// A hot spot that conducts heat in a periodic box.
fn app(viscous: bool, install: impl FnOnce(&mut App)) -> App {
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: 8,
            ny: 4,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [0.008, 0.004, 0.001],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        },
    })
    .add_plugins(CfdStatePlugin::new(|x| {
        let t = if x[0] < 0.004 { 900.0 } else { 300.0 };
        AIR.prim_to_cons(&PrimVar::new(1e5 / (AIR.r_gas * t), 10.0, 5.0, 0.0, 1e5, t))
    }))
    .add_plugins(IdealGasPlugin);
    install(&mut app);
    let bcs = (0..3).fold(BoundaryRegistry::default(), |b, axis| b.with_axis(axis, Periodic));
    app.add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            viscous,
            fixed_dt: None,
        }));
    app.prepare();
    app
}

fn state(app: &App) -> Vec<u64> {
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let bits = |u: &ConsVar| [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e].map(f64::to_bits);
    state.u.iter().flat_map(bits).collect()
}

/// The next `run` must stop with the message and leave the flow as it is.
fn refused(app: &mut App, case: &str) {
    let before = state(app);
    let error = catch_unwind(AssertUnwindSafe(|| {
        app.run();
    }))
        .err()
        .unwrap_or_else(|| panic!("{case}: the step ran with two gases"));
    let message = error.downcast_ref::<String>().expect("a message");
    assert!(message.contains(MESSAGE), "{case}: {message}");
    assert!(state(app) == before, "{case}: the flow was advanced");
}

fn eos(gas: impl Eos + Send + Sync + 'static) -> EosResource {
    EosResource(Arc::new(gas))
}

fn check_refused() {
    let nitrogen = IdealGas { gamma: 1.4, r_gas: 296.8 };
    let add = |g: fn() -> EosResource| move |app: &mut App| {
        app.add_resource(g());
    };
    for viscous in [true, false] {
        refused(&mut app(viscous, add(|| eos(ThermallyPerfectGas::air()))), "thermally perfect");
        refused(&mut app(viscous, add(|| eos(EquilibriumAir::air()))), "equilibrium air");
        refused(&mut app(viscous, add(|| eos(IdealGas { gamma: 1.3, ..AIR }))), "other gamma");
        refused(&mut app(viscous, add(|| eos(IdealGas { r_gas: 287.06, ..AIR }))), "rounded R");
        // Only the concrete gas is replaced.
        let only_ideal = |app: &mut App| {
            app.add_resource(nitrogen);
        };
        refused(&mut app(viscous, only_ideal), "other ideal gas");
    }
    // Replaced after the plugins were built, before and after the first steps.
    for steps in [0, 7] {
        let mut app = app(true, |_| {});
        for _ in 0..steps {
            app.run();
        }
        app.add_resource(eos(ThermallyPerfectGas::air()));
        refused(&mut app, "replaced equation of state");
        // With the first gas back the run goes on, until the other one is replaced.
        app.add_resource(eos(AIR));
        app.run();
        app.add_resource(nitrogen);
        refused(&mut app, "replaced ideal gas");
    }
}

fn check_accepted() {
    let run = |install: fn(&mut App)| {
        let mut app = app(true, install);
        for _ in 0..30 {
            app.run();
        }
        state(&app)
    };
    let plain = run(|_| {});
    let twice = run(|app| {
        app.add_resource(AIR);
        app.add_resource(eos(AIR));
    });
    assert!(plain == twice, "the same gas registered again");
    assert!(plain == run(|app| { app.add_resource(eos(Wrapped(AIR))); }), "another type");
    // A gas in units of its own.
    run(|app| {
        let gas = IdealGas { gamma: 1.4, r_gas: 1.0 };
        app.add_resource(gas);
        app.add_resource(eos(gas));
    });
}

#[test]
fn one_gas_in_a_run() {
    const CHILD: &str = "ONE_GAS_CHILD";
    if let Ok(rank) = std::env::var(CHILD) {
        // Ends like a user's run: the panic is not caught.
        let mut app = app(true, |_| {});
        app.run();
        let own = std::env::var("OMPI_COMM_WORLD_RANK").unwrap_or_default();
        if rank == "all" || rank == own {
            app.add_resource(eos(ThermallyPerfectGas::air()));
        }
        for _ in 0..1000 {
            app.run();
        }
        println!("ran to the end");
        return;
    }
    check_accepted();
    check_refused();
    if !cfg!(feature = "mpi_backend") {
        return;
    }
    for n in [1, 2, 4] {
        // On every rank, and on one rank only: then the others must not wait for it.
        for rank in ["all", "0"] {
            let output = Command::new("mpirun")
                .args(["--timeout", "60", "--oversubscribe", "-np", &n.to_string()])
                .arg(std::env::current_exe().unwrap())
                .arg("--nocapture")
                .env(CHILD, rank)
                .output()
                .expect("mpirun");
            let (out, err) = (
                String::from_utf8_lossy(&output.stdout),
                String::from_utf8_lossy(&output.stderr),
            );
            assert!(!output.status.success(), "{n} ranks, {rank}: {out}{err}");
            assert!(!out.contains("ran to the end"), "{n} ranks, {rank}: {out}");
            let ranks = if rank == "all" { n } else { 1 };
            // mpirun can put text from stderr into stdout.
            let found = out.matches(MESSAGE).count() + err.matches(MESSAGE).count();
            assert_eq!(found, ranks, "{n} ranks, {rank}: {out}{err}");
            assert!(!err.contains("time limit") && !err.contains("timeout"), "{n} ranks: {err}");
        }
    }
}
