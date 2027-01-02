//! Every rank count gives the same flow through an inflow with a prescribed total state or mass flow, and
//! counts the same faces.
//!
//! The test starts itself on 1, 2 and 4 ranks.
#![cfg(feature = "mpi_backend")]

use std::process::Command;

use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, HaloPeriodicity, StructuredMesh,
    UniformMesh, UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_boundary::{
    BoundaryPlugin, BoundaryRegistry, MassFlowInflow, PressureOutlet, SlipWall, TotalStateInflow,
};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{
    inflow_misfit_summary, CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin,
    SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, InflowMisfits, PrimVar};
use grass_app::prelude::*;
use grass_mpi::{finalize_mpi, CommResource, SingleProcessComm};
use grass_scheduler::ResMut;

const N: usize = 16;
const STEPS: usize = 1600;

struct Alone;

impl Plugin for Alone {
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
}

/// A box of `N` x `N` cells. The inflow is oblique, and the gas in front of its lower part runs back.
fn app(grid: Option<[i32; 2]>, mass_flow: bool) -> App {
    let config = UniformMeshConfig {
        nx: N,
        ny: N,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 1.0, 0.1],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let mut app = App::new();
    if grid.is_some() {
        app.add_plugins(CommPlugin);
    } else {
        app.add_plugins(Alone);
    }
    app.add_plugins(FieldRegistryPlugin).add_plugins(UniformMeshPlugin::new(config.clone()));
    if let Some([px, py]) = grid {
        app.add_setup_system(
            move |mut comm: ResMut<CommResource>, mut mesh: ResMut<UniformMesh>| {
                let place = [comm.rank() / py, comm.rank() % py, 0];
                comm.set_processor_grid([px, py, 1], place);
                *mesh = UniformMesh::try_from_config_decomposed_periodic(
                    &config,
                    [px, py, 1],
                    place,
                    mesh.halo_topology(),
                    HaloPeriodicity::on([false; 3]),
                )
                .unwrap();
            },
            ScheduleSetupSet::PreSetup,
        );
    }
    let air = IdealGas::air();
    let direction = [1.0, 0.2, 0.0];
    let mut sides = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall)
        .with(BoundarySide::XHi, PressureOutlet { p: 1e5 });
    if mass_flow {
        sides.set(BoundarySide::XLo, MassFlowInflow::new(30.0, 305.0, direction));
    } else {
        sides.set(BoundarySide::XLo, TotalStateInflow::new(1.05e5, 305.0, direction));
    }
    app.add_plugins(CfdStatePlugin::new(move |x| {
        let (u, t) = (200.0 * (x[1] - 0.4), 300.0 + 20.0 * x[0]);
        air.prim_to_cons(&PrimVar::new(1e5 / (air.r_gas * t), u, 0.0, 0.0, 1e5, t))
    }))
    .add_plugins(IdealGasPlugin)
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(sides))
    .add_plugins(MusclPlugin::<UniformMesh>::hllc())
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        fixed_dt: None,
        viscous: false,
    }));
    app
}

/// Runs the decomposed box beside the whole one and compares both after every step.
fn check(grid: [i32; 2], mass_flow: bool) {
    let mut runs = [app(Some(grid), mass_flow), app(None, mass_flow)];
    runs.iter_mut().for_each(|app| {
        app.prepare();
    });
    let mut counts = Vec::new();
    for step in 1..=STEPS {
        for app in &mut runs {
            for _ in 0..3 {
                app.run();
            }
        }
        let [shared, whole] = [0, 1].map(|k| {
            let misfits = runs[k].get_resource_ref::<InflowMisfits>().unwrap();
            (misfits.stopped, misfits.choked, misfits.faces, misfits.last_step, misfits.steps)
        });
        assert_eq!(shared, whole, "{grid:?}, step {step}");
        assert_eq!(shared.2, N);
        counts.push(shared.0);
    }
    // Some faces but not all are stopped or let gas out at first, and none at the end.
    assert!(counts[0] > 1 && counts[0] < N && counts[STEPS - 1] == 0, "{counts:?}");
    let [shared, whole] = &runs;
    assert_eq!(inflow_misfit_summary(shared), inflow_misfit_summary(whole));
    let comm = shared.get_resource_ref::<CommResource>().unwrap();
    let [mesh, all] = [shared, whole].map(|app| app.get_resource_ref::<UniformMesh>().unwrap());
    let [reg, reg_all] =
        [shared, whole].map(|app| app.get_resource_ref::<FieldRegistry>().unwrap());
    let [state, state_all] = [&reg, &reg_all].map(|reg| reg.expect::<CfdState>("CfdState"));
    let [ni, nj, _] = mesh.dims();
    let first = [(comm.rank() / grid[1]) as usize * ni, (comm.rank() % grid[1]) as usize * nj];
    for j in 0..nj {
        for i in 0..ni {
            let here = state.u[mesh.idx(i, j, 0)];
            assert_eq!(here, state_all.u[all.idx(first[0] + i, first[1] + j, 0)], "cell {i} {j}");
        }
    }
    if comm.rank() == 0 {
        println!("{grid:?}, mass flow {mass_flow}: {} stopped faces at first", counts[0]);
    }
}

#[test]
fn total_state_inflow_ranks() {
    const CHILD: &str = "TOTAL_STATE_INFLOW_CHILD";
    if let Ok(dir) = std::env::var(CHILD) {
        let comm = CommResource(Box::new(grass_mpi::MpiCommBackend::new(
            grass_mpi::get_mpi_world(),
        )));
        let size = comm.size();
        let grids: &[[i32; 2]] = match size {
            1 => &[[1, 1]],
            2 => &[[2, 1], [1, 2]],
            _ => &[[4, 1], [1, 4], [2, 2]],
        };
        for mass_flow in [false, true] {
            grids.iter().for_each(|&grid| check(grid, mass_flow));
        }
        std::fs::write(format!("{dir}/{}", comm.rank()), size.to_string()).unwrap();
        drop(comm);
        finalize_mpi();
        return;
    }
    for n in [1, 2, 4] {
        // Each rank writes a file of its own: mpirun can put the output of one rank inside a line of
        // another, and text from stderr into stdout.
        let dir = format!("{}/total_state_inflow_ranks_{n}", env!("CARGO_TARGET_TMPDIR"));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let output = Command::new("mpirun")
            .args(["--timeout", "120", "--oversubscribe", "-np", &n.to_string()])
            .arg(std::env::current_exe().unwrap())
            .args(["--nocapture", "--exact", "total_state_inflow_ranks"])
            .env(CHILD, &dir)
            .output()
            .expect("mpirun required");
        let out = String::from_utf8_lossy(&output.stdout);
        println!("{out}");
        let err = format!("{out}\n{}", String::from_utf8_lossy(&output.stderr));
        let finished =
            (0..n).all(|rank| std::fs::read_to_string(format!("{dir}/{rank}")).ok() == Some(n.to_string()));
        assert!(output.status.success() && finished, "np={n}: {err}");
        // For each kind of inflow one warning from every run with a communicator of its own: n whole boxes
        // and the shared ones.
        let shared = [1, 2, 3][n / 2];
        let warnings = err.matches("does not fit the gas inside").count();
        assert_eq!(warnings, 2 * shared * (n + 1), "np={n}: {err}");
        assert!(err.contains("5 of 16 inflow faces have gas at rest"), "np={n}: {err}");
        assert!(err.contains("Call inflow_misfit_summary"), "np={n}: {err}");
    }
}
