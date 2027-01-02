//! The extra dissipation along strong shocks gives the same bits on every rank count, also where the shock
//! crosses or follows a rank seam.
//!
//! The test starts itself on 1, 2 and 4 ranks.
#![cfg(feature = "mpi_backend")]

use std::process::Command;

use field_core::{
    CommPlugin, FieldRegistry, FieldRegistryPlugin, HaloPeriodicity, StructuredMesh, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin,
    ShockAlignedDissipationPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use grass_app::prelude::*;
use grass_mpi::{finalize_mpi, CommResource, SingleProcessComm};
use grass_scheduler::ResMut;

const CELLS: [usize; 3] = [24, 24, 4];
const STEPS: usize = 60;

struct Alone;

impl Plugin for Alone {
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
}

/// A box with hot gas at high pressure in a brick off its centre. The fast flux path is not here: it adds the
/// faces at a seam in another order, with or without the dissipation.
fn app(grid: Option<[i32; 2]>, scheme: usize, damped: bool) -> App {
    let config = UniformMeshConfig {
        nx: CELLS[0],
        ny: CELLS[1],
        nz: CELLS[2],
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: CELLS.map(|n| n as f64),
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
    app.add_plugins(CfdStatePlugin::new(move |x| {
        let hot = (4.0..11.0).contains(&x[0]) && (3.0..14.0).contains(&x[1]) && x[2] < 3.0;
        let (p, t) = if hot { (5e6, 3000.0 + 20.0 * x[1]) } else { (1e4, 300.0) };
        air.prim_to_cons(&PrimVar::new(p / (air.r_gas * t), 30.0, 0.0, 0.0, p, t))
    }))
    .add_plugins(IdealGasPlugin)
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(
        (0..3).fold(BoundaryRegistry::default(), |b, axis| b.with_axis(axis, SlipWall)),
    ));
    match scheme {
        0 => app.add_plugins(FluxPlugin::<UniformMesh>::ausm_plus_up(1.0)),
        1 => app.add_plugins(FluxPlugin::<UniformMesh>::hllc()),
        _ => app.add_plugins(MusclPlugin::<UniformMesh>::hllc()),
    };
    if damped {
        app.add_plugins(ShockAlignedDissipationPlugin::<UniformMesh>::default());
    }
    // The time step is fixed, because its reduction is not what is tested.
    app.add_plugins(IntegratorPlugin::rk3()).add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.3,
        fixed_dt: Some(1e-4),
        viscous: false,
    }));
    app.prepare();
    app
}

fn cell(app: &App, [i, j, k]: [usize; 3]) -> ConsVar {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    state.u[mesh.idx(i, j, k)]
}

/// Runs the decomposed box beside the whole one and compares both.
fn check(grid: [i32; 2], scheme: usize) {
    let mut runs = [app(Some(grid), scheme, true), app(None, scheme, true), app(None, scheme, false)];
    for _ in 0..3 * STEPS {
        for app in &mut runs {
            app.run();
        }
    }
    let [shared, whole, plain] = &runs;
    let rank = shared.get_resource_ref::<CommResource>().unwrap().rank();
    let [ni, nj, nk] = shared.get_resource_ref::<UniformMesh>().unwrap().dims();
    let first = [(rank / grid[1]) as usize * ni, (rank % grid[1]) as usize * nj];
    let mut changed = 0;
    for n in 0..ni * nj * nk {
        let [i, j, k] = [n % ni, n / ni % nj, n / ni / nj];
        let here = cell(shared, [i, j, k]);
        let there = [first[0] + i, first[1] + j, k];
        assert!(here.rho.is_finite() && here == cell(whole, there), "{grid:?}, scheme {scheme}, cell {there:?}");
        changed += usize::from(here != cell(plain, there));
    }
    assert!(changed > ni * nj * nk / 10, "{grid:?}, scheme {scheme}: the dissipation acted nowhere here");
}

#[test]
fn shock_aligned_ranks() {
    const CHILD: &str = "SHOCK_ALIGNED_CHILD";
    if let Ok(dir) = std::env::var(CHILD) {
        let comm = CommResource(Box::new(grass_mpi::MpiCommBackend::new(grass_mpi::get_mpi_world())));
        let size = comm.size();
        let grids: &[[i32; 2]] = match size {
            1 => &[[1, 1]],
            2 => &[[2, 1], [1, 2]],
            _ => &[[4, 1], [1, 4], [2, 2]],
        };
        for scheme in 0..3 {
            grids.iter().for_each(|&grid| check(grid, scheme));
        }
        std::fs::write(format!("{dir}/{}", comm.rank()), size.to_string()).unwrap();
        drop(comm);
        finalize_mpi();
        return;
    }
    for n in [1, 2, 4] {
        // Each rank writes a file of its own, because mpirun can mix the output of the ranks.
        let dir = format!("{}/shock_aligned_ranks_{n}", env!("CARGO_TARGET_TMPDIR"));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let output = Command::new("mpirun")
            .args(["--timeout", "120", "--oversubscribe", "-np", &n.to_string()])
            .arg(std::env::current_exe().unwrap())
            .args(["--nocapture", "--exact", "shock_aligned_ranks"])
            .env(CHILD, &dir)
            .output()
            .expect("mpirun required");
        let finished = (0..n).all(|rank| std::fs::read_to_string(format!("{dir}/{rank}")).ok() == Some(n.to_string()));
        assert!(
            output.status.success() && finished,
            "np={n}: {}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
    }
}
