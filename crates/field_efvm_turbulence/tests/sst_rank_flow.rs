//! A developing SST flow gives every rank the values of one rank with the whole mesh.
//!
//! The test starts itself on 1, 2 and 4 ranks.
#![cfg(feature = "mpi_backend")]

use std::panic::{catch_unwind, AssertUnwindSafe};
use std::process::Command;

use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, HaloPeriodicity,
    MeshScheduleSet, StructuredMesh, UniformMesh, UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_boundary::{
    BoundaryPlugin, BoundaryRegistry, NoSlipWall, Periodic, PressureOutlet, SlipWall,
    SubsonicInflow,
};
use field_efvm_eos::{Eos, IdealGas, Prandtl, Viscosity};
use field_efvm_ibm::{Cylinder, CylinderIbmPlugin, GhostCellIbmPlugin};
use field_efvm_solver::{
    AxisymAxes, CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, RkStage,
    SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, EddyViscosity, PrimVar};
use field_efvm_steady::{LocalTimeStepConfig, LocalTimeSteppingPlugin};
use field_efvm_turbulence::{
    SstBc, SstBoundaryRegistry, SstConfig, SstPlugin, SstState, WallTreatment,
};
use grass_app::prelude::*;
use grass_mpi::{finalize_mpi, CommResource, SingleProcessComm};
use grass_scheduler::{Res, ResMut};

const N: [usize; 2] = [16, 16];
const STEPS: usize = 20;
const SPEED: f64 = 60.0;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Flow {
    /// Boundary layer on a wall, resolved to the wall.
    Plate,
    WallFunction,
    LocalSteps,
    /// Channel on a mesh that is itself periodic in x.
    Channel,
    /// The axisymmetric terms of the model.
    Axisymmetric,
    /// A cylinder whose plugins come after `SstPlugin` and change the gas once more.
    Body,
    /// A dense bed: a system after `SstPlugin` lowers `k` in it and removes the
    /// eddy viscosity in its lower part.
    Bed,
    /// `SstBc::Periodic` in x on a mesh that is not periodic.
    PlainPeriodic,
}

struct Alone;

impl Plugin for Alone {
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
}

/// `n` cells that grow by `ratio` from the low side.
fn graded(n: usize, length: f64, ratio: f64) -> Vec<f64> {
    let sum = |cells: usize| (0..cells).map(|i| ratio.powi(i as i32)).sum::<f64>();
    (0..=n).map(|i| length * sum(i) / sum(n)).collect()
}

/// The flow on the process grid `[px, py]`, or on this rank alone.
fn app(flow: Flow, grid: Option<[i32; 2]>) -> App {
    let gas = IdealGas::air();
    let (rho, t) = (1.2, 293.0);
    let p = rho * gas.r_gas * t;
    // Each rank sums the radius from its first cell, and interpolates next to a body in its own
    // coordinates. That is exact for cells of 2^-7 to 2^-10 m; on other meshes the axisymmetric
    // terms (2e-19 of the largest value) and the body (3e-15) leave round-off.
    let (length, growth) = match flow {
        Flow::Axisymmetric => ([0.1, 0.015625], 1.0),
        Flow::Body | Flow::Bed => ([0.125, 0.03125], 1.0),
        _ => ([0.1, 0.02], 1.15),
    };
    let wrapped = matches!(flow, Flow::Channel | Flow::PlainPeriodic);
    let even = wrapped || matches!(flow, Flow::Body | Flow::Bed);
    let config = UniformMeshConfig {
        nx: N[0],
        ny: N[1],
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [length[0], length[1], 0.005],
        x_edges: (!even).then(|| graded(N[0], length[0], 1.05)),
        y_edges: Some(graded(N[1], length[1], growth)),
        z_edges: None,
    };
    let inflow = SubsonicInflow {
        rho,
        u: SPEED,
        v: 0.0,
        w: 0.0,
        t,
    };
    let free = SstBc::Freestream {
        k: 2.0,
        omega: 4000.0,
    };
    let mut sides = BoundaryRegistry::default()
        .with(BoundarySide::YLo, NoSlipWall)
        .with(BoundarySide::YHi, PressureOutlet { p })
        .with_axis(2, SlipWall);
    let mut sst_sides = SstBoundaryRegistry::default()
        .with(BoundarySide::YLo, SstBc::Wall)
        .with(BoundarySide::YHi, free.clone());
    if wrapped {
        sides = sides.with_axis(0, Periodic);
        sst_sides = sst_sides.with_axis(0, SstBc::Periodic);
    } else {
        sides = sides
            .with(BoundarySide::XLo, inflow)
            .with(BoundarySide::XHi, PressureOutlet { p });
        sst_sides = sst_sides.with(BoundarySide::XLo, free);
    }
    if flow == Flow::Axisymmetric {
        sides = sides.with(BoundarySide::YLo, SlipWall);
        sst_sides = sst_sides.with(BoundarySide::YLo, SstBc::Symmetry);
    }
    let mut sst = SstConfig::default();
    if flow == Flow::WallFunction {
        sst.wall_treatment = WallTreatment::standard_wall_function();
    }
    if flow == Flow::Axisymmetric {
        sst.axisym = Some(AxisymAxes {
            radial_axis: 1,
            axial_axis: 0,
        });
    }

    let mut app = App::new();
    if grid.is_some() {
        app.add_plugins(CommPlugin);
    } else {
        app.add_plugins(Alone);
    }
    let halo = HaloPeriodicity::on([flow == Flow::Channel, false, false]);
    app.add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(config.clone()).with_halo_periodicity(halo));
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
                    halo,
                )
                .unwrap();
            },
            ScheduleSetupSet::PreSetup,
        );
    }
    // The start varies along x, so that no seam lies in a uniform flow.
    let wave = move |x: f64| (std::f64::consts::TAU * x / length[0]).sin();
    let vary = if flow == Flow::PlainPeriodic {
        0.0
    } else {
        0.1
    };
    app.add_plugins(CfdStatePlugin::new(move |x| {
        let u = SPEED * (1.0 + vary * wave(x[0]));
        gas.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p, t))
    }))
    .add_plugins(IdealGasPlugin)
    .add_plugins(BoundaryPlugin::<UniformMesh>::new(sides))
    .add_plugins(MusclPlugin::<UniformMesh>::hllc())
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        viscous: true,
        fixed_dt: None,
    }))
    .add_plugins(SstPlugin::<UniformMesh>::with_init_fn(
        sst,
        move |x| (2.0 * (1.0 + 3.0 * vary * wave(x[0])), 4000.0),
        sst_sides,
    ));
    // Both reach across the seams in the middle of the mesh.
    if flow == Flow::Body {
        let cylinder = Cylinder {
            center_xy: [0.0625, 0.015625],
            radius: 0.006,
        };
        let outside = gas.prim_to_cons(&PrimVar::new(rho, SPEED, 0.0, 0.0, p, t));
        app.add_plugins(GhostCellIbmPlugin)
            .add_plugins(CylinderIbmPlugin::new(cylinder, outside));
    }
    if flow == Flow::Bed {
        app.add_update_system(clear_bed, MeshScheduleSet::PreFlux);
    }
    if flow == Flow::LocalSteps {
        app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(
            LocalTimeStepConfig {
                enabled: true,
                cfl: None,
                max_ratio: 50.0,
                ramp_steps: 5,
            },
        ));
    }
    app.add_resource(Viscosity::default());
    app.add_resource(Prandtl::default());
    app
}

fn clear_bed(mesh: Res<UniformMesh>, reg: Res<FieldRegistry>) {
    let gas = reg.expect::<CfdState>("gas");
    let mut sst = reg.expect_mut::<SstState>("sst");
    let mut eddy = reg.expect_mut::<EddyViscosity>("eddy");
    for c in 0..mesh.n_cells_total() {
        let x = mesh.cell_centroid(c);
        if x[0] > 0.04 && x[0] < 0.09 && x[1] < 0.02 {
            sst.q[c].rho_k = 0.5 * gas.u[c].rho;
            if x[1] < 0.01 {
                eddy.mu_t[c] = 0.0;
            }
        }
    }
}

/// Gas, `k`, `omega` and eddy viscosity of cell `c`.
fn values(reg: &FieldRegistry, c: usize) -> [f64; 7] {
    let u = reg.expect::<CfdState>("gas").u[c];
    let q = reg.expect::<SstState>("sst").q[c];
    let mu_t = reg.expect::<EddyViscosity>("eddy").mu_t[c];
    [u.rho, u.rho_u, u.rho_v, u.rho_e, q.rho_k, q.rho_omega, mu_t]
}

/// Largest difference from one rank, relative to the largest value of each quantity.
///
/// It must be 0: with the ghosts of the same stage, all ranks do the arithmetic of one rank.
fn difference(flow: Flow, grid: [i32; 2]) -> f64 {
    let mut runs = [app(flow, Some(grid)), app(flow, None)];
    for app in &mut runs {
        app.prepare();
        for _ in 0..3 * STEPS {
            app.run();
        }
        let state = app.get_resource_ref::<SolverState>().unwrap();
        assert!(state.step == STEPS as u64 && state.rk_stage == RkStage::First);
    }
    let [shared, whole] = &runs;
    let comm = shared.get_resource_ref::<CommResource>().unwrap();
    let [mesh, all] = [shared, whole].map(|app| app.get_resource_ref::<UniformMesh>().unwrap());
    let [reg, reg_all] =
        [shared, whole].map(|app| app.get_resource_ref::<FieldRegistry>().unwrap());
    let dims = mesh.dims();
    let place = [comm.rank() / grid[1], comm.rank() % grid[1]];
    let first = [0, 1].map(|axis| place[axis] as usize * dims[axis]);
    let mut largest = [0.0f64; 7];
    let mut off = [0.0f64; 7];
    for j in 0..N[1] {
        for i in 0..N[0] {
            let expected = values(&reg_all, all.idx(i, j, 0));
            for (large, value) in largest.iter_mut().zip(expected) {
                *large = large.max(value.abs());
            }
            let local = [i.wrapping_sub(first[0]), j.wrapping_sub(first[1])];
            if local[0] < dims[0] && local[1] < dims[1] {
                let c = mesh.idx(local[0], local[1], 0);
                assert_eq!(mesh.cell_centroid(c), all.cell_centroid(all.idx(i, j, 0)));
                for (off, (a, b)) in off
                    .iter_mut()
                    .zip(values(&reg, c).into_iter().zip(expected))
                {
                    assert!(a.is_finite() && b.is_finite());
                    *off = off.max((a - b).abs());
                }
            }
        }
    }
    let worst = off
        .iter()
        .zip(largest)
        .map(|(off, large)| off / large)
        .fold(0.0, f64::max);
    -comm.all_reduce_min_f64(-worst)
}

/// The message of a refused set-up, if this rank refused it.
fn refusal(app: &mut App) -> Option<String> {
    let run = catch_unwind(AssertUnwindSafe(|| {
        app.prepare();
    }));
    run.err().map(|payload| {
        payload
            .downcast_ref::<String>()
            .cloned()
            .unwrap_or_default()
    })
}

fn check(dir: &str) -> Vec<String> {
    let comm = CommResource(Box::new(grass_mpi::MpiCommBackend::new(
        grass_mpi::get_mpi_world(),
    )));
    let size = comm.size();
    let grids: &[[i32; 2]] = match size {
        1 => &[[1, 1]],
        2 => &[[2, 1], [1, 2]],
        _ => &[[4, 1], [1, 4], [2, 2]],
    };
    let mut errors = Vec::new();
    let flows = [
        Flow::Plate,
        Flow::WallFunction,
        Flow::LocalSteps,
        Flow::Channel,
        Flow::Axisymmetric,
        Flow::Body,
        Flow::Bed,
    ];
    for flow in flows {
        for &grid in grids {
            let off = difference(flow, grid);
            if comm.rank() == 0 {
                println!("{flow:?} on {grid:?}: {off:e}");
            }
            if off > 0.0 {
                errors.push(format!("{flow:?} on {grid:?}: off by {off:e}"));
            }
        }
    }
    // Without a periodic halo, a split of the periodic axis is refused and other splits run.
    for &grid in grids {
        let message = refusal(&mut app(Flow::PlainPeriodic, Some(grid)));
        let right = if grid[0] > 1 {
            message
                .as_ref()
                .is_some_and(|m| m.contains("axis 0") && m.contains("with_halo_periodicity"))
        } else {
            message.is_none() && difference(Flow::PlainPeriodic, grid) == 0.0
        };
        if !right {
            errors.push(format!(
                "rank {}, periodic side on {grid:?}: {message:?}",
                comm.rank()
            ));
        }
    }
    std::fs::write(format!("{dir}/{}", comm.rank()), size.to_string()).unwrap();
    errors
}

#[test]
fn sst_rank_flow() {
    const CHILD: &str = "SST_FLOW_CHILD";
    if let Ok(dir) = std::env::var(CHILD) {
        let errors = check(&dir);
        finalize_mpi();
        assert!(errors.is_empty(), "{}", errors.join("\n"));
        return;
    }
    let mut failed = Vec::new();
    for n in [1, 2, 4] {
        // Each rank writes a file of its own: mpirun can put the output of one rank inside a line of
        // another, and text from stderr into stdout.
        let dir = format!("{}/sst_rank_flow_{n}", env!("CARGO_TARGET_TMPDIR"));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let output = Command::new("mpirun")
            .args(["--timeout", "120", "--oversubscribe", "-np", &n.to_string()])
            .arg(std::env::current_exe().unwrap())
            .args(["--nocapture", "--exact", "sst_rank_flow"])
            .env(CHILD, &dir)
            .output()
            .expect("mpirun required");
        let stdout = String::from_utf8_lossy(&output.stdout);
        let finished =
            (0..n).all(|rank| std::fs::read_to_string(format!("{dir}/{rank}")).ok() == Some(n.to_string()));
        println!("{stdout}");
        if !output.status.success() || !finished {
            failed.push(format!(
                "np={n}: {}",
                String::from_utf8_lossy(&output.stderr)
            ));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
