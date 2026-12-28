//! Conservation and serial agreement of every flux path across rank seams and
//! halo-periodic faces.
//!
//! Each case runs on the launched rank count and is compared, cell by cell,
//! with a single-process run of the same problem made inside the same test.
//! One rank covers the halo-periodic faces; `.github/scripts/rank-seam-tests.sh`
//! runs the binary under `mpirun` on 1, 2 and 4 ranks to cover the rank seams.

use field_core::{
    CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, HaloPeriodicity, MeshScheduleSet,
    StructuredMesh, UniformMesh, UniformMeshConfig, UniformMeshPlugin, Vec3,
};
use field_efvm_boundary::{
    BoundaryRegistry, NoSlipWall, Periodic, SlipWall, StructuredBoundaryPlugin,
};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_riemann::Hllc;
use field_efvm_solver::{
    slope_positivity_guard_system, CfdStatePlugin, FastFluxPlugin, FluxPlugin, IdealGasPlugin,
    IntegratorPlugin, MusclPlugin, PositivityClip, ReconstructVars, ReconstructionConfig,
    SlopeGuardStats, SlopeLimiter, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use grass_app::prelude::*;
use grass_mpi::{CommResource, SingleProcessComm};

/// Relative drift allowed in each conserved total over a run.
const DRIFT_BAND: f64 = 1e-12;
/// Relative per-cell difference allowed against the single-process run.
const FIELD_BAND: f64 = 1e-11;
const STEPS: usize = 60;

const LIMITERS: [SlopeLimiter; 2] = [SlopeLimiter::Minmod, SlopeLimiter::MonotonizedCentral];
const VARS: [ReconstructVars; 3] = [
    ReconstructVars::Conserved,
    ReconstructVars::Primitive,
    ReconstructVars::Characteristic,
];

#[derive(Clone, Copy, Debug)]
enum Scheme {
    FirstOrder,
    FastFirstOrder,
    Muscl(SlopeLimiter),
    Guarded(SlopeLimiter),
    General(ReconstructVars, SlopeLimiter, bool),
}

impl Scheme {
    fn all() -> Vec<Self> {
        let mut out = vec![Self::FirstOrder, Self::FastFirstOrder];
        for lim in LIMITERS {
            out.push(Self::Muscl(lim));
            out.push(Self::Guarded(lim));
            for vars in VARS {
                for clip in [false, true] {
                    if vars != ReconstructVars::Conserved || clip {
                        out.push(Self::General(vars, lim, clip));
                    }
                }
            }
        }
        out
    }
}

#[derive(Clone, Copy, Debug)]
struct Case {
    scheme: Scheme,
    periodic: bool,
    viscous: bool,
    stretched: bool,
    cells: [usize; 3],
}

struct SerialComm;

impl Plugin for SerialComm {
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

fn stretched_edges(n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            let s = i as f64 / n as f64;
            s + 0.08 * (2.0 * std::f64::consts::PI * s).sin()
        })
        .collect()
}

fn mesh_config(case: Case) -> UniformMeshConfig {
    let [nx, ny, nz] = case.cells;
    let edges = |n: usize| case.stretched.then(|| stretched_edges(n));
    UniformMeshConfig {
        nx,
        ny,
        nz,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 1.0, if nz == 1 { 1.0 / nx as f64 } else { 1.0 }],
        x_edges: edges(nx),
        y_edges: edges(ny),
        z_edges: None,
    }
}

fn initial_state(x: Vec3, three_d: bool) -> ConsVar {
    let tau = 2.0 * std::f64::consts::PI;
    let (sx, cy) = ((tau * x[0]).sin(), (tau * x[1]).cos());
    let sz = if three_d { (tau * x[2]).sin() } else { 0.0 };
    let bump = (-((x[0] - 0.4).powi(2) + (x[1] - 0.45).powi(2)) / 0.02).exp();
    let p = 1.0e5 * (1.0 + 0.8 * bump);
    let rho = 1.0 + 0.5 * bump + 0.1 * sx * cy;
    let w = if three_d { 30.0 * sx * cy } else { 0.0 };
    let (u, v) = (60.0 * cy + 20.0 * sz, 45.0 * sx + 15.0 * sz);
    IdealGas::air().prim_to_cons(&PrimVar::new(rho, u, v, w, p, 0.0))
}

fn unlimited(lim: SlopeLimiter) -> MusclPlugin<UniformMesh> {
    MusclPlugin::hllc().with_limiter(lim).with_reconstruction(ReconstructionConfig::unlimited())
}

fn build(case: Case, serial: bool) -> App {
    let mut app = App::new();
    if serial {
        app.add_plugins(SerialComm);
    } else {
        app.add_plugins(CommPlugin);
    }
    let three_d = case.cells[2] > 1;
    let mut mesh = UniformMeshPlugin::new(mesh_config(case));
    let mut bcs = BoundaryRegistry::default();
    for axis in 0..3 {
        let wrap = case.periodic && (axis < 2 || three_d);
        // In-plane viscous walls must be no-slip: a slip wall's shear does work on the
        // gas. The z sides of a planar case are symmetry planes.
        bcs = if wrap {
            bcs.with_axis(axis, Periodic)
        } else if case.viscous && (axis < 2 || three_d) {
            bcs.with_axis(axis, NoSlipWall)
        } else {
            bcs.with_axis(axis, SlipWall)
        };
    }
    if case.periodic {
        mesh = mesh.with_halo_periodicity(HaloPeriodicity::on([true, true, three_d]));
    }
    app.add_plugins(FieldRegistryPlugin)
        .add_plugins(mesh)
        .add_plugins(IdealGasPlugin)
        .add_plugins(CfdStatePlugin::new(move |x| initial_state(x, three_d)));
    app.add_resource(Viscosity::Constant(0.4));
    match case.scheme {
        Scheme::FirstOrder => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        Scheme::FastFirstOrder => {
            app.add_plugins(FastFluxPlugin::new(Hllc));
        }
        Scheme::Muscl(lim) => {
            app.add_plugins(unlimited(lim));
        }
        Scheme::Guarded(lim) => {
            app.add_plugins(unlimited(lim));
            app.add_resource(SlopeGuardStats::default());
            app.add_update_system(
                slope_positivity_guard_system::<UniformMesh>,
                MeshScheduleSet::PreFlux,
            );
        }
        Scheme::General(vars, lim, clip) => {
            // Floors this tight bind on the pulse, so the clip scale matters at the seams.
            let clip = if clip {
                PositivityClip::with_floors(0.97, 0.97)
            } else {
                PositivityClip::off()
            };
            app.add_plugins(
                MusclPlugin::<UniformMesh>::hllc()
                    .with_limiter(lim)
                    .with_reconstruction(ReconstructionConfig { vars, clip }),
            );
        }
    }
    let h = 1.0 / case.cells[0] as f64;
    app.add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: Some(2.0e-4 * h),
            viscous: case.viscous,
        }));
    app.prepare();
    app
}

fn components(u: &ConsVar) -> [f64; 5] {
    [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e]
}

fn totals(app: &App) -> [f64; 5] {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mut sum = [0.0; 5];
    for (c, u) in state
        .u
        .iter()
        .enumerate()
        .filter(|(c, _)| mesh.is_local_cell(*c))
    {
        for (s, v) in sum.iter_mut().zip(components(u)) {
            *s += v * mesh.cell_volume(c);
        }
    }
    sum.map(|s| comm.all_reduce_sum_f64(s))
}

/// Interior index of the serial cell whose centre is `x`.
fn serial_cell(serial: &UniformMesh, x: Vec3) -> usize {
    let dims = serial.dims();
    let mut ijk = [0usize; 3];
    for axis in 0..3 {
        ijk[axis] = (0..dims[axis])
            .min_by(|&a, &b| {
                let d = |n: usize| {
                    let mut at = [0usize; 3];
                    at[axis] = n;
                    (serial.cell_centroid(serial.idx(at[0], at[1], at[2]))[axis] - x[axis]).abs()
                };
                d(a).total_cmp(&d(b))
            })
            .unwrap();
    }
    serial.idx(ijk[0], ijk[1], ijk[2])
}

/// Largest per-cell difference from the serial run, scaled per conserved group.
fn field_difference(app: &App, serial: &App) -> f64 {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let s_mesh = serial.get_resource_ref::<UniformMesh>().unwrap();
    let s_reg = serial.get_resource_ref::<FieldRegistry>().unwrap();
    let s_state = s_reg.expect::<CfdState>("CfdState");
    let scale = [1.0, 400.0, 400.0, 400.0, 2.5e5];
    let mut worst = 0.0f64;
    for (c, u) in state
        .u
        .iter()
        .enumerate()
        .filter(|(c, _)| mesh.is_local_cell(*c))
    {
        let r = components(&s_state.u[serial_cell(&s_mesh, mesh.cell_centroid(c))]);
        for ((a, b), s) in components(u).into_iter().zip(r).zip(scale) {
            let d = (a - b).abs() / s;
            worst = if d.is_nan() {
                f64::INFINITY
            } else {
                worst.max(d)
            };
        }
    }
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    -comm.all_reduce_min_f64(-worst)
}

/// Runs `case` and returns a failure line when a band is missed.
fn check(case: Case) -> Option<String> {
    let mut app = build(case, false);
    let mut serial = build(case, true);
    let before = totals(&app);
    for _ in 0..3 * STEPS {
        app.run();
        serial.run();
    }
    let after = totals(&app);
    let momentum = 400.0 * before[0];
    let scale = [before[0], momentum, momentum, momentum, before[4]];
    // A wall exerts an impulse, so only a periodic box conserves momentum.
    let gated: &[usize] = if case.periodic {
        &[0, 1, 2, 3, 4]
    } else {
        &[0, 4]
    };
    let drift: Vec<f64> = (0..5).map(|m| (after[m] - before[m]) / scale[m]).collect();
    let field = field_difference(&app, &serial);
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let ok = gated.iter().all(|&m| drift[m].abs() <= DRIFT_BAND) && field <= FIELD_BAND;
    let line = format!(
        "ranks={} {case:?}: drift=[{:.1e} {:.1e} {:.1e} {:.1e} {:.1e}] field={field:.1e}",
        comm.size(),
        drift[0],
        drift[1],
        drift[2],
        drift[3],
        drift[4],
    );
    if comm.rank() == 0 {
        println!("{} {line}", if ok { "PASS" } else { "FAIL" });
    }
    (!ok).then_some(line)
}

fn cases() -> Vec<Case> {
    let mut out = Vec::new();
    for scheme in Scheme::all() {
        for viscous in [false, true] {
            for (periodic, stretched) in
                [(false, false), (true, false), (false, true), (true, true)]
            {
                out.push(Case {
                    scheme,
                    periodic,
                    viscous,
                    stretched,
                    cells: [16, 16, 1],
                });
            }
        }
    }
    for scheme in [
        Scheme::FirstOrder,
        Scheme::Muscl(SlopeLimiter::MonotonizedCentral),
        Scheme::General(
            ReconstructVars::Primitive,
            SlopeLimiter::MonotonizedCentral,
            true,
        ),
    ] {
        for viscous in [false, true] {
            let cells = [12, 12, 12];
            out.push(Case {
                scheme,
                periodic: true,
                viscous,
                stretched: false,
                cells,
            });
        }
    }
    out
}

// One test, so that it can finalize MPI: a launched rank that exits without
// `MPI_Finalize` makes `mpirun` report failure.
#[test]
fn every_flux_path_conserves_and_matches_serial_across_seams() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let failed: Vec<String> = cases().into_iter().filter_map(check).collect();
    grass_mpi::finalize_mpi();
    assert!(
        failed.is_empty(),
        "{} case(s) failed:\n{}",
        failed.len(),
        failed.join("\n")
    );
}
