//! **Does a decomposed run report the whole body, or one rank's share of it?**
//!
//! `field_efvm_surface`'s probe was correct per rank and had no cross-rank gather, so
//! `SurfaceLoads::viscous_force()` from a 4-rank run was roughly a quarter of
//! the drag — with no warning, and with the fraction depending on where the
//! ranks were cut. Worse, `stations_from_boundary` indexed the *local* subdomain
//! extent, so a rank whose subdomain did not reach the wall still built a full
//! plane of stations on its own interior seam: fabricated wall in the middle of
//! the fluid. Every future plume-surface wall-pressure and re-entry drag or
//! heat-load number taken from a multi-rank run inherited both.
//!
//! This benchmark gates the fix at 1, 2 and 4 ranks on a case where a wall
//! **crosses a subdomain seam**, and proves the seam is really crossed rather
//! than passing by accident.
//!
//! # The case
//!
//! A `UniformMesh` box, `nx × ny × 1`, with `nx = 2 ny` so FIELD's own
//! `factor_decomposition` splits **x** first: the `YLo` wall (a plane of
//! constant y, spanning x) is therefore cut by every seam, which is the
//! configuration under test. The same run also probes the `XLo` wall, which on
//! an x-split is owned by **rank 0 alone** — so one run covers both failure
//! modes: a wall split across ranks, and a wall absent from most of them.
//!
//! Two arms, measuring two different things:
//!
//! | arm | the fluid state the probe reads | what it can gate |
//! |---|---|---|
//! | `exact` | a closed-form analytic field, evaluated at the sample points | the **gather**, to round-off and in part bitwise, because the per-station load is a function of station geometry alone and that geometry is bitwise rank-invariant |
//! | `cfd`  | this repo's solver, after a short viscous run on the decomposed mesh | the **plugin path** end to end, but only to the solver's own rank-invariance, which is round-off and not bitwise |
//!
//! The split is deliberate. A rank-invariance gate run against the solver
//! measures the sum of two things — the gather and the viscous operator's
//! one-sided tangential gradient at a subdomain edge, which
//! `examples/bench_viscous_periodic_shear` records as *not* bitwise
//! rank-invariant. Only the `exact` arm can hold the gather alone, so only the
//! `exact` arm carries the tight bands.
//!
//! # Running it
//!
//! ```text
//! # serial build, no MPI at all: the 1-rank reference
//! cargo run --release --example bench_surface_loads_ranks -- --mode exact --out <dir>
//!
//! # real MPI (no p4est needed, so this is the build the Macs run)
//! cargo build --release --example bench_surface_loads_ranks --features mpi_uniform
//! mpirun -np 4 target/release/examples/bench_surface_loads_ranks --mode exact --out <dir>
//! ```
//!
//! Every invocation writes one JSON record per `(arm, rank count)` into `--out`
//! from rank 0; `sweep.py` drives the ladder, applies the gates and writes the
//! summary. The gates are *in* `sweep.py`, not in the binary, so a record is a
//! measurement and the verdict is derived from committed records.

use std::fs;
use std::io::Write;
use std::path::PathBuf;

use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_state::{CfdState, PrimVar};
// `grass_mpi` is re-exported by `field_efvm_surface` on purpose: the root package takes
// it as an *optional* dependency behind `mpi_uniform`, so a build without that
// feature cannot name `grass_mpi` directly, and this benchmark has to run both
// ways. See the re-export's comment in `field_efvm_surface`.
use field_efvm_surface::grass_mpi::{finalize_mpi, CommBackend, CommResource};
use field_efvm_surface::{
    gather_surface_loads, gather_surface_totals, probe_surface, seam_adjacent_stations,
    stations_from_boundary, ProbeConfig, SurfaceLoads, SurfaceTotals, WallStation, WallStations,
};
use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, StructuredMesh,
    UniformMesh, UniformMeshConfig, UniformMeshPlugin, Vec3,
};
use grass_app::prelude::*;

// ─── The case, in SI ─────────────────────────────────────────────────────────

/// Domain length along x [m]. The wall under test is the `YLo` plane, so the
/// wall spans this length and the x-split cuts it.
const LX: f64 = 0.4;
/// Domain height along y [m].
const LY: f64 = 0.2;
/// Wall temperature [K], so the heat-flux column is exercised and `heat_load`
/// is a real integral rather than an absence.
const T_WALL: f64 = 300.0;
/// Free-stream temperature scale [K].
const T_INF: f64 = 350.0;
/// Reference pressure [Pa].
const P_REF: f64 = 1.0e5;
/// Shear scale [1/s] of the analytic field: `u ∝ SHEAR_RATE · y`.
const SHEAR_RATE: f64 = 4.0e2;
/// Dynamic viscosity [Pa·s] — air at ~300 K, constant so the gate is not about
/// the viscosity law.
const MU: f64 = 1.85e-5;
/// Point the moment is taken about [m]: deliberately **not** the origin and not
/// on the wall, so every moment component has a non-zero lever arm and a sign
/// error cannot hide.
const MOMENT_ORIGIN: Vec3 = [0.13, -0.07, 0.011];

/// The analytic fluid state at `p`, for the `exact` arm.
///
/// It is **not** a solution of anything, and the benchmark does not claim it is:
/// this arm verifies the *gather*, and for that the only property that matters
/// is that the state at a sample point is a pure function of the point, so the
/// per-station load is bitwise independent of which rank measured it.
///
/// It is chosen to make every gated number non-trivial:
/// * `u` and `w` both vary along x, so `τ_w` has two tangential components and
///   both vary along the wall — a gather that summed magnitudes instead of
///   vectors would not survive.
/// * `p` varies along x, so the pressure force on the `YLo` wall and the moment
///   about `MOMENT_ORIGIN` both have contributions that cancel partially; a
///   dropped or duplicated station moves them.
/// * `T` exceeds `T_WALL` and varies along the wall, so `q_w` is non-zero,
///   signed into the wall, and station-dependent.
fn analytic(p: Vec3) -> Option<PrimVar> {
    let kx = std::f64::consts::TAU / LX;
    let sx = (kx * p[0]).sin();
    let cx = (kx * p[0]).cos();
    // Linear in y so the no-slip polynomial fit is exact and the probe's own
    // truncation error is not part of this measurement.
    let u = SHEAR_RATE * p[1] * (1.0 + 0.35 * sx);
    let w = 0.6 * SHEAR_RATE * p[1] * cx;
    let v = 0.0;
    let t = T_INF + 180.0 * p[1] / LY * (1.0 + 0.4 * cx);
    let pr = P_REF * (1.0 + 0.08 * sx + 0.03 * (p[1] / LY));
    let rho = pr / (287.058 * t);
    Some(PrimVar::new(rho, u, v, w, pr, t))
}

// ─── Mesh ────────────────────────────────────────────────────────────────────

fn mesh_config(ny: usize) -> UniformMeshConfig {
    let nx = 2 * ny;
    UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [LX, LY, LX / nx as f64],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    }
}

/// The FIELD substrate only: comm backend, field registry, decomposed mesh.
///
/// The decomposition is **not** chosen here — `UniformMeshPlugin` factors the
/// rank count itself (`PreSetup`, `decompose_mesh`) and records the grid on the
/// comm backend. Going through the plugin rather than calling
/// `from_config_decomposed` by hand is the point: the `exact` arm then measures
/// the partition a real run gets, not one this benchmark invented.
fn substrate_app(ny: usize) -> App {
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(mesh_config(ny)));
    app.prepare();
    app
}

/// `YLo` and `XLo` stations on this rank, each isothermal at `T_WALL` so the
/// heat-flux path is live.
fn wall(mesh: &UniformMesh, side: BoundarySide) -> WallStations {
    let s = stations_from_boundary(mesh, side);
    WallStations::new(
        s.stations
            .iter()
            .map(|st| st.with_wall_temperature(T_WALL))
            .collect::<Vec<WallStation>>(),
    )
}

// ─── One measurement ─────────────────────────────────────────────────────────

/// Everything one `(arm, side, rank count)` measurement reports.
struct Record {
    side: &'static str,
    /// Stations this rank holds — the number the un-gathered code would have
    /// integrated. Kept so the negative control can show how wrong that was.
    local_stations: usize,
    local_totals: SurfaceTotals,
    /// `gather_surface_totals`: the all-reduce path.
    gathered: SurfaceTotals,
    /// Re-integration of the canonically-sorted gathered station set on rank 0
    /// — an independent route to the same global totals, whose summation order
    /// does not depend on the rank count at all.
    reintegrated: SurfaceTotals,
    /// Stations whose owning cell also touches a cross-rank seam. The
    /// non-vacuity instrument: `0` means the decomposition never cut this wall
    /// and the measurement proves nothing about a seam.
    seam_stations: usize,
    /// Ranks that hold at least one station of this wall.
    ranks_with_wall: i32,
}

fn measure(
    mesh: &UniformMesh,
    side_name: &'static str,
    loads: &SurfaceLoads,
    stations: &WallStations,
    comm: &dyn CommBackend,
) -> Option<Record> {
    let local_totals = loads.totals(MOMENT_ORIGIN);
    let gathered = gather_surface_totals(loads, MOMENT_ORIGIN, comm);
    let seam_local = seam_adjacent_stations(mesh, stations);
    let seam_stations = comm.all_reduce_sum_f64(seam_local as f64) as usize;
    let has = if stations.is_empty() { 0.0 } else { 1.0 };
    let ranks_with_wall = comm.all_reduce_sum_f64(has) as i32;
    // Every rank must reach this call: it is the gather.
    let global = gather_surface_loads(loads, comm);
    let g = global?; // rank 0 only from here
    let reintegrated = g.totals(MOMENT_ORIGIN);
    Some(Record {
        side: side_name,
        local_stations: loads.loads.len(),
        local_totals,
        gathered,
        reintegrated,
        seam_stations,
        ranks_with_wall,
    })
}

// ─── JSON ────────────────────────────────────────────────────────────────────

/// Full-precision so a bitwise comparison survives the round trip. `{:.17e}`
/// is enough to round-trip any `f64`.
fn jf(x: f64) -> String {
    if x.is_finite() {
        format!("{x:.17e}")
    } else {
        "null".to_string()
    }
}

fn jv(v: Vec3) -> String {
    format!("[{},{},{}]", jf(v[0]), jf(v[1]), jf(v[2]))
}

fn jt(t: &SurfaceTotals) -> String {
    format!(
        "{{\"n_stations\":{},\"n_missed\":{},\"n_heat\":{},\"n_ranks\":{},\
         \"area\":{},\"pressure_force\":{},\"viscous_force\":{},\"force\":{},\
         \"moment\":{},\"heat_load\":{},\"peak_shear\":{},\"mean_shear\":{}}}",
        t.n_stations,
        t.n_missed,
        t.n_heat,
        t.n_ranks,
        jf(t.area),
        jv(t.pressure_force),
        jv(t.viscous_force),
        jv(t.force()),
        jv(t.moment),
        jf(t.heat_load),
        jf(t.peak_shear),
        jf(t.mean_shear()),
    )
}

#[allow(clippy::too_many_arguments)]
fn write_record(
    out: &PathBuf,
    arm: &str,
    ny: usize,
    size: i32,
    decomp: [i32; 3],
    steps: usize,
    wall_secs: f64,
    recs: &[Record],
) {
    fs::create_dir_all(out).expect("create --out");
    let mut s = String::new();
    s.push_str("{\n");
    s.push_str(&format!("  \"arm\": \"{arm}\",\n"));
    s.push_str(&format!("  \"ranks\": {size},\n"));
    s.push_str(&format!("  \"ny\": {ny},\n"));
    s.push_str(&format!("  \"nx\": {},\n", 2 * ny));
    s.push_str(&format!(
        "  \"decomposition\": [{},{},{}],\n",
        decomp[0], decomp[1], decomp[2]
    ));
    s.push_str(&format!("  \"steps\": {steps},\n"));
    s.push_str(&format!("  \"mu\": {},\n", jf(MU)));
    s.push_str(&format!("  \"moment_origin\": {},\n", jv(MOMENT_ORIGIN)));
    s.push_str(&format!("  \"wall_secs\": {},\n", jf(wall_secs)));
    s.push_str("  \"walls\": [\n");
    for (i, r) in recs.iter().enumerate() {
        s.push_str(&format!(
            "    {{\"side\":\"{}\",\"rank0_local_stations\":{},\"seam_stations\":{},\
             \"ranks_with_wall\":{},\n     \"rank0_local\":{},\n     \"gathered\":{},\n     \
             \"reintegrated\":{}}}{}\n",
            r.side,
            r.local_stations,
            r.seam_stations,
            r.ranks_with_wall,
            jt(&r.local_totals),
            jt(&r.gathered),
            jt(&r.reintegrated),
            if i + 1 == recs.len() { "" } else { "," }
        ));
    }
    s.push_str("  ]\n}\n");
    let path = out.join(format!("{arm}_np{size}_ny{ny}.json"));
    let mut f = fs::File::create(&path).expect("write record");
    f.write_all(s.as_bytes()).expect("write record");
    println!("[bench_surface_loads_ranks] wrote {}", path.display());
}

// ─── Arms ────────────────────────────────────────────────────────────────────

fn run_exact(out: &PathBuf, ny: usize) {
    let t0 = std::time::Instant::now();
    let app = substrate_app(ny);
    let mesh = app.get_resource_ref::<UniformMesh>().expect("mesh");
    let comm_res = app.get_resource_ref::<CommResource>().expect("comm");
    let comm: &dyn CommBackend = &**comm_res;
    let decomp = comm.processor_decomposition();
    let mut recs = Vec::new();
    for (side, name) in [(BoundarySide::YLo, "YLo"), (BoundarySide::XLo, "XLo")] {
        let st = wall(&mesh, side);
        let loads = probe_surface(&st, &analytic, &probe_config(&mesh, side));
        if let Some(r) = measure(&mesh, name, &loads, &st, comm) {
            recs.push(r);
        }
    }
    if comm.rank() == 0 {
        write_record(out, "exact", ny, comm.size(), decomp, 0, t0.elapsed().as_secs_f64(), &recs);
    }
}

/// One wall-normal sample offset, on the first cell centre out from the wall.
///
/// Per side, because the offset is a physical distance along the normal and this
/// mesh has `dx ≠ dy`: the `YLo` wall samples along y and the `XLo` wall along
/// x. Landing exactly on a cell centre matters for the `cfd` arm — the mesh
/// sampler is trilinear, so a sample at a cell centre returns that cell's stored
/// value exactly and no interpolation error enters.
///
/// One sample, not two: `docs/SURFACE_LOAD_HANDOFF.md` §5.2 tells a coupler to
/// use `ProbeConfig::first_order` on solver output, so that is what the gate
/// exercises. It is also exact for the analytic field, which is linear in the
/// wall-normal coordinate on the `YLo` wall.
fn probe_config(mesh: &UniformMesh, side: BoundarySide) -> ProbeConfig {
    let h = 0.5 * mesh.spacing(side.axis(), 0);
    ProbeConfig::first_order(h, Viscosity::Constant(MU))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut out = PathBuf::from("examples/bench_surface_loads_ranks/out");
    let mut arm = "exact".to_string();
    let mut ny = 32usize;
    let mut steps = 200usize;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                out = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--mode" => {
                arm = args[i + 1].clone();
                i += 2;
            }
            "--ny" => {
                ny = args[i + 1].parse().expect("--ny");
                i += 2;
            }
            "--steps" => {
                steps = args[i + 1].parse().expect("--steps");
                i += 2;
            }
            other => panic!("unknown argument {other}"),
        }
    }
    // The communicator is the app's, from `field_core::CommPlugin`: without
    // `mpi_uniform` that is `SingleProcessComm`, whose collectives are the
    // identity, and with it the real MPI backend. So the serial reference leg
    // and the decomposed legs run the *same* code through the same plugin —
    // which is what the ladder's 1-rank rung has to be able to claim.
    match arm.as_str() {
        "exact" => run_exact(&out, ny),
        "cfd" => cfd_arm::run(&out, ny, steps),
        other => panic!("unknown --mode {other}; expected exact|cfd"),
    }
    // After the `App` -- and with it the `CommResource` holding a duplicated
    // communicator -- has been dropped. Without this, `mpirun` reports every
    // rank as having "exited without calling finalize" and returns 1 on a run
    // whose records are all correct, which is an exit code that means nothing.
    // A no-op in the non-MPI build.
    finalize_mpi();
}

// ─── The `cfd` arm ───────────────────────────────────────────────────────────

/// Without MPI this arm still runs, on one rank: it is the serial reference the
/// decomposed runs are compared against.
mod cfd_arm {
    use super::*;
    use field_efvm_boundary::{BoundaryRegistry, NoSlipWall, StructuredBoundaryPlugin, Symmetry};
    use field_efvm_solver::{
        CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    };
    use field_efvm_surface::MeshSampler;

    /// Initial state: the analytic field, so the solver starts with a live wall
    /// gradient and the run is a relaxation rather than a start-up from rest.
    fn ic(eos: IdealGas) -> impl Fn(Vec3) -> field_efvm_state::ConsVar + Send + Sync + 'static {
        move |x: Vec3| eos.prim_to_cons(&analytic(x).expect("analytic state"))
    }

    /// Fixed timestep [s], from the mesh spacing and the analytic field's own
    /// fastest wave.
    ///
    /// Fixed rather than CFL-driven for the same reason
    /// `examples/bench_viscous_periodic_shear` fixes it: a CFL `dt` is a
    /// min-reduction over cells and so is bitwise rank-invariant only *while
    /// the solutions agree*, which is the thing under test. A fixed `dt`
    /// removes it as a variable.
    fn fixed_dt(ny: usize) -> f64 {
        let cfg = mesh_config(ny);
        let dx = LX / cfg.nx as f64;
        let dy = LY / cfg.ny as f64;
        let a = (1.4 * 287.058 * (T_INF + 180.0 * 1.4)).sqrt();
        let u = SHEAR_RATE * LY * 1.35;
        0.25 * dx.min(dy) / (a + u)
    }

    pub fn run(out: &PathBuf, ny: usize, substeps: usize) {
        let t0 = std::time::Instant::now();
        let eos = IdealGas::air();
        // `NoSlipWall` on y, so the wall the probe reads is a real no-slip wall;
        // `Symmetry` on x and z, which needs no cross-rank periodic wrap and is
        // stable for a short relaxation. This arm asks whether the gather
        // survives a *solver* field under decomposition, not whether the wall
        // physics is right -- `examples/bench_surface_loads` owns that question
        // against an exact Hiemenz solution.
        let bcs = BoundaryRegistry::default()
            .with_axis(0, Symmetry)
            .with_axis(1, NoSlipWall)
            .with_axis(2, Symmetry);
        let mut app = App::new();
        app.add_plugins(CommPlugin)
            .add_plugins(FieldRegistryPlugin)
            .add_plugins(UniformMeshPlugin::new(mesh_config(ny)))
            .add_plugins(CfdStatePlugin::new(ic(eos)))
            .add_plugins(IdealGasPlugin)
            .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
            .add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(IntegratorPlugin::rk3())
            .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
                cfl: 0.4,
                fixed_dt: Some(fixed_dt(ny)),
                viscous: true,
            }));
        app.add_resource(Viscosity::Constant(MU));
        app.prepare();
        // SSP-RK3 is three `app.run()` substeps per physical step, so
        // `--steps` counts substeps and the physical step count is a third of
        // it. Both go in the record.
        for _ in 0..substeps {
            app.run();
        }

        let mesh = app.get_resource_ref::<UniformMesh>().expect("mesh");
        let reg = app.get_resource_ref::<FieldRegistry>().expect("registry");
        let comm_res = app.get_resource_ref::<CommResource>().expect("comm");
        let comm: &dyn CommBackend = &**comm_res;
        let state = reg.expect::<CfdState>("CfdState");
        let decomp = comm.processor_decomposition();
        let sampler = MeshSampler {
            mesh: &*mesh,
            state: &state,
            mask: None,
            eos: &eos,
        };
        let mut recs = Vec::new();
        for (side, name) in [(BoundarySide::YLo, "YLo"), (BoundarySide::XLo, "XLo")] {
            let st = wall(&mesh, side);
            let loads = probe_surface(&st, &sampler, &probe_config(&mesh, side));
            if let Some(r) = measure(&mesh, name, &loads, &st, comm) {
                recs.push(r);
            }
        }
        if comm.rank() == 0 {
            write_record(
                out,
                "cfd",
                ny,
                comm.size(),
                decomp,
                substeps,
                t0.elapsed().as_secs_f64(),
                &recs,
            );
        }
    }
}
