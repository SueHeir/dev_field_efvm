//! **bench_double_mach_reflection** — the Mach 10 / 30° double Mach reflection
//! of Woodward & Colella (1984) §IVc, run on the FIELD finite-volume tier.
//!
//! One binary, two mesh backends, identical physics:
//!
//! ```text
//! # uniform grid, N cells per unit length (so 4N x N over [0,4]x[0,1])
//! cargo run --release -p dev_field_efvm --bin double_mach_reflection -- \
//!     --mode uniform --n 120 --out out/uniform_120
//!
//! # p4est AMR: base grid N, refined `--levels` times (finest = N*2^levels)
//! cargo run --release -p dev_field_efvm --features mpi_backend \
//!     --bin double_mach_reflection -- \
//!     --mode amr --n 120 --levels 1 --out out/amr_120x2
//! ```
//!
//! Each run writes `rho.npy`, `rhov.npy` (sampled on a uniform picture grid at
//! the run's finest spacing, so AMR and uniform output are directly
//! comparable) and `summary.json`. `sweep.py` drives the cases, applies the
//! triple-point detection rule, and renders the committed plots.
//!
//! See `README.md` for the evidence tier, the published reference values, the
//! acceptance bands, and the honest statement of where this test is weak.

mod dmr;
mod grid;

#[cfg(feature = "mpi_backend")]
mod amr;

use std::path::PathBuf;
use std::time::Instant;

use cfd_eos::{EosResource, IdealGas};
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter, SolverConfig,
    SolverPlugin, SolverState,
};
use cfd_state::CfdState;
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use grass_app::prelude::*;

use grid::{sample_to_grid, write_npy, CellBox, SlotMap};

// ─── Problem geometry ────────────────────────────────────────────────────────

/// Domain is [0,4] x [0,1]; only [0,3] is reported, matching WC1984 Fig. 4.
pub const DOMAIN_X: f64 = 4.0;
pub const DOMAIN_Y: f64 = 1.0;
/// Reported (plotted and measured) window.
pub const VIEW_X: f64 = 3.0;

// ─── CLI ─────────────────────────────────────────────────────────────────────

#[derive(Clone)]
pub struct Options {
    pub mode: String,
    /// Base grid resolution in cells per unit length.
    pub n: usize,
    /// AMR refinement levels above the base grid (finest spacing = 1/(n·2^levels)).
    pub levels: u32,
    pub cfl: f64,
    pub t_final: f64,
    pub out: PathBuf,
    /// Picture-grid resolution (cells per unit length); defaults to the finest.
    pub sample: usize,
    pub regrid_every: u64,
    pub refine_tol: f64,
    pub coarsen_tol: f64,
    pub buffer: usize,
    pub limiter: SlopeLimiter,
}

fn parse_args() -> Options {
    let mut o = Options {
        mode: "uniform".into(),
        n: 60,
        levels: 1,
        cfl: 0.3,
        t_final: dmr::T_FINAL,
        out: PathBuf::from("out/dmr"),
        sample: 0,
        regrid_every: 10,
        refine_tol: 0.08,
        coarsen_tol: 0.03,
        buffer: 6,
        limiter: SlopeLimiter::Minmod,
    };
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        let key = args[i].as_str();
        let mut val = || {
            i += 1;
            args.get(i).cloned().unwrap_or_else(|| panic!("missing value for {key}"))
        };
        match key {
            "--mode" => o.mode = val(),
            "--n" => o.n = val().parse().expect("--n"),
            "--levels" => o.levels = val().parse().expect("--levels"),
            "--cfl" => o.cfl = val().parse().expect("--cfl"),
            "--t-final" => o.t_final = val().parse().expect("--t-final"),
            "--out" => o.out = PathBuf::from(val()),
            "--sample" => o.sample = val().parse().expect("--sample"),
            "--regrid-every" => o.regrid_every = val().parse().expect("--regrid-every"),
            "--refine-tol" => o.refine_tol = val().parse().expect("--refine-tol"),
            "--coarsen-tol" => o.coarsen_tol = val().parse().expect("--coarsen-tol"),
            "--buffer" => o.buffer = val().parse().expect("--buffer"),
            "--limiter" => {
                o.limiter = match val().as_str() {
                    "mc" | "monotonized-central" => SlopeLimiter::MonotonizedCentral,
                    _ => SlopeLimiter::Minmod,
                }
            }
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }
    if o.sample == 0 {
        o.sample = o.finest_n();
    }
    o
}

impl Options {
    /// Finest resolution in cells per unit length.
    pub fn finest_n(&self) -> usize {
        if self.mode == "amr" {
            self.n * (1usize << self.levels)
        } else {
            self.n
        }
    }
    pub fn finest_h(&self) -> f64 {
        1.0 / self.finest_n() as f64
    }
}

// ─── Shared helpers ──────────────────────────────────────────────────────────

pub fn gas() -> IdealGas {
    IdealGas { gamma: dmr::GAMMA, r_gas: dmr::R_GAS }
}

/// Mutate a registered resource through the app's resource cell.
pub fn with_resource_mut<R: 'static, T>(app: &App, f: impl FnOnce(&mut R) -> T) -> T {
    let cell = app
        .resource_cell(std::any::TypeId::of::<R>())
        .unwrap_or_else(|| panic!("resource {} not registered", std::any::type_name::<R>()));
    let mut b = cell.borrow_mut();
    f(b.downcast_mut::<R>().expect("resource type mismatch"))
}

/// A marker plugin that declares the DMR boundary system's capability, so the
/// solver plugins' `requires("boundary_conditions")` contract is satisfied by
/// this benchmark's own position/time-dependent rule instead of the registry.
pub struct DmrBoundaryPlugin<M: FvMesh>(pub std::marker::PhantomData<fn() -> M>);

impl<M: FvMesh> Plugin for DmrBoundaryPlugin<M> {
    fn build(&self, app: &mut App) {
        app.add_update_system(dmr::dmr_boundary_system::<M>, MeshScheduleSet::Boundary);
        app.add_resource(dmr::MassBudget::default());
        app.add_update_system(dmr::mass_budget_system::<M>, MeshScheduleSet::PostFlux);
    }
    fn provides(&self) -> Vec<&str> {
        vec!["boundary_conditions"]
    }
    fn requires(&self) -> Vec<&str> {
        vec!["cfd_state", "eos", "mesh"]
    }
}

/// Total mass over owned cells.
pub fn total_mass<M: FvMesh>(mesh: &M, u: &[cfd_state::ConsVar]) -> f64 {
    (0..mesh.n_cells_total())
        .filter(|&c| mesh.is_local_cell(c))
        .map(|c| u[c].rho * mesh.cell_volume(c))
        .sum()
}

/// Drive the app to `t_final`, clamping the final step so the reported time is
/// exact. Returns the number of full RK3 steps taken.
pub fn advance_to(app: &mut App, t_final: f64, mut on_step: impl FnMut(&mut App, u64)) -> u64 {
    let mut last_dt = 0.0f64;
    loop {
        let (t, step) = {
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            (ss.time, ss.step)
        };
        if t >= t_final * (1.0 - 1e-12) {
            return step;
        }
        let remaining = t_final - t;
        with_resource_mut::<SolverConfig, _>(app, |c| {
            c.fixed_dt = (last_dt > 0.0 && remaining <= last_dt).then_some(remaining);
        });
        for _ in 0..3 {
            app.run();
        }
        last_dt = app.get_resource_ref::<SolverState>().unwrap().dt;
        on_step(app, step + 1);
    }
}

/// What every run reports.
pub struct RunResult {
    pub steps: u64,
    pub time: f64,
    pub wall_s: f64,
    pub n_cells: usize,
    pub n_cells_equiv_uniform: usize,
    pub mass_initial: f64,
    pub mass_final: f64,
    pub mass_outflow: f64,
    /// |M(T) - M(0) + outflow| / M(0): the discrete conservation residual.
    pub mass_residual: f64,
    /// Worst relative mass change caused by a regrid transfer (AMR only).
    pub regrid_mass_residual: f64,
    pub n_regrids: u64,
    pub rho: Vec<f64>,
    pub rhov: Vec<f64>,
    pub level: Vec<f64>,
    pub sample_nx: usize,
    pub sample_ny: usize,
}

// ─── Uniform-grid run ────────────────────────────────────────────────────────

fn run_uniform(o: &Options) -> RunResult {
    let eos = gas();
    let nx = (DOMAIN_X * o.n as f64).round() as usize;
    let ny = o.n;
    let h = 1.0 / o.n as f64;
    // One cell thick in z with slip walls, so the flow is exactly 2-D. The slab
    // is deliberately *thick* (unit depth): dz only enters the CFL sum, and a
    // thin slab would shrink dt for no physical reason.
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [DOMAIN_X, DOMAIN_Y, 1.0],
        // Uniform in all three directions: this gate's whole point is a
        // resolution ladder of EQUAL spacing, so a stretched axis would change
        // what G1/G2 measure. `x_edges` arrived on `main` after this benchmark
        // was written (cfd-efvm-x-edges-downstream-patch); `None` is the
        // uniform case and preserves every committed number.
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg });
    app.add_plugins(CfdStatePlugin::new(move |x| dmr::initial_state(&eos, x)));
    app.add_plugins(IdealGasPlugin);
    app.add_resource(eos);
    app.add_resource(EosResource(std::sync::Arc::new(eos)));
    app.add_plugins(DmrBoundaryPlugin::<UniformMesh>(std::marker::PhantomData));
    app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(o.limiter));
    app.add_plugins(IntegratorPlugin::rk3());
    app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: o.cfl,
        fixed_dt: None,
        viscous: false,
    }));
    app.prepare();

    let mass_initial = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        total_mass(&*mesh, &state.u)
    };

    let t0 = Instant::now();
    let steps = advance_to(&mut app, o.t_final, |app, step| {
        if step % 200 == 0 {
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            println!("  step {step:6}  t = {:.6}  dt = {:.3e}", ss.time, ss.dt);
        }
    });
    let wall_s = t0.elapsed().as_secs_f64();

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let mass_final = total_mass(&*mesh, &state.u);
    let mass_outflow = app.get_resource_ref::<dmr::MassBudget>().unwrap().outflow;
    let time = app.get_resource_ref::<SolverState>().unwrap().time;

    // Cell geometry in local-cell order, for the sampler.
    let mut cells: Vec<CellBox> = Vec::with_capacity(nx * ny);
    let mut rho_cell = Vec::with_capacity(nx * ny);
    let mut rhov_cell = Vec::with_capacity(nx * ny);
    for i in 0..nx {
        for j in 0..ny {
            let c = mesh.idx(i, j, 0);
            cells.push((mesh.cell_centroid(c), [h, h, 1.0]));
            rho_cell.push(state.u[c].rho);
            rhov_cell.push(state.u[c].rho_v);
        }
    }
    let level = vec![0.0; cells.len()];
    let (rho, rhov, lvl, snx, sny) = sample_all(o, &cells, &rho_cell, &rhov_cell, &level, 1.0);

    RunResult {
        steps,
        time,
        wall_s,
        n_cells: nx * ny,
        n_cells_equiv_uniform: nx * ny,
        mass_initial,
        mass_final,
        mass_outflow,
        mass_residual: (mass_final - mass_initial + mass_outflow).abs() / mass_initial,
        regrid_mass_residual: 0.0,
        n_regrids: 0,
        rho,
        rhov,
        level: lvl,
        sample_nx: snx,
        sample_ny: sny,
    }
}

/// Sample the three output fields onto the picture grid.
pub fn sample_all(
    o: &Options,
    cells: &[CellBox],
    rho: &[f64],
    rhov: &[f64],
    level: &[f64],
    z_extent: f64,
) -> (Vec<f64>, Vec<f64>, Vec<f64>, usize, usize) {
    let nf = o.finest_n();
    let dims = [
        (DOMAIN_X * nf as f64).round() as usize,
        (DOMAIN_Y * nf as f64).round() as usize,
        ((z_extent * nf as f64).round() as usize).max(1),
    ];
    let slots = SlotMap::build(cells, [0.0, 0.0, 0.0], [DOMAIN_X, DOMAIN_Y, z_extent], dims);
    let snx = (VIEW_X * o.sample as f64).round() as usize;
    let sny = (DOMAIN_Y * o.sample as f64).round() as usize;
    let zc = 0.5 * z_extent;
    let f = |v: &[f64]| sample_to_grid(&slots, v, snx, sny, 0.0, VIEW_X, 0.0, DOMAIN_Y, zc);
    (f(rho), f(rhov), f(level), snx, sny)
}

// ─── Output ──────────────────────────────────────────────────────────────────

fn write_outputs(o: &Options, r: &RunResult) -> std::io::Result<()> {
    std::fs::create_dir_all(&o.out)?;
    write_npy(&o.out.join("rho.npy"), &r.rho, r.sample_nx, r.sample_ny)?;
    write_npy(&o.out.join("rhov.npy"), &r.rhov, r.sample_nx, r.sample_ny)?;
    write_npy(&o.out.join("level.npy"), &r.level, r.sample_nx, r.sample_ny)?;
    // `MAC_RUN_HOST` is set by the Mac offload wrapper; `HOSTNAME` is often not
    // exported by a batch shell, so fall back to /etc/hostname before giving up.
    let host = std::env::var("MAC_RUN_HOST")
        .or_else(|_| std::env::var("HOSTNAME"))
        .or_else(|_| {
            std::fs::read_to_string("/etc/hostname").map(|h| h.trim().to_owned())
        })
        .unwrap_or_else(|_| "unknown".into());
    let json = format!(
        "{{\n  \"mode\": \"{}\",\n  \"n_base\": {},\n  \"levels\": {},\n  \"finest_n\": {},\n  \
         \"finest_h\": {:.12e},\n  \"cfl\": {},\n  \"limiter\": \"{:?}\",\n  \"t_final\": {:.12e},\n  \
         \"time\": {:.12e},\n  \"steps\": {},\n  \"wall_s\": {:.3},\n  \"host\": \"{}\",\n  \
         \"arch\": \"{}\",\n  \"n_cells\": {},\n  \"n_cells_equiv_uniform\": {},\n  \
         \"mass_initial\": {:.17e},\n  \"mass_final\": {:.17e},\n  \"mass_outflow\": {:.17e},\n  \
         \"mass_residual\": {:.6e},\n  \"regrid_mass_residual\": {:.6e},\n  \"n_regrids\": {},\n  \
         \"sample_nx\": {},\n  \"sample_ny\": {},\n  \"view_x\": {},\n  \"domain_y\": {}\n}}\n",
        o.mode,
        o.n,
        if o.mode == "amr" { o.levels } else { 0 },
        o.finest_n(),
        o.finest_h(),
        o.cfl,
        o.limiter,
        o.t_final,
        r.time,
        r.steps,
        r.wall_s,
        host,
        std::env::consts::ARCH,
        r.n_cells,
        r.n_cells_equiv_uniform,
        r.mass_initial,
        r.mass_final,
        r.mass_outflow,
        r.mass_residual,
        r.regrid_mass_residual,
        r.n_regrids,
        r.sample_nx,
        r.sample_ny,
        VIEW_X,
        DOMAIN_Y,
    );
    std::fs::write(o.out.join("summary.json"), json)
}

// ─── Entry point ─────────────────────────────────────────────────────────────

fn main() {
    let o = parse_args();
    println!(
        "double Mach reflection — mode={} base N={} levels={} finest h={:.6} cfl={} t_final={}",
        o.mode,
        o.n,
        o.levels,
        o.finest_h(),
        o.cfl,
        o.t_final
    );

    let r = match o.mode.as_str() {
        "uniform" => run_uniform(&o),
        "amr" => run_amr(&o),
        other => panic!("unknown --mode {other} (expected 'uniform' or 'amr')"),
    };

    println!(
        "done: {} steps, t = {:.8}, {:.1} s wall, {} cells ({} uniform-equivalent)",
        r.steps, r.time, r.wall_s, r.n_cells, r.n_cells_equiv_uniform
    );
    println!(
        "mass: M0 = {:.12e}, M(T) = {:.12e}, boundary outflow = {:.12e}, residual = {:.3e}",
        r.mass_initial, r.mass_final, r.mass_outflow, r.mass_residual
    );
    if r.n_regrids > 0 {
        println!(
            "regrid: {} adaptations, worst transfer mass residual = {:.3e}",
            r.n_regrids, r.regrid_mass_residual
        );
    }
    write_outputs(&o, &r).expect("write outputs");
    println!("wrote {}", o.out.display());
}

#[cfg(feature = "mpi_backend")]
fn run_amr(o: &Options) -> RunResult {
    amr::run(o)
}

#[cfg(not(feature = "mpi_backend"))]
fn run_amr(_o: &Options) -> RunResult {
    eprintln!(
        "--mode amr needs the p4est-backed forest mesh:\n  \
         cargo run --release -p dev_field_efvm --features mpi_backend \\\n    \
         --bin double_mach_reflection -- --mode amr ...\n(p4est is not installed on the Macs; \
         run the AMR cases on elizabeth-hpc.)"
    );
    std::process::exit(2);
}
