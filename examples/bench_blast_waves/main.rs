//! VALIDATION: Woodward & Colella (1984) two interacting blast waves.
//!
//! Evidence tier: cross-code + published-simulation. The problem statement, the
//! wall treatment and the output times are read out of Woodward, P. and Colella,
//! P., "The numerical simulation of two-dimensional fluid flow with strong
//! shocks", J. Comput. Phys. 54 (1984) 115-173, DOI 10.1016/0021-9991(84)90142-6
//! (Section IVa, pp. 124-129; Section VIa and Table I, pp. 142-146), not out of
//! the fleet's benchmarks.csv. The structural comparison is that paper's own
//! Fig. 2h (digitized by `reference/digitize_fig2h.py`) and its Table I.
//!
//! Two modes:
//!
//!   blast_waves <config.toml> --case <scheme>:<N> [--out-dir DIR]
//!       Runs one case and writes DIR/<scheme>_N<N>.csv (x,rho,u,p per cell) and
//!       DIR/<scheme>_N<N>.toml (run metadata + the positivity record).
//!
//!   blast_waves <config.toml> --gate [--out-dir DIR]
//!       Reads every case already in DIR, applies every band declared in the
//!       config, prints the tables, and exits non-zero if anything fails.
//!
//! The cases are independent, which is the point: `sweep.py` launches them
//! concurrently across both Mac minis and then runs `--gate` once.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use cfd_diag::{detect_features, ScaleJumpRule};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_output::bench::{host_name, write_atomic, RunGuard, StopReason};
use cfd_output::status;
use cfd_output::{
    capture_movie_frame, finish_movie, MovieConfig, MovieField, MovieMeta, MovieWriterPlugin,
};
use cfd_output::{SnapshotLog, SnapshotPlugin};
use cfd_riemann::{Hllc, Rusanov};
use cfd_solver::{
    substeps_per_step, time_target_reached, CfdStatePlugin, FastFluxPlugin, IdealGasPlugin,
    IntegratorPlugin, MusclPlugin, PositivityTripwire, PositivityTripwirePlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState, TimeTarget, TimeTargetPlugin, Violation,
};
use cfd_state::{CfdState, PrimVar};
use test_cfd::prelude::*;
use toml::Value;

// ─── Scheme ─────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Scheme {
    Hllc1,
    MusclRk3,
    Rusanov1,
}

impl Scheme {
    fn parse(s: &str) -> Option<Self> {
        match s {
            "hllc1" => Some(Scheme::Hllc1),
            "muscl_rk3" => Some(Scheme::MusclRk3),
            "rusanov1" => Some(Scheme::Rusanov1),
            _ => None,
        }
    }
    fn key(self) -> &'static str {
        match self {
            Scheme::Hllc1 => "hllc1",
            Scheme::MusclRk3 => "muscl_rk3",
            Scheme::Rusanov1 => "rusanov1",
        }
    }
    fn substeps(self) -> usize {
        match self {
            Scheme::MusclRk3 => 3,
            _ => 1,
        }
    }
    fn is_first_order(self) -> bool {
        self != Scheme::MusclRk3
    }
    /// Human-readable name, for a movie plate.
    fn label(self) -> &'static str {
        match self {
            Scheme::Hllc1 => "HLLC, 1st order",
            Scheme::MusclRk3 => "MUSCL-minmod HLLC + SSP-RK3",
            Scheme::Rusanov1 => "Rusanov, 1st order",
        }
    }
}

// ─── Config ─────────────────────────────────────────────────────────────────

/// Everything the case and the gate read out of `config.toml`. Parsed strictly:
/// a missing key is a hard error, so a typo can never silently drop a band.
struct Config {
    root: Value,
}

impl Config {
    fn load(path: &Path) -> Self {
        let text = std::fs::read_to_string(path)
            .unwrap_or_else(|e| panic!("cannot read config {}: {e}", path.display()));
        Config {
            root: text
                .parse::<Value>()
                .expect("config.toml is not valid TOML"),
        }
    }
    fn at(&self, dotted: &str) -> &Value {
        let mut v = &self.root;
        for part in dotted.split('.') {
            v = v
                .get(part)
                .unwrap_or_else(|| panic!("config key `{dotted}` is missing (at `{part}`)"));
        }
        v
    }
    fn f(&self, dotted: &str) -> f64 {
        self.at(dotted)
            .as_float()
            .or_else(|| self.at(dotted).as_integer().map(|i| i as f64))
            .unwrap_or_else(|| panic!("config key `{dotted}` is not a number"))
    }
    fn i(&self, dotted: &str) -> usize {
        self.at(dotted)
            .as_integer()
            .unwrap_or_else(|| panic!("`{dotted}` is not an integer")) as usize
    }
    fn b(&self, dotted: &str) -> bool {
        self.at(dotted)
            .as_bool()
            .unwrap_or_else(|| panic!("`{dotted}` is not a bool"))
    }
    fn s(&self, dotted: &str) -> String {
        self.at(dotted)
            .as_str()
            .unwrap_or_else(|| panic!("`{dotted}` is not a string"))
            .to_owned()
    }
    fn ints(&self, dotted: &str) -> Vec<usize> {
        self.at(dotted)
            .as_array()
            .unwrap_or_else(|| panic!("`{dotted}` is not an array"))
            .iter()
            .map(|v| v.as_integer().expect("array element is not an integer") as usize)
            .collect()
    }
    fn floats(&self, dotted: &str) -> Vec<f64> {
        self.at(dotted)
            .as_array()
            .unwrap_or_else(|| panic!("`{dotted}` is not an array"))
            .iter()
            .map(|v| {
                v.as_float()
                    .or_else(|| v.as_integer().map(|i| i as f64))
                    .expect("array element is not a number")
            })
            .collect()
    }
    fn strs(&self, dotted: &str) -> Vec<String> {
        self.at(dotted)
            .as_array()
            .unwrap_or_else(|| panic!("`{dotted}` is not an array"))
            .iter()
            .map(|v| {
                v.as_str()
                    .expect("array element is not a string")
                    .to_owned()
            })
            .collect()
    }
}

// ─── One case ───────────────────────────────────────────────────────────────

// The `Violation` record, the first-violation rule and the per-step scan all
// live in `cfd_solver::positivity` now: this benchmark is where they were
// written, and every other case in the repo still checks `rho > 0` once at the
// end, on a state that has already overwritten the one that broke.

struct CaseResult {
    x: Vec<f64>,
    rho: Vec<f64>,
    u: Vec<f64>,
    p: Vec<f64>,
    steps: u64,
    t_final: f64,
    min_rho: f64,
    min_p: f64,
    violation: Option<Violation>,
    wall_s: f64,
    /// Why the time loop stopped. Recorded so a case that ran out of wall clock
    /// is *visibly* short instead of being scored as if it had finished.
    stop_reason: StopReason,
    /// Worst |t_actual - t_requested| over the snapshots, as measured rather than
    /// assumed.
    snapshot_landing_err: f64,
    /// Density snapshots at the paper's other published output times.
    snapshots: Vec<(f64, Vec<f64>)>,
}

/// Optional movie recording: where to put the `.cfdmovie` and how much
/// **simulation** time between frames.
///
/// Physical time, not steps, because this case's `dt` is CFL-limited and the
/// blast collision drops it by more than an order of magnitude; a per-step
/// cadence would spend most of the movie on the quiet early phase and flash
/// through the collision. `t_reference = 0.038` with `--movie-dt 2e-4` is ~190
/// frames spread evenly over the physics.
#[derive(Clone, Debug)]
struct MovieOpts {
    path: PathBuf,
    dt: f64,
}

// `!(x > 0.0)` below is deliberate and must not be rewritten as `x <= 0.0`:
// every comparison against NaN is false, so the negated form is what makes a NaN
// density or pressure count as a positivity violation. clippy's suggested
// `partial_cmp` rewrite would be equivalent but far less readable in a tripwire.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
fn run_case(cfg: &Config, scheme: Scheme, n: usize, movie: Option<&MovieOpts>) -> CaseResult {
    let gamma = cfg.f("problem.gamma");
    let r_gas = cfg.f("problem.r_gas");
    let gas = IdealGas { gamma, r_gas };
    let rho0 = cfg.f("problem.rho_initial");
    let u0 = cfg.f("problem.velocity_initial");
    let (pl, pm, pr) = (
        cfg.f("problem.pressure_left"),
        cfg.f("problem.pressure_middle"),
        cfg.f("problem.pressure_right"),
    );
    let (xl, xr) = (
        cfg.f("problem.x_split_left"),
        cfg.f("problem.x_split_right"),
    );
    let (lo, hi) = (cfg.f("problem.domain_lo"), cfg.f("problem.domain_hi"));
    let t_ref = cfg.f("problem.t_reference");
    let cfl = cfg.f("run.cfl");
    assert!(cfg.b("run.land_exactly_on_t_reference"));

    // The three constant states. T is a pure diagnostic here (r_gas = 1).
    let state_of =
        move |p: f64| gas.prim_to_cons(&PrimVar::new(rho0, u0, 0.0, 0.0, p, p / (rho0 * r_gas)));
    let (s_l, s_m, s_r) = (state_of(pl), state_of(pm), state_of(pr));
    let init = move |x: Vec3| {
        if x[0] < xl {
            s_l
        } else if x[0] <= xr {
            s_m
        } else {
            s_r
        }
    };

    let dx = (hi - lo) / n as f64;
    // A 1-D tube one cell thick. Transverse extent = dx so the cells are cubic;
    // nothing crosses the transverse faces (the state is y/z-uniform and the
    // transverse boundaries are slip walls), so the transverse direction only
    // has to be geometrically sane.
    let mesh_cfg = UniformMeshConfig {
        nx: n,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [lo, 0.0, 0.0],
        bounds_hi: [hi, dx, dx],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    // Reflecting walls at x = 0 and x = 1 — the paper's boundary condition.
    let bcs = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(bcs));
    match scheme {
        Scheme::Hllc1 => {
            app.add_plugins(FastFluxPlugin::new(Hllc))
                .add_plugins(IntegratorPlugin::euler());
        }
        Scheme::Rusanov1 => {
            app.add_plugins(FastFluxPlugin::new(Rusanov))
                .add_plugins(IntegratorPlugin::euler());
        }
        Scheme::MusclRk3 => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
                .add_plugins(IntegratorPlugin::rk3());
        }
    }
    app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl,
        fixed_dt: None,
        viscous: false,
    }))
    // The exact-time landing and the snapshot bookkeeping this file used to
    // open-code are now `cfd_solver::TimeTarget` + `cfd_output::SnapshotPlugin`.
    // The arithmetic is unchanged: the loop below still computes the 1-D CFL dt
    // and injects it as `fixed_dt`, and the clamp still takes
    // `min(dt, next_target - t)` — only now one copy of that rule serves every
    // transient case in the repository instead of one copy per case.
    .add_plugins(TimeTargetPlugin::new(t_ref).with_snapshots(cfg.floats("problem.t_snapshots")))
    .add_plugins(SnapshotPlugin::<UniformMesh>::density());
    // gamma = 1.4 with r_gas = 1: replace the default air EOS (r_gas = 287.058),
    // which would leave the same dynamics but a nonsensical temperature.
    app.add_resource(gas);
    app.add_resource(EosResource(Arc::new(gas)));
    // The positivity tripwire, as a plugin: scans every cell after every
    // completed step and keeps the FIRST offending state. Opt-in, and this is
    // the case that opts in — the whole point of the gate is that a violation is
    // reported with the state that caused it rather than clipped away.
    app.add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());
    // The movie, if asked for. Read-only with respect to `CfdState`: this
    // benchmark's own `--movie-gate` mode proves it by running the same case
    // twice and diffing the committed CSV byte for byte.
    if let Some(mv) = movie {
        app.add_plugins(MovieWriterPlugin::<UniformMesh>::new(
            MovieConfig::new(&mv.path)
                .every_dt(mv.dt)
                .with_fields(vec![
                    MovieField::Density,
                    MovieField::Pressure,
                    MovieField::Speed,
                    MovieField::Schlieren,
                ])
                .with_meta(
                    MovieMeta::new(format!(
                        "Woodward-Colella blast waves — {}, N = {n}",
                        scheme.label()
                    ))
                    .with("bench", "bench_blast_waves")
                    .with("reference", "Woodward & Colella, JCP 54 (1984) 115-173")
                    .with("scheme", scheme.key())
                    .with("cells", format!("{n}"))
                    .with("cfl", format!("{cfl}"))
                    .with("t_reference", format!("{t_ref}")),
                ),
        ));
    }
    app.prepare();
    // Frame 0 is the three-constant-state initial condition. No `Output` pass
    // ever sees step 0, so it has to be asked for explicitly.
    if movie.is_some() {
        capture_movie_frame::<UniformMesh>(&app);
    }

    // Substeps per completed step now come from the registered integrator, so the
    // driver cannot disagree with it. (`Scheme::substeps` is kept for the gate's
    // reporting.)
    let n_sub = substeps_per_step(&app);
    assert_eq!(
        n_sub,
        scheme.substeps(),
        "integrator substeps disagree with the scheme"
    );

    // Hard wall-clock cap, checked BEFORE every step, carrying the StopReason the
    // case will record. A case that spends its budget now ends with a record that
    // says so, instead of being killed with no record at all.
    let mut guard = RunGuard::new(cfg.f("run.wall_cap_seconds"));

    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if time_target_reached(&app) {
            break;
        }
        if !guard.should_continue() {
            break;
        }
        // 1-D CFL from the current state. Deliberately NOT the solver's own
        // `cfl_system`: this tube is one cell thick and the structured CFL sums
        // (|u|+a)/dx over all three axes, which with dy = dz = dx and a quiescent
        // transverse state would cut dt by ~3x and move every number here. The
        // *clamp* onto the next target time is TimeTarget's job now; this block
        // only produces the unclamped CFL dt.
        let dt_cfl = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let [ni, _, _] = mesh.dims();
            let mut lambda: f64 = 0.0;
            for i in 0..ni {
                let uc = &state.u[mesh.idx(i, 0, 0)];
                if uc.rho <= 0.0 {
                    continue;
                }
                let a = gas.sound_speed(uc);
                lambda = lambda.max((uc.velocity()[0].abs() + a) / dx);
            }
            if lambda > 0.0 {
                cfl / lambda
            } else {
                t_ref - t
            }
        };
        app.add_resource(SolverConfig {
            cfl,
            fixed_dt: Some(dt_cfl),
            viscous: false,
        });
        for _ in 0..n_sub {
            app.run();
        }
        guard.completed_step();

        // Both halves of what this loop used to do by hand are plugins now: the
        // positivity scan ran inside the schedule's `Output` phase on exactly the
        // state this iteration produced, and `SnapshotPlugin` captured the
        // paper's intermediate density profiles as the clamped steps landed on
        // the requested times.
        if app
            .get_resource_ref::<PositivityTripwire>()
            .unwrap()
            .0
            .tripped()
        {
            guard.stop_with(StopReason::Positivity);
            break; // Keep the first bad state; do not evolve past it.
        }
    }
    let wall_s = guard.elapsed_s();
    let stop_reason = guard.stop_reason();
    // The run lands exactly on `t_reference`, which is not in general a
    // multiple of the movie cadence, so the final state is captured by hand.
    // A step already recorded is never recorded twice.
    if movie.is_some() {
        capture_movie_frame::<UniformMesh>(&app);
        finish_movie(&app, "  ");
    }

    let (min_rho, min_p, violation) = {
        let tw = app.get_resource_ref::<PositivityTripwire>().unwrap();
        (tw.0.min_rho(), tw.0.min_p(), tw.0.violation().copied())
    };

    // Snapshots were taken by `SnapshotPlugin` as the clamped steps landed on the
    // requested times. Read the landing error out rather than trusting it.
    let (snapshots, snapshot_landing_err) = {
        let log = app.get_resource_ref::<SnapshotLog>().expect("SnapshotLog");
        (
            log.taken
                .iter()
                .map(|snap| (snap.t_requested, snap.values.clone()))
                .collect::<Vec<_>>(),
            log.worst_landing_error(),
        )
    };
    if stop_reason == StopReason::ReachedTOut {
        let tol = TimeTarget::default_tol(t_ref);
        assert!(
            snapshot_landing_err <= tol,
            "a snapshot missed its requested time by {snapshot_landing_err:.3e} > {tol:.3e}"
        );
    }
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let ss = app.get_resource_ref::<SolverState>().unwrap();
    let [ni, _, _] = mesh.dims();
    let (mut x, mut rho, mut u, mut p) = (vec![], vec![], vec![], vec![]);
    for i in 0..ni {
        let c = mesh.idx(i, 0, 0);
        let uc = &state.u[c];
        x.push(mesh.cell_centroid(c)[0]);
        rho.push(uc.rho);
        u.push(if uc.rho != 0.0 {
            uc.rho_u / uc.rho
        } else {
            f64::NAN
        });
        p.push(gas.pressure(uc));
    }
    CaseResult {
        x,
        rho,
        u,
        p,
        steps: ss.step,
        t_final: ss.time,
        min_rho,
        min_p,
        violation,
        wall_s,
        stop_reason,
        snapshot_landing_err,
        snapshots,
    }
}

/// Write the case record. Every file goes out through
/// [`cfd_output::bench::write_atomic`] (temp name, then rename), so the gate —
/// or a concurrent `sweep.py` — can never read a half-written case, even if this
/// process is killed mid-write. The old code wrote the CSV in place, which on a
/// kill left a truncated file the gate would happily parse as a short grid.
fn write_case(dir: &Path, scheme: Scheme, n: usize, r: &CaseResult) {
    let stem = format!("{}_N{}", scheme.key(), n);
    let mut csv = String::from("x,rho,u,p\n");
    for i in 0..r.x.len() {
        let _ = writeln!(
            csv,
            "{:.10e},{:.10e},{:.10e},{:.10e}",
            r.x[i], r.rho[i], r.u[i], r.p[i]
        );
    }
    write_atomic(dir, &format!("{stem}.csv"), &csv).expect("cannot write case csv");

    let mut meta = String::new();
    let _ = writeln!(meta, "scheme = \"{}\"", scheme.key());
    let _ = writeln!(meta, "n = {n}");
    let _ = writeln!(meta, "steps = {}", r.steps);
    let _ = writeln!(meta, "t_final = {:.17e}", r.t_final);
    let _ = writeln!(meta, "min_rho = {:.10e}", r.min_rho);
    let _ = writeln!(meta, "min_p = {:.10e}", r.min_p);
    let _ = writeln!(meta, "wall_seconds = {:.3}", r.wall_s);
    let _ = writeln!(meta, "stop_reason = \"{}\"", r.stop_reason.key());
    let _ = writeln!(
        meta,
        "snapshot_landing_err = {:.3e}",
        r.snapshot_landing_err
    );
    match &r.violation {
        None => {
            let _ = writeln!(meta, "positivity_violation = false");
        }
        Some(v) => {
            let _ = writeln!(meta, "positivity_violation = true");
            let _ = writeln!(meta, "[violation]");
            let _ = writeln!(meta, "step = {}", v.step);
            let _ = writeln!(meta, "time = {:.17e}", v.time);
            let _ = writeln!(meta, "cell_i = {}", v.ijk[0]);
            let _ = writeln!(meta, "x = {:.10e}", v.x[0]);
            let _ = writeln!(meta, "rho = {:.10e}", v.rho);
            let _ = writeln!(meta, "p = {:.10e}", v.p);
            let _ = writeln!(meta, "u = {:.10e}", v.vel[0]);
        }
    }
    write_atomic(dir, &format!("{stem}.toml"), &meta).expect("cannot write case meta");

    if !r.snapshots.is_empty() {
        let mut snap = String::from("t,x,rho\n");
        for (t, rho) in &r.snapshots {
            for (i, v) in rho.iter().enumerate() {
                let _ = writeln!(snap, "{:.6},{:.10e},{:.10e}", t, r.x[i], v);
            }
        }
        write_atomic(dir, &format!("{stem}_snapshots.csv"), &snap).expect("cannot write snapshots");
    }
}

// ─── Gate ───────────────────────────────────────────────────────────────────

struct Loaded {
    x: Vec<f64>,
    rho: Vec<f64>,
    meta: Value,
}

fn load_case(dir: &Path, scheme: &str, n: usize) -> Option<Loaded> {
    let stem = format!("{scheme}_N{n}");
    let csv = std::fs::read_to_string(dir.join(format!("{stem}.csv"))).ok()?;
    let meta = std::fs::read_to_string(dir.join(format!("{stem}.toml"))).ok()?;
    let (mut x, mut rho) = (vec![], vec![]);
    for line in csv.lines().skip(1) {
        let mut it = line.split(',');
        let (a, b) = (it.next()?, it.next()?);
        x.push(a.parse().ok()?);
        rho.push(b.parse().ok()?);
    }
    Some(Loaded {
        x,
        rho,
        meta: meta.parse().ok()?,
    })
}

/// Conservative block average of a fine uniform field onto a coarse uniform grid
/// (`fine.len()` must be an exact multiple of `n_coarse`). This is W&C's
/// "appropriate average over values from the special 3096-zone run".
fn block_average(fine: &[f64], n_coarse: usize) -> Vec<f64> {
    assert_eq!(
        fine.len() % n_coarse,
        0,
        "reference grid is not a multiple of the coarse grid"
    );
    let k = fine.len() / n_coarse;
    (0..n_coarse)
        .map(|i| fine[i * k..(i + 1) * k].iter().sum::<f64>() / k as f64)
        .collect()
}

/// W&C's fractional error, eps = (1/N) sum_i |rho_i - rho_i^ref|.
fn frac_error(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(p, q)| (p - q).abs()).sum::<f64>() / a.len() as f64
}

/// Least-squares slope of -log(eps) against log(N).
fn fitted_order(ns: &[usize], errs: &[f64]) -> f64 {
    let xs: Vec<f64> = ns.iter().map(|n| (*n as f64).ln()).collect();
    let ys: Vec<f64> = errs.iter().map(|e| e.ln()).collect();
    let m = xs.len() as f64;
    let (sx, sy) = (xs.iter().sum::<f64>(), ys.iter().sum::<f64>());
    let sxy: f64 = xs.iter().zip(&ys).map(|(a, b)| a * b).sum();
    let sxx: f64 = xs.iter().map(|a| a * a).sum();
    -(m * sxy - sx * sy) / (m * sxx - sx * sx)
}

struct Gate {
    failures: Vec<String>,
    report: String,
}

impl Gate {
    fn new() -> Self {
        Gate {
            failures: vec![],
            report: String::new(),
        }
    }
    fn check(&mut self, ok: bool, msg: String) {
        let _ = writeln!(
            self.report,
            "  [{}] {}",
            if ok { "PASS" } else { "FAIL" },
            msg
        );
        if !ok {
            self.failures.push(msg);
        }
    }
    fn note(&mut self, msg: String) {
        let _ = writeln!(self.report, "  [ -- ] {msg}");
    }
}

fn gate(cfg: &Config, cfg_dir: &Path, dir: &Path) -> i32 {
    let schemes: Vec<Scheme> = cfg
        .strs("matrix.schemes")
        .iter()
        .map(|s| Scheme::parse(s).expect("unknown scheme"))
        .collect();
    let ladder = cfg.ints("matrix.ladder");
    let n_ref = cfg.i("matrix.n_reference");
    let ref_scheme = cfg.s("matrix.reference_scheme");
    let ref_ladder = cfg.ints("matrix.reference_ladder");
    let (w_phys, j_min, s_min) = (
        cfg.f("detection.w_phys"),
        cfg.f("detection.j_min"),
        cfg.f("detection.s_min"),
    );

    let mut g = Gate::new();
    println!(
        "=== Woodward & Colella (1984) interacting blast waves — t = {} ===",
        cfg.f("problem.t_reference")
    );
    println!("reference: J. Comput. Phys. 54 (1984) 115-173, Sec. IVa/VIa, Fig. 2h + Table I\n");

    // --- load everything -----------------------------------------------------
    let mut cases: BTreeMap<(String, usize), Loaded> = BTreeMap::new();
    let mut missing = vec![];
    for s in &schemes {
        for n in &ladder {
            match load_case(dir, s.key(), *n) {
                Some(l) => {
                    cases.insert((s.key().to_owned(), *n), l);
                }
                None => missing.push(format!("{}:{}", s.key(), n)),
            }
        }
    }
    for n in ref_ladder.iter().chain(std::iter::once(&n_ref)) {
        if cases.contains_key(&(ref_scheme.clone(), *n)) {
            continue;
        }
        match load_case(dir, &ref_scheme, *n) {
            Some(l) => {
                cases.insert((ref_scheme.clone(), *n), l);
            }
            None => missing.push(format!("{ref_scheme}:{n}")),
        }
    }
    if !missing.is_empty() {
        eprintln!(
            "GATE CANNOT RUN: missing case output for {}",
            missing.join(", ")
        );
        eprintln!(
            "(run `sweep.py`, or `--case <scheme>:<N>` for each, into {})",
            dir.display()
        );
        return 2;
    }

    // --- 0. positivity (a tripwire, checked first and never relaxed) ---------
    println!("--- Positivity (rho > 0 and p > 0 in every cell after every step) ---");
    for ((s, n), l) in &cases {
        let violated = l
            .meta
            .get("positivity_violation")
            .and_then(|v| v.as_bool())
            .unwrap_or(true);
        let detail = if violated {
            let v = l.meta.get("violation").expect("violation table missing");
            format!(
                "{s} N={n}: VIOLATION at step {} t={:.6e} cell {} x={:.6} rho={:.6e} p={:.6e} u={:.6e}",
                v.get("step").unwrap(),
                v.get("time").unwrap().as_float().unwrap(),
                v.get("cell_i").unwrap(),
                v.get("x").unwrap().as_float().unwrap(),
                v.get("rho").unwrap().as_float().unwrap(),
                v.get("p").unwrap().as_float().unwrap(),
                v.get("u").unwrap().as_float().unwrap(),
            )
        } else {
            format!(
                "{s} N={n}: min rho {:.6e}, min p {:.6e} over {} steps",
                l.meta.get("min_rho").unwrap().as_float().unwrap(),
                l.meta.get("min_p").unwrap().as_float().unwrap(),
                l.meta.get("steps").unwrap().as_integer().unwrap(),
            )
        };
        g.check(!violated, detail);
    }
    // Every case must also have reached the reference time.
    let t_ref = cfg.f("problem.t_reference");
    for ((s, n), l) in &cases {
        let t = l.meta.get("t_final").unwrap().as_float().unwrap();
        g.check(
            (t - t_ref).abs() < 1e-12,
            format!("{s} N={n}: landed on t = {t:.17e} (target {t_ref})"),
        );
    }
    // ...and must have reached it *on its own terms*. A case that spent its
    // wall-clock cap is WITHHELD, not scored: without this check a short case
    // would be silently averaged into the ladder, which is precisely the failure
    // the recorded `stop_reason` exists to make impossible.
    for ((s, n), l) in &cases {
        let key = l.meta.get("stop_reason").and_then(|v| v.as_str());
        let reason = key.and_then(StopReason::from_key);
        g.check(
            reason == Some(StopReason::ReachedTOut),
            match key {
                None => format!(
                    "{s} N={n}: case record has no stop_reason — it predates the \
                     wall-clock cap; delete it and re-run the case"
                ),
                Some(k) => format!("{s} N={n}: stop_reason = {k} (must be reached_t_out)"),
            },
        );
    }
    print!("{}", g.report);
    g.report.clear();

    // --- 1. reference convergence -------------------------------------------
    println!("\n--- Reference convergence ({ref_scheme} at N = {ref_ladder:?} -> {n_ref}) ---");
    let n_coarse = ladder[0];
    let fine = &cases[&(ref_scheme.clone(), n_ref)].rho;
    let ref_on_coarse = block_average(fine, n_coarse);
    let mut d: Vec<f64> = vec![];
    for n in &ref_ladder[..ref_ladder.len() - 1] {
        let e = frac_error(
            &block_average(&cases[&(ref_scheme.clone(), *n)].rho, n_coarse),
            &ref_on_coarse,
        );
        d.push(e);
        g.note(format!(
            "|rho_{n} - rho_{n_ref}| projected on N={n_coarse}: {e:.6e}"
        ));
    }
    let (d1, d2) = (d[0], d[1]);
    let frac = cfg.f("band.reference_convergence.require_d2_le_fraction_of_d1");
    g.check(
        d2 <= frac * d1,
        format!(
            "successive difference shrinks: d2/d1 = {:.4} <= {frac}",
            d2 / d1
        ),
    );

    // --- 2. L1 ladder --------------------------------------------------------
    println!("{}", g.report);
    g.report.clear();
    println!("--- L1 density error, eps = (1/N) sum |rho_i - rho_i^ref| ---");
    println!(
        "{:>12}  {:>6}  {:>12}  {:>12}  {:>8}",
        "scheme", "N", "eps", "W&C Table I", "ratio"
    );
    let mut errors: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    let table1 = Config::load(&cfg_dir.join("reference/wc1984_table1.toml"));
    let t1_zones = table1.ints("table1.zones");
    let t1_godunov = table1.floats("table1.godunov.error");
    let t1_muscl = table1.floats("table1.muscl.error");
    let published = |s: Scheme, n: usize| -> Option<f64> {
        let row = match s {
            Scheme::MusclRk3 => &t1_muscl,
            _ => &t1_godunov,
        };
        t1_zones.iter().position(|z| *z == n).map(|i| row[i])
    };
    for s in &schemes {
        let mut es = vec![];
        for n in &ladder {
            let e = frac_error(
                &cases[&(s.key().to_owned(), *n)].rho,
                &block_average(fine, *n),
            );
            es.push(e);
            match published(*s, *n) {
                Some(pv) => println!(
                    "{:>12}  {:>6}  {:>12.5e}  {:>12.4}  {:>8.3}",
                    s.key(),
                    n,
                    e,
                    pv,
                    e / pv
                ),
                None => println!(
                    "{:>12}  {:>6}  {:>12.5e}  {:>12}  {:>8}",
                    s.key(),
                    n,
                    e,
                    "-",
                    "-"
                ),
            }
        }
        errors.insert(s.key().to_owned(), es);
    }
    println!();
    let finest_ladder_error = errors
        .values()
        .map(|v| v[v.len() - 1])
        .fold(f64::INFINITY, f64::min);

    for s in &schemes {
        let es = &errors[s.key()];
        if cfg.b("band.l1_error.require_monotone_in_n") {
            let mono = es.windows(2).all(|w| w[1] < w[0]);
            g.check(
                mono,
                format!("{}: eps decreases monotonically with N ({es:.3?})", s.key()),
            );
        }
        let order = fitted_order(&ladder, es);
        let (omin, omax) = if s.is_first_order() {
            (
                cfg.f("band.l1_error.first_order_order_min"),
                cfg.f("band.l1_error.first_order_order_max"),
            )
        } else {
            (
                cfg.f("band.l1_error.muscl_order_min"),
                cfg.f("band.l1_error.muscl_order_max"),
            )
        };
        g.check(
            (omin..=omax).contains(&order),
            format!("{}: fitted order {order:.3} in [{omin}, {omax}]", s.key()),
        );
        // Cross-code band at the grids W&C also ran.
        let (rmin, rmax, who) = match s {
            Scheme::Hllc1 => (
                cfg.f("band.l1_error.hllc1_vs_godunov_min"),
                cfg.f("band.l1_error.hllc1_vs_godunov_max"),
                "Godunov",
            ),
            Scheme::MusclRk3 => (
                cfg.f("band.l1_error.muscl_vs_muscl_min"),
                cfg.f("band.l1_error.muscl_vs_muscl_max"),
                "MUSCL",
            ),
            // Rusanov has no published analogue; its band is the ordering check below.
            Scheme::Rusanov1 => (f64::NAN, f64::NAN, ""),
        };
        if !rmin.is_nan() {
            for (n, e) in ladder.iter().zip(es) {
                if let Some(pv) = published(*s, *n) {
                    let r = e / pv;
                    g.check(
                        (rmin..=rmax).contains(&r),
                        format!(
                            "{} N={n}: eps/eps_{who} = {r:.3} in [{rmin}, {rmax}]",
                            s.key()
                        ),
                    );
                }
            }
        }
    }
    if cfg.b("band.l1_error.require_rusanov_worse_than_hllc") {
        let (r, h) = (&errors["rusanov1"], &errors["hllc1"]);
        let ok = r.iter().zip(h).all(|(a, b)| a > b);
        g.check(
            ok,
            format!("flux sensitivity: Rusanov eps > HLLC eps at every N ({r:.4?} vs {h:.4?})"),
        );
    }
    // Richardson residual of the reference against the measured order of its scheme.
    let p_ref = fitted_order(&ladder, &errors[ref_scheme.as_str()]);
    let residual = d2 * 2f64.powf(-p_ref) / (1.0 - 2f64.powf(-p_ref));
    let rfrac = cfg.f("band.reference_convergence.residual_max_fraction_of_finest_ladder_error");
    g.check(
        residual <= rfrac * finest_ladder_error,
        format!(
            "reference residual {residual:.4e} (Richardson, p = {p_ref:.3}) <= {rfrac} x finest ladder error {finest_ladder_error:.4e}"
        ),
    );
    print!("{}", g.report);
    g.report.clear();

    // --- 3. wave positions + peak density ------------------------------------
    let pubfeat = Config::load(&cfg_dir.join("reference/wc1984_fig2h_features.toml"));
    let expected = cfg.strs("detection.expected_features");
    let signs = cfg.strs("detection.expected_signs");
    let gated = cfg.strs("detection.gated_features");
    let first_order_gated = cfg.strs("detection.first_order_gated_features");
    let full_structure = cfg.s("detection.full_structure_scheme");
    let gate_n = cfg.i("detection.gate_at");
    let tol = cfg.f("band.positions.tolerance");
    let pub_names: Vec<String> = pubfeat
        .at("feature")
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.get("name").unwrap().as_str().unwrap().to_owned())
        .collect();
    let pub_x: Vec<f64> = pubfeat
        .at("feature")
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.get("x").unwrap().as_float().unwrap())
        .collect();
    assert_eq!(
        pub_names, expected,
        "digitized feature names do not match the config's expectation"
    );

    println!("\n--- Discontinuity positions at t = {t_ref} (detection rule in [detection]) ---");
    println!("published (W&C Fig. 2h, digitized):");
    for (nme, xv) in pub_names.iter().zip(&pub_x) {
        println!("    {nme:<24} x = {xv:.4}");
    }
    for s in &schemes {
        for n in &ladder {
            let l = &cases[&(s.key().to_owned(), *n)];
            let f = detect_features(&l.x, &l.rho, &ScaleJumpRule::new(w_phys, j_min, s_min));
            let pos: Vec<String> = f
                .iter()
                .map(|q| format!("{:.4}({:.2}->{:.2})", q.x, q.left, q.right))
                .collect();
            println!(
                "  {:<12} N={:<5} {} features: [{}]",
                s.key(),
                n,
                f.len(),
                pos.join(", ")
            );
            if *n != gate_n {
                continue;
            }
            if s.key() == full_structure {
                // The second-order scheme must reproduce the whole published
                // structure: all five discontinuities, in order, right signs.
                let count_ok = f.len() == expected.len();
                g.check(
                    count_ok,
                    format!(
                        "{} N={n}: detected {} discontinuities (expected {})",
                        s.key(),
                        f.len(),
                        expected.len()
                    ),
                );
                if !count_ok {
                    continue;
                }
                let sign_ok = f.iter().zip(&signs).all(|(q, sg)| {
                    if sg == "+" {
                        q.jump > 0.0
                    } else {
                        q.jump < 0.0
                    }
                });
                g.check(
                    sign_ok,
                    format!("{} N={n}: jump signs match the published ordering", s.key()),
                );
                for (i, nme) in expected.iter().enumerate() {
                    if !gated.contains(nme) {
                        continue;
                    }
                    let err = (f[i].x - pub_x[i]).abs();
                    g.check(
                        err <= tol,
                        format!("{} N={n}: {nme} at x = {:.4} vs published {:.4} (|dx| = {err:.4} <= {tol})", s.key(), f[i].x, pub_x[i]),
                    );
                }
            } else {
                // First order: gate only the features the paper says survive at
                // first order — the shocks. Match each one to the nearest
                // detected feature of the same jump sign.
                for nme in &first_order_gated {
                    let i = expected
                        .iter()
                        .position(|e| e == nme)
                        .expect("unknown gated feature");
                    let want_pos = signs[i] == "+";
                    let best = f
                        .iter()
                        .filter(|q| (q.jump > 0.0) == want_pos)
                        .min_by(|a, b| {
                            (a.x - pub_x[i])
                                .abs()
                                .partial_cmp(&(b.x - pub_x[i]).abs())
                                .unwrap()
                        });
                    match best {
                        None => g.check(
                            false,
                            format!(
                                "{} N={n}: no {nme}-signed discontinuity found at all",
                                s.key()
                            ),
                        ),
                        Some(q) => {
                            let err = (q.x - pub_x[i]).abs();
                            g.check(
                                err <= tol,
                                format!("{} N={n}: {nme} at x = {:.4} vs published {:.4} (|dx| = {err:.4} <= {tol})", s.key(), q.x, pub_x[i]),
                            );
                        }
                    }
                }
                g.note(format!(
                    "{} N={n}: contacts reported, not gated (W&C p. 144: a first-order scheme smears them)",
                    s.key()
                ));
            }
        }
    }
    print!("{}", g.report);
    g.report.clear();

    println!("\n--- Peak density at t = {t_ref} ---");
    let pub_peak = pubfeat.f("peak.rho");
    let pub_peak_x = pubfeat.f("peak.x");
    println!("published: rho_max = {pub_peak:.4} at x = {pub_peak_x:.4} (spike plateau x in [{:.4}, {:.4}])", pubfeat.f("peak.x_plateau_lo"), pubfeat.f("peak.x_plateau_hi"));
    let overshoot = cfg.f("band.peak_density.max_overshoot_fraction");
    for s in &schemes {
        let mut peaks = vec![];
        for n in &ladder {
            let l = &cases[&(s.key().to_owned(), *n)];
            let (mut pk, mut pkx) = (f64::NEG_INFINITY, f64::NAN);
            for (xv, rv) in l.x.iter().zip(&l.rho) {
                if *rv > pk {
                    pk = *rv;
                    pkx = *xv;
                }
            }
            peaks.push((pk, pkx));
            println!(
                "  {:<12} N={:<5} rho_max = {:.4} at x = {:.4}  ({:.1}% of published)",
                s.key(),
                n,
                pk,
                pkx,
                100.0 * pk / pub_peak
            );
            g.check(
                pk <= pub_peak * (1.0 + overshoot),
                format!("{} N={n}: rho_max {pk:.4} <= {:.4} (no more than {:.0}% over the converged peak)", s.key(), pub_peak * (1.0 + overshoot), 100.0 * overshoot),
            );
        }
        if cfg.b("band.peak_density.require_finest_at_least_coarsest") {
            let ok = peaks[peaks.len() - 1].0 >= peaks[0].0;
            g.check(
                ok,
                format!(
                    "{}: finest-grid rho_max {:.3} >= coarsest-grid {:.3} (sequence {:?})",
                    s.key(),
                    peaks[peaks.len() - 1].0,
                    peaks[0].0,
                    peaks
                        .iter()
                        .map(|q| format!("{:.3}", q.0))
                        .collect::<Vec<_>>()
                ),
            );
        }
        let (pk, pkx) = peaks[peaks.len() - 1];
        let (xlo, xhi) = (
            cfg.f("band.peak_density.x_min"),
            cfg.f("band.peak_density.x_max"),
        );
        if s.key() == cfg.s("band.peak_density.x_band_scheme") {
            g.check(
                (xlo..=xhi).contains(&pkx),
                format!(
                    "{} N={}: peak location x = {pkx:.4} in [{xlo}, {xhi}]",
                    s.key(),
                    ladder[ladder.len() - 1]
                ),
            );
        } else {
            g.note(format!(
                "{} N={}: peak at x = {pkx:.4} (published spike [{xlo}, {xhi}]); location not gated at first order",
                s.key(),
                ladder[ladder.len() - 1]
            ));
        }
        if *s == Scheme::MusclRk3 {
            let (lo, hi) = (
                cfg.f("band.peak_density.muscl_rk3_finest_min"),
                cfg.f("band.peak_density.muscl_rk3_finest_max"),
            );
            g.check(
                (lo..=hi).contains(&pk),
                format!(
                    "{} N={}: rho_max = {pk:.4} in [{lo}, {hi}]",
                    s.key(),
                    ladder[ladder.len() - 1]
                ),
            );
        } else {
            g.note(format!(
                "{}: no absolute peak band for a first-order scheme — it captured {:.1}% of the converged peak at N = {}",
                s.key(),
                100.0 * pk / pub_peak,
                ladder[ladder.len() - 1]
            ));
        }
    }
    print!("{}", g.report);

    println!();
    if g.failures.is_empty() {
        println!("RESULT: PASS — every declared band held.");
        0
    } else {
        println!("RESULT: FAIL — {} band(s) violated:", g.failures.len());
        for f in &g.failures {
            println!("  - {f}");
        }
        1
    }
}

// ─── main ───────────────────────────────────────────────────────────────────

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut config_path: Option<PathBuf> = None;
    let mut case: Option<String> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut do_gate = false;
    let mut do_all = false;
    // `--movie-dt <dt>` turns the snapshot recorder on for `--case` runs.
    // `--movie <path>` overrides the default `<out-dir>/<stem>.cfdmovie`.
    let mut movie_dt: f64 = 0.0;
    let mut movie_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--case" => {
                i += 1;
                case = Some(args.get(i).expect("--case needs <scheme>:<N>").clone());
            }
            "--out-dir" => {
                i += 1;
                out_dir = Some(PathBuf::from(args.get(i).expect("--out-dir needs a path")));
            }
            "--movie-dt" => {
                i += 1;
                movie_dt = args
                    .get(i)
                    .expect("--movie-dt needs a simulation-time interval")
                    .parse()
                    .expect("--movie-dt must be a float");
            }
            "--movie" => {
                i += 1;
                movie_path = Some(PathBuf::from(args.get(i).expect("--movie needs a path")));
            }
            "--gate" => do_gate = true,
            // One command that runs the whole matrix and then gates it: what
            // validation/run.sh invokes. Serial and slow (tens of minutes,
            // dominated by the N = 12800 reference); sweep.py is the parallel
            // path and does the same work in a few minutes across both Macs.
            "--all" => do_all = true,
            other => config_path = Some(PathBuf::from(other)),
        }
        i += 1;
    }
    let config_path =
        config_path.unwrap_or_else(|| PathBuf::from("examples/bench_blast_waves/config.toml"));
    let cfg_dir = config_path.parent().unwrap_or(Path::new(".")).to_path_buf();
    let cfg = Config::load(&config_path);
    let dir = out_dir.unwrap_or_else(|| cfg_dir.join("out"));

    if let Some(spec) = case {
        let (s, n) = spec.split_once(':').expect("--case expects <scheme>:<N>");
        let scheme = Scheme::parse(s).unwrap_or_else(|| panic!("unknown scheme `{s}`"));
        let n: usize = n.parse().expect("--case N must be an integer");
        // STATUS line FIRST, before the run: a log truncated by a kill still says
        // which case was in flight, and which host it was on. Twelve fleet CFD
        // goals have died reported only as "no STATUS line; timed out or crashed"
        // — this convention is what makes that report impossible for this binary.
        let host = host_name();
        status!(
            "start {}:N{n} t_ref={} cap={:.0}s host={host}",
            scheme.key(),
            cfg.f("problem.t_reference"),
            cfg.f("run.wall_cap_seconds")
        );
        println!(
            "running {}:{n} to t = {} ...",
            scheme.key(),
            cfg.f("problem.t_reference")
        );
        let movie = (movie_dt > 0.0).then(|| MovieOpts {
            path: movie_path
                .clone()
                .unwrap_or_else(|| dir.join(format!("{}_N{n}.cfdmovie", scheme.key()))),
            dt: movie_dt,
        });
        let r = run_case(&cfg, scheme, n, movie.as_ref());
        // Write the record the MOMENT the case finishes, before printing anything
        // else, so nothing downstream can lose it.
        write_case(&dir, scheme, n, &r);
        status!(
            "done {}:N{n} stop_reason={} steps={} t_final={:.6e} wall={:.3}s \
             min_rho={:.4e} min_p={:.4e}",
            scheme.key(),
            r.stop_reason.key(),
            r.steps,
            r.t_final,
            r.wall_s,
            r.min_rho,
            r.min_p
        );
        println!(
            "  {} steps, t_final = {:.17e}, min rho = {:.4e}, min p = {:.4e}, {:.1} s",
            r.steps, r.t_final, r.min_rho, r.min_p, r.wall_s
        );
        if let Some(v) = &r.violation {
            status!("POSITIVITY VIOLATION scheme={} N={n} {v:?}", scheme.key());
            println!("  POSITIVITY VIOLATION: {v:?}");
        }
        if r.stop_reason == StopReason::WallClockCap {
            eprintln!(
                "  WITHHELD: hit the {:.0} s wall-clock cap after {} steps at t = {:.6e} \
                 (target {:.6e}); the record says so rather than the case vanishing",
                cfg.f("run.wall_cap_seconds"),
                r.steps,
                r.t_final,
                cfg.f("problem.t_reference")
            );
        }
        println!("  wrote {}/{}_N{}.csv", dir.display(), scheme.key(), n);
        // A case that went non-physical exits non-zero so a sweep cannot miss it.
        std::process::exit(if r.violation.is_some() { 1 } else { 0 });
    }

    if do_all {
        let mut cases: Vec<(Scheme, usize)> = vec![];
        for s in cfg.strs("matrix.schemes") {
            let scheme = Scheme::parse(&s).expect("unknown scheme in matrix.schemes");
            for n in cfg.ints("matrix.ladder") {
                cases.push((scheme, n));
            }
        }
        let rs =
            Scheme::parse(&cfg.s("matrix.reference_scheme")).expect("unknown reference scheme");
        for n in cfg
            .ints("matrix.reference_ladder")
            .into_iter()
            .chain([cfg.i("matrix.n_reference")])
        {
            if !cases.contains(&(rs, n)) {
                cases.push((rs, n));
            }
        }
        // Longest first so a failure in the expensive reference surfaces early.
        cases.sort_by_key(|(_, n)| std::cmp::Reverse(*n));
        for (scheme, n) in cases {
            if dir.join(format!("{}_N{n}.csv", scheme.key())).exists() {
                println!("reusing {}:{n}", scheme.key());
                continue;
            }
            status!("start {}:N{n} (--all) host={}", scheme.key(), host_name());
            println!("running {}:{n} ...", scheme.key());
            // `--all` is the serial validation path; it never records a movie
            // (that would put a multi-hundred-MB stream next to every case).
            let r = run_case(&cfg, scheme, n, None);
            write_case(&dir, scheme, n, &r);
            status!(
                "done {}:N{n} stop_reason={} steps={} wall={:.3}s",
                scheme.key(),
                r.stop_reason.key(),
                r.steps,
                r.wall_s
            );
            println!(
                "  {} steps, min rho = {:.4e}, min p = {:.4e}, {:.1} s",
                r.steps, r.min_rho, r.min_p, r.wall_s
            );
        }
        std::process::exit(gate(&cfg, &cfg_dir, &dir));
    }

    if do_gate {
        std::process::exit(gate(&cfg, &cfg_dir, &dir));
    }

    eprintln!(
        "usage: blast_waves <config.toml> (--case <scheme>:<N> | --gate) [--out-dir DIR]\n\
         schemes: hllc1, muscl_rk3, rusanov1"
    );
    std::process::exit(64);
}
