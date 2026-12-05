//! VALIDATION: the Toro Ch.4 Riemann test suite, gated against the exact
//! solution.
//!
//! Evidence tier: **Analytical** — the reference is the closed-form exact
//! Riemann solution (Toro, *Riemann Solvers and Numerical Methods for Fluid
//! Dynamics*, 3rd ed. 2009, Ch. 4), evaluated as a cell average at the time the
//! run actually reached. It shares no flux, EOS-evaluation, reconstruction or
//! time-integration path with the solver under test. The exact solver itself
//! lives in `crates/cfd_riemann/src/exact.rs` (promoted there from this
//! example, which is where it was generalised from
//! `crates/cfd_solver/tests/sod_exact_convergence.rs`); see that module's
//! header for the provenance and for the analytic feature decomposition the
//! per-test L1 band and the plateau gate are built from.
//!
//! Three modes:
//!
//!   riemann_suite <config.toml> --case <test>:<scheme>:<N> [--out-dir DIR]
//!       Runs one case. Writes DIR/<test>_<scheme>_N<N>.json **the moment the
//!       case finishes**, before anything else can fail, and prints a STATUS
//!       line as its first line of output so a truncated log still says what
//!       happened.
//!
//!   riemann_suite <config.toml> --gate [--out-dir DIR]
//!       Reads every case JSON in DIR, applies every band declared in the
//!       config, prints the tables, exits non-zero if anything failed.
//!
//!   riemann_suite <config.toml> --anchor [--out-dir DIR]
//!       Runs the single timing-anchor case (the test with `timing_anchor =
//!       true`, first-order HLLC, coarsest resolution) and prints a timing
//!       report: wall clock, steps, microseconds per step, microseconds per
//!       cell-step, and the projected cost of the full matrix. This is the
//!       suite's *first* deliverable: two previous attempts at this goal died
//!       with "no STATUS line; timed out or crashed" on a matrix that should
//!       cost minutes, so the matrix is not launched until one case has been
//!       measured end to end.
//!
//! Every case carries a hard wall-clock cap and records a `stop_reason`, so a
//! case that hangs is reported as WITHHELD with its partial record rather than
//! taking the whole sweep down with it.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, FastFluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, PrimVar};
use test_cfd::prelude::*;
use toml::Value;

use cfd_riemann::exact::{self, FeatureKind, RiemannProblem, SmearModel, State, WaveKind};

// ─── Scheme ─────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug, PartialOrd, Ord)]
enum Scheme {
    /// HLLC flux, piecewise-constant data, forward Euler. First order.
    Hllc1,
    /// minmod-limited MUSCL reconstruction + HLLC + SSP-RK3. Second order.
    MusclRk3,
}

impl Scheme {
    fn parse(s: &str) -> Option<Self> {
        match s {
            "hllc1" => Some(Scheme::Hllc1),
            "muscl_rk3" => Some(Scheme::MusclRk3),
            _ => None,
        }
    }
    fn key(self) -> &'static str {
        match self {
            Scheme::Hllc1 => "hllc1",
            Scheme::MusclRk3 => "muscl_rk3",
        }
    }
    /// The flux, named, so a positivity FAIL can name it as the goal requires.
    fn flux(self) -> &'static str {
        "HLLC"
    }
    fn substeps(self) -> usize {
        match self {
            Scheme::MusclRk3 => 3,
            Scheme::Hllc1 => 1,
        }
    }
    fn is_first_order(self) -> bool {
        self == Scheme::Hllc1
    }
}

// ─── Config ─────────────────────────────────────────────────────────────────

/// Parsed strictly: a missing key is a hard error, so a typo can never silently
/// drop a band.
struct Config {
    root: Value,
}

impl Config {
    fn load(path: &Path) -> Self {
        let text = std::fs::read_to_string(path)
            .unwrap_or_else(|e| panic!("cannot read config {}: {e}", path.display()));
        Self {
            root: text.parse::<Value>().expect("config is not valid TOML"),
        }
    }
    fn get(&self, dotted: &str) -> &Value {
        let mut v = &self.root;
        for k in dotted.split('.') {
            v = v
                .get(k)
                .unwrap_or_else(|| panic!("config key `{dotted}` is missing"));
        }
        v
    }
    fn f(&self, k: &str) -> f64 {
        let v = self.get(k);
        v.as_float()
            .or_else(|| v.as_integer().map(|i| i as f64))
            .unwrap_or_else(|| panic!("config key `{k}` is not a number"))
    }
    fn i(&self, k: &str) -> usize {
        self.get(k)
            .as_integer()
            .unwrap_or_else(|| panic!("config key `{k}` is not an integer")) as usize
    }
    fn b(&self, k: &str) -> bool {
        self.get(k)
            .as_bool()
            .unwrap_or_else(|| panic!("config key `{k}` is not a bool"))
    }
    fn strs(&self, k: &str) -> Vec<String> {
        self.get(k)
            .as_array()
            .unwrap_or_else(|| panic!("config key `{k}` is not an array"))
            .iter()
            .map(|v| v.as_str().expect("expected a string").to_string())
            .collect()
    }
    fn ints(&self, k: &str) -> Vec<usize> {
        self.get(k)
            .as_array()
            .unwrap_or_else(|| panic!("config key `{k}` is not an array"))
            .iter()
            .map(|v| v.as_integer().expect("expected an integer") as usize)
            .collect()
    }
    fn tests(&self) -> Vec<TestCase> {
        self.get("tests")
            .as_array()
            .expect("[[tests]] must be an array")
            .iter()
            .map(TestCase::from_toml)
            .collect()
    }
    fn test(&self, key: &str) -> TestCase {
        self.tests()
            .into_iter()
            .find(|t| t.key == key)
            .unwrap_or_else(|| panic!("no [[tests]] entry with key = \"{key}\""))
    }
}

// ─── One test of the suite ──────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct TestCase {
    key: String,
    label: String,
    prob_left: State,
    prob_right: State,
    x0: f64,
    t_out: f64,
    domain_lo: f64,
    domain_hi: f64,
    source: String,
    star_p_published: Option<f64>,
    star_u_published: Option<f64>,
    /// The exact star state DECLARED in the config, to the digits the exact
    /// solver produced when the bands were written. A tripwire on the
    /// reference, checked before any verdict is read.
    star_declared: (f64, f64, f64, f64),
    timing_anchor: bool,
}

impl TestCase {
    fn from_toml(v: &Value) -> Self {
        let f = |k: &str| {
            let x = v
                .get(k)
                .unwrap_or_else(|| panic!("[[tests]] entry missing `{k}`"));
            x.as_float()
                .or_else(|| x.as_integer().map(|i| i as f64))
                .unwrap_or_else(|| panic!("[[tests]] `{k}` is not a number"))
        };
        let s = |k: &str| {
            v.get(k)
                .unwrap_or_else(|| panic!("[[tests]] entry missing `{k}`"))
                .as_str()
                .expect("expected a string")
                .to_string()
        };
        let opt_f = |k: &str| {
            v.get(k).map(|x| {
                x.as_float()
                    .or_else(|| x.as_integer().map(|i| i as f64))
                    .expect("expected a number")
            })
        };
        Self {
            key: s("key"),
            label: s("label"),
            prob_left: State::new(f("rho_l"), f("u_l"), f("p_l")),
            prob_right: State::new(f("rho_r"), f("u_r"), f("p_r")),
            x0: f("x0"),
            t_out: f("t_out"),
            domain_lo: f("domain_lo"),
            domain_hi: f("domain_hi"),
            source: s("source"),
            star_p_published: opt_f("star_p_published"),
            star_u_published: opt_f("star_u_published"),
            star_declared: (
                f("star_p_exact"),
                f("star_u_exact"),
                f("star_rho_l_exact"),
                f("star_rho_r_exact"),
            ),
            timing_anchor: v
                .get("timing_anchor")
                .and_then(|x| x.as_bool())
                .unwrap_or(false),
        }
    }

    fn problem(&self, gamma: f64) -> RiemannProblem {
        RiemannProblem {
            gamma,
            left: self.prob_left,
            right: self.prob_right,
            x0: self.x0,
            t_out: self.t_out,
            domain_lo: self.domain_lo,
            domain_hi: self.domain_hi,
        }
    }
}

// ─── One case ───────────────────────────────────────────────────────────────

/// The state that trips the positivity tripwire, kept verbatim so the FAIL can
/// quote it instead of describing it.
#[derive(Clone, Debug)]
struct Violation {
    step: u64,
    time: f64,
    cell_i: usize,
    x: f64,
    rho: f64,
    p: f64,
    u: f64,
    /// Which of the three — negative density, negative pressure, non-finite.
    kind: &'static str,
}

/// Why the time loop stopped. Written into every case JSON so no case can be
/// silently short.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum StopReason {
    /// Reached `t_out`. The only one the gate will score.
    ReachedTOut,
    /// Hit `run.wall_cap_seconds`. Reported WITHHELD.
    WallClockCap,
    /// Density or pressure left the physical set, or went non-finite. FAIL.
    Positivity,
}

impl StopReason {
    fn key(self) -> &'static str {
        match self {
            StopReason::ReachedTOut => "reached_t_out",
            StopReason::WallClockCap => "wall_clock_cap",
            StopReason::Positivity => "positivity_violation",
        }
    }
}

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
    stop_reason: StopReason,
    wall_s: f64,
}

fn run_case(cfg: &Config, t: &TestCase, scheme: Scheme, n: usize) -> CaseResult {
    let gamma = cfg.f("problem.gamma");
    let r_gas = cfg.f("problem.r_gas");
    let gas = IdealGas { gamma, r_gas };
    let cfl = cfg.f("run.cfl");
    let cap = cfg.f("run.wall_cap_seconds");
    assert!(cfg.b("run.land_exactly_on_t_out"));

    let (lo, hi) = (t.domain_lo, t.domain_hi);
    let (x0, t_out) = (t.x0, t.t_out);
    let l = t.prob_left;
    let r = t.prob_right;
    let cons = move |s: State| {
        gas.prim_to_cons(&PrimVar::new(
            s.rho,
            s.u,
            0.0,
            0.0,
            s.p,
            s.p / (s.rho * r_gas),
        ))
    };
    let (cl, cr) = (cons(l), cons(r));
    let init = move |xv: Vec3| if xv[0] < x0 { cl } else { cr };

    let dx = (hi - lo) / n as f64;
    // A 1-D tube one cell thick, transverse extent = dx so the cells are cubic.
    // Nothing crosses the transverse faces (the state is y/z-uniform and those
    // boundaries are slip walls); the x-ends are transmissive, which is exact
    // here because the wave-containment check guarantees the end states are
    // still the uniform data states at t_out.
    let mesh_cfg = UniformMeshConfig {
        nx: n,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [lo, 0.0, 0.0],
        bounds_hi: [hi, dx, dx],
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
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
        Scheme::MusclRk3 => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
                .add_plugins(IntegratorPlugin::rk3());
        }
    }
    app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl,
        fixed_dt: None,
        viscous: false,
    }));
    // r_gas = 1 here, not air's 287.058: replace the default EOS so the
    // nondimensional pressures in the config are the pressures the solver sees.
    app.add_resource(gas);
    app.add_resource(EosResource(Arc::new(gas)));
    app.prepare();

    let n_sub = scheme.substeps();
    let mut violation: Option<Violation> = None;
    let (mut min_rho, mut min_p) = (f64::INFINITY, f64::INFINITY);
    let mut stop_reason = StopReason::ReachedTOut;

    let t_start = Instant::now();
    loop {
        let now = app.get_resource_ref::<SolverState>().unwrap().time;
        if now >= t_out - 1e-15 {
            break;
        }
        // Hard wall-clock cap, checked before every step so the cap is an upper
        // bound on the loop, not a suggestion.
        if t_start.elapsed().as_secs_f64() > cap {
            stop_reason = StopReason::WallClockCap;
            break;
        }
        // 1-D CFL from the current state, then clamped so the step lands exactly
        // on t_out.
        let dt_cfl = {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let [ni, _, _] = mesh.dims();
            let mut lambda: f64 = 0.0;
            for i in 0..ni {
                let uc = &state.u[mesh.idx(i, 0, 0)];
                if !(uc.rho > 0.0) {
                    continue;
                }
                let a = gas.sound_speed(uc);
                lambda = lambda.max((uc.velocity()[0].abs() + a) / dx);
            }
            if lambda > 0.0 && lambda.is_finite() {
                cfl / lambda
            } else {
                t_out - now
            }
        };
        let dt = dt_cfl.min(t_out - now);
        app.add_resource(SolverConfig {
            cfl,
            fixed_dt: Some(dt),
            viscous: false,
        });
        for _ in 0..n_sub {
            app.run();
        }

        // Positivity tripwire, every completed step, every local cell.
        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let [ni, _, _] = mesh.dims();
            for i in 0..ni {
                let c = mesh.idx(i, 0, 0);
                let uc = &state.u[c];
                let p = gas.pressure(uc);
                if uc.rho < min_rho {
                    min_rho = uc.rho;
                }
                if p < min_p {
                    min_p = p;
                }
                let kind = if !uc.rho.is_finite() || !p.is_finite() {
                    Some("nonfinite")
                } else if !(uc.rho > 0.0) {
                    Some("negative_density")
                } else if !(p > 0.0) {
                    Some("negative_pressure")
                } else {
                    None
                };
                if violation.is_none() {
                    if let Some(kind) = kind {
                        violation = Some(Violation {
                            step: ss.step,
                            time: ss.time,
                            cell_i: i,
                            x: mesh.cell_centroid(c)[0],
                            rho: uc.rho,
                            p,
                            u: if uc.rho != 0.0 {
                                uc.rho_u / uc.rho
                            } else {
                                f64::NAN
                            },
                            kind,
                        });
                    }
                }
            }
        }
        if violation.is_some() {
            stop_reason = StopReason::Positivity;
            break; // Keep the first bad state; do not evolve past it.
        }
    }
    let wall_s = t_start.elapsed().as_secs_f64();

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
        stop_reason,
        wall_s,
    }
}

// ─── Case JSON ──────────────────────────────────────────────────────────────

fn json_arr(v: &[f64]) -> String {
    let mut s = String::from("[");
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        if x.is_finite() {
            let _ = write!(s, "{x:.12e}");
        } else {
            // JSON has no NaN/Infinity. Emit it as a string so the record stays
            // parseable and the pathology stays visible.
            let _ = write!(s, "\"{x}\"");
        }
    }
    s.push(']');
    s
}

/// Write the case record. Called **the moment the case finishes**, before
/// anything downstream can fail.
fn write_case(dir: &Path, t: &TestCase, scheme: Scheme, n: usize, r: &CaseResult, host: &str) {
    std::fs::create_dir_all(dir).expect("cannot create output directory");
    let stem = format!("{}_{}_N{}", t.key, scheme.key(), n);
    let mut j = String::new();
    let _ = writeln!(j, "{{");
    let _ = writeln!(j, "  \"test\": \"{}\",", t.key);
    let _ = writeln!(j, "  \"label\": \"{}\",", t.label);
    let _ = writeln!(j, "  \"scheme\": \"{}\",", scheme.key());
    let _ = writeln!(j, "  \"flux\": \"{}\",", scheme.flux());
    let _ = writeln!(j, "  \"n\": {n},");
    let _ = writeln!(j, "  \"host\": \"{host}\",");
    let _ = writeln!(j, "  \"arch\": \"{}\",", std::env::consts::ARCH);
    let _ = writeln!(j, "  \"os\": \"{}\",", std::env::consts::OS);
    let _ = writeln!(j, "  \"steps\": {},", r.steps);
    let _ = writeln!(j, "  \"t_out_target\": {:.17e},", t.t_out);
    let _ = writeln!(j, "  \"t_final\": {:.17e},", r.t_final);
    let _ = writeln!(j, "  \"min_rho\": {:.12e},", r.min_rho);
    let _ = writeln!(j, "  \"min_p\": {:.12e},", r.min_p);
    let _ = writeln!(j, "  \"wall_seconds\": {:.6},", r.wall_s);
    let _ = writeln!(
        j,
        "  \"us_per_step\": {:.4},",
        if r.steps > 0 {
            r.wall_s * 1e6 / r.steps as f64
        } else {
            f64::NAN
        }
    );
    let _ = writeln!(
        j,
        "  \"us_per_cell_step\": {:.6},",
        if r.steps > 0 {
            r.wall_s * 1e6 / (r.steps as f64 * n as f64)
        } else {
            f64::NAN
        }
    );
    let _ = writeln!(j, "  \"stop_reason\": \"{}\",", r.stop_reason.key());
    match &r.violation {
        None => {
            let _ = writeln!(j, "  \"positivity_violation\": null,");
        }
        Some(v) => {
            let _ = writeln!(j, "  \"positivity_violation\": {{");
            let _ = writeln!(j, "    \"kind\": \"{}\",", v.kind);
            let _ = writeln!(j, "    \"flux\": \"{}\",", scheme.flux());
            let _ = writeln!(j, "    \"scheme\": \"{}\",", scheme.key());
            let _ = writeln!(j, "    \"test\": \"{}\",", t.key);
            let _ = writeln!(j, "    \"n\": {n},");
            let _ = writeln!(j, "    \"step\": {},", v.step);
            let _ = writeln!(j, "    \"time\": {:.17e},", v.time);
            let _ = writeln!(j, "    \"cell_i\": {},", v.cell_i);
            let _ = writeln!(j, "    \"x\": {:.12e},", v.x);
            let _ = writeln!(j, "    \"rho\": {:.12e},", v.rho);
            let _ = writeln!(j, "    \"p\": {:.12e},", v.p);
            let _ = writeln!(j, "    \"u\": {:.12e}", v.u);
            let _ = writeln!(j, "  }},");
        }
    }
    let _ = writeln!(j, "  \"x\": {},", json_arr(&r.x));
    let _ = writeln!(j, "  \"rho\": {},", json_arr(&r.rho));
    let _ = writeln!(j, "  \"u\": {},", json_arr(&r.u));
    let _ = writeln!(j, "  \"p\": {}", json_arr(&r.p));
    let _ = writeln!(j, "}}");
    // Write to a temp name and rename, so a reader never sees a half-written
    // record even if the process is killed mid-write.
    let tmp = dir.join(format!(".{stem}.json.tmp"));
    std::fs::write(&tmp, j).expect("cannot write case json");
    std::fs::rename(&tmp, dir.join(format!("{stem}.json"))).expect("cannot rename case json");
}

// ─── Reading case JSON back (gate side) ─────────────────────────────────────

/// Minimal reader for the records this binary writes. Deliberately not a general
/// JSON parser: it reads exactly the keys written above, so a malformed record
/// is an error rather than a silent default.
struct Loaded {
    test: String,
    scheme: String,
    n: usize,
    steps: u64,
    t_final: f64,
    min_rho: f64,
    min_p: f64,
    wall_s: f64,
    stop_reason: String,
    violation: Option<String>,
    x: Vec<f64>,
    rho: Vec<f64>,
    /// Needed by the star-state/plateau gate, which compares the run's plateau
    /// pressure and velocity against `p*` and `u*`, not only its density.
    u: Vec<f64>,
    p: Vec<f64>,
    host: String,
}

fn scalar(src: &str, key: &str) -> Option<String> {
    let pat = format!("\"{key}\":");
    let i = src.find(&pat)? + pat.len();
    let rest = &src[i..];
    let end = rest.find([',', '\n'])?;
    Some(rest[..end].trim().trim_matches('"').to_string())
}

fn array(src: &str, key: &str) -> Option<Vec<f64>> {
    let pat = format!("\"{key}\": [");
    let i = src.find(&pat)? + pat.len();
    let rest = &src[i..];
    let end = rest.find(']')?;
    Some(
        rest[..end]
            .split(',')
            .filter(|s| !s.trim().is_empty())
            .map(|s| s.trim().trim_matches('"').parse::<f64>().unwrap_or(f64::NAN))
            .collect(),
    )
}

fn load_case(dir: &Path, test: &str, scheme: &str, n: usize) -> Option<Loaded> {
    let p = dir.join(format!("{test}_{scheme}_N{n}.json"));
    let src = std::fs::read_to_string(p).ok()?;
    let viol = if src.contains("\"positivity_violation\": {") {
        Some(
            src[src.find("\"positivity_violation\": {").unwrap()..]
                .lines()
                .take(13)
                .collect::<Vec<_>>()
                .join(" ")
                .replace("  ", " "),
        )
    } else {
        None
    };
    Some(Loaded {
        test: test.to_string(),
        scheme: scheme.to_string(),
        n,
        steps: scalar(&src, "steps")?.parse().ok()?,
        t_final: scalar(&src, "t_final")?.parse().ok()?,
        min_rho: scalar(&src, "min_rho")?.parse().unwrap_or(f64::NAN),
        min_p: scalar(&src, "min_p")?.parse().unwrap_or(f64::NAN),
        wall_s: scalar(&src, "wall_seconds")?.parse().unwrap_or(f64::NAN),
        stop_reason: scalar(&src, "stop_reason")?,
        violation: viol,
        host: scalar(&src, "host").unwrap_or_default(),
        x: array(&src, "x")?,
        rho: array(&src, "rho")?,
        u: array(&src, "u")?,
        p: array(&src, "p")?,
    })
}

// ─── Error measurement and shock detection ──────────────────────────────────

/// Volume-weighted L1 density error against the exact solution, with the exact
/// value taken as a CELL AVERAGE over each cell. Uniform mesh, so the volume
/// weights cancel; kept explicit so the definition matches the Python
/// recomputation in `sweep.py` line for line.
fn l1_density_error(
    prob: &RiemannProblem,
    star: &exact::Star,
    x: &[f64],
    rho: &[f64],
    t: f64,
    quad: usize,
) -> f64 {
    let n = x.len();
    let dx = (prob.domain_hi - prob.domain_lo) / n as f64;
    let mut num = 0.0;
    for i in 0..n {
        let (xa, xb) = (x[i] - 0.5 * dx, x[i] + 0.5 * dx);
        let re = prob.density_cell_average(star, xa, xb, t, quad);
        num += (rho[i] - re).abs() * dx;
    }
    num / (prob.domain_hi - prob.domain_lo)
}

/// Locate a shock in the numerical density by the crossing of the exact jump
/// midpoint, searched within `window` of `x_exact`. Returns `None` if the
/// profile never crosses the midpoint inside the window — which is itself a
/// failure, reported as such.
///
/// The rule is stated here once and reimplemented independently in `sweep.py`;
/// the two must agree or `sweep.py` refuses to write the README.
fn locate_shock(
    x: &[f64],
    rho: &[f64],
    x_exact: f64,
    rho_behind: f64,
    rho_ahead: f64,
    window: f64,
) -> Option<f64> {
    let mid = 0.5 * (rho_behind + rho_ahead);
    let rising = rho_ahead > rho_behind;
    let mut best: Option<f64> = None;
    for i in 0..x.len().saturating_sub(1) {
        if (x[i] - x_exact).abs() > window && (x[i + 1] - x_exact).abs() > window {
            continue;
        }
        let (a, b) = (rho[i], rho[i + 1]);
        if !a.is_finite() || !b.is_finite() {
            continue;
        }
        let crosses = if rising {
            a < mid && b >= mid
        } else {
            a > mid && b <= mid
        };
        if crosses {
            // Linear interpolation to the crossing.
            let frac = (mid - a) / (b - a);
            let xc = x[i] + frac * (x[i + 1] - x[i]);
            // Keep the crossing nearest the exact position.
            if best.is_none_or(|p: f64| (xc - x_exact).abs() < (p - x_exact).abs()) {
                best = Some(xc);
            }
        }
    }
    best
}

fn fitted_order(ns: &[usize], errs: &[f64]) -> f64 {
    let k = ns.len() as f64;
    let (lx, ly): (Vec<f64>, Vec<f64>) = ns
        .iter()
        .zip(errs)
        .map(|(&n, &e)| ((n as f64).ln(), e.max(1e-300).ln()))
        .unzip();
    let (mx, my) = (lx.iter().sum::<f64>() / k, ly.iter().sum::<f64>() / k);
    let num: f64 = lx.iter().zip(&ly).map(|(a, b)| (a - mx) * (b - my)).sum();
    let den: f64 = lx.iter().map(|a| (a - mx).powi(2)).sum();
    -num / den
}

// ─── The gate ───────────────────────────────────────────────────────────────

struct Gate {
    fails: Vec<String>,
    withheld: Vec<String>,
    lines: Vec<String>,
}

impl Gate {
    fn new() -> Self {
        Self {
            fails: vec![],
            withheld: vec![],
            lines: vec![],
        }
    }
    fn check(&mut self, ok: bool, msg: String) {
        self.lines
            .push(format!("  [{}] {msg}", if ok { "PASS" } else { "FAIL" }));
        if !ok {
            self.fails.push(msg);
        }
    }
    fn note(&mut self, msg: String) {
        self.lines.push(format!("  [ -- ] {msg}"));
    }
    fn withhold(&mut self, msg: String) {
        self.lines.push(format!("  [WTHL] {msg}"));
        self.withheld.push(msg);
    }
    fn head(&mut self, msg: &str) {
        self.lines.push(String::new());
        self.lines.push(format!("--- {msg} ---"));
    }
}

fn gate(cfg: &Config, dir: &Path) -> i32 {
    let gamma = cfg.f("problem.gamma");
    let quad = cfg.i("run.exact_quadrature_points");
    let ladder = cfg.ints("matrix.ladder");
    let n_anchor = cfg.i("matrix.n_anchor");
    let schemes: Vec<Scheme> = cfg
        .strs("matrix.schemes")
        .iter()
        .map(|s| Scheme::parse(s).expect("unknown scheme"))
        .collect();
    let k1 = cfg.f("band.first_order_k");
    let km = cfg.f("band.muscl_k");
    let em = cfg.f("band.muscl_exponent");
    let smear = SmearModel {
        cfl: cfg.f("run.cfl"),
        shock_cells: cfg.f("band.smear_shock_cells"),
    };
    let decl_rtol = cfg.f("band.star_state_declared_rtol");
    let plat_k = cfg.f("band.star_plateau_k");
    let plat_trim = cfg.f("band.star_plateau_trim_cells");
    let plat_min_cells = cfg.i("band.star_plateau_min_cells");
    let plat_unresolved_declared = cfg.i("band.star_plateau_unresolved_windows");
    let shock_cells = cfg.f("band.shock_position_cells");
    let search_cells = cfg.f("band.shock_search_cells");
    let margin = cfg.f("band.wave_containment_margin");
    let tests = cfg.tests();

    let mut g = Gate::new();
    println!("=== Toro Ch.4 Riemann test suite — L1 density error vs the exact solution ===");
    println!("reference: exact Riemann solution (Toro 2009, Ch. 4), cell-averaged with");
    println!("           {quad}-point midpoint quadrature at the time each run reached");
    println!();

    // ── The exact reference, and its own check against published digits ─────
    g.head("The analytic reference");
    let mut stars: BTreeMap<String, exact::Star> = BTreeMap::new();
    let mut dranges: BTreeMap<String, f64> = BTreeMap::new();
    for t in &tests {
        let prob = t.problem(gamma);
        let margin_vac = prob.pressure_positivity_margin();
        let star = prob.star();
        let (rlo, rhi) = prob.density_range(&star, t.t_out, 200_001);
        let waves = prob.waves(&star, t.t_out);
        let (xl, xr) = (
            waves.first().unwrap().x,
            waves.last().unwrap().x,
        );
        let span = t.domain_hi - t.domain_lo;
        g.check(
            xl > t.domain_lo + margin * span && xr < t.domain_hi - margin * span,
            format!(
                "{}: exact waves span x in [{xl:.4}, {xr:.4}], inside [{:.4}, {:.4}] \
                 (transmissive ends never touch the scored interior)",
                t.key,
                t.domain_lo + margin * span,
                t.domain_hi - margin * span
            ),
        );
        g.note(format!(
            "{} [{}]: p* = {:.6e}, u* = {:.6e} ({} Newton iters, residual {:.2e}); \
             rho range [{rlo:.6}, {rhi:.6}], Dr = {:.6}; vacuum margin (Toro 4.40) = {:.4e}",
            t.key,
            t.source,
            star.p,
            star.u,
            star.iters,
            star.residual,
            rhi - rlo,
            margin_vac
        ));
        // Direct contact with the primary source's printed digits, where a
        // secondary source quotes them out of Toro's own table.
        if let Some(pp) = t.star_p_published {
            let digits = format!("{pp}").split('.').nth(1).map_or(5, |d| d.len());
            let scale = 10f64.powi(digits as i32);
            g.check(
                (star.p * scale).round() / scale == pp,
                format!(
                    "{}: exact solver reproduces Toro's published p* = {pp} \
                     (computed {:.8}, rounded to {digits} dp = {})",
                    t.key,
                    star.p,
                    (star.p * scale).round() / scale
                ),
            );
        }
        if let Some(up) = t.star_u_published {
            let digits = format!("{up}").split('.').nth(1).map_or(5, |d| d.len());
            let scale = 10f64.powi(digits as i32);
            g.check(
                (star.u * scale).round() / scale == up,
                format!(
                    "{}: exact solver reproduces Toro's published u* = {up} \
                     (computed {:.8})",
                    t.key, star.u
                ),
            );
        }
        // Tripwire on the REFERENCE: the config declares the star state to the
        // digits the exact solver produced when the bands were written, so a
        // later change in cfd_riemann::exact cannot silently re-score the whole
        // suite against a different reference.
        let (dp, du, drl, drr) = t.star_declared;
        let rel = |a: f64, b: f64| {
            if b == 0.0 {
                a.abs()
            } else {
                (a - b).abs() / b.abs()
            }
        };
        let worst = rel(star.p, dp)
            .max(rel(star.u, du))
            .max(rel(star.rho_l, drl))
            .max(rel(star.rho_r, drr));
        g.check(
            worst <= decl_rtol,
            format!(
                "{}: exact solver reproduces the DECLARED star state p* = {dp}, u* = {du}, \
                 rho*_L = {drl}, rho*_R = {drr} (computed {:.11e}, {:.11e}, {:.11e}, {:.11e}; \
                 worst relative difference {worst:.2e} <= {decl_rtol:.1e})",
                t.key, star.p, star.u, star.rho_l, star.rho_r
            ),
        );
        // The feature decomposition the per-test L1 band is made of, printed so
        // a reader can see which feature each test's band is dominated by.
        let terms = prob.first_order_l1_terms(&star, t.t_out, n_anchor, &smear);
        let a_anchor: f64 = terms.iter().map(|(_, c)| c).sum();
        g.note(format!(
            "{}: L1 band features at N = {n_anchor}: {} -> A = {a_anchor:.6e} \
             (s_max = {:.4}, |D| = {:.4})",
            t.key,
            terms
                .iter()
                .map(|(f, c)| format!(
                    "{} [{}] {:.4e}",
                    f.label,
                    match f.kind {
                        FeatureKind::Contact => "contact, diffusive",
                        FeatureKind::Shock => "shock, fixed cells",
                        FeatureKind::RarefactionFan => "fan, head kink x width",
                    },
                    c
                ))
                .collect::<Vec<_>>()
                .join(" + "),
            prob.max_signal_speed(&star),
            t.domain_hi - t.domain_lo
        ));
        stars.insert(t.key.clone(), star);
        dranges.insert(t.key.clone(), rhi - rlo);
    }

    // ── Load every case ────────────────────────────────────────────────────
    let mut cases: BTreeMap<(String, String, usize), Loaded> = BTreeMap::new();
    let mut missing: Vec<String> = vec![];
    for t in &tests {
        for &s in &schemes {
            for &n in &ladder {
                match load_case(dir, &t.key, s.key(), n) {
                    Some(c) => {
                        cases.insert((t.key.clone(), s.key().to_string(), n), c);
                    }
                    None => missing.push(format!("{}:{}:{n}", t.key, s.key())),
                }
            }
        }
    }
    if !missing.is_empty() {
        println!("MISSING case output for: {}", missing.join(", "));
        println!("RESULT: INCOMPLETE — run the matrix first (sweep.py).");
        return 2;
    }

    // ── Stop reasons: nothing is scored unless it reached t_out ────────────
    g.head("Stop reason and achieved time (every case)");
    for c in cases.values() {
        match c.stop_reason.as_str() {
            "reached_t_out" => {
                let t = tests.iter().find(|t| t.key == c.test).unwrap();
                g.check(
                    (c.t_final - t.t_out).abs() <= 1e-12 * t.t_out.max(1.0),
                    format!(
                        "{}:{}:N{}: landed on t = {:.17e} (target {})",
                        c.test, c.scheme, c.n, c.t_final, t.t_out
                    ),
                );
            }
            "wall_clock_cap" => g.withhold(format!(
                "{}:{}:N{}: WITHHELD — hit the {:.0} s wall-clock cap after {} steps at \
                 t = {:.6e}; no L1 error is reported for it because the profile is not at t_out",
                c.test,
                c.scheme,
                c.n,
                cfg.f("run.wall_cap_seconds"),
                c.steps,
                c.t_final
            )),
            "positivity_violation" => g.check(
                false,
                format!(
                    "{}:{}:N{}: stopped on a positivity violation at step {} (see the \
                     positivity section for the state)",
                    c.test, c.scheme, c.n, c.steps
                ),
            ),
            other => g.check(
                false,
                format!("{}:{}:N{}: unknown stop_reason `{other}`", c.test, c.scheme, c.n),
            ),
        }
    }

    // ── Positivity ─────────────────────────────────────────────────────────
    g.head("Positivity (rho > 0, p > 0, both finite, every cell after every step)");
    assert!(cfg.b("band.require_positivity"));
    for c in cases.values() {
        match &c.violation {
            None => g.check(
                c.min_rho > 0.0 && c.min_p > 0.0 && c.min_rho.is_finite() && c.min_p.is_finite(),
                format!(
                    "{}:{}:N{} (flux HLLC): min rho {:.6e}, min p {:.6e} over {} steps",
                    c.test, c.scheme, c.n, c.min_rho, c.min_p, c.steps
                ),
            ),
            Some(v) => {
                g.check(
                    false,
                    format!(
                        "POSITIVITY FAIL — flux HLLC, scheme {}, test {}, resolution N = {}: {}",
                        c.scheme, c.test, c.n, v
                    ),
                );
            }
        }
    }

    // ── L1 density error against the exact solution ────────────────────────
    g.head("L1 density error vs the exact solution, eps = (1/|D|) sum |rho_i - <rho^ex>_i| dx");
    let mut table: Vec<String> = vec![format!(
        "{:>20} {:>10} {:>6} {:>13} {:>13} {:>8} {:>8}",
        "test", "scheme", "N", "eps", "band", "eps/band", "k_meas"
    )];
    let mut eps_of: BTreeMap<(String, String, usize), f64> = BTreeMap::new();
    for t in &tests {
        let prob = t.problem(gamma);
        let star = stars[&t.key];
        let dr = dranges[&t.key];
        for &s in &schemes {
            for &n in &ladder {
                let c = &cases[&(t.key.clone(), s.key().to_string(), n)];
                if c.stop_reason != "reached_t_out" {
                    continue;
                }
                let eps =
                    l1_density_error(&prob, &star, &c.x, &c.rho, c.t_final, quad);
                let span = prob.domain_hi - prob.domain_lo;
                // A(test, N): the sum over the exact solution's features of
                // amplitude x smear width. Entirely analytic -- see config.toml
                // [band] for the derivation and cfd_riemann::exact for the
                // algebra. `dr` is no longer in the band; it is reported below
                // only because the superseded band was written in its units.
                let a_n: f64 = prob
                    .first_order_l1_terms(&star, t.t_out, n, &smear)
                    .iter()
                    .map(|(_, c)| c)
                    .sum();
                let a_anchor: f64 = prob
                    .first_order_l1_terms(&star, t.t_out, n_anchor, &smear)
                    .iter()
                    .map(|(_, c)| c)
                    .sum();
                let band = if s.is_first_order() {
                    k1 * a_n / span
                } else {
                    km * a_anchor / span * ((n as f64) / (n_anchor as f64)).powf(-em)
                };
                eps_of.insert((t.key.clone(), s.key().to_string(), n), eps);
                table.push(format!(
                    "{:>20} {:>10} {:>6} {:>13.5e} {:>13.5e} {:>8.3} {:>8.4}",
                    t.key,
                    s.key(),
                    n,
                    eps,
                    band,
                    eps / band,
                    eps * span / a_n
                ));
                g.check(
                    eps <= band,
                    format!(
                        "{}:{}:N{}: eps = {eps:.6e} <= band {band:.6e} = {}; \
                         k_measured = eps|D|/A(N) = {:.4} (Dr = {dr:.5}, reported only)",
                        t.key,
                        s.key(),
                        n,
                        if s.is_first_order() {
                            format!("{k1} x A(N = {n}) = {k1} x {a_n:.6e} / |D| {span}")
                        } else {
                            format!(
                                "{km} x A(N = {n_anchor}) = {km} x {a_anchor:.6e} / |D| {span} \
                                 x (N/{n_anchor})^-{em:.4}"
                            )
                        },
                        eps * span / a_n
                    ),
                );
            }
        }
    }
    for l in &table {
        g.lines.push(format!("      {l}"));
    }

    // ── Monotone refinement + reported order ───────────────────────────────
    g.head("Monotone refinement (gated) and fitted order (reported, not gated)");
    assert!(cfg.b("band.require_monotone_refinement"));
    for t in &tests {
        for &s in &schemes {
            let errs: Vec<f64> = ladder
                .iter()
                .filter_map(|&n| eps_of.get(&(t.key.clone(), s.key().to_string(), n)).copied())
                .collect();
            if errs.len() != ladder.len() {
                g.note(format!(
                    "{}:{}: only {} of {} ladder levels scored; monotonicity not gated",
                    t.key,
                    s.key(),
                    errs.len(),
                    ladder.len()
                ));
                continue;
            }
            g.check(
                errs.windows(2).all(|w| w[1] < w[0]),
                format!(
                    "{}:{}: eps decreases at every doubling ({})",
                    t.key,
                    s.key(),
                    errs.iter().map(|e| format!("{e:.4e}")).collect::<Vec<_>>().join(", ")
                ),
            );
            g.note(format!(
                "{}:{}: fitted L1 order {:.3} over N = {:?} (reported; no band — inventing \
                 one per test after the fact would be fitting)",
                t.key,
                s.key(),
                fitted_order(&ladder, &errs),
                ladder
            ));
        }
    }

    // ── Star-state / plateau gate ──────────────────────────────────────────
    //
    // Between its bounding waves the exact solution is EXACTLY CONSTANT at
    // (rho*_K, p*, u*). This gate measures the run's own plateau there and
    // compares it to those three numbers. It exists because the 123 /
    // double-rarefaction test had no gate that could catch an EOS or
    // star-state error: its exact solution contains no shock, so the sharp
    // shock-position gate does not apply to it, and the suite's own negative
    // control showed its L1 band does not reject a gamma = 1.6 reference.
    g.head("Star state / plateau: cell-mean (rho, p, u) vs (rho*_K, p*, u*) on the exact constant states");
    assert!(cfg.b("band.require_star_plateau"));
    let mut plat_table: Vec<String> = vec![format!(
        "{:>20} {:>10} {:>6} {:>11} {:>6} {:>9} {:>9} {:>9} {:>9}",
        "test", "scheme", "N", "window", "cells", "band", "d_rho/rho", "d_p/p", "d_u/s_max"
    )];
    let mut plat_unresolved = 0usize;
    for t in &tests {
        let prob = t.problem(gamma);
        let star = stars[&t.key];
        let s_max = prob.max_signal_speed(&star);
        let feats = prob.features(&star, t.t_out);
        for &sch in &schemes {
            for &n in &ladder {
                let c = &cases[&(t.key.clone(), sch.key().to_string(), n)];
                if c.stop_reason != "reached_t_out" {
                    continue;
                }
                let dx = (t.domain_hi - t.domain_lo) / n as f64;
                for w in prob.star_windows(&star, t.t_out, n, &smear, plat_trim) {
                    // The widest smear among the waves bounding THIS window,
                    // as a fraction of the window's untrimmed width, is the
                    // band: what a scheme can get wrong about a plateau is set
                    // by how much of it the bounding waves have eaten.
                    let bounding: Vec<&exact::Feature> = feats
                        .iter()
                        .filter(|f| match w.label.as_str() {
                            "star" => f.label != "contact",
                            "star_left" => f.label.starts_with("left") || f.label == "contact",
                            _ => f.label.starts_with("right") || f.label == "contact",
                        })
                        .collect();
                    let widest = bounding
                        .iter()
                        .map(|f| smear.length(f, s_max, dx, t.t_out))
                        .fold(0.0f64, f64::max);
                    let band = plat_k * widest / w.full_width;
                    let idx: Vec<usize> = (0..c.x.len())
                        .filter(|&i| c.x[i] >= w.x_lo && c.x[i] <= w.x_hi)
                        .collect();
                    if idx.len() < plat_min_cells {
                        plat_unresolved += 1;
                        g.note(format!(
                            "{}:{}:N{} {}: UNRESOLVED — the exact constant state is {:.5} wide \
                             and its bounding waves smear {:.5}, leaving {} cell(s) after a \
                             {plat_trim}-cell allowance; fewer than the declared minimum of \
                             {plat_min_cells}, so nothing is scored on it. Analytic geometry, \
                             known before the run; the count is gated below.",
                            t.key,
                            sch.key(),
                            n,
                            w.label,
                            w.full_width,
                            widest,
                            idx.len()
                        ));
                        plat_table.push(format!(
                            "{:>20} {:>10} {:>6} {:>11} {:>6} {:>9.4} {:>9} {:>9} {:>9}",
                            t.key,
                            sch.key(),
                            n,
                            w.label,
                            idx.len(),
                            band,
                            "-",
                            "-",
                            "-"
                        ));
                        continue;
                    }
                    let m = idx.len() as f64;
                    let mean = |v: &[f64]| idx.iter().map(|&i| v[i]).sum::<f64>() / m;
                    let (rb, pb, ub) = (mean(&c.rho), mean(&c.p), mean(&c.u));
                    let d_rho = (rb - w.rho).abs() / w.rho.abs();
                    let d_p = (pb - w.p).abs() / w.p.abs();
                    let d_u = (ub - w.u).abs() / s_max;
                    plat_table.push(format!(
                        "{:>20} {:>10} {:>6} {:>11} {:>6} {:>9.4} {:>9.4} {:>9.4} {:>9.4}",
                        t.key,
                        sch.key(),
                        n,
                        w.label,
                        idx.len(),
                        band,
                        d_rho,
                        d_p,
                        d_u
                    ));
                    g.check(
                        d_rho <= band && d_p <= band && d_u <= band,
                        format!(
                            "{}:{}:N{} {} ({} cells on x in [{:.5}, {:.5}]): \
                             rho {:.6e} vs rho* {:.6e} ({:.3} of band), \
                             p {:.6e} vs p* {:.6e} ({:.3} of band), \
                             u {:.6e} vs u* {:.6e} ({:.3} of band); \
                             band = {plat_k} x smear {:.5} / plateau width {:.5} = {band:.4e}",
                            t.key,
                            sch.key(),
                            n,
                            w.label,
                            idx.len(),
                            w.x_lo,
                            w.x_hi,
                            rb,
                            w.rho,
                            d_rho / band,
                            pb,
                            w.p,
                            d_p / band,
                            ub,
                            w.u,
                            d_u / band,
                            widest,
                            w.full_width
                        ),
                    );
                }
            }
        }
    }
    for l in &plat_table {
        g.lines.push(format!("      {l}"));
    }
    // The unresolved set is declared in the config and gated here, so it can
    // never quietly grow to swallow a failing window.
    g.check(
        plat_unresolved == plat_unresolved_declared,
        format!(
            "{plat_unresolved} plateau window(s) unresolved at the declared minimum of \
             {plat_min_cells} cells; the config declares {plat_unresolved_declared}"
        ),
    );

    // ── Shock position ─────────────────────────────────────────────────────
    g.head("Shock position vs the exact position (band: shock_position_cells cells)");
    for t in &tests {
        let prob = t.problem(gamma);
        let star = stars[&t.key];
        let waves = prob.waves(&star, t.t_out);
        let shocks: Vec<_> = waves
            .iter()
            .filter(|w| matches!(w.kind, WaveKind::LeftShock | WaveKind::RightShock))
            .collect();
        if shocks.is_empty() {
            g.note(format!(
                "{}: the exact solution contains no shock (p* = {:.4e} is below both data \
                 pressures — two rarefactions), so there is nothing to gate here",
                t.key, star.p
            ));
            continue;
        }
        for &s in &schemes {
            for &n in &ladder {
                let c = &cases[&(t.key.clone(), s.key().to_string(), n)];
                if c.stop_reason != "reached_t_out" {
                    continue;
                }
                let dx = (t.domain_hi - t.domain_lo) / n as f64;
                for w in &shocks {
                    let found = locate_shock(
                        &c.x,
                        &c.rho,
                        w.x,
                        w.rho_behind,
                        w.rho_ahead,
                        search_cells * dx,
                    );
                    match found {
                        Some(xn) => g.check(
                            (xn - w.x).abs() <= shock_cells * dx,
                            format!(
                                "{}:{}:N{} {:?} at x = {xn:.5} vs exact {:.5} \
                                 (|dx| = {:.5} = {:.2} cells <= {shock_cells})",
                                t.key,
                                s.key(),
                                n,
                                w.kind,
                                w.x,
                                (xn - w.x).abs(),
                                (xn - w.x).abs() / dx
                            ),
                        ),
                        None => g.check(
                            false,
                            format!(
                                "{}:{}:N{} {:?}: density never crosses the exact jump midpoint \
                                 {:.5} within {search_cells} cells of x = {:.5}",
                                t.key,
                                s.key(),
                                n,
                                w.kind,
                                0.5 * (w.rho_behind + w.rho_ahead),
                                w.x
                            ),
                        ),
                    }
                }
            }
        }
    }

    // ── Cost, for the record ───────────────────────────────────────────────
    g.head("Cost (recorded, not gated)");
    let total: f64 = cases.values().map(|c| c.wall_s).sum();
    let hosts: std::collections::BTreeSet<&str> =
        cases.values().map(|c| c.host.as_str()).collect();
    g.note(format!(
        "{} cases, {:.2} s of CPU in total, on host(s) {:?}",
        cases.len(),
        total,
        hosts
    ));
    for c in cases.values() {
        g.note(format!(
            "{}:{}:N{}: {} steps, {:.3} s, {:.1} us/step, {:.4} us/cell-step [{}]",
            c.test,
            c.scheme,
            c.n,
            c.steps,
            c.wall_s,
            c.wall_s * 1e6 / c.steps.max(1) as f64,
            c.wall_s * 1e6 / (c.steps.max(1) as f64 * c.n as f64),
            c.host
        ));
    }

    for l in &g.lines {
        println!("{l}");
    }
    println!();
    if !g.fails.is_empty() {
        println!("RESULT: FAIL — {} declared band(s) broken:", g.fails.len());
        for f in &g.fails {
            println!("  - {f}");
        }
        if !g.withheld.is_empty() {
            println!("  ({} case(s) also WITHHELD)", g.withheld.len());
        }
        return 1;
    }
    if !g.withheld.is_empty() {
        println!(
            "RESULT: WITHHELD — every scored band held, but {} case(s) did not reach t_out:",
            g.withheld.len()
        );
        for w in &g.withheld {
            println!("  - {w}");
        }
        return 3;
    }
    println!("RESULT: PASS — every declared band held.");
    0
}

// ─── Timing anchor ──────────────────────────────────────────────────────────

/// Run the one anchor case and report its cost, then project the matrix from it.
/// This is the goal's first deliverable: measure before sizing.
fn anchor(cfg: &Config, dir: &Path, host: &str) -> i32 {
    let t = cfg
        .tests()
        .into_iter()
        .find(|t| t.timing_anchor)
        .expect("no [[tests]] entry has timing_anchor = true");
    let n = cfg.i("matrix.n_anchor");
    let scheme = Scheme::Hllc1;
    println!(
        "STATUS: running timing anchor {}:{}:N{} (one case, end to end) on {host}",
        t.key,
        scheme.key(),
        n
    );
    let r = run_case(cfg, &t, scheme, n);
    write_case(dir, &t, scheme, n, &r, host);

    let us_step = r.wall_s * 1e6 / r.steps.max(1) as f64;
    let us_cell_step = us_step / n as f64;
    println!("STATUS: anchor {} after {:.3} s", r.stop_reason.key(), r.wall_s);
    println!();
    println!("--- Timing anchor: {} / {} / N = {n} ---", t.key, scheme.key());
    println!("  host                : {host} ({}/{})", std::env::consts::ARCH, std::env::consts::OS);
    println!("  steps               : {}", r.steps);
    println!("  wall clock          : {:.4} s", r.wall_s);
    println!("  per step            : {us_step:.2} us");
    println!("  per cell-step       : {us_cell_step:.4} us");
    println!("  t_final             : {:.6e} (target {})", r.t_final, t.t_out);
    println!("  min rho / min p     : {:.6e} / {:.6e}", r.min_rho, r.min_p);
    println!("  stop_reason         : {}", r.stop_reason.key());
    println!();

    // Project the full matrix. Steps scale like N * (wave speed scale) and the
    // MUSCL path costs 3 substeps per step, so the projection uses
    // steps(N) ~ steps_anchor * (N / n_anchor) * (lambda_test / lambda_anchor),
    // with lambda from each test's own exact maximum wave speed.
    let gamma = cfg.f("problem.gamma");
    let ladder = cfg.ints("matrix.ladder");
    let schemes: Vec<Scheme> = cfg
        .strs("matrix.schemes")
        .iter()
        .map(|s| Scheme::parse(s).expect("unknown scheme"))
        .collect();
    let anchor_prob = t.problem(gamma);
    let anchor_star = anchor_prob.star();
    let anchor_lambda = anchor_prob.max_signal_speed(&anchor_star);
    let anchor_span = t.domain_hi - t.domain_lo;

    println!("--- Projected matrix cost, from that one measurement ---");
    println!(
        "  model: steps ~ steps_anchor * (N/{n}) * (t_out/{}) * (lambda/{anchor_lambda:.4}) \
         * ({anchor_span:.3}/span); cost ~ steps * substeps * N * {us_cell_step:.4} us",
        t.t_out
    );
    println!(
        "{:>20} {:>10} {:>6} {:>12} {:>12}",
        "test", "scheme", "N", "proj steps", "proj s"
    );
    let mut total = 0.0;
    for tc in cfg.tests() {
        let prob = tc.problem(gamma);
        let star = prob.star();
        let lam = prob.max_signal_speed(&star);
        let span = tc.domain_hi - tc.domain_lo;
        for &s in &schemes {
            for &nn in &ladder {
                let steps = r.steps as f64
                    * (nn as f64 / n as f64)
                    * (tc.t_out / t.t_out)
                    * (lam / anchor_lambda)
                    * (anchor_span / span);
                let secs = steps * s.substeps() as f64 * nn as f64 * us_cell_step / 1e6;
                total += secs;
                println!(
                    "{:>20} {:>10} {:>6} {:>12.0} {:>12.2}",
                    tc.key,
                    s.key(),
                    nn,
                    steps,
                    secs
                );
            }
        }
    }
    println!("  projected total, serial: {total:.1} s");
    println!(
        "  declared per-case wall cap: {:.0} s",
        cfg.f("run.wall_cap_seconds")
    );
    if let Some(v) = &r.violation {
        println!("  POSITIVITY VIOLATION in the anchor: {v:?}");
    }
    if r.stop_reason == StopReason::ReachedTOut {
        0
    } else {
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
    let mut do_anchor = false;
    let mut do_all = false;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--case" => {
                i += 1;
                case = Some(
                    args.get(i)
                        .expect("--case needs <test>:<scheme>:<N>")
                        .clone(),
                );
            }
            "--out-dir" => {
                i += 1;
                out_dir = Some(PathBuf::from(
                    args.get(i).expect("--out-dir needs a path"),
                ));
            }
            "--gate" => do_gate = true,
            "--anchor" => do_anchor = true,
            "--all" => do_all = true,
            other => config_path = Some(PathBuf::from(other)),
        }
        i += 1;
    }
    let config_path = config_path
        .unwrap_or_else(|| PathBuf::from("examples/bench_riemann_suite/config.toml"));
    let cfg_dir = config_path.parent().unwrap_or(Path::new(".")).to_path_buf();
    let cfg = Config::load(&config_path);
    let dir = out_dir.unwrap_or_else(|| cfg_dir.join("out"));
    // MAC_RUN_HOST is set by ~/projects/fleet/bin/mac-run; fall back to the
    // local hostname. Recorded in every JSON because a timing number without a
    // host is not a measurement.
    let host = std::env::var("MAC_RUN_HOST")
        .ok()
        .or_else(|| {
            std::fs::read_to_string("/etc/hostname")
                .ok()
                .map(|s| s.trim().to_string())
        })
        .unwrap_or_else(|| "unknown".to_string());

    if do_anchor {
        std::process::exit(anchor(&cfg, &dir, &host));
    }

    if let Some(spec) = case {
        let parts: Vec<&str> = spec.split(':').collect();
        assert_eq!(parts.len(), 3, "--case expects <test>:<scheme>:<N>");
        let t = cfg.test(parts[0]);
        let scheme = Scheme::parse(parts[1]).unwrap_or_else(|| panic!("unknown scheme `{}`", parts[1]));
        let n: usize = parts[2].parse().expect("--case N must be an integer");
        // STATUS line FIRST, before the run: a log truncated by a kill still
        // says which case was in flight. Two previous attempts at this goal
        // died with "no STATUS line", which is exactly what this prevents.
        println!(
            "STATUS: start {}:{}:N{n} t_out={} host={host}",
            t.key,
            scheme.key(),
            t.t_out
        );
        let r = run_case(&cfg, &t, scheme, n);
        // Write the record the MOMENT the case finishes, before printing
        // anything else, so nothing downstream can lose it.
        write_case(&dir, &t, scheme, n, &r, &host);
        println!(
            "STATUS: done {}:{}:N{n} stop_reason={} steps={} t_final={:.6e} \
             wall={:.3}s us_per_step={:.1} min_rho={:.4e} min_p={:.4e}",
            t.key,
            scheme.key(),
            r.stop_reason.key(),
            r.steps,
            r.t_final,
            r.wall_s,
            r.wall_s * 1e6 / r.steps.max(1) as f64,
            r.min_rho,
            r.min_p
        );
        if let Some(v) = &r.violation {
            println!(
                "STATUS: POSITIVITY VIOLATION flux=HLLC scheme={} test={} N={n} {v:?}",
                scheme.key(),
                t.key
            );
        }
        // Non-zero only for a positivity violation; a wall-cap stop still wrote
        // its record and is the gate's business, not the sweep's.
        std::process::exit(if r.violation.is_some() { 1 } else { 0 });
    }

    if do_all {
        let schemes: Vec<Scheme> = cfg
            .strs("matrix.schemes")
            .iter()
            .map(|s| Scheme::parse(s).expect("unknown scheme"))
            .collect();
        for t in cfg.tests() {
            for &s in &schemes {
                for n in cfg.ints("matrix.ladder") {
                    if dir.join(format!("{}_{}_N{n}.json", t.key, s.key())).exists() {
                        println!("STATUS: reuse {}:{}:N{n}", t.key, s.key());
                        continue;
                    }
                    println!("STATUS: start {}:{}:N{n}", t.key, s.key());
                    let r = run_case(&cfg, &t, s, n);
                    write_case(&dir, &t, s, n, &r, &host);
                    println!(
                        "STATUS: done {}:{}:N{n} stop_reason={} steps={} wall={:.3}s",
                        t.key,
                        s.key(),
                        r.stop_reason.key(),
                        r.steps,
                        r.wall_s
                    );
                }
            }
        }
        std::process::exit(gate(&cfg, &dir));
    }

    if do_gate {
        std::process::exit(gate(&cfg, &dir));
    }

    eprintln!(
        "usage: riemann_suite <config.toml> (--anchor | --case <test>:<scheme>:<N> | --all | --gate) \
         [--out-dir DIR]\n\
         schemes: hllc1, muscl_rk3"
    );
    std::process::exit(64);
}
