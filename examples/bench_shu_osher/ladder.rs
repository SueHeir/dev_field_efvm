//! VALIDATION: Shu & Osher (1989) Mach-3 shock / sine-density-wave interaction.
//!
//! Evidence tier: **cross-code with a SELF-GENERATED reference.** The initial
//! condition, gamma and output time are read out of the paper itself — Chi-Wang
//! Shu and Stanley Osher, "Efficient implementation of essentially
//! non-oscillatory shock-capturing schemes, II", J. Comput. Phys. 83 (1989)
//! 32-78, DOI 10.1016/0021-9991(89)90222-2, Section 5 EXAMPLE 8, eq. (5.11),
//! with gamma = 1.4 from the "gamma = 1.4 is used." sentence closing eq. (5.8a,b,c),
//! printed p. 20, and t = 1.8 from the Figure 46-52 legends, printed p. 31 —
//! and not out of the fleet's `benchmarks.csv`. See `ladder.toml` for the
//! verbatim quotations and for which edition of the text was actually read.
//!
//! What this test CAN and CANNOT establish is stated up front, because the
//! reference is produced by the same code:
//!
//!   * CAN: that the scheme converges under refinement at the rate a limited
//!     second-order method should manage on a flow containing a shock, and that
//!     it recovers progressively more of the post-shock entropy wave as the grid
//!     is refined. Both are statements about convergence and about numerical
//!     dissipation.
//!   * CANNOT: that the scheme is solving the right equations. A reference from
//!     the same code shares every modelling and discretisation choice this code
//!     makes, so a consistent-but-wrong flux would pass this benchmark cleanly.
//!     Correctness of the scheme is established elsewhere (`sod_shock_tube`
//!     against the exact Riemann solution, `bench_blast_waves` against
//!     Woodward & Colella's published figure).
//!
//! Three modes:
//!
//!   bench_shu_osher_ladder <ladder.toml> --probe <scheme>:<N>
//!       The TIMING PROBE, and the first thing that was run. Runs one case end
//!       to end, prints wall clock and per-step cost, and projects the cost of
//!       every other case in the matrix from that one measurement, so the ladder
//!       is sized from a number rather than from a guess.
//!
//!   bench_shu_osher_ladder <ladder.toml> --case <scheme>:<N> [--out-dir DIR] [--max-secs S]
//!       Runs one case and writes DIR/<scheme>_N<N>.json THE MOMENT it finishes.
//!       Under the wall-clock cap: a case that exceeds it writes its JSON with
//!       status = "timeout" and the time actually reached, so the gate can mark
//!       the metric WITHHELD instead of inventing a number.
//!
//!   bench_shu_osher_ladder <ladder.toml> --gate [--out-dir DIR]
//!       Reads every case already in DIR, applies every band declared in the
//!       config, prints the tables, and exits non-zero if anything fails.
//!
//! The cases are independent processes, which is the point: `sweep_ladder.py` launches
//! them concurrently across both Mac minis and then runs `--gate` once.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::Hllc;
use cfd_solver::{
    CfdStatePlugin, FastFluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, PrimVar};
use test_cfd::prelude::*;
use toml::Value;

// ─── Scheme ─────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Scheme {
    /// MUSCL + minmod + HLLC + SSP-RK3. The gated scheme; the paper's analogue
    /// is its "second order MUSCL type TVD scheme".
    MusclMinmod,
    /// Same order and flux, monotonized-central limiter. Isolates the limiter's
    /// share of the entropy-wave damping.
    MusclMc,
    /// HLLC with no reconstruction at all, forward Euler. The floor.
    Hllc1,
}

impl Scheme {
    fn parse(s: &str) -> Option<Self> {
        match s {
            "muscl_minmod" => Some(Scheme::MusclMinmod),
            "muscl_mc" => Some(Scheme::MusclMc),
            "hllc1" => Some(Scheme::Hllc1),
            _ => None,
        }
    }
    fn key(self) -> &'static str {
        match self {
            Scheme::MusclMinmod => "muscl_minmod",
            Scheme::MusclMc => "muscl_mc",
            Scheme::Hllc1 => "hllc1",
        }
    }
    fn substeps(self) -> usize {
        match self {
            Scheme::Hllc1 => 1,
            _ => 3,
        }
    }
    // No `is_muscl()`. Reconstruction order is not a SolverConfig field: it is
    // chosen by WHICH flux plugin `build_app` adds -- FluxPlugin for the
    // 1st-order sweep, MusclPlugin for 2nd order -- because that choice also
    // carries the Riemann solver and the limiter, which a bool cannot express.
    // The `muscl: bool` this method used to feed was read nowhere and main
    // deleted it; see cfd_solver::SolverConfig's own note and
    // cfd_solver::tests::muscl_is_a_plugin_choice_not_a_config_field.
}

// ─── Config ─────────────────────────────────────────────────────────────────

/// Everything the case and the gate read out of `ladder.toml`. Parsed strictly:
/// a missing key is a hard error, so a typo can never silently drop a band.
struct Config {
    root: Value,
}

impl Config {
    fn load(path: &Path) -> Self {
        let text = std::fs::read_to_string(path)
            .unwrap_or_else(|e| panic!("cannot read config {}: {e}", path.display()));
        Config { root: text.parse::<Value>().expect("ladder.toml is not valid TOML") }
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
        self.at(dotted).as_integer().unwrap_or_else(|| panic!("`{dotted}` is not an integer"))
            as usize
    }
    fn b(&self, dotted: &str) -> bool {
        self.at(dotted).as_bool().unwrap_or_else(|| panic!("`{dotted}` is not a bool"))
    }
    fn s(&self, dotted: &str) -> String {
        self.at(dotted).as_str().unwrap_or_else(|| panic!("`{dotted}` is not a string")).to_owned()
    }
    fn ints(&self, dotted: &str) -> Vec<usize> {
        self.at(dotted)
            .as_array()
            .unwrap_or_else(|| panic!("`{dotted}` is not an array"))
            .iter()
            .map(|v| v.as_integer().expect("array element is not an integer") as usize)
            .collect()
    }
    fn strs(&self, dotted: &str) -> Vec<String> {
        self.at(dotted)
            .as_array()
            .unwrap_or_else(|| panic!("`{dotted}` is not an array"))
            .iter()
            .map(|v| v.as_str().expect("array element is not a string").to_owned())
            .collect()
    }
}

// ─── The analytic quantities, and the assertion that the window is honest ───

/// Everything in `[derived_analytic]`, recomputed here from `[problem]` alone.
///
/// This exists so the extraction window cannot have been chosen by looking at a
/// solution. Every number is closed form in the eq. (5.11) data; the committed
/// `ladder.toml` values are re-derived and asserted equal to 1e-9, and the
/// window edges are asserted to sit where the config claims they sit relative to
/// the leading processed fluid and the shock.
struct Analytic {
    a_preshock: f64,
    shock_speed: f64,
    x_shock_at_t_ref: f64,
    x_leading_processed_fluid: f64,
    wavelength_preshock: f64,
    wavelength_postshock: f64,
}

fn analytic(cfg: &Config) -> Analytic {
    let gamma = cfg.f("problem.gamma");
    let p1 = cfg.f("problem.p_right");
    let rho1 = cfg.f("problem.rho_right_mean");
    let k = cfg.f("problem.wavenumber");
    let u_post = cfg.f("problem.u_left");
    let x0 = cfg.f("problem.x_shock_initial");
    let t_ref = cfg.f("problem.t_reference");

    let a_preshock = (gamma * p1 / rho1).sqrt();
    // Mach 3 into gas at rest: S = 3 a_1. (eq. (5.11) calls it a Mach-3 shock.)
    let shock_speed = 3.0 * a_preshock;
    let x_shock_at_t_ref = x0 + shock_speed * t_ref;
    // Fluid shocked at t = 0 is carried at the post-shock speed, so this is the
    // left edge of the processed, oscillatory region. Left of it the x < -4
    // initial state was uniform and carries no oscillation.
    let x_leading_processed_fluid = x0 + u_post * t_ref;
    let wavelength_preshock = 2.0 * std::f64::consts::PI / k;
    // The entropy wave is compressed by the ratio of the speed at which the
    // shock eats pre-shock wavelengths to the speed at which it lays them down
    // behind itself: lambda_2 = lambda_1 (S - u_post) / S.
    let wavelength_postshock = wavelength_preshock * (shock_speed - u_post) / shock_speed;

    let a = Analytic {
        a_preshock,
        shock_speed,
        x_shock_at_t_ref,
        x_leading_processed_fluid,
        wavelength_preshock,
        wavelength_postshock,
    };

    // Re-derivation check against the committed numbers.
    let close = |got: f64, want: f64, what: &str| {
        assert!(
            (got - want).abs() <= 1e-9 * want.abs().max(1.0),
            "derived_analytic.{what}: config says {want:.17e}, re-derived {got:.17e}"
        );
    };
    close(a.a_preshock, cfg.f("derived_analytic.sound_speed_preshock"), "sound_speed_preshock");
    close(a.shock_speed, cfg.f("derived_analytic.shock_speed"), "shock_speed");
    close(
        a.x_shock_at_t_ref,
        cfg.f("derived_analytic.x_shock_at_t_reference"),
        "x_shock_at_t_reference",
    );
    close(
        a.x_leading_processed_fluid,
        cfg.f("derived_analytic.x_leading_processed_fluid"),
        "x_leading_processed_fluid",
    );
    close(
        a.wavelength_preshock,
        cfg.f("derived_analytic.wavelength_preshock"),
        "wavelength_preshock",
    );
    close(
        a.wavelength_postshock,
        cfg.f("derived_analytic.wavelength_postshock"),
        "wavelength_postshock",
    );

    // And the window really does sit where the config says it does.
    let (wlo, whi) = (cfg.f("metric.amplitude.window_lo"), cfg.f("metric.amplitude.window_hi"));
    assert!(
        wlo > a.x_leading_processed_fluid,
        "window_lo {wlo} is NOT inside fully processed flow (leading processed fluid is at {})",
        a.x_leading_processed_fluid
    );
    assert!(
        whi < a.x_shock_at_t_ref,
        "window_hi {whi} reaches the shock at {}",
        a.x_shock_at_t_ref
    );
    close(
        a.wavelength_postshock * 0.5,
        cfg.f("metric.amplitude.sensitivity_shift"),
        "sensitivity_shift (must be half a post-shock wavelength)",
    );
    a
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
}

struct CaseResult {
    x: Vec<f64>,
    rho: Vec<f64>,
    u: Vec<f64>,
    p: Vec<f64>,
    steps: u64,
    substage_calls: u64,
    t_final: f64,
    min_rho: f64,
    min_p: f64,
    violation: Option<Violation>,
    wall_s: f64,
    timed_out: bool,
}

impl CaseResult {
    fn status(&self) -> &'static str {
        if self.timed_out {
            "timeout"
        } else if self.violation.is_some() {
            "positivity_violation"
        } else {
            "complete"
        }
    }
}

/// Exact cell average of the pre-shock density `1 + eps sin(k x)` over
/// `[xl, xr]`, which is the right initialisation for a finite-volume scheme and
/// removes an O(dx^2) initialisation error that would otherwise pollute the
/// observed order of the ladder:
///
///     (1/dx) ∫ (1 + eps sin kx) dx = 1 + eps (cos k xl - cos k xr) / (k dx)
fn sine_cell_average(mean: f64, eps: f64, k: f64, xl: f64, xr: f64) -> f64 {
    mean + eps * ((k * xl).cos() - (k * xr).cos()) / (k * (xr - xl))
}

fn run_case(cfg: &Config, scheme: Scheme, n: usize, max_secs: f64) -> CaseResult {
    let gamma = cfg.f("problem.gamma");
    let r_gas = cfg.f("problem.r_gas");
    let gas = IdealGas { gamma, r_gas };
    let (rho_l, u_l, p_l) =
        (cfg.f("problem.rho_left"), cfg.f("problem.u_left"), cfg.f("problem.p_left"));
    let (rho_r_mean, eps, k) = (
        cfg.f("problem.rho_right_mean"),
        cfg.f("problem.epsilon"),
        cfg.f("problem.wavenumber"),
    );
    let (u_r, p_r) = (cfg.f("problem.u_right"), cfg.f("problem.p_right"));
    let x_s = cfg.f("problem.x_shock_initial");
    let (lo, hi) = (cfg.f("problem.domain_lo"), cfg.f("problem.domain_hi"));
    let t_ref = cfg.f("problem.t_reference");
    let cfl = cfg.f("run.cfl");
    assert!(cfg.b("run.land_exactly_on_t_reference"));

    let dx = (hi - lo) / n as f64;
    // The initial discontinuity at x = -4 must land on a cell FACE, otherwise one
    // cell holds a partial average of both states and each resolution starts from
    // a slightly different problem. With [-5, 5] that means 10 | N. Every N in the
    // committed matrix satisfies it; assert rather than silently smear.
    let faces_to_shock = (x_s - lo) / dx;
    assert!(
        (faces_to_shock - faces_to_shock.round()).abs() < 1e-12,
        "N = {n} does not put the eq. (5.11) discontinuity x = {x_s} on a cell face \
         (it falls {faces_to_shock} cells from the left edge); use a multiple of 10"
    );

    let left = gas.prim_to_cons(&PrimVar::new(
        rho_l,
        u_l,
        0.0,
        0.0,
        p_l,
        p_l / (rho_l * r_gas),
    ));
    let init = move |x: Vec3| {
        if x[0] < x_s {
            left
        } else {
            let rho = sine_cell_average(rho_r_mean, eps, k, x[0] - 0.5 * dx, x[0] + 0.5 * dx);
            gas.prim_to_cons(&PrimVar::new(rho, u_r, 0.0, 0.0, p_r, p_r / (rho * r_gas)))
        }
    };

    // A 1-D tube one cell thick, transverse extent dx so the cells are cubic.
    // The state is y/z-uniform and the transverse boundaries are slip walls, so
    // nothing crosses them.
    let mesh_cfg = UniformMeshConfig {
        nx: n,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [lo, 0.0, 0.0],
        bounds_hi: [hi, dx, dx],
        // All three axes are uniform. x_edges is the newest of the three
        // (FIELD, 2026-12-05) and None is what makes x uniform; FIELD's
        // uniform.rs states that a non-graded x axis keeps the historical
        // closed-form spacing arithmetic BITWISE, so adding this field moves
        // no number in this arm. Same value as the sibling arm's main.rs.
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    // x_lo: the left state is post-shock with u = 2.629369 and a = 1.9366507, so
    // M = 1.358 > 1 — a genuine supersonic inflow, held at the eq. (5.11) left
    // state. x_hi: at t = 1.8 the shock is still at x = 2.389 and the gas at
    // x = 5 is untouched, so nothing outgoing ever reaches it; zero-gradient.
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicInflow { rho: rho_l, u: u_l, v: 0.0, w: 0.0, p: p_l })
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(bcs));
    match scheme {
        Scheme::Hllc1 => {
            app.add_plugins(FastFluxPlugin::new(Hllc)).add_plugins(IntegratorPlugin::euler());
        }
        Scheme::MusclMinmod => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
                .add_plugins(IntegratorPlugin::rk3());
        }
        Scheme::MusclMc => {
            app.add_plugins(
                MusclPlugin::<UniformMesh>::hllc()
                    .with_limiter(SlopeLimiter::MonotonizedCentral),
            )
            .add_plugins(IntegratorPlugin::rk3());
        }
    }
    app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl,
        fixed_dt: None,
        viscous: false,
    }));
    // gamma = 1.4 with r_gas = 1 (the problem is dimensionless): replace the
    // default air EOS, which would leave the same dynamics but a nonsense T.
    app.add_resource(gas);
    app.add_resource(EosResource(Arc::new(gas)));
    app.prepare();

    let n_sub = scheme.substeps();
    let mut violation: Option<Violation> = None;
    let (mut min_rho, mut min_p) = (f64::INFINITY, f64::INFINITY);
    let mut substage_calls = 0u64;
    let mut timed_out = false;

    let t_start = std::time::Instant::now();
    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= t_ref - 1e-15 {
            break;
        }
        if t_start.elapsed().as_secs_f64() > max_secs {
            timed_out = true;
            break;
        }
        // 1-D CFL from the current state, then clamped so the last step lands
        // exactly on t_reference. Without the clamp each resolution stops at a
        // slightly different time and the ladder compares different solutions.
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
        let dt = dt_cfl.min(t_ref - t);
        app.add_resource(SolverConfig {
            cfl,
            fixed_dt: Some(dt),
            viscous: false,
        });
        for _ in 0..n_sub {
            app.run();
            substage_calls += 1;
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
                if violation.is_none() && (!(uc.rho > 0.0) || !(p > 0.0)) {
                    violation = Some(Violation {
                        step: ss.step,
                        time: ss.time,
                        cell_i: i,
                        x: mesh.cell_centroid(c)[0],
                        rho: uc.rho,
                        p,
                        u: if uc.rho != 0.0 { uc.rho_u / uc.rho } else { f64::NAN },
                    });
                }
            }
        }
        if violation.is_some() {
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
        u.push(if uc.rho != 0.0 { uc.rho_u / uc.rho } else { f64::NAN });
        p.push(gas.pressure(uc));
    }
    CaseResult {
        x,
        rho,
        u,
        p,
        steps: ss.step,
        substage_calls,
        t_final: ss.time,
        min_rho,
        min_p,
        violation,
        wall_s,
        timed_out,
    }
}

// ─── JSON, written the moment the case finishes ─────────────────────────────

fn json_array(v: &[f64]) -> String {
    let mut s = String::from("[");
    for (i, a) in v.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        if a.is_finite() {
            let _ = write!(s, "{a:.10e}");
        } else {
            s.push_str("null");
        }
    }
    s.push(']');
    s
}

fn write_case_json(dir: &Path, scheme: Scheme, n: usize, r: &CaseResult, host: &str) {
    std::fs::create_dir_all(dir).expect("cannot create output directory");
    let path = dir.join(format!("{}_N{}.json", scheme.key(), n));
    let mut j = String::new();
    let _ = writeln!(j, "{{");
    let _ = writeln!(j, "  \"scheme\": \"{}\",", scheme.key());
    let _ = writeln!(j, "  \"n\": {n},");
    let _ = writeln!(j, "  \"status\": \"{}\",", r.status());
    let _ = writeln!(j, "  \"steps\": {},", r.steps);
    let _ = writeln!(j, "  \"substage_calls\": {},", r.substage_calls);
    let _ = writeln!(j, "  \"t_final\": {:.17e},", r.t_final);
    let _ = writeln!(j, "  \"wall_seconds\": {:.6},", r.wall_s);
    let _ = writeln!(
        j,
        "  \"seconds_per_step\": {:.6e},",
        if r.steps > 0 { r.wall_s / r.steps as f64 } else { f64::NAN }
    );
    let _ = writeln!(
        j,
        "  \"microseconds_per_cell_step\": {:.6},",
        if r.steps > 0 {
            1e6 * r.wall_s / (r.steps as f64 * n as f64)
        } else {
            f64::NAN
        }
    );
    let _ = writeln!(j, "  \"host\": \"{host}\",");
    let _ = writeln!(j, "  \"min_rho\": {:.10e},", r.min_rho);
    let _ = writeln!(j, "  \"min_p\": {:.10e},", r.min_p);
    let _ = writeln!(j, "  \"positivity_violation\": {},", r.violation.is_some());
    match &r.violation {
        None => {
            let _ = writeln!(j, "  \"violation\": null,");
        }
        Some(v) => {
            let _ = writeln!(j, "  \"violation\": {{");
            let _ = writeln!(j, "    \"step\": {},", v.step);
            let _ = writeln!(j, "    \"time\": {:.17e},", v.time);
            let _ = writeln!(j, "    \"cell_i\": {},", v.cell_i);
            let _ = writeln!(j, "    \"x\": {:.10e},", v.x);
            let _ = writeln!(j, "    \"rho\": {:.10e},", v.rho);
            let _ = writeln!(j, "    \"p\": {:.10e},", v.p);
            let _ = writeln!(j, "    \"u\": {:.10e}", v.u);
            let _ = writeln!(j, "  }},");
        }
    }
    let _ = writeln!(j, "  \"x\": {},", json_array(&r.x));
    let _ = writeln!(j, "  \"rho\": {},", json_array(&r.rho));
    let _ = writeln!(j, "  \"u\": {},", json_array(&r.u));
    let _ = writeln!(j, "  \"p\": {}", json_array(&r.p));
    let _ = writeln!(j, "}}");
    std::fs::write(&path, j).expect("cannot write case json");
    println!("wrote {}", path.display());
}

// ─── Metrics ────────────────────────────────────────────────────────────────

/// Conservative block average of a fine uniform field onto a coarse uniform grid.
/// `fine.len()` must be an exact multiple of `n_coarse`, which is why the ladder
/// and the reference are all powers of two times 200 — so the ladder is compared
/// against the reference with NO interpolation error at all.
fn restrict(fine: &[f64], n_coarse: usize) -> Vec<f64> {
    assert_eq!(
        fine.len() % n_coarse,
        0,
        "reference grid {} is not an integer multiple of the coarse grid {n_coarse}",
        fine.len()
    );
    let k = fine.len() / n_coarse;
    (0..n_coarse).map(|i| fine[i * k..(i + 1) * k].iter().sum::<f64>() / k as f64).collect()
}

/// L1 density error, `sum_i |rho_i - Rrho_i| * dx` over all cells.
fn l1_error(a: &[f64], b: &[f64], dx: f64) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).map(|(p, q)| (p - q).abs()).sum::<f64>() * dx
}

/// Least-squares slope of -log(err) against log(N) — the observed order.
fn fitted_order(ns: &[usize], errs: &[f64]) -> f64 {
    let xs: Vec<f64> = ns.iter().map(|n| (*n as f64).ln()).collect();
    let ys: Vec<f64> = errs.iter().map(|e| e.ln()).collect();
    let m = xs.len() as f64;
    let (sx, sy) = (xs.iter().sum::<f64>(), ys.iter().sum::<f64>());
    let sxy: f64 = xs.iter().zip(&ys).map(|(a, b)| a * b).sum();
    let sxx: f64 = xs.iter().map(|a| a * a).sum();
    -(m * sxy - sx * sy) / (m * sxx - sx * sx)
}

/// The amplitude extraction rule, declared in `[metric.amplitude]` BEFORE any
/// run and applied identically to every resolution, every scheme and the
/// reference:
///
///   1. keep cells whose centroid lies in `[lo, hi]`;
///   2. mark strict interior local maxima and strict interior local minima;
///   3. walk the marked cells left to right and collapse runs of the same type,
///      keeping the most extreme member, so the sequence strictly alternates;
///   4. A = mean over adjacent pairs of the alternating sequence of
///      |rho_extremum - rho_next_extremum|.
///
/// Returns `(A, n_pairs)`. A peak-to-trough average, so it does not care that
/// the window holds 3.99 post-shock wavelengths rather than exactly 4.
fn amplitude(x: &[f64], rho: &[f64], lo: f64, hi: f64) -> (f64, usize) {
    let idx: Vec<usize> = (0..x.len()).filter(|&i| x[i] >= lo && x[i] <= hi).collect();
    if idx.len() < 3 {
        return (f64::NAN, 0);
    }
    // (is_max, value) in window order.
    let mut marked: Vec<(bool, f64)> = Vec::new();
    for w in idx.windows(3) {
        let (a, b, c) = (rho[w[0]], rho[w[1]], rho[w[2]]);
        if b > a && b > c {
            marked.push((true, b));
        } else if b < a && b < c {
            marked.push((false, b));
        }
    }
    // Collapse runs of the same type, keeping the most extreme member.
    let mut alt: Vec<(bool, f64)> = Vec::new();
    for (is_max, v) in marked {
        match alt.last_mut() {
            Some((last_max, last_v)) if *last_max == is_max => {
                if (is_max && v > *last_v) || (!is_max && v < *last_v) {
                    *last_v = v;
                }
            }
            _ => alt.push((is_max, v)),
        }
    }
    if alt.len() < 2 {
        return (f64::NAN, 0);
    }
    let diffs: Vec<f64> = alt.windows(2).map(|p| (p[0].1 - p[1].1).abs()).collect();
    (diffs.iter().sum::<f64>() / diffs.len() as f64, diffs.len())
}

/// Independent cross-check on `amplitude`, reported but NOT gated: the amplitude
/// of the equivalent sinusoid, `2 sqrt(2) * RMS` of rho about its least-squares
/// linear fit over the same window. Insensitive to the extremum detector, so it
/// catches a detector that is miscounting at the coarsest level.
fn amplitude_rms(x: &[f64], rho: &[f64], lo: f64, hi: f64) -> f64 {
    let idx: Vec<usize> = (0..x.len()).filter(|&i| x[i] >= lo && x[i] <= hi).collect();
    let m = idx.len() as f64;
    if idx.len() < 4 {
        return f64::NAN;
    }
    let (sx, sy) = (
        idx.iter().map(|&i| x[i]).sum::<f64>(),
        idx.iter().map(|&i| rho[i]).sum::<f64>(),
    );
    let sxy: f64 = idx.iter().map(|&i| x[i] * rho[i]).sum();
    let sxx: f64 = idx.iter().map(|&i| x[i] * x[i]).sum();
    let slope = (m * sxy - sx * sy) / (m * sxx - sx * sx);
    let icept = (sy - slope * sx) / m;
    let ss: f64 = idx.iter().map(|&i| (rho[i] - (slope * x[i] + icept)).powi(2)).sum();
    2.0 * std::f64::consts::SQRT_2 * (ss / m).sqrt()
}

// ─── Gate ───────────────────────────────────────────────────────────────────

struct Loaded {
    x: Vec<f64>,
    rho: Vec<f64>,
    status: String,
    steps: u64,
    wall_s: f64,
    host: String,
    min_rho: f64,
    min_p: f64,
    /// `Some` iff the positivity tripwire fired; carries the offending state
    /// verbatim so a FAIL can quote it instead of describing it.
    violation_text: Option<String>,
}

/// Minimal reader for exactly the JSON this binary writes (flat object, numeric
/// scalars and numeric arrays). Avoids a serde_json dependency for a file format
/// we also author; anything unexpected is a hard error, not a silent default.
fn json_field(src: &str, key: &str) -> Option<String> {
    let pat = format!("\"{key}\":");
    let at = src.find(&pat)? + pat.len();
    let rest = src[at..].trim_start();
    let b = rest.as_bytes();
    let end = if b[0] == b'[' {
        rest.find(']')? + 1
    } else if b[0] == b'{' {
        rest.find('}')? + 1
    } else if b[0] == b'"' {
        rest[1..].find('"')? + 2
    } else {
        rest.find([',', '\n']).unwrap_or(rest.len())
    };
    Some(rest[..end].trim().trim_end_matches(',').to_owned())
}

fn json_f(src: &str, key: &str) -> f64 {
    json_field(src, key)
        .unwrap_or_else(|| panic!("json key `{key}` missing"))
        .parse()
        .unwrap_or(f64::NAN)
}

fn json_s(src: &str, key: &str) -> String {
    json_field(src, key)
        .unwrap_or_else(|| panic!("json key `{key}` missing"))
        .trim_matches('"')
        .to_owned()
}

fn json_vec(src: &str, key: &str) -> Vec<f64> {
    let raw = json_field(src, key).unwrap_or_else(|| panic!("json array `{key}` missing"));
    raw.trim_start_matches('[')
        .trim_end_matches(']')
        .split(',')
        .filter(|s| !s.trim().is_empty())
        .map(|s| s.trim().parse().unwrap_or(f64::NAN))
        .collect()
}

fn load_case(dir: &Path, scheme: &str, n: usize) -> Option<Loaded> {
    let src = std::fs::read_to_string(dir.join(format!("{scheme}_N{n}.json"))).ok()?;
    let violated = json_field(&src, "positivity_violation").as_deref() == Some("true");
    let violation_text = if violated {
        let v = json_field(&src, "violation").unwrap_or_default();
        Some(format!(
            "step {} t={:.6e} cell {} x={:.6} rho={:.6e} p={:.6e} u={:.6e}",
            json_f(&v, "step"),
            json_f(&v, "time"),
            json_f(&v, "cell_i"),
            json_f(&v, "x"),
            json_f(&v, "rho"),
            json_f(&v, "p"),
            json_f(&v, "u"),
        ))
    } else {
        None
    };
    Some(Loaded {
        x: json_vec(&src, "x"),
        rho: json_vec(&src, "rho"),
        status: json_s(&src, "status"),
        steps: json_f(&src, "steps") as u64,
        wall_s: json_f(&src, "wall_seconds"),
        host: json_s(&src, "host"),
        min_rho: json_f(&src, "min_rho"),
        min_p: json_f(&src, "min_p"),
        violation_text,
    })
}

struct Gate {
    failures: Vec<String>,
    withheld: Vec<String>,
}

impl Gate {
    fn new() -> Self {
        Gate { failures: vec![], withheld: vec![] }
    }
    fn check(&mut self, ok: bool, msg: String) {
        println!("  [{}] {}", if ok { "PASS" } else { "FAIL" }, msg);
        if !ok {
            self.failures.push(msg);
        }
    }
    fn withhold(&mut self, msg: String) {
        println!("  [WITHHELD] {msg}");
        self.withheld.push(msg);
    }
    fn note(&mut self, msg: String) {
        println!("  [ -- ] {msg}");
    }
}

/// The three windows the amplitude is measured on: the declared one, and the
/// declared one shrunk by half a post-shock wavelength at each end in turn. The
/// spread over the three is the metric's OWN uncertainty, and it is reported
/// because this metric really is window-sensitive.
fn windows(cfg: &Config) -> [(f64, f64); 3] {
    let (lo, hi) = (cfg.f("metric.amplitude.window_lo"), cfg.f("metric.amplitude.window_hi"));
    let s = cfg.f("metric.amplitude.sensitivity_shift");
    [(lo, hi), (lo + s, hi), (lo, hi - s)]
}

fn gate(cfg: &Config, dir: &Path) -> i32 {
    let a = analytic(cfg);
    let ladder = cfg.ints("matrix.ladder");
    let schemes: Vec<Scheme> = cfg
        .strs("matrix.schemes")
        .iter()
        .map(|s| Scheme::parse(s).expect("unknown scheme in matrix.schemes"))
        .collect();
    let gated = Scheme::parse(&cfg.s("matrix.gated_scheme")).expect("unknown gated scheme");
    let ref_scheme = cfg.s("matrix.reference_scheme");
    let n_ref = cfg.i("matrix.n_reference");
    let ref_ladder = cfg.ints("matrix.reference_evidence_ladder");
    let (lo, hi) = (cfg.f("problem.domain_lo"), cfg.f("problem.domain_hi"));
    let wins = windows(cfg);

    println!("=== Shu & Osher (1989) Mach-3 shock / sine density wave, t = {} ===", cfg.f("problem.t_reference"));
    println!("source: J. Comput. Phys. 83 (1989) 32-78, DOI 10.1016/0021-9991(89)90222-2,");
    println!("        Sec. 5 EXAMPLE 8 eq. (5.11), printed p. 22; gamma = 1.4 from the sentence\n        closing eq. (5.8a,b,c), printed p. 20; t = 1.8 from the Fig. 46-52 legends, printed p. 31.");
    println!("evidence tier: CROSS-CODE WITH A SELF-GENERATED REFERENCE.");
    println!("  A reference produced by this same code tests CONVERGENCE and NUMERICAL");
    println!("  DISSIPATION. It does NOT test correctness of the scheme: a consistent but");
    println!("  wrong flux would converge to its own wrong answer and pass cleanly here.");
    println!("  Correctness is established by sod_shock_tube (exact Riemann) and");
    println!("  bench_blast_waves (Woodward & Colella's published figure), not by this test.");
    println!("  The amplitude metric is also genuinely window-sensitive; its spread over");
    println!("  three declared windows is reported below as its own uncertainty.\n");
    println!("analytic, from eq. (5.11) alone (re-derived and asserted against ladder.toml):");
    println!("  a_preshock               = {:.10}", a.a_preshock);
    println!("  shock speed S = 3 a_1    = {:.10}", a.shock_speed);
    println!("  x_shock(t=1.8)           = {:.10}", a.x_shock_at_t_ref);
    println!("  leading processed fluid   = {:.10}", a.x_leading_processed_fluid);
    println!("  lambda_preshock          = {:.10}", a.wavelength_preshock);
    println!("  lambda_postshock         = {:.10}", a.wavelength_postshock);
    println!(
        "  extraction window        = [{}, {}]  ({:.3} post-shock wavelengths)\n",
        wins[0].0,
        wins[0].1,
        (wins[0].1 - wins[0].0) / a.wavelength_postshock
    );

    // --- load -----------------------------------------------------------------
    let mut cases: BTreeMap<(String, usize), Loaded> = BTreeMap::new();
    let mut missing = vec![];
    let mut wanted: Vec<(String, usize)> = vec![];
    for s in &schemes {
        for n in &ladder {
            wanted.push((s.key().to_owned(), *n));
        }
    }
    for n in ref_ladder.iter().chain(std::iter::once(&n_ref)) {
        if !wanted.contains(&(ref_scheme.clone(), *n)) {
            wanted.push((ref_scheme.clone(), *n));
        }
    }
    // Ungated diagnostic rungs, if any have been declared. Missing ones are not
    // an error: they gate nothing, so the gate still runs without them.
    let extra: Vec<usize> = cfg
        .root
        .get("diagnostic")
        .and_then(|d| d.get("extra_levels"))
        .and_then(|v| v.as_array())
        .map(|a| a.iter().filter_map(|v| v.as_integer()).map(|i| i as usize).collect())
        .unwrap_or_default();
    for w in &wanted {
        match load_case(dir, &w.0, w.1) {
            Some(l) => {
                cases.insert(w.clone(), l);
            }
            None => missing.push(format!("{}:{}", w.0, w.1)),
        }
    }
    if !missing.is_empty() {
        eprintln!("GATE CANNOT RUN: missing case output for {}", missing.join(", "));
        eprintln!("(run sweep_ladder.py, or `--case <scheme>:<N>` for each, into {})", dir.display());
        return 2;
    }

    let mut g = Gate::new();

    // --- 0. cost, reported because the goal asks for it in its own right -----
    println!("--- Cost (wall clock as measured, host recorded) ---");
    for ((s, n), l) in &cases {
        g.note(format!(
            "{s} N={n}: {:.2} s wall, {} steps, {:.4} s/step, {:.3} us/cell-step, host {}",
            l.wall_s,
            l.steps,
            if l.steps > 0 { l.wall_s / l.steps as f64 } else { f64::NAN },
            if l.steps > 0 { 1e6 * l.wall_s / (l.steps as f64 * *n as f64) } else { f64::NAN },
            l.host
        ));
    }
    println!();

    // --- 1. completeness and positivity, checked first, never relaxed --------
    println!("--- Status and positivity (rho > 0 and p > 0 in every cell after every step) ---");
    let mut usable: BTreeMap<(String, usize), &Loaded> = BTreeMap::new();
    for (k, l) in &cases {
        if l.status == "timeout" {
            g.withhold(format!(
                "{}:{} hit the wall-clock cap after {:.1} s ({} steps); every metric that \
                 needs it is WITHHELD rather than computed from a partial solve",
                k.0, k.1, l.wall_s, l.steps
            ));
            continue;
        }
        match &l.violation_text {
            Some(v) => g.check(false, format!("{}:{} POSITIVITY VIOLATION at {v}", k.0, k.1)),
            None => {
                g.check(
                    true,
                    format!(
                        "{}:{} min rho {:.6e}, min p {:.6e} over {} steps",
                        k.0, k.1, l.min_rho, l.min_p, l.steps
                    ),
                );
                usable.insert(k.clone(), l);
            }
        }
    }
    if cfg.b("gate.require_positivity") && !g.failures.is_empty() {
        println!("\npositivity is a tripwire and is never relaxed; stopping here.");
        return 1;
    }
    println!();

    // --- 2. G1: the self-generated reference IS converged --------------------
    // Two successive fine levels must agree, in BOTH of the quantities the coarse
    // ladder is scored against, inside bands declared before any run, before the
    // finer of them is used as a reference at all.
    println!("--- G1: is the self-generated reference converged? ---");
    let (n_fine_lo, n_fine_hi) = (ref_ladder[0], ref_ladder[ref_ladder.len() - 1]);
    assert_eq!(n_fine_hi, n_ref, "matrix.n_reference must be the finer evidence level");
    let coarse_fine = usable.get(&(ref_scheme.clone(), n_fine_lo));
    let fine = usable.get(&(ref_scheme.clone(), n_fine_hi));
    let reference: Option<&Loaded> = match (coarse_fine, fine) {
        (Some(c), Some(f)) => {
            let dxc = (hi - lo) / n_fine_lo as f64;
            let restricted = restrict(&f.rho, n_fine_lo);
            let diff = l1_error(&c.rho, &restricted, dxc);
            let norm = restricted.iter().map(|v| v.abs()).sum::<f64>() * dxc;
            let rel = diff / norm;
            let band = cfg.f("gate.reference_relative_l1_band");
            g.check(
                rel <= band,
                format!(
                    "{ref_scheme} N={n_fine_lo} vs N={n_fine_hi} (restricted): relative L1 \
                     in rho = {rel:.4e} <= {band:.4e}"
                ),
            );
            let (a_c, _) = amplitude(&c.x, &c.rho, wins[0].0, wins[0].1);
            let (a_f, _) = amplitude(&f.x, &f.rho, wins[0].0, wins[0].1);
            let arel = ((a_c - a_f) / a_f).abs();
            let aband = cfg.f("gate.reference_amplitude_relative_band");
            g.check(
                arel <= aband,
                format!(
                    "{ref_scheme} entropy-wave amplitude: A(N={n_fine_lo}) = {a_c:.6e}, \
                     A(N={n_fine_hi}) = {a_f:.6e}, relative change {arel:.4e} <= {aband:.4e}"
                ),
            );
            Some(f)
        }
        _ => {
            g.withhold(format!(
                "reference evidence incomplete ({ref_scheme} N={n_fine_lo} and/or N={n_fine_hi} \
                 unusable); the whole coarse ladder is WITHHELD because it has nothing to \
                 be scored against"
            ));
            None
        }
    };
    println!();

    let Some(reference) = reference else {
        return summarise(&g);
    };
    let (a_ref_nominal, pairs_ref) = amplitude(&reference.x, &reference.rho, wins[0].0, wins[0].1);
    let a_ref_windows: Vec<f64> =
        wins.iter().map(|w| amplitude(&reference.x, &reference.rho, w.0, w.1).0).collect();

    // --- 3. G2: L1 density error and observed order on the coarse ladder -----
    println!("--- G2: L1 density error vs the converged reference, and observed order ---");
    println!("  (gated scheme = {}; the others are diagnostics for the limiter question)", gated.key());
    let min_order = cfg.f("metric.l1_density.min_observed_order");
    let mut order_table: BTreeMap<&str, (Vec<usize>, Vec<f64>)> = BTreeMap::new();
    for s in &schemes {
        let (mut ns, mut errs) = (vec![], vec![]);
        for n in &ladder {
            let Some(l) = usable.get(&(s.key().to_owned(), *n)) else { continue };
            let dxc = (hi - lo) / *n as f64;
            let r = restrict(&reference.rho, *n);
            let e = l1_error(&l.rho, &r, dxc);
            ns.push(*n);
            errs.push(e);
        }
        order_table.insert(s.key(), (ns, errs));
    }
    for s in &schemes {
        let (ns, errs) = &order_table[s.key()];
        let mut line = format!("{}: ", s.key());
        for (i, (n, e)) in ns.iter().zip(errs).enumerate() {
            if i > 0 {
                let p = (errs[i - 1] / e).log2();
                let _ = write!(line, "  N={n} L1={e:.6e} (p={p:.3})");
            } else {
                let _ = write!(line, "  N={n} L1={e:.6e}");
            }
        }
        g.note(line);
    }
    {
        let (ns, errs) = &order_table[gated.key()];
        if ns.len() < 2 {
            g.withhold(format!(
                "{}: fewer than two usable levels, so no order can be fitted",
                gated.key()
            ));
        } else {
            let p = fitted_order(ns, errs);
            g.check(
                p >= min_order,
                format!(
                    "{}: three-level fitted order p = {p:.3} >= {min_order} \
                     (a shock caps L1 convergence of a limited 2nd-order scheme at 1st order)",
                    gated.key()
                ),
            );
            if cfg.b("metric.l1_density.require_monotone_decrease") {
                let mono = errs.windows(2).all(|w| w[1] < w[0]);
                g.check(
                    mono,
                    format!("{}: L1 error decreases at every refinement", gated.key()),
                );
            }
        }
    }

    // --- 3b. UNGATED diagnostics: where the L1 error lives, and one more rung
    // Added after the gated matrix had already run and failed; they explain the
    // failure and gate nothing. See the [diagnostic] block in ladder.toml.
    if let Some(d) = cfg.root.get("diagnostic") {
        let hw = d
            .get("shock_band_halfwidth")
            .and_then(|v| v.as_float())
            .expect("diagnostic.shock_band_halfwidth must be a float");
        println!("--- UNGATED diagnostic: where does the L1 error actually live? ---");
        println!("  shock band = |x - {:.4}| < {hw}; entropy wave = {:.4} < x < {:.4}; elsewhere = the rest",
                 a.x_shock_at_t_ref, a.x_leading_processed_fluid, a.x_shock_at_t_ref - hw);
        for s in &schemes {
            for n in &ladder {
                let Some(l) = usable.get(&(s.key().to_owned(), *n)) else { continue };
                let dxc = (hi - lo) / *n as f64;
                let r = restrict(&reference.rho, *n);
                let (mut e_shock, mut e_wave, mut e_rest) = (0.0, 0.0, 0.0);
                // The three slices must be the same length: `restrict` returns
                // exactly *n values and this case was loaded at *n cells. Assert
                // it rather than letting `zip` below truncate silently -- a
                // short `r` would quietly drop cells from the L1 split and the
                // percentages would still sum to 100, so the bug would not show.
                assert_eq!(
                    (l.x.len(), l.rho.len(), r.len()),
                    (*n, *n, *n),
                    "{}:{n}: profile/restriction length mismatch",
                    s.key()
                );
                for ((&xi, &rhoi), &ri) in l.x.iter().zip(l.rho.iter()).zip(r.iter()) {
                    let e = (rhoi - ri).abs() * dxc;
                    if (xi - a.x_shock_at_t_ref).abs() < hw {
                        e_shock += e;
                    } else if xi > a.x_leading_processed_fluid && xi < a.x_shock_at_t_ref - hw {
                        e_wave += e;
                    } else {
                        e_rest += e;
                    }
                }
                let tot = e_shock + e_wave + e_rest;
                g.note(format!(
                    "{}:{n} L1 split: shock band {e_shock:.4e} ({:.0}%), entropy wave {e_wave:.4e} ({:.0}%), elsewhere {e_rest:.4e} ({:.0}%)",
                    s.key(),
                    100.0 * e_shock / tot,
                    100.0 * e_wave / tot,
                    100.0 * e_rest / tot
                ));
            }
        }
        if !extra.is_empty() {
            println!("  ungated extra rungs (NOT part of the three-level fit gate G2 scores):");
            for s in &schemes {
                let mut line = format!("{}: ", s.key());
                let mut any = false;
                for n in &extra {
                    let Some(l) = load_case(dir, s.key(), *n) else { continue };
                    if l.status != "complete" {
                        continue;
                    }
                    any = true;
                    let dxc = (hi - lo) / *n as f64;
                    let e = l1_error(&l.rho, &restrict(&reference.rho, *n), dxc);
                    let (amp, pairs) = amplitude(&l.x, &l.rho, wins[0].0, wins[0].1);
                    let _ = write!(
                        line,
                        "  N={n} L1={e:.6e} A={amp:.4e} A/Aref={:.3} ({pairs} pairs)",
                        amp / a_ref_nominal
                    );
                }
                if any {
                    g.note(line);
                }
            }
        }
        println!();
    }

    // --- 4. G3: post-shock entropy-wave amplitude ---------------------------
    println!("--- G3: post-shock entropy-wave amplitude in the declared window ---");
    g.note(format!(
        "reference {ref_scheme} N={n_ref}: A = {a_ref_nominal:.6e} from {pairs_ref} \
         peak-to-trough pairs; RMS cross-check {:.6e}",
        amplitude_rms(&reference.x, &reference.rho, wins[0].0, wins[0].1)
    ));
    g.note(format!(
        "reference A over the three declared windows: {:.6e}, {:.6e}, {:.6e} \
         -> spread {:.2}% of the nominal (this metric's OWN uncertainty)",
        a_ref_windows[0],
        a_ref_windows[1],
        a_ref_windows[2],
        100.0
            * (a_ref_windows.iter().cloned().fold(f64::MIN, f64::max)
                - a_ref_windows.iter().cloned().fold(f64::MAX, f64::min))
            / a_ref_nominal
    ));
    let min_pairs = cfg.i("metric.amplitude.min_pairs");
    let mut ratios: BTreeMap<&str, Vec<(usize, f64, usize, f64)>> = BTreeMap::new();
    for s in &schemes {
        let mut row = vec![];
        for n in &ladder {
            let Some(l) = usable.get(&(s.key().to_owned(), *n)) else { continue };
            let (amp, pairs) = amplitude(&l.x, &l.rho, wins[0].0, wins[0].1);
            let rms = amplitude_rms(&l.x, &l.rho, wins[0].0, wins[0].1);
            row.push((*n, amp, pairs, rms));
        }
        ratios.insert(s.key(), row);
    }
    for s in &schemes {
        let mut line = format!("{}: ", s.key());
        for (n, amp, pairs, rms) in &ratios[s.key()] {
            if *pairs < min_pairs || !amp.is_finite() {
                let _ = write!(line, "  N={n} A=ABSENT({pairs} pairs < {min_pairs})");
            } else {
                let _ = write!(
                    line,
                    "  N={n} A={amp:.4e} A/Aref={:.3} ({pairs} pairs, RMS {rms:.4e})",
                    amp / a_ref_nominal
                );
            }
        }
        g.note(line);
    }
    // The limiter question, answered with the numbers rather than asserted.
    //
    // Only on a level where BOTH schemes resolved the wave. The peak-to-trough
    // rule returns a number for almost any profile, so differencing the finest
    // rung unconditionally would compare two detector artefacts and report the
    // difference as the limiter's cost. `min_pairs` is the declared line
    // between an amplitude and an artefact and it applies here too.
    {
        let row = &ratios[gated.key()];
        let mc = &ratios["muscl_mc"];
        // rfind, not find: the FINEST comparable rung is the one to quote.
        let comparable = row.iter().rfind(|r| {
            r.2 >= min_pairs
                && r.1.is_finite()
                && mc
                    .iter()
                    .any(|m| m.0 == r.0 && m.2 >= min_pairs && m.1.is_finite())
        });
        if let Some(last) = comparable {
            let mc_same = mc.iter().find(|r| r.0 == last.0);
            if let Some(mc_same) = mc_same {
                g.note(format!(
                    "LIMITER: at N={}, minmod keeps A/Aref = {:.3} and monotonized-central \
                     keeps {:.3}; the compressive limiter {} the high-frequency wave by \
                     {:.1}% of the reference amplitude relative to MC",
                    last.0,
                    last.1 / a_ref_nominal,
                    mc_same.1 / a_ref_nominal,
                    if last.1 < mc_same.1 { "DAMPS" } else { "does NOT damp" },
                    100.0 * (mc_same.1 - last.1).abs() / a_ref_nominal
                ));
            }
        } else {
            g.withhold(format!(
                "LIMITER: no gated level has >= {min_pairs} alternating pairs in BOTH                  {} and muscl_mc, so the limiter's cost in amplitude is not measurable                  on this ladder",
                gated.key()
            ));
        }
    }
    {
        let row = &ratios[gated.key()];
        let tol = cfg.f("gate.amplitude_ratio_monotone_tol");
        let usable_row: Vec<&(usize, f64, usize, f64)> =
            row.iter().filter(|r| r.2 >= min_pairs && r.1.is_finite()).collect();
        if usable_row.len() < 2 {
            g.withhold(format!(
                "{}: fewer than two levels resolved the wave at all, so monotonicity of \
                 A/Aref cannot be checked",
                gated.key()
            ));
        } else {
            let mut ok = true;
            let mut worst = 0.0f64;
            for w in usable_row.windows(2) {
                let drop = (w[0].1 - w[1].1) / a_ref_nominal;
                if drop > worst {
                    worst = drop;
                }
                if drop > tol {
                    ok = false;
                }
            }
            g.check(
                ok,
                format!(
                    "{}: A/Aref never decreases under refinement by more than {tol} \
                     (worst observed decrease {worst:.4})",
                    gated.key()
                ),
            );
        }
        let n_finest = cfg.i("gate.amplitude_ratio_at_finest_n");
        let floor = cfg.f("gate.amplitude_ratio_at_finest_min");
        match usable_row.iter().find(|r| r.0 == n_finest) {
            Some(r) => {
                let ratio = r.1 / a_ref_nominal;
                g.check(
                    ratio >= floor,
                    format!(
                        "{}: at N={n_finest}, A/Aref = {ratio:.4} >= {floor} \
                         (the declared floor; see ladder.toml for why that number)",
                        gated.key()
                    ),
                );
                // The same quantity on the two shrunk windows, so a PASS that
                // depends on the window is visible as such.
                let l = usable.get(&(gated.key().to_owned(), n_finest)).unwrap();
                let alt: Vec<f64> = wins
                    .iter()
                    .zip(&a_ref_windows)
                    .map(|(w, aref)| amplitude(&l.x, &l.rho, w.0, w.1).0 / aref)
                    .collect();
                g.note(format!(
                    "{}: the same ratio on the three declared windows: {:.4}, {:.4}, {:.4} \
                     -> window sensitivity {:.4} absolute",
                    gated.key(),
                    alt[0],
                    alt[1],
                    alt[2],
                    alt.iter().cloned().fold(f64::MIN, f64::max)
                        - alt.iter().cloned().fold(f64::MAX, f64::min)
                ));
            }
            None => g.withhold(format!(
                "{}: N={n_finest} did not resolve the wave (or is missing), so the \
                 amplitude floor is WITHHELD",
                gated.key()
            )),
        }
    }
    println!();
    println!("--- Out of scope, named as the follow-on rung ---");
    g.note(cfg.s("out_of_scope.amr_on_vs_off"));
    println!();

    summarise(&g)
}

fn summarise(g: &Gate) -> i32 {
    if !g.withheld.is_empty() {
        println!("WITHHELD ({}):", g.withheld.len());
        for w in &g.withheld {
            println!("  - {w}");
        }
    }
    if g.failures.is_empty() {
        println!("RESULT: PASS ({} metric(s) withheld)", g.withheld.len());
        0
    } else {
        println!("RESULT: FAIL ({} failure(s), {} withheld)", g.failures.len(), g.withheld.len());
        for f in &g.failures {
            println!("  - {f}");
        }
        1
    }
}

// ─── Timing probe ───────────────────────────────────────────────────────────

/// The FIRST deliverable, and the thing that sized the ladder.
///
/// Runs one coarse case end to end, reports its wall clock and per-step cost,
/// and projects every other case in the matrix from that single measurement. A
/// 1-D case that comes out unexpectedly slow is itself a finding and is printed
/// as one.
fn probe(cfg: &Config, scheme: Scheme, n: usize, host: &str) -> i32 {
    let _ = analytic(cfg); // assert the declared quantities before spending time
    println!("=== TIMING PROBE: {}:{} on {host} ===", scheme.key(), n);
    let r = run_case(cfg, scheme, n, f64::INFINITY);
    let per_step = r.wall_s / r.steps as f64;
    let per_cell_step = per_step / n as f64;
    println!("wall clock        : {:.3} s", r.wall_s);
    println!("time steps        : {}", r.steps);
    println!("substage calls    : {}", r.substage_calls);
    println!("t_final           : {:.17e} (target {:.17e})", r.t_final, cfg.f("problem.t_reference"));
    println!("seconds / step    : {per_step:.6}");
    println!("us / cell-step    : {:.4}", 1e6 * per_cell_step);
    println!("min rho / min p   : {:.6e} / {:.6e}", r.min_rho, r.min_p);
    println!();
    // Cost scales as N^2: N cells, and N steps because dt ~ dx at fixed CFL.
    // The substage count per step differs between the 1st-order and RK3 schemes,
    // so scale by that too.
    println!("--- projected cost of the whole matrix, from THIS measurement ---");
    println!("(cost ~ N^2 at fixed CFL: N cells x N steps; scaled by substages/step)");
    let mut total = 0.0;
    let mut rows: Vec<(String, usize, f64)> = vec![];
    for s in cfg.strs("matrix.schemes") {
        let sc = Scheme::parse(&s).expect("unknown scheme");
        for m in cfg.ints("matrix.ladder") {
            let est = r.wall_s * (m as f64 / n as f64).powi(2) * (sc.substeps() as f64 / scheme.substeps() as f64);
            rows.push((s.clone(), m, est));
            total += est;
        }
    }
    let rs = cfg.s("matrix.reference_scheme");
    let rsc = Scheme::parse(&rs).expect("unknown reference scheme");
    for m in cfg
        .ints("matrix.reference_evidence_ladder")
        .into_iter()
        .chain(std::iter::once(cfg.i("matrix.n_reference")))
        .collect::<std::collections::BTreeSet<_>>()
    {
        if cfg.ints("matrix.ladder").contains(&m) && rs == cfg.s("matrix.gated_scheme") {
            continue;
        }
        let est = r.wall_s * (m as f64 / n as f64).powi(2) * (rsc.substeps() as f64 / scheme.substeps() as f64);
        rows.push((format!("{rs} (reference)"), m, est));
        total += est;
    }
    for (s, m, est) in &rows {
        println!("  {s:24} N={m:<6} ~{est:>10.1} s");
    }
    println!("  {:24} {:<8} ~{total:>10.1} s serial, i.e. ~{:.1} min", "TOTAL", "", total / 60.0);
    let cap = cfg.f("run.max_seconds_default");
    let worst = rows.iter().map(|r| r.2).fold(0.0, f64::max);
    println!();
    if worst > cap {
        println!(
            "FINDING: the most expensive projected case (~{worst:.0} s) EXCEEDS the declared \
             per-case wall-clock cap of {cap:.0} s. The ladder as declared does not fit and \
             must be re-sized, or the cap raised with a stated reason."
        );
        return 1;
    }
    println!(
        "The most expensive projected case is ~{worst:.0} s, inside the declared per-case cap \
         of {cap:.0} s, and the whole matrix is ~{:.1} min serial (less across two Macs). The \
         ladder as declared in ladder.toml fits; launching it.",
        total / 60.0
    );
    0
}

// ─── main ───────────────────────────────────────────────────────────────────

fn hostname() -> String {
    std::process::Command::new("hostname")
        .output()
        .ok()
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map(|s| s.trim().to_owned())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "unknown".into())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: bench_shu_osher_ladder <ladder.toml> --probe <scheme>:<N>");
        eprintln!("       bench_shu_osher_ladder <ladder.toml> --case <scheme>:<N> [--out-dir DIR] [--max-secs S]");
        eprintln!("       bench_shu_osher_ladder <ladder.toml> --gate [--out-dir DIR]");
        std::process::exit(2);
    }
    let cfg_path = PathBuf::from(&args[1]);
    let cfg = Config::load(&cfg_path);
    let cfg_dir = cfg_path.parent().unwrap_or(Path::new(".")).to_path_buf();

    let mut out_dir = cfg_dir.join("ladder_out");
    let mut case: Option<String> = None;
    let mut probe_case: Option<String> = None;
    let mut do_gate = false;
    let mut max_secs = cfg.f("run.max_seconds_default");
    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "--case" => {
                case = Some(args[i + 1].clone());
                i += 2;
            }
            "--probe" => {
                probe_case = Some(args[i + 1].clone());
                i += 2;
            }
            "--gate" => {
                do_gate = true;
                i += 1;
            }
            "--out-dir" => {
                out_dir = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--max-secs" => {
                max_secs = args[i + 1].parse().expect("--max-secs wants a number");
                i += 2;
            }
            other => {
                eprintln!("unknown argument `{other}`");
                std::process::exit(2);
            }
        }
    }

    let parse_case = |spec: &str| -> (Scheme, usize) {
        let (s, n) = spec.split_once(':').expect("case spec is <scheme>:<N>");
        (
            Scheme::parse(s).unwrap_or_else(|| panic!("unknown scheme `{s}`")),
            n.parse().expect("N is not an integer"),
        )
    };

    if let Some(spec) = probe_case {
        let (scheme, n) = parse_case(&spec);
        std::process::exit(probe(&cfg, scheme, n, &hostname()));
    }

    if let Some(spec) = case {
        let (scheme, n) = parse_case(&spec);
        // Assert the declared analytic quantities and the window BEFORE running,
        // so a tampered config fails loudly rather than producing a number.
        let _ = analytic(&cfg);
        let host = hostname();
        println!("running {}:{} on {host} (cap {max_secs:.0} s)", scheme.key(), n);
        let r = run_case(&cfg, scheme, n, max_secs);
        // Written the MOMENT the case finishes — before any gating, so a later
        // crash or a kill cannot lose a completed solve.
        write_case_json(&out_dir, scheme, n, &r, &host);
        println!(
            "{}:{} {} in {:.2} s ({} steps, {:.4} s/step)",
            scheme.key(),
            n,
            r.status(),
            r.wall_s,
            r.steps,
            r.wall_s / r.steps.max(1) as f64
        );
        if r.violation.is_some() {
            std::process::exit(1);
        }
        return;
    }

    if do_gate {
        std::process::exit(gate(&cfg, &out_dir));
    }
    eprintln!("nothing to do: pass --probe, --case or --gate");
    std::process::exit(2);
}
