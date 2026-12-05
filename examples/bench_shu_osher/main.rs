//! VALIDATION: Shu & Osher (1989) Example 8 — a Mach 3 shock advancing into a
//! sinusoidally perturbed density field ("shock / entropy-wave interaction").
//!
//! Evidence tier: **T1**. The post-shock entropy wave's amplitude and phase are
//! gated, on a four-rung refinement ladder (N = 200/400/800/1600), against an
//! INDEPENDENT third-order ENO reference — `examples/bench_shu_osher/
//! eno3_reference.rs`, a separate binary that links none of the crates under
//! test. The first landing of this benchmark compared the gated run against a
//! fine grid *this same binary* produced, so its wave gates could not fail for
//! the right reason; that self-reference is retained only to keep the
//! calibration number reproducible and is no longer any gate's denominator.
//! README §6 says exactly what the new reference does and does not prove.
//!
//! The shock position, the consistency of the paper's initial state, and the
//! exact stationarity of the pre-shock field are gated against closed-form
//! Rankine-Hugoniot relations, for the solver under test AND for the reference.
//!
//! Problem statement, domain, output time and gamma are read out of the primary
//! source — Shu, C.-W. and Osher, S., "Efficient Implementation of Essentially
//! Non-Oscillatory Shock Capturing Schemes, II", ICASE Report No. 88-24 /
//! NASA CR-181656, April 1988 (published as J. Comput. Phys. 83(1):32-78, 1989,
//! DOI 10.1016/0021-9991(89)90222-2), eq. (5.11) on printed p. 22 and the
//! Figure 46-52 captions on printed p. 31 — and not out of the fleet's
//! benchmarks.csv. The one number that does NOT come from the paper's text is
//! the perturbation amplitude: the text says eps = 0.1 and the paper's own
//! Figure 46 shows eps = 0.2. `reference/digitize_fig46.py` measures the figure;
//! config.toml and README §2 record the discrepancy and the choice. The journal
//! pagination above is UNCONFIRMED — see README §2.
//!
//! Modes:
//!
//!   bench_shu_osher <config.toml> --case <arm>:<N> [--out-dir D] [--max-secs S]
//!       Runs one case of the paper's Example 8 and writes D/<arm>_N<N>.csv
//!       (x,rho,u,p per cell) and D/<arm>_N<N>.json (run metadata, positivity
//!       record, stop reason). `<arm>` is one of `muscl_minmod` (the scheme
//!       under test; `muscl_rk3` is accepted as its historical alias and names
//!       the same files the first landing committed), `muscl_mc` or
//!       `first_order`. Writes NO verdict. A run that hits the wall-clock cap
//!       stops where it is, writes nothing, records
//!       stop_reason = "wall_clock_cap" and exits 3, so a truncated rung can
//!       only ever report INCOMPLETE.
//!
//!   bench_shu_osher <config.toml> --advect <arm>:<cells> [--out-dir D] [--max-secs S]
//!       The shock-free ageing control: the already-processed post-shock
//!       entropy wave advected on a periodic domain of exactly four
//!       wavelengths, at the same points per wavelength as a ladder rung, with
//!       no shock anywhere in the problem. Writes D/advect_<arm>_C<cells>.json
//!       with the fitted amplitude at each declared snapshot time, and a .csv
//!       of the final state. No verdict.
//!
//!   bench_shu_osher <config.toml> --reduce [--out-dir D] [--ref-dir R]
//!       Block-averages the independent ENO reference onto every ladder rung,
//!       copies every case, arm and control in beside it, and (if a fine
//!       self-reference run is present) reproduces the legacy self-reference
//!       averages too, so R/ alone is enough to re-derive every verdict on any
//!       box.
//!
//!   bench_shu_osher <config.toml> --gate [--ref-dir R]
//!       Applies every band declared in the config, prints the table with
//!       PASS/FAIL per rung, and exits non-zero if anything is FAIL or
//!       INCOMPLETE.
//!
//! Every case is independent, which is the point: `sweep.py` launches them
//! across the two Mac minis at once and then reduces and gates.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use cfd_boundary::{
    BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin, SupersonicInflow,
    SupersonicOutflow,
};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, PositivityTripwire,
    PositivityTripwirePlugin, SlopeLimiter, SolverConfig, SolverPlugin, SolverState, Violation,
};
use cfd_state::{CfdState, PrimVar};
use field_core::BoundarySide;
use test_cfd::prelude::*;
use toml::Value;

// ─── Config ─────────────────────────────────────────────────────────────────

struct Config {
    root: Value,
}

impl Config {
    fn load(path: &Path) -> Self {
        let text = std::fs::read_to_string(path)
            .unwrap_or_else(|e| panic!("cannot read config {}: {e}", path.display()));
        Config { root: text.parse::<Value>().expect("config.toml is not valid TOML") }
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
        let v = self.at(dotted);
        v.as_float()
            .or_else(|| v.as_integer().map(|i| i as f64))
            .unwrap_or_else(|| panic!("config key `{dotted}` is not a number"))
    }
    fn i(&self, dotted: &str) -> usize {
        self.at(dotted).as_integer().unwrap_or_else(|| panic!("`{dotted}` is not an integer"))
            as usize
    }
    fn b(&self, dotted: &str) -> bool {
        self.at(dotted).as_bool().unwrap_or_else(|| panic!("`{dotted}` is not a bool"))
    }
}

// ─── The problem, and everything the exact jump relations give us ───────────

/// Every quantity the gates need that follows in closed form from the paper's
/// statement of the problem. Nothing here is measured; nothing here is fitted.
#[derive(Clone, Copy, Debug)]
struct Exact {
    gamma: f64,
    /// Pre-shock mean state (the paper's right state with eps = 0).
    rho1: f64,
    p1: f64,
    /// Perturbation of the pre-shock density, rho = rho1 + eps*sin(k_up*x).
    eps: f64,
    k_up: f64,
    /// Shock Mach number (the paper's "Mach = 3").
    mach: f64,
    /// Exact Rankine-Hugoniot post-shock state and shock speed.
    rho2: f64,
    u2: f64,
    p2: f64,
    s: f64,
    /// Post-shock sound speed and the speed of the backward-running acoustic
    /// wave train the shock leaves behind it.
    a2: f64,
    c_a: f64,
    /// Post-shock ENTROPY wavenumber: the upstream wave is compressed by exactly
    /// the density ratio as it is swallowed, so k2 = k_up * rho2/rho1.
    k2: f64,
    /// Post-shock ACOUSTIC wavenumber. The shock emits both families at the same
    /// temporal period T = lambda_up/s; a train emitted by a source moving at s
    /// and travelling at c has wavelength |c - s|*T, hence k = k_up*s/(s - c).
    /// With c = u2 this reproduces k2, which is the check that the two agree.
    /// See README §6.
    k_a: f64,
    x0: f64,
    t_ref: f64,
}

impl Exact {
    fn new(cfg: &Config) -> Self {
        let gamma = cfg.f("problem.gamma");
        let rho1 = cfg.f("problem.rho_right_mean");
        let p1 = cfg.f("problem.p_right");
        let u1 = cfg.f("problem.u_right");
        assert_eq!(u1, 0.0, "the exact relations below assume the paper's u = 0 ahead of the shock");
        let eps = cfg.f("problem.rho_right_eps");
        let k_up = cfg.f("problem.rho_right_k");
        let mach = cfg.f("problem.shock_mach");

        // Exact normal-shock relations for a shock of Mach number `mach` running
        // to the right into the quiescent state (rho1, 0, p1).
        let a1 = (gamma * p1 / rho1).sqrt();
        let s = mach * a1;
        let m2 = mach * mach;
        let rho2 = rho1 * ((gamma + 1.0) * m2) / ((gamma - 1.0) * m2 + 2.0);
        let p2 = p1 * (2.0 * gamma * m2 - (gamma - 1.0)) / (gamma + 1.0);
        // Mass conservation across the shock in the shock frame:
        // rho1*(s - 0) = rho2*(s - u2).
        let u2 = s * (1.0 - rho1 / rho2);

        Exact {
            gamma,
            rho1,
            p1,
            eps,
            k_up,
            mach,
            rho2,
            u2,
            p2,
            s,
            a2: (gamma * p2 / rho2).sqrt(),
            c_a: u2 - (gamma * p2 / rho2).sqrt(),
            k2: k_up * rho2 / rho1,
            k_a: k_up * s / (s - (u2 - (gamma * p2 / rho2).sqrt())),
            x0: cfg.f("problem.x_shock_initial"),
            t_ref: cfg.f("problem.t_reference"),
        }
    }

    /// The paper's pre-shock density profile, which is also the exact solution
    /// everywhere ahead of the shock for all time (u = 0 and p = const there, so
    /// the Euler residual vanishes identically).
    fn rho_upstream(&self, x: f64) -> f64 {
        self.rho1 + self.eps * (self.k_up * x).sin()
    }

    /// Shock trajectory with the unperturbed (planar) upstream state.
    fn x_shock_planar(&self) -> f64 {
        self.x0 + self.s * self.t_ref
    }

    /// Shock trajectory under the exact jump relations with the *local* upstream
    /// density: the shock pressure ratio p2/p1 fixes the shock Mach number
    /// (p2/p1 = (2*gamma*M^2 - (gamma-1))/(gamma+1) does not involve rho), so a
    /// shock driven by the fixed left state keeps M = mach while its *speed*
    /// M*sqrt(gamma*p1/rho_up(x)) tracks the upstream density it is eating.
    /// RK4, 1e-7 steps. README §5 states the assumption this model makes.
    fn x_shock_frozen_mach(&self) -> f64 {
        let f = |x: f64| self.mach * (self.gamma * self.p1 / self.rho_upstream(x)).sqrt();
        let n = 1_800_000u64;
        let h = self.t_ref / n as f64;
        let mut x = self.x0;
        for _ in 0..n {
            let k1 = f(x);
            let k2 = f(x + 0.5 * h * k1);
            let k3 = f(x + 0.5 * h * k2);
            let k4 = f(x + h * k3);
            x += h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        }
        x
    }

    /// Left edge of the processed wave train: the fluid particle that crossed the
    /// shock at t = 0 has advected at the post-shock velocity ever since.
    fn x_contact(&self) -> f64 {
        self.x0 + self.u2 * self.t_ref
    }
}

// ─── The reconstruction arms ────────────────────────────────────────────────

/// Which reconstruction a case was run with. The ladder is run with
/// `MusclMinmod` only; the other two exist to vary the *capture width* at fixed
/// points per wavelength (config `[run] capture_arms`, README §10).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Arm {
    /// HLLC + minmod-limited MUSCL + SSP-RK3. The scheme under test.
    MusclMinmod,
    /// HLLC + monotonized-central-limited MUSCL + SSP-RK3. Less diffusive, so
    /// a narrower captured front at the same mesh.
    MusclMc,
    /// HLLC on the cell averages, no reconstruction. First order in space, so a
    /// much wider captured front at the same mesh.
    FirstOrder,
}

impl Arm {
    fn tag(self) -> &'static str {
        match self {
            Arm::MusclMinmod => "muscl_minmod",
            Arm::MusclMc => "muscl_mc",
            Arm::FirstOrder => "first_order",
        }
    }
    /// File stem prefix. The baseline arm keeps the historical `muscl_rk3`
    /// stem, so the case files the first landing committed are still the files
    /// this gate reads, and the ladder's N = 400 rung IS that landed case.
    fn stem_prefix(self) -> &'static str {
        match self {
            Arm::MusclMinmod => "muscl_rk3",
            other => other.tag(),
        }
    }
    fn scheme_name(self) -> &'static str {
        match self {
            Arm::MusclMinmod => "muscl_rk3_hllc_minmod",
            Arm::MusclMc => "muscl_rk3_hllc_mc",
            Arm::FirstOrder => "first_order_hllc_rk3",
        }
    }
    fn parse(s: &str) -> Arm {
        match s {
            // `muscl_rk3` is what the first landing called the baseline arm.
            "muscl_minmod" | "muscl_rk3" => Arm::MusclMinmod,
            "muscl_mc" => Arm::MusclMc,
            "first_order" => Arm::FirstOrder,
            other => panic!(
                "unknown arm {other:?}: expected muscl_minmod (alias muscl_rk3), muscl_mc or first_order"
            ),
        }
    }
}

// ─── One case ───────────────────────────────────────────────────────────────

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
    stop_reason: &'static str,
}

fn run_case(cfg: &Config, ex: &Exact, arm: Arm, n: usize, max_secs: f64) -> CaseResult {
    let gamma = ex.gamma;
    let r_gas = cfg.f("problem.r_gas");
    let gas = IdealGas { gamma, r_gas };
    let (lo, hi) = (cfg.f("problem.domain_lo"), cfg.f("problem.domain_hi"));
    let cfl = cfg.f("run.cfl");
    assert!(cfg.b("run.land_exactly_on_t_reference"));

    // The paper's (5.11), verbatim: the left state is its printed numbers, not
    // the Rankine-Hugoniot ones (gate G1 is what checks the two agree).
    let (rho_l, u_l, p_l) =
        (cfg.f("problem.rho_left"), cfg.f("problem.u_left"), cfg.f("problem.p_left"));
    let x_split = ex.x0;
    let ex_c = *ex;
    let init = move |x: Vec3| {
        let (rho, u, p) = if x[0] < x_split {
            (rho_l, u_l, p_l)
        } else {
            (ex_c.rho_upstream(x[0]), 0.0, ex_c.p1)
        };
        gas.prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p, p / (rho * r_gas)))
    };

    let dx = (hi - lo) / n as f64;
    // A 1-D tube one cell thick, cubic cells, nothing crossing the transverse
    // faces (the state is y/z-uniform and those boundaries are slip walls).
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
    // x-lo: the driving post-shock state, held fixed. It is supersonic
    // (u2/a2 = 1.358 > 1), so prescribing all five variables is well posed.
    // x-hi: zero-gradient. The pre-shock state there is at rest, so this is not
    // literally supersonic outflow; what makes it harmless is that the leftward
    // acoustic characteristic from x = +5 does not reach the shock until
    // t = 1.9 > 1.8 (README §4), which is checked at run time below.
    let bcs = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall)
        .with(BoundarySide::XLo, SupersonicInflow { rho: rho_l, u: u_l, v: 0.0, w: 0.0, p: p_l })
        .with(BoundarySide::XHi, SupersonicOutflow);
    bcs.validate_periodic_pairs().expect("boundary registry");

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(bcs));
    // The ONLY thing the three arms differ in. Same flux (HLLC), same
    // integrator (SSP-RK3), same mesh, same boundary conditions, same CFL:
    // only the spatial reconstruction, which is what sets the capture width.
    match arm {
        Arm::MusclMinmod => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod));
        }
        Arm::MusclMc => {
            app.add_plugins(
                MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::MonotonizedCentral),
            );
        }
        Arm::FirstOrder => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: false,
        }));
    // gamma = 1.4 with r_gas = 1: replace the default air EOS (r_gas = 287.058),
    // which leaves the dynamics alone but makes temperature nonsense.
    app.add_resource(gas);
    app.add_resource(EosResource(Arc::new(gas)));
    app.add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());
    app.prepare();

    let t_ref = ex.t_ref;
    let t_start = std::time::Instant::now();
    let mut stop_reason = "reached_t_final";
    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= t_ref - 1e-15 {
            break;
        }
        if max_secs > 0.0 && t_start.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_clock_cap";
            break;
        }
        // 1-D CFL from the current state, clamped so the last step lands exactly
        // on t_reference.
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
        app.add_resource(SolverConfig { cfl, fixed_dt: Some(dt), viscous: false });
        for _ in 0..3 {
            app.run();
        }
        if app.get_resource_ref::<PositivityTripwire>().unwrap().0.tripped() {
            stop_reason = "positivity_tripwire";
            break; // Keep the first bad state; do not evolve past it.
        }
    }
    let wall_s = t_start.elapsed().as_secs_f64();

    let (min_rho, min_p, violation) = {
        let tw = app.get_resource_ref::<PositivityTripwire>().unwrap();
        (tw.0.min_rho(), tw.0.min_p(), tw.0.violation().copied())
    };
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
        t_final: ss.time,
        min_rho,
        min_p,
        violation,
        wall_s,
        stop_reason,
    }
}

// ─── Raw I/O (no verdicts anywhere in here) ─────────────────────────────────

fn write_case(dir: &Path, stem: &str, arm: Arm, n: usize, r: &CaseResult, ex: &Exact, cfl: f64) {
    std::fs::create_dir_all(dir).expect("cannot create output directory");
    let mut csv = String::from("x,rho,u,p\n");
    for i in 0..r.x.len() {
        let _ = writeln!(csv, "{:.16e},{:.16e},{:.16e},{:.16e}", r.x[i], r.rho[i], r.u[i], r.p[i]);
    }
    std::fs::write(dir.join(format!("{stem}.csv")), csv).expect("cannot write case csv");

    let mut j = String::from("{\n");
    let _ = writeln!(j, "  \"scheme\": \"{}\",", arm.scheme_name());
    let _ = writeln!(j, "  \"arm\": \"{}\",", arm.tag());
    let _ = writeln!(j, "  \"n\": {n},");
    let _ = writeln!(j, "  \"cfl\": {cfl},");
    let _ = writeln!(j, "  \"gamma\": {},", ex.gamma);
    let _ = writeln!(j, "  \"eps\": {},", ex.eps);
    let _ = writeln!(j, "  \"steps\": {},", r.steps);
    let _ = writeln!(j, "  \"t_reference\": {:.17e},", ex.t_ref);
    let _ = writeln!(j, "  \"t_final\": {:.17e},", r.t_final);
    let _ = writeln!(j, "  \"stop_reason\": \"{}\",", r.stop_reason);
    let _ = writeln!(j, "  \"min_rho\": {:.10e},", r.min_rho);
    let _ = writeln!(j, "  \"min_p\": {:.10e},", r.min_p);
    let _ = writeln!(j, "  \"positivity_violation\": {},", r.violation.is_some());
    if let Some(v) = &r.violation {
        let _ = writeln!(
            j,
            "  \"violation\": {{ \"step\": {}, \"time\": {:.10e}, \"x\": {:.10e}, \"rho\": {:.10e}, \"p\": {:.10e} }},",
            v.step, v.time, v.x[0], v.rho, v.p
        );
    }
    let _ = writeln!(j, "  \"wall_seconds\": {:.3},", r.wall_s);
    let _ = writeln!(j, "  \"host\": \"{}\"", host());
    j.push_str("}\n");
    std::fs::write(dir.join(format!("{stem}.json")), j).expect("cannot write case json");
}

fn host() -> String {
    std::process::Command::new("hostname")
        .output()
        .ok()
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map(|s| s.trim().to_owned())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "unknown".into())
}

struct Loaded {
    x: Vec<f64>,
    rho: Vec<f64>,
    u: Vec<f64>,
    p: Vec<f64>,
    json: String,
}

fn load_csv(path: &Path) -> Loaded {
    let csv = std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()));
    let (mut x, mut rho, mut u, mut p) = (vec![], vec![], vec![], vec![]);
    for line in csv.lines().skip(1) {
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<f64> = line.split(',').map(|s| s.trim().parse().expect("csv field")).collect();
        assert_eq!(f.len(), 4, "csv row must be x,rho,u,p");
        x.push(f[0]);
        rho.push(f[1]);
        u.push(f[2]);
        p.push(f[3]);
    }
    let jp = path.with_extension("json");
    let json = std::fs::read_to_string(&jp).unwrap_or_default();
    Loaded { x, rho, u, p, json }
}

/// Conservative block average of a fine uniform field onto a coarse uniform grid.
/// `fine.len()` must be an exact multiple of `n_coarse`.
fn block_average(fine: &[f64], n_coarse: usize) -> Vec<f64> {
    assert_eq!(fine.len() % n_coarse, 0, "fine grid is not an exact multiple of the coarse grid");
    let m = fine.len() / n_coarse;
    (0..n_coarse)
        .map(|i| fine[i * m..(i + 1) * m].iter().sum::<f64>() / m as f64)
        .collect()
}

fn json_field(json: &str, key: &str) -> Option<String> {
    let pat = format!("\"{key}\":");
    let i = json.find(&pat)? + pat.len();
    let rest = json[i..].trim_start();
    let end = rest.find([',', '\n', '}']).unwrap_or(rest.len());
    Some(rest[..end].trim().trim_matches('"').to_owned())
}

// ─── The wave fit ───────────────────────────────────────────────────────────

/// Least-squares fit of the post-shock density over the cells whose centroid
/// lies in [lo, hi], to the TWO wave families the shock actually leaves behind:
///
///   rho ~ c0 + c1*(x - xm)
///         + Ae*cos(ke x) + Be*sin(ke x)      (entropy, advecting at u2)
///         + Aa*cos(ka x) + Ba*sin(ka x)      (acoustic, travelling at u2 - a2)
///
/// Both wavenumbers come from the exact jump relations; neither is fitted. The
/// acoustic term is NOT optional book-keeping: the two families overlap over the
/// whole window (README §6), and omitting it leaves a residual as large as the
/// entropy amplitude itself, so a one-mode fit does not measure the entropy wave
/// at all. The linear term absorbs the slowly varying post-shock mean.
///
/// Returns (entropy amplitude, entropy phase, acoustic amplitude, n, rms), with
/// `Ae cos(ke x) + Be sin(ke x) = amp * cos(ke x - phase)`.
fn fit_waves(x: &[f64], rho: &[f64], ke: f64, ka: f64, lo: f64, hi: f64) -> WaveFit {
    const M: usize = 6;
    let idx: Vec<usize> = (0..x.len()).filter(|&i| x[i] >= lo && x[i] <= hi).collect();
    assert!(idx.len() >= 4 * M, "wave-fit window holds only {} cells", idx.len());
    let xm = 0.5 * (lo + hi);
    let basis = |xi: f64| {
        [1.0, xi - xm, (ke * xi).cos(), (ke * xi).sin(), (ka * xi).cos(), (ka * xi).sin()]
    };

    // Normal equations, solved by Gauss-Jordan with partial pivoting.
    let mut m = [[0.0f64; M + 1]; M];
    for &i in &idx {
        let g = basis(x[i]);
        for r in 0..M {
            for c in 0..M {
                m[r][c] += g[r] * g[c];
            }
            m[r][M] += g[r] * rho[i];
        }
    }
    for col in 0..M {
        let piv = (col..M).max_by(|&p, &q| m[p][col].abs().total_cmp(&m[q][col].abs())).unwrap();
        m.swap(col, piv);
        assert!(m[col][col].abs() > 1e-300, "singular wave-fit normal equations");
        // The pivot row is copied out (it is `[f64; M + 1]`, so `Copy`) before
        // the elimination rather than indexed inside it. The elimination reads
        // one row while writing another, which `m.iter_mut()` cannot express
        // while `m[col]` is still borrowed; copying the 7 f64s once per pivot
        // buys both loops in iterator form, which is what clippy's
        // `needless_range_loop` wants and what `split_at_mut` would otherwise
        // be needed for.
        let pivot = m[col];
        for (r, row) in m.iter_mut().enumerate() {
            if r == col {
                continue;
            }
            let f = row[col] / pivot[col];
            for (c, &pv) in pivot.iter().enumerate().skip(col) {
                row[c] -= f * pv;
            }
        }
    }
    let c: Vec<f64> = (0..M).map(|r| m[r][M] / m[r][r]).collect();
    let mut ss = 0.0;
    for &i in &idx {
        let g = basis(x[i]);
        let f: f64 = (0..M).map(|r| c[r] * g[r]).sum();
        ss += (rho[i] - f) * (rho[i] - f);
    }
    WaveFit {
        amp_e: c[2].hypot(c[3]),
        phase_e: c[3].atan2(c[2]),
        amp_a: c[4].hypot(c[5]),
        n: idx.len(),
        rms: (ss / idx.len() as f64).sqrt(),
        c: [c[0], c[1], c[2], c[3], c[4], c[5]],
        xm,
    }
}

/// Wave AGE at post-shock position `x`: the fluid particle now at `x` crossed
/// the shock at t_c, where the shock was at x0 + s*t_c, and has advected at u2
/// since. Solving x = x0 + s*t_c + u2*(t_ref - t_c) gives t_c, and the age is
/// t_ref - t_c. Closed form; no run is consulted.
fn wave_age(ex: &Exact, x: f64) -> f64 {
    let t_c = (x - ex.x_contact()) / (ex.s - ex.u2);
    ex.t_ref - t_c
}

/// The AGE-MATCHED ageing-only prediction, reported and not gated (README §10).
///
/// The shock-free control measures the retention `r(age)` of this wave at this
/// many points per wavelength after a given time. The wave train the gate fits
/// is NOT all one age: across the window the ages run from `wave_age(f_hi)`
/// (just behind the shock) to `wave_age(f_lo)` (at the contact). This takes the
/// reference's own fitted decomposition, multiplies ONLY its entropy term by
/// `r(wave_age(x))` cell by cell, and runs the identical two-family fit on the
/// result. The returned amplitude is what the gate would measure if ageing were
/// the whole mechanism.
fn ageing_prediction(
    fr: &WaveFit,
    ex: &Exact,
    x: &[f64],
    r_of_age: &dyn Fn(f64) -> f64,
    lo: f64,
    hi: f64,
) -> f64 {
    let c = fr.c;
    let pred: Vec<f64> = x
        .iter()
        .map(|&xi| {
            let w = r_of_age(wave_age(ex, xi));
            c[0]
                + c[1] * (xi - fr.xm)
                + w * (c[2] * (ex.k2 * xi).cos() + c[3] * (ex.k2 * xi).sin())
                + c[4] * (ex.k_a * xi).cos()
                + c[5] * (ex.k_a * xi).sin()
        })
        .collect();
    fit_waves(x, &pred, ex.k2, ex.k_a, lo, hi).amp_e
}

struct WaveFit {
    amp_e: f64,
    phase_e: f64,
    amp_a: f64,
    n: usize,
    rms: f64,
    /// The six fitted coefficients, in the order of `basis` above. Needed by
    /// `ageing_prediction`, which has to modulate the entropy term alone.
    c: [f64; 6],
    /// The window midpoint the linear term is measured from.
    xm: f64,
}

fn wrap_pi(mut d: f64) -> f64 {
    let tau = std::f64::consts::TAU;
    while d > std::f64::consts::PI {
        d -= tau;
    }
    while d <= -std::f64::consts::PI {
        d += tau;
    }
    d
}

/// Shock position: the rightmost crossing of the half-jump pressure level,
/// linearly interpolated between the bracketing cell centroids. Pressure is used
/// rather than density because the pressure jump is monotone across the front
/// and carries none of the entropy-wave structure.
fn shock_position(x: &[f64], p: &[f64], p_half: f64) -> f64 {
    for i in (1..x.len()).rev() {
        if p[i - 1] >= p_half && p[i] < p_half {
            let t = (p[i - 1] - p_half) / (p[i - 1] - p[i]);
            return x[i - 1] + t * (x[i] - x[i - 1]);
        }
    }
    panic!("no pressure crossing of {p_half}: the shock is not in the domain");
}

// ─── The shock-free ageing control ──────────────────────────────────────────

/// A single-mode least-squares fit of `rho` over the cells in [lo, hi] to
///   rho ~ c0 + A cos(k x) + B sin(k x),
/// returning (amplitude, phase, cells used). Used for the ageing control only,
/// where there is one wave family and no mean gradient by construction; the
/// shock problem needs the two-family fit in `fit_waves`.
fn fit_single(x: &[f64], rho: &[f64], k: f64, lo: f64, hi: f64) -> (f64, f64, usize) {
    const M: usize = 3;
    let idx: Vec<usize> = (0..x.len()).filter(|&i| x[i] >= lo && x[i] <= hi).collect();
    assert!(idx.len() >= 3 * M, "single-mode fit window holds only {} cells", idx.len());
    let basis = |xi: f64| [1.0, (k * xi).cos(), (k * xi).sin()];
    let mut m = [[0.0f64; M + 1]; M];
    for &i in &idx {
        let g = basis(x[i]);
        for r in 0..M {
            for c in 0..M {
                m[r][c] += g[r] * g[c];
            }
            m[r][M] += g[r] * rho[i];
        }
    }
    for col in 0..M {
        let piv = (col..M).max_by(|&a, &b| m[a][col].abs().total_cmp(&m[b][col].abs())).unwrap();
        m.swap(col, piv);
        assert!(m[col][col].abs() > 1e-300, "singular single-mode normal equations");
        let pivot = m[col];
        for (r, row) in m.iter_mut().enumerate() {
            if r == col {
                continue;
            }
            let f = row[col] / pivot[col];
            for (c, &pv) in pivot.iter().enumerate().skip(col) {
                row[c] -= f * pv;
            }
        }
    }
    let c: Vec<f64> = (0..M).map(|r| m[r][M] / m[r][r]).collect();
    (c[1].hypot(c[2]), c[2].atan2(c[1]), idx.len())
}

struct AdvectResult {
    /// Snapshot times actually reached, and the fitted amplitude at each. The
    /// first entry is always t = 0 with the amplitude of the initial data as
    /// the fit sees it, which is the denominator of every retention below.
    t: Vec<f64>,
    amp: Vec<f64>,
    x: Vec<f64>,
    rho: Vec<f64>,
    steps: u64,
    min_rho: f64,
    min_p: f64,
    violation: bool,
    wall_s: f64,
    stop_reason: &'static str,
}

/// The post-shock entropy wave, advected with no shock in the problem.
///
/// Exact solution: with `u` and `p` uniform the Euler equations reduce to
/// linear advection of density at speed `u2`, so the exact amplitude is
/// constant for all time and everything the run loses is the scheme's own
/// dissipation of a wave of that steepness at that many points per wavelength.
/// The domain is exactly four post-shock wavelengths and periodic, so the wave
/// never meets a boundary and the measurement is of ageing alone.
fn run_advect(cfg: &Config, ex: &Exact, arm: Arm, cells: usize, max_secs: f64) -> AdvectResult {
    let gamma = ex.gamma;
    let r_gas = cfg.f("problem.r_gas");
    let gas = IdealGas { gamma, r_gas };
    let cfl = cfg.f("run.cfl");
    let amp_ratio = cfg.f("run.advect_amp_ratio");
    let lambda = std::f64::consts::TAU / ex.k2;
    let l = 4.0 * lambda;
    let dx = l / cells as f64;
    let (rho2, u2, p2, k2) = (ex.rho2, ex.u2, ex.p2, ex.k2);
    let a0 = rho2 * amp_ratio;
    let init = move |x: Vec3| {
        let rho = rho2 + a0 * (k2 * x[0]).sin();
        gas.prim_to_cons(&PrimVar::new(rho, u2, 0.0, 0.0, p2, p2 / (rho * r_gas)))
    };
    let mesh_cfg = UniformMeshConfig {
        nx: cells,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [l, dx, dx],
        // Uniform in x, as this control's whole point is a constant-dx advection
        // of a pure sinusoid. FIELD gained per-index x spacing on 2026-12-05
        // (`cfd-efvm-x-edges-downstream-patch` on main patched the shock case's
        // mesh at the top of this file; this ageing-control mesh landed on this
        // branch afterwards and so was not in that patch's reach). `None` keeps
        // the closed-form `lo + (g + 1/2)*dx` arithmetic BITWISE, which FIELD
        // documents, so no committed number moves -- and the re-run below proves
        // it rather than trusting it.
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    // Periodic in x: `StructuredBoundaryPlugin` is the one that implements the
    // halo wrap (`BoundaryPlugin` does not), which is why this mode uses it and
    // the shock cases do not.
    let bcs = BoundaryRegistry::default()
        .with_axis(0, Periodic)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    bcs.validate_periodic_pairs().expect("boundary registry");

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs));
    match arm {
        Arm::MusclMinmod => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod));
        }
        Arm::MusclMc => {
            app.add_plugins(
                MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::MonotonizedCentral),
            );
        }
        Arm::FirstOrder => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: false,
        }));
    app.add_resource(gas);
    app.add_resource(EosResource(Arc::new(gas)));
    app.add_plugins(PositivityTripwirePlugin::<UniformMesh>::new());
    app.prepare();

    let sample = |app: &App| -> (Vec<f64>, Vec<f64>) {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let [ni, _, _] = mesh.dims();
        let (mut xs, mut rs) = (vec![], vec![]);
        for i in 0..ni {
            let c = mesh.idx(i, 0, 0);
            xs.push(mesh.cell_centroid(c)[0]);
            rs.push(state.u[c].rho);
        }
        (xs, rs)
    };

    let snaps: Vec<f64> = cfg
        .at("run.advect_snapshots")
        .as_array()
        .expect("run.advect_snapshots is not an array")
        .iter()
        .map(|v| v.as_float().or_else(|| v.as_integer().map(|i| i as f64)).expect("snapshot"))
        .collect();

    let (x0v, rho0) = sample(&app);
    let (amp0, _, nfit) = fit_single(&x0v, &rho0, k2, 0.0, l);
    assert_eq!(nfit, cells, "the periodic control must fit every cell");
    let mut t_rec = vec![0.0];
    let mut amp_rec = vec![amp0];

    let t0 = std::time::Instant::now();
    let mut stop_reason = "reached_t_final";
    'outer: for &ts in &snaps {
        loop {
            let t = app.get_resource_ref::<SolverState>().unwrap().time;
            if t >= ts - 1e-15 {
                break;
            }
            if max_secs > 0.0 && t0.elapsed().as_secs_f64() >= max_secs {
                stop_reason = "wall_clock_cap";
                break 'outer;
            }
            let dt_cfl = {
                let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let state = reg.get::<CfdState>().unwrap();
                let [ni, _, _] = mesh.dims();
                let mut lam: f64 = 0.0;
                for i in 0..ni {
                    let uc = &state.u[mesh.idx(i, 0, 0)];
                    if uc.rho <= 0.0 {
                        continue;
                    }
                    lam = lam.max((uc.velocity()[0].abs() + gas.sound_speed(uc)) / dx);
                }
                if lam > 0.0 {
                    cfl / lam
                } else {
                    ts - t
                }
            };
            let dt = dt_cfl.min(ts - t);
            app.add_resource(SolverConfig { cfl, fixed_dt: Some(dt), viscous: false });
            for _ in 0..3 {
                app.run();
            }
            if app.get_resource_ref::<PositivityTripwire>().unwrap().0.tripped() {
                stop_reason = "positivity_tripwire";
                break 'outer;
            }
        }
        let (xs, rs) = sample(&app);
        let (a, _, _) = fit_single(&xs, &rs, k2, 0.0, l);
        t_rec.push(app.get_resource_ref::<SolverState>().unwrap().time);
        amp_rec.push(a);
    }
    let wall_s = t0.elapsed().as_secs_f64();
    let (min_rho, min_p, viol) = {
        let tw = app.get_resource_ref::<PositivityTripwire>().unwrap();
        (tw.0.min_rho(), tw.0.min_p(), tw.0.violation().is_some())
    };
    let steps = app.get_resource_ref::<SolverState>().unwrap().step;
    let (xs, rs) = sample(&app);
    AdvectResult {
        t: t_rec,
        amp: amp_rec,
        x: xs,
        rho: rs,
        steps,
        min_rho,
        min_p,
        violation: viol,
        wall_s,
        stop_reason,
    }
}

fn write_advect(
    dir: &Path,
    stem: &str,
    arm: Arm,
    cells: usize,
    r: &AdvectResult,
    ex: &Exact,
    cfl: f64,
    amp_ratio: f64,
) {
    std::fs::create_dir_all(dir).expect("cannot create output directory");
    let mut csv = String::from("x,rho\n");
    for i in 0..r.x.len() {
        let _ = writeln!(csv, "{:.16e},{:.16e}", r.x[i], r.rho[i]);
    }
    std::fs::write(dir.join(format!("{stem}.csv")), csv).expect("cannot write control csv");
    let fmt = |v: &[f64]| v.iter().map(|a| format!("{a:.12e}")).collect::<Vec<_>>().join(", ");
    let mut j = String::from("{\n");
    let _ = writeln!(j, "  \"mode\": \"shock_free_advection_control\",");
    let _ = writeln!(j, "  \"arm\": \"{}\",", arm.tag());
    let _ = writeln!(j, "  \"scheme\": \"{}\",", arm.scheme_name());
    let _ = writeln!(j, "  \"cells\": {cells},");
    let _ = writeln!(j, "  \"points_per_wavelength\": {:.6},", cells as f64 / 4.0);
    let _ = writeln!(j, "  \"k2\": {:.12e},", ex.k2);
    let _ = writeln!(j, "  \"u2\": {:.12e},", ex.u2);
    let _ = writeln!(j, "  \"amp_ratio\": {amp_ratio},");
    let _ = writeln!(j, "  \"cfl\": {cfl},");
    let _ = writeln!(j, "  \"steps\": {},", r.steps);
    let _ = writeln!(j, "  \"t\": [{}],", fmt(&r.t));
    let _ = writeln!(j, "  \"amp\": [{}],", fmt(&r.amp));
    let _ = writeln!(j, "  \"stop_reason\": \"{}\",", r.stop_reason);
    let _ = writeln!(j, "  \"min_rho\": {:.10e},", r.min_rho);
    let _ = writeln!(j, "  \"min_p\": {:.10e},", r.min_p);
    let _ = writeln!(j, "  \"positivity_violation\": {},", r.violation);
    let _ = writeln!(j, "  \"wall_seconds\": {:.3},", r.wall_s);
    let _ = writeln!(j, "  \"host\": \"{}\"", host());
    j.push_str("}\n");
    std::fs::write(dir.join(format!("{stem}.json")), j).expect("cannot write control json");
}

/// Parse a `"[a, b, c]"` JSON array of numbers out of a flat record.
fn json_array(json: &str, key: &str) -> Option<Vec<f64>> {
    let pat = format!("\"{key}\":");
    let i = json.find(&pat)? + pat.len();
    let rest = &json[i..];
    let a = rest.find('[')?;
    let b = rest.find(']')?;
    Some(rest[a + 1..b].split(',').filter_map(|t| t.trim().parse::<f64>().ok()).collect())
}

/// Rightmost crossing of the pressure level `lvl`, linearly interpolated. The
/// post-shock side is to the LEFT, so pressure falls through the level as x
/// increases.
fn pressure_crossing(x: &[f64], p: &[f64], lvl: f64) -> Option<f64> {
    for i in (1..x.len()).rev() {
        if p[i - 1] >= lvl && p[i] < lvl {
            let t = (p[i - 1] - lvl) / (p[i - 1] - p[i]);
            return Some(x[i - 1] + t * (x[i] - x[i - 1]));
        }
    }
    None
}

/// Capture width: the 10%-to-90% pressure rise distance across the captured
/// shock, in cells. Measured, never assumed. `dx` is the run's own cell size.
fn capture_width_cells(x: &[f64], p: &[f64], p1: f64, p2: f64, dx: f64) -> f64 {
    let lo = p1 + 0.10 * (p2 - p1);
    let hi = p1 + 0.90 * (p2 - p1);
    let x_lo = pressure_crossing(x, p, lo).expect("no 10% pressure crossing: shock not in domain");
    let x_hi = pressure_crossing(x, p, hi).expect("no 90% pressure crossing: shock not in domain");
    (x_lo - x_hi) / dx
}

/// Least-squares slope and residual rms of `y` against `x`.
fn lsq(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let sxy: f64 = xs.iter().zip(ys).map(|(a, b)| (a - mx) * (b - my)).sum();
    let sxx: f64 = xs.iter().map(|a| (a - mx) * (a - mx)).sum();
    let slope = sxy / sxx;
    let icpt = my - slope * mx;
    let rms = (xs
        .iter()
        .zip(ys)
        .map(|(a, b)| {
            let r = b - (slope * a + icpt);
            r * r
        })
        .sum::<f64>()
        / n)
        .sqrt();
    (slope, icpt, rms)
}

// ─── Gate ───────────────────────────────────────────────────────────────────

struct Row {
    name: &'static str,
    what: String,
    value: String,
    band: String,
    verdict: &'static str,
}

/// `load_csv` that returns `None` for a missing file instead of panicking: a
/// run stopped by the wall-clock cap writes nothing, and that has to surface as
/// INCOMPLETE rather than as a crash.
fn try_load_csv(path: &Path) -> Option<Loaded> {
    if path.exists() {
        Some(load_csv(path))
    } else {
        None
    }
}

fn usizes(cfg: &Config, key: &str) -> Vec<usize> {
    cfg.at(key)
        .as_array()
        .unwrap_or_else(|| panic!("{key} is not an array"))
        .iter()
        .map(|v| v.as_integer().unwrap_or_else(|| panic!("{key} holds a non-integer")) as usize)
        .collect()
}

fn strings(cfg: &Config, key: &str) -> Vec<String> {
    cfg.at(key)
        .as_array()
        .unwrap_or_else(|| panic!("{key} is not an array"))
        .iter()
        .map(|v| v.as_str().unwrap_or_else(|| panic!("{key} holds a non-string")).to_owned())
        .collect()
}

/// Everything measured at one ladder rung.
struct Rung {
    n: usize,
    complete: bool,
    retention: Option<f64>,
    l: Option<f64>,
    /// Log-decrement of the shock-free ageing control at the matching points
    /// per wavelength, when that control ran.
    l_age: Option<f64>,
    width: Option<f64>,
    /// Reported, not gated: the two-family fit's residual rms, and the
    /// amplitude of the ACOUSTIC family the fit removes so that the entropy
    /// amplitude is measured and not contaminated by it.
    rms: Option<f64>,
    amp_a: Option<f64>,
    n_fit: Option<usize>,
    /// The AGE-MATCHED ageing-only log-decrement: what the gate would measure
    /// if post-shock ageing were the whole mechanism, given the control's
    /// measured retention-versus-age curve and the closed-form age of the wave
    /// at each point of the window. Reported, not gated — see README §10.
    l_age_matched: Option<f64>,
}

fn gate(cfg: &Config, ex: &Exact, ref_dir: &Path) -> i32 {
    let ladder = usizes(cfg, "run.ladder");
    let n_eno = cfg.i("run.n_eno_reference");
    let eno_conv = usizes(cfg, "run.n_eno_converge");
    let advect_cells = usizes(cfg, "run.advect_cells");
    let arms: Vec<Arm> = strings(cfg, "run.capture_arms").iter().map(|s| Arm::parse(s)).collect();
    let n_arm = cfg.i("run.capture_arm_n");
    assert_eq!(advect_cells.len(), ladder.len(), "one ageing control per ladder rung");
    let (lo_d, hi_d) = (cfg.f("problem.domain_lo"), cfg.f("problem.domain_hi"));

    let mut rows: Vec<Row> = Vec::new();
    let mut fail = 0;
    fn push(rows: &mut Vec<Row>, fail: &mut i32, r: Row) {
        if r.verdict != "PASS" {
            *fail += 1;
        }
        rows.push(r);
    }

    // ── the independent reference, first: everything else is measured against it
    let eno_json = std::fs::read_to_string(ref_dir.join(format!("eno3_N{n_eno}.json")))
        .unwrap_or_default();
    let eno_full = try_load_csv(&ref_dir.join(format!("eno3_N{n_eno}.csv")));
    let eno_sr = json_field(&eno_json, "stop_reason").unwrap_or_else(|| "missing".into());
    let eno_ok = eno_sr == "reached_t_final" && eno_full.is_some();
    push(
        &mut rows,
        &mut fail,
        Row {
            name: "G7",
            what: format!("independent ENO reference N = {n_eno} reached t = {}", ex.t_ref),
            value: if eno_full.is_some() { eno_sr.clone() } else { "no output file".into() },
            band: "reached_t_final".into(),
            verdict: if eno_ok { "PASS" } else { "INCOMPLETE" },
        },
    );

    // ── exact trajectories and the wave-fit window (closed form only) ───────
    let x_frozen = ex.x_shock_frozen_mach();
    let x_planar = ex.x_shock_planar();
    let f_lo = ex.x_contact() + cfg.f("gate.wave_window_margin_contact");
    let f_hi = x_frozen - cfg.f("gate.wave_window_margin_shock");

    // ── G1 the paper's left state vs the exact jump relations ───────────────
    let tol = cfg.f("gate.rh_rel_tol");
    let worst = [
        ("rho", cfg.f("problem.rho_left"), ex.rho2),
        ("u", cfg.f("problem.u_left"), ex.u2),
        ("p", cfg.f("problem.p_left"), ex.p2),
    ]
    .into_iter()
    .map(|(n, got, want)| (n, (got / want - 1.0).abs()))
    .max_by(|a, b| a.1.total_cmp(&b.1))
    .unwrap();
    push(
        &mut rows,
        &mut fail,
        Row {
            name: "G1",
            what: format!(
                "paper (5.11) left state vs exact RH, M = {} (worst: {})",
                ex.mach, worst.0
            ),
            value: format!("{:.3e}", worst.1),
            band: format!("<= {tol:.1e}"),
            verdict: if worst.1 <= tol { "PASS" } else { "FAIL" },
        },
    );

    // ── the ageing controls, read once ──────────────────────────────────────
    // L_age at each rung's points per wavelength, for the baseline arm.
    let read_advect = |arm: Arm, cells: usize| -> Option<(f64, f64, f64)> {
        let j = std::fs::read_to_string(
            ref_dir.join(format!("advect_{}_C{cells}.json", arm.tag())),
        )
        .ok()?;
        if json_field(&j, "stop_reason")? != "reached_t_final" {
            return None;
        }
        let t = json_array(&j, "t")?;
        let amp = json_array(&j, "amp")?;
        let i = t.iter().position(|&tt| tt >= ex.t_ref - 1e-9)?;
        let r = amp[i] / amp[0];
        // A control whose amplitude underflows to exactly zero has an infinite
        // log-decrement. That is reported as infinite rather than quietly
        // dropped: an arm that annihilates the wave completely is a
        // measurement, and the gate must be able to see it.
        Some((r, -r.ln(), amp[0]))
    };

    // Log-linear interpolation of the control's measured retention against
    // wave age. Clamped at both ends: ages beyond the last snapshot are held at
    // the last snapshot's retention rather than extrapolated.
    let age_curve = |arm: Arm, cells: usize| -> Option<(Vec<f64>, Vec<f64>)> {
        let j =
            std::fs::read_to_string(ref_dir.join(format!("advect_{}_C{cells}.json", arm.tag())))
                .ok()?;
        if json_field(&j, "stop_reason")? != "reached_t_final" {
            return None;
        }
        let t = json_array(&j, "t")?;
        let amp = json_array(&j, "amp")?;
        let a0 = *amp.first()?;
        Some((t, amp.iter().map(|a| a / a0).collect()))
    };
    fn interp_ret(t: &[f64], r: &[f64], age: f64) -> f64 {
        if age <= t[0] {
            return r[0];
        }
        if age >= t[t.len() - 1] {
            return r[r.len() - 1];
        }
        for i in 1..t.len() {
            if age <= t[i] {
                let f = (age - t[i - 1]) / (t[i] - t[i - 1]);
                // Interpolate in the log so a retention spanning three decades
                // is not turned into a straight line through zero.
                let (a, b) = (r[i - 1].max(1e-300), r[i].max(1e-300));
                return (a.ln() + f * (b.ln() - a.ln())).exp();
            }
        }
        r[r.len() - 1]
    }

    // ── per-rung gates ──────────────────────────────────────────────────────
    let amp_cal_l = cfg.f("gate.amp_L_calibration");
    let n_cal = cfg.i("gate.amp_L_calibration_n") as f64;
    let (p_min, p_max) = (cfg.f("gate.amp_exp_min"), cfg.f("gate.amp_exp_max"));
    let (t_lo, t_hi) = (cfg.f("gate.amp_L_tol_lo"), cfg.f("gate.amp_L_tol_hi"));
    let tol2 = cfg.f("gate.preshock_tol");
    let tol5_cells = cfg.f("gate.phase_tol_cells");
    let mut rungs: Vec<Rung> = Vec::new();
    let mut ref_fits: Vec<(usize, f64, f64)> = Vec::new(); // n, amp, phase of the reference

    for &n in &ladder {
        let dx = (hi_d - lo_d) / n as f64;
        let stem = format!("case_{}_N{n}", Arm::MusclMinmod.stem_prefix());
        let case = try_load_csv(&ref_dir.join(format!("{stem}.csv")));
        let avg = try_load_csv(&ref_dir.join(format!("eno3_N{n_eno}_avg{n}.csv")));
        let sr = case
            .as_ref()
            .and_then(|c| json_field(&c.json, "stop_reason"))
            .unwrap_or_else(|| "no output file".into());
        let complete = sr == "reached_t_final";
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G7",
                what: format!("rung N = {n} reached t = {}", ex.t_ref),
                value: sr,
                band: "reached_t_final".into(),
                verdict: if complete { "PASS" } else { "INCOMPLETE" },
            },
        );
        let Some(case) = case.filter(|_| complete) else {
            for g in ["G2", "G3", "G4", "G5", "G6"] {
                push(
                    &mut rows,
                    &mut fail,
                    Row {
                        name: g,
                        what: format!("rung N = {n}: not judged, the run is INCOMPLETE"),
                        value: "-".into(),
                        band: "-".into(),
                        verdict: "INCOMPLETE",
                    },
                );
            }
            rungs.push(Rung {
                n,
                complete: false,
                retention: None,
                l: None,
                l_age: None,
                width: None,
                rms: None,
                amp_a: None,
                n_fit: None,
                l_age_matched: None,
            });
            continue;
        };
        assert_eq!(case.x.len(), n, "rung N = {n} has the wrong cell count");

        // G2 pre-shock stationarity
        let x_meas = shock_position(&case.x, &case.p, 0.5 * (ex.p1 + ex.p2));
        let w_lo = x_meas + cfg.f("gate.preshock_margin_shock");
        let w_hi = hi_d - cfg.f("gate.preshock_margin_right");
        let (mut e_rho, mut e_u, mut e_p) = (0.0f64, 0.0f64, 0.0f64);
        let mut n_pre = 0usize;
        for i in 0..case.x.len() {
            if case.x[i] < w_lo || case.x[i] > w_hi {
                continue;
            }
            n_pre += 1;
            e_rho = e_rho.max((case.rho[i] - ex.rho_upstream(case.x[i])).abs());
            e_u = e_u.max(case.u[i].abs());
            e_p = e_p.max((case.p[i] - ex.p1).abs());
        }
        assert!(n_pre > 16, "pre-shock window at N = {n} holds only {n_pre} cells");
        let worst2 = e_rho.max(e_u).max(e_p);
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G2",
                what: format!(
                    "N = {n}: pre-shock field frozen on [{w_lo:.3}, {w_hi:.3}] ({n_pre} cells); max|drho|, |u|, |dp|"
                ),
                value: format!("{e_rho:.2e}, {e_u:.2e}, {e_p:.2e}"),
                band: format!("<= {tol2:.1e}"),
                verdict: if worst2 <= tol2 { "PASS" } else { "FAIL" },
            },
        );

        // G3 shock position
        let band3 = (x_frozen - x_planar).abs() + cfg.f("gate.shock_smear_cells") * dx;
        let d3 = (x_meas - x_frozen).abs();
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G3",
                what: format!(
                    "N = {n}: shock x {x_meas:.5} vs exact-RH {x_frozen:.5} (planar {x_planar:.5})"
                ),
                value: format!("{d3:.5}"),
                band: format!("<= {band3:.5}"),
                verdict: if d3 <= band3 { "PASS" } else { "FAIL" },
            },
        );

        // G4/G5 against the INDEPENDENT reference, block-averaged onto this rung
        let fc = fit_waves(&case.x, &case.rho, ex.k2, ex.k_a, f_lo, f_hi);
        let (mut retention, mut l_meas, mut l_age_m) = (None, None, None);
        match &avg {
            Some(avg) if eno_ok => {
                assert_eq!(avg.x.len(), n, "ENO reference average for N = {n} is the wrong length");
                let fr = fit_waves(&avg.x, &avg.rho, ex.k2, ex.k_a, f_lo, f_hi);
                ref_fits.push((n, fr.amp_e, fr.phase_e));
                let r = fc.amp_e / fr.amp_e;
                let lm = -r.ln();
                // The declared envelope: L = L_cal*(N_cal/N)^p for p in
                // [p_min, p_max], widened by the declared tolerance factors.
                let e1 = amp_cal_l * (n_cal / n as f64).powf(p_min);
                let e2 = amp_cal_l * (n_cal / n as f64).powf(p_max);
                let (lband_lo, lband_hi) = (t_lo * e1.min(e2), t_hi * e1.max(e2));
                // In retention terms the band is inverted: more L is less wave.
                let (r_lo, r_hi) = ((-lband_hi).exp(), (-lband_lo).exp());
                push(
                    &mut rows,
                    &mut fail,
                    Row {
                        name: "G4",
                        what: format!(
                            "N = {n}: entropy amplitude {:.5} vs INDEPENDENT ENO ref {:.5} on [{f_lo:.3}, {f_hi:.3}] ({} cells); L = {lm:.4}",
                            fc.amp_e, fr.amp_e, fc.n
                        ),
                        value: format!("{r:.4}"),
                        band: format!("[{r_lo:.4}, {r_hi:.4}]"),
                        verdict: if r >= r_lo && r <= r_hi { "PASS" } else { "FAIL" },
                    },
                );
                let dphi = wrap_pi(fc.phase_e - fr.phase_e).abs();
                let cells_shift = dphi / ex.k2 / dx;
                push(
                    &mut rows,
                    &mut fail,
                    Row {
                        name: "G5",
                        what: format!(
                            "N = {n}: entropy phase {:.5} vs ref {:.5} rad ({dphi:.5} rad)",
                            fc.phase_e, fr.phase_e
                        ),
                        value: format!("{cells_shift:.4} cells"),
                        band: format!("<= {tol5_cells:.2} cells"),
                        verdict: if cells_shift <= tol5_cells { "PASS" } else { "FAIL" },
                    },
                );
                retention = Some(r);
                l_meas = Some(lm);
                let cells = advect_cells[ladder.iter().position(|&m| m == n).unwrap()];
                if let Some((ts, rs)) = age_curve(Arm::MusclMinmod, cells) {
                    let f = |age: f64| interp_ret(&ts, &rs, age);
                    let a_pred = ageing_prediction(&fr, ex, &avg.x, &f, f_lo, f_hi);
                    l_age_m = Some(-(a_pred / fr.amp_e).ln());
                }
            }
            _ => {
                for g in ["G4", "G5"] {
                    push(
                        &mut rows,
                        &mut fail,
                        Row {
                            name: g,
                            what: format!(
                                "N = {n}: not judged, the independent reference or its average onto this rung is missing"
                            ),
                            value: "-".into(),
                            band: "-".into(),
                            verdict: "INCOMPLETE",
                        },
                    );
                }
            }
        }

        // G6 positivity
        let viol = json_field(&case.json, "positivity_violation").unwrap_or_else(|| "missing".into());
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G6",
                what: format!("N = {n}: positivity tripwire"),
                value: viol.clone(),
                band: "false".into(),
                verdict: if viol == "false" { "PASS" } else { "FAIL" },
            },
        );

        let cells = advect_cells[ladder.iter().position(|&m| m == n).unwrap()];
        let l_age = read_advect(Arm::MusclMinmod, cells).map(|(_, l, _)| l);
        let width = Some(capture_width_cells(&case.x, &case.p, ex.p1, ex.p2, dx));
        rungs.push(Rung {
            n,
            complete: true,
            retention,
            l: l_meas,
            l_age,
            width,
            rms: Some(fc.rms),
            amp_a: Some(fc.amp_a),
            n_fit: Some(fc.n),
            l_age_matched: l_age_m,
        });
    }

    // ── G6 for the reference, and G12: the reference against closed form ────
    if let (Some(eno), true) = (&eno_full, eno_ok) {
        let dxe = (hi_d - lo_d) / n_eno as f64;
        let viol = json_field(&eno_json, "positivity_violation").unwrap_or_else(|| "missing".into());
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G6",
                what: "independent ENO reference: positivity".into(),
                value: viol.clone(),
                band: "false".into(),
                verdict: if viol == "false" { "PASS" } else { "FAIL" },
            },
        );
        let xe = shock_position(&eno.x, &eno.p, 0.5 * (ex.p1 + ex.p2));
        let band = (x_frozen - x_planar).abs() + cfg.f("gate.shock_smear_cells") * dxe;
        let d = (xe - x_frozen).abs();
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G12",
                what: format!("ENO reference shock x {xe:.5} vs exact-RH {x_frozen:.5}"),
                value: format!("{d:.5}"),
                band: format!("<= {band:.5}"),
                verdict: if d <= band { "PASS" } else { "FAIL" },
            },
        );
        // Pre-shock stationarity against the exact CELL AVERAGE of the sine,
        // which is what the ENO solver initialises from.
        let tol12 = cfg.f("gate.eno_preshock_tol");
        let w_lo = xe + cfg.f("gate.preshock_margin_shock");
        let w_hi = hi_d - cfg.f("gate.preshock_margin_right");
        let (mut e_rho, mut e_u, mut e_p) = (0.0f64, 0.0f64, 0.0f64);
        let mut n_pre = 0usize;
        for i in 0..eno.x.len() {
            if eno.x[i] < w_lo || eno.x[i] > w_hi {
                continue;
            }
            n_pre += 1;
            let (xl, xr) = (eno.x[i] - 0.5 * dxe, eno.x[i] + 0.5 * dxe);
            let bar = ex.rho1
                - ex.eps * ((ex.k_up * xr).cos() - (ex.k_up * xl).cos()) / (ex.k_up * dxe);
            e_rho = e_rho.max((eno.rho[i] - bar).abs());
            e_u = e_u.max(eno.u[i].abs());
            e_p = e_p.max((eno.p[i] - ex.p1).abs());
        }
        let worst = e_rho.max(e_u).max(e_p);
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G12",
                what: format!(
                    "ENO reference pre-shock frozen on [{w_lo:.3}, {w_hi:.3}] ({n_pre} cells) vs exact cell averages"
                ),
                value: format!("{e_rho:.2e}, {e_u:.2e}, {e_p:.2e}"),
                band: format!("<= {tol12:.1e}"),
                verdict: if worst <= tol12 { "PASS" } else { "FAIL" },
            },
        );
    }

    // ── G8 the measured convergence of the amplitude loss ───────────────────
    let good: Vec<&Rung> = rungs.iter().filter(|r| r.l.is_some()).collect();
    if good.len() == ladder.len() {
        let xs: Vec<f64> = good.iter().map(|r| (r.n as f64).ln()).collect();
        let ys: Vec<f64> = good.iter().map(|r| r.l.unwrap().ln()).collect();
        let (slope, _, rms) = lsq(&xs, &ys);
        let p_fit = -slope;
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G8",
                what: format!(
                    "measured exponent of L(N) = L_cal (N_cal/N)^p over the {}-rung ladder",
                    ladder.len()
                ),
                value: format!("{p_fit:.4}"),
                band: format!("[{p_min:.2}, {p_max:.2}]"),
                verdict: if p_fit >= p_min && p_fit <= p_max { "PASS" } else { "FAIL" },
            },
        );
        let rms_max = cfg.f("gate.amp_fit_rms_max");
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G8",
                what: "rms residual of the single power law in ln L".into(),
                value: format!("{rms:.4}"),
                band: format!("<= {rms_max:.2}"),
                verdict: if rms <= rms_max { "PASS" } else { "FAIL" },
            },
        );
        // ── G9 the baseline to beat ─────────────────────────────────────────
        let base = cfg.f("gate.amp_baseline_retention");
        let rets: Vec<f64> = good.iter().map(|r| r.retention.unwrap()).collect();
        let mono = rets.windows(2).all(|w| w[1] > w[0]);
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G9",
                what: format!(
                    "retention rises with N across the ladder: {}",
                    rets.iter().map(|r| format!("{r:.4}")).collect::<Vec<_>>().join(" < ")
                ),
                value: if mono { "monotone".into() } else { "not monotone".into() },
                band: "strictly increasing".into(),
                verdict: if mono { "PASS" } else { "FAIL" },
            },
        );
        let finer: Vec<&&Rung> = good.iter().filter(|r| r.n > n_cal as usize).collect();
        let beat = finer.iter().all(|r| r.retention.unwrap() > base);
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G9",
                what: format!(
                    "every rung finer than N = {n_cal:.0} beats the landed baseline retention"
                ),
                value: finer
                    .iter()
                    .map(|r| format!("N{}={:.4}", r.n, r.retention.unwrap()))
                    .collect::<Vec<_>>()
                    .join(", "),
                band: format!("> {base}"),
                verdict: if beat { "PASS" } else { "FAIL" },
            },
        );
    } else {
        for g in ["G8", "G9"] {
            push(
                &mut rows,
                &mut fail,
                Row {
                    name: g,
                    what: format!(
                        "not judged: {} of {} rungs produced a retention",
                        good.len(),
                        ladder.len()
                    ),
                    value: "-".into(),
                    band: "-".into(),
                    verdict: "INCOMPLETE",
                },
            );
        }
    }

    // ── G10 the reference's own grid convergence ─────────────────────────────
    let tol10 = cfg.f("gate.eno_amp_converge_tol");
    let conv_amp = |n: usize| -> Option<f64> {
        let c = try_load_csv(&ref_dir.join(format!("eno3_N{n}.csv")))?;
        let j = std::fs::read_to_string(ref_dir.join(format!("eno3_N{n}.json"))).ok()?;
        if json_field(&j, "stop_reason")? != "reached_t_final" {
            return None;
        }
        Some(fit_waves(&c.x, &c.rho, ex.k2, ex.k_a, f_lo, f_hi).amp_e)
    };
    let n_prev = *eno_conv.iter().max().expect("run.n_eno_converge is empty");
    match (conv_amp(n_prev), eno_full.as_ref().filter(|_| eno_ok)) {
        (Some(a_prev), Some(e)) => {
            let a_ref = fit_waves(&e.x, &e.rho, ex.k2, ex.k_a, f_lo, f_hi).amp_e;
            let rel = ((a_ref - a_prev) / a_ref).abs();
            push(
                &mut rows,
                &mut fail,
                Row {
                    name: "G10",
                    what: format!(
                        "ENO reference amplitude: N = {n_prev} gives {a_prev:.5}, N = {n_eno} gives {a_ref:.5}"
                    ),
                    value: format!("{rel:.4}"),
                    band: format!("<= {tol10:.2}"),
                    verdict: if rel <= tol10 { "PASS" } else { "FAIL" },
                },
            );
        }
        _ => push(
            &mut rows,
            &mut fail,
            Row {
                name: "G10",
                what: format!("not judged: the ENO N = {n_prev} convergence run is missing"),
                value: "-".into(),
                band: "-".into(),
                verdict: "INCOMPLETE",
            },
        ),
    }

    // ── G11 the reference's formal order of accuracy ─────────────────────────
    let order_min = cfg.f("gate.eno_order_min");
    match std::fs::read_to_string(ref_dir.join("eno3_order_test.json")).ok() {
        Some(j) => {
            let ns = json_array(&j, "n").unwrap_or_default();
            let l1 = json_array(&j, "l1").unwrap_or_default();
            if ns.len() >= 2 && ns.len() == l1.len() {
                let xs: Vec<f64> = ns.iter().map(|v| v.ln()).collect();
                let ys: Vec<f64> = l1.iter().map(|v| v.ln()).collect();
                let (slope, _, rms) = lsq(&xs, &ys);
                let order = -slope;
                push(
                    &mut rows,
                    &mut fail,
                    Row {
                        name: "G11",
                        what: format!(
                            "ENO reference formal L1 order on the smooth entropy wave, N = {} (fit rms {rms:.3})",
                            ns.iter().map(|v| format!("{v:.0}")).collect::<Vec<_>>().join("/")
                        ),
                        value: format!("{order:.4}"),
                        band: format!(">= {order_min:.2}"),
                        verdict: if order >= order_min { "PASS" } else { "FAIL" },
                    },
                );
            } else {
                push(
                    &mut rows,
                    &mut fail,
                    Row {
                        name: "G11",
                        what: "not judged: the order-test record is malformed".into(),
                        value: "-".into(),
                        band: "-".into(),
                        verdict: "INCOMPLETE",
                    },
                );
            }
        }
        None => push(
            &mut rows,
            &mut fail,
            Row {
                name: "G11",
                what: "not judged: eno3_order_test.json is missing".into(),
                value: "-".into(),
                band: "-".into(),
                verdict: "INCOMPLETE",
            },
        ),
    }

    // ── G13/G14 the two loss mechanisms, separated ──────────────────────────
    let cells_arm = advect_cells[ladder.iter().position(|&m| m == n_arm).unwrap_or(0)];
    let dx_arm = (hi_d - lo_d) / n_arm as f64;
    let arm_ref = try_load_csv(&ref_dir.join(format!("eno3_N{n_eno}_avg{n_arm}.csv")));
    // arm, width, L_tot, L_age (single age), f_age, L_age age-matched
    let mut arm_rows: Vec<(Arm, f64, f64, f64, f64, Option<f64>)> = Vec::new();
    for &arm in &arms {
        let case = try_load_csv(&ref_dir.join(format!("case_{}_N{n_arm}.csv", arm.stem_prefix())));
        let ok = case.as_ref().and_then(|c| json_field(&c.json, "stop_reason"))
            == Some("reached_t_final".into());
        let (Some(case), Some(aref), Some((_, l_age, _))) =
            (case.filter(|_| ok), arm_ref.as_ref(), read_advect(arm, cells_arm))
        else {
            continue;
        };
        let a_tot = fit_waves(&case.x, &case.rho, ex.k2, ex.k_a, f_lo, f_hi).amp_e;
        let fr = fit_waves(&aref.x, &aref.rho, ex.k2, ex.k_a, f_lo, f_hi);
        let a_ref = fr.amp_e;
        let l_tot = -(a_tot / a_ref).ln();
        let w = capture_width_cells(&case.x, &case.p, ex.p1, ex.p2, dx_arm);
        let l_agem = age_curve(arm, cells_arm).map(|(ts, rs)| {
            let f = |age: f64| interp_ret(&ts, &rs, age);
            -(ageing_prediction(&fr, ex, &aref.x, &f, f_lo, f_hi) / a_ref).ln()
        });
        arm_rows.push((arm, w, l_tot, l_age, l_age / l_tot, l_agem));
    }
    if arm_rows.len() == arms.len() && !arm_rows.is_empty() {
        let f_max = cfg.f("gate.age_fraction_max");
        let base = arm_rows
            .iter()
            .find(|r| r.0 == Arm::MusclMinmod)
            .expect("the baseline arm must be in capture_arms");
        let f_age = base.4;
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G13",
                what: format!(
                    "ageing fraction of the log-loss at N = {n_arm}, scheme under test: L_age = {:.4} of L_tot = {:.4}",
                    base.3, base.2
                ),
                value: format!("{f_age:.4}"),
                band: format!("[0, {f_max:.2}]"),
                verdict: if f_age >= 0.0 && f_age <= f_max { "PASS" } else { "FAIL" },
            },
        );
        let widths: Vec<f64> = arm_rows.iter().map(|r| r.1).collect();
        let span = widths.iter().cloned().fold(f64::MIN, f64::max)
            / widths.iter().cloned().fold(f64::MAX, f64::min);
        let span_min = cfg.f("gate.capture_width_span_min");
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G13",
                what: format!(
                    "measured capture widths (10%-90% pressure rise, cells): {}",
                    arm_rows
                        .iter()
                        .map(|r| format!("{} {:.2}", r.0.tag(), r.1))
                        .collect::<Vec<_>>()
                        .join(", ")
                ),
                value: format!("{span:.3}"),
                band: format!(">= {span_min:.2}"),
                verdict: if span >= span_min { "PASS" } else { "FAIL" },
            },
        );
        let mut sorted = arm_rows.clone();
        sorted.sort_by(|a, b| a.1.total_cmp(&b.1));
        let ltr: Vec<f64> = sorted.iter().map(|r| r.2 - r.3).collect();
        let mono = ltr.windows(2).all(|w| w[1] > w[0]);
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G14",
                what: format!(
                    "transit log-loss L_tr = L_tot - L_age, ordered by capture width: {}",
                    sorted
                        .iter()
                        .map(|r| format!("{}(w={:.2}) {:.4}", r.0.tag(), r.1, r.2 - r.3))
                        .collect::<Vec<_>>()
                        .join(", ")
                ),
                value: if mono { "increasing".into() } else { "not increasing".into() },
                band: "strictly increasing with capture width".into(),
                verdict: if mono { "PASS" } else { "FAIL" },
            },
        );
    } else {
        for g in ["G13", "G14"] {
            push(
                &mut rows,
                &mut fail,
                Row {
                    name: g,
                    what: format!(
                        "not judged: {} of {} capture-width arms have both a case and an ageing control",
                        arm_rows.len(),
                        arms.len()
                    ),
                    value: "-".into(),
                    band: "-".into(),
                    verdict: "INCOMPLETE",
                },
            );
        }
    }

    // ── report ──────────────────────────────────────────────────────────────
    println!("# bench_shu_osher — Shu & Osher (1989) Example 8, refinement ladder");
    println!(
        "# ladder N = {}; INDEPENDENT reference: third-order ENO, N = {n_eno} (eno3_reference.rs)",
        ladder.iter().map(|n| n.to_string()).collect::<Vec<_>>().join("/")
    );
    println!(
        "# exact RH: rho2 = {:.9}, u2 = {:.9}, p2 = {:.9}, a2 = {:.9}, s = {:.9}",
        ex.rho2, ex.u2, ex.p2, ex.a2, ex.s
    );
    println!(
        "# post-shock wave families: entropy c = {:.9}, k = {:.9}; acoustic c = {:.9}, k = {:.9}",
        ex.u2, ex.k2, ex.c_a, ex.k_a
    );
    println!(
        "# wave-fit window [{f_lo:.6}, {f_hi:.6}] from closed form only; contact at x = {:.6}",
        ex.x_contact()
    );
    let lam2 = std::f64::consts::TAU / ex.k2;
    println!("# post-shock wavelength lambda2 = {lam2:.6}");
    println!();
    println!("# REPORTED, NOT GATED — the ladder, and the ageing control beside it");
    println!(
        "#  {:>5} {:>7} {:>9} {:>8} {:>8} {:>8} {:>8} {:>6} {:>9} {:>8}",
        "N", "ppw", "retention", "L_tot", "L_age", "f_age", "width", "cells", "fit_rms", "acoustic"
    );
    println!(
        "#  (L_age is the control at the single age t_ref, which is what G13 is declared against;"
    );
    println!(
        "#   L_agem below is the AGE-MATCHED ageing-only prediction, reported and not gated)"
    );
    for r in &rungs {
        let f = |v: Option<f64>| v.map(|x| format!("{x:8.4}")).unwrap_or_else(|| "       -".into());
        let f_age = match (r.l, r.l_age) {
            (Some(lt), Some(la)) => format!("{:8.4}", la / lt),
            _ => "       -".into(),
        };
        println!(
            "#  {:>5} {:>7.2} {:>9} {} {} {} {} {:>6} {} {}",
            r.n,
            lam2 / ((hi_d - lo_d) / r.n as f64),
            r.retention.map(|x| format!("{x:9.4}")).unwrap_or_else(|| "        -".into()),
            f(r.l),
            f(r.l_age),
            f_age,
            f(r.width),
            r.n_fit.map(|v| v.to_string()).unwrap_or_else(|| "-".into()),
            r.rms.map(|x| format!("{x:9.3e}")).unwrap_or_else(|| "        -".into()),
            f(r.amp_a),
        );
        if let (Some(lt), Some(lm)) = (r.l, r.l_age_matched) {
            println!(
                "#        L_agem = {lm:.4} (age-matched ageing only), f_agem = {:.4}, \
                 L_tr = {:.4}; wave ages across the window {:.3} .. {:.3}",
                lm / lt,
                lt - lm,
                wave_age(ex, f_hi),
                wave_age(ex, f_lo),
            );
        }
        assert!(r.complete || r.retention.is_none(), "an INCOMPLETE rung cannot carry a retention");
    }
    println!();
    println!(
        "# REPORTED, NOT GATED — reference entropy amplitude per rung average: {}",
        ref_fits
            .iter()
            .map(|(n, a, _)| format!("N{n}={a:.5}"))
            .collect::<Vec<_>>()
            .join(", ")
    );
    if !arm_rows.is_empty() {
        println!(
            "# REPORTED, NOT GATED — capture-width arm at N = {n_arm} (control at {cells_arm} cells):"
        );
        for (arm, w, lt, la, fa, lam) in &arm_rows {
            println!(
                "#   {:<13} width {:>6.2} cells   L_tot {:>7.4}   L_age {:>8.4}   L_tr {:>9.4}   f_age {:>6.3}",
                arm.tag(),
                w,
                lt,
                la,
                lt - la,
                fa
            );
            if let Some(lm) = lam {
                println!(
                    "#   {:<13}   age-matched: L_agem {:>7.4}   L_tr {:>8.4}   f_agem {:>6.3}",
                    "",
                    lm,
                    lt - lm,
                    lm / lt
                );
            }
        }
        // The age-matched ordering, which is the comparison the decomposition
        // actually wants and which G14 was NOT declared against. Reported here
        // so the declared G14 FAIL can be read against it; gating it would be
        // a post-hoc band and README §10 says so.
        let mut srt = arm_rows.clone();
        srt.sort_by(|a, b| a.1.total_cmp(&b.1));
        if srt.iter().all(|r| r.5.is_some()) {
            println!(
                "# REPORTED, NOT GATED — age-matched transit log-loss by capture width: {}",
                srt.iter()
                    .map(|r| format!("{}(w={:.2}) {:.4}", r.0.tag(), r.1, r.2 - r.5.unwrap()))
                    .collect::<Vec<_>>()
                    .join(", ")
            );
        }
    }
    println!();
    println!("{:<5} {:<11} {:<22} {:<34} quantity", "gate", "verdict", "value", "band");
    for r in &rows {
        println!("{:<5} {:<11} {:<22} {:<34} {}", r.name, r.verdict, r.value, r.band, r.what);
    }
    println!();
    let n_bad = fail;
    let incomplete = rows.iter().filter(|r| r.verdict == "INCOMPLETE").count();
    let overall = if n_bad == 0 {
        "PASS"
    } else if incomplete > 0 && rows.iter().all(|r| r.verdict != "FAIL") {
        "INCOMPLETE"
    } else {
        "FAIL"
    };
    println!(
        "OVERALL: {overall} ({} of {} checks not PASS; {incomplete} INCOMPLETE)",
        n_bad,
        rows.len()
    );
    if n_bad == 0 {
        0
    } else {
        1
    }
}

// ─── Reduce ─────────────────────────────────────────────────────────────────

fn reduce(cfg: &Config, out_dir: &Path, ref_dir: &Path) {
    let ladder = usizes(cfg, "run.ladder");
    let n_eno = cfg.i("run.n_eno_reference");
    let eno_conv = usizes(cfg, "run.n_eno_converge");
    let advect_cells = usizes(cfg, "run.advect_cells");
    let arms: Vec<Arm> = strings(cfg, "run.capture_arms").iter().map(|s| Arm::parse(s)).collect();
    let n_arm = cfg.i("run.capture_arm_n");
    std::fs::create_dir_all(ref_dir).expect("cannot create reference directory");
    let mut moved = 0usize;
    let mut skipped: Vec<String> = Vec::new();

    let copy = |src: PathBuf, dst: PathBuf, moved: &mut usize, skipped: &mut Vec<String>| {
        if src.exists() {
            std::fs::copy(&src, &dst)
                .unwrap_or_else(|e| panic!("cannot copy {} -> {}: {e}", src.display(), dst.display()));
            *moved += 1;
        } else {
            skipped.push(src.file_name().unwrap().to_string_lossy().into_owned());
        }
    };

    // ── the INDEPENDENT reference, and its block average onto every rung ────
    let eno_src = out_dir.join(format!("eno3_N{n_eno}.csv"));
    if eno_src.exists() {
        let eno = load_csv(&eno_src);
        assert_eq!(eno.x.len(), n_eno, "the ENO reference has the wrong cell count");
        for &n in &ladder {
            assert_eq!(
                n_eno % n,
                0,
                "the ENO reference grid {n_eno} is not an exact multiple of rung {n}; \
                 the block average onto that rung would not be conservative"
            );
            let (x, rho, u, p) = (
                block_average(&eno.x, n),
                block_average(&eno.rho, n),
                block_average(&eno.u, n),
                block_average(&eno.p, n),
            );
            let mut csv = String::from("x,rho,u,p\n");
            for i in 0..n {
                let _ = writeln!(
                    csv,
                    "{:.16e},{:.16e},{:.16e},{:.16e}",
                    x[i], rho[i], u[i], p[i]
                );
            }
            std::fs::write(ref_dir.join(format!("eno3_N{n_eno}_avg{n}.csv")), csv)
                .expect("cannot write the ENO block average");
            moved += 1;
        }
        for ext in ["csv", "json"] {
            copy(
                out_dir.join(format!("eno3_N{n_eno}.{ext}")),
                ref_dir.join(format!("eno3_N{n_eno}.{ext}")),
                &mut moved,
                &mut skipped,
            );
        }
    } else {
        skipped.push(format!("eno3_N{n_eno}.csv (and every average off it)"));
    }
    for &n in &eno_conv {
        for ext in ["csv", "json"] {
            copy(
                out_dir.join(format!("eno3_N{n}.{ext}")),
                ref_dir.join(format!("eno3_N{n}.{ext}")),
                &mut moved,
                &mut skipped,
            );
        }
    }

    // ── every ladder rung, every capture-width arm, every ageing control ────
    for &n in &ladder {
        for ext in ["csv", "json"] {
            let stem = Arm::MusclMinmod.stem_prefix();
            copy(
                out_dir.join(format!("{stem}_N{n}.{ext}")),
                ref_dir.join(format!("case_{stem}_N{n}.{ext}")),
                &mut moved,
                &mut skipped,
            );
        }
    }
    for &arm in &arms {
        if arm == Arm::MusclMinmod {
            continue; // already carried as the ladder's n_arm rung
        }
        for ext in ["csv", "json"] {
            copy(
                out_dir.join(format!("{}_N{n_arm}.{ext}", arm.stem_prefix())),
                ref_dir.join(format!("case_{}_N{n_arm}.{ext}", arm.stem_prefix())),
                &mut moved,
                &mut skipped,
            );
        }
    }
    for &arm in &arms {
        let cs: Vec<usize> = if arm == Arm::MusclMinmod {
            advect_cells.clone()
        } else {
            vec![advect_cells[ladder.iter().position(|&m| m == n_arm).unwrap_or(0)]]
        };
        for c in cs {
            for ext in ["csv", "json"] {
                copy(
                    out_dir.join(format!("advect_{}_C{c}.{ext}", arm.tag())),
                    ref_dir.join(format!("advect_{}_C{c}.{ext}", arm.tag())),
                    &mut moved,
                    &mut skipped,
                );
            }
        }
    }

    // ── the LEGACY self-reference, reduced only if it was re-run ────────────
    // Its averages are committed, because the calibration retention 0.109 the
    // amplitude band is anchored to was measured against them and has to stay
    // reproducible. It is no longer any gate's denominator, so it is NOT re-run
    // as part of the ladder and this step is a no-op in the normal sweep.
    let n_ref = cfg.i("run.n_reference");
    let fine_src = out_dir.join(format!("muscl_rk3_N{n_ref}.csv"));
    if fine_src.exists() {
        let fine = load_csv(&fine_src);
        assert_eq!(fine.x.len(), n_ref, "the legacy fine case has the wrong cell count");
        for n in [cfg.i("run.n_gated"), cfg.i("run.n_reference_plot")] {
            let (x, rho, u, p) = (
                block_average(&fine.x, n),
                block_average(&fine.rho, n),
                block_average(&fine.u, n),
                block_average(&fine.p, n),
            );
            let mut csv = String::from("x,rho,u,p\n");
            for i in 0..n {
                let _ = writeln!(csv, "{:.16e},{:.16e},{:.16e},{:.16e}", x[i], rho[i], u[i], p[i]);
            }
            std::fs::write(ref_dir.join(format!("fine_N{n_ref}_avg{n}.csv")), csv)
                .expect("cannot write the legacy self-reference average");
            moved += 1;
        }
        std::fs::write(ref_dir.join(format!("fine_N{n_ref}.json")), &fine.json)
            .expect("cannot write the legacy reference json");
        moved += 1;
    }

    println!("reduced: {} -> {} ({moved} files)", out_dir.display(), ref_dir.display());
    if !skipped.is_empty() {
        // NOT a failure here: a run killed by its wall-clock cap deliberately
        // writes nothing, and the gate is what turns a missing artefact into
        // INCOMPLETE. Printed so a truncated sweep is visible at reduce time.
        println!("MISSING (the gate will report these INCOMPLETE): {}", skipped.join(", "));
    }
}

// ─── main ───────────────────────────────────────────────────────────────────

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let flag = |name: &str| args.iter().any(|a| a == name);
    let opt = |name: &str| -> Option<String> {
        args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).cloned()
    };
    let cfg_path = args
        .get(1)
        .filter(|a| !a.starts_with("--"))
        .cloned()
        .unwrap_or_else(|| "examples/bench_shu_osher/config.toml".into());
    let cfg = Config::load(Path::new(&cfg_path));
    let ex = Exact::new(&cfg);

    let base = PathBuf::from("examples/bench_shu_osher");
    let out_dir = PathBuf::from(
        opt("--out-dir").unwrap_or_else(|| base.join("out").to_string_lossy().into_owned()),
    );
    let ref_dir = PathBuf::from(
        opt("--ref-dir").unwrap_or_else(|| base.join("reference").to_string_lossy().into_owned()),
    );

    if flag("--gate") {
        std::process::exit(gate(&cfg, &ex, &ref_dir));
    }
    if flag("--reduce") {
        reduce(&cfg, &out_dir, &ref_dir);
        return;
    }
    let max_secs: f64 = opt("--max-secs").map(|s| s.parse().expect("--max-secs")).unwrap_or(1800.0);

    if let Some(spec) = opt("--advect") {
        let (arm_s, cells) = spec.split_once(':').expect("--advect takes <arm>:<cells>");
        let arm = Arm::parse(arm_s);
        let cells: usize = cells.parse().expect("--advect cells");
        let r = run_advect(&cfg, &ex, arm, cells, max_secs);
        let stem = format!("advect_{}_C{cells}", arm.tag());
        if r.stop_reason == "reached_t_final" {
            write_advect(
                &out_dir,
                &stem,
                arm,
                cells,
                &r,
                &ex,
                cfg.f("run.cfl"),
                cfg.f("run.advect_amp_ratio"),
            );
        }
        let ret = r.amp.last().copied().unwrap_or(f64::NAN) / r.amp[0];
        println!(
            "advect {} C={cells} (ppw {:.2}): steps={} stop={} wall={:.1}s amp0={:.6} amp_end={:.6} retention={:.5} host={}",
            arm.tag(),
            cells as f64 / 4.0,
            r.steps,
            r.stop_reason,
            r.wall_s,
            r.amp[0],
            r.amp.last().copied().unwrap_or(f64::NAN),
            ret,
            host()
        );
        if r.stop_reason != "reached_t_final" {
            eprintln!("INCOMPLETE: stop_reason = {}; wrote no {stem}.*", r.stop_reason);
            std::process::exit(3);
        }
        return;
    }

    let Some(case) = opt("--case") else {
        eprintln!(
            "usage: bench_shu_osher [config.toml] --case <arm>:<N> [--out-dir D] [--max-secs S]\n\
             \x20      bench_shu_osher [config.toml] --advect <arm>:<cells> [--out-dir D] [--max-secs S]\n\
             \x20      bench_shu_osher [config.toml] --reduce [--out-dir D] [--ref-dir R]\n\
             \x20      bench_shu_osher [config.toml] --gate [--ref-dir R]\n\
             arms: muscl_minmod (alias muscl_rk3), muscl_mc, first_order"
        );
        std::process::exit(64);
    };
    let (arm_s, n) = case.split_once(':').expect("--case takes <arm>:<N>");
    let arm = Arm::parse(arm_s);
    let n: usize = n.parse().expect("--case N");

    // The right boundary is zero-gradient, which is only harmless while the
    // leftward acoustic characteristic launched from x = domain_hi has not yet
    // reached the shock. Check that here rather than trusting the README.
    {
        let a1 = (ex.gamma * ex.p1 / (ex.rho1 - ex.eps)).sqrt(); // fastest leftward signal
        let t_contaminate = (cfg.f("problem.domain_hi") - ex.x0) / (ex.s + a1);
        assert!(
            t_contaminate > ex.t_ref,
            "the outflow boundary reaches the shock at t = {t_contaminate:.4} <= t_ref = {}; \
             widen the domain",
            ex.t_ref
        );
    }

    let r = run_case(&cfg, &ex, arm, n, max_secs);
    let stem = format!("{}_N{n}", arm.stem_prefix());
    // A run that did not reach t_reference writes NOTHING. G7 would catch it
    // anyway — `stop_reason` travels in the JSON and the gate reports
    // INCOMPLETE — but belt and braces: if the files never exist, a truncated
    // run cannot be reduced into `reference/` or gated even by accident.
    if r.stop_reason == "reached_t_final" {
        write_case(&out_dir, &stem, arm, n, &r, &ex, cfg.f("run.cfl"));
    }
    println!(
        "case {} N={n}: steps={} t_final={:.6} stop={} wall={:.1}s min_rho={:.4e} min_p={:.4e} host={}",
        arm.tag(),
        r.steps,
        r.t_final,
        r.stop_reason,
        r.wall_s,
        r.min_rho,
        r.min_p,
        host()
    );
    if r.stop_reason != "reached_t_final" {
        eprintln!(
            "INCOMPLETE: stop_reason = {} (not a PASS); wrote no {}.csv and no {}.json",
            r.stop_reason, stem, stem
        );
        std::process::exit(3);
    }
}
