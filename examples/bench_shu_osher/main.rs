//! VALIDATION: Shu & Osher (1989) Example 8 — a Mach 3 shock advancing into a
//! sinusoidally perturbed density field ("shock / entropy-wave interaction").
//!
//! Evidence tier: **T0, convergence-style**. The amplitude and phase of the
//! post-shock entropy waves are gated against a fine grid *this same binary*
//! generates (`--case muscl_rk3:12800`), so that part of the gate is a
//! self-convergence check, not an independent one. The shock position, the
//! consistency of the paper's initial state, and the exact stationarity of the
//! pre-shock field are gated against closed-form Rankine-Hugoniot relations and
//! are independent. README §6 says all of this plainly.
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
//! config.toml and README §2 record the discrepancy and the choice.
//!
//! Three modes:
//!
//!   bench_shu_osher <config.toml> --case <scheme>:<N> [--out-dir D] [--max-secs S]
//!       Runs one case and writes D/<scheme>_N<N>.csv (x,rho,u,p per cell) and
//!       D/<scheme>_N<N>.json (run metadata, positivity record, stop reason).
//!       Writes NO verdict. A run that hits the wall-clock cap stops where it is,
//!       records stop_reason = "wall_clock_cap", and exits 3.
//!
//!   bench_shu_osher <config.toml> --reduce [--out-dir D] [--ref-dir R]
//!       Block-averages the fine case onto the gated grid and onto the plotting
//!       grid, and copies the gated case in beside it, so R/ alone is enough to
//!       re-derive every verdict on any box.
//!
//!   bench_shu_osher <config.toml> --gate [--ref-dir R]
//!       Applies every band declared in the config, prints the table, and exits
//!       non-zero if anything is FAIL or INCOMPLETE.
//!
//! The two cases are independent, which is the point: `sweep.py` launches them
//! on the two Mac minis at once and then reduces and gates.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use cfd_boundary::{BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, PositivityTripwire,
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
        let v = self.at(dotted);
        v.as_float()
            .or_else(|| v.as_integer().map(|i| i as f64))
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
        assert_eq!(
            u1, 0.0,
            "the exact relations below assume the paper's u = 0 ahead of the shock"
        );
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

fn run_case(cfg: &Config, ex: &Exact, n: usize, max_secs: f64) -> CaseResult {
    let gamma = ex.gamma;
    let r_gas = cfg.f("problem.r_gas");
    let gas = IdealGas { gamma, r_gas };
    let (lo, hi) = (cfg.f("problem.domain_lo"), cfg.f("problem.domain_hi"));
    let cfl = cfg.f("run.cfl");
    assert!(cfg.b("run.land_exactly_on_t_reference"));

    // The paper's (5.11), verbatim: the left state is its printed numbers, not
    // the Rankine-Hugoniot ones (gate G1 is what checks the two agree).
    let (rho_l, u_l, p_l) = (
        cfg.f("problem.rho_left"),
        cfg.f("problem.u_left"),
        cfg.f("problem.p_left"),
    );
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
        .with(
            BoundarySide::XLo,
            SupersonicInflow {
                rho: rho_l,
                u: u_l,
                v: 0.0,
                w: 0.0,
                p: p_l,
            },
        )
        .with(BoundarySide::XHi, SupersonicOutflow);
    bcs.validate_periodic_pairs().expect("boundary registry");

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod))
        .add_plugins(IntegratorPlugin::rk3())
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
        app.add_resource(SolverConfig {
            cfl,
            fixed_dt: Some(dt),
            viscous: false,
        });
        for _ in 0..3 {
            app.run();
        }
        if app
            .get_resource_ref::<PositivityTripwire>()
            .unwrap()
            .0
            .tripped()
        {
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
    }
}

// ─── Raw I/O (no verdicts anywhere in here) ─────────────────────────────────

fn write_case(dir: &Path, stem: &str, n: usize, r: &CaseResult, ex: &Exact, cfl: f64) {
    std::fs::create_dir_all(dir).expect("cannot create output directory");
    let mut csv = String::from("x,rho,u,p\n");
    for i in 0..r.x.len() {
        let _ = writeln!(
            csv,
            "{:.16e},{:.16e},{:.16e},{:.16e}",
            r.x[i], r.rho[i], r.u[i], r.p[i]
        );
    }
    std::fs::write(dir.join(format!("{stem}.csv")), csv).expect("cannot write case csv");

    let mut j = String::from("{\n");
    let _ = writeln!(j, "  \"scheme\": \"muscl_rk3_hllc_minmod\",");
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
        let f: Vec<f64> = line
            .split(',')
            .map(|s| s.trim().parse().expect("csv field"))
            .collect();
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
    assert_eq!(
        fine.len() % n_coarse,
        0,
        "fine grid is not an exact multiple of the coarse grid"
    );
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
    assert!(
        idx.len() >= 4 * M,
        "wave-fit window holds only {} cells",
        idx.len()
    );
    let xm = 0.5 * (lo + hi);
    let basis = |xi: f64| {
        [
            1.0,
            xi - xm,
            (ke * xi).cos(),
            (ke * xi).sin(),
            (ka * xi).cos(),
            (ka * xi).sin(),
        ]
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
        let piv = (col..M)
            .max_by(|&p, &q| m[p][col].abs().total_cmp(&m[q][col].abs()))
            .unwrap();
        m.swap(col, piv);
        assert!(
            m[col][col].abs() > 1e-300,
            "singular wave-fit normal equations"
        );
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
    }
}

struct WaveFit {
    amp_e: f64,
    phase_e: f64,
    amp_a: f64,
    n: usize,
    rms: f64,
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

// ─── Gate ───────────────────────────────────────────────────────────────────

struct Row {
    name: &'static str,
    what: String,
    value: String,
    band: String,
    verdict: &'static str,
}

fn gate(cfg: &Config, ex: &Exact, ref_dir: &Path) -> i32 {
    let n_gated = cfg.i("run.n_gated");
    let n_ref = cfg.i("run.n_reference");
    let dx = (cfg.f("problem.domain_hi") - cfg.f("problem.domain_lo")) / n_gated as f64;

    let case = load_csv(&ref_dir.join(format!("case_muscl_rk3_N{n_gated}.csv")));
    let fine = load_csv(&ref_dir.join(format!("fine_N{n_ref}_avg{n_gated}.csv")));
    let fine_json = std::fs::read_to_string(ref_dir.join(format!("fine_N{n_ref}.json")))
        .unwrap_or_else(|e| panic!("cannot read fine reference json: {e}"));
    assert_eq!(case.x.len(), n_gated, "gated case has the wrong cell count");
    assert_eq!(
        fine.x.len(),
        n_gated,
        "block-averaged reference has the wrong cell count"
    );

    let mut rows: Vec<Row> = Vec::new();
    let mut fail = 0;
    let push = |rows: &mut Vec<Row>, fail: &mut i32, r: Row| {
        if r.verdict != "PASS" {
            *fail += 1;
        }
        rows.push(r);
    };

    // ── G7 completeness (first, because it governs how to read the rest) ────
    for (tag, js) in [
        ("gated", case.json.as_str()),
        ("reference", fine_json.as_str()),
    ] {
        let sr = json_field(js, "stop_reason").unwrap_or_else(|| "missing".into());
        let v = if sr == "reached_t_final" {
            "PASS"
        } else {
            "INCOMPLETE"
        };
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G7",
                what: format!("{tag} run reached t = {}", ex.t_ref),
                value: sr,
                band: "reached_t_final".into(),
                verdict: v,
            },
        );
    }

    // ── G1 the paper's left state vs the exact jump relations ──────────────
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

    // ── exact shock trajectories (needed by G2, G3 and the wave window) ────
    let x_frozen = ex.x_shock_frozen_mach();
    let x_planar = ex.x_shock_planar();
    let x_meas = shock_position(&case.x, &case.p, 0.5 * (ex.p1 + ex.p2));

    // ── G2 the pre-shock field is exactly stationary ────────────────────────
    let tol2 = cfg.f("gate.preshock_tol");
    let w_lo = x_meas + cfg.f("gate.preshock_margin_shock");
    let w_hi = cfg.f("problem.domain_hi") - cfg.f("gate.preshock_margin_right");
    let mut e_rho: f64 = 0.0;
    let mut e_u: f64 = 0.0;
    let mut e_p: f64 = 0.0;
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
    assert!(n_pre > 32, "pre-shock window holds only {n_pre} cells");
    let worst2 = e_rho.max(e_u).max(e_p);
    push(
        &mut rows,
        &mut fail,
        Row {
            name: "G2",
            what: format!(
                "pre-shock field frozen on [{w_lo:.3}, {w_hi:.3}] ({n_pre} cells); max|drho|, |u|, |dp|"
            ),
            value: format!("{e_rho:.2e}, {e_u:.2e}, {e_p:.2e}"),
            band: format!("<= {tol2:.1e}"),
            verdict: if worst2 <= tol2 { "PASS" } else { "FAIL" },
        },
    );

    // ── G3 shock position against the exact jump relations ──────────────────
    let band3 = (x_frozen - x_planar).abs() + cfg.f("gate.shock_smear_cells") * dx;
    let d3 = (x_meas - x_frozen).abs();
    push(
        &mut rows,
        &mut fail,
        Row {
            name: "G3",
            what: format!(
                "shock x at t = {}: measured {x_meas:.5} vs exact-RH {x_frozen:.5} (planar {x_planar:.5})",
                ex.t_ref
            ),
            value: format!("{d3:.5}"),
            band: format!("<= {band3:.5}"),
            verdict: if d3 <= band3 { "PASS" } else { "FAIL" },
        },
    );

    // ── G4/G5 entropy-wave amplitude and phase vs the fine reference ────────
    // The window comes from exact-RH quantities only, so both runs are fitted
    // over the identical interval.
    let f_lo = ex.x_contact() + cfg.f("gate.wave_window_margin_contact");
    let f_hi = x_frozen - cfg.f("gate.wave_window_margin_shock");
    let fc = fit_waves(&case.x, &case.rho, ex.k2, ex.k_a, f_lo, f_hi);
    let fr = fit_waves(&fine.x, &fine.rho, ex.k2, ex.k_a, f_lo, f_hi);
    let (amp_c, ph_c, n_fit, rms_c) = (fc.amp_e, fc.phase_e, fc.n, fc.rms);
    let (amp_r, ph_r, rms_r) = (fr.amp_e, fr.phase_e, fr.rms);
    let ratio = amp_c / amp_r;
    let (lo4, hi4) = (cfg.f("gate.amp_ratio_min"), cfg.f("gate.amp_ratio_max"));
    push(
        &mut rows,
        &mut fail,
        Row {
            name: "G4",
            what: format!(
                "entropy-wave amplitude on [{f_lo:.3}, {f_hi:.3}] ({n_fit} cells, k2 = {:.4}): {amp_c:.5} vs ref {amp_r:.5}",
                ex.k2
            ),
            value: format!("{ratio:.4}"),
            band: format!("[{lo4:.2}, {hi4:.2}]"),
            verdict: if ratio >= lo4 && ratio <= hi4 { "PASS" } else { "FAIL" },
        },
    );
    let dphi = wrap_pi(ph_c - ph_r).abs();
    let tol5 = cfg.f("gate.phase_tol_rad");
    push(
        &mut rows,
        &mut fail,
        Row {
            name: "G5",
            what: format!(
                "entropy-wave phase: {ph_c:.5} vs ref {ph_r:.5} rad ({:.3} coarse cells of shift)",
                dphi / ex.k2 / dx
            ),
            value: format!("{dphi:.5}"),
            band: format!("<= {tol5:.2} rad"),
            verdict: if dphi <= tol5 { "PASS" } else { "FAIL" },
        },
    );

    // ── G6 positivity ───────────────────────────────────────────────────────
    for (tag, js) in [
        ("gated", case.json.as_str()),
        ("reference", fine_json.as_str()),
    ] {
        let v = json_field(js, "positivity_violation").unwrap_or_else(|| "missing".into());
        push(
            &mut rows,
            &mut fail,
            Row {
                name: "G6",
                what: format!("{tag} run positivity tripwire"),
                value: v.clone(),
                band: "false".into(),
                verdict: if v == "false" { "PASS" } else { "FAIL" },
            },
        );
    }

    // ── report ──────────────────────────────────────────────────────────────
    println!("# bench_shu_osher — Shu & Osher (1989) Example 8");
    println!("# gated grid N = {n_gated} (dx = {dx:.6}); reference grid N = {n_ref}");
    println!(
        "# exact RH: rho2 = {:.9}, u2 = {:.9}, p2 = {:.9}, a2 = {:.9}, s = {:.9}",
        ex.rho2, ex.u2, ex.p2, ex.a2, ex.s
    );
    println!(
        "# post-shock wave families: entropy c = {:.9}, k = {:.9}; acoustic c = {:.9}, k = {:.9}",
        ex.u2, ex.k2, ex.c_a, ex.k_a
    );
    println!(
        "# contact (left edge of the wave train) at x = {:.6}",
        ex.x_contact()
    );
    println!("# wave-fit rms residual: gated {rms_c:.3e}, reference {rms_r:.3e}");
    println!(
        "# acoustic family (k_a = {:.6}, NOT gated): gated amplitude {:.5}, reference {:.5}",
        ex.k_a, fc.amp_a, fr.amp_a
    );
    // REPORTED, NOT GATED: the same two-family fit on each half of the window.
    // The reference amplitude is near-uniform across it, because its wave train
    // is converged; the gated one is not, because an entropy wave decays as it
    // ages and the window's left edge holds the OLDEST wave in the train. This
    // is printed to close off the obvious objection to G4 -- that the ratio
    // only looks bad because the window mixes old and young waves. It does
    // not: neither half comes anywhere near the band (README §7).
    let f_mid = 0.5 * (f_lo + f_hi);
    for (tag, h_lo, h_hi) in [("older", f_lo, f_mid), ("younger", f_mid, f_hi)] {
        let hc = fit_waves(&case.x, &case.rho, ex.k2, ex.k_a, h_lo, h_hi);
        let hr = fit_waves(&fine.x, &fine.rho, ex.k2, ex.k_a, h_lo, h_hi);
        println!(
            "# half-window entropy amplitude, {} half [{:.3}, {:.3}] \
             ({} cells, NOT gated): gated {:.5}, reference {:.5}, ratio {:.4}",
            tag,
            h_lo,
            h_hi,
            hc.n,
            hc.amp_e,
            hr.amp_e,
            hc.amp_e / hr.amp_e
        );
    }
    println!();
    // "quantity" is inlined rather than passed as an argument only to satisfy
    // clippy::print_literal; the four widths are still the ones the data rows
    // below use, so the columns cannot drift apart.
    println!(
        "{:<4} {:<8} {:<14} {:<20} quantity",
        "gate", "verdict", "value", "band"
    );
    for r in &rows {
        println!(
            "{:<4} {:<8} {:<14} {:<20} {}",
            r.name, r.verdict, r.value, r.band, r.what
        );
    }
    println!();
    let overall = if fail == 0 { "PASS" } else { "FAIL" };
    println!(
        "OVERALL: {overall} ({} of {} checks failed)",
        fail,
        rows.len()
    );
    if fail == 0 {
        0
    } else {
        1
    }
}

// ─── Reduce ─────────────────────────────────────────────────────────────────

fn reduce(cfg: &Config, out_dir: &Path, ref_dir: &Path) {
    let n_gated = cfg.i("run.n_gated");
    let n_ref = cfg.i("run.n_reference");
    let n_plot = cfg.i("run.n_reference_plot");
    std::fs::create_dir_all(ref_dir).expect("cannot create reference directory");

    let fine = load_csv(&out_dir.join(format!("muscl_rk3_N{n_ref}.csv")));
    assert_eq!(fine.x.len(), n_ref, "fine case has the wrong cell count");
    for (n, tag) in [(n_gated, "gate reference"), (n_plot, "plot reference")] {
        let x = block_average(&fine.x, n);
        let rho = block_average(&fine.rho, n);
        let u = block_average(&fine.u, n);
        let p = block_average(&fine.p, n);
        let mut csv = String::from("x,rho,u,p\n");
        for i in 0..n {
            let _ = writeln!(
                csv,
                "{:.16e},{:.16e},{:.16e},{:.16e}",
                x[i], rho[i], u[i], p[i]
            );
        }
        std::fs::write(ref_dir.join(format!("fine_N{n_ref}_avg{n}.csv")), csv)
            .unwrap_or_else(|e| panic!("cannot write {tag}: {e}"));
    }
    std::fs::write(ref_dir.join(format!("fine_N{n_ref}.json")), &fine.json)
        .expect("cannot write reference json");

    // The gated case travels with the reference so the gate re-derives anywhere.
    for ext in ["csv", "json"] {
        let src = out_dir.join(format!("muscl_rk3_N{n_gated}.{ext}"));
        let dst = ref_dir.join(format!("case_muscl_rk3_N{n_gated}.{ext}"));
        std::fs::copy(&src, &dst)
            .unwrap_or_else(|e| panic!("cannot copy {} -> {}: {e}", src.display(), dst.display()));
    }
    println!("reduced: {} -> {}", out_dir.display(), ref_dir.display());
}

// ─── main ───────────────────────────────────────────────────────────────────

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let flag = |name: &str| args.iter().any(|a| a == name);
    let opt = |name: &str| -> Option<String> {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .cloned()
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
    let Some(case) = opt("--case") else {
        eprintln!(
            "usage: bench_shu_osher [config.toml] --case muscl_rk3:<N> [--out-dir D] [--max-secs S]\n\
             \x20      bench_shu_osher [config.toml] --reduce [--out-dir D] [--ref-dir R]\n\
             \x20      bench_shu_osher [config.toml] --gate [--ref-dir R]"
        );
        std::process::exit(64);
    };
    let (scheme, n) = case.split_once(':').expect("--case takes <scheme>:<N>");
    assert_eq!(
        scheme, "muscl_rk3",
        "this benchmark ships exactly one scheme"
    );
    let n: usize = n.parse().expect("--case N");
    let max_secs: f64 = opt("--max-secs")
        .map(|s| s.parse().expect("--max-secs"))
        .unwrap_or(1800.0);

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

    let r = run_case(&cfg, &ex, n, max_secs);
    let stem = format!("muscl_rk3_N{n}");
    // A run that did not reach t_reference writes NOTHING. G7 would catch it
    // anyway — `stop_reason` travels in the JSON and the gate reports
    // INCOMPLETE — but belt and braces: if the files never exist, a truncated
    // run cannot be reduced into `reference/` or gated even by accident.
    if r.stop_reason == "reached_t_final" {
        write_case(&out_dir, &stem, n, &r, &ex, cfg.f("run.cfl"));
    }
    println!(
        "case N={n}: steps={} t_final={:.6} stop={} wall={:.1}s min_rho={:.4e} min_p={:.4e} host={}",
        r.steps, r.t_final, r.stop_reason, r.wall_s, r.min_rho, r.min_p, host()
    );
    if r.stop_reason != "reached_t_final" {
        eprintln!(
            "INCOMPLETE: stop_reason = {} (not a PASS); wrote no {}.csv and no {}.json",
            r.stop_reason, stem, stem
        );
        std::process::exit(3);
    }
}
