//! `bench_local_time_stepping` — does per-cell CFL stepping reach the *same*
//! steady answer, faster, and does it leave time-accurate cases alone?
//!
//! Three cases, each run inside one process so that a wall-clock comparison is
//! between two marches of the same binary on the same host, back to back:
//!
//! | case | what is compared | independent reference |
//! |---|---|---|
//! | `wedge` | global-`dt` vs local-`dt` converged attached oblique shock | exact θ–β–M relation |
//! | `billig` | global-`dt` vs local-`dt` converged bow-shock standoff | Billig 1967 correlation |
//! | `timeaccurate` | plugin absent vs plugin present-but-disabled, on a Sod tube | bitwise identity |
//!
//! The gates and their bands are declared in `README.md` and were fixed before
//! the first run; `main` prints them before it marches anything.
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_local_time_stepping -- \
//!     --case all --out examples/bench_local_time_stepping/data
//! ```

use cfd_boundary::{
    BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow,
};
use cfd_diag::mesh::blunt_body_standoff;
use cfd_diag::{locate_front, FrontRule, Row, SearchWindow};
use cfd_eos::{Eos, IdealGas};
use cfd_ibm::{Cylinder, CylinderIbmPlugin, GhostCellIbmPlugin};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SolverConfig,
    SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use cfd_steady::{
    LocalTimeStep, LocalTimeStepConfig, LocalTimeSteppingPlugin, ResidualHistory,
    ResidualMonitorPlugin, SteadyCriterion, SteadyState, SteadyStopPlugin,
};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use std::time::Instant;

const R_GAS: f64 = 287.058; // matches IdealGas::air()
const GAMMA: f64 = 1.4;

// ─── CLI ─────────────────────────────────────────────────────────────────────

fn arg(name: &str, default: &str) -> String {
    let args: Vec<String> = std::env::args().collect();
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| default.to_string())
}

fn flag(name: &str) -> bool {
    std::env::args().any(|a| a == name)
}

// ─── Exact relations ─────────────────────────────────────────────────────────

/// Deflection angle `θ(β, M)` from the θ–β–M relation, radians in, radians out.
///
/// `tan θ = 2 cot β (M² sin²β − 1) / (M² (γ + cos 2β) + 2)` — Anderson,
/// *Modern Compressible Flow*, eq. (4.17); equivalently Liepmann & Roshko §4.
fn theta_of_beta(beta: f64, m: f64, g: f64) -> f64 {
    let s = beta.sin();
    let num = 2.0 / beta.tan() * (m * m * s * s - 1.0);
    let den = m * m * (g + (2.0 * beta).cos()) + 2.0;
    (num / den).atan()
}

/// The **weak** solution `β(θ, M)` of the θ–β–M relation, by bisection between
/// the Mach angle and the detachment angle. `None` if `θ` exceeds `θ_max(M)`
/// (detached shock — no attached-wedge solution exists).
fn beta_weak(theta: f64, m: f64, g: f64) -> Option<f64> {
    let mu = (1.0 / m).asin(); // Mach angle: θ = 0
                               // β at θ_max: scan for the maximum of θ(β).
    let n = 200_000;
    let (mut b_best, mut t_best) = (mu, 0.0);
    for i in 0..=n {
        let b = mu + (std::f64::consts::FRAC_PI_2 - mu) * i as f64 / n as f64;
        let t = theta_of_beta(b, m, g);
        if t > t_best {
            t_best = t;
            b_best = b;
        }
    }
    if theta >= t_best {
        return None;
    }
    // θ(β) is monotone increasing on [mu, b_best]; bisect there for the weak root.
    let (mut lo, mut hi) = (mu, b_best);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if theta_of_beta(mid, m, g) < theta {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Static density ratio across a normal shock at `M`.
fn normal_shock_rho_ratio(m: f64, g: f64) -> f64 {
    ((g + 1.0) * m * m) / ((g - 1.0) * m * m + 2.0)
}

/// Static pressure ratio across a normal shock at `M`.
fn normal_shock_p_ratio(m: f64, g: f64) -> f64 {
    (2.0 * g * m * m - (g - 1.0)) / (g + 1.0)
}

/// Billig (1967) bow-shock standoff correlation for a **circular cylinder**:
/// `Δ/R = 0.386 exp(4.67 / M²)`.
fn billig_standoff_over_r(m: f64) -> f64 {
    0.386 * (4.67 / (m * m)).exp()
}

/// Least-squares fit of `x = a + b·y`. Returns `(a, b)`.
fn fit_line(pts: &[(f64, f64)]) -> (f64, f64) {
    let n = pts.len() as f64;
    let (mut sy, mut syy, mut sx, mut sxy) = (0.0, 0.0, 0.0, 0.0);
    for &(y, x) in pts {
        sy += y;
        syy += y * y;
        sx += x;
        sxy += y * x;
    }
    let det = n * syy - sy * sy;
    if det.abs() < 1e-300 {
        return (sx / n, 0.0);
    }
    ((sx * syy - sy * sxy) / det, (n * sxy - sy * sx) / det)
}

// ─── Marching ────────────────────────────────────────────────────────────────

/// What one march produced.
struct RunResult {
    label: String,
    steps: u64,
    secs: f64,
    reached: bool,
    rel: f64,
    stop_reason: &'static str,
    /// Interior conserved state, in `(i, j, k)` order.
    interior: Vec<ConsVar>,
    /// The full storage array including ghosts, for the bitwise identity gate.
    raw: Vec<ConsVar>,
    hist_csv: String,
    ratio_mean: f64,
    ratio_max: f64,
    n_capped: usize,
    dt_spread: f64,
}

fn interior_state(app: &App) -> Vec<ConsVar> {
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let [ni, nj, nk] = mesh.dims();
    let mut v = Vec::with_capacity(ni * nj * nk);
    for i in 0..ni {
        for j in 0..nj {
            for k in 0..nk {
                v.push(state.u[mesh.idx(i, j, k)]);
            }
        }
    }
    v
}

/// March to steadiness, a step cap or a wall-clock cap, whichever comes first.
fn march(app: &mut App, label: &str, max_steps: u64, max_secs: f64) -> RunResult {
    let t0 = Instant::now();
    let mut stop_reason = "max_steps";
    loop {
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if step >= max_steps {
            break;
        }
        if app
            .get_resource_ref::<SteadyState>()
            .map(|s| s.reached)
            .unwrap_or(false)
        {
            stop_reason = "steady";
            break;
        }
        if app
            .get_resource_ref::<SteadyState>()
            .map(|s| s.diverged)
            .unwrap_or(false)
        {
            stop_reason = "diverged";
            break;
        }
        if max_secs > 0.0 && t0.elapsed().as_secs_f64() >= max_secs {
            stop_reason = "wall_clock";
            break;
        }
        app.run();
    }
    let secs = t0.elapsed().as_secs_f64();
    let steps = app.get_resource_ref::<SolverState>().unwrap().step;
    let (reached, rel) = app
        .get_resource_ref::<SteadyState>()
        .map(|s| (s.reached, s.rel))
        .unwrap_or((false, f64::NAN));
    let hist_csv = app
        .get_resource_ref::<ResidualHistory>()
        .map(|h| h.to_csv())
        .unwrap_or_default();
    let (ratio_mean, ratio_max, n_capped, dt_spread) = app
        .get_resource_ref::<LocalTimeStep>()
        .map(|l| {
            (
                l.ratio_mean,
                l.ratio_max,
                l.n_clamped_high,
                if l.dt_min > 0.0 {
                    l.dt_max / l.dt_min
                } else {
                    f64::NAN
                },
            )
        })
        .unwrap_or((1.0, 1.0, 0, f64::NAN));
    let raw = {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let u = reg.get::<CfdState>().unwrap().u.clone();
        u
    };
    RunResult {
        label: label.to_string(),
        steps,
        secs,
        reached,
        rel,
        stop_reason,
        interior: interior_state(app),
        raw,
        hist_csv,
        ratio_mean,
        ratio_max,
        n_capped,
        dt_spread,
    }
}

/// Worst relative difference in each conserved component between two runs,
/// normalised on the freestream state. Returns `(rho, max over all five)`.
fn field_difference(a: &[ConsVar], b: &[ConsVar], scale: &ConsVar) -> (f64, f64) {
    assert_eq!(a.len(), b.len(), "field sizes differ");
    let s = [
        scale.rho.abs().max(1e-300),
        (scale.rho_u.abs()).max(scale.rho.abs() * 1e-3).max(1e-300),
        (scale.rho_u.abs()).max(scale.rho.abs() * 1e-3).max(1e-300),
        (scale.rho_u.abs()).max(scale.rho.abs() * 1e-3).max(1e-300),
        scale.rho_e.abs().max(1e-300),
    ];
    let mut d_rho = 0.0f64;
    let mut d_all = 0.0f64;
    for (x, y) in a.iter().zip(b.iter()) {
        let dv = [
            (x.rho - y.rho).abs() / s[0],
            (x.rho_u - y.rho_u).abs() / s[1],
            (x.rho_v - y.rho_v).abs() / s[2],
            (x.rho_w - y.rho_w).abs() / s[3],
            (x.rho_e - y.rho_e).abs() / s[4],
        ];
        d_rho = d_rho.max(dv[0]);
        for v in dv {
            d_all = d_all.max(v);
        }
    }
    (d_rho, d_all)
}

/// FNV-1a over the bit patterns of every conserved component, ghosts included.
fn digest(u: &[ConsVar]) -> u64 {
    fn eat(h: &mut u64, x: f64) {
        for b in x.to_bits().to_le_bytes() {
            *h ^= b as u64;
            *h = h.wrapping_mul(0x1000_0000_01b3);
        }
    }
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for c in u {
        eat(&mut h, c.rho);
        eat(&mut h, c.rho_u);
        eat(&mut h, c.rho_v);
        eat(&mut h, c.rho_w);
        eat(&mut h, c.rho_e);
    }
    h
}

fn write_csv(out: &str, name: &str, body: &str) {
    if out.is_empty() || body.is_empty() {
        return;
    }
    let _ = std::fs::create_dir_all(out);
    let path = format!("{out}/{name}");
    if let Err(e) = std::fs::write(&path, body) {
        eprintln!("# WARNING: could not write {path}: {e}");
    }
}

// ─── Case 1: attached oblique shock on a wedge ───────────────────────────────

/// Wedge-frame setup: the wedge surface is the `x` axis (a slip wall at
/// `y = 0`) and the freestream enters at `−θ` to it, so the wall turns the flow
/// by `+θ` and an attached oblique shock leaves the origin. The shock angle to
/// the wall is `σ = β − θ` with `β` the usual angle to the freestream, which is
/// what the θ–β–M relation gives.
///
/// No immersed body is needed — the whole case is boundary conditions, so the
/// only thing under test is the time stepping.
fn build_wedge(
    n: usize,
    mach: f64,
    theta: f64,
    cfl: f64,
    muscl: bool,
    lts: Option<LocalTimeStepConfig>,
    crit: SteadyCriterion,
) -> (App, ConsVar, f64) {
    let dx = 1.0 / n as f64;
    let nx = 2 * n;
    // Span sized from the exact shock angle: at M 3 / theta 15 deg the shock
    // leaves the outflow at y = 2/tan(beta - theta) = 0.62, so a 0.8-tall
    // domain is crossed by the shock over nearly its whole height and the top
    // (inflow) boundary never meets it.
    let ny = (0.8 * n as f64).round() as usize;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [nx as f64 * dx, ny as f64 * dx, dx],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let rho_inf = 1.0;
    let p_inf = 1.0 / GAMMA;
    let a_inf = (GAMMA * p_inf / rho_inf).sqrt();
    let v_inf = mach * a_inf;
    let eos = IdealGas::air();
    let freestream = eos.prim_to_cons(&PrimVar::new(
        rho_inf,
        v_inf * theta.cos(),
        -v_inf * theta.sin(),
        0.0,
        p_inf,
        p_inf / (rho_inf * R_GAS),
    ));
    let init = move |_x: Vec3| freestream;

    let inflow = || SupersonicInflow {
        rho: rho_inf,
        u: v_inf * theta.cos(),
        v: -v_inf * theta.sin(),
        w: 0.0,
        p: p_inf,
    };
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, inflow())
        .with(BoundarySide::XHi, SupersonicOutflow)
        // The wedge surface.
        .with(BoundarySide::YLo, SlipWall)
        // The top boundary is an *inflow* (the freestream has v < 0), so it is
        // held at the freestream. The domain is sized so the shock leaves
        // through XHi below the top corner and never meets it.
        .with(BoundarySide::YHi, inflow())
        .with_axis(2, SlipWall); // 2-D span

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs));
    if muscl {
        app.add_plugins(MusclPlugin::<UniformMesh>::hllc());
    } else {
        app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: false,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::every_step())
        .add_plugins(SteadyStopPlugin::new(crit));
    if let Some(cfg) = lts {
        app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(cfg));
    }
    app.prepare();
    (app, freestream, dx)
}

/// Shock angle `β` (degrees from the freestream) measured off the converged
/// field, plus the measured post-shock pressure ratio and the number of columns
/// the front was found on.
///
/// The scan runs along **y**, column by column, not along `x` row by row. The
/// shock here lies at `σ = β − θ ≈ 17°` to the `x` axis, so a row-wise scan
/// crosses it at a glancing 73° and smears the jump over `t/cos 73° ≈ 3.4 t`;
/// measured, that puts `|∂ρ/∂x|` *below* a physically-set gradient floor and the
/// locator reports no front at all. A column scan crosses the same shock at 17°
/// from normal (`t/cos 17° ≈ 1.05 t`) and sees essentially the full jump.
/// `cfd_diag::locate_front` is agnostic about which coordinate it is given, so
/// this is the same locator, not a second one.
fn measure_wedge(
    app: &App,
    mach: f64,
    theta: f64,
    dx: f64,
    g_min_frac: f64,
) -> Option<(f64, f64, usize)> {
    let eos = IdealGas::air();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let [ni, nj, _] = mesh.dims();

    let rho_inf = 1.0;
    let p_inf = 1.0 / GAMMA;
    // Gradient floor from the physics: `g_min_frac` of the exact density jump
    // spread over one cell. The exact β enters the *floor* only, never the
    // answer. The default 0.1 rejects anything carrying less than a tenth of
    // the full jump across a cell, which is all the floor has to do here: away
    // from the shock this flow is *exactly* uniform (∂ρ/∂y ≡ 0), so the floor
    // is guarding against locator noise, not against a competing real gradient.
    // It must not be set higher: a 1st-order HLLC shock is captured over 4–5
    // cells, so a 0.25 floor (fine for MUSCL) rejects the shock itself —
    // measured, that is exactly what happened on the first attempt.
    let beta_x = beta_weak(theta, mach, GAMMA).expect("attached solution expected");
    let rho2 = rho_inf * normal_shock_rho_ratio(mach * beta_x.sin(), GAMMA);
    let g_min = g_min_frac * (rho2 - rho_inf) / dx;

    let ys: Vec<f64> = (0..nj)
        .map(|j| mesh.cell_centroid(mesh.idx(0, j, 0))[1])
        .collect();
    // Skip the leading-edge corner (the first 15 % of the plate, where the
    // start-up structure and the finite-volume corner live) and the last 10 %
    // (within the shock's own thickness of the outflow boundary).
    let i_lo = (0.15 * ni as f64).round() as usize;
    let i_hi = (0.90 * ni as f64).round() as usize;
    let mut pts: Vec<(f64, f64)> = Vec::new();
    for i in i_lo..i_hi {
        let col: Vec<f64> = (0..nj).map(|j| state.u[mesh.idx(i, j, 0)].rho).collect();
        let x = mesh.cell_centroid(mesh.idx(i, 0, 0))[0];
        if let Some(h) = locate_front(
            Row::new(&ys, &col, dx),
            &SearchWindow::unbounded(),
            &FrontRule::GradientMax { g_min },
        ) {
            pts.push((x, h.x));
        }
    }
    if pts.len() < 5 {
        return None;
    }
    // y_s = a + b x with b = tan(sigma), sigma the shock angle to the wall.
    let (_, b) = fit_line(&pts);
    if !(b > 0.0) {
        return None;
    }
    let beta = b.atan() + theta;

    // Post-shock static pressure, sampled below the shock near the wall at the
    // last interior column but three (the flow behind an attached oblique shock
    // is uniform, so any station in that wedge will do).
    let j = (0.10 * nj as f64).round() as usize + 2;
    let p2 = eos.pressure(&state.u[mesh.idx(ni - 3, j.min(nj - 1), 0)]);
    Some((beta.to_degrees(), p2 / p_inf, pts.len()))
}

// ─── Case 2: Billig bow-shock standoff on a cylinder ─────────────────────────

/// The carbuncle bench's forebody-only hypersonic cylinder, with the ghost-cell
/// IBM. Plugin order follows that bench's note: the IBM plugins register before
/// the flux plugin so the slope pass sees fresh mirrored solid states.
fn build_billig(
    n: usize,
    mach: f64,
    cfl: f64,
    lts: Option<LocalTimeStepConfig>,
    crit: SteadyCriterion,
) -> (App, ConsVar, f64, f64) {
    let d = 1.0_f64;
    let radius = 0.5 * d;
    let dx = d / n as f64;
    let x_lo = -1.25;
    let x_hi = 0.0;
    let nx = ((x_hi - x_lo) / dx).round() as usize;
    let ny = 2 * n + 1; // odd ⇒ a row exactly on y = 0
    let y_half = 1.0 + 0.5 * dx;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [x_lo, -y_half, 0.0],
        bounds_hi: [x_hi, y_half, dx],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let rho_inf = 1.0;
    let p_inf = 1.0 / GAMMA;
    let a_inf = (GAMMA * p_inf / rho_inf).sqrt();
    let u_inf = mach * a_inf;
    let eos = IdealGas::air();
    let freestream = eos.prim_to_cons(&PrimVar::new(
        rho_inf,
        u_inf,
        0.0,
        0.0,
        p_inf,
        p_inf / (rho_inf * R_GAS),
    ));
    let init = move |_x: Vec3| freestream;

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow {
                rho: rho_inf,
                u: u_inf,
                v: 0.0,
                w: 0.0,
                p: p_inf,
            },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(GhostCellIbmPlugin)
        .add_plugins(CylinderIbmPlugin::new(
            Cylinder {
                center_xy: [0.0, 0.0],
                radius,
            },
            freestream,
        ))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: false,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::every_step())
        .add_plugins(SteadyStopPlugin::new(crit));
    if let Some(cfg) = lts {
        app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(cfg));
    }
    app.prepare();
    (app, freestream, dx, radius)
}

/// Standoff `Δ/R` off the converged field, via `cfd_diag`.
fn measure_billig(app: &App, dx: f64, radius: f64, mach: f64) -> Option<f64> {
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let rho2 = normal_shock_rho_ratio(mach, GAMMA);
    let g_min = 0.25 * (rho2 - 1.0) / dx;
    blunt_body_standoff(&*mesh, dx, radius, g_min, |c| state.u[c].rho).map(|d| d / radius)
}

// ─── Case 3: the stiff mesh — where local time stepping actually pays ────────

/// Geometric cell widths along y, smallest at the wall. Returns `ny + 1` edges.
fn stretched_y_edges(ny: usize, y_hi: f64, growth: f64) -> Vec<f64> {
    let mut w = Vec::with_capacity(ny);
    let mut cur = 1.0;
    for _ in 0..ny {
        w.push(cur);
        cur *= growth;
    }
    let total: f64 = w.iter().sum();
    let mut edges = Vec::with_capacity(ny + 1);
    let mut y = 0.0;
    edges.push(0.0);
    for wi in &w {
        y += wi / total * y_hi;
        edges.push(y);
    }
    edges
}

/// Supersonic flow along `x` through a wall-clustered channel, **with the
/// viscous terms on**. A uniform freestream is an exact steady solution of this
/// configuration (`v = w = 0`, so the slip walls are satisfied identically and
/// the viscous stresses vanish), so the converged answer is known in closed
/// form; the initial condition perturbs the density in the middle and the
/// perturbation convects out.
///
/// This is the configuration the plugin exists for, reduced to its numerical
/// essentials: the wall-normal spacing varies by `growth^(ny-1)`, so the
/// per-cell stability limit varies by about that factor and a global-`dt` march
/// advances the outer cells far below their own limit. It is a *verification* of
/// the time-stepping equivalence on a stiff mesh, not a physical validation —
/// there is no boundary layer here, only the stiffness a boundary-layer mesh
/// carries.
fn build_stiff(
    nx: usize,
    ny: usize,
    growth: f64,
    mach: f64,
    cfl: f64,
    lts: Option<LocalTimeStepConfig>,
    crit: SteadyCriterion,
) -> (App, ConsVar, f64) {
    let x_hi = 1.0;
    let y_hi = 0.25;
    let dx = x_hi / nx as f64;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [x_hi, y_hi, dx],
        x_edges: None,
        y_edges: Some(stretched_y_edges(ny, y_hi, growth)),
        z_edges: None,
    };

    let rho_inf = 1.0;
    let p_inf = 1.0e5;
    let t_inf = p_inf / (rho_inf * R_GAS);
    let a_inf = (GAMMA * p_inf / rho_inf).sqrt();
    let u_inf = mach * a_inf;
    let eos = IdealGas::air();
    let freestream = eos.prim_to_cons(&PrimVar::new(rho_inf, u_inf, 0.0, 0.0, p_inf, t_inf));
    let init = move |x: Vec3| {
        let r = ((x[0] - 0.5) / 0.15).powi(2) + ((x[1] - 0.12) / 0.06).powi(2);
        let f = 1.0 + 0.3 * (-r).exp();
        ConsVar {
            rho: freestream.rho * f,
            rho_u: freestream.rho_u * f,
            rho_v: 0.0,
            rho_w: 0.0,
            rho_e: freestream.rho_e * f,
        }
    };

    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow {
                rho: rho_inf,
                u: u_inf,
                v: 0.0,
                w: 0.0,
                p: p_inf,
            },
        )
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: true,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::every_step())
        .add_plugins(SteadyStopPlugin::new(crit));
    if let Some(cfg) = lts {
        app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(cfg));
    }
    app.prepare();
    (app, freestream, dx)
}

/// `max |rho - rho_inf| / rho_inf` over the interior: the distance from the
/// exact steady solution.
fn measure_stiff(app: &App, fs: &ConsVar) -> f64 {
    interior_state(app)
        .iter()
        .fold(0.0f64, |acc, u| acc.max((u.rho - fs.rho).abs() / fs.rho))
}

#[allow(clippy::too_many_arguments)]
fn case_stiff(
    nx: usize,
    ny: usize,
    growth: f64,
    mach: f64,
    cfl: f64,
    crit: SteadyCriterion,
    lts_cfg: LocalTimeStepConfig,
    max_steps: u64,
    max_secs: f64,
    band_field: f64,
    band_speedup: f64,
    band_exact: f64,
    out: &str,
) -> CaseOutcome {
    println!("\n# ── case: stiff wall-clustered mesh, viscous ─────────────────────");
    println!(
        "# M_inf = {mach}  grid = {nx} x {ny} x 1, geometric y growth {growth} \
         (dy_max/dy_min = {:.0})  viscous (Sutherland)  HLLC 1st order",
        growth.powi(ny as i32 - 1)
    );
    println!("# exact steady solution: the undisturbed freestream (v = w = 0 satisfies the slip walls and kills the viscous stresses)");

    let (mut g, fs, _dx) = build_stiff(nx, ny, growth, mach, cfl, None, crit);
    let rg = march(&mut g, "global", max_steps, max_secs);
    print_run(&rg);
    let (mut l, _, _) = build_stiff(nx, ny, growth, mach, cfl, Some(lts_cfg), crit);
    let rl = march(&mut l, "local", max_steps, max_secs);
    print_run(&rl);

    write_csv(
        out,
        &format!("stiff_n{nx}x{ny}_global_residual.csv"),
        &rg.hist_csv,
    );
    write_csv(
        out,
        &format!("stiff_n{nx}x{ny}_local_residual.csv"),
        &rl.hist_csv,
    );

    let (d_rho, d_all) = field_difference(&rg.interior, &rl.interior, &fs);
    let eg = measure_stiff(&g, &fs);
    let el = measure_stiff(&l, &fs);
    let mut pass = rg.reached && rl.reached;
    if !pass {
        println!("# FAIL: both runs must reach the same steadiness criterion to be compared");
    }
    println!("# field agreement: max |d rho|/rho_inf = {d_rho:.3e}   max over all 5 vars = {d_all:.3e}   (band {band_field:.1e})");
    pass &= d_all <= band_field;
    println!("# distance from the exact steady solution: global {eg:.3e}   local {el:.3e}   (band {band_exact:.1e})");
    pass &= eg <= band_exact && el <= band_exact;

    let speedup_steps = rg.steps as f64 / rl.steps.max(1) as f64;
    let speedup_wall = rg.secs / rl.secs.max(1e-9);
    println!(
        "# speedup to steadiness: steps x{speedup_steps:.2}   wall-clock x{speedup_wall:.2}   \
         (band x{band_speedup} wall-clock)   per-cell dt spread dt_max/dt_min = {:.0}, capped at \
         r_max = {:.1} on {} cells",
        rl.dt_spread, rl.ratio_max, rl.n_capped
    );
    pass &= speedup_wall >= band_speedup;
    println!("# {} stiff", verdict(pass));
    CaseOutcome {
        name: "stiff",
        rows: vec![
            format!(
                "stiff,{nx},{mach},0,global,{},{:.4},{},{:.6e},0,{:.6e},{:.6e},{:.3},{:.3}",
                rg.steps, rg.secs, rg.reached, eg, d_rho, d_all, rg.ratio_mean, rg.ratio_max
            ),
            format!(
                "stiff,{nx},{mach},0,local,{},{:.4},{},{:.6e},0,{:.6e},{:.6e},{:.3},{:.3}",
                rl.steps, rl.secs, rl.reached, el, d_rho, d_all, rl.ratio_mean, rl.ratio_max
            ),
        ],
        pass,
    }
}

// ─── Case 4: the time-accuracy guard ─────────────────────────────────────────

/// A Sod tube, deliberately *unsteady*. Three configurations are run:
/// the plugin absent, the plugin present at its default (disabled) config, and
/// the plugin enabled. The first two must agree bitwise; the third must not,
/// which is the measured statement of why the default is `off`.
fn build_sod(n: usize, cfl: f64, lts: Option<LocalTimeStepConfig>) -> (App, ConsVar) {
    let mesh_cfg = UniformMeshConfig {
        nx: n,
        ny: 4,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 4.0 / n as f64, 1.0 / n as f64],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let eos = IdealGas::air();
    let left = eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 1.0, 1.0 / (1.0 * R_GAS)));
    let right = eos.prim_to_cons(&PrimVar::new(
        0.125,
        0.0,
        0.0,
        0.0,
        0.1,
        0.1 / (0.125 * R_GAS),
    ));
    let init = move |x: Vec3| if x[0] < 0.5 { left } else { right };

    let bcs = BoundaryRegistry::default()
        .with_axis(0, SupersonicOutflow) // zero-gradient: the waves never reach the ends
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: false,
        }))
        .add_plugins(ResidualMonitorPlugin::<UniformMesh>::every_step());
    if let Some(cfg) = lts {
        app.add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::new(cfg));
    }
    app.prepare();
    (app, left)
}

// ─── Reporting ───────────────────────────────────────────────────────────────

fn verdict(pass: bool) -> &'static str {
    if pass {
        "PASS"
    } else {
        "FAIL"
    }
}

fn print_run(r: &RunResult) {
    println!(
        "#   {:<8} steps = {:>7}  wall = {:>8.2} s  stop = {:<11} rel_resid = {:.3e}  \
         r_mean = {:.2}  r_max = {:.2}  capped = {}  dt_max/dt_min = {:.2}",
        r.label,
        r.steps,
        r.secs,
        r.stop_reason,
        r.rel,
        r.ratio_mean,
        r.ratio_max,
        r.n_capped,
        r.dt_spread,
    );
}

struct CaseOutcome {
    name: &'static str,
    rows: Vec<String>,
    pass: bool,
}

// ─── Cases ───────────────────────────────────────────────────────────────────

#[allow(clippy::too_many_arguments)]
fn case_wedge(
    n: usize,
    mach: f64,
    theta_deg: f64,
    cfl: f64,
    muscl: bool,
    crit: SteadyCriterion,
    lts_cfg: LocalTimeStepConfig,
    max_steps: u64,
    max_secs: f64,
    band_field: f64,
    band_obs_cells: f64,
    band_speedup: f64,
    g_min_frac: f64,
    out: &str,
) -> CaseOutcome {
    let theta = theta_deg.to_radians();
    let beta_exact = beta_weak(theta, mach, GAMMA).expect("attached oblique shock expected");
    let p_ratio_exact = normal_shock_p_ratio(mach * beta_exact.sin(), GAMMA);
    println!("\n# ── case: oblique shock on a wedge ──────────────────────────────");
    println!(
        "# M_inf = {mach}  theta = {theta_deg} deg  gamma = {GAMMA}  inviscid  \
              flux = {}",
        if muscl {
            "MUSCL-HLLC (minmod)"
        } else {
            "HLLC 1st order"
        }
    );
    println!(
        "# exact (theta-beta-M, Anderson eq. 4.17): beta = {:.5} deg   p2/p_inf = {:.5}",
        beta_exact.to_degrees(),
        p_ratio_exact
    );

    let (mut g, fs, dx) = build_wedge(n, mach, theta, cfl, muscl, None, crit);
    let rg = march(&mut g, "global", max_steps, max_secs);
    print_run(&rg);
    let (mut l, _, _) = build_wedge(n, mach, theta, cfl, muscl, Some(lts_cfg), crit);
    let rl = march(&mut l, "local", max_steps, max_secs);
    print_run(&rl);

    write_csv(
        out,
        &format!("wedge_n{n}_global_residual.csv"),
        &rg.hist_csv,
    );
    write_csv(out, &format!("wedge_n{n}_local_residual.csv"), &rl.hist_csv);

    let (d_rho, d_all) = field_difference(&rg.interior, &rl.interior, &fs);
    let mg = measure_wedge(&g, mach, theta, dx, g_min_frac);
    let ml = measure_wedge(&l, mach, theta, dx, g_min_frac);
    let mut rows = Vec::new();
    let mut pass = rg.reached && rl.reached;
    if !pass {
        println!("# FAIL: both runs must reach the same steadiness criterion to be compared");
    }
    println!("# field agreement: max |d rho|/rho_inf = {d_rho:.3e}   max over all 5 vars = {d_all:.3e}   (band {band_field:.1e})");
    pass &= d_all <= band_field;

    match (mg, ml) {
        (Some((bg, pg, ng)), Some((bl, pl, nl))) => {
            // The observable band is in cells of front position: convert the
            // angle difference at the fitting box's mid-height.
            // y_s(x) = x tan(sigma), sigma = beta - theta, so the two measured
            // angles imply front positions differing by x*(tan s_g - tan s_l)
            // at the mid-station of the fit box.
            let x_mid = 0.5 * (0.15 + 0.90) * 2.0 * n as f64 * dx;
            let tan = |beta_deg: f64| (beta_deg - theta_deg).to_radians().tan();
            let cells = (x_mid * (tan(bg) - tan(bl))).abs() / dx;
            println!(
                "# beta: global {:.5} deg ({ng} rows)   local {:.5} deg ({nl} rows)   \
                 diff = {:.2e} deg = {:.3e} cells of front position (band {band_obs_cells} cells)",
                bg,
                bl,
                (bg - bl).abs(),
                cells
            );
            println!(
                "# beta error vs exact: global {:+.4} deg   local {:+.4} deg   (reported, \
                 not gated here — the discretisation error is the subject of the oblique-shock bench)",
                bg - beta_exact.to_degrees(),
                bl - beta_exact.to_degrees()
            );
            println!("# p2/p_inf: exact {p_ratio_exact:.4}   global {pg:.4}   local {pl:.4}");
            pass &= cells <= band_obs_cells;
            rows.push(format!(
                "wedge,{n},{mach},{theta_deg},global,{},{:.4},{},{:.6},{:.6},{:.6e},{:.6e},{:.3},{:.3}",
                rg.steps, rg.secs, rg.reached, bg, pg, d_rho, d_all, rg.ratio_mean, rg.ratio_max
            ));
            rows.push(format!(
                "wedge,{n},{mach},{theta_deg},local,{},{:.4},{},{:.6},{:.6},{:.6e},{:.6e},{:.3},{:.3}",
                rl.steps, rl.secs, rl.reached, bl, pl, d_rho, d_all, rl.ratio_mean, rl.ratio_max
            ));
        }
        _ => {
            println!(
                "# FAIL: the shock front was not located on enough rows (global: {}, local: {})",
                mg.is_some(),
                ml.is_some()
            );
            pass = false;
        }
    }

    let speedup_steps = rg.steps as f64 / rl.steps.max(1) as f64;
    let speedup_wall = rg.secs / rl.secs.max(1e-9);
    println!(
        "# speedup to steadiness: steps x{speedup_steps:.2}   wall-clock x{speedup_wall:.2}   \
         REPORTED, NOT GATED (see README: dt_max/dt_min above is ~1 on a uniform inviscid \
         mesh, so there is no spread here to exploit; G3 is gated on the `stiff` case)"
    );
    let _ = band_speedup;
    println!("# {} wedge", verdict(pass));
    CaseOutcome {
        name: "wedge",
        rows,
        pass,
    }
}

#[allow(clippy::too_many_arguments)]
fn case_billig(
    n: usize,
    mach: f64,
    cfl: f64,
    crit: SteadyCriterion,
    lts_cfg: LocalTimeStepConfig,
    max_steps: u64,
    max_secs: f64,
    band_field: f64,
    band_obs_cells: f64,
    band_speedup: f64,
    out: &str,
) -> CaseOutcome {
    println!("\n# ── case: Billig bow-shock standoff on a cylinder ───────────────");
    println!("# M_inf = {mach}  gamma = {GAMMA}  inviscid  flux = HLLC 1st order  cells/D = {n}");
    println!(
        "# Billig 1967 correlation (cylinder): Delta/R = 0.386 exp(4.67/M^2) = {:.5}",
        billig_standoff_over_r(mach)
    );

    let (mut g, fs, dx, radius) = build_billig(n, mach, cfl, None, crit);
    let rg = march(&mut g, "global", max_steps, max_secs);
    print_run(&rg);
    let (mut l, _, _, _) = build_billig(n, mach, cfl, Some(lts_cfg), crit);
    let rl = march(&mut l, "local", max_steps, max_secs);
    print_run(&rl);

    write_csv(
        out,
        &format!("billig_n{n}_global_residual.csv"),
        &rg.hist_csv,
    );
    write_csv(
        out,
        &format!("billig_n{n}_local_residual.csv"),
        &rl.hist_csv,
    );

    let (d_rho, d_all) = field_difference(&rg.interior, &rl.interior, &fs);
    let sg = measure_billig(&g, dx, radius, mach);
    let sl = measure_billig(&l, dx, radius, mach);
    let mut rows = Vec::new();
    let mut pass = rg.reached && rl.reached;
    if !pass {
        println!("# FAIL: both runs must reach the same steadiness criterion to be compared");
    }
    println!("# field agreement: max |d rho|/rho_inf = {d_rho:.3e}   max over all 5 vars = {d_all:.3e}   (band {band_field:.1e})");
    pass &= d_all <= band_field;

    match (sg, sl) {
        (Some(a), Some(b)) => {
            let cells = (a - b).abs() * radius / dx;
            println!(
                "# standoff Delta/R: global {a:.6}   local {b:.6}   diff = {:.3e} = {cells:.3e} cells (band {band_obs_cells} cells)",
                (a - b).abs()
            );
            println!(
                "# vs Billig correlation: global {:+.2} %   local {:+.2} %   (reported, not \
                 gated here — the correlation comparison is the subject of the Billig bench)",
                100.0 * (a / billig_standoff_over_r(mach) - 1.0),
                100.0 * (b / billig_standoff_over_r(mach) - 1.0)
            );
            pass &= cells <= band_obs_cells;
            rows.push(format!(
                "billig,{n},{mach},0,global,{},{:.4},{},{:.6},0,{:.6e},{:.6e},{:.3},{:.3}",
                rg.steps, rg.secs, rg.reached, a, d_rho, d_all, rg.ratio_mean, rg.ratio_max
            ));
            rows.push(format!(
                "billig,{n},{mach},0,local,{},{:.4},{},{:.6},0,{:.6e},{:.6e},{:.3},{:.3}",
                rl.steps, rl.secs, rl.reached, b, d_rho, d_all, rl.ratio_mean, rl.ratio_max
            ));
        }
        _ => {
            println!(
                "# FAIL: no bow shock located in the search window (global: {}, local: {})",
                sg.is_some(),
                sl.is_some()
            );
            pass = false;
        }
    }

    let speedup_steps = rg.steps as f64 / rl.steps.max(1) as f64;
    let speedup_wall = rg.secs / rl.secs.max(1e-9);
    println!(
        "# speedup to steadiness: steps x{speedup_steps:.2}   wall-clock x{speedup_wall:.2}   \
         REPORTED, NOT GATED (see README: dt_max/dt_min above is ~1 on a uniform inviscid \
         mesh, so there is no spread here to exploit; G3 is gated on the `stiff` case)"
    );
    let _ = band_speedup;
    println!("# {} billig", verdict(pass));
    CaseOutcome {
        name: "billig",
        rows,
        pass,
    }
}

fn case_timeaccurate(n: usize, cfl: f64, steps: u64, out: &str) -> CaseOutcome {
    println!("\n# ── case: time-accurate runs are unaffected (Sod tube) ──────────");
    println!("# nx = {n}  CFL = {cfl}  steps = {steps}  SSP-RK3, HLLC 1st order");

    let (mut a, fs) = build_sod(n, cfl, None);
    let ra = march(&mut a, "absent", steps, 0.0);
    let (mut b, _) = build_sod(n, cfl, Some(LocalTimeStepConfig::default()));
    let rb = march(&mut b, "disabled", steps, 0.0);
    let (mut c, _) = build_sod(
        n,
        cfl,
        Some(LocalTimeStepConfig {
            enabled: true,
            ..Default::default()
        }),
    );
    let rc = march(&mut c, "enabled", steps, 0.0);
    print_run(&ra);
    print_run(&rb);
    print_run(&rc);

    write_csv(out, &format!("sod_n{n}_absent_residual.csv"), &ra.hist_csv);
    write_csv(
        out,
        &format!("sod_n{n}_disabled_residual.csv"),
        &rb.hist_csv,
    );
    write_csv(out, &format!("sod_n{n}_enabled_residual.csv"), &rc.hist_csv);

    let (da, db) = (digest(&ra.raw), digest(&rb.raw));
    let dc = digest(&rc.raw);
    let bitwise = ra.raw.len() == rb.raw.len()
        && ra.raw.iter().zip(rb.raw.iter()).all(|(x, y)| {
            x.rho.to_bits() == y.rho.to_bits()
                && x.rho_u.to_bits() == y.rho_u.to_bits()
                && x.rho_v.to_bits() == y.rho_v.to_bits()
                && x.rho_w.to_bits() == y.rho_w.to_bits()
                && x.rho_e.to_bits() == y.rho_e.to_bits()
        });
    let clock_same = {
        let ta = a.get_resource_ref::<SolverState>().unwrap().time;
        let tb = b.get_resource_ref::<SolverState>().unwrap().time;
        ta.to_bits() == tb.to_bits()
    };
    println!("# digest: plugin absent 0x{da:016x}   plugin disabled 0x{db:016x}   plugin enabled 0x{dc:016x}");
    println!("# bitwise identical (absent vs disabled, ghosts included): {bitwise}");
    println!("# clock identical: {clock_same}");

    let (_, d_enabled) = field_difference(&ra.interior, &rc.interior, &fs);
    println!(
        "# with the plugin ENABLED the same Sod run differs by {d_enabled:.3e} (relative, \
         max over all 5 vars) — reported, not gated: local time stepping is not time-accurate, \
         which is exactly why `enabled` defaults to false"
    );
    if d_enabled < 1e-6 {
        println!(
            "# NOTE: the enabled run barely moved; this Sod case has little dt spread, so it is \
             a weak demonstration of the second half of the claim"
        );
    }

    let pass = bitwise && clock_same && da == db;
    println!("# {} timeaccurate", verdict(pass));
    CaseOutcome {
        name: "timeaccurate",
        rows: vec![format!(
            "sod,{n},0,0,absent_vs_disabled,{},{:.4},{},0,0,0,0,1.000,1.000",
            ra.steps, ra.secs, bitwise
        )],
        pass,
    }
}

// ─── main ────────────────────────────────────────────────────────────────────

fn main() {
    let case = arg("--case", "all");
    let out = arg("--out", "");
    let cfl: f64 = arg("--cfl", "0.4").parse().expect("--cfl");
    let max_secs: f64 = arg("--max-secs", "600").parse().expect("--max-secs");
    let max_steps: u64 = arg("--max-steps", "400000").parse().expect("--max-steps");
    let rel_tol: f64 = arg("--rel-tol", "1e-8").parse().expect("--rel-tol");
    let patience: usize = arg("--patience", "5").parse().expect("--patience");
    let min_steps: u64 = arg("--min-steps", "50").parse().expect("--min-steps");
    let max_ratio: f64 = arg("--max-ratio", "50").parse().expect("--max-ratio");
    let ramp: u64 = arg("--ramp", "200").parse().expect("--ramp");
    // Pass bands, fixed in README.md before the first run.
    let band_field: f64 = arg("--band-field", "1e-3").parse().expect("--band-field");
    let band_obs_cells: f64 = arg("--band-obs-cells", "0.25")
        .parse()
        .expect("--band-obs-cells");
    let band_speedup: f64 = arg("--band-speedup", "1.2")
        .parse()
        .expect("--band-speedup");

    let n_wedge: usize = arg("--n-wedge", "60").parse().expect("--n-wedge");
    let n_billig: usize = arg("--n-billig", "20").parse().expect("--n-billig");
    let n_sod: usize = arg("--n-sod", "200").parse().expect("--n-sod");
    let nx_stiff: usize = arg("--nx-stiff", "48").parse().expect("--nx-stiff");
    let ny_stiff: usize = arg("--ny-stiff", "24").parse().expect("--ny-stiff");
    let growth: f64 = arg("--growth", "1.25").parse().expect("--growth");
    let mach_stiff: f64 = arg("--mach-stiff", "3.0").parse().expect("--mach-stiff");
    let band_exact: f64 = arg("--band-exact", "1e-6").parse().expect("--band-exact");
    let g_min_frac: f64 = arg("--wedge-gmin-frac", "0.1")
        .parse()
        .expect("--wedge-gmin-frac");
    let sod_steps: u64 = arg("--sod-steps", "300").parse().expect("--sod-steps");
    let mach_wedge: f64 = arg("--mach-wedge", "3.0").parse().expect("--mach-wedge");
    let theta_deg: f64 = arg("--theta", "15.0").parse().expect("--theta");
    let mach_billig: f64 = arg("--mach-billig", "8.0").parse().expect("--mach-billig");
    // First order by default. MUSCL+minmod measurably *stalls* the steady
    // residual on this case at ~7e-3 of peak (28 734 steps, measured
    // 2026-12-05) — classic limiter chatter at the captured shock — so the
    // equivalence gate would never get a converged pair to compare. `--muscl`
    // opts back in; see README "Where this test is weak".
    let muscl = flag("--muscl");

    let crit = SteadyCriterion {
        rel_tol,
        abs_tol_mass: 0.0,
        patience,
        min_steps,
        divergence_factor: 1e4,
        normalise_on_peak: true,
    };
    let lts_cfg = LocalTimeStepConfig {
        enabled: true,
        cfl: None,
        max_ratio,
        ramp_steps: ramp,
    };

    println!(
        "# bench_local_time_stepping — does per-cell CFL stepping reach the same answer, faster?"
    );
    println!("# plugin under test: cfd_steady::LocalTimeSteppingPlugin (+ ResidualMonitorPlugin, SteadyStopPlugin)");
    println!("# steadiness criterion (both modes, identical): max_m ||R_m||_2 / ||R_m^0||_2 <= {rel_tol:.1e}");
    println!("#   for {patience} consecutive steps, not before step {min_steps}; caps: {max_steps} steps / {max_secs} s per march");
    println!(
        "# LTS config: cfl inherited from the solver, max_ratio = {max_ratio}, ramp_steps = {ramp}"
    );
    println!("# PASS BANDS (fixed in README.md before the first run):");
    println!("#   G1 agreement   max relative |global - local| over all 5 conserved vars <= {band_field:.1e}");
    println!("#   G2 observable  |global - local| of the case observable <= {band_obs_cells} cells of front position");
    println!("#   G3 speedup     wall-clock to steadiness, global/local >= {band_speedup}x (same host, same process)");
    println!("#                  gated on the `stiff` case only; measured and reported on wedge/billig, where");
    println!("#                  the per-cell dt spread on a uniform inviscid mesh is ~1 by construction (README)");
    println!("#   G5 exact       `stiff` converges to the exact steady solution within {band_exact:.1e} in both modes");
    println!("#   G4 inert       plugin absent vs present-but-disabled: bitwise identical state and clock");
    let host = std::process::Command::new("hostname")
        .output()
        .ok()
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map(|s| s.trim().to_string())
        .unwrap_or_else(|| "unknown".into());
    println!("# host = {host}   (every timing number below is from this host)");

    let mut outcomes: Vec<CaseOutcome> = Vec::new();
    if case == "all" || case == "wedge" {
        outcomes.push(case_wedge(
            n_wedge,
            mach_wedge,
            theta_deg,
            cfl,
            muscl,
            crit,
            lts_cfg,
            max_steps,
            max_secs,
            band_field,
            band_obs_cells,
            band_speedup,
            g_min_frac,
            &out,
        ));
    }
    if case == "all" || case == "billig" {
        outcomes.push(case_billig(
            n_billig,
            mach_billig,
            cfl,
            crit,
            lts_cfg,
            max_steps,
            max_secs,
            band_field,
            band_obs_cells,
            band_speedup,
            &out,
        ));
    }
    if case == "all" || case == "stiff" {
        outcomes.push(case_stiff(
            nx_stiff,
            ny_stiff,
            growth,
            mach_stiff,
            cfl,
            crit,
            lts_cfg,
            max_steps,
            max_secs,
            band_field,
            band_speedup,
            band_exact,
            &out,
        ));
    }
    if case == "all" || case == "timeaccurate" {
        outcomes.push(case_timeaccurate(n_sod, cfl, sod_steps, &out));
    }
    if outcomes.is_empty() {
        eprintln!("--case must be one of: all | wedge | billig | stiff | timeaccurate");
        std::process::exit(64);
    }

    let mut summary = String::from(
        "case,n,mach,theta_deg,mode,steps,secs,reached,observable,p_ratio,d_rho,d_all,ratio_mean,ratio_max\n",
    );
    for o in &outcomes {
        for r in &o.rows {
            summary.push_str(r);
            summary.push('\n');
        }
    }
    write_csv(&out, "summary.csv", &summary);

    println!("\n# ── verdict ─────────────────────────────────────────────────────");
    let mut all = true;
    for o in &outcomes {
        println!("# {:<14} {}", o.name, verdict(o.pass));
        all &= o.pass;
    }
    println!("# host = {host}");
    println!("# OVERALL {}", verdict(all));
    if !all {
        std::process::exit(1);
    }
}
