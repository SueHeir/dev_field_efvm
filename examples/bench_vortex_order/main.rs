//! **The isentropic vortex as this repo's formal smooth-flow evidence.**
//!
//! Three gates, each with a band declared in `config.toml` *before* the sweep ran:
//!
//! | gate | what it measures | how it is run |
//! |---|---|---|
//! | `order`    | observed order of accuracy on a 5-level ladder (32² … 512²), L1 and L2 of **density** and **entropy** after one domain crossing, for first-order × MUSCL and HLLC × Rusanov | serial, periodic |
//! | `longtime` | 50 domain crossings at 64² and 128² (and as many as the wall-clock cap allows at 256²): peak-vorticity decay, peak-density-deficit decay, entropy production, all per crossing | serial, periodic, **CFL held fixed across resolutions** |
//! | `ranks`    | the same 128² problem on 1, 2, 4 and 8 MPI ranks must give the same L1 density error | `mpirun`, transmissive sides (FIELD has no periodic rank-wrap) |
//!
//! ```text
//! # gate 1, one flux/reconstruction combination at a time (so a sweep can fan out)
//! cargo run --release --bin bench_vortex_order -- order examples/bench_vortex_order/config.toml --combo muscl-mc-hllc
//! # gate 2, one (combination, resolution) case at a time
//! cargo run --release --bin bench_vortex_order -- longtime examples/bench_vortex_order/config.toml --case muscl-mc-hllc@256
//! # gate 3 needs real ranks
//! cargo build --release --bin bench_vortex_order --features mpi_uniform
//! mpirun -np 4 target/release/bench_vortex_order ranks examples/bench_vortex_order/config.toml
//! ```
//!
//! ## The vortex, and where its numbers come from
//!
//! Every initial-condition constant is taken from the **primary reference**, not
//! from the fleet's `benchmarks.csv` lead:
//!
//! > Yee, H. C.; Sandham, N. D.; Djomehri, M. J., *Low Dissipative High Order
//! > Shock-Capturing Methods Using Characteristic-Based Filters*, NASA/CR-208350
//! > = RIACS Technical Report 98.11 (May 1998); published as J. Comput. Phys.
//! > **150**(1):199–238 (1999), doi:10.1006/jcph.1998.6177. §3.1 "Isentropic
//! > Vortex Evolution", eqs. (3.1)–(3.6).
//!
//! Yee et al. add an isentropic (δS = 0) perturbation to a uniform free stream
//! with ρ∞ = p∞ = T∞ = 1 and γ = 1.4:
//!
//! ```text
//! (δu, δv) = (β / 2π) · exp((1 − r²)/2) · (−ŷ, x̂)          (3.1)
//!       δT = −(γ − 1) β² / (8 γ π²) · exp(1 − r²)           (3.2)
//! ```
//!
//! with `(x̂, ŷ) = (x − x_v0, y − y_v0)`, `r² = x̂² + ŷ²`, and β the vortex
//! strength. Because S ≡ 1 the whole state follows: `T = 1 + δT`,
//! `ρ = T^(1/(γ−1))`, `p = ρ^γ` (their (3.3)–(3.6)).
//!
//! The exponential is written in **unmodified** `r`, so the core radius is the
//! unit length: `r_c = 1`. Yee et al. use β = 5 ("the initial vortex with
//! strength β = 5", Fig. 3.1), their convecting case 2 has mean flow
//! `(u∞, v∞) = (1, 0)` — a free-stream Mach number of `1/√1.4 = 0.84515`, since
//! `c∞ = √(γ p∞/ρ∞) = √1.4` — and their square computational box (§3.1.3
//! "Boundary Effects", Figs. 3.6–3.8) is `0 ≤ x ≤ 10`, `−5 ≤ y ≤ 5` at
//! Δx = Δy = 0.125 (an 81 × 81 grid), with the vortex at the box centre. Their
//! long box for the convecting case is `0 ≤ x ≤ 110`, −5 ≤ y ≤ 5 at 881 × 81,
//! run to t = 100.
//!
//! This benchmark takes **their square box** (10 × 10, centre (5, 0)), **their**
//! β = 5, **their** mean flow (1, 0) and **their** free stream, and closes it
//! periodically in x and y — which is what Yee et al. state they do for the
//! vortex cases, and what makes "one domain crossing" (t = L/u∞ = 10) and "50
//! domain crossings" (t = 500) well defined. 50 crossings is 5× past the
//! longest time Yee et al. report (t = 100 = 10 crossings of this box); the
//! long-time gate is therefore an extrapolation of their case, not a
//! reproduction of a published number, and is gated on self-consistency under
//! refinement rather than on a literature value.
//!
//! ### The exact solution is periodic-imaged, and that sets an error floor
//!
//! The single translated Gaussian vortex is not *exactly* a solution on a
//! periodic box. We evaluate the reference state at the nearest periodic image
//! (minimum-image displacement), which leaves the neglected next-nearest images
//! as a floor. At `r = L/2 = 5`, `exp(1 − r²) = exp(−24) ≈ 3.8e−11`, so the
//! density floor is ≈ 1e−11 — four orders below the finest-grid error this
//! ladder reaches, and reported alongside it.

use std::time::Instant;

use cfd_boundary::{BoundaryRegistry, Periodic, StructuredBoundaryPlugin};
use cfd_eos::{Eos, IdealGas};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig,
    Vec3,
};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use serde::Deserialize;

// ─── Declarative configuration ───────────────────────────────────────────────

#[derive(Debug, Clone, Deserialize)]
struct Config {
    vortex: VortexCfg,
    order: OrderCfg,
    longtime: LongtimeCfg,
    ranks: RanksCfg,
}

/// The Yee1999 §3.1 isentropic vortex. Every field is a primary-source number;
/// see the module docs for the citation of each one.
#[derive(Debug, Clone, Deserialize)]
struct VortexCfg {
    /// Periodic square side `L` (Yee's §3.1.3 box is 10 × 10).
    domain: f64,
    /// Domain lower corner `(x_lo, y_lo)` (Yee: `(0, −5)`).
    origin: [f64; 2],
    /// Vortex strength β (Yee: 5).
    beta: f64,
    /// Core radius: the length scale inside Yee's exponential (1, unmodified r).
    core_radius: f64,
    /// Ratio of specific heats (Yee: 1.4).
    gamma: f64,
    /// Mean flow (Yee's convecting case 2: `(1, 0)`).
    mean_u: f64,
    mean_v: f64,
}

#[derive(Debug, Clone, Deserialize)]
struct OrderCfg {
    /// Cells per side, increasing; each level refines the last by 2×.
    levels: Vec<usize>,
    /// Domain crossings before the error is measured.
    crossings: f64,
    /// CFL, identical at every level, so `dt ∝ h`.
    cfl: f64,
    /// Band on the fitted order for a 1st-order (piecewise-constant) scheme.
    first_order_band: [f64; 2],
    /// Band on the fitted order for MUSCL + monotonized-central.
    muscl_order_band: [f64; 2],
    /// Max RMS residual of the least-squares fit, in natural-log units. A large
    /// residual means the ladder is not in the asymptotic range, so the fitted
    /// order would not mean what it claims.
    max_fit_residual: f64,
}

#[derive(Debug, Clone, Deserialize)]
struct LongtimeCfg {
    levels: Vec<usize>,
    crossings: usize,
    /// Held identical across levels — see the weakness note in the README.
    cfl: f64,
    /// The decay rate per crossing must fall by at least this factor per mesh
    /// doubling. A 2nd-order scheme would give 4; 2.5 leaves room for the
    /// limiter and for the finite-amplitude (non-asymptotic) decay. Enforced by
    /// `sweep.py`, the only thing that sees more than one resolution at a time
    /// (each resolution is its own job so the sweep can fan out across hosts);
    /// declared here so the band travels with the configuration.
    #[allow(dead_code)]
    min_decay_rate_ratio: f64,
}

#[derive(Debug, Clone, Deserialize)]
struct RanksCfg {
    /// Cells per side (the goal's 128²).
    level: usize,
    /// A fixed step count, not a fixed time: every rank count then performs
    /// exactly the same arithmetic, so a difference is a decomposition
    /// artefact and nothing else.
    steps: usize,
    cfl: f64,
    /// Max relative disagreement in the global L1 density error between any two
    /// rank counts. Enforced by `sweep.py`, which is the only thing that sees
    /// more than one rank count; recorded here so the band travels with the run.
    rel_tol: f64,
}

// ─── The Yee1999 vortex ──────────────────────────────────────────────────────

/// Wrap `d` into `[−L/2, L/2)` — the minimum-image displacement on the periodic
/// box. See the module docs on the error floor this leaves.
#[inline]
fn min_image(d: f64, l: f64) -> f64 {
    let mut d = d % l;
    if d >= 0.5 * l {
        d -= l;
    } else if d < -0.5 * l {
        d += l;
    }
    d
}

/// Yee1999 eqs. (3.1)–(3.6) at time `t`, evaluated at `x`, on the periodic box.
fn vortex_state(v: &VortexCfg, t: f64, x: Vec3) -> ConsVar {
    let eos = IdealGas { gamma: v.gamma, r_gas: 1.0 };
    let l = v.domain;
    // Vortex centre: the box centre, translated by the mean flow.
    let cx = v.origin[0] + 0.5 * l + v.mean_u * t;
    let cy = v.origin[1] + 0.5 * l + v.mean_v * t;
    let dx = min_image(x[0] - cx, l) / v.core_radius;
    let dy = min_image(x[1] - cy, l) / v.core_radius;
    let r2 = dx * dx + dy * dy;
    let f = (0.5 * (1.0 - r2)).exp();
    let du = -v.beta / (2.0 * std::f64::consts::PI) * dy * f; // (3.1)
    let dv = v.beta / (2.0 * std::f64::consts::PI) * dx * f;
    let dtemp = -(v.gamma - 1.0) * v.beta * v.beta
        / (8.0 * v.gamma * std::f64::consts::PI.powi(2))
        * (1.0 - r2).exp(); // (3.2)
    let temp = 1.0 + dtemp;
    let rho = temp.powf(1.0 / (v.gamma - 1.0)); // (3.5)
    let p = rho.powf(v.gamma); // (3.6), S ≡ 1
    eos.prim_to_cons(&cfd_state::PrimVar::new(
        rho,
        v.mean_u + du,
        v.mean_v + dv,
        0.0,
        p,
        temp,
    ))
}

/// Free-stream sound speed `√(γ p∞ / ρ∞)` with ρ∞ = p∞ = 1.
fn sound_inf(v: &VortexCfg) -> f64 {
    v.gamma.sqrt()
}

/// Time for one domain crossing, `L / |u∞|`.
fn crossing_time(v: &VortexCfg) -> f64 {
    let speed = (v.mean_u * v.mean_u + v.mean_v * v.mean_v).sqrt();
    assert!(speed > 0.0, "a zero mean flow has no domain crossing");
    v.domain / speed
}

// ─── Scheme selection ────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Combo {
    FirstHllc,
    FirstRusanov,
    MusclMcHllc,
    MusclMcRusanov,
    MusclMinmodHllc,
}

impl Combo {
    const ALL: [Combo; 5] = [
        Combo::FirstHllc,
        Combo::FirstRusanov,
        Combo::MusclMcHllc,
        Combo::MusclMcRusanov,
        Combo::MusclMinmodHllc,
    ];

    fn key(self) -> &'static str {
        match self {
            Combo::FirstHllc => "first-hllc",
            Combo::FirstRusanov => "first-rusanov",
            Combo::MusclMcHllc => "muscl-mc-hllc",
            Combo::MusclMcRusanov => "muscl-mc-rusanov",
            Combo::MusclMinmodHllc => "muscl-minmod-hllc",
        }
    }

    fn parse(s: &str) -> Option<Combo> {
        Combo::ALL.into_iter().find(|c| c.key() == s)
    }

    /// Which pre-stated band this combination is judged against. `None` means
    /// the row is a recorded **diagnostic**, not a gate: MUSCL+minmod is
    /// documented in `cfd_solver` to clip smooth extrema and land near 1.6, so
    /// gating it at 2 would be gating a band nobody derived.
    fn band(self, cfg: &OrderCfg) -> Option<[f64; 2]> {
        match self {
            Combo::FirstHllc | Combo::FirstRusanov => Some(cfg.first_order_band),
            Combo::MusclMcHllc | Combo::MusclMcRusanov => Some(cfg.muscl_order_band),
            Combo::MusclMinmodHllc => None,
        }
    }
}

/// Filename suffix for a set of combinations.
fn combo_suffix(combos: &[Combo]) -> String {
    let mut keys: Vec<&str> = combos.iter().map(|c| c.key()).collect();
    keys.sort_unstable();
    keys.dedup();
    if keys.len() == 1 { keys[0].to_string() } else { "all".to_string() }
}

/// Build the periodic vortex app at `n × n` cells with the given combination.
fn build_app(cfg: &Config, n: usize, combo: Combo, cfl: f64, periodic: bool) -> App {
    let v = cfg.vortex.clone();
    let l = v.domain;
    let h = l / n as f64;
    let mesh = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: 1,
        ng: 2,
        bounds_lo: [v.origin[0], v.origin[1], 0.0],
        bounds_hi: [v.origin[0] + l, v.origin[1] + l, h],
        // All three axes uniform. FIELD grew `x_edges` on 2026-12-05 (a graded
        // axis takes an explicit edge array; an axis with none is uniform), so
        // `None` on every axis is exactly the mesh this benchmark has always
        // built -- which matters, because every number in the write-up was
        // measured before the field gained the knob and must not move now.
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    // Periodic in x and y (Yee's vortex boundary condition); periodic in z too,
    // so the single z-layer is a true 2-D problem rather than one bounded by
    // walls. The transmissive alternative is only for the MPI gate, where FIELD
    // has no periodic rank-wrap exchange.
    let bcs = if periodic {
        BoundaryRegistry::default()
            .with_axis(0, Periodic)
            .with_axis(1, Periodic)
            .with_axis(2, Periodic)
    } else {
        // All six sides zero-gradient (the default registry): the vortex
        // perturbation is exp(1 − r²)-compact, so at ≥ 4 core radii from a side
        // the boundary state is the mean flow to ~1e-7 and a zero-gradient face
        // injects nothing measurable over the step count this gate runs.
        BoundaryRegistry::default()
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(move |x: Vec3| vortex_state(&v, 0.0, x)))
        .add_plugins(IdealGasPlugin);
    if periodic {
        app.add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs));
    } else {
        app.add_plugins(cfd_boundary::BoundaryPlugin::<UniformMesh>::new(bcs));
    }
    match combo {
        Combo::FirstHllc => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        Combo::FirstRusanov => {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        Combo::MusclMcHllc => {
            app.add_plugins(
                MusclPlugin::<UniformMesh>::hllc()
                    .with_limiter(SlopeLimiter::MonotonizedCentral),
            );
        }
        Combo::MusclMcRusanov => {
            app.add_plugins(
                MusclPlugin::<UniformMesh>::rusanov()
                    .with_limiter(SlopeLimiter::MonotonizedCentral),
            );
        }
        Combo::MusclMinmodHllc => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::Minmod));
        }
    }
    app.add_plugins(IntegratorPlugin::rk3())
        // Reconstruction order is NOT a SolverConfig field: it is carried by which
        // flux plugin was added above (`FluxPlugin` = 1st order piecewise-constant,
        // `MusclPlugin` = 2nd order), because that choice also carries the Riemann
        // solver and the slope limiter. `SolverConfig::muscl` used to be set here
        // from `combo.is_muscl()` and was read nowhere -- main deleted it in 94edd62
        // precisely so that a request for MUSCL cannot be silently dropped. Nothing
        // this benchmark measures changes: every combination already selected its
        // reconstruction through the plugin, which is why the committed gate-1 and
        // gate-2 numbers reproduce bit-for-bit across the deletion (see README sec. 4).
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: false,
        }));
    app.prepare();
    app
}

/// SSP-RK3 is three `app.run()` substeps per physical step.
const RK3_SUBSTEPS: usize = 3;

/// The IdealGas used for every diagnostic (γ from config, R = 1 — the vortex is
/// nondimensional, so R only ever appears through T = p/(ρR)).
fn eos_of(v: &VortexCfg) -> IdealGas {
    IdealGas { gamma: v.gamma, r_gas: 1.0 }
}

/// Refuse to run a periodic gate on a decomposed mesh. FIELD has ordinary
/// adjacent-rank halo links and no periodic rank-wrap exchange, so a decomposed
/// periodic run would silently evolve a *different* problem.
fn require_serial(app: &App, gate: &str) {
    let mesh = app.get_resource_ref::<UniformMesh>().expect("UniformMesh");
    assert!(
        mesh.halo_plan().is_serial(),
        "gate `{gate}` is serial-only (FIELD has no periodic rank-wrap exchange); \
         the mesh came back decomposed — run it on one rank"
    );
}

// ─── Error norms and field diagnostics ───────────────────────────────────────

#[derive(Debug, Clone, Copy, Default)]
struct Norms {
    rho_l1: f64,
    rho_l2: f64,
    /// Entropy `s = ln(p / ρ^γ)`. For this vortex S ≡ 1 everywhere and for all
    /// time, so `s_exact ≡ 0` and the norm of `s` *is* the error norm — a
    /// diagnostic that is independent of where the vortex happens to be.
    s_l1: f64,
    s_l2: f64,
}

/// Volume-weighted L1/L2 of the density error against the exact translated
/// vortex, and of the entropy against its exact uniform value.
fn norms(app: &App, v: &VortexCfg, t: f64) -> Norms {
    let mesh = app.get_resource_ref::<UniformMesh>().expect("UniformMesh");
    let reg = app.get_resource_ref::<FieldRegistry>().expect("FieldRegistry");
    let state = reg.get::<CfdState>().expect("CfdState");
    let eos = eos_of(v);
    let [ni, nj, nk] = mesh.dims();
    let (mut a1, mut a2, mut s1, mut s2, mut vol) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                let cv = mesh.cell_volume(c);
                let u = state.u[c];
                let exact = vortex_state(v, t, mesh.cell_centroid(c));
                let e = u.rho - exact.rho;
                a1 += e.abs() * cv;
                a2 += e * e * cv;
                let prim = eos.cons_to_prim(&u);
                let s = (prim.p / u.rho.powf(v.gamma)).ln();
                s1 += s.abs() * cv;
                s2 += s * s * cv;
                vol += cv;
            }
        }
    }
    Norms {
        rho_l1: a1 / vol,
        rho_l2: (a2 / vol).sqrt(),
        s_l1: s1 / vol,
        s_l2: (s2 / vol).sqrt(),
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct Vortexity {
    /// max |ω|, ω = ∂v/∂x − ∂u/∂y by centred differences on the interior.
    peak_vorticity: f64,
    /// `1 − min ρ`: how deep the vortex core still is.
    peak_density_deficit: f64,
    /// Volume-averaged `ρ s`, `s = ln(p/ρ^γ)`. Exactly 0 for the exact solution,
    /// so its growth is the scheme's entropy production. Monotone non-decreasing
    /// is the discrete second law.
    mean_rho_s: f64,
    min_rho: f64,
    min_p: f64,
}

fn vortexity(app: &App, v: &VortexCfg) -> Vortexity {
    let mesh = app.get_resource_ref::<UniformMesh>().expect("UniformMesh");
    let reg = app.get_resource_ref::<FieldRegistry>().expect("FieldRegistry");
    let state = reg.get::<CfdState>().expect("CfdState");
    let eos = eos_of(v);
    let [ni, nj, nk] = mesh.dims();
    let mut out = Vortexity {
        min_rho: f64::INFINITY,
        min_p: f64::INFINITY,
        ..Default::default()
    };
    let (mut rs, mut vol) = (0.0, 0.0);
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                let u = state.u[c];
                let cv = mesh.cell_volume(c);
                let prim = eos.cons_to_prim(&u);
                out.min_rho = out.min_rho.min(u.rho);
                out.min_p = out.min_p.min(prim.p);
                rs += u.rho * (prim.p / u.rho.powf(v.gamma)).ln() * cv;
                vol += cv;
                // Centred vorticity. The periodic ghost slabs are filled, so a
                // step off the interior reads a real wrapped state (ng = 2, so
                // i−1 at i = 0 is the low ghost layer). Those ghosts hold the
                // state as of the LAST RK substage's `Boundary` pass, one
                // substep stale relative to the cell centres — which is
                // immaterial here because this diagnostic is sampled at whole
                // domain crossings, when the vortex core is back at the box
                // centre and the boundary region is uniform free stream to
                // ~1e−11.
                let dx = mesh.spacing(0, i);
                let dy = mesh.spacing(1, j);
                let ip = cell_shift(&*mesh, i, j, k, 0, 1);
                let im = cell_shift(&*mesh, i, j, k, 0, -1);
                let jp = cell_shift(&*mesh, i, j, k, 1, 1);
                let jm = cell_shift(&*mesh, i, j, k, 1, -1);
                let dvdx = (state.u[ip].velocity()[1] - state.u[im].velocity()[1]) / (2.0 * dx);
                let dudy = (state.u[jp].velocity()[0] - state.u[jm].velocity()[0]) / (2.0 * dy);
                out.peak_vorticity = out.peak_vorticity.max((dvdx - dudy).abs());
            }
        }
    }
    out.peak_density_deficit = 1.0 - out.min_rho;
    out.mean_rho_s = rs / vol;
    out
}

/// Raw index of the cell one step along `axis` from interior `(i, j, k)`. Walks
/// the *raw* (ghost-inclusive) index space, so a step off the interior lands in
/// the periodic ghost layer rather than wrapping the interior by hand.
fn cell_shift<M: StructuredMesh>(
    mesh: &M,
    i: usize,
    j: usize,
    k: usize,
    axis: usize,
    step: isize,
) -> usize {
    let ng = mesh.n_ghost() as isize;
    let mut raw = [i as isize + ng, j as isize + ng, k as isize + ng];
    raw[axis] += step;
    mesh.idx_raw(raw[0] as usize, raw[1] as usize, raw[2] as usize)
}

// ─── Least-squares order fit ─────────────────────────────────────────────────

/// Least-squares slope of `ln(err)` vs `ln N`, returned as `(order, rms_residual)`.
/// `err ∝ h^p = (1/N)^p`, so the fitted slope is `−p`. The residual is the RMS
/// of the fit residuals in natural-log units: it is the number that says whether
/// the ladder is actually in the asymptotic range.
fn fitted_order(ns: &[usize], errs: &[f64]) -> (f64, f64) {
    let xs: Vec<f64> = ns.iter().map(|&n| (n as f64).ln()).collect();
    let ys: Vec<f64> = errs.iter().map(|&e| e.ln()).collect();
    let m = xs.len() as f64;
    let sx: f64 = xs.iter().sum();
    let sy: f64 = ys.iter().sum();
    let sxx: f64 = xs.iter().map(|x| x * x).sum();
    let sxy: f64 = xs.iter().zip(&ys).map(|(x, y)| x * y).sum();
    let slope = (m * sxy - sx * sy) / (m * sxx - sx * sx);
    let intercept = (sy - slope * sx) / m;
    let ss: f64 = xs
        .iter()
        .zip(&ys)
        .map(|(x, y)| {
            let r = y - (slope * x + intercept);
            r * r
        })
        .sum();
    (-slope, (ss / m).sqrt())
}

// ─── Gate 1: observed order of accuracy ──────────────────────────────────────

fn gate_order(cfg: &Config, combos: &[Combo], out: &std::path::Path, max_secs: f64) -> bool {
    let v = &cfg.vortex;
    let t_end = cfg.order.crossings * crossing_time(v);
    println!("── Gate 1: observed order of accuracy, {} crossings ──", cfg.order.crossings);
    println!(
        "   Yee1999 vortex: beta={}, r_c={}, L={}, mean=({},{}), M_inf={:.5}, gamma={}",
        v.beta,
        v.core_radius,
        v.domain,
        v.mean_u,
        v.mean_v,
        (v.mean_u * v.mean_u + v.mean_v * v.mean_v).sqrt() / sound_inf(v),
        v.gamma
    );
    println!("   periodic in x,y,z; CFL={} at every level; t_end={t_end}", cfg.order.cfl);

    let started = Instant::now();
    let mut level_rows = Vec::new();
    let mut fit_rows = Vec::new();
    let mut all_pass = true;
    for &combo in combos {
        let mut ns = Vec::new();
        let mut got: Vec<Norms> = Vec::new();
        let mut withheld: Vec<usize> = Vec::new();
        for &n in &cfg.order.levels {
            if started.elapsed().as_secs_f64() > max_secs {
                withheld.push(n);
                continue;
            }
            let t0 = Instant::now();
            let mut app = build_app(cfg, n, combo, cfg.order.cfl, true);
            require_serial(&app, "order");
            let mut steps = 0u64;
            loop {
                let t = app.get_resource_ref::<SolverState>().unwrap().time;
                if t >= t_end {
                    break;
                }
                for _ in 0..RK3_SUBSTEPS {
                    app.run();
                }
                steps += 1;
            }
            let t = app.get_resource_ref::<SolverState>().unwrap().time;
            let nm = norms(&app, v, t);
            {
                let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
                let st = reg.get::<CfdState>().unwrap();
                assert!(
                    st.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0),
                    "{} at N={n} went non-physical",
                    combo.key()
                );
            }
            println!(
                "   {:<18} N={:<4} steps={:<7} t={:.6}  L1(rho)={:.6e} L2(rho)={:.6e} \
                 L1(s)={:.6e} L2(s)={:.6e}  [{:.1}s]",
                combo.key(),
                n,
                steps,
                t,
                nm.rho_l1,
                nm.rho_l2,
                nm.s_l1,
                nm.s_l2,
                t0.elapsed().as_secs_f64()
            );
            level_rows.push(format!(
                "{},{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                combo.key(), n, steps, t, nm.rho_l1, nm.rho_l2, nm.s_l1, nm.s_l2
            ));
            ns.push(n);
            got.push(nm);
        }
        if !withheld.is_empty() {
            println!(
                "   {} WITHHELD levels {:?}: wall-clock cap of {max_secs}s reached",
                combo.key(),
                withheld
            );
            all_pass = false;
        }
        if ns.len() < 3 {
            println!("   {} : too few levels to fit an order", combo.key());
            continue;
        }
        for (metric, errs) in [
            ("rho_l1", got.iter().map(|g| g.rho_l1).collect::<Vec<_>>()),
            ("rho_l2", got.iter().map(|g| g.rho_l2).collect::<Vec<_>>()),
            ("s_l1", got.iter().map(|g| g.s_l1).collect::<Vec<_>>()),
            ("s_l2", got.iter().map(|g| g.s_l2).collect::<Vec<_>>()),
        ] {
            let (p, resid) = fitted_order(&ns, &errs);
            let monotone = errs.windows(2).all(|w| w[1] < w[0]);
            let status = match combo.band(&cfg.order) {
                None => "DIAGNOSTIC".to_string(),
                Some([lo, hi]) => {
                    let ok = monotone
                        && (lo..=hi).contains(&p)
                        && resid <= cfg.order.max_fit_residual;
                    if !ok {
                        all_pass = false;
                    }
                    if ok { "PASS".into() } else { "FAIL".into() }
                }
            };
            // `lo..hi`, not `[lo,hi]`: this string is a CSV field, and a comma
            // inside it silently shifts every column after it.
            let band = combo
                .band(&cfg.order)
                .map(|[lo, hi]| format!("{lo}..{hi}"))
                .unwrap_or_default();
            println!(
                "   {:<18} {:<7} order={:7.4}  lsq_resid={:.4}  monotone={}  band={:<11} {}",
                combo.key(), metric, p, resid, monotone, band, status
            );
            fit_rows.push(format!(
                "{},{},{:.17e},{:.17e},{},{},{}",
                combo.key(), metric, p, resid, monotone, band, status
            ));
        }
    }

    let suffix = combo_suffix(combos);
    write_csv(
        out,
        "order_levels",
        &suffix,
        "combo,n,steps,t,rho_l1,rho_l2,s_l1,s_l2",
        &level_rows,
    );
    write_csv(
        out,
        "order_fit",
        &suffix,
        "combo,metric,order,lsq_resid,monotone,band,status",
        &fit_rows,
    );
    all_pass
}

// ─── Gate 2: long-time dissipation ───────────────────────────────────────────

const LONGTIME_HEADER: &str =
    "combo,n,crossing,t,peak_vorticity,peak_density_deficit,mean_rho_s,min_rho,min_p,l1_rho";

fn gate_longtime(
    cfg: &Config,
    cases: &[(Combo, usize)],
    out: &std::path::Path,
    max_secs: f64,
) -> bool {
    let v = &cfg.vortex;
    let tc = crossing_time(v);
    println!("── Gate 2: long-time dissipation, {} crossings ──", cfg.longtime.crossings);
    println!("   CFL={} held fixed at every level (so dt ∝ h)", cfg.longtime.cfl);

    let started = Instant::now();
    let mut rows = Vec::new();
    let mut ok = true;
    for &(combo, n) in cases {
        let partial_tag = format!("{}-{n}", combo.key());
        let mut app = build_app(cfg, n, combo, cfg.longtime.cfl, true);
        require_serial(&app, "longtime");
        let d0 = vortexity(&app, v);
        println!(
            "   {:<18} N={:<4} crossing 0: |w|_max={:.6e} rho_deficit={:.6e} <rho s>={:.6e}",
            combo.key(), n, d0.peak_vorticity, d0.peak_density_deficit, d0.mean_rho_s
        );
        rows.push(format!(
            "{},{},0,{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            combo.key(), n, 0.0, d0.peak_vorticity, d0.peak_density_deficit,
            d0.mean_rho_s, d0.min_rho, d0.min_p, norms(&app, v, 0.0).rho_l1
        ));

        let mut reached = 0usize;
        let mut last = d0;
        let mut blew_up = false;
        for c in 1..=cfg.longtime.crossings {
            let target = c as f64 * tc;
            loop {
                let t = app.get_resource_ref::<SolverState>().unwrap().time;
                if t >= target {
                    break;
                }
                for _ in 0..RK3_SUBSTEPS {
                    app.run();
                }
            }
            let t = app.get_resource_ref::<SolverState>().unwrap().time;
            let d = vortexity(&app, v);
            let l1 = norms(&app, v, t).rho_l1;
            rows.push(format!(
                "{},{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                combo.key(), n, c, t, d.peak_vorticity, d.peak_density_deficit,
                d.mean_rho_s, d.min_rho, d.min_p, l1
            ));
            reached = c;
            last = d;
            // Rewrite the CSV after every crossing, not once at the end. A
            // 256^2 x 50-crossing run is over an hour; losing all of it to a
            // wall-clock cap or a stray signal (which happened twice while this
            // benchmark was being built) is not acceptable when the file is
            // fifty lines long and costs nothing to rewrite.
            write_csv(out, "longtime", &partial_tag, LONGTIME_HEADER, &rows);
            if !(d.min_rho > 0.0 && d.min_p > 0.0 && d.peak_vorticity.is_finite()) {
                println!("   {} N={n}: NON-PHYSICAL at crossing {c}", combo.key());
                blew_up = true;
                ok = false;
                break;
            }
            if c % 10 == 0 || c == cfg.longtime.crossings {
                println!(
                    "   {:<18} N={:<4} crossing {:<3} t={:.3}  |w|_max={:.6e} ({:.2}% of t=0)  \
                     rho_deficit={:.6e} ({:.2}%)  <rho s>={:.6e}  L1(rho)={:.4e}",
                    combo.key(), n, c, t, d.peak_vorticity,
                    100.0 * d.peak_vorticity / d0.peak_vorticity,
                    d.peak_density_deficit,
                    100.0 * d.peak_density_deficit / d0.peak_density_deficit,
                    d.mean_rho_s, l1
                );
            }
            if started.elapsed().as_secs_f64() > max_secs {
                println!(
                    "   {} N={n}: WITHHELD past crossing {c} — wall-clock cap {max_secs}s",
                    combo.key()
                );
                ok = false;
                break;
            }
        }
        // Per-crossing decay rate: lambda = -ln(peak(n)/peak(0)) / n. `reached`
        // is 0 only if the wall-clock cap fired before the first crossing
        // completed, in which case there is no rate to report and NaN is the
        // honest value -- `sweep.py` prints it and the case is WITHHELD anyway.
        let n_cross = reached as f64;
        let lam_w = -(last.peak_vorticity / d0.peak_vorticity).ln() / n_cross;
        let lam_d = -(last.peak_density_deficit / d0.peak_density_deficit).ln() / n_cross;
        let dsdt = last.mean_rho_s - d0.mean_rho_s;
        println!(
            "   {:<18} N={:<4} SUMMARY crossings={reached} \
             lambda_vorticity={lam_w:.6e}/crossing lambda_deficit={lam_d:.6e}/crossing \
             entropy_production={dsdt:.6e}  second_law={}",
            combo.key(), n,
            if dsdt >= 0.0 { "ok" } else { "VIOLATED" }
        );
        if dsdt < 0.0 || blew_up {
            ok = false;
        }
        rows.push(format!(
            "SUMMARY,{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            combo.key(), n, reached as f64, lam_w, lam_d, dsdt,
            last.peak_vorticity / d0.peak_vorticity,
            last.peak_density_deficit / d0.peak_density_deficit,
            if blew_up { 1.0 } else { 0.0 }
        ));
    }
    // The resolution is part of the name: the same combination at 64², 128² and
    // 256² is three independent jobs, and two of them must not write one file.
    let mut tags: Vec<String> = cases.iter().map(|(c, n)| format!("{}-{n}", c.key())).collect();
    tags.sort();
    write_csv(out, "longtime", &tags.join("_"), LONGTIME_HEADER, &rows);
    ok
}

/// One CSV per invocation, named after the gate and the exact cases it ran, so
/// concurrent fan-out jobs never clobber each other's output.
fn write_csv(out: &std::path::Path, gate: &str, suffix: &str, header: &str, rows: &[String]) {
    std::fs::create_dir_all(out).expect("create results dir");
    let path = out.join(format!("{gate}_{suffix}.csv"));
    let mut text = String::from(header);
    text.push('\n');
    for r in rows {
        text.push_str(r);
        text.push('\n');
    }
    std::fs::write(&path, text).expect("write results csv");
    println!("wrote {}", path.display());
}

// ─── Gate 3: MPI rank-count invariance ───────────────────────────────────────

/// Global L1 density error at `n × n` after a fixed step count, reduced over
/// ranks. Returns `(l1, n_local_cells, halo_is_serial)`.
fn ranks_case(cfg: &Config, combo: Combo) -> (f64, usize, bool) {
    let v = &cfg.vortex;
    let n = cfg.ranks.level;
    let mut app = build_app(cfg, n, combo, cfg.ranks.cfl, false);
    for _ in 0..cfg.ranks.steps {
        for _ in 0..RK3_SUBSTEPS {
            app.run();
        }
    }
    let t = app.get_resource_ref::<SolverState>().unwrap().time;
    let (local_abs, local_vol, n_local, serial) = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let [ni, nj, nk] = mesh.dims();
        let (mut a, mut vol) = (0.0, 0.0);
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    let cv = mesh.cell_volume(c);
                    a += (state.u[c].rho - vortex_state(v, t, mesh.cell_centroid(c)).rho).abs()
                        * cv;
                    vol += cv;
                }
            }
        }
        (a, vol, ni * nj * nk, mesh.halo_plan().is_serial())
    };
    let comm = app
        .get_resource_ref::<grass_mpi::CommResource>()
        .expect("CommResource");
    let g_abs = comm.all_reduce_sum_f64(local_abs);
    let g_vol = comm.all_reduce_sum_f64(local_vol);
    (g_abs / g_vol, n_local, serial)
}

fn gate_ranks(cfg: &Config, out: &std::path::Path, rank: i32, size: i32) -> bool {
    if rank == 0 {
        println!("── Gate 3: MPI rank-count invariance at {}² ──", cfg.ranks.level);
        println!(
            "   {} fixed steps, CFL={}, transmissive sides, running on {size} rank(s)",
            cfg.ranks.steps, cfg.ranks.cfl
        );
        println!(
            "   transmissive, not periodic: FIELD has adjacent-rank halo links but no \n\
             \x20  periodic rank-wrap exchange, so a decomposed periodic run would evolve a \n\
             \x20  different problem (cfd_boundary::validate_periodic_mesh refuses it)."
        );
    }

    let mut rows = Vec::new();
    let mut ok = true;
    for combo in [Combo::FirstHllc, Combo::MusclMcHllc] {
        let (l1, n_local, serial) = ranks_case(cfg, combo);
        if rank == 0 {
            println!(
                "   {:<18} np={size}  L1(rho)={l1:.17e}  bits=0x{:016x}  \
                 n_local(rank0)={n_local} decomposed={}",
                combo.key(),
                l1.to_bits(),
                !serial
            );
            rows.push(format!(
                "{},{size},{:.17e},0x{:016x},{n_local},{}",
                combo.key(),
                l1,
                l1.to_bits(),
                !serial
            ));
        }
        if size > 1 && serial {
            if rank == 0 {
                eprintln!("FAIL: {size} ranks requested but the mesh was not decomposed (vacuous)");
            }
            ok = false;
        }
    }
    if rank == 0 {
        std::fs::create_dir_all(out).expect("create results dir");
        let path = out.join(format!("ranks_np{size}.csv"));
        let mut text = String::from("combo,np,l1_rho,l1_bits,n_local_rank0,decomposed\n");
        for r in &rows {
            text.push_str(r);
            text.push('\n');
        }
        std::fs::write(&path, text).expect("write ranks csv");
        println!("wrote {}", path.display());
        println!(
            "   cross-rank-count comparison (band: rel <= {:.1e}) is made by sweep.py, which is \n\
             \x20  the only thing that sees more than one rank count.",
            cfg.ranks.rel_tol
        );
    }
    ok
}

// ─── CLI ─────────────────────────────────────────────────────────────────────

fn usage() -> ! {
    eprintln!(
        "usage: bench_vortex_order <order|longtime|ranks> <config.toml> [options]\n\
         \n\
         options:\n\
         \x20 --combo <key>        (order) run only this flux/reconstruction combination\n\
         \x20 --case <key>@<N>     (longtime) run only this combination at this resolution\n\
         \x20 --levels a,b,c       (order|longtime) override the resolution ladder\n\
         \x20 --crossings <n>      override the crossing count\n\
         \x20 --max-secs <s>       wall-clock cap; levels past it are WITHHELD\n\
         \x20 --out <dir>          results directory (default examples/bench_vortex_order/results)\n\
         \n\
         combinations: {}",
        Combo::ALL.map(|c| c.key()).join(", ")
    );
    std::process::exit(64);
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        usage();
    }
    let gate = args[1].clone();
    let cfg_path = args[2].clone();
    let text = std::fs::read_to_string(&cfg_path).expect("read config");
    let mut cfg: Config = toml::from_str(&text).expect("parse config");

    let mut combo_sel: Option<Combo> = None;
    let mut case_sel: Option<(Combo, usize)> = None;
    let mut max_secs = f64::INFINITY;
    let mut out = std::path::PathBuf::from("examples/bench_vortex_order/results");
    let mut i = 3;
    while i < args.len() {
        let need = |i: usize| -> String {
            args.get(i + 1).cloned().unwrap_or_else(|| usage())
        };
        match args[i].as_str() {
            "--combo" => {
                combo_sel = Some(Combo::parse(&need(i)).unwrap_or_else(|| usage()));
                i += 2;
            }
            "--case" => {
                let s = need(i);
                let (k, n) = s.split_once('@').unwrap_or_else(|| usage());
                case_sel = Some((
                    Combo::parse(k).unwrap_or_else(|| usage()),
                    n.parse().unwrap_or_else(|_| usage()),
                ));
                i += 2;
            }
            "--levels" => {
                let ls: Vec<usize> = need(i)
                    .split(',')
                    .map(|s| s.trim().parse().unwrap_or_else(|_| usage()))
                    .collect();
                cfg.order.levels = ls.clone();
                cfg.longtime.levels = ls;
                i += 2;
            }
            "--crossings" => {
                let c: f64 = need(i).parse().unwrap_or_else(|_| usage());
                cfg.order.crossings = c;
                cfg.longtime.crossings = c as usize;
                i += 2;
            }
            "--max-secs" => {
                max_secs = need(i).parse().unwrap_or_else(|_| usage());
                i += 2;
            }
            "--out" => {
                out = std::path::PathBuf::from(need(i));
                i += 2;
            }
            _ => usage(),
        }
    }
    cfg.order.levels.sort_unstable();
    cfg.longtime.levels.sort_unstable();

    // `ranks` is the only gate that runs on more than one process; the others
    // assert serial. Taking the identity once here keeps the MPI communicator
    // out of every other code path.
    let (rank, size) = if gate == "ranks" { comm_identity() } else { (0, 1) };

    let pass = match gate.as_str() {
        "order" => {
            let combos: Vec<Combo> = match combo_sel {
                Some(c) => vec![c],
                None => Combo::ALL.to_vec(),
            };
            gate_order(&cfg, &combos, &out, max_secs)
        }
        "longtime" => {
            let cases: Vec<(Combo, usize)> = match case_sel {
                Some(c) => vec![c],
                None => cfg
                    .longtime
                    .levels
                    .iter()
                    .map(|&n| (Combo::MusclMcHllc, n))
                    .collect(),
            };
            gate_longtime(&cfg, &cases, &out, max_secs)
        }
        "ranks" => gate_ranks(&cfg, &out, rank, size),
        _ => usage(),
    };

    // Under `mpirun` every rank reaches here; only rank 0 narrates, and MPI must
    // be finalized explicitly or OpenMPI's prterun reports "exited without
    // calling finalize" and turns a passing gate into a nonzero exit.
    if rank == 0 {
        println!("\n{gate}: {}", if pass { "PASS" } else { "FAIL / INCOMPLETE" });
    }
    grass_mpi::finalize_mpi();
    if !pass {
        std::process::exit(1);
    }
}

/// `(rank, size)` of this process. Read off a throwaway app carrying only
/// FIELD's `CommPlugin`, so it is 0/1 in a serial build and the real MPI
/// identity under `--features mpi_uniform` with no `#[cfg]` in this file.
fn comm_identity() -> (i32, i32) {
    let mut app = App::new();
    app.add_plugins(field_core::CommPlugin);
    app.prepare();
    let comm = app.get_resource_ref::<CommResource>().expect("CommResource");
    (comm.rank(), comm.size())
}
