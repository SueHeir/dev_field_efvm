//! **Low-Mach-number behaviour of the collocated Godunov-type scheme.**
//!
//! Two fully periodic cases. Nothing in this repo measured low-Mach behaviour
//! before, and every long-run target that has a subsonic region — the subsonic
//! core of a re-entry wake, a plume plenum, any future conjugate-heat-transfer
//! case — depends on it.
//!
//! Both cases are **fully periodic in x and y** (slip walls only on the inert
//! z axis of the single-cell-thick slab), so no boundary condition takes part in
//! the measurement and nothing here overlaps the concurrent subsonic-inflow
//! work.
//!
//! ## Case 1 — `asymptotic`: the low-Mach pressure-scaling test
//!
//! Primary source: **H. Guillard and C. Viozat, "On the Behavior of Upwind
//! Schemes in the Low Mach Number Limit", INRIA Research Report RR-3160 (April
//! 1997)**; journal version *Computers & Fluids* **28**(1):63–86 (1999),
//! DOI [10.1016/S0045-7930(98)00017-6](https://doi.org/10.1016/S0045-7930(98)00017-6).
//! Equation numbers below are those printed in RR-3160.
//!
//! * The *continuous* compressible Euler system, non-dimensionalised as
//!   RR-3160 eq. (7)–(9) with reference Mach number `M* = u*/a*`, expanded in
//!   powers of `M*`, gives `∇p₀ = 0` (eq. 10) at order `1/M*²` and `∇p₁ = 0`
//!   (eq. 11) at order `1/M*`. Hence (RR-3160 p. 5, unnumbered, immediately
//!   after eq. 12): *"The order `1/M*²` and `1/M*` equations imply that the
//!   pressure is constant in space up to fluctuations of order `M*²`. Thus we
//!   may write: `p(x,t) = P₀(t) + M*² p₂(x,t)`."* The order-0 system (eq. 12)
//!   reduces to the incompressible Euler equations (eq. 13).
//! * The *discrete* system built from a first-order Godunov/Roe flux does
//!   **not** inherit that scaling. RR-3160 **Proposition 3.1**: *"The solutions
//!   of the discrete Euler equations (14) support pressure fluctuations of
//!   order `M*`: `p(x,t) = P₀(t) + M* p₁(x,t)`"* — **eq. (24)**. RR-3160 p. 12
//!   draws the consequence: *"on a fixed mesh (δ = constant), we cannot recover
//!   the correct scaling of the pressure with the Mach number … the ratio
//!   between the numerical pressure fluctuations and the exact ones will
//!   increase as the Mach number goes to zero."*
//!
//! So: fix the grid, fix the physical end time, and sweep the reference Mach
//! number. The measured exponent `q` in `Δp/p̄ ∝ M^q` is **2** for a
//! low-Mach-consistent scheme and **1** for the textbook Godunov failure. The
//! companion measurement is the velocity error against the incompressible limit
//! solution, whose exponent `s` in `ε ∝ M^s` is `≈ 0` if the scheme is bounded
//! and `≈ −1` if the error grows as the inverse Mach number.
//!
//! The flow is the 2D Taylor–Green cellular vortex
//! `u = U₀ sin(kx) cos(ky)`, `v = −U₀ cos(kx) sin(ky)`, `k = 2π/L`, which is an
//! **exact steady solution of the 2D incompressible Euler equations** (its
//! vorticity `ω = 2U₀k sin(kx) sin(ky)` is a function of the streamfunction
//! `ψ = (U₀/k) sin(kx) sin(ky)`, namely `ω = 2k²ψ`, so the nonlinear term is a
//! pure gradient). Its balancing pressure is
//! `p = p∞ + (ρ₀U₀²/4)(cos 2kx + cos 2ky)`, verified in `tests` below by
//! differentiating against `−ρ(u·∇)u`. `p∞ = ρ₀U₀²/(γM²)` makes the reference
//! Mach number exactly `M = U₀/a∞`, and makes the *initial* pressure
//! fluctuation `Δp/p∞ = γM²` — i.e. the initial condition is "well prepared" in
//! the sense of RR-3160 eq. (10)–(12). Any `O(M)` component measured at
//! `t_final` was manufactured by the scheme.
//!
//! ## Case 2 — `gresho`: the Gresho rotating vortex at low Mach
//!
//! Original source: **P. M. Gresho and S. T. Chan, "On the theory of
//! semi-implicit projection methods for viscous incompressible flow and its
//! implementation via a finite element method that also introduces a nearly
//! consistent mass matrix. Part 2: Implementation", Int. J. Numer. Methods
//! Fluids 11(5):621–659 (1990)**, DOI
//! [10.1002/fld.1650110510](https://doi.org/10.1002/fld.1650110510).
//!
//! **That paper is paywalled and we could not read it** (Wiley returns 403; no
//! open-access or OSTI/UCRL copy exists — OpenAlex reports `oa_status:
//! closed`). We therefore take the initial condition from the earliest
//! openly readable restatement we could actually read, cited by equation
//! number, and we verify it ourselves by differentiation rather than trusting
//! it:
//!
//! > **F. Miczek, F. K. Röpke and P. V. F. Edelmann, "New numerical solver for
//! > flows at various Mach numbers", Astronomy & Astrophysics 576, A50 (2015)**,
//! > DOI [10.1051/0004-6361/201425059](https://doi.org/10.1051/0004-6361/201425059),
//! > §4 ("Testbed: the Gresho vortex problem"), which credits Gresho & Chan
//! > (1990) for the vortex and Liska & Wendroff (2003) for its first application
//! > to the compressible Euler equations.
//!
//! Miczek et al. §4, on `[0,1]²` with periodic boundaries, constant density
//! `ϱ = ϱᵣ`, vortex centred at `(0.5, 0.5)`, `r = √((x−0.5)² + (y−0.5)²)`:
//!
//! ```text
//!              ⎧ 5r,      0 ≤ r < 0.2
//!   u_φ(r)  =  ⎨ 2 − 5r,  0.2 ≤ r < 0.4      (unnumbered, §4)
//!              ⎩ 0,       0.4 ≤ r
//!
//!              ⎧ p₀ + 25/2 r²,                                   0 ≤ r < 0.2
//!   p(r)    =  ⎨ p₀ + 25/2 r² + 4(1 − 5r − ln 0.2 + ln r),      0.2 ≤ r < 0.4   (13)
//!              ⎩ p₀ − 2 + 4 ln 2,                                0.4 ≤ r
//!
//!   M(r)    =  u_φ(r) / √(γ p(r)/ϱ₀)                            (unnumbered, §4)
//!   p₀      =  ϱ₀ u²_φ,max / (γ M²_max) − 1/2                   (14)
//! ```
//!
//! `u_φ,max = 1` at `r = 0.2`. We verify in `tests` below that `dp/dr` equals
//! the centripetal requirement `ρ u_φ²/r` on every branch and that `p` is
//! continuous at `r = 0.2` and `r = 0.4` — i.e. that the restatement really is
//! a steady solution of the incompressible Euler equations, independently of
//! whether we could read Gresho & Chan.
//!
//! The vortex core `r < 0.2` is in solid-body rotation at `Ω = u_φ/r = 5`, so
//! **one revolution is `T = 2π/5 = 0.4π ≈ 1.256637`** — matching Miczek et al.'s
//! choice of `qᵣ = 0.4π xᵣ/tᵣ`, which puts one revolution at their `t = 1.0`.
//!
//! The cross-code reference is **Miczek et al. Table 1**, "Percentage of kinetic
//! energy compared to the initial value after one revolution (t = 1.0) of the
//! Gresho vortex", on 40×40 cells, row "not preconditioned" (an unlimited
//! piecewise-linear MUSCL reconstruction with a Roe flux and implicit ESDIRK34
//! time stepping):
//!
//! | initial max. Mach | 10⁻¹  | 10⁻²  | 10⁻³  |
//! |-------------------|-------|-------|-------|
//! | not preconditioned| 94.47 | 74.52 | 49.24 |
//! | preconditioned    | 98.70 | 98.72 | 98.72 |
//!
//! ## What is gated
//!
//! Every band is declared in the case's TOML **before** the run, and this
//! binary exits non-zero when a band is missed. `sweep.py` re-evaluates every
//! band independently from the raw per-run records.
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_low_mach -- \
//!     examples/bench_low_mach/asymptotic.toml
//! ```
//!
//! Sharding for the Mac fleet: `--group <name>`, `--mach <m>`, `--n <n>` filter
//! the declared product; `--out <path>` chooses the JSONL destination. A
//! filtered run writes records and exits 0 without gating — the gate needs the
//! whole declared set, and `sweep.py` applies it after merging the shards.
//! Every record is appended and flushed as its run finishes, so a killed shard
//! still leaves the runs it did complete on disk.
//!
//! `--max-secs <S>` is a hard wall-clock cap **per run**. Explicit stepping
//! puts the step count at `O(1/M)` for fixed `t_final`, so the two lowest Mach
//! numbers dominate the sweep's cost. A run that hits the cap is written with
//! `"truncated": true` and is **excluded from every fit** by both this binary
//! and `sweep.py`: it reached a different physical time from its neighbours, so
//! including it would compare different problems. Truncation is reported as
//! WITHHELD, never as a result.

use cfd_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use cfd_eos::{Eos, IdealGas};
use cfd_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter, SolverConfig,
    SolverPlugin, SolverState,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig,
    Vec3,
};
use grass_app::prelude::*;
use serde::Deserialize;
use std::f64::consts::PI;

// ─── Declarative config ──────────────────────────────────────────────────────

#[derive(Debug, Clone, Deserialize)]
struct Config {
    case: CaseCfg,
    run: RunCfg,
    /// One or more (machs × resolutions) products. `name` labels the role each
    /// group plays in the gates.
    group: Vec<GroupCfg>,
    #[serde(default)]
    asymptotic: Option<AsymptoticGate>,
    #[serde(default)]
    gresho: Option<GreshoGate>,
}

#[derive(Debug, Clone, Deserialize)]
struct CaseCfg {
    /// "asymptotic" (Taylor–Green, Guillard & Viozat) or "gresho".
    kind: String,
    gamma: f64,
}

#[derive(Debug, Clone, Deserialize)]
struct RunCfg {
    /// Physical end time, **identical at every Mach number** — that is what
    /// makes the sweep an asymptotic test rather than a sweep of different
    /// problems. For `gresho` this is `revolutions × 0.4π`.
    t_final: f64,
    cfl: f64,
    /// "hllc" or "rusanov".
    scheme: String,
    /// "mc" (monotonized central) or "minmod".
    limiter: String,
    /// How many points of the kinetic-energy history to record.
    history_samples: usize,
}

#[derive(Debug, Clone, Deserialize)]
struct GroupCfg {
    name: String,
    machs: Vec<f64>,
    resolutions: Vec<usize>,
}

/// Bands for case 1, all declared before the run. See the module docs for what
/// the two exponents mean physically.
#[derive(Debug, Clone, Deserialize)]
struct AsymptoticGate {
    /// Which group's rows the gate is evaluated on.
    gated_group: String,
    /// `Δp/p̄ ∝ M^q`: `q = 2` is RR-3160's continuous scaling (eq. 10–12),
    /// `q = 1` is the Godunov failure of Proposition 3.1 / eq. (24).
    pressure_exponent_lo: f64,
    pressure_exponent_hi: f64,
    /// Below this the result is reported as the *textbook* low-Mach failure
    /// rather than merely an out-of-band exponent.
    pressure_exponent_godunov_max: f64,
    /// `ε ∝ M^s`: `s ≥ velocity_exponent_lo` means bounded.
    velocity_exponent_lo: f64,
    /// At or below this, the error is growing like the inverse Mach number.
    velocity_exponent_inverse_mach_max: f64,
    /// The vortex must still be recognisable at every Mach number.
    velocity_error_max: f64,
}

/// Bands for case 2, all declared before the run.
#[derive(Debug, Clone, Deserialize)]
struct GreshoGate {
    /// Group holding the fixed-Mach resolution ladder.
    ladder_group: String,
    /// Group holding the fixed-resolution Mach sweep compared with Miczek
    /// et al. (2015) Table 1.
    cross_code_group: String,
    /// No scheme may gain kinetic energy (Miczek et al. Fig. 3 shows central
    /// fluxes doing exactly that).
    ke_ratio_max: f64,
    /// Cross-code band at the reference's own grid and Mach number.
    cross_code_mach: f64,
    cross_code_n: usize,
    cross_code_ke_lo: f64,
    cross_code_ke_hi: f64,
}

// ─── Initial conditions ──────────────────────────────────────────────────────

/// Case 1 domain side: `L = 2π`, so the wavenumber is `k = 1` and the
/// vortex-core rotation period is `T_rot = 2π`.
const TG_DOMAIN: f64 = 2.0 * PI;
/// Case 2 domain side (Miczek et al. §4: `x, y ∈ [0,1]`).
const GRESHO_DOMAIN: f64 = 1.0;
/// Case 2 revolution period: the core `r < 0.2` rotates at `Ω = 5`.
const GRESHO_REVOLUTION: f64 = 0.4 * PI;

/// Taylor–Green velocity at `x`. Exact steady solution of 2D incompressible
/// Euler; `U₀ = 1`.
fn tg_velocity(x: Vec3) -> (f64, f64) {
    let k = 2.0 * PI / TG_DOMAIN;
    (
        (k * x[0]).sin() * (k * x[1]).cos(),
        -(k * x[0]).cos() * (k * x[1]).sin(),
    )
}

/// Taylor–Green pressure: `p∞ + (ρ₀U₀²/4)(cos 2kx + cos 2ky)` with
/// `p∞ = ρ₀U₀²/(γM²)`, which fixes `M = U₀/a∞` exactly and makes the initial
/// fluctuation `Δp/p∞ = γM²` — "well prepared" per RR-3160 eq. (10)–(12).
fn tg_pressure(gamma: f64, mach: f64, x: Vec3) -> f64 {
    let k = 2.0 * PI / TG_DOMAIN;
    let p_inf = 1.0 / (gamma * mach * mach);
    p_inf + 0.25 * ((2.0 * k * x[0]).cos() + (2.0 * k * x[1]).cos())
}

fn tg_state(gamma: f64, mach: f64, x: Vec3) -> ConsVar {
    let eos = IdealGas { gamma, r_gas: 1.0 };
    let (u, v) = tg_velocity(x);
    let p = tg_pressure(gamma, mach, x);
    let rho = 1.0;
    eos.prim_to_cons(&PrimVar::new(rho, u, v, 0.0, p, p / rho))
}

/// Gresho azimuthal velocity, Miczek et al. (2015) §4 (unnumbered).
fn gresho_u_phi(r: f64) -> f64 {
    if r < 0.2 {
        5.0 * r
    } else if r < 0.4 {
        2.0 - 5.0 * r
    } else {
        0.0
    }
}

/// `p₀` from Miczek et al. (2015) eq. (14), with `ϱ₀ = 1`, `u_φ,max = 1`.
fn gresho_p0(gamma: f64, mach_max: f64) -> f64 {
    1.0 / (gamma * mach_max * mach_max) - 0.5
}

/// Gresho pressure, Miczek et al. (2015) eq. (13).
fn gresho_pressure(gamma: f64, mach_max: f64, r: f64) -> f64 {
    let p0 = gresho_p0(gamma, mach_max);
    if r < 0.2 {
        p0 + 12.5 * r * r
    } else if r < 0.4 {
        p0 + 12.5 * r * r + 4.0 * (1.0 - 5.0 * r - 0.2_f64.ln() + r.ln())
    } else {
        p0 - 2.0 + 4.0 * 2.0_f64.ln()
    }
}

fn gresho_state(gamma: f64, mach_max: f64, x: Vec3) -> ConsVar {
    let eos = IdealGas { gamma, r_gas: 1.0 };
    let dx = x[0] - 0.5 * GRESHO_DOMAIN;
    let dy = x[1] - 0.5 * GRESHO_DOMAIN;
    let r = (dx * dx + dy * dy).sqrt();
    let u_phi = gresho_u_phi(r);
    // Azimuthal unit vector (−sinθ, cosθ) = (−dy/r, dx/r); r = 0 is the one
    // point where it is undefined, and u_φ(0) = 0 there anyway.
    let (u, v) = if r > 0.0 {
        (-u_phi * dy / r, u_phi * dx / r)
    } else {
        (0.0, 0.0)
    };
    let p = gresho_pressure(gamma, mach_max, r);
    let rho = 1.0;
    eos.prim_to_cons(&PrimVar::new(rho, u, v, 0.0, p, p / rho))
}

// ─── One run ─────────────────────────────────────────────────────────────────

/// Everything one (case, Mach, resolution) run reports.
#[derive(Debug, Clone)]
struct Record {
    case: String,
    group: String,
    mach: f64,
    n: usize,
    t_final: f64,
    t_reached: f64,
    steps: u64,
    wall_s: f64,
    /// True when the run hit `--max-secs` before reaching `t_final`. A
    /// truncated run is written out (so the cost is on the record) but it is
    /// **not** a measurement: both this binary's gate and `sweep.py` refuse to
    /// fit an exponent through it.
    truncated: bool,
    /// `(p_max − p_min) / p̄` at `t_final` — the quantity RR-3160 Fig. 2 plots
    /// as `p_norm` from its printed pressure min/max.
    dp_rel: f64,
    /// The same quantity in the initial condition, for reference.
    dp_rel_initial: f64,
    /// Relative L2 velocity error against the incompressible limit solution
    /// (which, for both cases, is the initial field — both are steady).
    vel_l2_err: f64,
    /// `E_kin(t_final) / E_kin(0)`.
    ke_ratio: f64,
    /// `max|u|(t_final) / max|u|(0)` — the peak angular velocity for Gresho.
    umax_ratio: f64,
    rho_min: f64,
    rho_max: f64,
    /// Sampled `(t, E_kin(t)/E_kin(0))`.
    ke_history: Vec<(f64, f64)>,
}

struct Diagnostics {
    p_mean: f64,
    p_min: f64,
    p_max: f64,
    ke: f64,
    umax: f64,
    rho_min: f64,
    rho_max: f64,
    vel_l2_err_num: f64,
    vel_l2_ref: f64,
}

/// Volume-weighted diagnostics over the owned cells only.
fn diagnose(app: &App, gamma: f64, ic: &dyn Fn(Vec3) -> ConsVar) -> Diagnostics {
    let eos = IdealGas { gamma, r_gas: 1.0 };
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let [ni, nj, _] = mesh.dims();

    let (mut vol, mut p_sum, mut ke) = (0.0, 0.0, 0.0);
    let mut p_min = f64::INFINITY;
    let mut p_max = f64::NEG_INFINITY;
    let mut umax: f64 = 0.0;
    let mut rho_min = f64::INFINITY;
    let mut rho_max = f64::NEG_INFINITY;
    let (mut err_num, mut ref_num) = (0.0, 0.0);

    for j in 0..nj {
        for i in 0..ni {
            let c = mesh.idx(i, j, 0);
            if !mesh.is_local_cell(c) {
                continue;
            }
            let u = &state.u[c];
            let cv = mesh.cell_volume(c);
            let p = eos.pressure(u);
            vol += cv;
            p_sum += p * cv;
            p_min = p_min.min(p);
            p_max = p_max.max(p);
            rho_min = rho_min.min(u.rho);
            rho_max = rho_max.max(u.rho);
            let vel = u.velocity();
            let speed = (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]).sqrt();
            umax = umax.max(speed);
            ke += 0.5 * u.rho * speed * speed * cv;

            // Incompressible-limit reference: the initial field, because both
            // cases are exact *steady* solutions of incompressible Euler.
            let exact = ic(mesh.cell_centroid(c));
            let ev = exact.velocity();
            let du = vel[0] - ev[0];
            let dv = vel[1] - ev[1];
            let dw = vel[2] - ev[2];
            err_num += (du * du + dv * dv + dw * dw) * cv;
            ref_num += (ev[0] * ev[0] + ev[1] * ev[1] + ev[2] * ev[2]) * cv;
        }
    }
    Diagnostics {
        p_mean: p_sum / vol,
        p_min,
        p_max,
        ke,
        umax,
        rho_min,
        rho_max,
        vel_l2_err_num: err_num,
        vel_l2_ref: ref_num,
    }
}

fn run_case(cfg: &Config, group: &str, mach: f64, n: usize, max_secs: Option<f64>) -> Record {
    let gamma = cfg.case.gamma;
    let kind = cfg.case.kind.as_str();
    let domain = match kind {
        "asymptotic" => TG_DOMAIN,
        "gresho" => GRESHO_DOMAIN,
        k => panic!("unknown case kind {k:?} (use \"asymptotic\" or \"gresho\")"),
    };

    let ic: std::sync::Arc<dyn Fn(Vec3) -> ConsVar + Send + Sync> = match kind {
        "asymptotic" => std::sync::Arc::new(move |x: Vec3| tg_state(gamma, mach, x)),
        _ => std::sync::Arc::new(move |x: Vec3| gresho_state(gamma, mach, x)),
    };

    let mesh = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: 1,
        ng: 2, // MUSCL needs two ghost layers.
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [domain, domain, domain / n as f64],
        y_edges: None,
        z_edges: None,
    };
    // Fully periodic in the two active axes: no boundary condition participates
    // in the measurement. The inert z axis carries slip walls; w ≡ 0 so they
    // never do anything.
    let bcs = BoundaryRegistry::default()
        .with_axis(0, Periodic)
        .with_axis(1, Periodic)
        .with_axis(2, SlipWall);

    let flux = match cfg.run.scheme.as_str() {
        "hllc" => MusclPlugin::<UniformMesh>::hllc(),
        "rusanov" => MusclPlugin::<UniformMesh>::rusanov(),
        s => panic!("unknown flux scheme {s:?} (use \"hllc\" or \"rusanov\")"),
    };
    let limiter = match cfg.run.limiter.as_str() {
        "mc" => SlopeLimiter::MonotonizedCentral,
        "minmod" => SlopeLimiter::Minmod,
        s => panic!("unknown limiter {s:?} (use \"mc\" or \"minmod\")"),
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::from_arc(ic.clone()))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(flux.with_limiter(limiter))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: cfg.run.cfl,
            fixed_dt: None,
            viscous: false,
            muscl: true,
        }));
    app.prepare();

    let ic = &*ic;
    let d0 = diagnose(&app, gamma, ic);
    let dp_rel_initial = (d0.p_max - d0.p_min) / d0.p_mean;
    let ke0 = d0.ke;
    let umax0 = d0.umax;

    let samples = cfg.run.history_samples.max(1);
    let sample_dt = cfg.run.t_final / samples as f64;
    let mut next_sample = sample_dt;
    let mut ke_history = vec![(0.0, 1.0)];

    let t0 = std::time::Instant::now();
    let mut steps = 0u64;
    let mut truncated = false;
    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= cfg.run.t_final {
            break;
        }
        // Hard wall-clock cap. Explicit stepping makes the step count grow as
        // 1/M at fixed physical time, so the two lowest Mach numbers are where
        // the whole sweep's budget goes; without a cap one of them can eat the
        // slot the rest of the sweep needs. Stopping early does not produce a
        // smaller measurement, it produces *no* measurement, so the record is
        // flagged and excluded from every fit.
        if let Some(cap) = max_secs {
            if t0.elapsed().as_secs_f64() >= cap {
                truncated = true;
                eprintln!(
                    "TRUNCATED: {kind} M={mach} N={n} hit the {cap:.0} s wall-clock cap at \
                     t = {t:.6e} of {:.6e} ({steps} RK3 steps); recorded as WITHHELD, not fitted",
                    cfg.run.t_final,
                );
                break;
            }
        }
        for _ in 0..3 {
            app.run(); // one TVD-RK3 step = three substeps
        }
        steps += 1;
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= next_sample {
            let d = diagnose(&app, gamma, ic);
            ke_history.push((t, d.ke / ke0));
            while next_sample <= t {
                next_sample += sample_dt;
            }
        }
        assert!(
            app.get_resource_ref::<SolverState>().unwrap().dt.is_finite(),
            "{kind} run at M={mach}, N={n} produced a non-finite timestep",
        );
    }
    let wall_s = t0.elapsed().as_secs_f64();

    let d = diagnose(&app, gamma, ic);
    let t_reached = app.get_resource_ref::<SolverState>().unwrap().time;
    // Positivity is checked even on a truncated run: a run that went
    // non-physical before the cap is a defect, not a budget problem.
    assert!(
        d.rho_min > 0.0 && d.rho_max.is_finite() && d.p_min > 0.0,
        "{kind} run at M={mach}, N={n} went non-physical \
         (rho in [{:.3e}, {:.3e}], p_min {:.3e})",
        d.rho_min,
        d.rho_max,
        d.p_min,
    );

    Record {
        case: kind.to_string(),
        group: group.to_string(),
        mach,
        n,
        t_final: cfg.run.t_final,
        t_reached,
        steps,
        wall_s,
        dp_rel: (d.p_max - d.p_min) / d.p_mean,
        dp_rel_initial,
        vel_l2_err: (d.vel_l2_err_num / d.vel_l2_ref).sqrt(),
        ke_ratio: d.ke / ke0,
        umax_ratio: d.umax / umax0,
        rho_min: d.rho_min,
        rho_max: d.rho_max,
        truncated,
        ke_history,
    }
}

// ─── Fits and gates ──────────────────────────────────────────────────────────

/// Least-squares slope of `log(y)` against `log(x)`.
fn log_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let m = lx.len() as f64;
    let sx: f64 = lx.iter().sum();
    let sy: f64 = ly.iter().sum();
    let sxx: f64 = lx.iter().map(|v| v * v).sum();
    let sxy: f64 = lx.iter().zip(&ly).map(|(a, b)| a * b).sum();
    (m * sxy - sx * sy) / (m * sxx - sx * sx)
}

// ─── JSONL output (hand-rolled; every value is a number or a bare label) ─────

fn json_escape(s: &str) -> String {
    s.chars()
        .flat_map(|c| match c {
            '"' => vec!['\\', '"'],
            '\\' => vec!['\\', '\\'],
            c => vec![c],
        })
        .collect()
}

fn record_json(r: &Record, host: &str) -> String {
    let hist: Vec<String> = r
        .ke_history
        .iter()
        .map(|(t, k)| format!("[{t:.9e},{k:.9e}]"))
        .collect();
    let arch = format!("{}-{}", std::env::consts::ARCH, std::env::consts::OS);
    let mut s = String::from("{");
    s.push_str(&format!(r#""case":"{}","#, json_escape(&r.case)));
    s.push_str(&format!(r#""group":"{}","#, json_escape(&r.group)));
    s.push_str(&format!(r#""host":"{}","#, json_escape(host)));
    s.push_str(&format!(r#""arch":"{}","#, json_escape(&arch)));
    s.push_str(&format!(r#""mach":{:.9e},"#, r.mach));
    s.push_str(&format!(r#""n":{},"#, r.n));
    s.push_str(&format!(r#""t_final":{:.9e},"#, r.t_final));
    s.push_str(&format!(r#""t_reached":{:.9e},"#, r.t_reached));
    s.push_str(&format!(r#""steps":{},"#, r.steps));
    s.push_str(&format!(r#""wall_s":{:.6},"#, r.wall_s));
    s.push_str(&format!(r#""dp_rel":{:.9e},"#, r.dp_rel));
    s.push_str(&format!(r#""dp_rel_initial":{:.9e},"#, r.dp_rel_initial));
    s.push_str(&format!(r#""vel_l2_err":{:.9e},"#, r.vel_l2_err));
    s.push_str(&format!(r#""ke_ratio":{:.9e},"#, r.ke_ratio));
    s.push_str(&format!(r#""umax_ratio":{:.9e},"#, r.umax_ratio));
    s.push_str(&format!(r#""rho_min":{:.9e},"#, r.rho_min));
    s.push_str(&format!(r#""rho_max":{:.9e},"#, r.rho_max));
    s.push_str(&format!(r#""truncated":{},"#, r.truncated));
    s.push_str(&format!(r#""ke_history":[{}]"#, hist.join(",")));
    s.push('}');
    s
}

// ─── main ────────────────────────────────────────────────────────────────────

struct Args {
    config: String,
    group: Option<String>,
    mach: Option<f64>,
    n: Option<usize>,
    out: Option<String>,
    /// Hard wall-clock cap **per run**, in seconds. See `run_case`.
    max_secs: Option<f64>,
}

fn parse_args() -> Args {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let mut config = None;
    let mut args = Args {
        config: String::new(),
        group: None,
        mach: None,
        n: None,
        out: None,
        max_secs: None,
    };
    let mut i = 0;
    while i < argv.len() {
        match argv[i].as_str() {
            "--group" => {
                args.group = Some(argv[i + 1].clone());
                i += 2;
            }
            "--mach" => {
                args.mach = Some(argv[i + 1].parse().expect("--mach wants a float"));
                i += 2;
            }
            "--n" => {
                args.n = Some(argv[i + 1].parse().expect("--n wants an integer"));
                i += 2;
            }
            "--out" => {
                args.out = Some(argv[i + 1].clone());
                i += 2;
            }
            "--max-secs" => {
                args.max_secs =
                    Some(argv[i + 1].parse().expect("--max-secs wants a float (seconds)"));
                i += 2;
            }
            other => {
                assert!(
                    !other.starts_with("--"),
                    "unknown flag {other:?}; usage: bench_low_mach <config.toml> \
                     [--group G] [--mach M] [--n N] [--out FILE] [--max-secs S]"
                );
                config = Some(other.to_string());
                i += 1;
            }
        }
    }
    args.config = config.expect(
        "usage: bench_low_mach <config.toml> [--group G] [--mach M] [--n N] [--out FILE] \
         [--max-secs S]",
    );
    args
}

fn main() {
    let args = parse_args();
    let text = std::fs::read_to_string(&args.config).expect("read config");
    let cfg: Config = toml::from_str(&text).expect("parse config");
    let host = std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| {
        std::process::Command::new("hostname")
            .output()
            .ok()
            .and_then(|o| String::from_utf8(o.stdout).ok())
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| "unknown".into())
    });

    // The declared product, and the (possibly filtered) subset we will run.
    let mut declared: Vec<(String, f64, usize)> = Vec::new();
    for g in &cfg.group {
        for &m in &g.machs {
            for &n in &g.resolutions {
                declared.push((g.name.clone(), m, n));
            }
        }
    }
    let selected: Vec<(String, f64, usize)> = declared
        .iter()
        .filter(|(g, m, n)| {
            args.group.as_ref().map_or(true, |w| w == g)
                && args.mach.map_or(true, |w| (w - m).abs() <= 1e-12 * w.abs().max(1.0))
                && args.n.map_or(true, |w| w == *n)
        })
        .cloned()
        .collect();
    assert!(
        !selected.is_empty(),
        "the --group/--mach/--n filter selected none of the {} declared runs",
        declared.len()
    );
    let complete = selected.len() == declared.len();

    println!(
        "bench_low_mach: case={} gamma={} scheme={}+MUSCL({}) cfl={} t_final={:.6} \
         host={host}  [{} of {} declared runs]",
        cfg.case.kind,
        cfg.case.gamma,
        cfg.run.scheme,
        cfg.run.limiter,
        cfg.run.cfl,
        cfg.run.t_final,
        selected.len(),
        declared.len(),
    );
    if cfg.case.kind == "gresho" {
        println!(
            "   one revolution = 2pi/5 = {:.6}; t_final is {:.3} revolutions",
            GRESHO_REVOLUTION,
            cfg.run.t_final / GRESHO_REVOLUTION,
        );
    }
    println!(
        "{:>12}  {:>8}  {:>5}  {:>12}  {:>12}  {:>10}  {:>10}  {:>9}  {:>9}",
        "group", "mach", "N", "dp/p(t=0)", "dp/p(T)", "L2(u) err", "Ekin(T)/0", "umax T/0", "steps"
    );

    let out_path = args.out.clone().unwrap_or_else(|| {
        format!("examples/bench_low_mach/results/{}.jsonl", cfg.case.kind)
    });
    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        std::fs::create_dir_all(parent).expect("create results dir");
    }
    // One JSON line per case, appended and flushed the moment that case
    // finishes, rather than one write at the end. The cost of this sweep grows
    // as 1/M, so a shard that is killed (wall-clock cap on the Mac, qdel, lost
    // ssh) in its last and most expensive run still leaves every cheaper run
    // on disk for `sweep.py` to merge.
    use std::io::Write;
    let mut sink = std::fs::File::create(&out_path).expect("create results file");
    let mut records: Vec<Record> = Vec::new();
    for (group, mach, n) in &selected {
        let r = run_case(&cfg, group, *mach, *n, args.max_secs);
        println!(
            "{:>12}  {:>8.4}  {:>5}  {:>12.5e}  {:>12.5e}  {:>10.4e}  {:>10.6}  {:>9.6}  {:>9}{}",
            r.group, r.mach, r.n, r.dp_rel_initial, r.dp_rel, r.vel_l2_err, r.ke_ratio,
            r.umax_ratio, r.steps,
            if r.truncated { "  TRUNCATED" } else { "" },
        );
        let json = record_json(&r, &host);
        writeln!(sink, "{json}").expect("write record");
        sink.flush().expect("flush record");
        // Also emit the record on stdout behind a marker. Concurrent `mac-run`
        // jobs launched from the same worktree share ONE remote directory, and
        // each job rsyncs the worktree on start — which deletes a sibling job's
        // output file before that sibling's `--pull` can fetch it. Observed on
        // 2026-12-05: the M=0.003, N=128 run completed in 746 s on mini-2 and
        // its record was wiped by a later shard's sync. stdout is streamed back
        // per job and cannot be clobbered, so `sweep.py` reconstructs every
        // record from these lines and treats the pulled file as a bonus.
        println!("RECORD_JSON {json}");
        records.push(r);
    }
    println!("\nwrote {} record(s) to {out_path}", records.len());

    let truncated = records.iter().filter(|r| r.truncated).count();
    if truncated > 0 {
        println!(
            "WITHHELD: {truncated} of {} run(s) hit the --max-secs cap and are not measurements. \
             The gate needs the whole declared set at full t_final.",
            records.len(),
        );
        return;
    }

    if !complete {
        println!(
            "PARTIAL: {} of {} declared runs; gates need the whole set. \
             Merge the shards and run sweep.py.",
            selected.len(),
            declared.len()
        );
        return;
    }

    let pass = match cfg.case.kind.as_str() {
        "asymptotic" => gate_asymptotic(cfg.asymptotic.as_ref().expect("[asymptotic] gate"), &records),
        "gresho" => gate_gresho(cfg.gresho.as_ref().expect("[gresho] gate"), &records),
        k => panic!("unknown case kind {k:?}"),
    };
    println!("\nOVERALL: {}", if pass { "PASS" } else { "FAIL" });
    if !pass {
        std::process::exit(1);
    }
}

fn gate_asymptotic(g: &AsymptoticGate, records: &[Record]) -> bool {
    let mut rows: Vec<&Record> = records.iter().filter(|r| r.group == g.gated_group).collect();
    rows.sort_by(|a, b| a.mach.partial_cmp(&b.mach).unwrap());
    assert!(rows.len() >= 3, "need >=3 Mach numbers to fit an exponent");
    // A run stopped by --max-secs reached a different physical time from the
    // others, so putting it in the fit would compare different problems. Refuse
    // rather than quietly report a contaminated exponent.
    assert!(
        rows.iter().all(|r| !r.truncated),
        "the gated group contains {} truncated run(s); the asymptotic fit needs every \
         Mach number at the same t_final",
        rows.iter().filter(|r| r.truncated).count(),
    );

    let machs: Vec<f64> = rows.iter().map(|r| r.mach).collect();
    let dps: Vec<f64> = rows.iter().map(|r| r.dp_rel).collect();
    let errs: Vec<f64> = rows.iter().map(|r| r.vel_l2_err).collect();
    let q = log_log_slope(&machs, &dps);
    let s = log_log_slope(&machs, &errs);
    let worst_err = errs.iter().copied().fold(0.0, f64::max);

    let a1 = q >= g.pressure_exponent_lo && q <= g.pressure_exponent_hi;
    let a2 = s >= g.velocity_exponent_lo;
    let a3 = worst_err <= g.velocity_error_max;

    println!("\n--- case 1 gates (group \"{}\", N = {}) ---", g.gated_group, rows[0].n);
    println!(
        "A1 pressure-fluctuation exponent q in dp/p ~ M^q: measured {q:.4}, \
         band [{:.2}, {:.2}] -> {}",
        g.pressure_exponent_lo,
        g.pressure_exponent_hi,
        if a1 { "PASS" } else { "FAIL" },
    );
    println!(
        "   reference: continuous Euler gives q = 2 (Guillard & Viozat RR-3160 \
         eq. 10-12); a Godunov/Roe discretisation gives q = 1 (Prop. 3.1, eq. 24)."
    );
    if q <= g.pressure_exponent_godunov_max {
        println!(
            "   >>> CONFIRMED low-Mach inconsistency: q = {q:.4} <= {:.2}. This is the \
             O(M) pressure mode of RR-3160 eq. (24), not a tuning problem.",
            g.pressure_exponent_godunov_max,
        );
    }
    println!(
        "A2 velocity-error exponent s in L2(u) ~ M^s: measured {s:.4}, requires \
         s >= {:.2} (bounded) -> {}",
        g.velocity_exponent_lo,
        if a2 { "PASS" } else { "FAIL" },
    );
    if s <= g.velocity_exponent_inverse_mach_max {
        println!(
            "   >>> CONFIRMED inverse-Mach error growth: s = {s:.4} <= {:.2} \
             (s = -1 is exactly 1/M).",
            g.velocity_exponent_inverse_mach_max,
        );
    }
    println!(
        "A3 worst relative L2 velocity error: {worst_err:.4e}, limit {:.2} -> {}",
        g.velocity_error_max,
        if a3 { "PASS" } else { "FAIL" },
    );
    for r in &rows {
        println!(
            "   M={:<7.4} dp/p = {:.5e} (initial {:.5e})  L2(u) = {:.5e}  Ekin(T)/Ekin(0) = {:.6}",
            r.mach, r.dp_rel, r.dp_rel_initial, r.vel_l2_err, r.ke_ratio,
        );
    }
    a1 && a2 && a3
}

fn gate_gresho(g: &GreshoGate, records: &[Record]) -> bool {
    let mut ladder: Vec<&Record> = records.iter().filter(|r| r.group == g.ladder_group).collect();
    ladder.sort_by_key(|r| r.n);
    let mut cross: Vec<&Record> =
        records.iter().filter(|r| r.group == g.cross_code_group).collect();
    cross.sort_by(|a, b| b.mach.partial_cmp(&a.mach).unwrap());
    assert!(ladder.len() >= 4, "the goal calls for a four-level grid ladder");

    let g1 = ladder.windows(2).all(|w| w[1].ke_ratio > w[0].ke_ratio);
    let g2 = ladder.windows(2).all(|w| w[1].umax_ratio > w[0].umax_ratio);
    let g3 = records.iter().all(|r| r.ke_ratio <= g.ke_ratio_max);
    let ref_row = cross.iter().find(|r| {
        (r.mach - g.cross_code_mach).abs() <= 1e-12 * g.cross_code_mach && r.n == g.cross_code_n
    });
    let g4 = ref_row.is_some_and(|r| {
        r.ke_ratio >= g.cross_code_ke_lo && r.ke_ratio <= g.cross_code_ke_hi
    });

    println!("\n--- case 2 gates ---");
    println!(
        "G1 Ekin(T)/Ekin(0) rises strictly with N over the ladder -> {}",
        if g1 { "PASS" } else { "FAIL" }
    );
    println!(
        "G2 max|u|(T)/max|u|(0) rises strictly with N over the ladder -> {}",
        if g2 { "PASS" } else { "FAIL" }
    );
    println!(
        "G3 no run gains kinetic energy (Ekin(T)/Ekin(0) <= {:.6}) -> {}",
        g.ke_ratio_max,
        if g3 { "PASS" } else { "FAIL" }
    );
    match ref_row {
        Some(r) => println!(
            "G4 cross-code at N={} M={}: Ekin retention {:.4} ({:.2}%), band [{:.2}, {:.2}] -> {}",
            g.cross_code_n,
            g.cross_code_mach,
            r.ke_ratio,
            100.0 * r.ke_ratio,
            g.cross_code_ke_lo,
            g.cross_code_ke_hi,
            if g4 { "PASS" } else { "FAIL" },
        ),
        None => println!("G4 cross-code row missing -> FAIL"),
    }
    println!(
        "   reference: Miczek, Roepke & Edelmann, A&A 576 A50 (2015) Table 1, \
         40x40, one revolution, row \"not preconditioned\": 94.47 / 74.52 / 49.24 % \
         at M = 1e-1 / 1e-2 / 1e-3."
    );
    println!("   resolution ladder at M = {}:", ladder[0].mach);
    for r in &ladder {
        println!(
            "     N={:<5} Ekin(T)/Ekin(0) = {:.6}   max|u| ratio = {:.6}   steps = {}",
            r.n, r.ke_ratio, r.umax_ratio, r.steps,
        );
    }
    println!("   cross-code Mach sweep at N = {} (reported, not gated):", g.cross_code_n);
    for r in &cross {
        println!(
            "     M={:<9.5} Ekin(T)/Ekin(0) = {:.6} ({:.2}%)   max|u| ratio = {:.6}",
            r.mach,
            r.ke_ratio,
            100.0 * r.ke_ratio,
            r.umax_ratio,
        );
    }
    g1 && g2 && g3 && g4
}

// ─── Initial-condition verification ──────────────────────────────────────────
//
// Neither initial condition is taken on trust. Both are checked here against
// the differential equation they are claimed to satisfy, so a transcription
// error in the formulae above fails `cargo test` rather than quietly shifting
// every number the benchmark reports.

#[cfg(test)]
mod tests {
    use super::*;

    /// Taylor–Green: `∇p = −ρ(u·∇)u` with `ρ = 1`, checked by central
    /// differences. This is what makes the field a steady incompressible Euler
    /// solution, and the module docs' claim about `p`.
    #[test]
    fn taylor_green_is_a_steady_incompressible_euler_solution() {
        let gamma = 1.4;
        let mach = 0.1;
        let h = 1e-6;
        for &(x, y) in &[(0.3, 0.7), (1.1, 2.9), (4.4, 5.2), (0.0, 0.0)] {
            let at = |a: f64, b: f64| tg_velocity([a, b, 0.0]);
            let (u, v) = at(x, y);
            let (u_xp, v_xp) = at(x + h, y);
            let (u_xm, v_xm) = at(x - h, y);
            let (u_yp, v_yp) = at(x, y + h);
            let (u_ym, v_ym) = at(x, y - h);
            let ux = (u_xp - u_xm) / (2.0 * h);
            let vx = (v_xp - v_xm) / (2.0 * h);
            let uy = (u_yp - u_ym) / (2.0 * h);
            let vy = (v_yp - v_ym) / (2.0 * h);
            // Divergence-free.
            assert!((ux + vy).abs() < 1e-8, "div u = {} at ({x},{y})", ux + vy);
            let px = (tg_pressure(gamma, mach, [x + h, y, 0.0])
                - tg_pressure(gamma, mach, [x - h, y, 0.0]))
                / (2.0 * h);
            let py = (tg_pressure(gamma, mach, [x, y + h, 0.0])
                - tg_pressure(gamma, mach, [x, y - h, 0.0]))
                / (2.0 * h);
            assert!(
                (px + (u * ux + v * uy)).abs() < 1e-6,
                "x-momentum residual {} at ({x},{y})",
                px + (u * ux + v * uy)
            );
            assert!(
                (py + (u * vx + v * vy)).abs() < 1e-6,
                "y-momentum residual {} at ({x},{y})",
                py + (u * vx + v * vy)
            );
        }
    }

    /// The reference Mach number really is `U₀/a∞`, and the initial pressure
    /// fluctuation really is `O(M²)` — RR-3160's "well prepared" condition.
    #[test]
    fn taylor_green_reference_mach_and_well_prepared_pressure() {
        let gamma = 1.4;
        for &mach in &[0.3, 0.1, 0.03, 0.01, 0.003] {
            let p_inf = 1.0 / (gamma * mach * mach);
            let a_inf = (gamma * p_inf / 1.0_f64).sqrt();
            assert!((1.0 / a_inf - mach).abs() < 1e-12, "M mismatch at {mach}");
            // p ranges over p∞ ± 1/2, so (pmax − pmin)/p∞ = γM² exactly.
            assert!(((1.0 / p_inf) - gamma * mach * mach).abs() < 1e-12 * gamma * mach * mach);
        }
    }

    /// Gresho: `dp/dr = ρ u_φ²/r` on every branch, by central differences, and
    /// `p` continuous at the two branch joins. This is the check that stands in
    /// for reading Gresho & Chan (1990) directly.
    #[test]
    fn gresho_pressure_balances_the_centripetal_force() {
        let gamma = 1.4;
        let mach = 0.1;
        let h = 1e-7;
        for k in 1..400 {
            let r = k as f64 * 0.0015; // 0.0015 .. 0.5985, skipping r = 0
            // Stay clear of the two kinks, where dp/dr is only one-sided.
            if (r - 0.2).abs() < 2.0 * h || (r - 0.4).abs() < 2.0 * h {
                continue;
            }
            let dpdr = (gresho_pressure(gamma, mach, r + h) - gresho_pressure(gamma, mach, r - h))
                / (2.0 * h);
            let want = gresho_u_phi(r).powi(2) / r; // ρ = 1
            assert!(
                (dpdr - want).abs() < 1e-4 * want.max(1.0),
                "dp/dr = {dpdr} but rho u_phi^2/r = {want} at r = {r}"
            );
        }
        // Continuity at the two branch joins. A finite difference across the
        // join cannot show this -- p has a nonzero slope there, so any offset
        // reports that slope, not a jump. Evaluate the neighbouring branch
        // formulae *at* the join instead.
        let p0 = gresho_p0(gamma, mach);
        let inner_at_02 = p0 + 12.5 * 0.2 * 0.2;
        let middle_at_02 =
            p0 + 12.5 * 0.2 * 0.2 + 4.0 * (1.0 - 5.0 * 0.2 - 0.2_f64.ln() + 0.2_f64.ln());
        let middle_at_04 =
            p0 + 12.5 * 0.4 * 0.4 + 4.0 * (1.0 - 5.0 * 0.4 - 0.2_f64.ln() + 0.4_f64.ln());
        let outer_at_04 = p0 - 2.0 + 4.0 * 2.0_f64.ln();
        assert!(
            (inner_at_02 - middle_at_02).abs() < 1e-12,
            "p jumps by {} at r = 0.2",
            middle_at_02 - inner_at_02
        );
        assert!(
            (middle_at_04 - outer_at_04).abs() < 1e-12,
            "p jumps by {} at r = 0.4",
            outer_at_04 - middle_at_04
        );
        // And u_phi itself is continuous (it has a kink at 0.2, not a jump).
        assert!((gresho_u_phi(0.2) - 1.0).abs() < 1e-15);
        assert!(gresho_u_phi(0.4).abs() < 1e-15);
    }

    /// Miczek et al. eq. (14) is what makes `M_max` the maximum Mach number of
    /// the setup, attained at `r = 0.2`.
    #[test]
    fn gresho_max_mach_is_attained_at_the_velocity_peak() {
        let gamma = 1.4;
        for &mach in &[0.1, 0.01, 0.001] {
            let m = |r: f64| {
                gresho_u_phi(r) / (gamma * gresho_pressure(gamma, mach, r) / 1.0_f64).sqrt()
            };
            assert!((m(0.2) - mach).abs() < 1e-12 * mach, "M(0.2) = {} != {mach}", m(0.2));
            for k in 0..600 {
                let r = k as f64 * 0.001;
                assert!(m(r) <= mach * (1.0 + 1e-12), "M({r}) = {} exceeds {mach}", m(r));
            }
        }
    }

    /// One revolution of the solid-body core.
    #[test]
    fn gresho_revolution_period() {
        // u_φ = 5r for r < 0.2, so Ω = 5 and T = 2π/5.
        assert!((GRESHO_REVOLUTION - 2.0 * PI / 5.0).abs() < 1e-15);
    }

    /// The log-log fit recovers a planted exponent.
    #[test]
    fn log_log_slope_recovers_a_planted_exponent() {
        let xs: [f64; 5] = [0.3, 0.1, 0.03, 0.01, 0.003];
        for p in [1.0, 2.0, -1.0] {
            let ys: Vec<f64> = xs.iter().map(|x| 3.7 * x.powf(p)).collect();
            assert!((log_log_slope(&xs, &ys) - p).abs() < 1e-10);
        }
    }
}
