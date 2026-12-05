//! `bench_viscous_conservation` — **discrete conservation of the viscous
//! (Navier–Stokes) path**: total mass, total momentum and total energy drift
//! over >= 1000 steps, in two cases, with a round-off-scaled band fixed before
//! the first production run.
//!
//! # Why this benchmark exists
//!
//! Every conservation gate this repository had before it is **inviscid Euler**:
//! `periodic_advected_pulse` (mass only, `viscous = false`), the global-mass
//! check inside `p4est_multirank` (slip-wall Euler box), and
//! `crates/test_cfd/tests/p4est_euler.rs`. The entire entry-heating ladder —
//! plume–surface interaction, re-entry, coupled material response — is
//! **viscous**. Nothing measured whether `cfd_solver::viscous_system` conserves
//! what it must. This case measures it.
//!
//! # The two cases
//!
//! * **`box`** — closed box, `[0,L]^2`, **no-slip adiabatic walls** on x and y,
//!   slip (symmetry) on the single-cell z axis. Initial condition is the
//!   divergence-free cellular vortex
//!   `u =  U sin^2(pi x/L) sin(2 pi y/L)`, `v = -U sin(2 pi x/L) sin^2(pi y/L)`,
//!   which vanishes identically on all four walls, so no-slip is satisfied
//!   exactly at `t = 0` and there is no impulsive-start singularity to confound
//!   the measurement. Uniform `rho`, uniform `p`.
//!   *Invariants:* mass and total energy (stationary adiabatic walls do no work
//!   and pass no heat). Momentum is **not** an invariant here — the walls exert
//!   a reaction force — so it is reported as a diagnostic and not gated.
//!
//! * **`shear`** — **doubly periodic** decaying double shear layer: the familiar
//!   `tanh` double-layer configuration of the incompressible-flow literature
//!   (Bell/Colella/Glaz-style projection-method tests, and Minion & Brown's
//!   under-resolved-flow studies). **No published number is used as a reference
//!   here** — the parameters below are this case's own choice, and the reference
//!   this benchmark measures against is the exact conservation law, not a
//!   dataset. The shape is
//!   `u = U_m + U_s tanh((y - L/4)/delta)` for `y <= L/2`,
//!   `u = U_m - U_s tanh((y - 3L/4)/delta)` above, with a
//!   `v = A sin(2 pi x/L)` perturbation. Also divergence-free. A non-zero mean
//!   `U_m` is added so that total x-momentum is a non-zero invariant that can be
//!   normalised by itself.
//!   *Invariants:* mass, **all three momentum components**, and total energy —
//!   a periodic domain has no boundary through which anything can leave.
//!
//! # Why a conservation statement is possible at all here
//!
//! Two properties of the discretisation are load-bearing and are checked by the
//! controls rather than assumed:
//!
//! 1. The inviscid sweep (`cfd_solver::flux_system`) is a **two-sided scatter**
//!    of one face flux, so on a uniform mesh an interior face's contributions to
//!    its two cells cancel in floating point exactly.
//! 2. At a `NoSlipWall` face the reflected ghost makes the HLLC mass flux and
//!    the HLLC energy flux **identically zero** (the ghost copies `rho` and
//!    `rho_e` and negates all momentum, so the star state has `u* = 0`), while
//!    the momentum flux is the physical wall force. That is why mass and energy
//!    are invariants of the closed box but momentum is not.
//!
//! # The band, and why it is a round-off band
//!
//! Fixed **before** the first production run, from round-off scaling alone, with
//! no reference to any measured value:
//!
//! ```text
//!     tol(N_cells, n_steps) = K * eps * (stages * n_steps) * sqrt(N_cells)
//!     K = 20,  eps = f64::EPSILON = 2.220446049250313e-16,  stages = 3 (TVD-RK3)
//! ```
//!
//! Reasoning: each cell's conserved state accrues an `O(eps * |u_c|)` rounding
//! per RK substage from the `u += dt * rhs` update. Those errors are
//! sign-independent across cells, so their contribution to a *global sum* of
//! `N_cells` terms grows as `sqrt(N_cells)` (a random walk in space), and the
//! substage count `stages * n_steps` enters linearly (a worst-case, correlated
//! walk in time — deliberately pessimistic relative to the `sqrt` a random time
//! walk would give). `K = 20` is the safety factor covering the per-face
//! arithmetic and the summation order of the reduction itself.
//!
//! The **discriminating prediction** of this band is what makes it a test and
//! not a fudge factor:
//!
//! * round-off drift **scales with step count** and is **independent of `mu`**;
//! * a viscous-flux or viscous-source defect **scales with `mu`** and does
//!   **not** shrink under mesh refinement.
//!
//! So the benchmark sweeps `mu` at fixed `dt` and fixed step count (`mu = 0`,
//! `mu0/10`, `mu0`, `10 mu0`) and separately sweeps resolution
//! (`N = 32, 64, 128, 256`) at fixed `dt` and fixed step count, i.e. at a fixed
//! physical end time. Two negative controls pin the round-off floor: `viscous =
//! false` (the repository's existing inviscid path) and `viscous = true` with
//! `mu = 0` (the viscous system wired in but contributing exactly zero). Both
//! must land at the band.
//!
//! # The dissipation identity (what turns "it drifts" into "this term is missing")
//!
//! `viscous_system` adds, per cell, `(0, mu grad^2 u, mu grad^2 v, mu grad^2 w,
//! u . mu grad^2 u + kappa grad^2 T)`. The correct total-energy viscous flux
//! divergence is `div(tau . u) + div(kappa grad T)`; what is present is
//! `u . (div tau) + div(kappa grad T)`. The difference is exactly the viscous
//! dissipation `tau : grad u`, which is **absent**. Summing the energy RHS over
//! the domain and discretely integrating by parts gives, exactly (uniform mesh,
//! constant `mu`, interior faces weight 1, wall faces weight 1/2):
//!
//! ```text
//!     d/dt sum_c (rho E)_c V_c  =  -Phi,
//!     Phi = mu * h_z * sum_faces [ (delta u)^2 + (delta v)^2 ]
//! ```
//!
//! and `sum_c kappa grad^2 T * V_c = 0` (telescoping; adiabatic walls contribute
//! nothing because the `NoSlipWall` ghost preserves `T`). So this case computes
//! `Phi(t)` independently of the solver, trapezoid-integrates it over the run,
//! and reports `-Delta E / integral(Phi dt)`. A ratio of 1 identifies the drift
//! as the missing dissipation term; a ratio far from 1 would mean something else
//! (a non-conservative flux, a halo bug) and would need a different fix.
//!
//! # Scope — this case does not fix `cfd_solver`
//!
//! Per the goal it owns, a FAIL here is the deliverable. No solver crate is
//! touched; the drift is recorded with a minimal reproducer (`--case repro`).

use std::time::Instant;

use cfd_boundary::{
    BoundaryRegistry, NoSlipWall, Periodic, SlipWall, StructuredBoundaryPlugin,
};
use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig,
    Vec3,
};
use grass_app::prelude::*;

// ── Case constants (declarative; identical for every case in the matrix) ─────

/// Domain edge length [m].
const L: f64 = 1.0;
/// Reference density [kg/m^3] (uniform initial condition).
const RHO0: f64 = 1.225;
/// Reference pressure [Pa] (uniform initial condition).
const P0: f64 = 101325.0;
/// Velocity scale [m/s]. `M = U_REF / a0 = 34 / 340.3 = 0.0999`, i.e. the
/// nearly-incompressible regime, so the flow is a smooth vortical field with no
/// shocks and the conservation statement is not contaminated by limiter
/// switching.
const U_REF: f64 = 34.0;
/// Shear-layer thickness [m] for the `shear` case: `L/10`, so the layer spans
/// ~3.2 cells at the coarsest ladder rung and ~26 at the finest.
const DELTA: f64 = L / 10.0;
/// Transverse perturbation amplitude for the `shear` case [m/s].
const A_PERT: f64 = 0.05 * U_REF;

/// The reference constant viscosity `mu0` [Pa.s], set by `Re = rho U L / mu = 100`.
/// Deliberately ~2e4x air's physical `1.8e-5`: `Viscosity::Constant` exists
/// precisely so a case can pin a Reynolds number in a compressible solver, and at
/// air's real `mu` the viscous terms would be below the round-off floor and this
/// benchmark would measure nothing.
const MU0: f64 = RHO0 * U_REF * L / 100.0;

/// TVD-RK3 substages per completed step.
const STAGES: usize = 3;
/// Band safety factor (see module docs). Fixed before the first production run.
const BAND_K: f64 = 20.0;

// ── Band ─────────────────────────────────────────────────────────────────────

/// Pre-registered round-off band for a *relative* invariant drift after
/// `n_steps` completed TVD-RK3 steps on `n_cells` owned cells.
fn band(n_cells: usize, n_steps: usize) -> f64 {
    BAND_K * f64::EPSILON * (STAGES * n_steps) as f64 * (n_cells as f64).sqrt()
}

// ── Case definition ──────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Case {
    /// Closed box, no-slip adiabatic walls on x and y.
    ClosedBox,
    /// Doubly periodic decaying double shear layer.
    Shear,
}

impl Case {
    fn name(self) -> &'static str {
        match self {
            Case::ClosedBox => "box",
            Case::Shear => "shear",
        }
    }
    /// Is this axis periodic? (z is never periodic: it is a single slip-walled cell.)
    fn periodic(self, axis: usize) -> bool {
        matches!(self, Case::Shear) && axis < 2
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Transport {
    /// `viscous = false`: the inviscid Euler path, untouched.
    Inviscid,
    /// `viscous = true` with a pinned constant `mu` (may be 0.0).
    Constant(f64),
    /// `viscous = true` with air's Sutherland `mu(T)` — the solver default, and
    /// what every entry-heating case would use.
    Sutherland,
}

impl Transport {
    fn viscous(self) -> bool {
        !matches!(self, Transport::Inviscid)
    }
    fn label(self) -> String {
        match self {
            Transport::Inviscid => "inviscid".to_owned(),
            Transport::Constant(mu) => format!("mu={mu:.6e}"),
            Transport::Sutherland => "sutherland".to_owned(),
        }
    }
    /// `mu` for the independent dissipation integral. `None` when `mu` is not a
    /// single constant (Sutherland), in which case the identity does not apply.
    fn const_mu(self) -> Option<f64> {
        match self {
            Transport::Inviscid => Some(0.0),
            Transport::Constant(mu) => Some(mu),
            Transport::Sutherland => None,
        }
    }
}

// ── Initial conditions ───────────────────────────────────────────────────────

/// Divergence-free cellular vortex that vanishes on every wall of `[0,L]^2`:
/// `u = U sin^2(pi x/L) sin(2 pi y/L)`, `v = -U sin(2 pi x/L) sin^2(pi y/L)`.
/// `div u = (pi U/L)[sin(2pi x/L) sin(2pi y/L)] - (pi U/L)[sin(2pi x/L) sin(2pi y/L)] = 0`.
fn box_velocity(x: f64, y: f64) -> (f64, f64) {
    let (sx, sy) = (std::f64::consts::PI * x / L, std::f64::consts::PI * y / L);
    let u = U_REF * sx.sin() * sx.sin() * (2.0 * sy).sin();
    let v = -U_REF * (2.0 * sx).sin() * sy.sin() * sy.sin();
    (u, v)
}

/// `tanh` double shear layer plus a non-zero mean `U_m = U_REF`
/// (so total x-momentum is a non-zero invariant) and a transverse perturbation.
fn shear_velocity(x: f64, y: f64) -> (f64, f64) {
    let u = if y <= 0.5 * L {
        U_REF + U_REF * ((y - 0.25 * L) / DELTA).tanh()
    } else {
        U_REF - U_REF * ((y - 0.75 * L) / DELTA).tanh()
    };
    let v = A_PERT * (2.0 * std::f64::consts::PI * x / L).sin();
    (u, v)
}

fn velocity(case: Case, x: f64, y: f64) -> (f64, f64) {
    match case {
        Case::ClosedBox => box_velocity(x, y),
        Case::Shear => shear_velocity(x, y),
    }
}

// ── Invariants ───────────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, Default)]
struct Invariants {
    mass: f64,
    mom: [f64; 3],
    energy: f64,
    kinetic: f64,
    internal: f64,
    /// Independently computed discrete dissipation `Phi` at this instant.
    phi: f64,
}

/// Sum the conserved invariants over owned cells, plus the independent discrete
/// dissipation `Phi`. Serial only (one rank): `is_local_cell` is still honoured
/// so the sum is correct if this is ever run decomposed.
fn invariants(app: &App, case: Case, mu: Option<f64>) -> Invariants {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let gas = *app.get_resource_ref::<IdealGas>().unwrap();

    let [ni, nj, nk] = mesh.dims();
    let mut inv = Invariants::default();
    for k in 0..nk {
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, k);
                if !mesh.is_local_cell(c) {
                    continue;
                }
                let v = mesh.cell_volume(c);
                let u = state.u[c];
                inv.mass += u.rho * v;
                inv.mom[0] += u.rho_u * v;
                inv.mom[1] += u.rho_v * v;
                inv.mom[2] += u.rho_w * v;
                inv.energy += u.rho_e * v;
                let ke = u.kinetic_energy();
                inv.kinetic += ke * v;
                inv.internal += (u.rho_e - ke) * v;
            }
        }
    }

    // ── Independent discrete dissipation Phi ──────────────────────────────────
    // Phi = mu * h_z * sum_faces [ (du)^2 + (dv)^2 ], interior faces weight 1,
    // wall faces weight 1/2 (see module docs for the exact algebra). Neighbour
    // values are reconstructed here from the owned cells by index arithmetic
    // (periodic) or momentum negation (no-slip wall) rather than read from the
    // ghost layer, so Phi does not depend on which RK substage last filled the
    // ghosts.
    if let Some(mu) = mu {
        if mu != 0.0 {
            let hz = mesh.spacing(2, 0);
            // Cell-centre velocities over the owned block.
            let vel = |i: usize, j: usize| -> (f64, f64) {
                let c = mesh.idx(i, j, 0);
                let u = state.u[c];
                (u.rho_u / u.rho, u.rho_v / u.rho)
            };
            let mut sum = 0.0;
            // x-faces.
            for j in 0..nj {
                for i in 0..ni {
                    let (u0, v0) = vel(i, j);
                    if i + 1 < ni {
                        let (u1, v1) = vel(i + 1, j);
                        sum += (u1 - u0) * (u1 - u0) + (v1 - v0) * (v1 - v0);
                    } else if case.periodic(0) {
                        let (u1, v1) = vel(0, j);
                        sum += (u1 - u0) * (u1 - u0) + (v1 - v0) * (v1 - v0);
                    } else {
                        // high-x no-slip wall: ghost velocity = -interior.
                        sum += 0.5 * (4.0 * u0 * u0 + 4.0 * v0 * v0);
                    }
                }
                if !case.periodic(0) {
                    // low-x no-slip wall.
                    let (u0, v0) = vel(0, j);
                    sum += 0.5 * (4.0 * u0 * u0 + 4.0 * v0 * v0);
                }
            }
            // y-faces.
            for i in 0..ni {
                for j in 0..nj {
                    let (u0, v0) = vel(i, j);
                    if j + 1 < nj {
                        let (u1, v1) = vel(i, j + 1);
                        sum += (u1 - u0) * (u1 - u0) + (v1 - v0) * (v1 - v0);
                    } else if case.periodic(1) {
                        let (u1, v1) = vel(i, 0);
                        sum += (u1 - u0) * (u1 - u0) + (v1 - v0) * (v1 - v0);
                    } else {
                        sum += 0.5 * (4.0 * u0 * u0 + 4.0 * v0 * v0);
                    }
                }
                if !case.periodic(1) {
                    let (u0, v0) = vel(i, 0);
                    sum += 0.5 * (4.0 * u0 * u0 + 4.0 * v0 * v0);
                }
            }
            inv.phi = mu * hz * sum;
        }
    }
    let _ = gas;
    inv
}

// ── Run ──────────────────────────────────────────────────────────────────────

struct Sample {
    step: usize,
    time: f64,
    inv: Invariants,
}

#[allow(clippy::too_many_arguments)]
fn run_case(
    case: Case,
    n: usize,
    transport: Transport,
    dt: f64,
    steps: usize,
    sample_every: usize,
    max_seconds: f64,
) -> (Vec<Sample>, &'static str, f64) {
    let gas = IdealGas::air();
    let t0 = P0 / (RHO0 * gas.r_gas);
    let ic = move |x: Vec3| {
        let (u, v) = velocity(case, x[0], x[1]);
        gas.prim_to_cons(&PrimVar::new(RHO0, u, v, 0.0, P0, t0))
    };

    let h = L / n as f64;
    let mesh = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [L, L, h],
        y_edges: None,
        z_edges: None,
    };

    let bcs = match case {
        Case::ClosedBox => BoundaryRegistry::default()
            .with_axis(0, NoSlipWall)
            .with_axis(1, NoSlipWall)
            .with_axis(2, SlipWall),
        Case::Shear => BoundaryRegistry::default()
            .with_axis(0, Periodic)
            .with_axis(1, Periodic)
            .with_axis(2, SlipWall),
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(ic))
        .add_plugins(IdealGasPlugin)
        // StructuredBoundaryPlugin handles the periodic slabs; it also applies
        // the owner-only BC fill, so it is correct for the all-wall box too.
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        // HLLC, not Rusanov: Rusanov's numerical viscosity ~ 0.5 rho a h would be
        // comparable to the physical mu at these parameters, which would mix
        // numerical and physical dissipation in the energy budget. Same reasoning
        // as the Poiseuille gate.
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            // A FIXED dt, identical across the mu sweep and across the resolution
            // ladder. This is what makes "drift scales with step count, not with
            // mu" a falsifiable statement: with a CFL-chosen dt, a larger mu
            // would shrink dt and confound dt-dependence with mu-dependence.
            fixed_dt: Some(dt),
            viscous: transport.viscous(),
            muscl: false,
        }));
    if let Transport::Constant(mu) = transport {
        app.add_resource(Viscosity::Constant(mu));
    }
    // Transport::Sutherland leaves IdealGasPlugin's default Viscosity in place.
    app.prepare();

    let mu = transport.const_mu();
    let mut samples = vec![Sample { step: 0, time: 0.0, inv: invariants(&app, case, mu) }];
    let started = Instant::now();
    let mut stop_reason = "completed";
    let mut done = 0usize;
    for s in 1..=steps {
        for _ in 0..STAGES {
            app.run();
        }
        done = s;
        if s % sample_every == 0 || s == steps {
            let time = app.get_resource_ref::<SolverState>().unwrap().time;
            samples.push(Sample { step: s, time, inv: invariants(&app, case, mu) });
        }
        if started.elapsed().as_secs_f64() > max_seconds {
            stop_reason = "wall_clock_cap";
            let time = app.get_resource_ref::<SolverState>().unwrap().time;
            if samples.last().map(|x| x.step) != Some(s) {
                samples.push(Sample { step: s, time, inv: invariants(&app, case, mu) });
            }
            break;
        }
    }

    // Non-physical state is a hard failure of the run, not a conservation result.
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        if !state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0 && u.rho_e.is_finite()) {
            stop_reason = "non_physical";
        }
    }
    let _ = done;
    (samples, stop_reason, started.elapsed().as_secs_f64())
}

// ── Scaling fit ──────────────────────────────────────────────────────────────

/// Least-squares slope of `ln|drift|` against `ln(step)`, over samples with a
/// non-zero drift. `q ~ 1` is a linear-in-step accumulation (a source-term
/// defect, or worst-case correlated round-off); `q ~ 0.5` is a random walk.
fn step_exponent(samples: &[Sample], pick: impl Fn(&Invariants) -> f64) -> Option<f64> {
    let i0 = pick(&samples[0].inv);
    let pts: Vec<(f64, f64)> = samples
        .iter()
        .skip(1)
        .filter_map(|s| {
            let d = (pick(&s.inv) - i0).abs();
            if d > 0.0 && s.step > 0 {
                Some(((s.step as f64).ln(), d.ln()))
            } else {
                None
            }
        })
        .collect();
    if pts.len() < 3 {
        return None;
    }
    let m = pts.len() as f64;
    let sx: f64 = pts.iter().map(|p| p.0).sum();
    let sy: f64 = pts.iter().map(|p| p.1).sum();
    let sxx: f64 = pts.iter().map(|p| p.0 * p.0).sum();
    let sxy: f64 = pts.iter().map(|p| p.0 * p.1).sum();
    Some((m * sxy - sx * sy) / (m * sxx - sx * sx))
}

// ── CLI ──────────────────────────────────────────────────────────────────────

struct Args {
    case: String,
    n: usize,
    transport: Transport,
    dt: f64,
    steps: usize,
    sample_every: usize,
    out: Option<String>,
    label: String,
    max_seconds: f64,
}

fn parse_args() -> Args {
    let mut a = Args {
        case: "shear".to_owned(),
        n: 64,
        transport: Transport::Constant(MU0),
        dt: 1.0e-5,
        steps: 2000,
        sample_every: 10,
        out: None,
        label: String::new(),
        max_seconds: 1800.0,
    };
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < argv.len() {
        let next = |i: usize| -> String {
            argv.get(i + 1).cloned().unwrap_or_else(|| panic!("{} needs a value", argv[i]))
        };
        match argv[i].as_str() {
            "--case" => {
                a.case = next(i);
                i += 1;
            }
            "--n" => {
                a.n = next(i).parse().expect("--n");
                i += 1;
            }
            "--mu" => {
                let s = next(i);
                a.transport = match s.as_str() {
                    "inviscid" => Transport::Inviscid,
                    "sutherland" => Transport::Sutherland,
                    "mu0" => Transport::Constant(MU0),
                    other => Transport::Constant(
                        other.parse::<f64>().expect("--mu: number | inviscid | sutherland | mu0"),
                    ),
                };
                i += 1;
            }
            "--dt" => {
                a.dt = next(i).parse().expect("--dt");
                i += 1;
            }
            "--steps" => {
                a.steps = next(i).parse().expect("--steps");
                i += 1;
            }
            "--sample-every" => {
                a.sample_every = next(i).parse().expect("--sample-every");
                i += 1;
            }
            "--out" => {
                a.out = Some(next(i));
                i += 1;
            }
            "--label" => {
                a.label = next(i);
                i += 1;
            }
            "--max-seconds" => {
                a.max_seconds = next(i).parse().expect("--max-seconds");
                i += 1;
            }
            other => panic!("unknown argument {other:?}"),
        }
        i += 1;
    }
    a
}

// ── Minimal reproducer ───────────────────────────────────────────────────────

/// `--case repro`: the smallest run that exhibits the total-energy defect.
/// 16x16 doubly periodic box, one sinusoidal shear `u = U sin(2 pi y/L)`,
/// constant `mu`, 10 steps. Prints the measured total-energy drift next to the
/// independently computed dissipation integral. Nothing else is needed to
/// reproduce the FAIL.
fn repro() {
    println!("bench_viscous_conservation --case repro");
    println!("16x16 doubly periodic, u = U sin(2 pi y/L), constant mu, 10 steps\n");
    let gas = IdealGas::air();
    let t0 = P0 / (RHO0 * gas.r_gas);
    let mu = MU0;
    let n = 16usize;
    let h = L / n as f64;
    let ic = move |x: Vec3| {
        let u = U_REF * (2.0 * std::f64::consts::PI * x[1] / L).sin();
        gas.prim_to_cons(&PrimVar::new(RHO0, u, 0.0, 0.0, P0, t0))
    };
    let mesh = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: 1,
        ng: 1,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [L, L, h],
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with_axis(0, Periodic)
        .with_axis(1, Periodic)
        .with_axis(2, SlipWall);
    let dt = 1.0e-5;
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(ic))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            fixed_dt: Some(dt),
            viscous: true,
            muscl: false,
        }));
    app.add_resource(Viscosity::Constant(mu));
    app.prepare();

    let i0 = invariants(&app, Case::Shear, Some(mu));
    let mut phi_int = 0.0;
    let mut phi_prev = i0.phi;
    for _ in 0..10 {
        for _ in 0..STAGES {
            app.run();
        }
        let s = invariants(&app, Case::Shear, Some(mu));
        phi_int += 0.5 * (phi_prev + s.phi) * dt;
        phi_prev = s.phi;
    }
    let i1 = invariants(&app, Case::Shear, Some(mu));
    let de = i1.energy - i0.energy;
    println!("  mu                       = {mu:.6e} Pa.s");
    println!("  dt                       = {dt:.6e} s, 10 steps (TVD-RK3)");
    println!("  total mass    drift/mass = {:.6e}", (i1.mass - i0.mass) / i0.mass);
    println!(
        "  x-momentum    drift/|p0| = {:.6e}",
        (i1.mom[0] - i0.mom[0]) / i0.mom[0].abs().max(RHO0 * U_REF * L * L * h)
    );
    println!("  total energy  drift/E0   = {:.6e}", de / i0.energy);
    println!("  kinetic       drift/E0   = {:.6e}", (i1.kinetic - i0.kinetic) / i0.energy);
    println!("  internal      drift/E0   = {:.6e}", (i1.internal - i0.internal) / i0.energy);
    println!("  -dE / integral(Phi dt)   = {:.6}", -de / phi_int);
    println!("  band(N={}, 10 steps)      = {:.6e}", n * n, band(n * n, 10));
    println!(
        "\n  Total energy falls by the kinetic energy the viscous term removes;"
    );
    println!("  internal energy does not rise to absorb it. The missing term is");
    println!("  tau : grad u in `cfd_solver::viscous_system`'s energy RHS.");
}

// ── main ─────────────────────────────────────────────────────────────────────

fn main() {
    let a = parse_args();
    if a.case == "repro" {
        repro();
        return;
    }
    let case = match a.case.as_str() {
        "box" => Case::ClosedBox,
        "shear" => Case::Shear,
        other => panic!("--case must be box | shear | repro (got {other:?})"),
    };
    let label = if a.label.is_empty() {
        format!("{}_n{}_{}", case.name(), a.n, a.transport.label().replace('.', "p"))
    } else {
        a.label.clone()
    };

    println!("bench_viscous_conservation :: case={} N={} transport={} dt={:.6e} steps={}",
        case.name(), a.n, a.transport.label(), a.dt, a.steps);

    let (samples, stop_reason, secs) =
        run_case(case, a.n, a.transport, a.dt, a.steps, a.sample_every, a.max_seconds);

    let n_cells = a.n * a.n;
    let last = samples.last().expect("at least one sample");
    let n_done = last.step;
    let tol = band(n_cells, n_done.max(1));
    let i0 = samples[0].inv;
    let i1 = last.inv;

    // Reference scales. Mass and energy normalise by their own initial value.
    // Momentum normalises by max(|initial|, rho0 U_ref V): in the closed box the
    // initial momentum is identically zero (the cellular vortex integrates to
    // zero), so a self-normalisation is undefined and a momentum *scale* is the
    // only honest denominator.
    let volume = L * L * (L / a.n as f64);
    let mom_ref = (RHO0 * U_REF * volume).max(1e-300);
    let rel = |v1: f64, v0: f64, refv: f64| (v1 - v0) / refv;

    let d_mass = rel(i1.mass, i0.mass, i0.mass);
    let d_mom = [
        rel(i1.mom[0], i0.mom[0], i0.mom[0].abs().max(mom_ref)),
        rel(i1.mom[1], i0.mom[1], i0.mom[1].abs().max(mom_ref)),
        rel(i1.mom[2], i0.mom[2], i0.mom[2].abs().max(mom_ref)),
    ];
    let d_energy = rel(i1.energy, i0.energy, i0.energy);
    let d_ke = rel(i1.kinetic, i0.kinetic, i0.energy);
    let d_ie = rel(i1.internal, i0.internal, i0.energy);

    // Trapezoid integral of the independent dissipation Phi over the samples.
    let mut phi_int = 0.0;
    for w in samples.windows(2) {
        phi_int += 0.5 * (w[0].inv.phi + w[1].inv.phi) * (w[1].time - w[0].time);
    }
    let phi_ratio = if phi_int != 0.0 { -(i1.energy - i0.energy) / phi_int } else { f64::NAN };

    let q_mass = step_exponent(&samples, |i| i.mass);
    let q_mom = step_exponent(&samples, |i| i.mom[0]);
    let q_energy = step_exponent(&samples, |i| i.energy);

    // ── Verdict ──────────────────────────────────────────────────────────────
    // Gated invariants, per case:
    //   box   : mass, total energy. (Momentum is NOT an invariant: the walls
    //           exert a reaction force. Reported, not gated.)
    //   shear : mass, all three momentum components, total energy.
    let gate_mom = case == Case::Shear;
    let mut fails: Vec<String> = Vec::new();
    let check = |name: &str, v: f64, fails: &mut Vec<String>| {
        if !(v.abs() <= tol) {
            fails.push(format!("{name} {v:+.6e} outside +/-{tol:.6e}"));
        }
    };
    check("mass", d_mass, &mut fails);
    check("energy", d_energy, &mut fails);
    if gate_mom {
        check("mom_x", d_mom[0], &mut fails);
        check("mom_y", d_mom[1], &mut fails);
        check("mom_z", d_mom[2], &mut fails);
    }
    let incomplete = stop_reason != "completed" || n_done < a.steps;
    let verdict = if incomplete {
        "INCOMPLETE"
    } else if fails.is_empty() {
        "PASS"
    } else {
        "FAIL"
    };

    println!("\n  cells                 = {n_cells}  ({} x {})", a.n, a.n);
    println!("  completed steps       = {n_done} / {}", a.steps);
    println!("  t_final               = {:.6e} s", last.time);
    println!("  band (pre-registered) = {tol:.6e}");
    println!("  d_mass   / mass0      = {d_mass:+.6e}   per step {:+.6e}", d_mass / n_done.max(1) as f64);
    println!("  d_mom_x  / p_ref      = {:+.6e}   per step {:+.6e}", d_mom[0], d_mom[0] / n_done.max(1) as f64);
    println!("  d_mom_y  / p_ref      = {:+.6e}   per step {:+.6e}", d_mom[1], d_mom[1] / n_done.max(1) as f64);
    println!("  d_mom_z  / p_ref      = {:+.6e}", d_mom[2]);
    println!("  d_energy / E0         = {d_energy:+.6e}   per step {:+.6e}", d_energy / n_done.max(1) as f64);
    println!("  d_kinetic/ E0         = {d_ke:+.6e}");
    println!("  d_internal/E0         = {d_ie:+.6e}");
    println!("  -dE / int(Phi dt)     = {phi_ratio:.6}");
    println!("  step exponent q       = mass {:?} mom_x {:?} energy {:?}", q_mass, q_mom, q_energy);
    println!("  gated                 = mass, energy{}", if gate_mom { ", momentum" } else { " (momentum reported only: wall reaction force)" });
    println!("  wall clock            = {secs:.1} s  stop_reason={stop_reason}");
    for f in &fails {
        println!("  FAIL: {f}");
    }
    println!("\n  verdict = {verdict}");

    if let Some(path) = &a.out {
        if let Some(dir) = std::path::Path::new(path).parent() {
            let _ = std::fs::create_dir_all(dir);
        }
        let mut j = String::new();
        j.push_str("{\n");
        j.push_str(&format!("  \"label\": \"{label}\",\n"));
        j.push_str(&format!("  \"case\": \"{}\",\n", case.name()));
        j.push_str(&format!("  \"n\": {},\n", a.n));
        j.push_str(&format!("  \"n_cells\": {n_cells},\n"));
        j.push_str(&format!("  \"transport\": \"{}\",\n", a.transport.label()));
        j.push_str(&format!(
            "  \"mu\": {},\n",
            match a.transport.const_mu() {
                Some(m) => format!("{m:.17e}"),
                None => "null".to_owned(),
            }
        ));
        j.push_str(&format!("  \"viscous\": {},\n", a.transport.viscous()));
        j.push_str(&format!("  \"dt\": {:.17e},\n", a.dt));
        j.push_str(&format!("  \"steps_requested\": {},\n", a.steps));
        j.push_str(&format!("  \"steps_done\": {n_done},\n"));
        j.push_str(&format!("  \"t_final\": {:.17e},\n", last.time));
        j.push_str(&format!("  \"band\": {tol:.17e},\n"));
        j.push_str(&format!("  \"band_k\": {BAND_K},\n"));
        j.push_str(&format!("  \"stages\": {STAGES},\n"));
        j.push_str(&format!("  \"mass0\": {:.17e},\n", i0.mass));
        j.push_str(&format!("  \"energy0\": {:.17e},\n", i0.energy));
        j.push_str(&format!("  \"mom0\": [{:.17e}, {:.17e}, {:.17e}],\n", i0.mom[0], i0.mom[1], i0.mom[2]));
        j.push_str(&format!("  \"mom_ref\": {mom_ref:.17e},\n"));
        j.push_str(&format!("  \"d_mass\": {d_mass:.17e},\n"));
        j.push_str(&format!("  \"d_mom\": [{:.17e}, {:.17e}, {:.17e}],\n", d_mom[0], d_mom[1], d_mom[2]));
        j.push_str(&format!("  \"d_energy\": {d_energy:.17e},\n"));
        j.push_str(&format!("  \"d_kinetic\": {d_ke:.17e},\n"));
        j.push_str(&format!("  \"d_internal\": {d_ie:.17e},\n"));
        j.push_str(&format!("  \"phi_integral\": {phi_int:.17e},\n"));
        j.push_str(&format!("  \"minus_dE_over_phi_integral\": {phi_ratio:.17e},\n"));
        j.push_str(&format!(
            "  \"q_step\": {{\"mass\": {}, \"mom_x\": {}, \"energy\": {}}},\n",
            q_mass.map(|v| format!("{v:.6}")).unwrap_or_else(|| "null".into()),
            q_mom.map(|v| format!("{v:.6}")).unwrap_or_else(|| "null".into()),
            q_energy.map(|v| format!("{v:.6}")).unwrap_or_else(|| "null".into()),
        ));
        j.push_str(&format!("  \"gated_momentum\": {gate_mom},\n"));
        j.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
        j.push_str(&format!("  \"stop_reason\": \"{stop_reason}\",\n"));
        j.push_str(&format!("  \"wall_seconds\": {secs:.3},\n"));
        j.push_str(&format!(
            "  \"fails\": [{}],\n",
            fails.iter().map(|f| format!("\"{f}\"")).collect::<Vec<_>>().join(", ")
        ));
        j.push_str("  \"series\": [\n");
        let rows: Vec<String> = samples
            .iter()
            .map(|s| {
                format!(
                    "    {{\"step\": {}, \"time\": {:.17e}, \"d_mass\": {:.17e}, \"d_mom_x\": {:.17e}, \"d_mom_y\": {:.17e}, \"d_energy\": {:.17e}, \"d_kinetic\": {:.17e}, \"phi\": {:.17e}}}",
                    s.step,
                    s.time,
                    (s.inv.mass - i0.mass) / i0.mass,
                    (s.inv.mom[0] - i0.mom[0]) / i0.mom[0].abs().max(mom_ref),
                    (s.inv.mom[1] - i0.mom[1]) / i0.mom[1].abs().max(mom_ref),
                    (s.inv.energy - i0.energy) / i0.energy,
                    (s.inv.kinetic - i0.kinetic) / i0.energy,
                    s.inv.phi,
                )
            })
            .collect();
        j.push_str(&rows.join(",\n"));
        j.push_str("\n  ]\n}\n");
        std::fs::write(path, j).expect("write json");
        println!("wrote {path}");
    }

    // Deliberately exits 0 even on FAIL: a recorded FAIL is this benchmark's
    // evidence, not a harness error. Same contract as bench_carbuncle, and the
    // reason its manifest entry carries `run_by_run_sh = false`.
}
