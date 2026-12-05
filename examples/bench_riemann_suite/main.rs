//! # `bench_riemann_suite` — the standard 1-D Riemann battery, gated
//!
//! VALIDATION (PASS/FAIL, exits non-zero on FAIL).
//!
//! The repository already gates **Sod** against an exact Riemann solution
//! (`crates/cfd_solver/tests/sod_exact_convergence.rs`). Sod is the *easy* member
//! of the family: a pressure ratio of 10, no strong shock, no near-vacuum state,
//! both data states at rest. A solver can pass Sod and still be wrong where it
//! matters for a plume or a re-entry shock layer. This benchmark extends that one
//! gate to the standard battery (Toro, *Riemann Solvers and Numerical Methods for
//! Fluid Dynamics*, 3rd ed., Springer 2009, Table 4.1 — <https://doi.org/10.1007/b79761>):
//!
//! | case | data | what it asks of the solver |
//! |---|---|---|
//! | `sod` (anchor) | (1, 0, 1) \| (0.125, 0, 0.1) | baseline; already gated elsewhere |
//! | `lax` | (0.445, 0.698, 3.528) \| (0.5, 0, 0.571) | moving upstream state, strong contact |
//! | `toro2_123` | (1, −2, 0.4) \| (1, 2, 0.4) | **positivity**: double rarefaction to ρ* = 2.19e-2 |
//! | `toro3` | (1, 0, 1000) \| (1, 0, 0.01) | **strong shock**: pressure ratio 10⁵ |
//! | `toro4` | (5.99924, 19.5975, 460.894) \| (5.99242, −6.19633, 46.0950) | **two shocks colliding** |
//!
//! `toro2_123` is the one that is really a positivity question. Its exact solution
//! is a symmetric double rarefaction whose star density is 2.19e-2 — 2 % of the
//! data density — and the exact solver proves analytically (Toro eq. 4.40) that
//! this datum does **not** generate vacuum, so there is no excuse for a negative
//! density. **Per the goal: a positivity failure or NaN is reported as a FAIL with
//! the state that produced it. No band is widened to accommodate one.**
//!
//! Gated quantity: the volume-weighted **L1 density error against the exact
//! solution** at the achieved final time, on N = 100/200/400/800, for three
//! shipped spatial paths — first-order HLLC, MUSCL+HLLC with minmod, and
//! MUSCL+HLLC with the monotonized-central limiter.
//!
//! Run (from the repository root):
//! ```text
//! cargo run --release --bin bench_riemann_suite              # gate
//! cargo run --release --bin bench_riemann_suite -- --calibrate  # print bands, do not gate
//! ```
//! `examples/bench_riemann_suite/sweep.py` wraps this and regenerates the plots.

mod exact_riemann;

use std::fmt;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use exact_riemann::{ExactRiemann, State};

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState,
};
use cfd_state::{CfdState, PrimVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig,
    Vec3,
};
use grass_app::prelude::*;

// ───────────────────────── fixed numerical settings ──────────────────────────

/// Physical γ for every case. All five problems are posed for a calorically
/// perfect gas with γ = 1.4 (Toro Table 4.1; Lax 1954).
const GAMMA: f64 = 1.4;

/// Non-dimensional gas constant. The data are non-dimensional, as published;
/// `R` affects only the (unused) temperature field, since `prim_to_cons` builds
/// the energy from `p` alone and the viscous terms are off.
const R_GAS: f64 = 1.0;

/// Tube is `x ∈ [0, 1]`, diaphragm at `x₀ = 0.5` — the published geometry for all
/// five cases.
const X0: f64 = 0.5;
const L_DOMAIN: f64 = 1.0;

/// Requested CFL. The solver's structured CFL sums the three axis contributions,
/// `λ = (|u|+a)/Δx + (|v|+a)/Δy + (|w|+a)/Δz`, so on the thin 1-D tube used here
/// the transverse terms inflate `λ` and the *effective* 1-D CFL is smaller than
/// this number. The tube's transverse extent is therefore set to `Δy = Δz = Δx`
/// at every resolution (see [`run_case`]), which makes that inflation factor
/// **resolution-independent** — the effective 1-D CFL is the same on N = 100 and
/// N = 800, so the measured convergence rate is a property of the scheme and not
/// of a drifting timestep.
const CFL: f64 = 0.5;

/// Grids. 1-D, so even the finest is seconds of work.
const RESOLUTIONS: [usize; 4] = [100, 200, 400, 800];

/// Safety cap on steps per run (never reached in practice; guards against a
/// `dt → 0` stall after a non-physical state).
const MAX_STEPS: usize = 2_000_000;

/// γ for the wrong-physics negative control (monatomic, i.e. argon not air).
const WRONG_GAMMA: f64 = 1.67;

/// Resolutions at which the negative control is run. It is *reported* on all
/// four and *gated* only from [`CONTROL_GATE_FROM`] (the finest grid) upward. On
/// coarser grids the discretization error of the *correct*-γ run is itself
/// comparable to the physical difference between the γ = 1.4 and γ = 1.67
/// solutions for the near-vacuum and strong-shock cases, so the band there cannot
/// be expected to separate them, and on two rows it does not: measured margins at
/// N = 400 are −0.1 % (`toro2_123`/`hllc1`) and +23.7 % (`toro3`/`hllc1`), versus
/// +14.2 % and +61.5 % at N = 800. All four are printed every run; see the README
/// weaknesses section.
const CONTROL_RESOLUTIONS: [usize; 4] = RESOLUTIONS;
const CONTROL_GATE_FROM: usize = 800;

// ──────────────────────────────── cases ──────────────────────────────────────

#[derive(Clone, Copy)]
struct Case {
    key: &'static str,
    title: &'static str,
    left: State,
    right: State,
    /// Comparison time. The run stops at the first step with `t ≥ t_final`, and
    /// the exact solution is evaluated at the *achieved* `t`, so the comparison
    /// is exact regardless of the ≤ 1-step overshoot.
    t_final: f64,
    reference: &'static str,
}

const CASES: &[Case] = &[
    Case {
        key: "sod",
        title: "Sod (anchor)",
        left: State::new(1.0, 0.0, 1.0),
        right: State::new(0.125, 0.0, 0.1),
        t_final: 0.2,
        reference: "Sod (1978) J. Comput. Phys. 27:1-31; Toro (2009) Table 4.1 test 1 datum, Table 4.3 solution",
    },
    Case {
        key: "lax",
        title: "Lax",
        left: State::new(0.445, 0.698, 3.528),
        right: State::new(0.5, 0.0, 0.571),
        t_final: 0.14,
        reference: "Lax (1954) Comm. Pure Appl. Math. 7:159-193 (posed there as (rho, m, E) = (0.445, 0.311, 8.928) | (0.5, 0, 1.4275)); the (rho, u, p) restatement used here is standard in the comparison literature, e.g. Liska & Wendroff (2003) SIAM J. Sci. Comput. 25(3):995-1017",
    },
    Case {
        key: "toro2_123",
        title: "Toro test 2 (123 problem, near vacuum)",
        left: State::new(1.0, -2.0, 0.4),
        right: State::new(1.0, 2.0, 0.4),
        t_final: 0.15,
        reference: "Toro (2009) Table 4.1 test 2 / Table 4.3; Einfeldt et al. (1991) J. Comput. Phys. 92:273-295 (positivity near low density)",
    },
    Case {
        key: "toro3",
        title: "Toro test 3 (strong shock, p ratio 1e5)",
        left: State::new(1.0, 0.0, 1000.0),
        right: State::new(1.0, 0.0, 0.01),
        t_final: 0.012,
        reference: "Toro (2009) Table 4.1 test 3 / Table 4.3; left half of the Woodward & Colella (1984) J. Comput. Phys. 54(1):115-173 interacting-blast-wave problem",
    },
    Case {
        key: "toro4",
        title: "Toro test 4 (two-shock collision)",
        left: State::new(5.99924, 19.5975, 460.894),
        right: State::new(5.99242, -6.19633, 46.0950),
        t_final: 0.035,
        reference: "Toro (2009) Table 4.1 test 4 / Table 4.3",
    },
];

// ──────────────────────────────── schemes ────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Scheme {
    /// 1st-order piecewise-constant Godunov with the HLLC flux.
    Hllc1,
    /// 2nd-order MUSCL reconstruction + HLLC, minmod limiter (the solver default).
    MusclMinmod,
    /// 2nd-order MUSCL + HLLC, monotonized-central limiter.
    MusclMc,
}

impl Scheme {
    const ALL: [Scheme; 3] = [Scheme::Hllc1, Scheme::MusclMinmod, Scheme::MusclMc];
    fn from_key(k: &str) -> Option<Scheme> {
        Scheme::ALL.into_iter().find(|s| s.key() == k)
    }
    fn key(self) -> &'static str {
        match self {
            Scheme::Hllc1 => "hllc1",
            Scheme::MusclMinmod => "muscl_minmod",
            Scheme::MusclMc => "muscl_mc",
        }
    }
    fn label(self) -> &'static str {
        match self {
            Scheme::Hllc1 => "HLLC 1st order",
            Scheme::MusclMinmod => "MUSCL+HLLC (minmod)",
            Scheme::MusclMc => "MUSCL+HLLC (MC)",
        }
    }
    fn is_muscl(self) -> bool {
        self != Scheme::Hllc1
    }
}

impl fmt::Display for Scheme {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.label())
    }
}

// ────────────────────────────── pass bands ───────────────────────────────────

/// A resolution-justified L1 band: `L1_ρ(N) ≤ constant / N^exponent`, plus a floor
/// on the observed convergence rate between the two finest grids.
///
/// **Where the exponent comes from (it is not fitted).** For a *monotone* scheme
/// applied to data containing a discontinuity, the sharp L1 convergence rate is
/// `h^{1/2}`: the error is dominated by the linearly-degenerate contact, which a
/// monotone scheme smears over `O(√N)` cells. This is Kuznetsov's `O(√h)` bound
/// for monotone difference schemes on BV data, and it is the same justification
/// already written into the in-repo Sod gate. **Every band here uses exponent
/// 0.5**, for all three spatial paths, and the measured rates (reported every
/// run) are 0.53–0.99 — above the bound everywhere, as they must be.
///
/// Note what this means for the gate's tightness. Because the measured rate
/// exceeds 0.5, `C_obs = L1·√N` *decreases* with N, so the band is tight on the
/// coarsest grid (where it is calibrated) and progressively looser on the finest.
/// Three further checks carry the fine grids, so the suite is not resting on a
/// slack band there:
///
/// * the **rate floor** (0.50, the theoretical minimum) plus strict monotonicity
///   of the error sequence — a scheme that stalls fails these even inside a loose
///   band;
/// * the **MUSCL-vs-first-order separation** check: the measured *first-order*
///   error must exceed the *MUSCL* band at every resolution (it does, by 13–29 %),
///   so a regression that silently dropped the reconstruction back to piecewise
///   constant would break the MUSCL bands at every N;
/// * the **wrong-γ negative control** (see [`WRONG_GAMMA`]).
///
/// The rate floor is 0.50 for all paths, not something higher for MUSCL. The
/// heuristic `p/(p+1) = 2/3` rate for a 2nd-order TVD scheme at a contact is
/// reached on Sod, Lax and the 123 problem but **not** on the two-shock collision
/// (`toro4`: 0.61 for minmod, 0.56 for MC at the finest pair), so a 2/3 floor
/// would be asserting something that is not true at these resolutions.
///
/// **Where the constant comes from.** Measured. The suite was run once with
/// `--calibrate`, which prints `C_obs = L1·√N` for every grid; the band constant
/// is `1.3 ×` the worst (largest) `C_obs` over the four grids, rounded up to two
/// significant figures — i.e. **at least 30 % headroom on every grid**, the same
/// procedure and the same headroom the in-repo Sod gate documents. Calibration
/// ran on 2026-12-05 on `mini-1` (Apple M6, macOS, Rust stable, release profile);
/// the raw table is in the README. The bands are **not** re-tuned when a run
/// fails: the two `muscl_mc` rows that fail do so on positivity, and their bands
/// were left where the minmod measurement put them.
#[derive(Clone, Copy)]
struct Band {
    exponent: f64,
    constant: f64,
    rate_floor: f64,
}

impl Band {
    fn tol(&self, n: usize) -> f64 {
        self.constant / (n as f64).powf(self.exponent)
    }
}

/// The calibrated bands. `None` ⇒ not calibrated: the run reports WITHHELD for
/// that combination rather than inventing a band.
///
/// Headroom (`constant / max C_obs`) is 1.30–1.35 on every entry. The two
/// `muscl_mc` entries marked *inherited* were not measurable — those runs go NaN
/// before reaching the comparison time — so they carry the minmod constant, on
/// the ground that a second-order reconstruction must not be *worse* in L1 than
/// the strictly more diffusive minmod limiter on the same data. Those rows FAIL on
/// positivity before any L1 is computed; the band is there so the row becomes a
/// real L1 gate the day the positivity defect is fixed.
fn band(case: &str, scheme: Scheme) -> Option<Band> {
    use Scheme::*;
    // exponent 0.5 everywhere (Kuznetsov); rate floor 0.50 everywhere.
    let b = |constant: f64| Some(Band { exponent: 0.5, constant, rate_floor: 0.50 });
    match (case, scheme) {
        // case          scheme          constant   max C_obs measured 2026-12-05
        ("sod", Hllc1) => b(0.23),        //           0.1751
        ("sod", MusclMinmod) => b(0.096), //           0.0734
        ("sod", MusclMc) => b(0.070),     //           0.0537
        ("lax", Hllc1) => b(0.68),        //           0.5212
        ("lax", MusclMinmod) => b(0.34),  //           0.2572
        ("lax", MusclMc) => b(0.24),      //           0.1828
        ("toro2_123", Hllc1) => b(0.54),  //           0.4118
        ("toro2_123", MusclMinmod) => b(0.34), //      0.2539
        ("toro2_123", MusclMc) => b(0.34),     //      inherited from minmod
        ("toro3", Hllc1) => b(3.8),       //           2.8697
        ("toro3", MusclMinmod) => b(2.3), //           1.7068
        ("toro3", MusclMc) => b(2.3),     //           inherited from minmod
        ("toro4", Hllc1) => b(14.0),      //          10.6940
        ("toro4", MusclMinmod) => b(7.6), //           5.7694
        ("toro4", MusclMc) => b(5.9),     //           4.4680
        _ => None,
    }
}

// ───────────────────────── the run and its diagnostics ───────────────────────

/// One interior cell after the run: `(x, ρ, u, p, volume)`.
#[derive(Clone, Copy)]
struct CellSample {
    x: f64,
    rho: f64,
    u: f64,
    p: f64,
    vol: f64,
}

/// A recorded positivity / NaN failure: the goal's deliverable when one happens.
#[derive(Clone)]
struct Violation {
    step: u64,
    /// RK3 substep index (0..3) at which the state was screened. With
    /// substep-level screening off (the gated runs) this is always 2.
    substep: usize,
    time: f64,
    dt: f64,
    cell_i: usize,
    x: f64,
    bad: State,
    /// Same cell one completed RK3 step earlier — the last state known good.
    prev: State,
    kind: &'static str,
}

impl fmt::Display for Violation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} at step {} substep {} (t = {:.6e}, dt = {:.3e}), cell i = {} (x = {:.6}): {} \
             — the same cell at the previous screening held {}",
            self.kind,
            self.step,
            self.substep,
            self.time,
            self.dt,
            self.cell_i,
            self.x,
            self.bad,
            self.prev
        )
    }
}

struct RunResult {
    t_achieved: f64,
    steps: u64,
    cells: Vec<CellSample>,
    min_rho: f64,
    min_p: f64,
    violation: Option<Violation>,
}

/// Knobs the positivity diagnostics vary; the gated runs always use
/// `RunOpts::default()`.
#[derive(Clone, Copy)]
struct RunOpts {
    cfl: f64,
    /// Screen for non-physical states after **every RK3 substep** instead of
    /// after every completed step. Used by the positivity diagnostics to pin the
    /// first inadmissible state as closely as the solver's public surface allows.
    substep_check: bool,
    /// Swap HLLC for Rusanov (local Lax–Friedrichs), keeping the reconstruction.
    /// Used only to attribute a positivity failure to the limiter rather than to
    /// the flux.
    rusanov: bool,
}

impl Default for RunOpts {
    fn default() -> Self {
        Self { cfl: CFL, substep_check: false, rusanov: false }
    }
}

/// Run one (case, scheme, N) and return the final interior profile plus the
/// positivity record.
fn run_case(case: &Case, scheme: Scheme, n: usize, gamma: f64) -> RunResult {
    run_case_with(case, scheme, n, gamma, RunOpts::default())
}

fn run_case_with(
    case: &Case,
    scheme: Scheme,
    n: usize,
    gamma: f64,
    opts: RunOpts,
) -> RunResult {
    let gas = IdealGas { gamma, r_gas: R_GAS };
    let prim = |s: State| PrimVar::new(s.rho, s.u, 0.0, 0.0, s.p, s.p / (s.rho * R_GAS));
    let left = gas.prim_to_cons(&prim(case.left));
    let right = gas.prim_to_cons(&prim(case.right));
    let ic = move |x: Vec3| if x[0] < X0 { left } else { right };

    // A thin 1-D tube. The transverse extent is one cell wide and *equal to Δx*,
    // so Δy = Δz = Δx at every N: see the CFL note on `CFL`.
    let dx = L_DOMAIN / n as f64;
    let mesh = UniformMeshConfig {
        nx: n,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [L_DOMAIN, dx, dx],
        y_edges: None,
        z_edges: None,
    };
    // Slip walls on the transverse faces (so the problem stays exactly 1-D: with
    // v = w = 0 the transverse fluxes are equal, opposite pressure terms),
    // zero-gradient (`SupersonicOutflow`, the registry default) on the x ends.
    // Every case's waves are verified to stay strictly inside the domain, so the
    // end cells hold the uniform data state and zero-gradient reproduces the
    // infinite-domain solution exactly there — including Toro 4, whose left data
    // state streams in at u = 19.6.
    let bcs = BoundaryRegistry::default().with_axis(1, SlipWall).with_axis(2, SlipWall);

    let config = SolverConfig {
        cfl: opts.cfl,
        fixed_dt: None,
        viscous: false,
        muscl: scheme.is_muscl(),
    };

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(ic))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs));
    match scheme {
        Scheme::Hllc1 => {
            if opts.rusanov {
                app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
            } else {
                app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
            }
        }
        Scheme::MusclMinmod | Scheme::MusclMc => {
            let limiter = if scheme == Scheme::MusclMinmod {
                SlopeLimiter::Minmod
            } else {
                SlopeLimiter::MonotonizedCentral
            };
            let plugin = if opts.rusanov {
                MusclPlugin::<UniformMesh>::rusanov()
            } else {
                MusclPlugin::<UniformMesh>::hllc()
            };
            app.add_plugins(plugin.with_limiter(limiter));
        }
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(config));
    // Override `IdealGasPlugin`'s air default with this case's gas (non-dimensional
    // R, and the wrong γ for the negative control). `add_resource` replaces by
    // type, so the flux and CFL paths read this every step.
    app.add_resource(gas);
    app.add_resource(EosResource(Arc::new(gas)));
    app.prepare();

    // Snapshot helper: the interior row only (N values, not N·25), so the
    // per-step positivity scan is negligible next to the flux sweep.
    let read_row = |app: &App| -> Vec<State> {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let [ni, _, _] = mesh.dims();
        (0..ni)
            .map(|i| {
                let c = mesh.idx(i, 0, 0);
                let u = state.u[c];
                let pv = gas.cons_to_prim(&u);
                State::new(pv.rho, pv.u, pv.p)
            })
            .collect()
    };
    let cell_x = |app: &App, i: usize| -> f64 {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        mesh.cell_centroid(mesh.idx(i, 0, 0))[0]
    };

    let mut prev_row = read_row(&app);
    let mut min_rho = prev_row.iter().map(|s| s.rho).fold(f64::INFINITY, f64::min);
    let mut min_p = prev_row.iter().map(|s| s.p).fold(f64::INFINITY, f64::min);
    let mut violation: Option<Violation> = None;

    let mut steps_taken = 0usize;
    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if !t.is_finite() {
            // dt went non-finite (e.g. √(negative pressure) in the CFL sound
            // speed). Already recorded below as a violation on the previous pass.
            break;
        }
        if t >= case.t_final || steps_taken >= MAX_STEPS || violation.is_some() {
            break;
        }
        for sub in 0..3 {
            app.run(); // one RK3 substep per call
            if !opts.substep_check && sub != 2 {
                continue;
            }
            let row = read_row(&app);
            let (t_now, dt_now, step_now) = {
                let ss = app.get_resource_ref::<SolverState>().unwrap();
                (ss.time, ss.dt, ss.step)
            };
            for (i, st) in row.iter().enumerate() {
                min_rho = min_rho.min(st.rho);
                min_p = min_p.min(st.p);
                let kind = if !st.rho.is_finite() || !st.u.is_finite() || !st.p.is_finite() {
                    Some("NaN/Inf in the conserved state")
                } else if st.rho <= 0.0 {
                    Some("non-positive density")
                } else if st.p <= 0.0 {
                    Some("non-positive pressure")
                } else {
                    None
                };
                if let Some(kind) = kind {
                    if violation.is_none() {
                        violation = Some(Violation {
                            step: step_now,
                            substep: sub,
                            time: t_now,
                            dt: dt_now,
                            cell_i: i,
                            x: cell_x(&app, i),
                            bad: *st,
                            prev: prev_row[i],
                            kind,
                        });
                    }
                }
            }
            prev_row = row;
            if violation.is_some() {
                break;
            }
        }
        steps_taken += 1;
    }

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let ss = app.get_resource_ref::<SolverState>().unwrap();
    let [ni, _, _] = mesh.dims();
    let mut cells = Vec::with_capacity(ni);
    for i in 0..ni {
        let c = mesh.idx(i, 0, 0);
        let pv = gas.cons_to_prim(&state.u[c]);
        cells.push(CellSample {
            x: mesh.cell_centroid(c)[0],
            rho: pv.rho,
            u: pv.u,
            p: pv.p,
            vol: mesh.cell_volume(c),
        });
    }
    RunResult {
        t_achieved: ss.time,
        steps: ss.step,
        cells,
        min_rho,
        min_p,
        violation,
    }
}

/// Volume-weighted L1 density error against the exact solution at time `t`.
///
/// The exact solution is **point-sampled at the cell centroid**, not cell-averaged
/// — the same convention as the in-repo Sod gate. At a discontinuity this adds an
/// `O(1)` error in at most one cell, i.e. `O(1/N)` in L1, which is below the
/// `O(N^{-1/2})` signal being measured on every contact-bearing case. It is *not*
/// below the signal for `toro2_123`, whose band exponent is 1.0; see the README's
/// weaknesses section.
fn l1_density_error(cells: &[CellSample], ex: &ExactRiemann, t: f64) -> f64 {
    let (mut num, mut vol) = (0.0, 0.0);
    for c in cells {
        let rho_ex = ex.sample((c.x - X0) / t).rho;
        num += (c.rho - rho_ex).abs() * c.vol;
        vol += c.vol;
    }
    num / vol
}

// ─────────────────────────────── reporting ───────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Verdict {
    Pass,
    Fail,
    Withheld,
}

impl Verdict {
    fn tag(self) -> &'static str {
        match self {
            Verdict::Pass => "PASS",
            Verdict::Fail => "FAIL",
            Verdict::Withheld => "WITHHELD",
        }
    }
}

struct Row {
    case: &'static str,
    scheme: Scheme,
    n: usize,
    t: f64,
    steps: u64,
    l1: f64,
    c_obs: Option<f64>,
    tol: Option<f64>,
    min_rho: f64,
    min_p: f64,
    verdict: Verdict,
    note: String,
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let calibrate = args.iter().any(|a| a == "--calibrate");
    // `--schemes=hllc1,muscl_minmod` restricts the run to a subset of the spatial
    // paths. This exists so `validation/run.sh` can gate the paths that currently
    // pass without the suite's recorded FAIL on `muscl_mc` masking a *new*
    // regression in CI. The default is all three paths, and the README and
    // `examples/VALIDATION.md` record the `muscl_mc` FAIL in full either way —
    // the flag narrows what CI blocks on, it does not narrow what is reported.
    let active: Vec<Scheme> = match args.iter().find_map(|a| a.strip_prefix("--schemes=")) {
        None => Scheme::ALL.to_vec(),
        Some(csv) => {
            let mut v = Vec::new();
            for k in csv.split(',').filter(|k| !k.is_empty()) {
                match Scheme::from_key(k) {
                    Some(s) => v.push(s),
                    None => {
                        eprintln!(
                            "unknown scheme `{k}`; expected one of: {}",
                            Scheme::ALL.iter().map(|s| s.key()).collect::<Vec<_>>().join(", ")
                        );
                        std::process::exit(64);
                    }
                }
            }
            if v.is_empty() {
                eprintln!("--schemes= needs at least one scheme");
                std::process::exit(64);
            }
            v
        }
    };
    let out_dir: PathBuf = args
        .iter()
        .find(|a| !a.starts_with("--"))
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("examples/bench_riemann_suite"));

    println!("=== bench_riemann_suite — exact-Riemann battery (Toro Ch. 4 + Lax) ===");
    println!(
        "mode: {}   gamma = {GAMMA}   CFL(requested) = {CFL}   grids = {RESOLUTIONS:?}",
        if calibrate { "CALIBRATE (bands not enforced)" } else { "GATE" }
    );
    println!(
        "spatial paths: {}{}",
        active.iter().map(|s| s.key()).collect::<Vec<_>>().join(", "),
        if active.len() == Scheme::ALL.len() {
            String::new()
        } else {
            format!(
                " (RESTRICTED from the full set [{}] by --schemes=)",
                Scheme::ALL.iter().map(|s| s.key()).collect::<Vec<_>>().join(", ")
            )
        }
    );

    // --- 0. Prove the exact solver port against Toro's published Table 4.3. ---
    println!("\n-- exact-solver provenance check vs Toro (2009) Table 4.3 --");
    match exact_riemann::provenance_check() {
        Ok(report) => print!("{report}"),
        Err(e) => {
            eprintln!("FAIL: exact Riemann solver port disagrees with Toro Table 4.3:\n{e}");
            eprintln!("\nOVERALL: FAIL (reference solution is not trustworthy; no gate reported)");
            std::process::exit(1);
        }
    }
    println!(
        "  -> jump relations satisfied to round-off, symmetries exact, and every\n              published star state reproduced to the precision Toro's table prints"
    );

    let mut rows: Vec<Row> = Vec::new();
    let mut violations: Vec<(String, Scheme, usize, Violation)> = Vec::new();
    let mut profiles: Vec<(String, Scheme, usize, f64, Vec<CellSample>, ExactRiemann)> = Vec::new();
    let mut fail = false;

    for case in CASES {
        let ex = match ExactRiemann::new(case.left, case.right, GAMMA) {
            Ok(e) => e,
            Err(e) => {
                eprintln!("FAIL: {} — exact solver refused the data: {e}", case.key);
                fail = true;
                continue;
            }
        };
        println!("\n============================================================");
        println!("case `{}` — {}", case.key, case.title);
        println!("  reference: {}", case.reference);
        println!("  data: L = {}   R = {}", case.left, case.right);
        println!(
            "  exact: p* = {:.6}, u* = {:+.6}, rho*L = {:.6}, rho*R = {:.6}  ({} Newton iters)",
            ex.p_star(),
            ex.u_star(),
            ex.rho_star_left(),
            ex.rho_star_right(),
            ex.newton_iters()
        );
        let rho_min_exact = {
            // Minimum density anywhere in the exact profile at t_final, sampled
            // finely — the positivity yardstick for this case.
            let (sl, sr) = (ex.leftmost_speed(), ex.rightmost_speed());
            (0..=20_000)
                .map(|k| sl + (sr - sl) * k as f64 / 20_000.0)
                .map(|s| ex.sample(s).rho)
                .fold(f64::INFINITY, f64::min)
        };
        let x_left = X0 + ex.leftmost_speed() * case.t_final;
        let x_right = X0 + ex.rightmost_speed() * case.t_final;
        println!(
            "  t_final = {:.4}: leftmost wave at x = {:.4}, rightmost at x = {:.4}; \
             min exact rho in the fan = {:.6e}",
            case.t_final, x_left, x_right, rho_min_exact
        );
        if !(x_left > 0.02 && x_right < 0.98) {
            eprintln!(
                "  FAIL: waves leave the domain interior at t_final \
                 (x_left = {x_left:.4}, x_right = {x_right:.4}); the infinite-domain \
                 exact solution is not the right reference here"
            );
            fail = true;
            continue;
        }

        for &scheme in &active {
            let b = band(case.key, scheme);
            let mut errs: Vec<f64> = Vec::new();
            println!("\n  [{}]  {}", scheme.key(), scheme.label());
            for &n in &RESOLUTIONS {
                let res = run_case(case, scheme, n, GAMMA);
                let l1 = if res.violation.is_some() || !res.t_achieved.is_finite() {
                    f64::NAN
                } else {
                    l1_density_error(&res.cells, &ex, res.t_achieved)
                };
                errs.push(l1);
                let c_obs = b.map(|b| l1 * (n as f64).powf(b.exponent));
                let tol = b.map(|b| b.tol(n));

                let (verdict, note) = if let Some(v) = &res.violation {
                    fail = true;
                    violations.push((case.key.to_string(), scheme, n, v.clone()));
                    (Verdict::Fail, format!("POSITIVITY/NaN: {v}"))
                } else if let (Some(tol), false) = (tol, calibrate) {
                    if l1 < tol {
                        (Verdict::Pass, String::new())
                    } else {
                        fail = true;
                        (
                            Verdict::Fail,
                            format!("L1 {l1:.6e} exceeds resolution band {tol:.6e}"),
                        )
                    }
                } else if b.is_none() {
                    (Verdict::Withheld, "no calibrated band for this combination".into())
                } else {
                    (Verdict::Withheld, "calibration run; band not enforced".into())
                };

                println!(
                    "    N={n:4}  t={:.6e} ({:5} steps)  L1_rho={:.6e}  {}{}  min_rho={:.4e}  min_p={:.4e}  {}{}",
                    res.t_achieved,
                    res.steps,
                    l1,
                    tol.map(|t| format!("band={t:.6e} ")).unwrap_or_default(),
                    c_obs.map(|c| format!("C_obs={c:.4}")).unwrap_or_default(),
                    res.min_rho,
                    res.min_p,
                    verdict.tag(),
                    if note.is_empty() { String::new() } else { format!("  <- {note}") },
                );
                if n == *RESOLUTIONS.last().unwrap() && res.violation.is_none() {
                    profiles.push((
                        case.key.to_string(),
                        scheme,
                        n,
                        res.t_achieved,
                        res.cells.clone(),
                        ex,
                    ));
                }
                rows.push(Row {
                    case: case.key,
                    scheme,
                    n,
                    t: res.t_achieved,
                    steps: res.steps,
                    l1,
                    c_obs,
                    tol,
                    min_rho: res.min_rho,
                    min_p: res.min_p,
                    verdict,
                    note,
                });
            }

            // Observed rate between the two finest grids, and the monotonicity of
            // the whole sequence. Both are scheme-quality checks the band alone
            // cannot make: a band with a generous constant passes a stalled run.
            if errs.iter().all(|e| e.is_finite()) {
                let k = errs.len();
                let rate = (errs[k - 2] / errs[k - 1]).log2();
                let rates: Vec<String> = (1..k)
                    .map(|i| format!("{:.3}", (errs[i - 1] / errs[i]).log2()))
                    .collect();
                let mono = errs.windows(2).all(|w| w[1] < w[0]);
                let floor = b.map(|b| b.rate_floor);
                let ok = mono && floor.map(|f| rate >= f).unwrap_or(true);
                if !ok && !calibrate && b.is_some() {
                    fail = true;
                }
                println!(
                    "    rates (pairwise) = [{}]   finest-pair = {rate:.3}   {}   monotone = {mono}   {}",
                    rates.join(", "),
                    floor.map(|f| format!("floor = {f:.2}")).unwrap_or_else(|| "floor = n/a".into()),
                    if calibrate || b.is_none() {
                        "WITHHELD"
                    } else if ok {
                        "PASS"
                    } else {
                        "FAIL"
                    }
                );
            } else {
                println!("    rates: n/a (a run failed positivity)");
            }
        }
    }

    // --- Negative control: the wrong gas must fail every band it is checked on.
    // A band is only meaningful if something physically wrong fails it. γ = 1.67
    // (monatomic) still conserves mass to round-off and still produces a valid
    // Euler solution; it just puts the shocks and contact in the wrong place, and
    // that error does not shrink under refinement.
    println!("\n============================================================");
    println!("negative control: solver run with gamma = {WRONG_GAMMA} (monatomic), scored against");
    println!(
        "the gamma = 1.4 exact solution. GATED to fail the band for N >= {CONTROL_GATE_FROM}; \n\
         reported but not gated below that (see the band doc comment)."
    );
    let mut control_rows: Vec<(String, Scheme, usize, f64, f64, bool)> = Vec::new();
    for case in CASES {
        let ex = match ExactRiemann::new(case.left, case.right, GAMMA) {
            Ok(e) => e,
            Err(_) => continue,
        };
        for &scheme in &active {
            let Some(b) = band(case.key, scheme) else { continue };
            for &n in &CONTROL_RESOLUTIONS {
                let res = run_case(case, scheme, n, WRONG_GAMMA);
                let l1 = if res.violation.is_some() || !res.t_achieved.is_finite() {
                    f64::INFINITY // a blow-up is also "fails the band"
                } else {
                    l1_density_error(&res.cells, &ex, res.t_achieved)
                };
                let tol = b.tol(n);
                let fails_band = !(l1 < tol);
                let gated = n >= CONTROL_GATE_FROM;
                if !fails_band && gated && !calibrate {
                    fail = true;
                }
                println!(
                    "  {:10} {:13} N={n:4}  wrong-gamma L1 = {:.6e}  band = {:.6e}  \
                     margin = {:+6.1}%  {} {}",
                    case.key,
                    scheme.key(),
                    l1,
                    tol,
                    100.0 * (l1 / tol - 1.0),
                    if fails_band { "control FAILS band (good)" } else { "CONTROL PASSED BAND" },
                    if gated { "[gated]" } else { "[reported only]" }
                );
                control_rows.push((case.key.to_string(), scheme, n, l1, tol, fails_band));
            }
        }
    }

    // --- Positivity findings, collected. ---
    println!("\n============================================================");
    if violations.is_empty() {
        println!("positivity: no non-positive density/pressure and no NaN in any run");
        println!("  (every case, every scheme, every resolution, every completed step)");
    } else {
        println!("POSITIVITY FINDINGS — {} run(s) produced a non-physical state:", violations.len());
        for (case, scheme, n, v) in &violations {
            println!("  * case `{case}`, {} , N={n}: {v}", scheme.key());
        }
        println!(
            "\n  These are reported as FAILs with the offending state, per the benchmark's\n  \
             design rule: a positivity failure is the finding. No band was widened."
        );
    }

    // --- MUSCL must actually be second order: the measured FIRST-ORDER error must
    // exceed the MUSCL band at every resolution. This is the check that catches a
    // regression silently dropping the reconstruction back to piecewise-constant
    // (a mis-wired slope, a limiter that clips everywhere) — such a regression
    // would keep conserving mass, keep a plausible convergence rate, and still
    // break these bands at every N.
    println!("\n============================================================");
    println!("MUSCL-vs-first-order separation: the measured 1st-order L1 must exceed the");
    println!("MUSCL band at every resolution (else the MUSCL band is not a 2nd-order gate).");
    for case in CASES {
        for scheme in active.iter().copied().filter(|s| s.is_muscl()) {
            let Some(b) = band(case.key, scheme) else { continue };
            for &n in &RESOLUTIONS {
                let Some(first) = rows
                    .iter()
                    .find(|r| r.case == case.key && r.scheme == Scheme::Hllc1 && r.n == n)
                    .map(|r| r.l1)
                else {
                    continue;
                };
                if !first.is_finite() {
                    continue;
                }
                let tol = b.tol(n);
                let ok = first > tol;
                if !ok && !calibrate {
                    fail = true;
                }
                println!(
                    "  {:10} {:13} N={n:4}  1st-order L1 = {first:.6e}  vs MUSCL band {tol:.6e}  \
                     margin = {:+5.1}%  {}",
                    case.key,
                    scheme.key(),
                    100.0 * (first / tol - 1.0),
                    if ok { "PASS" } else { "FAIL" }
                );
            }
        }
    }

    // --- Diagnostics for every positivity failure: is it the timestep, the
    // limiter, or the flux? Not a gate — these runs are characterising a FAIL
    // that has already been recorded, so the suite can say *what* broke rather
    // than just that something did.
    if !violations.is_empty() {
        println!("\n============================================================");
        println!("positivity failure diagnostics (not gated; characterising the FAILs above)");
        let mut seen: Vec<(String, Scheme)> = Vec::new();
        for (case_key, scheme, _n, _v) in &violations {
            if seen.contains(&(case_key.clone(), *scheme)) {
                continue;
            }
            seen.push((case_key.clone(), *scheme));
            let Some(case) = CASES.iter().find(|c| c.key == *case_key) else { continue };
            let n = 200usize;
            println!("  case `{case_key}`, {}, N={n}:", scheme.key());
            let probes: [(&str, RunOpts); 6] = [
                ("CFL = 0.5    , HLLC   (as gated)", RunOpts::default()),
                (
                    "CFL = 0.5    , HLLC   (per substep)",
                    RunOpts { substep_check: true, ..Default::default() },
                ),
                (
                    "CFL = 0.125  , HLLC   (1/4, per substep)",
                    RunOpts { cfl: CFL / 4.0, substep_check: true, ..Default::default() },
                ),
                (
                    "CFL = 0.03125, HLLC   (1/16, per substep)",
                    RunOpts { cfl: CFL / 16.0, substep_check: true, ..Default::default() },
                ),
                (
                    "CFL = 0.0078 , HLLC   (1/64, per substep)",
                    RunOpts { cfl: CFL / 64.0, substep_check: true, ..Default::default() },
                ),
                (
                    "CFL = 0.5    , Rusanov (per substep)",
                    RunOpts { cfl: CFL, substep_check: true, rusanov: true },
                ),
            ];
            for (label, opts) in probes {
                let r = run_case_with(case, *scheme, n, GAMMA, opts);
                match &r.violation {
                    None => println!(
                        "      {label:40} survived to t = {:.4e} ({} steps), \
                         min_rho = {:.3e}, min_p = {:.3e}",
                        r.t_achieved, r.steps, r.min_rho, r.min_p
                    ),
                    Some(v) => println!(
                        "      {label:40} FAILED: {} at step {} substep {}, t = {:.3e}, \
                         x = {:.4}; prior state at that cell {}",
                        v.kind, v.step, v.substep, v.time, v.x, v.prev
                    ),
                }
            }
        }
        println!(
            "  Reading: a failure that persists as CFL -> 0 is not a timestep problem; a\n  \
             failure that persists with Rusanov is not a property of the HLLC flux."
        );
    }

    // --- CSV + profile output for sweep.py. ---
    // A restricted (`--schemes=`) run writes under `data/restricted/` so a CI
    // invocation can never silently overwrite the committed, full-suite evidence
    // in `data/` with a partial result.
    let data_dir = if active.len() == Scheme::ALL.len() {
        out_dir.join("data")
    } else {
        out_dir.join("data").join("restricted")
    };
    if let Err(e) = write_outputs(&data_dir, &rows, &control_rows, &profiles, &violations) {
        eprintln!("warning: could not write outputs under {}: {e}", data_dir.display());
    } else {
        println!("\nwrote results under {}", data_dir.display());
    }

    // --- Verdict. ---
    let n_pass = rows.iter().filter(|r| r.verdict == Verdict::Pass).count();
    let n_fail = rows.iter().filter(|r| r.verdict == Verdict::Fail).count();
    let n_withheld = rows.iter().filter(|r| r.verdict == Verdict::Withheld).count();
    println!("\n============================================================");
    println!("summary: {n_pass} PASS, {n_fail} FAIL, {n_withheld} WITHHELD over {} rows", rows.len());
    if calibrate {
        println!("OVERALL: CALIBRATION RUN (no gate asserted)");
        return;
    }
    if fail {
        println!("OVERALL: FAIL");
        std::process::exit(1);
    }
    println!("OVERALL: PASS");
}

#[allow(clippy::type_complexity)]
fn write_outputs(
    data: &Path,
    rows: &[Row],
    control: &[(String, Scheme, usize, f64, f64, bool)],
    profiles: &[(String, Scheme, usize, f64, Vec<CellSample>, ExactRiemann)],
    violations: &[(String, Scheme, usize, Violation)],
) -> std::io::Result<()> {
    let prof_dir = data.join("profiles");
    fs::create_dir_all(&prof_dir)?;

    let mut f = fs::File::create(data.join("riemann_suite_summary.csv"))?;
    writeln!(
        f,
        "case,scheme,n,t_achieved,steps,l1_rho,band,c_obs,min_rho,min_p,verdict,note"
    )?;
    for r in rows {
        writeln!(
            f,
            "{},{},{},{:.9e},{},{:.9e},{},{},{:.9e},{:.9e},{},\"{}\"",
            r.case,
            r.scheme.key(),
            r.n,
            r.t,
            r.steps,
            r.l1,
            r.tol.map(|t| format!("{t:.9e}")).unwrap_or_default(),
            r.c_obs.map(|c| format!("{c:.6}")).unwrap_or_default(),
            r.min_rho,
            r.min_p,
            r.verdict.tag(),
            r.note.replace('"', "'")
        )?;
    }

    let mut f = fs::File::create(data.join("negative_control.csv"))?;
    writeln!(f, "case,scheme,n,wrong_gamma_l1_rho,band,control_fails_band")?;
    for (case, scheme, n, l1, tol, fails) in control {
        writeln!(f, "{case},{},{n},{l1:.9e},{tol:.9e},{fails}", scheme.key())?;
    }

    let mut f = fs::File::create(data.join("positivity_findings.csv"))?;
    writeln!(f, "case,scheme,n,kind,step,substep,time,dt,cell_i,x,rho,u,p,prev_rho,prev_u,prev_p")?;
    for (case, scheme, n, v) in violations {
        writeln!(
            f,
            "{case},{},{n},{},{},{},{:.9e},{:.9e},{},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e}",
            scheme.key(),
            v.kind,
            v.step,
            v.substep,
            v.time,
            v.dt,
            v.cell_i,
            v.x,
            v.bad.rho,
            v.bad.u,
            v.bad.p,
            v.prev.rho,
            v.prev.u,
            v.prev.p
        )?;
    }

    for (case, scheme, n, t, cells, ex) in profiles {
        let mut f = fs::File::create(prof_dir.join(format!("{case}_{}_n{n}.csv", scheme.key())))?;
        writeln!(f, "# t = {t:.9e}")?;
        writeln!(f, "x,rho_num,u_num,p_num,rho_exact,u_exact,p_exact")?;
        for c in cells {
            let e = ex.sample((c.x - X0) / t);
            writeln!(
                f,
                "{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e}",
                c.x, c.rho, c.u, c.p, e.rho, e.u, e.p
            )?;
        }
    }
    Ok(())
}
