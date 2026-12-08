//! The **cheap gate** of `bench_cfl_diffusive_limit`: the diffusive time-step
//! limit must scale as `1/Pr`, must reduce to the momentum-only limit when
//! conduction is switched off, and must be the number *both* production CFL
//! systems actually use.
//!
//! This file is a module, included by `#[path]` from **both** binaries of this
//! example, so there is exactly one definition of each gate and one copy of
//! each band:
//!
//! * `gate.rs` -> `bench_cfl_diffusive_gate`. Runs only these four gates. No
//!   MPI, no p4est, no time integration, no sweep — four scheduler passes over
//!   a few thousand cells plus some arithmetic, well under a second, so it can
//!   be a `smoke` gate on every CI push.
//! * `main.rs` -> `bench_cfl_diffusive_limit`. Runs these gates and then the
//!   max-stable-CFL bisection that measures the consequence.
//!
//! # What is being gated, and why
//!
//! Before 2026-12-05 the diffusive term of the time step was `2 nu sum_i 1/h_i^2`
//! with `nu = mu/rho` — the *kinematic viscosity* and nothing else. But
//! `field_efvm_solver::assemble_viscous` has carried the **Fourier conduction** flux
//! `-div(k grad T)`, `k = cp mu / Pr`, and the full Newtonian stress, since the
//! viscous operator was rewritten. Both of those diffuse faster than `nu`:
//!
//! ```text
//!     normal-component momentum :  (4/3) nu                     = 1.333 nu
//!     conserved total energy    :  k/(rho cv) = gamma nu / Pr    = 1.944 nu   (air)
//! ```
//!
//! so the estimate was too small by 1.944x at air's `Pr = 0.72` and by
//! `gamma/Pr` — 28x at `Pr = 0.05` — in general. Too small in `lambda` means too
//! *large* in `dt = cfl / lambda`: the error was in the unsafe direction, and the
//! default `cfl = 0.4` is what kept it off every gate. See
//! `field_efvm_solver::diffusive_lambda` for the derivation and its primary-source
//! equation numbers; they are not repeated here.
//!
//! The four gates:
//!
//! * **G1 `pr_scaling`** — at fixed grid and fixed state, `lambda_diff * Pr` is
//!   the same number at `Pr = 0.72, 0.2, 0.05`; equivalently
//!   `dt_diffusive ∝ Pr`. Band: relative spread `<= 1e-14`. This is the gate
//!   that fails if anyone drops the `1/Pr`.
//! * **G2 `conduction_off`** — with conduction switched off (`Pr = +inf`),
//!   `lambda_diff` is exactly `4/3` times the pre-2026-12-05 closed form
//!   `2 nu sum_i 1/h_i^2`, and exactly *equal* to it once the dilatational `4/3`
//!   is divided out. Band: `1e-15` relative, i.e. round-off. This is the gate
//!   that pins what the formula reduces to, and it is why the `4/3` cannot be
//!   mistaken for part of the conduction term.
//! * **G3 `both_paths`** — `cfl_system` (structured, per-axis spacing) and
//!   `cfl_generic_system` (`FvMesh`, face geometry `h_i = V/S_i`) both return
//!   `cfl / (lambda_inv + lambda_diff)` on the same `UniformMesh` and the same
//!   state, at all three `Pr`, agreeing with each other and with the
//!   hand-assembled value. Band: `1e-13` relative. This is the gate that proves
//!   the fix is on *both* paths and not just the structured one.
//! * **G4 `unsafe_direction`** — at `Pr = 0.72` the new `lambda_diff` is larger
//!   than the legacy one by exactly `max(4/3, gamma/Pr) = 1.9444...`, and the new
//!   `dt` is correspondingly *smaller*. Band: `1e-13` relative on the factor.
//!   This gates the sign: a "fix" that moved `dt` the other way would pass G1-G3.
//!
//! # Where this gate is weak
//!
//! It is an algebra-and-wiring gate, not a stability gate. It proves the three
//! CFL call sites evaluate one formula and that the formula has the `Pr`
//! dependence derived in `field_efvm_solver::diffusive_lambda`; it does **not** prove
//! the resulting `dt` is stable. That claim needs a measurement, and the
//! measurement is the bisection in `main.rs` — which is reported as a number,
//! not as a band, because the repo has no independent reference for the maximum
//! stable CFL of this particular discretisation.

use field_efvm_eos::{Eos, IdealGas, Prandtl, Viscosity};
use field_efvm_solver::{
    cfl_generic_system, cfl_system, diffusive_lambda, inviscid_lambda, max_diffusivity,
    CfdStatePlugin, IdealGasPlugin, SolverConfig, SolverState,
};
use field_efvm_state::{ConsVar, PrimVar};
use field_core::{
    FieldDefaultPlugins, FvMesh, MeshScheduleSet, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

// ─── Bands and guards, declared here and nowhere else ───────────────────────

/// G1 band: relative spread of `lambda_diff * Pr` across the `Pr` ladder.
pub const PR_SCALING_TOL: f64 = 1.0e-14;
/// G2 band: relative error of the conduction-off reduction.
pub const CONDUCTION_OFF_TOL: f64 = 1.0e-15;
/// G3 band: relative `dt` difference, structured vs generic vs hand-assembled.
pub const BOTH_PATHS_TOL: f64 = 1.0e-13;
/// G4 band: relative error of the measured legacy->new `lambda_diff` factor.
pub const FACTOR_TOL: f64 = 1.0e-13;

/// The Prandtl ladder the goal specifies.
pub const PR_LADDER: [f64; 3] = [0.72, 0.2, 0.05];

/// Hard wall-clock cap for the whole gate. Four scheduler passes over 2431
/// interior cells measure in milliseconds; 30 s is three orders of magnitude of
/// headroom, so hitting it means something is wrong, not slow.
pub const GATE_SECS_CAP: f64 = 30.0;

/// Configured CFL the probe runs at. Any value works — every gate here is a
/// ratio of two quantities computed from the same `cfl` — and 0.4 is the
/// solver's default, which is also the value whose margin is at issue.
pub const PROBE_CFL: f64 = 0.4;

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
/// Constant dynamic viscosity for the probe [Pa s]. Unphysically large on
/// purpose, and not a claim about any gas: on a 13x11x7 probe mesh the acoustic
/// term is ~1.6e4 s^-1, so a physical air `mu` would leave the diffusive term
/// four orders of magnitude down and G3's `dt` comparison would be a comparison
/// of two acoustic limits with the term under test invisible in it. At
/// `mu = 20 Pa s` the diffusive term is the binding one and a `dt` that ignored
/// it would be wrong by tens of percent, not by 1e-3.
const PROBE_MU: f64 = 20.0;

fn gas() -> IdealGas {
    IdealGas { gamma: GAMMA, r_gas: R_GAS }
}

// ─── The probe ──────────────────────────────────────────────────────────────

/// Probe mesh: non-dyadic extents and cell counts, anisotropic cells, so every
/// term of the directional sum differs and `V/S_i` genuinely rounds on the
/// generic path (the same reason `bench_cfl_consistency` uses non-dyadic
/// geometry — dyadic extents make `V/S_i` bitwise exact and the agreement test
/// vacuous).
pub const PROBE_N: [usize; 3] = [13, 11, 7];
pub const PROBE_HI: Vec3 = [0.7, 7.7 / 13.0, 2.3];

fn mesh_config() -> UniformMeshConfig {
    UniformMeshConfig {
        nx: PROBE_N[0],
        ny: PROBE_N[1],
        nz: PROBE_N[2],
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: PROBE_HI,
        x_edges: None,
        y_edges: None,
        z_edges: None,
    }
}

/// A probe field with all three velocity components non-zero and unequal, and a
/// density/temperature variation, so the maximising cell is interior and both
/// `rho` (through `nu = mu/rho`) and `T` matter.
fn probe_state(x: Vec3) -> ConsVar {
    let eos = gas();
    let s = |i: usize| x[i] / PROBE_HI[i];
    let tau = std::f64::consts::TAU;
    let rho = 1.0 + 0.30 * (tau * s(0)).sin() * (tau * s(1)).cos();
    let u = 70.0 + 25.0 * (tau * s(0)).cos();
    let v = -40.0 + 20.0 * (tau * s(1)).sin();
    let w = 25.0 + 10.0 * (tau * s(2)).cos();
    let t = 300.0 * (1.0 + 0.20 * (tau * s(2)).sin() * (tau * s(0)).cos());
    let p = rho * eos.r_gas * t;
    eos.prim_to_cons(&PrimVar::new(rho, u, v, w, p, t))
}

/// The **pre-2026-12-05** diffusive term, written out in full so the gate's
/// "before" is a literal and not a memory of one:
/// `2 (mu/rho) sum_i 1/h_i^2`, with no dilatational factor and no conduction.
fn legacy_diffusive_lambda(mu: f64, rho: f64, h: [f64; 3]) -> f64 {
    let nu = mu / rho;
    2.0 * nu * (1.0 / (h[0] * h[0]) + 1.0 / (h[1] * h[1]) + 1.0 / (h[2] * h[2]))
}

/// `max_cells lambda`, assembled here by hand exactly the way `cfl_system` does
/// (same term list, same order, same `h_i`), with a selectable diffusive term.
///
/// `legacy = true` substitutes [`legacy_diffusive_lambda`]; that arm is what
/// makes the before/after comparison a comparison and not an assertion.
pub fn lambda_max_structured(pr: Prandtl, legacy: bool) -> f64 {
    let cfg = mesh_config();
    let mesh = UniformMesh::from_config(&cfg);
    let eos = gas();
    let [ni, nj, nk] = mesh.dims();
    let visc = Viscosity::Constant(PROBE_MU);
    let mut worst = 0.0f64;
    for i in 0..ni {
        let dx = mesh.spacing(0, i);
        for j in 0..nj {
            let dy = mesh.spacing(1, j);
            for k in 0..nk {
                let dz = mesh.spacing(2, k);
                let c = mesh.idx(i, j, k);
                let u = probe_state(mesh.cell_centroid(c));
                let h = [dx, dy, dz];
                let mut lambda = inviscid_lambda(u.velocity(), eos.sound_speed(&u), h);
                let mu = visc.mu(eos.cons_to_prim(&u).t);
                lambda += if legacy {
                    legacy_diffusive_lambda(mu, u.rho, h)
                } else {
                    diffusive_lambda(mu, u.rho, GAMMA, pr, h)
                };
                worst = worst.max(lambda);
            }
        }
    }
    worst
}

/// Build a `UniformMesh` app carrying nothing but one CFL system, run one
/// scheduler pass, and read the resulting `dt`. `generic = true` selects
/// `cfl_generic_system`.
fn production_dt(pr: Prandtl, generic: bool) -> f64 {
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_config() })
        .add_plugins(CfdStatePlugin::new(probe_state))
        .add_plugins(IdealGasPlugin);
    // Replace the air gas/transport the plugin registered with the probe's.
    app.add_resource(gas());
    app.add_resource(field_efvm_eos::EosResource(std::sync::Arc::new(gas())));
    app.add_resource(Viscosity::Constant(PROBE_MU));
    app.add_resource(pr);
    app.add_resource(SolverState::default());
    app.add_resource(SolverConfig { cfl: PROBE_CFL, fixed_dt: None, viscous: true });
    if generic {
        app.add_update_system(cfl_generic_system::<UniformMesh>, MeshScheduleSet::Setup);
    } else {
        app.add_update_system(cfl_system::<UniformMesh>, MeshScheduleSet::Setup);
    }
    app.prepare();
    app.run();
    let dt = app.get_resource_ref::<SolverState>().unwrap().dt;
    dt
}

// ─── Results ────────────────────────────────────────────────────────────────

pub struct PrRow {
    pub pr: f64,
    /// `lambda_diff` of the maximising cell's transport state, new formula.
    pub lambda_diff: f64,
    /// `lambda_diff * Pr` — the invariant G1 checks.
    pub lambda_diff_times_pr: f64,
    pub dt_structured: f64,
    pub dt_generic: f64,
    pub dt_hand: f64,
    /// Worst relative difference among the three `dt`s above.
    pub dt_rel_spread: f64,
}

pub struct Gate {
    pub rows: Vec<PrRow>,
    // G1
    pub pr_scaling_spread: f64,
    // G2
    pub conduction_off_rel: f64,
    pub conduction_off_factor: f64,
    // G3
    pub both_paths_worst: f64,
    // G4
    pub factor_measured: f64,
    pub factor_expected: f64,
    pub factor_rel: f64,
    pub dt_legacy_pr072: f64,
    pub dt_new_pr072: f64,
    pub wall_secs: f64,
    pub complete: bool,
    pub pass: bool,
}

impl Gate {
    /// 0 = PASS, 1 = FAIL (ran, outside a band), 3 = INCOMPLETE (cap hit).
    pub fn exit_code(&self) -> i32 {
        if !self.complete {
            3
        } else if self.pass {
            0
        } else {
            1
        }
    }
    pub fn verdict(&self) -> &'static str {
        match self.exit_code() {
            0 => "PASS",
            1 => "FAIL",
            _ => "INCOMPLETE",
        }
    }
}

/// Run all four gates. Writes `out` (JSON) when given.
pub fn run(out: Option<&Path>) -> Gate {
    let t0 = Instant::now();

    // The single reference cell for the algebraic gates: a fixed `(mu, rho, h)`
    // read off the probe mesh, so G1/G2/G4 are pure functions of `Pr` with every
    // other input held bit-identical.
    let cfg = mesh_config();
    let mesh = UniformMesh::from_config(&cfg);
    let h_ref = [mesh.spacing(0, 0), mesh.spacing(1, 0), mesh.spacing(2, 0)];
    let rho_ref = 1.0;
    let mu_ref = PROBE_MU;

    // ── G1 + G3: the Pr ladder ──
    let mut rows = Vec::new();
    for pr in PR_LADDER {
        let p = Prandtl(pr);
        let lam = diffusive_lambda(mu_ref, rho_ref, GAMMA, p, h_ref);
        let dt_s = production_dt(p, false);
        let dt_g = production_dt(p, true);
        let dt_h = PROBE_CFL / lambda_max_structured(p, false);
        let spread = {
            let v = [dt_s, dt_g, dt_h];
            let mut w = 0.0f64;
            for a in v {
                for b in v {
                    w = w.max(((a - b) / b).abs());
                }
            }
            w
        };
        rows.push(PrRow {
            pr,
            lambda_diff: lam,
            lambda_diff_times_pr: lam * pr,
            dt_structured: dt_s,
            dt_generic: dt_g,
            dt_hand: dt_h,
            dt_rel_spread: spread,
        });
    }
    let inv: Vec<f64> = rows.iter().map(|r| r.lambda_diff_times_pr).collect();
    let mean = inv.iter().sum::<f64>() / inv.len() as f64;
    let pr_scaling_spread = inv.iter().map(|x| ((x - mean) / mean).abs()).fold(0.0, f64::max);
    let both_paths_worst = rows.iter().map(|r| r.dt_rel_spread).fold(0.0, f64::max);

    // ── G2: conduction off ──
    let lam_off = diffusive_lambda(mu_ref, rho_ref, GAMMA, Prandtl(f64::INFINITY), h_ref);
    let lam_legacy = legacy_diffusive_lambda(mu_ref, rho_ref, h_ref);
    let conduction_off_factor = lam_off / lam_legacy;
    // Two statements in one number: the factor is 4/3, and dividing the
    // dilatational 4/3 back out recovers the legacy closed form exactly.
    let conduction_off_rel = (((lam_off * 3.0 / 4.0) - lam_legacy) / lam_legacy)
        .abs()
        .max(((conduction_off_factor - 4.0 / 3.0) / (4.0 / 3.0)).abs());

    // ── G4: the sign and size of the change at air's Pr ──
    let pr_air = Prandtl(PR_LADDER[0]);
    let lam_new = diffusive_lambda(mu_ref, rho_ref, GAMMA, pr_air, h_ref);
    let factor_measured = lam_new / lam_legacy;
    let factor_expected = (4.0f64 / 3.0).max(GAMMA / PR_LADDER[0]);
    let factor_rel = ((factor_measured - factor_expected) / factor_expected).abs();
    let dt_legacy_pr072 = PROBE_CFL / lambda_max_structured(pr_air, true);
    let dt_new_pr072 = PROBE_CFL / lambda_max_structured(pr_air, false);

    let wall_secs = t0.elapsed().as_secs_f64();
    let complete = wall_secs <= GATE_SECS_CAP;
    let pass = complete
        && pr_scaling_spread <= PR_SCALING_TOL
        && conduction_off_rel <= CONDUCTION_OFF_TOL
        && both_paths_worst <= BOTH_PATHS_TOL
        && factor_rel <= FACTOR_TOL
        // The sign: the new dt must be strictly smaller. Not a tolerance — a
        // direction. `max_diffusivity` is what makes it so.
        && dt_new_pr072 < dt_legacy_pr072
        && max_diffusivity(mu_ref, rho_ref, GAMMA, pr_air) > mu_ref / rho_ref;

    let gate = Gate {
        rows,
        pr_scaling_spread,
        conduction_off_rel,
        conduction_off_factor,
        both_paths_worst,
        factor_measured,
        factor_expected,
        factor_rel,
        dt_legacy_pr072,
        dt_new_pr072,
        wall_secs,
        complete,
        pass,
    };
    report(&gate);
    if let Some(p) = out {
        write_json(&gate, p);
    }
    gate
}

fn report(g: &Gate) {
    println!(
        "  probe: mu = {:.3e} Pa s, mesh {}x{}x{} on [0,{}]x[0,{:.6}]x[0,{}], cfl = {}",
        PROBE_MU, PROBE_N[0], PROBE_N[1], PROBE_N[2], PROBE_HI[0], PROBE_HI[1], PROBE_HI[2],
        PROBE_CFL
    );
    println!();
    println!("  G1/G3  Pr ladder (lambda_diff at the reference cell; dt over the whole mesh)");
    println!(
        "    {:>6}  {:>14}  {:>16}  {:>14}  {:>14}  {:>14}  {:>10}",
        "Pr", "lambda_diff", "lambda_diff*Pr", "dt structured", "dt generic", "dt by hand",
        "spread"
    );
    for r in &g.rows {
        println!(
            "    {:>6}  {:>14.6e}  {:>16.9e}  {:>14.8e}  {:>14.8e}  {:>14.8e}  {:>10.2e}",
            r.pr,
            r.lambda_diff,
            r.lambda_diff_times_pr,
            r.dt_structured,
            r.dt_generic,
            r.dt_hand,
            r.dt_rel_spread
        );
    }
    println!();
    println!(
        "  G1 pr_scaling      spread of lambda_diff*Pr = {:.3e}   band <= {:.0e}   {}",
        g.pr_scaling_spread,
        PR_SCALING_TOL,
        pf(g.pr_scaling_spread <= PR_SCALING_TOL)
    );
    println!(
        "  G2 conduction_off  lambda_diff(Pr=inf)/legacy = {:.15} (= 4/3), rel err {:.3e}   band <= {:.0e}   {}",
        g.conduction_off_factor,
        g.conduction_off_rel,
        CONDUCTION_OFF_TOL,
        pf(g.conduction_off_rel <= CONDUCTION_OFF_TOL)
    );
    println!(
        "  G3 both_paths      worst dt spread = {:.3e}   band <= {:.0e}   {}",
        g.both_paths_worst,
        BOTH_PATHS_TOL,
        pf(g.both_paths_worst <= BOTH_PATHS_TOL)
    );
    println!(
        "  G4 unsafe_direction  lambda_diff(new)/lambda_diff(legacy) = {:.12} vs max(4/3, gamma/Pr) = {:.12}, rel {:.3e}   band <= {:.0e}   {}",
        g.factor_measured,
        g.factor_expected,
        g.factor_rel,
        FACTOR_TOL,
        pf(g.factor_rel <= FACTOR_TOL)
    );
    println!(
        "     dt at Pr = 0.72, cfl = {}:  legacy {:.8e} s  ->  new {:.8e} s  ({:.4}x smaller)",
        PROBE_CFL,
        g.dt_legacy_pr072,
        g.dt_new_pr072,
        g.dt_legacy_pr072 / g.dt_new_pr072
    );
    println!("  wall {:.3} s (cap {:.0} s)", g.wall_secs, GATE_SECS_CAP);
}

fn pf(ok: bool) -> &'static str {
    if ok {
        "PASS"
    } else {
        "FAIL"
    }
}

fn write_json(g: &Gate, path: &Path) {
    let mut s = String::new();
    writeln!(s, "{{").unwrap();
    writeln!(s, "  \"gate\": \"cfl_diffusive_limit\",").unwrap();
    writeln!(s, "  \"probe_cfl\": {},", PROBE_CFL).unwrap();
    writeln!(s, "  \"probe_mu\": {:e},", PROBE_MU).unwrap();
    writeln!(s, "  \"gamma\": {},", GAMMA).unwrap();
    writeln!(s, "  \"rows\": [").unwrap();
    for (i, r) in g.rows.iter().enumerate() {
        writeln!(
            s,
            "    {{\"pr\": {}, \"lambda_diff\": {:e}, \"lambda_diff_times_pr\": {:e}, \
             \"dt_structured\": {:e}, \"dt_generic\": {:e}, \"dt_hand\": {:e}, \
             \"dt_rel_spread\": {:e}}}{}",
            r.pr,
            r.lambda_diff,
            r.lambda_diff_times_pr,
            r.dt_structured,
            r.dt_generic,
            r.dt_hand,
            r.dt_rel_spread,
            if i + 1 == g.rows.len() { "" } else { "," }
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();
    writeln!(s, "  \"g1_pr_scaling_spread\": {:e},", g.pr_scaling_spread).unwrap();
    writeln!(s, "  \"g1_band\": {:e},", PR_SCALING_TOL).unwrap();
    writeln!(s, "  \"g2_conduction_off_factor\": {},", g.conduction_off_factor).unwrap();
    writeln!(s, "  \"g2_conduction_off_rel\": {:e},", g.conduction_off_rel).unwrap();
    writeln!(s, "  \"g2_band\": {:e},", CONDUCTION_OFF_TOL).unwrap();
    writeln!(s, "  \"g3_both_paths_worst\": {:e},", g.both_paths_worst).unwrap();
    writeln!(s, "  \"g3_band\": {:e},", BOTH_PATHS_TOL).unwrap();
    writeln!(s, "  \"g4_factor_measured\": {},", g.factor_measured).unwrap();
    writeln!(s, "  \"g4_factor_expected\": {},", g.factor_expected).unwrap();
    writeln!(s, "  \"g4_factor_rel\": {:e},", g.factor_rel).unwrap();
    writeln!(s, "  \"g4_band\": {:e},", FACTOR_TOL).unwrap();
    writeln!(s, "  \"dt_legacy_pr072\": {:e},", g.dt_legacy_pr072).unwrap();
    writeln!(s, "  \"dt_new_pr072\": {:e},", g.dt_new_pr072).unwrap();
    writeln!(s, "  \"wall_secs\": {},", g.wall_secs).unwrap();
    writeln!(s, "  \"complete\": {},", g.complete).unwrap();
    writeln!(s, "  \"verdict\": \"{}\"", g.verdict()).unwrap();
    writeln!(s, "}}").unwrap();
    if let Some(parent) = path.parent() {
        let _ = std::fs::create_dir_all(parent);
    }
    std::fs::write(path, s).expect("write results JSON");
    println!("  wrote {}", path.display());
}
