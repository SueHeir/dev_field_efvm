//! **bench_cfl_diffusive_limit** — the diffusive time-step limit, and what
//! correcting it costs.
//!
//! Two parts, in order:
//!
//! 1. The **cheap gate** (`diffusive_gate.rs`, shared verbatim with
//!    `bench_cfl_diffusive_gate`): the diffusive limit scales as `1/Pr`, reduces
//!    to the momentum-only limit with conduction off, and is the number both
//!    `cfl_system` and `cfl_generic_system` use. Bands are declared there.
//! 2. The **measurement**: a bisection of the maximum stable configured `cfl`
//!    for an existing viscous case, at `Pr = 0.72` and `Pr = 0.05`, with the
//!    pre-2026-12-05 diffusive term and with the corrected one. Reported as a
//!    number with its bracket. No band — see README §4 for why there cannot be
//!    one, and §5 for where it is weak.
//!
//! # The case being bisected
//!
//! `examples/bench_stokes_first`'s configuration, reused unchanged: an
//! impulsively started no-slip wall (`u = U` at `y = 0`) beneath initially
//! quiescent air, slip at `y = L`, zero-gradient in `x`, slip in `z`, constant
//! `mu = 1 Pa s` so `nu = 1 m^2/s`, HLLC, TVD-RK3. Same constants, same BCs,
//! same flux, same integrator. Two things differ, both stated in the README:
//!
//! * `ny` is 512, not that benchmark's ladder values, because the diffusive
//!   term has to be the *binding* one for a bisection of it to mean anything.
//!   At `ny = 64` the acoustic term is larger than the diffusive one and the
//!   bisection would measure the inviscid limit instead; at `ny = 512` the
//!   diffusive term dominates. Both ratios are printed, so the choice is
//!   checkable rather than asserted.
//! * `Pr` is a resource here, so the Fourier term can be moved. `bench_stokes_first`
//!   itself is momentum-only by construction and is not touched by this file.
//!
//! Nothing in `examples/bench_stokes_first` is edited, and no number it commits
//! moves: it passes its own `dt` as `SolverConfig::fixed_dt`, computed by its own
//! `dt_cfl`, which deliberately still replicates the pre-2026-12-05 formula.
//!
//! # Usage
//!
//! ```sh
//! cargo run --release -p dev_field_efvm --bin bench_cfl_diffusive_limit -- \
//!   --out examples/bench_cfl_diffusive_limit/results.json [--max-secs 900] [--ny 1024]
//! ```
//!
//! Exit status: **0** the gate passed and the bisection completed, **1** the gate
//! failed, **3** the wall-clock cap cut the bisection short (never a PASS).

#[path = "diffusive_gate.rs"]
mod diffusive_gate;

use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use field_efvm_eos::{Eos, IdealGas, Prandtl, Viscosity};
use field_efvm_solver::{
    diffusive_lambda, inviscid_lambda, record_unusable_states, CfdStatePlugin, FluxPlugin,
    IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, UniformMesh, UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;

// The moving no-slip wall is `bench_stokes_first`'s own, included by `#[path]`
// rather than re-typed: the case under bisection has to be *that* case, and a
// second copy of a boundary condition is exactly the kind of drift this
// benchmark exists to stop. Nothing in that directory is modified.
#[path = "../bench_stokes_first/common.rs"]
mod stokes_common;
use stokes_common::MovingNoSlipWall;
use std::fmt::Write as _;
use std::path::PathBuf;
use std::time::{Duration, Instant};

// ── bench_stokes_first's case constants, copied verbatim (see its main.rs) ──
const L: f64 = 1.0;
const RHO0: f64 = 1.0; // [kg/m^3]
const T0: f64 = 300.0; // [K]
const MU: f64 = 1.0; // constant dynamic viscosity [Pa s] => nu = 1 m^2/s
const U_WALL: f64 = 1.0e-3;
const NX: usize = 3;
const NZ: usize = 1;
const NG: usize = 2;

/// Wall-normal resolution for the bisection. See the module docs: the diffusive
/// term must be the binding one.
const NY_DEFAULT: usize = 512;

/// Steps per stability probe. At the bisected `cfl` the step is ~`cfl/2.4e6 s`,
/// so 3000 steps is ~1 ms of physical time — far short of the diffusion time
/// scale, which is the point: this probe asks "does it blow up", not "is it
/// right". A mode with amplification 1.005 grows by 10^6 over 3000 steps, so the
/// probe resolves the limit to well inside the bisection's own bracket.
const PROBE_STEPS: u64 = 3000;

/// Divergence test. The exact solution is bounded by `U_WALL` everywhere, so any
/// velocity past 100x that, or any non-finite state, is the instability.
const BLOWUP_VEL: f64 = 100.0 * U_WALL;

/// Bisection iterations on `log2(cfl)`. 12 halvings of the initial [1/64, 4]
/// bracket resolve `cfl` to a relative 1.4e-3 — two orders of magnitude finer
/// than the effect being measured.
const BISECT_ITERS: u32 = 12;
const CFL_LO: f64 = 1.0 / 64.0;
const CFL_HI: f64 = 4.0;

fn gas() -> IdealGas {
    IdealGas::air()
}

fn mesh_config(ny: usize) -> UniformMeshConfig {
    UniformMeshConfig {
        nx: NX,
        ny,
        nz: NZ,
        ng: NG,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, L, 1.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    }
}

/// The pre-2026-12-05 diffusive term, written out in full.
fn legacy_diffusive_lambda(mu: f64, rho: f64, h: [f64; 3]) -> f64 {
    let nu = mu / rho;
    2.0 * nu * (1.0 / (h[0] * h[0]) + 1.0 / (h[1] * h[1]) + 1.0 / (h[2] * h[2]))
}

/// `(lambda_inviscid, lambda_diffusive)` on this case's **initial** state, which
/// is uniform, so one evaluation is the whole mesh's maximum.
///
/// `legacy = true` substitutes the pre-change diffusive term. Both arms use the
/// same `lambda_inviscid`, so the only thing the bisection varies between arms is
/// the diffusive estimate — which is the point.
fn lambdas(ny: usize, pr: Prandtl, legacy: bool) -> (f64, f64) {
    let g = gas();
    let a0 = (g.gamma * g.r_gas * T0).sqrt();
    let h = [1.0 / NX as f64, L / ny as f64, 1.0 / NZ as f64];
    // The initial state is quiescent; the wall BC starts the flow. `cfl_system`
    // evaluates lambda on the state at the top of each step, and the largest
    // |u| the case ever reaches is U_WALL, so using U_WALL here is the bound.
    let lam_inv = inviscid_lambda([U_WALL, 0.0, 0.0], a0, h);
    let lam_diff = if legacy {
        legacy_diffusive_lambda(MU, RHO0, h)
    } else {
        diffusive_lambda(MU, RHO0, g.gamma, pr, h)
    };
    (lam_inv, lam_diff)
}

/// Build the case at a prescribed `dt`.
fn build_app(ny: usize, pr: Prandtl, dt: f64) -> App {
    let g = gas();
    let p0 = RHO0 * g.r_gas * T0;
    let init = move |_x: Vec3| g.prim_to_cons(&PrimVar::new(RHO0, 0.0, 0.0, 0.0, p0, T0));

    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::YLo, MovingNoSlipWall::new(U_WALL, 0.0, 0.0))
        .with(BoundarySide::YHi, SlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_config(ny) })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            // The probe prescribes dt, so the arm under test is exactly the
            // lambda formula and not anything else about the two code paths.
            fixed_dt: Some(dt),
            viscous: true,
        }));
    app.add_resource(Viscosity::Constant(MU));
    app.add_resource(pr);
    app.prepare();
    record_unusable_states(&mut app); // `is_stable` looks for a lost flow itself.
    app
}

/// `true` if the run survived `PROBE_STEPS` steps at this `dt`.
///
/// `None` means the wall-clock deadline cut the probe short — neither stable nor
/// unstable, and the caller must not treat it as either.
fn is_stable(ny: usize, pr: Prandtl, dt: f64, deadline: Instant) -> Option<bool> {
    let mut app = build_app(ny, pr, dt);
    let g = gas();
    loop {
        {
            let s = app.get_resource_ref::<SolverState>().unwrap();
            if s.step >= PROBE_STEPS {
                break;
            }
        }
        if Instant::now() >= deadline {
            return None;
        }
        app.run();
        // Check once per completed step, cheaply, on the first substage boundary.
        let s = app.get_resource_ref::<SolverState>().unwrap().step;
        if s.is_multiple_of(50) {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            for c in state.u.iter() {
                if !c.rho.is_finite() || !c.rho_e.is_finite() || !(c.rho > 0.0) {
                    return Some(false);
                }
                let p = g.cons_to_prim(c);
                let v = (p.u * p.u + p.v * p.v + p.w * p.w).sqrt();
                if !v.is_finite() || v > BLOWUP_VEL {
                    return Some(false);
                }
            }
        }
    }
    // Final check at the end of the run.
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    for c in state.u.iter() {
        if !c.rho.is_finite() || !c.rho_e.is_finite() || !(c.rho > 0.0) {
            return Some(false);
        }
        let p = g.cons_to_prim(c);
        let v = (p.u * p.u + p.v * p.v + p.w * p.w).sqrt();
        if !v.is_finite() || v > BLOWUP_VEL {
            return Some(false);
        }
    }
    Some(true)
}

struct Arm {
    label: &'static str,
    pr: f64,
    legacy: bool,
    lam_inv: f64,
    lam_diff: f64,
    /// Largest configured `cfl` found stable.
    cfl_stable: f64,
    /// Smallest configured `cfl` found unstable (`inf` if none in the bracket).
    cfl_unstable: f64,
    probes: u32,
    wall_secs: f64,
    /// `"complete"`, `"wall_clock_cap"`, `"bracket_all_stable"`,
    /// `"bracket_all_unstable"`.
    stop_reason: &'static str,
}

/// Bisect the maximum stable configured `cfl` for one arm.
fn bisect(label: &'static str, ny: usize, pr_val: f64, legacy: bool, deadline: Instant) -> Arm {
    let t0 = Instant::now();
    let pr = Prandtl(pr_val);
    let (lam_inv, lam_diff) = lambdas(ny, pr, legacy);
    let lam = lam_inv + lam_diff;
    let dt_of = |cfl: f64| cfl / lam;

    let mut lo = CFL_LO;
    let mut hi = CFL_HI;
    let mut probes = 0u32;
    let mut stop = "complete";

    // Anchor the bracket: lo must be stable, hi must not be.
    match is_stable(ny, pr, dt_of(lo), deadline) {
        None => {
            return Arm {
                label, pr: pr_val, legacy, lam_inv, lam_diff,
                cfl_stable: f64::NAN, cfl_unstable: f64::NAN, probes,
                wall_secs: t0.elapsed().as_secs_f64(), stop_reason: "wall_clock_cap",
            }
        }
        Some(false) => stop = "bracket_all_unstable",
        Some(true) => {}
    }
    probes += 1;
    if stop == "complete" {
        match is_stable(ny, pr, dt_of(hi), deadline) {
            None => stop = "wall_clock_cap",
            Some(true) => stop = "bracket_all_stable",
            Some(false) => {}
        }
        probes += 1;
    }

    if stop == "complete" {
        for _ in 0..BISECT_ITERS {
            // Geometric midpoint: the quantity of interest spans two decades
            // between the arms, so bisecting log2(cfl) gives every arm the same
            // relative resolution.
            let mid = (lo * hi).sqrt();
            match is_stable(ny, pr, dt_of(mid), deadline) {
                None => {
                    stop = "wall_clock_cap";
                    break;
                }
                Some(true) => lo = mid,
                Some(false) => hi = mid,
            }
            probes += 1;
        }
    }

    Arm {
        label,
        pr: pr_val,
        legacy,
        lam_inv,
        lam_diff,
        cfl_stable: lo,
        cfl_unstable: hi,
        probes,
        wall_secs: t0.elapsed().as_secs_f64(),
        stop_reason: stop,
    }
}

fn main() {
    let mut out = PathBuf::from("examples/bench_cfl_diffusive_limit/results.json");
    let mut max_secs = 2400.0f64;
    let mut ny = NY_DEFAULT;
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < argv.len() {
        match argv[i].as_str() {
            "--out" => {
                out = PathBuf::from(&argv[i + 1]);
                i += 2;
            }
            "--max-secs" => {
                max_secs = argv[i + 1].parse().expect("--max-secs number");
                i += 2;
            }
            "--ny" => {
                ny = argv[i + 1].parse().expect("--ny integer");
                i += 2;
            }
            other => panic!("unknown argument {other:?}"),
        }
    }

    println!("=== bench_cfl_diffusive_limit ===");
    println!("host: {}", std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "local".into()));
    println!("uname: {}", std::env::consts::ARCH);
    println!();
    println!("-- PART 1: cheap gate (1/Pr scaling, conduction-off, both CFL paths) --");
    let gate = diffusive_gate::run(Some(&out.with_file_name("results_gate.json")));
    println!("\ncfl_diffusive_limit_gate: {}", gate.verdict());
    if gate.exit_code() != 0 {
        std::process::exit(gate.exit_code());
    }

    println!();
    println!("-- PART 2: max stable configured CFL, bisected (ny = {ny}) --");
    let (li, ld) = lambdas(ny, Prandtl(0.72), false);
    println!("  diffusive/inviscid lambda ratio at Pr = 0.72, new formula: {:.3}", ld / li);
    let (li64, ld64) = lambdas(64, Prandtl(0.72), false);
    println!("  ... the same ratio at ny = 64, for contrast:                {:.3}", ld64 / li64);
    println!("  probe: {PROBE_STEPS} steps, blow-up if |u| > {BLOWUP_VEL:.1e} m/s or non-finite");
    println!("  bracket [{CFL_LO}, {CFL_HI}], {BISECT_ITERS} geometric bisections\n");

    let deadline = Instant::now() + Duration::from_secs_f64(max_secs);
    let arms = vec![
        bisect("Pr=0.72 before", ny, 0.72, true, deadline),
        bisect("Pr=0.72 after", ny, 0.72, false, deadline),
        bisect("Pr=0.05 before", ny, 0.05, true, deadline),
        bisect("Pr=0.05 after", ny, 0.05, false, deadline),
    ];

    println!(
        "  {:<16} {:>8} {:>7} {:>12} {:>12} {:>13} {:>13} {:>8} {:>9}  stop",
        "arm", "Pr", "formula", "lambda_inv", "lambda_diff", "cfl stable", "cfl unstable",
        "probes", "wall s"
    );
    for a in &arms {
        println!(
            "  {:<16} {:>8} {:>7} {:>12.4e} {:>12.4e} {:>13.5} {:>13.5} {:>8} {:>9.1}  {}",
            a.label,
            a.pr,
            if a.legacy { "legacy" } else { "new" },
            a.lam_inv,
            a.lam_diff,
            a.cfl_stable,
            a.cfl_unstable,
            a.probes,
            a.wall_secs,
            a.stop_reason
        );
    }

    let complete = arms.iter().all(|a| a.stop_reason == "complete");
    println!();
    for (b, n) in [(&arms[0], &arms[1]), (&arms[2], &arms[3])] {
        if b.stop_reason == "complete" && n.stop_reason == "complete" {
            println!(
                "  Pr = {}: max stable cfl {:.4} (before) -> {:.4} (after); default cfl = 0.4 had \
                 {:.2}x margin before and {:.2}x after",
                b.pr, b.cfl_stable, n.cfl_stable, b.cfl_stable / 0.4, n.cfl_stable / 0.4
            );
        }
    }

    write_json(&out, ny, &arms, complete);
    println!("\ncfl_diffusive_limit_bisection: {}", if complete { "COMPLETE" } else { "INCOMPLETE" });
    std::process::exit(if complete { 0 } else { 3 });
}

fn write_json(path: &PathBuf, ny: usize, arms: &[Arm], complete: bool) {
    let mut s = String::new();
    writeln!(s, "{{").unwrap();
    writeln!(s, "  \"bench\": \"cfl_diffusive_limit\",").unwrap();
    writeln!(s, "  \"host\": \"{}\",", std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "local".into())).unwrap();
    writeln!(s, "  \"arch\": \"{}\",", std::env::consts::ARCH).unwrap();
    writeln!(s, "  \"ny\": {ny},").unwrap();
    writeln!(s, "  \"probe_steps\": {PROBE_STEPS},").unwrap();
    writeln!(s, "  \"blowup_velocity\": {BLOWUP_VEL:e},").unwrap();
    writeln!(s, "  \"bisect_iters\": {BISECT_ITERS},").unwrap();
    writeln!(s, "  \"cfl_bracket\": [{CFL_LO}, {CFL_HI}],").unwrap();
    writeln!(s, "  \"arms\": [").unwrap();
    for (i, a) in arms.iter().enumerate() {
        writeln!(
            s,
            "    {{\"label\": \"{}\", \"pr\": {}, \"formula\": \"{}\", \"lambda_inviscid\": {:e}, \
             \"lambda_diffusive\": {:e}, \"cfl_stable\": {}, \"cfl_unstable\": {}, \
             \"probes\": {}, \"wall_secs\": {}, \"stop_reason\": \"{}\"}}{}",
            a.label,
            a.pr,
            if a.legacy { "legacy" } else { "new" },
            a.lam_inv,
            a.lam_diff,
            a.cfl_stable,
            a.cfl_unstable,
            a.probes,
            a.wall_secs,
            a.stop_reason,
            if i + 1 == arms.len() { "" } else { "," }
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();
    writeln!(s, "  \"complete\": {complete}").unwrap();
    writeln!(s, "}}").unwrap();
    if let Some(parent) = path.parent() {
        let _ = std::fs::create_dir_all(parent);
    }
    std::fs::write(path, s).expect("write results JSON");
    println!("  wrote {}", path.display());
}
