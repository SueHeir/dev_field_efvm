//! **Stationary low-Mach vortex — the low-Mach arm of the AUSM⁺-up gate.**
//!
//! The goal for this benchmark asks for "Gresho low-Mach vortex (if the bench
//! exists, else a stationary low-Mach vortex)". There is no Gresho bench in this
//! repo (`grep -ril gresho .` finds nothing as of 2026-12-05), so this is the
//! stated fallback: a **stationary isentropic vortex**, which is a genuine
//! *steady* solution of the compressible Euler equations rather than an
//! advecting one.
//!
//! ## Why stationary, and why that makes it a sharp instrument
//!
//! The Shu isentropic vortex (Shu, *ICASE Report 97-65*, 1998, §4.1 — the exact
//! solution already used by `examples/isentropic_vortex`) is normally run with a
//! uniform mean flow, so the exact solution at time `t` is the initial vortex
//! translated. Set the mean flow to **zero** and the vortex is in exact
//! centrifugal/pressure balance: `∂U/∂t ≡ 0`, and the exact solution at every
//! later time is the initial condition itself. Every bit of deviation measured
//! at `t_final` is therefore numerical — no advection error, no exact-solution
//! bookkeeping, nothing to get wrong on the reference side.
//!
//! ## The quantity that separates a low-Mach-consistent flux from a plain one
//!
//! A Godunov-type flux dissipates momentum with a coefficient proportional to
//! the **acoustic** speed, `≈ ½ a Δx`, instead of the convective speed
//! `≈ ½|u|Δx`. Over one vortex turnover `T = 2πr_c/v_max` the relative velocity
//! error that produces is
//!
//! ```text
//! e_v  ≈  (a Δx / L²) · T  =  (a / v_max) · (Δx / L) · 2π  ∝  1/M
//! ```
//!
//! so at **fixed fraction of a turnover and fixed grid**, an acoustically-scaled
//! scheme's normalised velocity error grows like `1/M` as the Mach number falls,
//! while a scheme whose momentum dissipation is convectively scaled keeps it
//! roughly constant. That ratio — `e_v(M=0.01) / e_v(M=0.1)` — is the gated
//! quantity, and the `1/M` prediction is what fixes the band: an acoustically
//! scaled scheme must give ≈ 10 across that decade.
//!
//! Each run is held at a **fixed fraction of a turnover**, not a fixed physical
//! time, precisely so the comparison across Mach numbers is the convective-time
//! comparison the argument above is about. (At fixed *acoustic* time the `1/M`
//! effect cancels out of the normalised error and the test says nothing.)
//!
//! ## Pass bands — fixed before the first run, see the README
//!
//! ```text
//! L1  (asymptotic consistency)  e_v(M=0.01)/e_v(M=0.1) <= 2.0, every grid
//! L2  (consistency/convergence) e_v falls monotonically under refinement,
//!                               at every Mach number
//! L3  (robustness)              density and pressure stay finite and positive
//! ```
//!
//! `L1` is gated for AUSM⁺-up (`--scheme ausm`); HLLC and Rusanov are run on the
//! identical grids and Mach numbers and **reported**, because HLLC in this repo
//! already carries a Thornber low-Mach correction and Rusanov is the known-bad
//! reference — the point of printing all three is to show where the new flux
//! sits between them, not to declare a winner.
//!
//! ```text
//! cargo run --release --bin bench_ausm_low_mach_vortex -- \
//!     --scheme ausm --mach 0.01 --n 80 --json out/json/ausm_m0.01_n80.json
//! ```

use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicOutflow};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use std::time::Instant;

/// Square domain side. The vortex core radius is 1, so the perturbation at the
/// wall is `exp(0.5(1 − 25)) ≈ 6e-6` of peak — see the README's weaknesses.
const DOMAIN: f64 = 10.0;
const GAMMA: f64 = 1.4;
/// Nondimensional: `ρ∞ = p∞ = T∞ = 1`, hence `R = 1` and `a∞ = √γ`.
const R_GAS: f64 = 1.0;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Scheme {
    Rusanov,
    Hllc,
    Ausm,
}

impl Scheme {
    fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "rusanov" => Scheme::Rusanov,
            "hllc" => Scheme::Hllc,
            "ausm" => Scheme::Ausm,
            _ => return None,
        })
    }
    fn label(self) -> &'static str {
        match self {
            Scheme::Rusanov => "rusanov",
            Scheme::Hllc => "hllc",
            Scheme::Ausm => "ausm",
        }
    }
}

fn arg(name: &str, default: &str) -> String {
    let args: Vec<String> = std::env::args().collect();
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| default.to_string())
}

/// The exact stationary state. `beta` is the Shu vortex strength; with zero mean
/// flow this is a steady solution, so the same function is both the initial
/// condition and the reference at every later time.
///
/// `δT = −(γ−1)β²/(8γπ²)·exp(1−r²)`, `ρ = T^{1/(γ−1)}`, `p = ρ^γ` (entropy
/// uniform), `δu = −β/(2π)·dy·exp((1−r²)/2)`, `δv = +β/(2π)·dx·exp((1−r²)/2)`.
fn exact_state(beta: f64, x: Vec3) -> (f64, [f64; 3], f64) {
    let dx = x[0] - 0.5 * DOMAIN;
    let dy = x[1] - 0.5 * DOMAIN;
    let r2 = dx * dx + dy * dy;
    let f = (0.5 * (1.0 - r2)).exp();
    let two_pi = 2.0 * std::f64::consts::PI;
    let u = -beta / two_pi * dy * f;
    let v = beta / two_pi * dx * f;
    let dtemp = -(GAMMA - 1.0) * beta * beta
        / (8.0 * GAMMA * std::f64::consts::PI * std::f64::consts::PI)
        * (1.0 - r2).exp();
    let temp = 1.0 + dtemp;
    let rho = temp.powf(1.0 / (GAMMA - 1.0));
    let p = rho.powf(GAMMA);
    (rho, [u, v, 0.0], p)
}

/// JSON has no NaN or Infinity literal. Rust's `{}` prints `NaN` / `inf`, which
/// every strict parser rejects — and a blown-up run is exactly the case whose
/// record must survive to be read. So every float goes out through this: a
/// finite value, or `null`.
fn jnum(v: f64) -> String {
    if v.is_finite() {
        format!("{v:e}")
    } else {
        "null".to_string()
    }
}

fn exact_cons(beta: f64, x: Vec3) -> ConsVar {
    let eos = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let (rho, vel, p) = exact_state(beta, x);
    let temp = p / (rho * R_GAS);
    eos.prim_to_cons(&PrimVar::new(rho, vel[0], vel[1], vel[2], p, temp))
}

fn main() {
    let scheme = Scheme::parse(&arg("--scheme", "ausm"))
        .expect("--scheme must be one of rusanov | hllc | ausm");
    let mach: f64 = arg("--mach", "0.01").parse().expect("--mach");
    let n: usize = arg("--n", "80").parse().expect("--n");
    // Fraction of one vortex turnover to march. 0.1 keeps every case inside the
    // wall clock while still being a *convective*-time comparison.
    let t_frac: f64 = arg("--t-frac", "0.1").parse().expect("--t-frac");
    let cfl: f64 = arg("--cfl", "0.3").parse().expect("--cfl");
    let max_secs: f64 = arg("--max-seconds", "900").parse().expect("--max-seconds");
    let json_path = arg("--json", "");

    let a_inf = GAMMA.sqrt();
    let v_max = mach * a_inf;
    // max_r { r·exp((1−r²)/2) } = 1 at r = 1, so peak |δv| = β/(2π).
    let beta = 2.0 * std::f64::consts::PI * v_max;
    // Turnover time of the core: the circumference at r = 1 over the peak speed.
    let turnover = 2.0 * std::f64::consts::PI / v_max;
    let t_final = t_frac * turnover;

    println!("# bench_ausm_plus_up / stationary low-Mach vortex");
    println!("# scheme = {}   M_max = {mach}   n = {n}x{n}", scheme.label());
    println!(
        "# a_inf = {a_inf:.6}  v_max = {v_max:.6e}  beta = {beta:.6e}  \
         turnover = {turnover:.4}  t_final = {t_final:.4} ({t_frac} turnover)"
    );
    println!("# exact solution is STATIONARY: every deviation at t_final is numerical");
    println!("# PASS BANDS (fixed before running, see README):");
    println!("#   L1 e_v(M=0.01)/e_v(M=0.1) <= 2.0 for ausm, each grid (vs ~10 for 1/M scaling)");
    println!("#   L2 e_v monotonically decreasing under refinement");
    println!("#   L3 rho > 0 and p > 0 throughout");

    let ic = move |x: Vec3| exact_cons(beta, x);
    let mesh_cfg = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [DOMAIN, DOMAIN, DOMAIN / n as f64],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicOutflow)
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, SupersonicOutflow)
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with_axis(2, SlipWall);

    let gas = IdealGas { gamma: GAMMA, r_gas: R_GAS };
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(ic))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs));
    match scheme {
        Scheme::Rusanov => {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        Scheme::Hllc => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        Scheme::Ausm => {
            // Liou's cut-off Mach number = the case's reference Mach number.
            // Here that is the vortex's peak Mach number: there is no free
            // stream, and `M_co` is what sets the floor under `f_a`, so the
            // only defensible reading of "M∞" for a quiescent-background
            // vortex is the flow Mach number the case is *about*.
            app.add_plugins(FluxPlugin::<UniformMesh>::ausm_plus_up(mach));
        }
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl,
            fixed_dt: None,
            viscous: false,
        }));
    // Replace the default air EOS with the nondimensional gas (R = 1).
    app.add_resource(gas);
    app.add_resource(field_efvm_eos::EosResource(std::sync::Arc::new(gas)));
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    let t0 = Instant::now();
    let mut stop_reason = "t_final_reached";
    let mut nonphysical = false;
    loop {
        let (t, step) = {
            let s = app.get_resource_ref::<SolverState>().unwrap();
            (s.time, s.step)
        };
        // Order matters: a blown-up run's `t` becomes inf, and `inf >= t_final`
        // is true, so a `t >= t_final` test placed first reports a divergence as
        // a completed run. (It did, on the first production sweep.)
        if !t.is_finite() {
            nonphysical = true;
            stop_reason = "nonphysical";
            println!("# NON-PHYSICAL: solver time went non-finite at step {step}");
            break;
        }
        if t >= t_final {
            break;
        }
        if t0.elapsed().as_secs_f64() > max_secs {
            stop_reason = "wall_clock";
            println!("# WALL CLOCK hit at step {step}, t = {t:.4} of {t_final:.4}");
            break;
        }
        for _ in 0..3 {
            app.run();
        }
        // Positivity check every 20 steps. A blow-up here is not hypothetical:
        // AUSM+-up's M_p term carries 1/f_a, so at a small cut-off Mach number
        // the mass flux's pressure diffusion is stiff and an explicit scheme at
        // CFL 0.3 can go non-physical in ~10 steps. Checking every 200 steps
        // was enough to miss *where* it happened.
        if step % 20 == 0 {
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = reg.get::<CfdState>().unwrap();
            let usable = field_efvm_solver::unusable_state(&app).is_none();
            if !usable || !state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0) {
                nonphysical = true;
                stop_reason = "nonphysical";
                println!("# NON-PHYSICAL state at step {step}");
                break;
            }
        }
    }

    // ── Diagnostics ─────────────────────────────────────────────────────────
    let (e_v, e_rho, dp_num, dp_exact, t_end, step_end, min_rho, min_p) = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().unwrap();
        let s = app.get_resource_ref::<SolverState>().unwrap();
        let [ni, nj, _] = mesh.dims();
        let (mut num_v, mut num_r, mut vol) = (0.0, 0.0, 0.0);
        let (mut p_lo, mut p_hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut pe_lo, mut pe_hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut min_rho, mut min_p) = (f64::INFINITY, f64::INFINITY);
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, 0);
                let xc = mesh.cell_centroid(c);
                let cv = mesh.cell_volume(c);
                let (rho_e, vel_e, p_e) = exact_state(beta, xc);
                let u = state.u[c];
                let p = gas.pressure(&u);
                let vel = u.velocity();
                let dvx = vel[0] - vel_e[0];
                let dvy = vel[1] - vel_e[1];
                num_v += (dvx * dvx + dvy * dvy).sqrt() * cv;
                num_r += (u.rho - rho_e).abs() * cv;
                vol += cv;
                p_lo = p_lo.min(p);
                p_hi = p_hi.max(p);
                pe_lo = pe_lo.min(p_e);
                pe_hi = pe_hi.max(p_e);
                min_rho = min_rho.min(u.rho);
                min_p = min_p.min(p);
            }
        }
        (
            num_v / vol / v_max, // normalised by the peak vortex speed
            num_r / vol,
            (p_hi - p_lo) / 1.0, // p∞ = 1
            (pe_hi - pe_lo) / 1.0,
            s.time,
            s.step,
            min_rho,
            min_p,
        )
    };

    let positive = min_rho > 0.0 && min_p > 0.0 && min_rho.is_finite() && min_p.is_finite();
    nonphysical |= field_efvm_solver::unusable_state(&app).is_some();
    let l3 = positive && !nonphysical;
    let wall = t0.elapsed().as_secs_f64();

    println!("# ── results ──");
    println!("e_v_normalised      = {e_v:.6e}   (L1 |v - v_exact| / v_max)");
    println!("e_rho               = {e_rho:.6e}");
    println!("dp_numerical        = {dp_num:.6e}   dp_exact = {dp_exact:.6e}   ratio = {:.4}", dp_num / dp_exact);
    println!("min_rho             = {min_rho:.6e}   min_p = {min_p:.6e}");
    println!("steps               = {step_end}   t = {t_end:.6} / {t_final:.6}");
    println!("stop_reason         = {stop_reason}");
    println!("L3 positivity       = {}", if l3 { "PASS" } else { "FAIL" });
    println!("wall_s              = {wall:.1}");

    if !json_path.is_empty() {
        // `MAC_RUN_HOST` is set by `mac-run`; a local (elizabeth-hpc) run has
        // no such variable, so fall back to the machine's own hostname rather
        // than to "unknown" — every number has to carry the host that produced
        // it, and "unknown" is not a host.
        let host = std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| {
            std::fs::read_to_string("/etc/hostname")
                .map(|h| h.trim().to_string())
                .unwrap_or_else(|_| "local".into())
        });
        let j = format!(
            "{{\n  \"case\": \"low_mach_vortex\",\n  \"scheme\": \"{}\",\n  \"mach\": {mach},\n  \
             \"n\": {n},\n  \"t_frac\": {t_frac},\n  \"cfl\": {cfl},\n  \"beta\": {beta},\n  \
             \"turnover\": {turnover},\n  \"t_final_target\": {t_final},\n  \
             \"t_final_reached\": {},\n  \"steps\": {step_end},\n  \
             \"e_v_normalised\": {},\n  \"e_rho\": {},\n  \
             \"dp_numerical\": {},\n  \"dp_exact\": {},\n  \
             \"min_rho\": {},\n  \"min_p\": {},\n  \"l3_positivity\": {l3},\n  \
             \"stop_reason\": \"{stop_reason}\",\n  \"wall_s\": {wall},\n  \
             \"host\": \"{host}\",\n  \"arch\": \"{}\"\n}}\n",
            scheme.label(),
            jnum(t_end),
            jnum(e_v),
            jnum(e_rho),
            jnum(dp_num),
            jnum(dp_exact),
            jnum(min_rho),
            jnum(min_p),
            std::env::consts::ARCH,
        );
        if let Some(dir) = std::path::Path::new(&json_path).parent() {
            let _ = std::fs::create_dir_all(dir);
        }
        std::fs::write(&json_path, j).unwrap_or_else(|e| panic!("cannot write {json_path}: {e}"));
        println!("# wrote {json_path}");
    }

    // The per-case exit code reports only L3 (and completion); L1/L2 are
    // cross-case properties and are decided by `sweep.py --plot`, exactly as the
    // carbuncle bench decides its cross-case grades.
    if !l3 || stop_reason == "wall_clock" {
        std::process::exit(1);
    }
}
