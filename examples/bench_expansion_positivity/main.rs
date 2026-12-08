//! `bench_expansion_positivity` — does the reconstruction survive a strong
//! centred expansion, and at what cost in accuracy?
//!
//! **Evidence tier: Analytical.** The reference field is the closed-form centred
//! (Prandtl–Meyer) expansion of [`exact`], every relation of it a numbered
//! equation of Anderson, *Modern Compressible Flow* 3rd ed. §4.14/§3.3. The
//! comparison is pointwise in the field over a measurement annulus, not between
//! two uniform states.
//!
//! # What this gate is for
//!
//! `bench_prandtl_meyer` **withheld** its strongest point — `M₁ = 5` turned
//! through `20°`, `p₁/p₂ = 23.9` — because the declared scheme (HLLC +
//! MUSCL(monotonized-central) + TVD-RK3, CFL 0.4) goes non-physical there after
//! 462 RK3 steps, on two platforms, and because halving the Courant number does
//! not cure it while changing the limiter does. That is a measured, localised,
//! unfixed defect, and it is the first hard robustness defect on the road to a
//! PSI-capable solver.
//!
//! This benchmark is the gate for the **fix**. It sweeps expansion strength in
//! two directions through that point — turn angle at fixed `M₁`, and `M₁` at
//! fixed turn — and runs every point under each selectable reconstruction option
//! in `field_efvm_solver::reconstruct`, reporting for each:
//!
//! * whether the run completes its flow-through budget;
//! * if not, the **first offending step, cell and state** — and, because the
//!   scan here is over reconstructed *face* states rather than end-of-step cell
//!   states, the stencil that produced it, verbatim, so it can be replayed as a
//!   unit test;
//! * the L1 error against the exact solution, so that a fix that survives by
//!   destroying the answer is visible as such.
//!
//! The bands are in [`sweep.py`](sweep.py) (the `BAND_*` / `EXPECT_*`
//! constants) and in the README, and were committed before any case ran.
//!
//! ```text
//! cargo run --release --bin bench_expansion_positivity -- \
//!     --label m5_t20 --mach 5 --theta-deg 20 --option conserved --nx 96 \
//!     --max-ft 3 --max-secs 600 --out examples/bench_expansion_positivity/results
//! ```

mod exact;

use std::time::Instant;

use field_efvm_solver::{
    scan_face_positivity, CfdStatePlugin, FaceViolation, IdealGasPlugin, IntegratorPlugin,
    MusclPlugin, PositivityClip, PositivityScan, ReconstructVars, ReconstructionConfig,
    SlopeLimiter, SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, ConsVar};
use test_cfd::prelude::*;

const GAMMA: f64 = 1.4;
const R_GAS: f64 = 287.058;
const P_INF: f64 = 101_325.0;
const RHO_INF: f64 = 1.225;
const LX: f64 = 1.0;

// ── measurement geometry, fixed before any case ran; the same annulus the
//    sibling benchmark measures in, so the two L1 numbers are comparable ──────
const R_LO: f64 = 0.35;
const R_HI: f64 = 0.75;
/// Cell rows off the wall skipped in every sample (the wall ghost reflection
/// makes the first two rows first-order by construction).
const J_SKIP: usize = 2;

// ─── the option matrix ───────────────────────────────────────────────────────

/// One selectable reconstruction, with the short name used in file names.
fn option_by_name(name: &str) -> Option<ReconstructionConfig> {
    let (vars, clip) = match name {
        "conserved" => (ReconstructVars::Conserved, false),
        "primitive" => (ReconstructVars::Primitive, false),
        "characteristic" => (ReconstructVars::Characteristic, false),
        "conserved_clip" => (ReconstructVars::Conserved, true),
        "primitive_clip" => (ReconstructVars::Primitive, true),
        "characteristic_clip" => (ReconstructVars::Characteristic, true),
        _ => return None,
    };
    Some(ReconstructionConfig {
        vars,
        clip: if clip { PositivityClip::on() } else { PositivityClip::default() },
    })
}

const ALL_OPTIONS: [&str; 6] = [
    "conserved",
    "primitive",
    "characteristic",
    "conserved_clip",
    "primitive_clip",
    "characteristic_clip",
];

struct Case {
    label: String,
    option: String,
    mach: f64,
    theta_deg: f64,
    nx: usize,
    cfl: f64,
    limiter: SlopeLimiter,
    max_ft: f64,
    max_secs: f64,
    out_dir: String,
}

impl Case {
    fn from_args() -> Self {
        let mut c = Case {
            label: "case".into(),
            option: "conserved".into(),
            mach: 5.0,
            theta_deg: 20.0,
            // n_x = 96, half the sibling benchmark's 192. This gate is about
            // whether the scheme stays physical and how much accuracy a fix
            // costs, both of which are resolution-insensitive questions, and the
            // 6-option x 7-point matrix has to fit a wall-clock budget. The
            // README says so under "where this test is weak".
            nx: 96,
            cfl: 0.4,
            // Monotonized-central: the limiter the withheld point was declared
            // with and the one that fails. Running the fixes under minmod would
            // be testing them against a case that already works.
            limiter: SlopeLimiter::MonotonizedCentral,
            max_ft: 3.0,
            max_secs: 600.0,
            out_dir: "examples/bench_expansion_positivity/results".into(),
        };
        let args: Vec<String> = std::env::args().skip(1).collect();
        let mut i = 0;
        while i < args.len() {
            let next = |i: usize| -> String {
                args.get(i + 1).cloned().unwrap_or_else(|| panic!("missing value for {}", args[i]))
            };
            let num = |i: usize| -> f64 {
                next(i).parse().unwrap_or_else(|e| panic!("bad number for {}: {e}", args[i]))
            };
            match args[i].as_str() {
                "--label" => { c.label = next(i); i += 2; }
                "--option" => { c.option = next(i); i += 2; }
                "--mach" => { c.mach = num(i); i += 2; }
                "--theta-deg" => { c.theta_deg = num(i); i += 2; }
                "--nx" => { c.nx = num(i) as usize; i += 2; }
                "--cfl" => { c.cfl = num(i); i += 2; }
                "--limiter" => {
                    c.limiter = match next(i).as_str() {
                        "minmod" => SlopeLimiter::Minmod,
                        "mc" | "monotonized-central" => SlopeLimiter::MonotonizedCentral,
                        o => panic!("unknown limiter {o} (minmod | mc)"),
                    };
                    i += 2;
                }
                "--max-ft" => { c.max_ft = num(i); i += 2; }
                "--max-secs" => { c.max_secs = num(i); i += 2; }
                "--out" => { c.out_dir = next(i); i += 2; }
                o => panic!("unknown argument {o}"),
            }
        }
        assert!(
            option_by_name(&c.option).is_some(),
            "unknown --option {} (one of {:?})",
            c.option,
            ALL_OPTIONS
        );
        c
    }
}

fn json_num(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.10e}")
    } else {
        "null".into()
    }
}

/// A conserved state as a Rust literal, so a recorded failing stencil can be
/// pasted straight into a unit test.
fn cons_literal(u: &ConsVar) -> String {
    format!(
        "ConsVar::new({:.17e}, {:.17e}, {:.17e}, {:.17e}, {:.17e})",
        u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e
    )
}

fn cons_json(u: &ConsVar) -> String {
    format!(
        "{{\"rho\": {}, \"rho_u\": {}, \"rho_v\": {}, \"rho_w\": {}, \"rho_e\": {}}}",
        json_num(u.rho),
        json_num(u.rho_u),
        json_num(u.rho_v),
        json_num(u.rho_w),
        json_num(u.rho_e)
    )
}

fn opt_cons_json(o: &Option<ConsVar>) -> String {
    match o {
        Some(u) => cons_json(u),
        None => "null".into(),
    }
}

/// The L1 reduction: `Σ|q_meas − q_exact| / Σ|q_exact|` over the measurement
/// annulus, per variable.
///
/// Normalised by the exact field's own L1 norm rather than by a state difference,
/// so the number is dimensionless, scale-free, and comparable between points of
/// very different strength — which the sibling benchmark's per-ray percentage
/// errors are not.
struct L1 {
    cells: usize,
    p: f64,
    rho: f64,
    mach: f64,
    /// Max |Δs/c_v| in the annulus. The exact fan is isentropic, so the exact
    /// value is zero and this is pure numerical entropy.
    ds_max: f64,
}

fn main() {
    let case = Case::from_args();
    let recon = option_by_name(&case.option).expect("checked in from_args");
    let theta = case.theta_deg.to_radians();
    let fan = exact::fan(case.mach, theta, GAMMA).unwrap_or_else(|| {
        panic!(
            "no steady expansion: theta = {:.3} deg exceeds nu_max - nu(M1) = {:.3} deg at M1 = {}",
            case.theta_deg,
            (exact::nu_max(GAMMA) - exact::nu(case.mach, GAMMA)).to_degrees(),
            case.mach
        )
    });

    let eos = IdealGas::air();
    let a_inf = (GAMMA * P_INF / RHO_INF).sqrt();
    let v_inf = case.mach * a_inf;
    let (u_inf, w_inf) = (v_inf * theta.cos(), v_inf * theta.sin());
    let t_inf = P_INF / (RHO_INF * R_GAS);
    let upstream = eos.prim_to_cons(&PrimVar::new(RHO_INF, u_inf, w_inf, 0.0, P_INF, t_inf));

    let dx = LX / case.nx as f64;
    let ly_target = 1.25 * LX * fan.phi_lead.tan();
    let ny = ((ly_target / dx).round() as usize).max(24);
    let ly = ny as f64 * dx;
    assert!(
        ly > LX * fan.phi_lead.tan() + 2.0 * dx,
        "box too short: the leading characteristic would cut the top boundary"
    );

    let mesh_cfg = UniformMeshConfig {
        nx: case.nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [LX, ly, dx],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let inflow = || SupersonicInflow { rho: RHO_INF, u: u_inf, v: w_inf, w: 0.0, p: P_INF };
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, inflow())
        .with(BoundarySide::YHi, inflow())
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, Symmetry)
        .with_axis(2, Symmetry);

    println!(
        "bench_expansion_positivity  label={}  option={}  M1={}  theta={} deg  p1/p2={:.4}  \
         nx={} ny={} ({} cells)  limiter={:?}  cfl={}",
        case.label,
        case.option,
        case.mach,
        case.theta_deg,
        fan.pressure_ratio(),
        case.nx,
        ny,
        case.nx * ny,
        case.limiter,
        case.cfl
    );
    println!(
        "  exact: M2 = {:.6}  p2/p1 = {:.6e}  rho2/rho1 = {:.6e}  fan width = {:.4} deg",
        fan.m2,
        fan.p2_over_p1,
        fan.rho2_over_rho1,
        fan.width().to_degrees()
    );
    println!(
        "  host = {}   arch = {}",
        std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "unknown".into()),
        std::env::consts::ARCH
    );

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(move |_x| upstream))
        .add_plugins(IdealGasPlugin)
        .add_plugins(field_efvm_boundary::BoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(
            MusclPlugin::<UniformMesh>::hllc()
                .with_limiter(case.limiter)
                .with_reconstruction(recon),
        )
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: case.cfl,
            fixed_dt: None,
            viscous: false,
        }));
    app.prepare();

    // ── march ────────────────────────────────────────────────────────────────
    //
    // Two scans per completed step, both from `field_efvm_solver`:
    //
    // * `PositivityScan` over cell states — the same predicate the withheld
    //   point's harness used, so a failure here is the *same* failure.
    // * `scan_face_positivity` over reconstructed FACE states — the event
    //   itself, one reconstruction earlier, with the stencil attached. A run can
    //   trip this and not the first, which is exactly the diagnostic the
    //   withheld point lacked.
    //
    // Both are completed-step only (`rk_stage` is back at `First`): the
    // Shu–Osher intermediate stages are convex combinations the scheme claims
    // nothing about individually.
    let t_ft = LX / u_inf;
    let t_start = Instant::now();
    let mut scan = PositivityScan::new();
    let mut cell_violation: Option<field_efvm_solver::Violation> = None;
    let mut face_violation: Option<FaceViolation> = None;
    // Initialised and then unconditionally overwritten on the first iteration;
    // the initialisers exist so the loop's `break` arms all have a value to fall
    // out with.
    #[allow(unused_assignments)]
    let (mut stop_reason, mut steps_done, mut sim_time) = ("max_flow_through", 0u64, 0.0f64);

    loop {
        for _ in 0..3 {
            app.run();
        }
        let (step, time) = {
            let ss = app.get_resource_ref::<SolverState>().unwrap();
            (ss.step, ss.time)
        };
        steps_done = step;
        sim_time = time;

        {
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let s = reg.get::<CfdState>().unwrap();
            if face_violation.is_none() {
                face_violation =
                    scan_face_positivity(&*mesh, &s, &eos, case.limiter, recon, step, time);
            }
            if field_efvm_solver::scan_positivity(&*mesh, &s, &eos, step, time, &mut scan)
                && cell_violation.is_none()
            {
                cell_violation = scan.violation().copied();
            }
        }

        if cell_violation.is_some() {
            stop_reason = "nonphysical";
            break;
        }
        if t_start.elapsed().as_secs_f64() >= case.max_secs {
            stop_reason = "wall_clock_cap";
            break;
        }
        if time >= case.max_ft * t_ft {
            stop_reason = "max_flow_through";
            break;
        }
        if step % 500 == 0 {
            println!(
                "    step {step:7}  t = {:.4e} s ({:.2} ft)  min rho = {:.4e}  min p = {:.4e}  \
                 [{:.0} s]",
                time,
                time / t_ft,
                scan.min_rho(),
                scan.min_p(),
                t_start.elapsed().as_secs_f64()
            );
        }
    }
    let wall_secs = t_start.elapsed().as_secs_f64();
    println!(
        "  stop_reason = {stop_reason}  steps = {steps_done}  flow_throughs = {:.4}  \
         wall = {wall_secs:.1} s",
        sim_time / t_ft
    );

    // ── clip activity, if the clip is on ────────────────────────────────────
    let (clipped_cells, min_theta) = if recon.clip.enabled {
        match app.get_resource_ref::<field_efvm_solver::ReconScratch>() {
            Some(sc) => (sc.clipped_cells as i64, sc.min_theta),
            None => (-1, f64::NAN),
        }
    } else {
        (-1, f64::NAN)
    };

    // ── L1 against the exact field ──────────────────────────────────────────
    //
    // Only meaningful on a run that stayed physical: a non-physical field has
    // NaN/negative cells, and an L1 built over them is a number about nothing.
    // Recorded as null with the reason rather than as a large value.
    let l1 = if stop_reason == "nonphysical" {
        None
    } else {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let s = reg.get::<CfdState>().unwrap();
        let [ni, nj, nk] = mesh.dims();
        let (mut sp, mut sr, mut sm) = (0.0, 0.0, 0.0);
        let (mut ep, mut er, mut em) = (0.0, 0.0, 0.0);
        let mut ds_max: f64 = 0.0;
        let mut cells = 0usize;
        let cv = R_GAS / (GAMMA - 1.0);
        let _ = cv;
        for k in 0..nk {
            for j in J_SKIP..nj {
                for i in 0..ni {
                    let c = mesh.idx(i, j, k);
                    let x = mesh.cell_centroid(c);
                    let r = (x[0] * x[0] + x[1] * x[1]).sqrt();
                    if !(R_LO * LX..=R_HI * LX).contains(&r) {
                        continue;
                    }
                    let phi = x[1].atan2(x[0]);
                    let ex = exact::state_on_ray(&fan, phi);
                    let u = &s.u[c];
                    let w = eos.cons_to_prim(u);
                    let a = (GAMMA * w.p / w.rho).sqrt();
                    let m = (w.u * w.u + w.v * w.v + w.w * w.w).sqrt() / a;
                    let (pm_, rm, mm) = (w.p / P_INF, w.rho / RHO_INF, m);
                    sp += (pm_ - ex.p_over_p1).abs();
                    sr += (rm - ex.rho_over_rho1).abs();
                    sm += (mm - ex.m).abs();
                    ep += ex.p_over_p1.abs();
                    er += ex.rho_over_rho1.abs();
                    em += ex.m.abs();
                    // Δs/c_v = ln(p/p1) - γ ln(ρ/ρ1); exactly zero in the exact fan.
                    let ds = (pm_).ln() - GAMMA * (rm).ln();
                    if ds.is_finite() {
                        ds_max = ds_max.max(ds.abs());
                    }
                    cells += 1;
                }
            }
        }
        assert!(cells > 0, "the measurement annulus is empty -- geometry bug, not a result");
        Some(L1 { cells, p: sp / ep, rho: sr / er, mach: sm / em, ds_max })
    };

    // ── write the record ────────────────────────────────────────────────────
    std::fs::create_dir_all(&case.out_dir).expect("create out dir");
    let path = format!("{}/{}__{}.json", case.out_dir, case.label, case.option);
    let mut out = String::new();
    out.push_str("{\n");
    out.push_str("  \"schema\": \"bench_expansion_positivity/1\",\n");
    out.push_str(&format!("  \"label\": \"{}\",\n", case.label));
    out.push_str(&format!("  \"option\": \"{}\",\n", case.option));
    out.push_str(&format!("  \"recon_vars\": \"{}\",\n", recon.vars.name()));
    out.push_str(&format!("  \"clip_enabled\": {},\n", recon.clip.enabled));
    out.push_str(&format!("  \"clip_rho_frac\": {},\n", json_num(recon.clip.rho_frac)));
    out.push_str(&format!("  \"clip_p_frac\": {},\n", json_num(recon.clip.p_frac)));
    out.push_str(&format!("  \"limiter\": \"{:?}\",\n", case.limiter));
    out.push_str(&format!(
        "  \"host\": \"{}\",\n  \"arch\": \"{}\",\n",
        std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "unknown".into()),
        std::env::consts::ARCH
    ));
    out.push_str(&format!("  \"mach\": {},\n", json_num(case.mach)));
    out.push_str(&format!("  \"theta_deg\": {},\n", json_num(case.theta_deg)));
    out.push_str(&format!("  \"nx\": {},\n  \"ny\": {},\n", case.nx, ny));
    out.push_str(&format!("  \"cfl\": {},\n", json_num(case.cfl)));
    out.push_str(&format!("  \"max_ft\": {},\n", json_num(case.max_ft)));
    out.push_str(&format!("  \"max_secs\": {},\n", json_num(case.max_secs)));
    out.push_str("  \"exact\": {\n");
    out.push_str(&format!("    \"m2\": {},\n", json_num(fan.m2)));
    out.push_str(&format!("    \"p2_over_p1\": {},\n", json_num(fan.p2_over_p1)));
    out.push_str(&format!("    \"rho2_over_rho1\": {},\n", json_num(fan.rho2_over_rho1)));
    out.push_str(&format!("    \"pressure_ratio\": {},\n", json_num(fan.pressure_ratio())));
    out.push_str(&format!("    \"density_ratio\": {},\n", json_num(1.0 / fan.rho2_over_rho1)));
    out.push_str(&format!("    \"fan_width_deg\": {}\n", json_num(fan.width().to_degrees())));
    out.push_str("  },\n");
    out.push_str("  \"run\": {\n");
    out.push_str(&format!("    \"stop_reason\": \"{stop_reason}\",\n"));
    out.push_str(&format!("    \"completed\": {},\n", stop_reason != "nonphysical"));
    out.push_str(&format!("    \"steps\": {steps_done},\n"));
    out.push_str(&format!("    \"sim_time\": {},\n", json_num(sim_time)));
    out.push_str(&format!("    \"flow_throughs\": {},\n", json_num(sim_time / t_ft)));
    out.push_str(&format!("    \"min_rho\": {},\n", json_num(scan.min_rho())));
    out.push_str(&format!("    \"min_p\": {},\n", json_num(scan.min_p())));
    out.push_str(&format!("    \"clipped_cells_last_substep\": {clipped_cells},\n"));
    out.push_str(&format!("    \"min_theta_last_substep\": {},\n", json_num(min_theta)));
    out.push_str(&format!("    \"wall_secs\": {}\n", json_num(wall_secs)));
    out.push_str("  },\n");

    out.push_str("  \"cell_violation\": ");
    match &cell_violation {
        None => out.push_str("null,\n"),
        Some(v) => {
            out.push_str(&format!(
                "{{\n    \"step\": {}, \"time\": {}, \"cell\": {}, \"ijk\": [{}, {}, {}],\n    \
                 \"x\": [{}, {}, {}],\n    \"rho\": {}, \"p\": {}, \"vel\": [{}, {}, {}]\n  }},\n",
                v.step,
                json_num(v.time),
                v.cell,
                v.ijk[0],
                v.ijk[1],
                v.ijk[2],
                json_num(v.x[0]),
                json_num(v.x[1]),
                json_num(v.x[2]),
                json_num(v.rho),
                json_num(v.p),
                json_num(v.vel[0]),
                json_num(v.vel[1]),
                json_num(v.vel[2])
            ));
        }
    }

    out.push_str("  \"face_violation\": ");
    match &face_violation {
        None => out.push_str("null,\n"),
        Some(v) => {
            out.push_str(&format!(
                "{{\n    \"step\": {}, \"time\": {}, \"cell\": {},\n    \
                 \"x\": [{}, {}, {}],\n    \"axis\": {}, \"side\": {},\n    \
                 \"rho_face\": {}, \"p_face\": {},\n    \"stencil\": {{\n      \
                 \"u\": {},\n      \"minus\": [{}, {}, {}],\n      \"plus\": [{}, {}, {}]\n    \
                 }}\n  }},\n",
                v.step,
                json_num(v.time),
                v.cell,
                json_num(v.x[0]),
                json_num(v.x[1]),
                json_num(v.x[2]),
                v.axis,
                v.side,
                json_num(v.rho_face),
                json_num(v.p_face),
                cons_json(&v.stencil.u),
                opt_cons_json(&v.stencil.minus[0]),
                opt_cons_json(&v.stencil.minus[1]),
                opt_cons_json(&v.stencil.minus[2]),
                opt_cons_json(&v.stencil.plus[0]),
                opt_cons_json(&v.stencil.plus[1]),
                opt_cons_json(&v.stencil.plus[2]),
            ));
            // The same stencil as a Rust literal, so the unit test that pins the
            // fix can quote the measurement rather than a retyped copy of it.
            println!("  --- recorded failing stencil, as a Rust literal ---");
            println!("  // step {} cell {} axis {} side {}", v.step, v.cell, v.axis, v.side);
            println!("  // reconstructed face state: rho = {:.6e}, p = {:.6e}", v.rho_face, v.p_face);
            println!("  let u_cell = {};", cons_literal(&v.stencil.u));
            for axis in 0..3 {
                if let Some(u) = v.stencil.minus[axis] {
                    println!("  let minus{axis} = {};", cons_literal(&u));
                }
                if let Some(u) = v.stencil.plus[axis] {
                    println!("  let plus{axis} = {};", cons_literal(&u));
                }
            }
        }
    }

    out.push_str("  \"l1\": ");
    match &l1 {
        None => out.push_str(
            "null,\n  \"l1_null_reason\": \"run went non-physical; an L1 over NaN/negative cells \
             measures nothing\"\n",
        ),
        Some(e) => out.push_str(&format!(
            "{{\n    \"cells\": {}, \"p\": {}, \"rho\": {}, \"mach\": {}, \"ds_cv_max\": {}\n  }},\n  \
             \"l1_null_reason\": null\n",
            e.cells,
            json_num(e.p),
            json_num(e.rho),
            json_num(e.mach),
            json_num(e.ds_max)
        )),
    }
    out.push_str("}\n");
    std::fs::write(&path, out).expect("write result");

    if let Some(e) = &l1 {
        println!(
            "  L1/|exact|: p = {:.4e}  rho = {:.4e}  M = {:.4e}  (|ds/cv| max {:.3e}, {} cells)",
            e.p, e.rho, e.mach, e.ds_max, e.cells
        );
    }
    if let Some(v) = &cell_violation {
        println!(
            "  FIRST CELL VIOLATION: step {} cell {} ijk {:?} rho = {:.6e} p = {:.6e}",
            v.step, v.cell, v.ijk, v.rho, v.p
        );
    }
    if let Some(v) = &face_violation {
        println!(
            "  FIRST FACE VIOLATION: step {} cell {} axis {} side {} rho_face = {:.6e} \
             p_face = {:.6e}",
            v.step, v.cell, v.axis, v.side, v.rho_face, v.p_face
        );
    }
    println!("  wrote {path}");

    // Exit code carries the verdict for this one (case, option): non-zero when
    // the run did not survive. The sweep judges the matrix; this is so a single
    // invocation is usable in a shell loop without parsing JSON.
    if stop_reason == "nonphysical" {
        std::process::exit(2);
    }
}
