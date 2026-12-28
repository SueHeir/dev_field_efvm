//! **Gate 2 — supersonic flow over a circular cone vs the Taylor–Maccoll ODE.**
//!
//! This is the gate that pins the *coefficient* of the axisymmetric formulation.
//! Gate 1 (`bench_axisym_freestream`) shows a uniform state is preserved, which
//! any source term of the form `λ p/r` with `λ = 1` would do once the metrics are
//! exact — but a uniform state cannot tell you whether the three-dimensional
//! relieving effect has the right strength. Conical flow can: at the same
//! half-angle and Mach number, a cone has a measurably weaker shock and a
//! measurably lower surface pressure than a 2-D wedge, and the entire difference
//! is the `cot θ` term in the Taylor–Maccoll equation — the spherical-divergence
//! term whose finite-volume image is the cylindrical face area and the `p/r`
//! source. Run this with the hoop source removed and the surface pressure moves
//! to the wedge value.
//!
//! Evidence tier: **validation** — against the Taylor–Maccoll ODE, integrated
//! independently of the solver (`taylor_maccoll.rs` in this directory), from the
//! textbook equations with the citation in that file. The ODE integration is
//! itself checked before use (`--self-check`): RK4 step-size convergence, the
//! `θ_c → 0` Mach-angle limit, and the cone-below-wedge inequality for all nine
//! `(M, θ_c)` pairs.
//!
//! # Why the cone is a body-fitted wall and not an immersed boundary
//!
//! The cone surface is a straight ray from the origin at angle `θ_c`; the
//! symmetry axis is another at `0`. A Cartesian r–z grid can align with one but
//! not both. Staircasing the cone into an immersed boundary would cap the
//! observed order of accuracy at ~1 regardless of how good the r–z operator is,
//! and the thing under test here *is* the r–z operator. So the grid is **sheared**
//! instead (`field_efvm_axisym::AxisymmetricMesh` with `shear = tan θ_c`): the logical
//! line `y = 0` is exactly the cone surface, the wall is a slip wall with an
//! oriented normal, and the axis is simply outside the fluid domain — which it
//! genuinely is, for a cone. Gate 1 runs the axis row; this gate runs the
//! non-grid-aligned face normals.
//!
//! # Set-up
//!
//! Perfect gas, `γ = 1.4`, inviscid. Apex at the origin, domain `z ∈ [0, L]`
//! with `L = 1`. The outer boundary is the logical line `y = H`, i.e. the ray
//! `r = H + z tan θ_c`, with `H = margin · L (tan β − tan θ_c)` and
//! `margin = 1.5` taken from the *reference* `β`. That places the entire outer
//! boundary **upstream of the shock**, so it is a free-stream supersonic inflow
//! with no shock crossing it — the one boundary-condition subtlety a sheared
//! cone domain has, resolved by geometry rather than by extrapolation.
//!
//! Logical cells are square (`Δx = Δy`), so the physical cells are
//! parallelograms of area `Δ²` and the slanted side has length `Δ/cos θ_c`.
//! `--nr` sets the radial count; the axial count follows.
//!
//! Free stream is non-dimensionalised so `a∞ = 1`: `ρ∞ = 1`, `p∞ = 1/γ`,
//! `u_z∞ = M∞`, `u_r∞ = 0`.
//!
//! # Measurements, in the self-similar band `z/L ∈ [0.5, 0.9]`
//!
//! Conical flow is self-similar: every quantity depends only on the polar angle
//! `θ = atan(r/z)`. That is exploited three ways.
//!
//! * **Surface pressure.** The first interior row sits a half-cell off the wall,
//!   where the exact pressure is *not* the wall value (conical flow has a radial
//!   pressure gradient). So the comparison is made at each cell's own `θ`:
//!   `E_p = mean over the band of (p_num/p_exact(θ_cell) − 1)`. The wall value
//!   `p_w/p∞ = p_exact(θ_c)` is reported too, but the gate is on the matched-`θ`
//!   ratio, which is free of the half-cell offset bias.
//! * **Shock angle.** For each axial column in the band, the radial density
//!   profile is run through `field_efvm_diag::detect_features` (the shared sub-cell
//!   locator, so this benchmark does not invent its own rule); the outermost
//!   feature is the shock at radius `r_s`, giving `β_i = atan(r_s/z_i)`. The
//!   reported `β` is the mean over columns and the spread is reported as its
//!   uncertainty.
//! * **Field error and observed order.** `L1 = mean |p_num − p_exact(θ)| / p∞`
//!   over all band cells with `θ_c ≤ θ ≤ β`, and `L1_smooth`, the same with the
//!   cells within `±3` cell-widths of the captured shock excluded. A grid ladder
//!   reports `log₂(L1(h)/L1(h/2))` for both.
//!
//! # Pass band (fixed before running)
//!
//! At the finest grid of each `(M, θ_c)` case:
//!
//! * **P1 surface pressure:** `|E_p| ≤ 0.02` (2 %).
//! * **P2 shock angle:** `|β_num − β_ref| ≤ 0.5°`.
//! * **P3 observed order** on `L1_smooth` across the ladder: reported, and gated
//!   only weakly at `≥ 0.8` — a shock-capturing scheme on a grid the shock is
//!   not aligned with converges at first order in the shock's own neighbourhood
//!   and that error pollutes the smooth region, so demanding 2 would be
//!   demanding something the method does not claim.
//! * A non-finite or non-positive state anywhere is an automatic FAIL.
//! * A run stopped by the wall-clock cap is never a PASS; it reports
//!   `stop_reason = wall_clock` and the gate is WITHHELD.
//!
//! # Honest weaknesses
//!
//! * The sheared grid is uniform in `(x, y)`, so the cells near the apex are the
//!   same size as those at the outflow while the flow features there are `L/z`
//!   times finer. The apex is a genuine singularity of conical flow and is never
//!   resolved; this is why every measurement is restricted to `z/L ∈ [0.5, 0.9]`
//!   and why `L1` is reported in that band only.
//! * Inviscid. A real cone has a boundary layer which raises the surface
//!   pressure slightly through displacement; the comparison is with the inviscid
//!   ODE, so this is consistent, but it is not a comparison with experiment.
//! * The reference is an ODE this repository integrates. It is checked against
//!   its own analytic limits and against the wedge inequality, not against
//!   Sims' NASA SP-3004 tables, which are not in the local literature drop.
//!   A table cross-check is the obvious strengthening and is recorded as a
//!   follow-up.
//!
//! Run:
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_axisym_cone -- --self-check
//! cargo run --release -p dev_field_efvm --bin bench_axisym_cone -- \
//!     --mach 4 --theta-deg 20 --nr 80 --flux muscl_hllc --json out/m4_t20_n80.json
//! ```

#[path = "taylor_maccoll.rs"]
mod taylor_maccoll;

use field_efvm_axisym::{
    AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricMetrics, AxisymmetricSolverPlugin, SlipWallOriented,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow};
use field_efvm_diag::{detect_features, ScaleJumpRule};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{IdealGasPlugin, IntegratorPlugin, SlopeLimiter, SolverConfig, SolverState};
use field_efvm_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, StructuredMesh,
    UniformMeshConfig,
};
use grass_app::prelude::*;
use std::time::Instant;

const R_GAS: f64 = 287.058;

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

fn main() {
    let gamma = 1.4_f64;

    if flag("--self-check") {
        println!("# Taylor-Maccoll reference solver self-check (gamma = {gamma})");
        println!("# reference: Taylor & Maccoll, Proc. Roy. Soc. A 139(838):278-311 (1933),");
        println!("#            doi:10.1098/rspa.1933.0017; procedure per Anderson, Modern");
        println!("#            Compressible Flow 3rd ed. sec. 10.4 (shock relations sec. 4.3/4.4)");
        let (lines, ok) = taylor_maccoll::self_check(gamma);
        for l in &lines {
            println!("{l}");
        }
        println!("# SELF-CHECK: {}", if ok { "PASS" } else { "FAIL" });
        if !ok {
            std::process::exit(1);
        }
        return;
    }

    let mach: f64 = arg("--mach", "4").parse().expect("--mach");
    let theta_deg: f64 = arg("--theta-deg", "20").parse().expect("--theta-deg");
    let nr: usize = arg("--nr", "40").parse().expect("--nr");
    let scheme = arg("--flux", "muscl_hllc");
    let flowthroughs: f64 = arg("--flowthroughs", "6").parse().expect("--flowthroughs");
    let max_seconds: f64 = arg("--max-seconds", "900").parse().expect("--max-seconds");
    let margin: f64 = arg("--margin", "1.5").parse().expect("--margin");
    let band_p: f64 = arg("--band-p", "0.02").parse().expect("--band-p");
    let band_beta_deg: f64 = arg("--band-beta-deg", "0.5").parse().expect("--band-beta-deg");
    let json_path = arg("--json", "");
    let hoop: bool = !flag("--no-hoop");

    let theta_c = theta_deg.to_radians();
    let tm = taylor_maccoll::solve_cone(mach, theta_c, gamma)
        .unwrap_or_else(|| panic!("no attached conical solution at M={mach}, theta_c={theta_deg}"));

    // ── Geometry ────────────────────────────────────────────────────────────
    let l_axial = 1.0_f64;
    let shear = theta_c.tan();
    let h_outer = margin * l_axial * (tm.beta.tan() - shear);
    let d = h_outer / nr as f64; // logical cell size, square in (x, y)
    let nx = ((l_axial / d).round() as usize).max(8);
    let n_cells = nx * nr;

    // ── Free stream, a_inf = 1 ──────────────────────────────────────────────
    let rho_inf = 1.0_f64;
    let p_inf = 1.0 / gamma;
    let a_inf = (gamma * p_inf / rho_inf).sqrt();
    let u_inf = mach * a_inf;
    let eos = IdealGas::air();
    let fs = eos.prim_to_cons(&PrimVar::new(
        rho_inf,
        u_inf,
        0.0,
        0.0,
        p_inf,
        p_inf / (rho_inf * R_GAS),
    ));

    println!("# Gate 2: Taylor-Maccoll cone in r-z");
    println!("# evidence tier: VALIDATION (Taylor-Maccoll ODE, integrated independently)");
    println!("# reference: Taylor & Maccoll 1933, doi:10.1098/rspa.1933.0017; Anderson, Modern");
    println!("#            Compressible Flow 3rd ed. sec. 10.4");
    println!("# M_inf = {mach}  theta_c = {theta_deg} deg  gamma = {gamma}  inviscid  flux = {scheme}");
    println!("# hoop source: {}", if hoop { "ON" } else { "OFF (control run)" });
    println!(
        "# reference: beta = {:.4} deg  p_w/p_inf = {:.6}  M_w = {:.4}  Cp_w = {:.6}",
        tm.beta.to_degrees(),
        tm.p_wall_over_p1,
        tm.m_wall,
        tm.cp_wall
    );
    println!(
        "# grid: {nx} x {nr} = {n_cells} cells   logical d = {d:.6}   H_outer = {h_outer:.6}  \
         shear = {shear:.6}"
    );
    println!("# PASS BAND: |E_p| <= {band_p}, |beta_num - beta_ref| <= {band_beta_deg} deg");

    let cfg = UniformMeshConfig {
        nx,
        ny: nr,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [l_axial, h_outer, d],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    let bcs = BoundaryRegistry::default()
        // Upstream of the apex: free stream.
        .with(BoundarySide::XLo, SupersonicInflow { rho: rho_inf, u: u_inf, v: 0.0, w: 0.0, p: p_inf })
        .with(BoundarySide::XHi, SupersonicOutflow)
        // The cone surface, whose physical normal is not a grid axis.
        .with(BoundarySide::YLo, SlipWallOriented::cone_surface(theta_c))
        // Entirely upstream of the shock by construction of H_outer.
        .with(BoundarySide::YHi, SupersonicInflow { rho: rho_inf, u: u_inf, v: 0.0, w: 0.0, p: p_inf })
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin { config: cfg, shear })
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_| fs))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(bcs));
    match scheme.as_str() {
        "hllc" => {
            app.add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc());
        }
        "rusanov" => {
            app.add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::rusanov());
        }
        "muscl_hllc" => {
            app.add_plugins(
                AxisymFluxPlugin::<AxisymmetricMesh>::hllc()
                    .with_muscl(SlopeLimiter::MonotonizedCentral),
            );
        }
        "muscl_hllc_minmod" => {
            app.add_plugins(
                AxisymFluxPlugin::<AxisymmetricMesh>::hllc().with_muscl(SlopeLimiter::Minmod),
            );
        }
        other => panic!("--flux must be rusanov|hllc|muscl_hllc|muscl_hllc_minmod, got {other}"),
    }
    let cfg_solver = SolverConfig {
        cfl: 0.4,
        fixed_dt: None,
        viscous: false,
    };
    app.add_plugins(IntegratorPlugin::rk3());
    let solver = AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(cfg_solver);
    // `--no-hoop` is a deliberately wrong control run: same grid, same scheme,
    // no `p/r` term. Its surface pressure should move toward the 2-D wedge value.
    app.add_plugins(if hoop { solver } else { solver.without_hoop_source() });
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    // ── March to steady state ───────────────────────────────────────────────
    let t_end = flowthroughs * l_axial / u_inf;
    let t0 = Instant::now();
    let mut stop_reason = "time_reached";
    let mut resid: Vec<(u64, f64)> = Vec::new();
    let mut rho_prev: Vec<f64> = Vec::new();
    loop {
        let (t, step) = {
            let s = app.get_resource_ref::<SolverState>().unwrap();
            (s.time, s.step)
        };
        if field_efvm_solver::unusable_state(&app).is_some() {
            stop_reason = "nonphysical";
            break;
        }
        if t >= t_end {
            break;
        }
        if t0.elapsed().as_secs_f64() >= max_seconds {
            stop_reason = "wall_clock";
            println!(
                "# HARD WALL CLOCK at {:.1}s, t = {t:.5} of {t_end:.5} ({step} steps)",
                t0.elapsed().as_secs_f64()
            );
            break;
        }
        app.run();
        let now = app.get_resource_ref::<SolverState>().unwrap().step;
        if now != step && now.is_multiple_of(200) {
            let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
            let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
            let st = reg.get::<CfdState>().unwrap();
            let [ni, nj, _] = mesh.dims();
            let mut cur = Vec::with_capacity(ni * nj);
            for i in 0..ni {
                for j in 0..nj {
                    cur.push(st.u[mesh.idx(i, j, 0)].rho);
                }
            }
            if rho_prev.len() == cur.len() {
                let mut s = 0.0;
                for k in 0..cur.len() {
                    let dd = cur[k] - rho_prev[k];
                    s += dd * dd;
                }
                resid.push((now, (s / cur.len() as f64).sqrt()));
            }
            rho_prev = cur;
        }
    }
    let wall_s = t0.elapsed().as_secs_f64();
    let (t_final, steps_done) = {
        let s = app.get_resource_ref::<SolverState>().unwrap();
        (s.time, s.step)
    };

    // ── Diagnose ────────────────────────────────────────────────────────────
    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let st = reg.get::<CfdState>().unwrap();
    let [ni, nj, _] = mesh.dims();

    // Writes the record. `null` stands for a value that was not measured.
    let write_record = |measured: [f64; 7], finite: bool, verdict: &str| {
        if json_path.is_empty() {
            return;
        }
        let num = |v: f64| if v.is_finite() { format!("{v:e}") } else { "null".to_string() };
        let [p_surf_mean, e_p, beta_num, beta_spread, l1_all, l1_smooth, resid_orders] = measured;
        let body = format!(
            "{{\"gate\":\"axisym_cone\",\"mach\":{mach},\"theta_deg\":{theta_deg},\"nr\":{nr},\
             \"nx\":{nx},\"n_cells\":{n_cells},\"d\":{d:e},\"flux\":\"{scheme}\",\"hoop\":{hoop},\
             \"beta_ref_deg\":{:e},\"p_wall_ref\":{:e},\"m_wall_ref\":{:e},\"cp_wall_ref\":{:e},\
             \"p_surf_num\":{},\"e_p\":{},\"beta_num_deg\":{},\
             \"beta_spread_deg\":{},\"l1_all\":{},\"l1_smooth\":{},\
             \"resid_orders\":{},\"steps\":{steps_done},\"t_final\":{t_final:e},\
             \"wall_s\":{wall_s:e},\"stop_reason\":\"{stop_reason}\",\"finite\":{finite},\
             \"band_p\":{band_p:e},\"band_beta_deg\":{band_beta_deg:e},\"verdict\":\"{verdict}\"}}\n",
            tm.beta.to_degrees(),
            tm.p_wall_over_p1,
            tm.m_wall,
            tm.cp_wall,
            num(p_surf_mean),
            num(e_p),
            num(beta_num.to_degrees()),
            num(beta_spread.to_degrees()),
            num(l1_all),
            num(l1_smooth),
            num(resid_orders),
        );
        std::fs::write(&json_path, body).expect("write --json");
        println!("# wrote {json_path}");
    };
    // A lost flow has nothing to measure, and the shock detector needs finite densities.
    let physical = |u: &ConsVar| {
        u.rho > 0.0 && u.rho.is_finite() && u.rho_e.is_finite() && eos.pressure(u) > 0.0
    };
    let owned = || (0..ni).flat_map(|i| (0..nj).map(move |j| (i, j)));
    if field_efvm_solver::unusable_state(&app).is_some()
        || !owned().all(|(i, j)| physical(&st.u[mesh.idx(i, j, 0)]))
    {
        let verdict = "FAIL(nonphysical)";
        write_record([f64::NAN; 7], false, verdict);
        println!("# VERDICT: {verdict} after {steps_done} steps");
        std::process::exit(1);
    }

    let mut finite = true;
    let (z0, z1) = (0.5 * l_axial, 0.9 * l_axial);

    // Per-cell physical (z, r) and theta.
    let phys = |i: usize, j: usize| -> (f64, f64, f64) {
        let c = mesh.idx(i, j, 0);
        let p = mesh.physical_point(mesh.cell_centroid(c));
        (p[0], p[1], p[1].atan2(p[0]))
    };

    // P1: surface-row pressure at matched theta.
    let mut ep_sum = 0.0;
    let mut ep_n = 0usize;
    let mut p_surf_sum = 0.0;
    for i in 0..ni {
        let (z, _, th) = phys(i, 0);
        if z < z0 || z > z1 {
            continue;
        }
        let u = st.u[mesh.idx(i, 0, 0)];
        if !u.rho.is_finite() || u.rho <= 0.0 {
            finite = false;
            continue;
        }
        let p_num = eos.pressure(&u) / p_inf;
        if let Some(p_ex) = tm.pressure_at(th) {
            ep_sum += p_num / p_ex - 1.0;
            ep_n += 1;
        }
        p_surf_sum += p_num;
    }
    let e_p = if ep_n > 0 { ep_sum / ep_n as f64 } else { f64::NAN };
    let p_surf_mean = if ep_n > 0 { p_surf_sum / ep_n as f64 } else { f64::NAN };

    // P2: shock angle from the radial density profile of each column in the band.
    let rule = ScaleJumpRule::new(3.0 * d, 0.05 * rho_inf, 0.05);
    let mut betas: Vec<f64> = Vec::new();
    let mut r_shock_of_col: Vec<(f64, f64)> = Vec::new();
    for i in 0..ni {
        let (z, _, _) = phys(i, 0);
        if z < z0 || z > z1 {
            continue;
        }
        let mut rs = Vec::with_capacity(nj);
        let mut fs_rho = Vec::with_capacity(nj);
        for j in 0..nj {
            let (_, r, _) = phys(i, j);
            rs.push(r);
            fs_rho.push(st.u[mesh.idx(i, j, 0)].rho);
        }
        let feats = detect_features(&rs, &fs_rho, &rule);
        // The shock is the outermost feature (largest r): density falls to the
        // free stream across it.
        if let Some(f) = feats.last() {
            betas.push((f.x / z).atan());
            r_shock_of_col.push((z, f.x));
        }
    }
    let beta_num = if betas.is_empty() {
        f64::NAN
    } else {
        betas.iter().sum::<f64>() / betas.len() as f64
    };
    let beta_spread = if betas.len() > 1 {
        let m = beta_num;
        (betas.iter().map(|b| (b - m) * (b - m)).sum::<f64>() / (betas.len() - 1) as f64).sqrt()
    } else {
        f64::NAN
    };

    // P3: field L1 error over the post-shock band, with and without a 3-cell
    // exclusion zone around the captured shock.
    let (mut l1_all, mut n_all) = (0.0f64, 0usize);
    let (mut l1_sm, mut n_sm) = (0.0f64, 0usize);
    for i in 0..ni {
        let (z, _, _) = phys(i, 0);
        if z < z0 || z > z1 {
            continue;
        }
        let r_s = r_shock_of_col
            .iter()
            .find(|(zz, _)| (*zz - z).abs() < 1e-12)
            .map(|(_, r)| *r);
        for j in 0..nj {
            let (_, r, th) = phys(i, j);
            let u = st.u[mesh.idx(i, j, 0)];
            if !u.rho.is_finite() || u.rho <= 0.0 {
                finite = false;
                continue;
            }
            let Some(p_ex) = tm.pressure_at(th) else { continue };
            let err = (eos.pressure(&u) / p_inf - p_ex).abs();
            l1_all += err;
            n_all += 1;
            if let Some(rsv) = r_s {
                if (r - rsv).abs() > 3.0 * d {
                    l1_sm += err;
                    n_sm += 1;
                }
            }
        }
    }
    let l1_all = if n_all > 0 { l1_all / n_all as f64 } else { f64::NAN };
    let l1_smooth = if n_sm > 0 { l1_sm / n_sm as f64 } else { f64::NAN };

    let resid_orders = if resid.len() >= 2 {
        (resid[0].1 / resid[resid.len() - 1].1).log10()
    } else {
        f64::NAN
    };

    let withheld = stop_reason == "wall_clock";
    let p1 = e_p.abs() <= band_p;
    let p2 = (beta_num - tm.beta).to_degrees().abs() <= band_beta_deg;
    let verdict = if !finite {
        "FAIL(nonphysical)"
    } else if withheld {
        "WITHHELD(wall_clock)"
    } else if p1 && p2 {
        "PASS"
    } else {
        "FAIL"
    };

    println!();
    println!("# t_final = {t_final:.6} of {t_end:.6}   steps = {steps_done}   wall = {wall_s:.1}s  ({stop_reason})");
    println!("# density-residual reduction: {resid_orders:.2} orders over {} samples", resid.len());
    println!(
        "p_surf_num/p_inf   = {p_surf_mean:.6}     (reference at the wall: {:.6})",
        tm.p_wall_over_p1
    );
    println!("E_p (matched theta) = {e_p:+.5}    band +-{band_p}      {}", if p1 { "PASS" } else { "FAIL" });
    println!(
        "beta_num = {:.4} deg (spread {:.4} deg)   beta_ref = {:.4} deg   d = {:+.4} deg   band +-{band_beta_deg}   {}",
        beta_num.to_degrees(),
        beta_spread.to_degrees(),
        tm.beta.to_degrees(),
        (beta_num - tm.beta).to_degrees(),
        if p2 { "PASS" } else { "FAIL" }
    );
    println!("L1(p)/p_inf: all = {l1_all:.6e}  smooth(excl. 3 cells at shock) = {l1_smooth:.6e}");
    println!("# VERDICT: {verdict}");

    write_record([p_surf_mean, e_p, beta_num, beta_spread, l1_all, l1_smooth, resid_orders], finite, verdict);
    if verdict.starts_with("FAIL") {
        std::process::exit(1);
    }
}
