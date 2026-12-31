//! DEMO (not a validation): the classic Sod shock tube, run end-to-end on the
//! FIELD substrate and printed as a 1-D density/velocity/pressure profile.
//!
//! This example is intentionally a visual/smoke demo: it writes
//! `examples/sod_shock_tube/out/sod_shock_tube.vtk` and prints sampled states,
//! but it does not compare against an exact Riemann solution or exit with a
//! PASS/FAIL verdict.
//!
//! Since the `field_efvm_riemann::exact` harvest it prints the **exact** Riemann
//! solution beside the numerical one — the same reference
//! `crates/field_efvm_solver/tests/sod_exact_convergence.rs` and
//! `examples/bench_riemann_suite` gate against, which makes this demo the
//! cheapest possible eyeball check on it: the exact profile is the smooth
//! fan / flat star region / sharp jumps a reader already knows, and the
//! numerical one should smear them and nothing else. Still no PASS/FAIL here;
//! see those two for the gates.
//!
//! It also says, since the `field_efvm_diag` harvest, **where the waves are**, with the
//! same 1-D locator `bench_blast_waves` gates on. That is the cheapest possible
//! smoke test of the locator against a profile a reader can check by eye: the
//! rarefaction is smooth and must NOT be reported as a discontinuity, while the
//! contact and the shock must be, in that order, both moving right. The locator
//! is run here, not gated — see `bench_blast_waves` for the gated use.
//!
//! `cargo run -p dev_field_efvm --example sod_shock_tube`

use field_efvm_diag::{detect_features, locate_front, measure_subcell_noise, FrontRule, ProbeProfile,
    ProbeShape, Row, ScaleJumpRule, SearchWindow};
use field_efvm_riemann::exact::{RiemannProblem, State};
use field_efvm_solver::SolverState;
use field_efvm_state::CfdState;
use test_cfd::prelude::*;

fn main() {
    println!("DEMO (not a validation): Sod shock tube profile; no PASS/FAIL gate");

    let eos = IdealGas::air();
    // Sod's classic left/right states (quiescent, p & rho jump at x = 0.5).
    let left = eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 100_000.0, 348.4));
    let right = eos.prim_to_cons(&PrimVar::new(0.125, 0.0, 0.0, 0.0, 10_000.0, 278.7));
    let init = move |x: Vec3| if x[0] < 0.5 { left } else { right };

    // A thin 1-D tube: slip walls on the transverse faces, transmissive x-ends.
    let mesh = UniformMeshConfig {
        nx: 100,
        ny: 1,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 0.01, 0.01],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh }).add_plugins(
        CfdDefaultPlugins::new(init)
            .hllc()
            .rk3()
            .boundary(bcs)
            .config(SolverConfig {
                cfl: 0.4,
                fixed_dt: None,
                viscous: false,
            }),
    );
    app.prepare();

    let n_steps = 60usize;
    for _ in 0..(3 * n_steps) {
        app.run(); // one substep per iteration; 3 substeps = one RK3 step
    }

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let ss = app.get_resource_ref::<SolverState>().unwrap();

    println!(
        "Sod shock tube — {} RK3 steps, t = {:.5e} s",
        ss.step, ss.time
    );
    // The exact solution at the time the run actually reached, from the shared
    // reference in `field_efvm_riemann::exact` (Toro Ch. 4). Not a gate: printed
    // side by side so the smearing is visible.
    let exact = RiemannProblem {
        gamma: eos.gamma,
        left: State::new(1.0, 0.0, 100_000.0),
        right: State::new(0.125, 0.0, 10_000.0),
        x0: 0.5,
        t_out: ss.time,
        domain_lo: 0.0,
        domain_hi: 1.0,
    };
    let star = exact.star();
    println!(
        "exact star state: p* = {:.1} Pa, u* = {:.2} m/s  (Toro Ch. 4, field_efvm_riemann::exact)",
        star.p, star.u
    );
    println!("   x      rho       u        p   |   rho_ex     u_ex      p_ex");
    let [ni, _, _] = mesh.dims();
    for i in (0..ni).step_by(4) {
        let c = mesh.idx(i, 0, 0);
        let p = eos.cons_to_prim(&state.u[c]);
        let x = mesh.cell_centroid(c)[0];
        let e = exact.sample(&star, (x - exact.x0) / ss.time);
        println!(
            "{:5.3}  {:7.4}  {:8.2}  {:9.0}  |  {:7.4}  {:8.2}  {:9.0}",
            x, p.rho, p.u, p.p, e.rho, e.u, e.p
        );
    }
    // Where the exact waves sit at this time, left to right.
    print!("exact waves:");
    for w in exact.waves(&star, ss.time) {
        print!(" {:?}@{:.4}", w.kind, w.x);
    }
    println!();

    // ── Where are the waves? (field_efvm_diag, the same locator bench_blast_waves
    //    gates on) ──────────────────────────────────────────────────────────
    //
    // The thresholds are declared in this problem's own units and were chosen
    // from the profile this demo produces, not fitted to a wanted answer: run it
    // with `--dump-profile` to print the 100-cell density profile and check.
    // `w_phys = 0.03` is three cells of the N = 100 grid; `j_min = 0.04 kg/m^3`
    // and `s_min = 0.20` sit on a wide plateau — every `j_min` in [0.02, 0.08]
    // and every `s_min` in [0.08, 0.40] gives the same two features at the same
    // positions, which is what makes them a choice rather than a fit.
    //
    // Two features, not three. At 60 RK3 steps the rarefaction fan has not yet
    // separated from the contact, so the first feature is that combined
    // structure (its median left state, 0.91, is still inside the fan) and the
    // second is the shock. Both are jumps DOWN in density, because scanning in
    // +x crosses each wave from its high-density side. A third feature appears
    // at `w_phys = 0.02` and below, which is the detector resolving the contact
    // out of the fan — reported here rather than gated, since this file is a
    // demo and there is no published position to compare against.
    const W_PHYS: f64 = 0.03;
    const J_MIN: f64 = 0.04;
    const S_MIN: f64 = 0.20;
    let xs: Vec<f64> = (0..ni).map(|i| mesh.cell_centroid(mesh.idx(i, 0, 0))[0]).collect();
    let rho: Vec<f64> = (0..ni).map(|i| state.u[mesh.idx(i, 0, 0)].rho).collect();
    let dx = (xs[ni - 1] - xs[0]) / (ni - 1) as f64;

    println!(
        "\n1-D features (field_efvm_diag::detect_features, w_phys = {W_PHYS}, \
         j_min = {J_MIN}, s_min = {S_MIN}):"
    );
    let feats = detect_features(&xs, &rho, &ScaleJumpRule::new(W_PHYS, J_MIN, S_MIN));
    if feats.is_empty() {
        println!("   none — the profile is still smooth at this step count");
    }
    // `--dump-profile` prints the raw profile so the thresholds above can be
    // re-derived from data rather than trusted.
    if std::env::args().any(|a| a == "--dump-profile") {
        println!("x,rho");
        for i in 0..ni {
            println!("{:.6},{:.9}", xs[i], rho[i]);
        }
    }
    for f in &feats {
        let kind = if f.jump > 0.0 { "jump up  " } else { "jump down" };
        println!(
            "   x = {:6.4}  {kind}  rho {:6.4} -> {:6.4}  (Delta rho = {:+7.4})",
            f.x, f.left, f.right, f.jump
        );
    }

    // The 2-D row-wise front locator on the same row, for the strongest density
    // gradient. The floor is a quarter of the largest central-difference
    // gradient actually present, so a smooth profile would report nothing.
    let g_peak = (1..ni - 1)
        .map(|i| (rho[i + 1] - rho[i - 1]).abs() / (2.0 * dx))
        .fold(0.0f64, f64::max);
    let rule = FrontRule::GradientMax { g_min: 0.25 * g_peak };
    match locate_front(Row::new(&xs, &rho, dx), &SearchWindow::unbounded(), &rule) {
        Some(h) => println!(
            "\nstrongest density front (field_efvm_diag::locate_front, GradientMax): \
             x = {:.5} (cell centre {:.5}, sub-cell shift {:+.3} cell, \
             |drho/dx| = {:.3})",
            h.x, h.x_cell, h.subcell_shift, h.strength
        ),
        None => println!("\nno density front above the floor"),
    }
    // What that position is worth. The quantisation is a property of the rule
    // and the front width, not of this run, so it is measured rather than
    // guessed: a Sod shock at N = 100 is captured in about two cells.
    // NOTE the g_min of 0: `measure_subcell_noise` probes with a unit jump on a
    // unit grid, so a floor in this problem's physical units (rho ~ 1, dx ~ 0.01)
    // would reject every probe phase and the statistics would come back NaN. The
    // floor is irrelevant to the quantisation anyway — it decides whether a front
    // is reported, not where.
    let q = measure_subcell_noise(
        &FrontRule::GradientMax { g_min: 0.0 },
        &ProbeProfile::unit(ProbeShape::Tanh { width_cells: 2.0 }),
        128,
        64,
    );
    println!(
        "   locator quantisation on a 2-cell front: {:.4} cells worst case \
         ({:.4} cells = {:.2e} m at this dx)",
        q.max_abs_cells,
        q.rms_cells,
        q.max_abs_cells * dx
    );

    // Artifacts go under the case's own `out/` directory (gitignored) rather
    // than the repo root, so running the demo never dirties the tree. Paths are
    // relative to the workspace root, which is where `cargo run` starts.
    const OUT_DIR: &str = "examples/sod_shock_tube/out";
    const OUT_VTK: &str = "examples/sod_shock_tube/out/sod_shock_tube.vtk";
    match std::fs::create_dir_all(OUT_DIR).and_then(|()| write_vtk(OUT_VTK, &*mesh, &state, &eos)) {
        Ok(()) => println!("\nwrote {OUT_VTK}"),
        Err(e) => eprintln!("\nfailed to write VTK: {e}"),
    }
}
