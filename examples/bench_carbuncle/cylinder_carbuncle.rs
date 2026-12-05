//! **Hypersonic cylinder bow-shock carbuncle gate** — a Mach 10 / 15 / 20
//! cylinder on the existing `cfd_ibm` ghost-cell immersed boundary, gated on
//! stagnation-line pressure smoothness and the absence of a carbuncle spike.
//!
//! # Provenance of the test and the diagnostic
//!
//! The reference for this gate is Kitamura, Roe & Ismail, *Evaluation of Euler
//! Fluxes for Hypersonic Flow Computations*, AIAA J. **47**(1):44–53 (2009),
//! `doi:10.2514/1.33735` — the paper that fixed the shock-robustness grading
//! scale now standard in this literature, and the companion of Quirk's duct test
//! (see `bench_carbuncle_quirk`).
//!
//! **Access caveat, stated plainly.** The 2009 paper is paywalled at AIAA. Its
//! green-OA deposit (Deep Blue, `hdl:2027.42/76462`) returned HTTP 403 on
//! 2026-12-05, as did the deposit of the 2010 companion (`hdl:2027.42/83575`).
//! The grading scale and the set-up of the shock-robustness test were therefore
//! taken from **Kitamura's own later author-hosted preprint**, *Assessment of
//! SLAU2 and Other Flux Functions with Slope Limiters in Hypersonic
//! Shock-Interaction Heating* (Computers & Fluids, 2016; preprint at
//! `aero.ynu.ac.jp/Preprint_Kitamura2016CAF_AssessSLAU2.pdf`), §3.1.1, which
//! restates them and attributes them to the 2009 and 2010 papers (its refs [4]
//! and [5]). Quoting that preprint verbatim:
//!
//! > - '2' denotes a stable and symmetric solution with at least three orders of
//! >   (L2-norm of) density residual reduction.
//! > - '1' denotes an asymmetry and/or oscillation of the shock confined within
//! >   two cells of the shock normal direction.
//! > - '0' denotes an unstable solution usually associated with total breakdown of
//! >   the shock ("carbuncle"). The residual stagnated at a significant value.
//!
//! and, on HLLC specifically: *"HLLC behaved like Roe, as expected (but not
//! actually tested thus far)."* That is the published expectation this gate
//! tests. The same preprint records the 2009 test as a 50 × 25-cell "1.5-D"
//! steady normal shock at `M∞ = 6` run for 40 000 steps at `CFL = 0.5`; this
//! example runs the *blunt-body* form of the same question, which is what the
//! `cfd_ibm` cylinder can express and what the entry and plume rungs actually
//! depend on.
//!
//! See `examples/bench_carbuncle/README.md` for the full pass band and the
//! honest statement of what this case does and does not prove.
//!
//! # Set-up
//!
//! Perfect gas, `γ = 1.4`, inviscid (Euler). A cylinder of diameter `D = 1`
//! centred at the origin is immersed in a Cartesian grid by the sharp-interface
//! ghost-cell IBM (`cfd_ibm::CylinderIbmPlugin`). The domain is the **forebody
//! only**: `x ∈ [-1.25, 0]`, so the downstream boundary sits at the cylinder's
//! widest point, where the shock layer is supersonic. The near-wake of a
//! cylinder in inviscid hypersonic flow is a near-vacuum that would dominate the
//! global residual without telling us anything about the bow shock, so it is
//! excluded by construction rather than by post-filtering.
//!
//! The transverse cell count is **odd** and the `y` bounds are offset by `Δx/2`,
//! so one cell row is centred exactly on `y = 0`: that row is the stagnation
//! line, and the grid is mirror-symmetric about it. Any asymmetry in the result
//! is therefore numerical.
//!
//! Freestream is non-dimensionalised so `a∞ = 1`: `ρ∞ = 1`, `p∞ = 1/γ`,
//! `u∞ = M∞`. The solver is inviscid, so temperature never enters.
//!
//! # Gates (fixed before running — see the README)
//!
//! Let `p_t2` be the Rayleigh pitot pressure behind a normal shock at `M∞`.
//!
//! - **C1, stagnation-line pressure smoothness.** Walking from the captured
//!   shock front toward the wall along the stagnation row, pressure must be
//!   non-decreasing. `N = max(−Δp)⁺ / p_t2`. **PASS if `N ≤ 0.02`.**
//! - **C2, absence of a carbuncle spike.** The bow-shock front `x_s(y)` is fitted
//!   with `x = a + b y²` over the *off-nose* band `0.3 ≤ |y|/R ≤ 1`, then
//!   extrapolated into the nose band `|y|/R ≤ 0.3`. The protrusion is
//!   `P = max (fit − x_s) / Δx` over the nose band — positive when the shock
//!   bulges upstream of the smooth bow-shock shape, which is what a carbuncle
//!   does. **PASS if `P ≤ 1.0` cell.**
//! - A non-finite or non-positive state at any point is an automatic FAIL.
//!
//! Reported but **not** gated: Kitamura's three-orders density-residual
//! reduction (reported as orders achieved), the shock-front asymmetry about
//! `y = 0`, and the standoff against the Billig (1967) cylinder correlation
//! `Δ/R = 0.386 exp(4.67/M²)`. The residual criterion is reported rather than
//! gated because a staircased ghost-cell IBM on a Cartesian grid has a
//! geometry-induced residual floor that is not a shock instability; see the
//! README.
//!
//! Run:
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_carbuncle_cylinder -- \
//!     --mach 20 --cells-per-d 40 --flux hllc --out out/cyl_m20_n40_hllc
//! ```

use cfd_boundary::{
    BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicInflow, SupersonicOutflow,
};
use cfd_eos::gasdynamics::{normal_shock_p_ratio, pitot_over_pinf};
use cfd_eos::{Eos, IdealGas};
use cfd_ibm::{Cylinder, CylinderIbmPlugin, GhostCellIbmPlugin};
use cfd_output::{
    capture_movie_frame, finish_movie, fluid_density, DensityResidualMonitor, MovieConfig,
    MovieField, MovieMeta, MovieWriterPlugin,
};
use cfd_solver::{
    FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use cfd_state::{CfdState, PrimVar, SolidMask};
use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use std::time::Instant;

const R_GAS: f64 = 287.058; // matches IdealGas::air()

/// Which spatial scheme to gate.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Scheme {
    Rusanov,
    Hllc,
    MusclHllc,
    /// AUSM+-up (Liou, *JCP* 214:137-170, 2006). Added by the
    /// `cfd-efvm-ausm-plus-up-flux` goal: Kitamura, Shima, Nakamura & Roe
    /// (AIAA J 48(4), 2010) place the AUSM family best and HLLE worst for
    /// hypersonic wall heating, so this is the row that says whether the new
    /// flux survives the shock-stability gate HLLC fails.
    Ausm,
}

impl Scheme {
    fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "rusanov" => Scheme::Rusanov,
            "hllc" => Scheme::Hllc,
            "muscl_hllc" => Scheme::MusclHllc,
            "ausm" => Scheme::Ausm,
            _ => return None,
        })
    }
    fn label(self) -> &'static str {
        match self {
            Scheme::Rusanov => "rusanov",
            Scheme::Hllc => "hllc",
            Scheme::MusclHllc => "muscl_hllc",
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

// The Rayleigh pitot formula and the normal-shock static pressure ratio used to
// be transcribed here. They are now `cfd_eos::gasdynamics`, pinned there against
// NACA Report 1135's Table II; the expressions are unchanged, so every number
// this binary prints is unchanged (see `docs/promote-proof/`).

/// Least-squares fit of `x = a + b·y²` to `(y, x)` samples. Returns `(a, b)`.
fn fit_parabola(pts: &[(f64, f64)]) -> (f64, f64) {
    let n = pts.len() as f64;
    let (mut s1, mut s2, mut sx, mut sxy) = (0.0, 0.0, 0.0, 0.0);
    for &(y, x) in pts {
        let w = y * y;
        s1 += w; // Σ y²
        s2 += w * w; // Σ y⁴
        sx += x; // Σ x
        sxy += w * x; // Σ y² x
    }
    let det = n * s2 - s1 * s1;
    if det.abs() < 1e-300 {
        return (sx / n, 0.0);
    }
    let a = (sx * s2 - s1 * sxy) / det;
    let b = (n * sxy - s1 * sx) / det;
    (a, b)
}

fn main() {
    let gamma = 1.4_f64;
    let mach: f64 = arg("--mach", "20").parse().expect("--mach");
    let n: usize = arg("--cells-per-d", "40").parse().expect("--cells-per-d");
    let scheme = Scheme::parse(&arg("--flux", "hllc"))
        .expect("--flux must be one of: rusanov | hllc | muscl_hllc");
    let out_prefix = arg("--out", "");
    // Pass bands — fixed in the README before the first run.
    let band_mono: f64 = arg("--band-mono", "0.02").parse().expect("--band-mono");
    let band_spike: f64 = arg("--band-spike", "1.0").parse().expect("--band-spike");
    let cfl: f64 = arg("--cfl", "0.5").parse().expect("--cfl");
    // Default budget scales with resolution so every grid reaches a comparable
    // physical time (Δt ∝ Δx at fixed CFL).
    let steps: u64 = arg("--steps", &format!("{}", 6000 * n / 20))
        .parse()
        .expect("--steps");
    let resid_every: u64 = arg("--resid-every", "50").parse().expect("--resid-every");
    let json_path = arg("--json", "");
    // Hard per-case wall clock (see the verdict logic at the bottom of main): a
    // case that hits it stops where it is and records stop_reason = "wall_clock".
    // It is never reported as a PASS on a short run. 0 disables the cap.
    let max_seconds: f64 = arg("--max-seconds", "1800").parse().expect("--max-seconds");
    // ── Movie (optional, read-only) ─────────────────────────────────────────
    // `--movie <path>` records a `.cfdmovie` snapshot stream for
    // `tools/render_movie.py`. Off by default, and provably inert when on: the
    // `--movie-gate` mode of `sweep.py` runs the same case with and without it
    // and compares this binary's JSON field by field.
    let movie_path = arg("--movie", "");
    let movie_every: u64 = arg("--movie-every", "50").parse().expect("--movie-every");

    // ── Geometry and grid ───────────────────────────────────────────────────
    let d = 1.0_f64;
    let radius = 0.5 * d;
    let dx = d / n as f64;
    let x_lo = -1.25;
    let x_hi = 0.0; // forebody only: ends at the cylinder's widest point
    let nx = ((x_hi - x_lo) / dx).round() as usize;
    // Odd ny with half-cell-offset bounds ⇒ exactly one row centred on y = 0,
    // and a grid that is mirror-symmetric about it.
    let ny = 2 * n + 1;
    let y_half = 1.0 + 0.5 * dx;
    let mesh_cfg = UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [x_lo, -y_half, 0.0],
        bounds_hi: [x_hi, y_half, dx], // cubic cells ⇒ the generic CFL's h is right
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    // ── Freestream (a∞ = 1) ─────────────────────────────────────────────────
    let rho_inf = 1.0;
    let p_inf = 1.0 / gamma;
    let a_inf = (gamma * p_inf / rho_inf).sqrt();
    let u_inf = mach * a_inf;
    let eos = IdealGas::air();
    let freestream = eos.prim_to_cons(&PrimVar::new(
        rho_inf,
        u_inf,
        0.0,
        0.0,
        p_inf,
        p_inf / (rho_inf * R_GAS),
    ));
    let init = move |_x: Vec3| freestream;

    let p2_normal = p_inf * normal_shock_p_ratio(mach, gamma);
    let p_trigger = p_inf + 0.5 * (p2_normal - p_inf);
    let p_pitot = p_inf * pitot_over_pinf(mach, gamma);
    let billig_standoff = 0.386 * (4.67 / (mach * mach)).exp() * radius;

    println!("# Hypersonic cylinder carbuncle gate");
    println!("# reference: Kitamura, Roe & Ismail, AIAA J 47(1):44-53 (2009), doi:10.2514/1.33735");
    println!(
        "#            grading scale via Kitamura's author-hosted 2016 C&F preprint (see README)"
    );
    println!(
        "# flux = {}   M_inf = {mach}   gamma = {gamma}   inviscid",
        scheme.label()
    );
    println!("# D = {d}   R = {radius}   cells/D = {n}   dx = {dx:.6}");
    println!(
        "# grid = {nx} x {ny} x 1   x in [{x_lo}, {x_hi}]   y in [{:.6}, {:.6}]",
        -y_half, y_half
    );
    println!("# freestream: rho = {rho_inf}  p = {p_inf:.6}  a = {a_inf:.6}  u = {u_inf:.6}");
    println!(
        "# normal-shock p2/p_inf = {:.4}   pitot p_t2/p_inf = {:.4}",
        p2_normal / p_inf,
        p_pitot / p_inf
    );
    println!("# steps = {steps} (SSP-RK3, CFL {cfl})");
    println!("# PASS BAND (fixed before running):");
    println!("#   C1 stagnation-line non-monotonicity N = max(-dp)+ / p_t2 <= {band_mono}");
    println!("#   C2 nose protrusion P = max(fit - x_s)/dx over |y|<=0.3R <= {band_spike} cell");
    println!("# reported, not gated: density-residual orders, front asymmetry, Billig standoff");

    let cfg = SolverConfig {
        cfl,
        fixed_dt: None,
        viscous: false,
    };

    let cyl = Cylinder {
        center_xy: [0.0, 0.0],
        radius,
    };
    let bcs = BoundaryRegistry::default()
        .with(
            BoundarySide::XLo,
            SupersonicInflow {
                rho: rho_inf,
                u: u_inf,
                v: 0.0,
                w: 0.0,
                p: p_inf,
            },
        )
        // Downstream and lateral boundaries sit in supersonic flow, so
        // zero-gradient extrapolation convects disturbances out.
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SlipWall); // 2-D span

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(cfd_solver::CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(bcs))
        // ── Plugin order is load-bearing here. ──────────────────────────────
        // `GhostCellIbmPlugin`'s ghost mirror (`apply_ibm_ghost_bc`) and
        // `MusclPlugin`'s slope pass (`compute_slopes_system`) BOTH land in
        // `MeshScheduleSet::PreFlux`, and neither declares an order relative to
        // the other, so within that phase they run in plugin-registration
        // order. The slopes must be built from the *current* substep's mirrored
        // solid-cell states, so the IBM plugins are registered FIRST. With the
        // flux plugin first instead, the slope pass reads the previous
        // substep's ghosts and reconstructs across a stale solid/fluid jump;
        // at M >= 10 that produces a negative pressure and the run goes
        // non-physical within ~50 steps. (Measured: see the README's note on
        // the MUSCL ordering hazard.) First-order fluxes are unaffected, since
        // `flux_system` runs in the later `Flux` phase and always sees fresh
        // ghosts — which is why no existing example hit this.
        .add_plugins(GhostCellIbmPlugin)
        .add_plugins(CylinderIbmPlugin::new(cyl, freestream));
    match scheme {
        Scheme::Rusanov => {
            app.add_plugins(FluxPlugin::<UniformMesh>::rusanov());
        }
        Scheme::Hllc => {
            app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
        }
        Scheme::MusclHllc => {
            app.add_plugins(MusclPlugin::<UniformMesh>::hllc());
        }
        Scheme::Ausm => {
            // Liou's cut-off Mach number is the free-stream Mach number. This
            // case runs at M_inf = 10 or 20 and `M_0^2 = min(1, max(Mbar^2,
            // M_co^2))`, so any M_inf >= 1 gives the same f_a = 1; passing 1.0
            // is therefore exactly Liou's prescription here, not a shortcut.
            app.add_plugins(FluxPlugin::<UniformMesh>::ausm_plus_up(1.0));
        }
    }
    app.add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(cfg));
    if !movie_path.is_empty() {
        app.add_plugins(MovieWriterPlugin::<UniformMesh>::new(
            MovieConfig::new(&movie_path)
                .every_steps(movie_every)
                .with_fields(vec![
                    MovieField::Density,
                    MovieField::Pressure,
                    MovieField::Mach,
                    MovieField::Schlieren,
                    MovieField::Solid,
                ])
                .with_meta(
                    MovieMeta::new(format!(
                        "Mach {mach} cylinder bow shock — {}",
                        scheme.label()
                    ))
                    .with("bench", "bench_carbuncle (cylinder)")
                    .with("flux", scheme.label())
                    .with("mach", format!("{mach}"))
                    .with("cells_per_d", format!("{n}"))
                    .with("cfl", format!("{cfl}")),
                ),
        ));
    }
    app.prepare();
    // The initial condition: no `Output` pass ever sees step 0, so the uniform
    // freestream frame has to be asked for explicitly. Without it the movie
    // opens on the first post-step state and the shock appears already formed.
    if !movie_path.is_empty() {
        capture_movie_frame::<UniformMesh>(&app);
    }

    // ── March, tracking the density residual ────────────────────────────────
    // The monitor is `cfd_output`'s, harvested from the version that used to be
    // inline here: same RMS norm, same solid-cells-pinned-to-a-constant rule,
    // same orders-of-reduction definition. The extra `|| now == steps` below is
    // this benchmark's own cadence rule on top of the monitor's, so that the
    // final state is always sampled whatever `--steps` is.
    let mut resid = DensityResidualMonitor::new(resid_every);
    let mut nonphysical_at: Option<u64> = None;
    let mut last_step = 0u64;
    let t0 = Instant::now();
    let mut stop_reason = "steps_complete";
    loop {
        let step = app.get_resource_ref::<SolverState>().unwrap().step;
        if step >= steps {
            break;
        }
        if max_seconds > 0.0 && t0.elapsed().as_secs_f64() >= max_seconds {
            stop_reason = "wall_clock";
            println!(
                "# HARD WALL CLOCK hit at {:.1} s after {step} of {steps} steps; diagnosing the state as it stands",
                t0.elapsed().as_secs_f64()
            );
            break;
        }
        app.run();
        let now = app.get_resource_ref::<SolverState>().unwrap().step;
        if now == step {
            continue; // mid-RK substep
        }
        last_step = now;
        if !resid.due(now) && now != steps {
            continue;
        }
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.get::<CfdState>().expect("CfdState");
        let mask = reg.get::<SolidMask>().expect("SolidMask");
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        // The non-physical watch is deliberately *not* the `cfd_solver`
        // positivity tripwire: that one is per-step and tests `p > 0`, which on
        // this case is a different (stricter, and much more expensive) question
        // than the `rho`/`rho_e` finiteness this grade has always used. Swapping
        // it would move the Kitamura grade, so it stays as written. See the
        // FOLLOWUP in the PR for the per-step version.
        let [ni, nj, nk] = mesh.dims();
        let mut bad = false;
        for k in 0..nk {
            for j in 0..nj {
                for i in 0..ni {
                    let u = &state.u[mesh.idx(i, j, k)];
                    if !u.rho.is_finite() || u.rho <= 0.0 || !u.rho_e.is_finite() {
                        bad = true;
                    }
                }
            }
        }
        if bad && nonphysical_at.is_none() {
            nonphysical_at = Some(now);
        }
        resid.sample(now, &fluid_density(&*mesh, &state, Some(&mask)));
    }

    // The last step is almost never a multiple of `--movie-every` (and a
    // wall-clocked run stops wherever it stops), so ask for the final state
    // explicitly. `capture_movie_frame` will not write a step twice.
    if !movie_path.is_empty() {
        capture_movie_frame::<UniformMesh>(&app);
        finish_movie(&app, "# ");
    }

    // ── Diagnose the converged bow shock ────────────────────────────────────
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().expect("CfdState");
    let mask = reg.get::<SolidMask>().expect("SolidMask");
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let [ni, nj, _] = mesh.dims();

    // Stagnation row: the one whose centre is (within rounding) y = 0.
    let j_stag = (0..nj)
        .min_by(|&a, &b| {
            let ya = mesh.cell_centroid(mesh.idx(0, a, 0))[1].abs();
            let yb = mesh.cell_centroid(mesh.idx(0, b, 0))[1].abs();
            ya.partial_cmp(&yb).unwrap()
        })
        .expect("nonempty grid");
    let y_stag = mesh.cell_centroid(mesh.idx(0, j_stag, 0))[1];

    // Shock front per row: the first column from the inflow whose pressure
    // crosses the half-jump level. `None` for rows the shock never reaches.
    let front_of = |j: usize| -> Option<(usize, f64)> {
        for i in 0..ni {
            let c = mesh.idx(i, j, 0);
            if mask.solid[c] {
                return None;
            }
            if eos.pressure(&state.u[c]) >= p_trigger {
                return Some((i, mesh.cell_centroid(c)[0]));
            }
        }
        None
    };
    let mut front: Vec<Option<(usize, f64)>> = Vec::with_capacity(nj);
    for j in 0..nj {
        front.push(front_of(j));
    }

    // ── C1: stagnation-line pressure smoothness ─────────────────────────────
    let mut stag_profile: Vec<(f64, f64, f64)> = Vec::new(); // x, p/p_inf, rho/rho_inf
    for i in 0..ni {
        let c = mesh.idx(i, j_stag, 0);
        if mask.solid[c] {
            break;
        }
        let u = &state.u[c];
        stag_profile.push((
            mesh.cell_centroid(c)[0],
            eos.pressure(u) / p_inf,
            u.rho / rho_inf,
        ));
    }
    // The shock layer only: from the captured front to the wall. No front on the
    // stagnation row means there is no bow shock to judge — an automatic failure
    // rather than a vacuously smooth profile.
    let mut nonmono = f64::INFINITY;
    let mut nonmono_x = f64::NAN;
    if let Some((i_front_stag, x_front_stag)) = front[j_stag] {
        let _ = i_front_stag;
        nonmono = 0.0;
        for w in stag_profile.windows(2) {
            if w[0].0 < x_front_stag {
                continue;
            }
            // (−Δp)⁺ walking toward the wall, normalised by the pitot pressure.
            let drop = (w[0].1 - w[1].1) * p_inf / p_pitot;
            if drop > nonmono {
                nonmono = drop;
                nonmono_x = w[1].0;
            }
        }
    }

    // ── C2: nose protrusion of the shock front ──────────────────────────────
    let mut fit_pts: Vec<(f64, f64)> = Vec::new();
    let mut nose_pts: Vec<(f64, f64)> = Vec::new();
    for (j, f) in front.iter().enumerate() {
        let Some((_, xs)) = *f else { continue };
        let y = mesh.cell_centroid(mesh.idx(0, j, 0))[1] - y_stag;
        let r = y.abs() / radius;
        if (0.3..=1.0).contains(&r) {
            fit_pts.push((y, xs));
        } else if r < 0.3 {
            nose_pts.push((y, xs));
        }
    }
    let (fit_a, fit_b) = fit_parabola(&fit_pts);
    let mut protrusion = f64::NEG_INFINITY;
    let mut protrusion_y = f64::NAN;
    for &(y, xs) in &nose_pts {
        let p = ((fit_a + fit_b * y * y) - xs) / dx;
        if p > protrusion {
            protrusion = p;
            protrusion_y = y;
        }
    }
    if nose_pts.is_empty() {
        protrusion = f64::INFINITY; // no front found near the nose: treat as a failure
    }

    // Front asymmetry about y = 0 (reported only).
    let mut asym = 0.0f64;
    for (j, f) in front.iter().enumerate() {
        let Some((_, xs)) = *f else { continue };
        let jm = nj - 1 - j; // mirror row (ny odd ⇒ j_stag maps to itself)
        if let Some((_, xm)) = front[jm] {
            asym = asym.max((xs - xm).abs() / dx);
        }
    }

    // Standoff vs Billig (reported only).
    let standoff = front[j_stag].map(|(_, x)| -x - radius);

    // Residual reduction in orders of magnitude (reported only).
    let orders = resid.orders();

    // Kitamura's 2 / 1 / 0 shock-robustness grade.
    let grade = if nonphysical_at.is_some() {
        0
    } else if nonmono <= band_mono && protrusion <= band_spike {
        2
    } else if nonmono <= 2.5 * band_mono && protrusion <= 2.0 * band_spike {
        1
    } else {
        0
    };

    // ── Report ──────────────────────────────────────────────────────────────
    println!("#");
    println!("# ── result ─────────────────────────────────────────────");
    println!("# steps completed: {last_step}");
    println!("# stagnation row j = {j_stag} at y = {y_stag:.3e} (want 0)");
    println!(
        "# C1 non-monotonicity N = {nonmono:.5}  (band {band_mono})  worst near x = {}",
        if nonmono_x.is_nan() {
            "none (profile monotone)".to_string()
        } else {
            format!("{nonmono_x:.4}")
        }
    );
    println!(
        "# C2 nose protrusion  P = {protrusion:.3} cells  (band {band_spike})  at y = {protrusion_y:.4}"
    );
    println!(
        "#    off-nose parabolic fit: x_s = {fit_a:.5} + {fit_b:.5}*y^2  ({} pts)",
        fit_pts.len()
    );
    println!("# front asymmetry (reported): {asym:.3} cells");
    match standoff {
        Some(s) => println!(
            "# standoff (reported): {s:.5}  Billig {billig_standoff:.5}  rel err {:.2}%",
            100.0 * (s - billig_standoff).abs() / billig_standoff
        ),
        None => println!("# standoff (reported): no front located on the stagnation row"),
    }
    println!(
        "# density-residual reduction (reported): {orders:.2} orders over {} samples",
        resid.len()
    );
    if let Some(s) = nonphysical_at {
        println!("# NOTE: state went non-physical by step {s}");
    }
    println!("# Kitamura shock-robustness grade: {grade}  (2 = stable & symmetric, 0 = carbuncle)");

    if !out_prefix.is_empty() {
        if let Some(dir) = std::path::Path::new(&out_prefix).parent() {
            let _ = std::fs::create_dir_all(dir);
        }
        let mut s = String::from("x,p_over_pinf,rho_over_rhoinf\n");
        for (x, p, r) in &stag_profile {
            s.push_str(&format!("{x:.8},{p:.8},{r:.8}\n"));
        }
        std::fs::write(format!("{out_prefix}_stagline.csv"), s).expect("write stagline csv");

        let mut s = String::from("y,x_shock,x_fit\n");
        for (j, f) in front.iter().enumerate() {
            let Some((_, xs)) = *f else { continue };
            let y = mesh.cell_centroid(mesh.idx(0, j, 0))[1] - y_stag;
            s.push_str(&format!("{y:.8},{xs:.8},{:.8}\n", fit_a + fit_b * y * y));
        }
        std::fs::write(format!("{out_prefix}_front.csv"), s).expect("write front csv");

        std::fs::write(format!("{out_prefix}_resid.csv"), resid.to_csv()).expect("write resid csv");

        // A coarse pressure field for the carbuncle plots (fluid cells only).
        let mut s = String::from("x,y,p_over_pinf\n");
        for j in 0..nj {
            for i in 0..ni {
                let c = mesh.idx(i, j, 0);
                if mask.solid[c] {
                    continue;
                }
                let cc = mesh.cell_centroid(c);
                s.push_str(&format!(
                    "{:.6},{:.6},{:.6}\n",
                    cc[0],
                    cc[1] - y_stag,
                    eos.pressure(&state.u[c]) / p_inf
                ));
            }
        }
        std::fs::write(format!("{out_prefix}_field.csv"), s).expect("write field csv");
        println!("# wrote {out_prefix}_{{stagline,front,resid,field}}.csv");
    }

    // ── Verdict ─────────────────────────────────────────────────────────────
    //
    // grade < 2 is a FAIL whether or not the step budget finished: a carbuncle
    // that is already present has been observed, and the steady state it is
    // heading for is worse, not better. A grade-2 state reached only because the
    // wall clock cut the run short is **not** a PASS — the instability may still
    // be growing. That case is recorded as INCOMPLETE. Neither branch moves a
    // band.
    let verdict = if grade < 2 {
        "FAIL"
    } else if stop_reason == "steps_complete" {
        "PASS"
    } else {
        "INCOMPLETE"
    };
    let wall = t0.elapsed().as_secs_f64();
    println!(
        "CYL_RESULT: {verdict}  flux={}  mach={mach}  cells_per_d={n}  N={nonmono:.5}  P={protrusion:.3}  grade={grade}  asym={asym:.3}  resid_orders={orders:.2}  standoff={}  steps_done={last_step}/{steps}  stop_reason={stop_reason}  wall_s={wall:.1}",
        scheme.label(),
        standoff.map(|s| format!("{s:.5}")).unwrap_or_else(|| "nan".into()),
    );

    // ── One JSON per case, written the moment the case finishes ─────────────
    //
    // Self-contained: it carries every series the plot stage needs (stagnation
    // line, shock front + its off-nose fit, residual history, and the pressure
    // field), so `sweep.py --plot` runs purely off committed JSON and never has
    // to re-run a case.
    if !json_path.is_empty() {
        let fin = |v: f64| -> String {
            if v.is_finite() {
                format!("{v:.9e}")
            } else {
                "null".into()
            }
        };
        let mut j = String::new();
        j.push_str("{\n");
        j.push_str("  \"case\": \"cylinder\",\n");
        j.push_str(&format!("  \"flux\": \"{}\",\n", scheme.label()));
        j.push_str(&format!("  \"flux_key\": \"{}\",\n", arg("--flux", "hllc")));
        j.push_str(&format!("  \"mach\": {mach},\n"));
        j.push_str(&format!("  \"cells_per_d\": {n},\n"));
        j.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
        j.push_str(&format!("  \"grade\": {grade},\n"));
        j.push_str(&format!("  \"stop_reason\": \"{stop_reason}\",\n"));
        j.push_str(&format!("  \"wall_seconds\": {wall:.3},\n"));
        j.push_str(&format!("  \"max_seconds\": {max_seconds},\n"));
        j.push_str(&format!("  \"steps_requested\": {steps},\n"));
        j.push_str(&format!("  \"steps_done\": {last_step},\n"));
        j.push_str(&format!(
            "  \"nx\": {ni}, \"ny\": {nj}, \"dx\": {dx:.9e},\n"
        ));
        j.push_str(&format!("  \"radius\": {radius},\n"));
        j.push_str(&format!("  \"gamma\": {gamma}, \"cfl\": {cfl},\n"));
        j.push_str(&format!(
            "  \"p_inf\": {p_inf:.9e}, \"rho_inf\": {rho_inf},\n"
        ));
        j.push_str(&format!(
            "  \"p_pitot_over_pinf\": {:.9e},\n",
            p_pitot / p_inf
        ));
        j.push_str(&format!(
            "  \"p_trigger_over_pinf\": {:.9e},\n",
            p_trigger / p_inf
        ));
        j.push_str(&format!(
            "  \"band_mono\": {band_mono}, \"band_spike\": {band_spike},\n"
        ));
        j.push_str(&format!("  \"N\": {},\n", fin(nonmono)));
        j.push_str(&format!("  \"P\": {},\n", fin(protrusion)));
        j.push_str(&format!("  \"P_at_y\": {},\n", fin(protrusion_y)));
        j.push_str(&format!("  \"N_at_x\": {},\n", fin(nonmono_x)));
        j.push_str(&format!(
            "  \"fit_a\": {}, \"fit_b\": {},\n",
            fin(fit_a),
            fin(fit_b)
        ));
        j.push_str(&format!("  \"fit_points\": {},\n", fit_pts.len()));
        j.push_str(&format!("  \"asymmetry_cells\": {},\n", fin(asym)));
        j.push_str(&format!("  \"resid_orders\": {},\n", fin(orders)));
        j.push_str(&format!(
            "  \"standoff\": {},\n",
            standoff
                .map(|v| format!("{v:.9e}"))
                .unwrap_or_else(|| "null".into())
        ));
        j.push_str(&format!("  \"billig_standoff\": {billig_standoff:.9e},\n"));
        j.push_str(&format!(
            "  \"nonphysical_at\": {},\n",
            nonphysical_at
                .map(|s| s.to_string())
                .unwrap_or_else(|| "null".into())
        ));
        j.push_str(&format!(
            "  \"p_wall_over_pinf\": {},\n",
            stag_profile
                .last()
                .map(|t| format!("{:.9e}", t.1))
                .unwrap_or_else(|| "null".into())
        ));
        j.push_str(&format!(
            "  \"host\": \"{}\",\n",
            std::env::var("MAC_RUN_HOST").unwrap_or_else(|_| "local".into())
        ));
        j.push_str(&format!(
            "  \"target\": \"{}\",\n",
            std::env::var("CARB_TARGET").unwrap_or_else(|_| std::env::consts::ARCH.to_string())
        ));
        // Stagnation line: x, p/p_inf, rho/rho_inf
        j.push_str("  \"stagline\": [");
        for (k, (x, pp, rr)) in stag_profile.iter().enumerate() {
            j.push_str(&format!(
                "{}[{x:.6},{pp:.6},{rr:.6}]",
                if k == 0 { "" } else { "," }
            ));
        }
        j.push_str("],\n");
        // Shock front per row: y, x_shock, x_offnose_fit
        j.push_str("  \"front\": [");
        let mut first = true;
        for (jj, f) in front.iter().enumerate() {
            let Some((_, xs)) = *f else { continue };
            let y = mesh.cell_centroid(mesh.idx(0, jj, 0))[1] - y_stag;
            j.push_str(&format!(
                "{}[{y:.6},{xs:.6},{:.6}]",
                if first { "" } else { "," },
                fit_a + fit_b * y * y
            ));
            first = false;
        }
        j.push_str("],\n");
        // Residual history: step, L2(drho)
        j.push_str("  \"resid\": [");
        for (k, sample) in resid.history().iter().enumerate() {
            j.push_str(&format!(
                "{}[{},{:.6e}]",
                if k == 0 { "" } else { "," },
                sample.step,
                sample.l2
            ));
        }
        j.push_str("],\n");
        // Pressure field over fluid cells: x, y, p/p_inf
        j.push_str("  \"field\": [");
        let mut first = true;
        for jj in 0..nj {
            for ii in 0..ni {
                let c = mesh.idx(ii, jj, 0);
                if mask.solid[c] {
                    continue;
                }
                let cc = mesh.cell_centroid(c);
                j.push_str(&format!(
                    "{}[{:.5},{:.5},{:.5}]",
                    if first { "" } else { "," },
                    cc[0],
                    cc[1] - y_stag,
                    eos.pressure(&state.u[c]) / p_inf
                ));
                first = false;
            }
        }
        j.push_str("]\n}\n");
        if let Some(dir) = std::path::Path::new(&json_path).parent() {
            let _ = std::fs::create_dir_all(dir);
        }
        std::fs::write(&json_path, j).unwrap_or_else(|e| panic!("cannot write {json_path}: {e}"));
        println!("# wrote {json_path}");
    }
    // A FAIL is a recorded result, not a harness error: exit 0 so the sweep
    // collects every point.
}
