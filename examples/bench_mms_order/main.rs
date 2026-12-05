//! # `bench_mms_order` — formal order of accuracy by the method of manufactured solutions
//!
//! Verifies the **observed order of accuracy** of the dev_field_efvm finite-volume
//! solver against the *formal* order of its schemes, using the method of
//! manufactured solutions exactly as published in
//!
//! > C. J. Roy, C. C. Nelson, T. M. Smith and C. C. Ober, *Verification of
//! > Euler/Navier–Stokes codes using the method of manufactured solutions*,
//! > Int. J. Numer. Meth. Fluids **44**(6):599–620 (2004),
//! > DOI [10.1002/fld.660](https://doi.org/10.1002/fld.660).
//!
//! This is the gate the repository did not have. `poisson_mms` manufactures a
//! solution for the **Poisson** operator only; the isentropic-vortex gates fit an
//! order against an exact solution of the *homogeneous* Euler equations, which
//! leaves every source-term path and the whole viscous operator unverified; and
//! the free-stream / conservation / rank-invariance gates do not measure order at
//! all. Here a manufactured solution forces **every** term of the equations the
//! solver actually discretizes, through an analytic volumetric source.
//!
//! This binary runs the **periodic uniform-mesh** ladder (four paths). The p4est
//! refinement-jump and MPI-rank repeats live in `bench_mms_order_forest`.
//!
//! ```text
//! cargo run --release -p dev_field_efvm --bin bench_mms_order -- \
//!     --path euler-muscl2 --out /tmp/euler-muscl2.csv
//! ```
//!
//! Exits non-zero if any declared band in `bands.toml` is missed, so a driver
//! script or CI job propagates the failure.

mod mms;
mod report;

use cfd_boundary::{BoundaryRegistry, Periodic, SlipWall, StructuredBoundaryPlugin};
use cfd_eos::Viscosity;
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SlopeLimiter,
    SolverConfig, SolverPlugin, SolverState, SourcePlugin,
};
use cfd_state::CfdState;
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, StructuredMesh, UniformMesh, UniformMeshConfig,
    Vec3,
};
use grass_app::prelude::*;
use mms::{Case, L};
use report::{Acc, Bands, Level};

/// Which numerical path a run exercises.
#[derive(Clone, Copy, PartialEq)]
struct PathSpec {
    id: &'static str,
    viscous: bool,
    muscl: bool,
    cfl: f64,
    /// Fixed physical end time [s]. Identical across the ladder, so `dt ∝ h`
    /// comes only from the CFL condition and the time-integration error enters
    /// at the same order it would in production.
    t_final: f64,
}

const PATHS: [PathSpec; 4] = [
    // Supersonic Euler: one domain flow-through time at u₀ = 800 m/s, L = 1 m.
    PathSpec { id: "euler-hllc1", viscous: false, muscl: false, cfl: 0.4, t_final: 1.25e-3 },
    PathSpec { id: "euler-muscl2", viscous: false, muscl: true, cfl: 0.3, t_final: 1.25e-3 },
    // Subsonic Navier–Stokes. μ = 10 N·s/m² makes the explicit step diffusion-
    // limited (dt ∝ h², so the step count grows as N²), hence the shorter end
    // time: at N = 256 the viscous relaxation time of the grid-scale modes is
    // h²/ν ≈ 1.5e-6 s, so 2e-4 s is ~130 of them — those modes are fully
    // equilibrated — while the resolved low-wavenumber modes are still in the
    // T·τ regime. Both regimes are O(h^p); see the README.
    PathSpec { id: "ns-hllc1", viscous: true, muscl: false, cfl: 0.4, t_final: 2.0e-4 },
    PathSpec { id: "ns-muscl2", viscous: true, muscl: true, cfl: 0.3, t_final: 2.0e-4 },
];

const DEFAULT_LEVELS: [usize; 5] = [16, 32, 64, 128, 256];

fn case_for(path: &PathSpec) -> Case {
    if path.viscous {
        Case::navier_stokes()
    } else {
        Case::euler()
    }
}

/// Run one mesh level of one path and return its error norms.
fn run_level(path: &PathSpec, case: Case, n: usize, margin: f64) -> Level {
    let h = L / n as f64;
    let ic = move |x: Vec3| case.state(x);
    let src = move |x: Vec3, _t: f64| case.source(x);

    let mesh_cfg = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        // One cubic cell in z. The manufactured solution has no z-dependence and
        // w ≡ 0, so the two z-boundary slip-wall ghosts are bit-identical to their
        // owners and the pair of z fluxes cancels exactly — the z direction
        // contributes no error, it only fixes a sane dz for the CFL condition.
        bounds_hi: [L, L, h],
        y_edges: None,
        z_edges: None,
    };
    let bcs = BoundaryRegistry::default()
        .with_axis(0, Periodic)
        .with_axis(1, Periodic)
        .with_axis(2, SlipWall);

    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(ic))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs));
    if path.muscl {
        // Monotonized-central, not the default minmod: minmod zeroes the slope at
        // every smooth extremum and so cannot reach the formal 2nd order on a
        // smooth manufactured solution (documented on `SlopeLimiter`).
        app.add_plugins(
            MusclPlugin::<UniformMesh>::hllc().with_limiter(SlopeLimiter::MonotonizedCentral),
        );
    } else {
        app.add_plugins(FluxPlugin::<UniformMesh>::hllc());
    }
    if path.muscl {
        app.add_plugins(IntegratorPlugin::rk3());
    } else {
        app.add_plugins(IntegratorPlugin::euler());
    }
    // `path.muscl` selects the *plugin* above (MusclPlugin vs FluxPlugin) and the
    // integrator, which is how spatial order is chosen; it is deliberately not a
    // `SolverConfig` field. `SolverConfig` carried a dead `muscl: bool` until
    // main deleted it, and this benchmark never read it either.
    app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: path.cfl,
        fixed_dt: None,
        viscous: path.viscous,
    }))
    .add_plugins(SourcePlugin::<UniformMesh>::new(src));
    if let Some(mu) = case.mu {
        app.add_resource(Viscosity::Constant(mu));
    }
    app.prepare();

    let n_sub = if path.muscl { 3 } else { 1 };

    // The RHS after the very first sub-stage is assembled from U = U_exact, so it
    // IS the discrete truncation error of the manufactured problem. Record its
    // norm to normalize the end-of-run residual against.
    app.run();
    let resid0 = residual_norm(&app);
    for _ in 1..n_sub {
        app.run();
    }
    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= path.t_final {
            break;
        }
        for _ in 0..n_sub {
            app.run();
        }
    }
    let resid1 = residual_norm(&app);

    let (steps, t_final) = {
        let ss = app.get_resource_ref::<SolverState>().unwrap();
        (ss.step, ss.time)
    };

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let [ni, nj, nk] = mesh.dims();
    let mut full = Acc::default();
    let mut interior = Acc::default();
    let mut nonfinite = 0usize;
    for i in 0..ni {
        for j in 0..nj {
            for k in 0..nk {
                let c = mesh.idx(i, j, k);
                let xc = mesh.cell_centroid(c);
                let exact = case.state(xc);
                let got = state.u[c];
                if !(got.rho.is_finite() && got.rho > 0.0 && got.rho_e.is_finite()) {
                    nonfinite += 1;
                    continue;
                }
                let err = got - exact;
                let vol = mesh.cell_volume(c);
                full.add(&err, &exact, vol);
                if xc[0] >= margin
                    && xc[0] <= L - margin
                    && xc[1] >= margin
                    && xc[1] <= L - margin
                {
                    interior.add(&err, &exact, vol);
                }
            }
        }
    }
    assert_eq!(
        nonfinite, 0,
        "path {} at N={n} produced {nonfinite} non-physical cells — the run diverged, \
         the order measurement is meaningless",
        path.id
    );
    assert!(
        interior.cells() > 0,
        "interior region is empty at N={n}; margin {margin} too large"
    );

    Level {
        n,
        h,
        n_cells: ni * nj * nk,
        steps,
        t_final,
        residual_ratio: if resid0 > 0.0 { resid1 / resid0 } else { f64::NAN },
        full,
        interior: Some(interior),
    }
}

/// Volume-weighted L2 norm of the energy-equation RHS over owned cells.
fn residual_norm(app: &App) -> f64 {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let mut s = 0.0;
    let mut v = 0.0;
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let vol = mesh.cell_volume(c);
        s += state.rhs[c].rho_e * state.rhs[c].rho_e * vol;
        v += vol;
    }
    if v > 0.0 {
        (s / v).sqrt()
    } else {
        f64::NAN
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |flag: &str| -> Option<String> {
        args.iter().position(|a| a == flag).and_then(|i| args.get(i + 1)).cloned()
    };
    let bands_path = get("--bands")
        .unwrap_or_else(|| "examples/bench_mms_order/bands.toml".to_string());
    let bands = Bands::load(&bands_path);
    let want = get("--path").unwrap_or_else(|| "all".to_string());
    let out_dir = get("--out-dir").unwrap_or_else(|| "examples/bench_mms_order/results".to_string());
    let levels: Vec<usize> = match get("--levels") {
        Some(s) => s.split(',').map(|t| t.trim().parse().expect("bad --levels")).collect(),
        None => DEFAULT_LEVELS.to_vec(),
    };
    std::fs::create_dir_all(&out_dir).expect("cannot create output directory");

    let selected: Vec<&PathSpec> =
        PATHS.iter().filter(|p| want == "all" || want == p.id).collect();
    assert!(!selected.is_empty(), "unknown --path '{want}'");

    println!("bench_mms_order — Roy2004MMS order-of-accuracy verification");
    println!("  manufactured solution: Roy Eq. (A1) form, made L-periodic (see README)");
    println!("  ladder: N = {levels:?}   refinement ratio r = {}", bands.global.refinement_ratio);
    println!("  interior margin: {} L", bands.global.margin);

    let mut all_ok = true;
    for path in selected {
        let band = bands.path(path.id);
        let case = case_for(path);
        assert!(case.realizable(), "manufactured solution for {} is not realizable", path.id);
        println!("\n=== running path '{}' ({} levels) ===", path.id, levels.len());
        let mut rows: Vec<Level> = Vec::new();
        for &n in &levels {
            let t0 = std::time::Instant::now();
            let lv = run_level(path, case, n, bands.global.margin * L);
            println!(
                "  N={n:<4} cells={:<8} steps={:<7} t={:.4e}s  L1(rho)={:.4e}  resid/resid0={:.2e}  [{:.1}s]",
                lv.n_cells,
                lv.steps,
                lv.t_final,
                lv.full.norms()[0][0],
                lv.residual_ratio,
                t0.elapsed().as_secs_f64(),
            );
            rows.push(lv);
        }
        let (checks, ok) = report::verdict(&rows, band, &bands.global);
        report::print_report(path.id, band, &rows, &checks, ok);
        report::write_csv(&format!("{out_dir}/{}.csv", path.id), path.id, 1, &rows);
        all_ok &= ok;
    }

    println!("\n══════════════════════════════════════════════════════════════════════");
    println!("bench_mms_order (periodic uniform-mesh ladder): {}", if all_ok { "PASS" } else { "FAIL" });
    if !all_ok {
        std::process::exit(1);
    }
}
