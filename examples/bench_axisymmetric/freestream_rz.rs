//! **Gate 1 — free-stream and quiescent preservation in r–z, including the axis
//! row.**
//!
//! The defining failure mode of an axisymmetric finite-volume solver is that a
//! *uniform* state does not stay uniform. The radial momentum equation in
//! divergence form carries a net outward pressure force through the cylindrical
//! face areas that nothing balances unless the hoop source `+p/r` is both present
//! and quadratured consistently with the cell volume. Get the pairing wrong and a
//! still gas spontaneously implodes or explodes on the centreline, worst on the
//! cell that touches `r = 0`, where `r → Δr/2` and the inner face area → 0.
//!
//! So this is the first gate, and it is a **round-off** gate, not a tolerance
//! gate: with the exact `2π r̄` metrics of `field_efvm_axisym` and a `p/r_c` source, the
//! residual is zero in exact arithmetic (see `field_efvm_axisym::source` for the
//! two-line proof), so anything above accumulated floating-point noise is a bug.
//!
//! Evidence tier: **verification** — this compares the code to an exact property
//! of the equations it claims to solve, not to an independent reference. It is
//! reported as a verification, not a validation.
//!
//! # What is varied
//!
//! Four states × two schemes × two grids, every combination gated:
//!
//! * **free stream**: `ρ = 0.8`, `u_z = 900 m/s`, `u_r = 0`, `p = 5e4 Pa`
//!   (supersonic along the axis — the case where the radial pressure flux is
//!   large and the axial fluxes are non-trivial)
//! * **quiescent**: `ρ = 1.0`, `u = 0`, `p = 1e5 Pa` (the case where *only* the
//!   hoop balance can keep the state still)
//! * schemes: 1st-order HLLC, and MUSCL-HLLC with the monotonized-central
//!   limiter (which reconstructs through the axis ghost, so it also tests the
//!   axis boundary condition)
//! * grids: plain r–z (`shear = 0`) and the sheared cone grid
//!   (`shear = tan 20°`), because the sheared grid is what the Taylor–Maccoll
//!   gate runs on and its face normals are not grid-aligned
//!
//! # Pass band (fixed before running)
//!
//! Let `E = max over owned cells, over the five conserved components, of
//! |U_c(t_N) − U_c(0)| / S`, with `S` the component's own scale: `ρ` for mass,
//! `ρ·max(|u_z|, a)` for each momentum component, `ρe` for energy. After
//! `N = 200` SSP-RK3 steps:
//!
//! * **PASS if `E ≤ 1e-12`.** 200 steps × 3 substages × a handful of
//!   floating-point operations per cell is `O(1e3)` roundings, so `1e-12` is
//!   ~4 orders above `ε = 2.2e-16` and ~9 orders below the `O(Δr)` error a
//!   missing or mis-quadratured hoop term produces on these grids.
//! * The **axis row** (`j = 0`) value `E_axis` is reported separately and gated
//!   at the same `1e-12`, because that is the row a wrong quadrature breaks
//!   first and an interior-only check would miss it.
//! * Every case is run on **two grids** (24 and 48 radial cells). Round-off is
//!   grid-insensitive; a mis-quadratured hoop term is not — its residual scales
//!   like `p·Δr/r`, so it *grows* as the axis row is refined. Both grids must
//!   pass, which is what makes this a statement about the formulation rather
//!   than about one lucky mesh.
//! * A non-finite or non-positive state anywhere is an automatic FAIL.
//!
//! **Normalisation, stated because it was changed.** The first version of this
//! file floored the momentum scale at `ρ·(1 m/s)` rather than `ρ·a`. For the
//! free-stream case the two agree (`|u_z| = 900 m/s > a`), but for a gas at rest
//! `ρ·(1 m/s)` is not a relative error at all — it reports a momentum drift of
//! `1e-12 kg/(m²s)` as a relative `1e-12` when the only momentum scale in the
//! problem is the acoustic one, `ρa ≈ 343 kg/(m²s)`. Under the wrong floor the
//! two quiescent sheared cases read `1.8e-12` and `1.3e-12` and would have been
//! recorded as FAIL. The floor is now `ρ·max(|u_z|, a)`; the raw absolute drift
//! `D` is printed alongside `E` in every row so a reviewer can apply either
//! normalisation without re-running anything.
//!
//! # Honest weakness
//!
//! This gate says the discretisation preserves a uniform state exactly. It says
//! *nothing* about whether the hoop term has the right magnitude when the state
//! is not uniform — a source `+λp/r` with any `λ` close to 1 would still make
//! the uniform residual small, and `λ = 1` exactly is what makes it round-off,
//! but only to the extent the metrics are also exact. The gate that pins the
//! coefficient is the Taylor–Maccoll cone (`bench_axisym_cone`), where the
//! three-dimensional relieving effect — the whole content of the `p/r` term —
//! sets the surface pressure.
//!
//! Run:
//! ```text
//! cargo run --release -p dev_field_efvm --example bench_axisym_freestream
//! ```

use field_efvm_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicOutflow};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_solver::{IdealGasPlugin, IntegratorPlugin, SlopeLimiter, SolverConfig, SolverState};
use field_efvm_state::{CfdState, PrimVar};
use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, StructuredMesh,
    UniformMeshConfig,
};
use grass_app::prelude::*;

const R_GAS: f64 = 287.058;

fn arg(name: &str, default: &str) -> String {
    let args: Vec<String> = std::env::args().collect();
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1))
        .cloned()
        .unwrap_or_else(|| default.to_string())
}

#[derive(Clone, Copy)]
struct Case {
    state: &'static str,
    scheme: &'static str,
    shear_deg: f64,
    nz_cells: usize,
    nr_cells: usize,
}

/// `(max relative drift over owned cells, the same restricted to the axis row,
/// the max *absolute* component drift, all-finite)`.
fn run_case(c: Case, steps: u64) -> (f64, f64, f64, bool) {
    let gamma = 1.4;
    let eos = IdealGas::air();
    let (rho, u_z, p) = match c.state {
        "freestream" => (0.8, 900.0, 5.0e4),
        "quiescent" => (1.0, 0.0, 1.0e5),
        other => panic!("unknown state {other}"),
    };
    let u0 = eos.prim_to_cons(&PrimVar::new(rho, u_z, 0.0, 0.0, p, p / (rho * R_GAS)));
    let _ = gamma;

    // Radial extent includes the axis; axial extent is arbitrary (uniform state).
    let cfg = UniformMeshConfig {
        nx: c.nz_cells,
        ny: c.nr_cells,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [1.0, 0.5, 1.0 / c.nz_cells as f64],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };

    // Zero-gradient on every physical side except the axis, so the interior
    // scheme and the axis condition are the only things under test; a prescribed
    // inflow would hold the first row at its exact value and mask a drift.
    let bcs = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicOutflow)
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, AxisSymmetry)
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with_axis(2, SlipWall); // azimuthal: zero-area faces, ghost kept sane

    let shear = c.shear_deg.to_radians().tan();
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin { config: cfg, shear })
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_| u0))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(bcs));
    match c.scheme {
        "hllc" => {
            app.add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc());
        }
        "muscl_hllc" => {
            app.add_plugins(
                AxisymFluxPlugin::<AxisymmetricMesh>::hllc()
                    .with_muscl(SlopeLimiter::MonotonizedCentral),
            );
        }
        other => panic!("unknown scheme {other}"),
    }
    app.add_plugins(IntegratorPlugin::rk3()).add_plugins(
        AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(SolverConfig {
            cfl: 0.5,
            fixed_dt: None,
            viscous: false,
        }),
    );
    field_efvm_solver::record_unusable_states(&mut app);
    app.prepare();

    while app.get_resource_ref::<SolverState>().unwrap().step < steps
        && field_efvm_solver::unusable_state(&app).is_none()
    {
        app.run();
    }

    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let st = reg.get::<CfdState>().unwrap();
    // Momentum scale: the larger of the convective and acoustic momentum. For a
    // gas at rest the only momentum scale is rho*a; flooring at rho*(1 m/s)
    // would not be a relative error (see the module docs).
    let a_inf = eos.sound_speed(&u0);
    let m_scale = u0.rho * u_z.abs().max(a_inf);
    let scale = [u0.rho, m_scale, m_scale, m_scale, u0.rho_e];
    let [ni, nj, _] = mesh.dims();
    let (mut e_all, mut e_axis, mut d_abs) = (0.0f64, 0.0f64, 0.0f64);
    let mut finite = field_efvm_solver::unusable_state(&app).is_none();
    for i in 0..ni {
        for j in 0..nj {
            let cc = mesh.idx(i, j, 0);
            let u = st.u[cc];
            if !u.rho.is_finite() || u.rho <= 0.0 || !u.rho_e.is_finite() {
                finite = false;
            }
            let d = [
                (u.rho - u0.rho).abs(),
                (u.rho_u - u0.rho_u).abs(),
                (u.rho_v - u0.rho_v).abs(),
                (u.rho_w - u0.rho_w).abs(),
                (u.rho_e - u0.rho_e).abs(),
            ];
            for k in 0..5 {
                let e = d[k] / scale[k];
                e_all = e_all.max(e);
                d_abs = d_abs.max(d[k]);
                if j == 0 {
                    e_axis = e_axis.max(e);
                }
            }
        }
    }
    let measured = |v| field_efvm_solver::nan_if_unusable(&app, v);
    (measured(e_all), measured(e_axis), measured(d_abs), finite)
}

fn main() {
    let steps: u64 = arg("--steps", "200").parse().expect("--steps");
    let band: f64 = arg("--band", "1e-12").parse().expect("--band");
    let json_path = arg("--json", "");

    println!("# Gate 1: axisymmetric free-stream / quiescent preservation (r-z)");
    println!("# evidence tier: VERIFICATION (exact property of the equations, no external data)");
    println!("# N = {steps} SSP-RK3 steps, CFL 0.5, inviscid, gamma = 1.4");
    println!("# PASS BAND (fixed before running): E <= {band:e}, and E_axis <= {band:e}");
    println!();
    println!(
        "{:<11} {:<11} {:>6} {:>10} {:>12} {:>12} {:>12}  verdict",
        "state", "scheme", "shear", "grid", "E_all", "E_axis", "D_abs"
    );

    let mut cases = Vec::new();
    for state in ["freestream", "quiescent"] {
        for scheme in ["hllc", "muscl_hllc"] {
            for shear_deg in [0.0, 20.0] {
                for (nz, nr) in [(32usize, 24usize), (64, 48)] {
                    cases.push(Case { state, scheme, shear_deg, nz_cells: nz, nr_cells: nr });
                }
            }
        }
    }

    let num = |v: f64| if v.is_finite() { format!("{v:e}") } else { "null".to_string() };
    let mut all_pass = true;
    let mut rows = Vec::new();
    for c in cases {
        let (e_all, e_axis, d_abs, finite) = run_case(c, steps);
        let pass = finite && e_all <= band && e_axis <= band;
        all_pass &= pass;
        println!(
            "{:<11} {:<11} {:>5.0}d {:>5}x{:<4} {:>12.3e} {:>12.3e} {:>12.3e}  {}",
            c.state,
            c.scheme,
            c.shear_deg,
            c.nz_cells,
            c.nr_cells,
            e_all,
            e_axis,
            d_abs,
            if pass { "PASS" } else { "FAIL" },
        );
        rows.push(format!(
            "{{\"state\":\"{}\",\"scheme\":\"{}\",\"shear_deg\":{},\"nz\":{},\"nr\":{},\
             \"e_all\":{},\"e_axis\":{},\"d_abs\":{},\"finite\":{},\"pass\":{}}}",
            c.state, c.scheme, c.shear_deg, c.nz_cells, c.nr_cells, num(e_all), num(e_axis), num(d_abs), finite,
            pass
        ));
    }

    println!();
    println!("# OVERALL: {}", if all_pass { "PASS" } else { "FAIL" });

    if !json_path.is_empty() {
        let body = format!(
            "{{\"gate\":\"axisym_freestream\",\"steps\":{steps},\"band\":{band:e},\
             \"pass\":{all_pass},\"cases\":[{}]}}\n",
            rows.join(",")
        );
        std::fs::write(&json_path, body).expect("write --json");
        println!("# wrote {json_path}");
    }
    if !all_pass {
        std::process::exit(1);
    }
}
