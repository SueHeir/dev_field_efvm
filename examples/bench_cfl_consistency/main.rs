//! # bench_cfl_consistency — the structured and forest CFL paths must agree
//!
//! **Status:** VALIDATION + VERIFICATION, two gates, both non-zero on failure.
//!
//! Until 2026-12-05 `cfd_solver` carried two different inviscid time-step
//! estimates:
//!
//! ```text
//!   cfl_system          (StructuredMesh)  lambda = sum_i (|u_i| + a) / dx_i
//!   cfl_generic_system  (FvMesh/forest)   lambda = 3 (|V| + a) / volume^(1/3)
//! ```
//!
//! They are not the same number even on a cube, where the second exceeds the
//! first by `3|V| - (|u|+|v|+|w|)` over the cell size. At the same configured
//! CFL the forest path therefore took a *smaller* step than the structured path
//! on identical geometry, so every AMR-versus-uniform agreement and every
//! wall-time saving measured in this repo silently compared two runs at two
//! different temporal resolutions.
//!
//! This case pins the fix. It gates exactly **two** things:
//!
//! 1. **dt consistency.** On the *same* `UniformMesh`, filled with the *same*
//!    state, `cfl_system` and `cfl_generic_system` return the same `dt` to
//!    round-off, at three cell aspect ratios (1:1:1, 1:1.76:0.37, 1:0.011:58),
//!    all built from non-dyadic extents so `V / S_i` really rounds.
//!    Band stated before running: relative difference <= 1e-13.
//! 2. **Order preservation.** The Shu isentropic vortex keeps its first-order
//!    observed convergence rate on *both* meshes at the *same* configured CFL,
//!    over a four-level ladder on each (uniform N = 40, 80, 160, 320; forest
//!    base N = 32, 64, 128, 256). Bands stated before running: each fitted order
//!    in [0.8, 1.2], each L1 sequence monotonically decreasing, and the two
//!    fitted orders within 0.15 of each other.
//!
//! It also *reports* (does not gate) the before/after step counts for a matched
//! AMR and uniform run of an existing case — the Shu vortex exactly as
//! `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs` and the uniform
//! vortex gates configure it. Neither of those cases is edited; the "before"
//! number comes from `legacy_cfl_generic_system` below, a verbatim copy of the
//! deleted estimate kept here as the audit's control.
//!
//! ## The estimate, and why it is the sum
//!
//! Langseth & LeVeque, *A wave propagation method for three-dimensional
//! hyperbolic conservation laws*, J. Comput. Phys. **165** (2000) 126–166,
//! doi:10.1006/jcph.2000.6606. Their **Eq. (60)** defines the directional
//! Courant numbers of `q_t + A q_x + B q_y + C q_z = 0` as
//! `omega_1 = (dt/dx) max_p |lambda^p|`, and likewise for y and z; their
//! **Eq. (64)** is the von Neumann criterion `max_{xi,eta,theta} |T| <= 1`. In
//! their section 4.1 the **donor-cell upwind** method — their Method (1,0,0),
//! one-dimensional Riemann problems at the faces with *no* transverse or corner
//! coupling, which is exactly `cfd_solver::flux_system` — has amplification
//! factor `T^100 = 1 - sum_d omega_d (1 - e^{-i theta_d})` and is stable only
//! when `omega_1 + omega_2 + omega_3 <= 1` (displayed unnumbered in that
//! section; strictly stronger than the `max(omega_d) <= 1` of their Eq. (61),
//! which only the transverse-coupled methods reach).
//!
//! For the Euler system the largest characteristic speed along axis `i` is
//! `|u_i| + a`, so the admissible step is `dt sum_i (|u_i| + a)/h_i <= 1`. The
//! single estimate `cfd_solver::inviscid_lambda` is that sum, with `h_i` the
//! cell's directional size `V / S_i` (`S_i` = projected area normal to `i`),
//! which equals the edge length exactly on an axis-aligned box of any aspect
//! ratio and survives octree hanging nodes. See
//! `cfd_solver::directional_cell_sizes`.

use cfd_boundary::{boundary_system, BoundaryPlugin, BoundaryRegistry, SlipWall, SupersonicOutflow};
use cfd_eos::{Eos, EosResource, IdealGas};
use cfd_riemann::Rusanov;
use cfd_solver::{
    cfl_generic_system, cfl_system, directional_cell_sizes, flux_system, halo_system,
    update_system, zero_rhs_system, CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin,
    RiemannFluxResource, RkStage, Rk3Integrator, SolverConfig, SolverPlugin, SolverState,
    TimeIntegratorResource,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    register_field_data, BoundarySide, CommPlugin, FieldDefaultPlugins, FieldRegistry,
    FieldRegistryPlugin, FvMesh, MeshScheduleSet, StructuredMesh, UniformMesh, UniformMeshConfig,
    Vec3,
};
use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
use grass_app::prelude::*;
use grass_app::ScheduleSetupSet;
use grass_mpi::CommResource;
use grass_scheduler::{Res, ResMut};
use std::fmt::Write as _;
use std::sync::Arc;

// ─── Bands, declared here and nowhere else ───────────────────────────────────

/// Gate 1 band: relative |dt_structured - dt_generic| across aspect ratios.
const DT_REL_TOL: f64 = 1.0e-13;
/// Gate 2 band: fitted observed order must sit in `1.0 +/- ORDER_TOL`.
const DESIGN_ORDER: f64 = 1.0;
const ORDER_TOL: f64 = 0.2;
/// Gate 2 band: the uniform and forest fitted orders must agree this closely.
const ORDER_MATCH_TOL: f64 = 0.15;

// ─── The Shu vortex, verbatim from the existing gates ────────────────────────

const GAMMA: f64 = 1.4;
const BETA: f64 = 5.0;
const DOMAIN: f64 = 10.0;
const MEAN_U: f64 = 0.5;
const MEAN_V: f64 = 0.5;
const T_FINAL: f64 = 1.0;
/// The CFL both existing vortex gates use. Matched across both meshes here.
const VORTEX_CFL: f64 = 0.3;

fn vortex_state(t: f64, x: Vec3) -> ConsVar {
    let eos = IdealGas { gamma: GAMMA, r_gas: 1.0 };
    let cx = 0.5 * DOMAIN + MEAN_U * t;
    let cy = 0.5 * DOMAIN + MEAN_V * t;
    let dx = x[0] - cx;
    let dy = x[1] - cy;
    let r2 = dx * dx + dy * dy;
    let f = (0.5 * (1.0 - r2)).exp();
    let du = -BETA / (2.0 * std::f64::consts::PI) * dy * f;
    let dv = BETA / (2.0 * std::f64::consts::PI) * dx * f;
    let dtemp = -(GAMMA - 1.0) * BETA * BETA / (8.0 * GAMMA * std::f64::consts::PI.powi(2))
        * (1.0 - r2).exp();
    let temp = 1.0 + dtemp;
    let rho = temp.powf(1.0 / (GAMMA - 1.0));
    let p = rho.powf(GAMMA);
    eos.prim_to_cons(&PrimVar::new(rho, MEAN_U + du, MEAN_V + dv, 0.0, p, temp))
}

fn vortex_bcs() -> BoundaryRegistry {
    BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicOutflow)
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with(BoundarySide::YLo, SupersonicOutflow)
        .with(BoundarySide::YHi, SupersonicOutflow)
        .with_axis(2, SlipWall)
}

// ─── The control: the estimate this change deleted ───────────────────────────

/// `cfl_generic_system` as it stood before 2026-12-05, kept **only** so the
/// before/after step-count audit below has a control. It is not registered by
/// any plugin and nothing else in the repo calls it.
fn legacy_cfl_generic_system<M: FvMesh>(
    mesh: Res<M>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    config: Res<SolverConfig>,
    comm: Res<CommResource>,
    mut sstate: ResMut<SolverState>,
) {
    if sstate.rk_stage != RkStage::First {
        return;
    }
    if let Some(dt) = config.fixed_dt {
        sstate.dt = dt;
        return;
    }
    let state = reg.get::<CfdState>().expect("CfdState not registered");
    let eos: &dyn Eos = &*eos.0;
    let mut lambda_max = 0.0f64;
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let u = &state.u[c];
        if u.rho <= 0.0 {
            continue;
        }
        let h = mesh.cell_volume(c).cbrt();
        let vel = u.velocity();
        let speed = (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]).sqrt();
        lambda_max = lambda_max.max(3.0 * (speed + eos.sound_speed(u)) / h);
    }
    let dt_local = if lambda_max > 0.0 { config.cfl / lambda_max } else { f64::INFINITY };
    sstate.dt = comm.all_reduce_min_f64(dt_local);
}

// ─── Gate 1: the two paths on the same uniform mesh ──────────────────────────

/// A probe field with all three velocity components non-zero and unequal, and a
/// density/pressure variation, so every term of the directional sum is exercised
/// and the maximising cell is interior. Coordinates are normalised by the box so
/// the same field is sampled at every aspect ratio.
fn probe_state(x: Vec3, lo: Vec3, hi: Vec3) -> ConsVar {
    let eos = IdealGas { gamma: GAMMA, r_gas: 1.0 };
    let s = |i: usize| (x[i] - lo[i]) / (hi[i] - lo[i]);
    let tau = std::f64::consts::TAU;
    let rho = 1.0 + 0.30 * (tau * s(0)).sin() * (tau * s(1)).cos();
    let u = 0.70 + 0.25 * (tau * s(0)).cos();
    let v = -0.40 + 0.20 * (tau * s(1)).sin();
    let w = 0.25 + 0.10 * (tau * s(2)).cos();
    let p = 1.0 + 0.20 * (tau * s(2)).sin() * (tau * s(0)).cos();
    let t = p / (rho * eos.r_gas);
    eos.prim_to_cons(&PrimVar::new(rho, u, v, w, p, t))
}

struct AspectCase {
    name: &'static str,
    n: [usize; 3],
    lo: Vec3,
    hi: Vec3,
}

impl AspectCase {
    fn spacing(&self) -> [f64; 3] {
        [
            (self.hi[0] - self.lo[0]) / self.n[0] as f64,
            (self.hi[1] - self.lo[1]) / self.n[1] as f64,
            (self.hi[2] - self.lo[2]) / self.n[2] as f64,
        ]
    }
}

/// Three cell aspect ratios `dx : dy : dz`: cubic, mildly anisotropic, and
/// extreme (four orders of magnitude between the thinnest and thickest axis).
///
/// Every extent and cell count here is deliberately **non-dyadic** — 0.9/12,
/// 2.3/17, 37/7 and so on. An earlier draft used powers of two, and the generic
/// path's `h_i = V / S_i` then came out *bitwise* equal to `dx_i` because every
/// product and quotient was exact in binary. That is a true result but a vacuous
/// test: it would pass even if the two formulas disagreed at the ulp level on
/// real geometry. With these spacings `V / S_i` genuinely rounds.
fn aspect_cases() -> Vec<AspectCase> {
    vec![
        AspectCase { name: "1:1:1", n: [12, 12, 12], lo: [0.0; 3], hi: [0.9, 0.9, 0.9] },
        AspectCase { name: "1:1.76:0.37", n: [13, 17, 11], lo: [0.0; 3], hi: [1.0, 2.3, 0.31] },
        AspectCase { name: "1:0.011:58", n: [11, 13, 7], lo: [0.0; 3], hi: [1.0, 0.013, 37.0] },
    ]
}

/// Build a `UniformMesh` app carrying nothing but the chosen CFL system, run one
/// scheduler pass, and read the resulting `dt`.
fn uniform_dt(case: &AspectCase, generic: bool) -> f64 {
    let mesh = UniformMeshConfig {
        nx: case.n[0],
        ny: case.n[1],
        nz: case.n[2],
        ng: 2,
        bounds_lo: case.lo,
        bounds_hi: case.hi,
        y_edges: None,
        z_edges: None,
    };
    let (lo, hi) = (case.lo, case.hi);
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(move |x: Vec3| probe_state(x, lo, hi)))
        .add_plugins(IdealGasPlugin);
    app.add_resource(SolverState::default());
    app.add_resource(SolverConfig { cfl: 0.4, fixed_dt: None, viscous: false, muscl: false });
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

/// Diagnostic (reported, not gated): the worst relative error of the
/// face-geometry directional size `h_i = V / S_i` against the mesh's own
/// `spacing(i, ..)`, over every interior cell.
fn directional_size_error(case: &AspectCase) -> f64 {
    let cfg = UniformMeshConfig {
        nx: case.n[0],
        ny: case.n[1],
        nz: case.n[2],
        ng: 2,
        bounds_lo: case.lo,
        bounds_hi: case.hi,
        y_edges: None,
        z_edges: None,
    };
    let mesh = UniformMesh::from_config(&cfg);
    let h = directional_cell_sizes(&mesh);
    let [ni, nj, nk] = mesh.dims();
    let mut worst = 0.0f64;
    for i in 0..ni {
        for j in 0..nj {
            for k in 0..nk {
                let c = mesh.idx(i, j, k);
                let want = [mesh.spacing(0, i), mesh.spacing(1, j), mesh.spacing(2, k)];
                for a in 0..3 {
                    worst = worst.max(((h[c][a] - want[a]) / want[a]).abs());
                }
            }
        }
    }
    worst
}

// ─── Gate 2 + the audit: vortex runs on both meshes ──────────────────────────

/// Uniform `N x N x 1` slab, cubic cells, through the structured plugin stack
/// (`SolverPlugin` -> `cfl_system`). Returns `(L1 density error, completed steps)`.
fn uniform_vortex(n: usize) -> (f64, u64) {
    let mesh = UniformMeshConfig {
        nx: n,
        ny: n,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.0, 0.0],
        bounds_hi: [DOMAIN, DOMAIN, DOMAIN / n as f64],
        y_edges: None,
        z_edges: None,
    };
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(|x: Vec3| vortex_state(0.0, x)))
        .add_plugins(IdealGasPlugin)
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(vortex_bcs()))
        .add_plugins(FluxPlugin::<UniformMesh>::rusanov())
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: VORTEX_CFL,
            fixed_dt: None,
            viscous: false,
            muscl: false,
        }));
    app.prepare();

    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= T_FINAL {
            break;
        }
        for _ in 0..3 {
            app.run();
        }
    }

    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let sstate = app.get_resource_ref::<SolverState>().unwrap();
    let (t, steps) = (sstate.time, sstate.step);
    let [ni, nj, _] = mesh.dims();
    let (mut num, mut vol) = (0.0, 0.0);
    for j in 0..nj {
        for i in 0..ni {
            let c = mesh.idx(i, j, 0);
            let exact = vortex_state(t, mesh.cell_centroid(c));
            let cv = mesh.cell_volume(c);
            num += (state.u[c].rho - exact.rho).abs() * cv;
            vol += cv;
        }
    }
    assert!(
        state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0),
        "uniform vortex at N={n} went non-physical",
    );
    (num / vol, steps)
}

fn resize_forest(mesh: Res<ForestMesh>, reg: Res<FieldRegistry>) {
    reg.resize_all(mesh.n_cells_total());
}

/// The forest of `crates/test_cfd/tests/p4est_isentropic_vortex_order.rs`,
/// reproduced (that file is not edited). `refine = false` gives the uniform
/// forest at the same base resolution.
fn vortex_forest(base_n: usize, refine: bool) -> ForestMesh {
    let mut grid = ForestGrid::new(ForestLayout {
        trees_x: base_n as i32,
        trees_y: base_n as i32,
        trees_z: 1,
        xmin: 0.0,
        xmax: DOMAIN,
        ymin: 0.0,
        ymax: DOMAIN,
        zmin: 0.0,
        zmax: DOMAIN / base_n as f64,
        min_level: 0,
    })
    .expect("p4est forest");
    if refine {
        grid.refine(1, |cx, cy, _cz, _h| {
            (2.5..=7.5).contains(&cx) && (2.5..=7.5).contains(&cy)
        });
    }
    ForestMesh::new(grid)
}

/// Hand-wired forest app, matching the existing p4est gate's wiring exactly
/// except for which CFL system is installed.
fn forest_vortex(base_n: usize, refine: bool, legacy: bool) -> (f64, u64, usize) {
    let eos = IdealGas { gamma: GAMMA, r_gas: 1.0 };
    let mesh = vortex_forest(base_n, refine);

    let mut app = App::new();
    app.add_plugins(CommPlugin);
    app.add_plugins(FieldRegistryPlugin);
    app.add_resource(mesh);
    app.add_resource(EosResource(Arc::new(eos)));
    app.add_resource(RiemannFluxResource(Arc::new(Rusanov)));
    app.add_resource(TimeIntegratorResource(Arc::new(Rk3Integrator)));
    app.add_resource(SolverState::default());
    app.add_resource(SolverConfig {
        cfl: VORTEX_CFL,
        fixed_dt: None,
        viscous: false,
        muscl: false,
    });
    app.add_resource(vortex_bcs());
    register_field_data!(app, CfdState::default());

    app.add_setup_system(resize_forest, ScheduleSetupSet::Setup);
    if legacy {
        app.add_update_system(legacy_cfl_generic_system::<ForestMesh>, MeshScheduleSet::Setup);
    } else {
        app.add_update_system(cfl_generic_system::<ForestMesh>, MeshScheduleSet::Setup);
    }
    app.add_update_system(halo_system::<ForestMesh>, MeshScheduleSet::Halo);
    app.add_update_system(boundary_system::<ForestMesh>, MeshScheduleSet::Boundary);
    app.add_update_system(zero_rhs_system::<ForestMesh>, MeshScheduleSet::PreFlux);
    app.add_update_system(flux_system::<ForestMesh>, MeshScheduleSet::Flux);
    app.add_update_system(update_system, MeshScheduleSet::Update);
    app.prepare();

    let n_cells = {
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut state = reg.get_mut::<CfdState>().unwrap();
        for c in 0..mesh.n_cells_total() {
            state.u[c] = vortex_state(0.0, mesh.cell_centroid(c));
        }
        mesh.n_local_cells()
    };

    loop {
        let t = app.get_resource_ref::<SolverState>().unwrap().time;
        if t >= T_FINAL {
            break;
        }
        for _ in 0..3 {
            app.run();
        }
    }

    let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let sstate = app.get_resource_ref::<SolverState>().unwrap();
    let (t, steps) = (sstate.time, sstate.step);
    let (mut num, mut vol) = (0.0, 0.0);
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        let exact = vortex_state(t, mesh.cell_centroid(c));
        let cv = mesh.cell_volume(c);
        num += (state.u[c].rho - exact.rho).abs() * cv;
        vol += cv;
    }
    assert!(
        state.u.iter().all(|u| u.rho.is_finite() && u.rho > 0.0),
        "forest vortex at base N={base_n} went non-physical",
    );
    (num / vol, steps, n_cells)
}

fn fitted_order(ns: &[usize], errs: &[f64]) -> f64 {
    let xs: Vec<f64> = ns.iter().map(|&n| (n as f64).ln()).collect();
    let ys: Vec<f64> = errs.iter().map(|&e| e.ln()).collect();
    let m = xs.len() as f64;
    let sx: f64 = xs.iter().sum();
    let sy: f64 = ys.iter().sum();
    let sxx: f64 = xs.iter().map(|x| x * x).sum();
    let sxy: f64 = xs.iter().zip(&ys).map(|(x, y)| x * y).sum();
    -(m * sxy - sx * sy) / (m * sxx - sx * sx)
}

fn json_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.17e}")
    } else {
        "null".into()
    }
}

fn main() {
    let out_path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "examples/bench_cfl_consistency/results.json".into());

    println!("=== bench_cfl_consistency ===");
    println!(
        "bands declared in main.rs: dt_rel_tol={DT_REL_TOL:.1e}, order in \
         {:.2}..{:.2}, |order_uniform - order_forest| <= {ORDER_MATCH_TOL:.2}",
        DESIGN_ORDER - ORDER_TOL,
        DESIGN_ORDER + ORDER_TOL,
    );

    // ── Gate 1 ──────────────────────────────────────────────────────────────
    println!("\n-- GATE 1: cfl_system vs cfl_generic_system on the same UniformMesh --");
    println!(
        "  aspect(dx:dy:dz)   (dx, dy, dz)                              dt_structured      \
         dt_generic         rel.diff    h-vs-spacing"
    );
    let mut g1_rows = Vec::new();
    let mut g1_worst = 0.0f64;
    for case in aspect_cases() {
        let ds = uniform_dt(&case, false);
        let dg = uniform_dt(&case, true);
        let rel = ((ds - dg) / ds).abs();
        let herr = directional_size_error(&case);
        g1_worst = g1_worst.max(rel);
        let sp = case.spacing();
        println!(
            "  {:<17}  ({:.9e}, {:.9e}, {:.9e})  {:.12e}  {:.12e}  {:.3e}   {:.3e}",
            case.name, sp[0], sp[1], sp[2], ds, dg, rel, herr
        );
        g1_rows.push((case.name, ds, dg, rel, herr));
    }
    let gate1 = g1_worst <= DT_REL_TOL;
    println!(
        "  worst relative dt difference {g1_worst:.3e} (band <= {DT_REL_TOL:.1e}) -> {}",
        if gate1 { "PASS" } else { "FAIL" }
    );

    // ── Gate 2 ──────────────────────────────────────────────────────────────
    println!("\n-- GATE 2: Shu-vortex observed order, both meshes, matched CFL = {VORTEX_CFL} --");
    let uni_ns = [40usize, 80, 160, 320];
    let for_ns = [32usize, 64, 128, 256];

    println!("  uniform (cfl_system, UniformMesh):");
    let mut uni_errs: Vec<f64> = Vec::new();
    let mut uni_steps: Vec<u64> = Vec::new();
    for (k, &n) in uni_ns.iter().enumerate() {
        let (e, s) = uniform_vortex(n);
        if k == 0 {
            println!("    N={n:4}  L1={e:.6e}  steps={s}");
        } else {
            println!(
                "    N={n:4}  L1={e:.6e}  steps={s}  order={:.3}",
                (uni_errs[k - 1] / e).log2()
            );
        }
        uni_errs.push(e);
        uni_steps.push(s);
    }
    let uni_order = fitted_order(&uni_ns, &uni_errs);
    println!("    fitted order = {uni_order:.3}");

    println!("  forest (cfl_generic_system, ForestMesh, static level-1 AMR):");
    let mut for_errs: Vec<f64> = Vec::new();
    let mut for_steps: Vec<u64> = Vec::new();
    let mut for_cells: Vec<usize> = Vec::new();
    for (k, &n) in for_ns.iter().enumerate() {
        let (e, s, c) = forest_vortex(n, true, false);
        if k == 0 {
            println!("    base N={n:4}  L1={e:.6e}  steps={s}  cells={c}");
        } else {
            println!(
                "    base N={n:4}  L1={e:.6e}  steps={s}  cells={c}  order={:.3}",
                (for_errs[k - 1] / e).log2()
            );
        }
        for_errs.push(e);
        for_steps.push(s);
        for_cells.push(c);
    }
    let for_order = fitted_order(&for_ns, &for_errs);
    println!("    fitted order = {for_order:.3}");

    let lo = DESIGN_ORDER - ORDER_TOL;
    let hi = DESIGN_ORDER + ORDER_TOL;
    let uni_mono = uni_errs.windows(2).all(|w| w[1] < w[0]);
    let for_mono = for_errs.windows(2).all(|w| w[1] < w[0]);
    let order_gap = (uni_order - for_order).abs();
    let gate2 = uni_mono
        && for_mono
        && (lo..=hi).contains(&uni_order)
        && (lo..=hi).contains(&for_order)
        && order_gap <= ORDER_MATCH_TOL;
    println!(
        "  monotone: uniform={uni_mono} forest={for_mono}; orders {uni_order:.3} / {for_order:.3} \
         (band {lo:.2}..{hi:.2}); gap {order_gap:.3} (band <= {ORDER_MATCH_TOL:.2}) -> {}",
        if gate2 { "PASS" } else { "FAIL" }
    );

    // ── Audit (reported, NOT gated) ─────────────────────────────────────────
    //
    // The matched pair: the Shu vortex on the existing p4est gate's base-64
    // level-1 forest (finest spacing DOMAIN/128) and on a uniform 128x128x1 slab
    // with the same finest spacing, same CFL, same flux, same integrator.
    println!("\n-- AUDIT (reported, not gated): matched AMR vs uniform step counts --");
    let (amr_err_new, amr_steps_new, amr_cells) = forest_vortex(64, true, false);
    let (amr_err_old, amr_steps_old, _) = forest_vortex(64, true, true);
    let (uni_err_128, uni_steps_128) = uniform_vortex(128);
    println!(
        "  AMR  forest base 64 + level 1 ({amr_cells} cells, finest dx = DOMAIN/128):\n\
         \x20   before (3(|V|+a)/V^(1/3)): {amr_steps_old} steps, L1 {amr_err_old:.6e}\n\
         \x20   after  (sum_i (|u_i|+a)/h_i): {amr_steps_new} steps, L1 {amr_err_new:.6e}"
    );
    println!(
        "  uniform 128x128x1 (same finest dx, structured path):\n\
         \x20   before and after (formula unchanged on this path): {uni_steps_128} steps, \
         L1 {uni_err_128:.6e}"
    );
    let ratio_old = amr_steps_old as f64 / uni_steps_128 as f64;
    let ratio_new = amr_steps_new as f64 / uni_steps_128 as f64;
    println!(
        "  AMR/uniform step-count ratio: before {ratio_old:.4}, after {ratio_new:.4} \
         (1.0 = the two paths take the same step)"
    );

    // ── Verdict + machine-readable results ──────────────────────────────────
    let pass = gate1 && gate2;
    println!(
        "\nGATE 1 dt consistency: {}\nGATE 2 order preservation: {}\nbench_cfl_consistency: {}",
        if gate1 { "PASS" } else { "FAIL" },
        if gate2 { "PASS" } else { "FAIL" },
        if pass { "PASS" } else { "FAIL" }
    );

    let mut j = String::new();
    j.push_str("{\n");
    let _ = writeln!(j, "  \"dt_rel_tol\": {},", json_f64(DT_REL_TOL));
    let _ = writeln!(j, "  \"design_order\": {DESIGN_ORDER}, \"order_tol\": {ORDER_TOL}, \"order_match_tol\": {ORDER_MATCH_TOL},");
    let _ = writeln!(j, "  \"vortex_cfl\": {VORTEX_CFL},");
    j.push_str("  \"gate1_dt_consistency\": {\n    \"cases\": [\n");
    for (i, (name, ds, dg, rel, herr)) in g1_rows.iter().enumerate() {
        let _ = writeln!(
            j,
            "      {{\"aspect\": \"{name}\", \"dt_structured\": {}, \"dt_generic\": {}, \"rel_diff\": {}, \"h_vs_spacing_rel\": {}}}{}",
            json_f64(*ds),
            json_f64(*dg),
            json_f64(*rel),
            json_f64(*herr),
            if i + 1 == g1_rows.len() { "" } else { "," }
        );
    }
    let _ = write!(
        j,
        "    ],\n    \"worst_rel_diff\": {},\n    \"pass\": {gate1}\n  }},\n",
        json_f64(g1_worst)
    );
    j.push_str("  \"gate2_order\": {\n");
    let _ = writeln!(
        j,
        "    \"uniform\": {{\"n\": {:?}, \"l1\": [{}], \"steps\": {:?}, \"fitted_order\": {}}},",
        uni_ns,
        uni_errs.iter().map(|v| json_f64(*v)).collect::<Vec<String>>().join(", "),
        uni_steps,
        json_f64(uni_order)
    );
    let _ = writeln!(
        j,
        "    \"forest\": {{\"base_n\": {:?}, \"l1\": [{}], \"steps\": {:?}, \"cells\": {:?}, \"fitted_order\": {}}},",
        for_ns,
        for_errs.iter().map(|v| json_f64(*v)).collect::<Vec<String>>().join(", "),
        for_steps,
        for_cells,
        json_f64(for_order)
    );
    let _ = write!(
        j,
        "    \"order_gap\": {}, \"pass\": {gate2}\n  }},\n",
        json_f64(order_gap)
    );
    let _ = write!(
        j,
        "  \"audit_matched_amr_vs_uniform\": {{\n    \"case\": \"Shu isentropic vortex, p4est gate's base-64 level-1 forest vs uniform 128x128x1, CFL {VORTEX_CFL}\",\n\
         \x20   \"amr_steps_before\": {amr_steps_old}, \"amr_steps_after\": {amr_steps_new},\n\
         \x20   \"amr_l1_before\": {}, \"amr_l1_after\": {},\n\
         \x20   \"uniform_steps\": {uni_steps_128}, \"uniform_l1\": {},\n\
         \x20   \"ratio_before\": {}, \"ratio_after\": {}\n  }},\n",
        json_f64(amr_err_old),
        json_f64(amr_err_new),
        json_f64(uni_err_128),
        json_f64(ratio_old),
        json_f64(ratio_new)
    );
    let _ = write!(j, "  \"pass\": {pass}\n}}\n");
    if let Some(dir) = std::path::Path::new(&out_path).parent() {
        let _ = std::fs::create_dir_all(dir);
    }
    match std::fs::write(&out_path, &j) {
        Ok(()) => println!("wrote {out_path}"),
        Err(e) => eprintln!("could not write {out_path}: {e}"),
    }

    if !pass {
        std::process::exit(1);
    }
}
