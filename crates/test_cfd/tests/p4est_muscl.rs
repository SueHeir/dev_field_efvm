//! MUSCL 2nd-order reconstruction on a real p4est AMR forest. A pressure pulse
//! sloshes in a closed (slip-wall) box whose centre is refined, so the pulse
//! repeatedly crosses a coarse/fine interface — exactly where 1st-order Rusanov
//! struggled. We assert (1) mass is conserved (closed box) with MUSCL, and
//! (2) MUSCL is **less dissipative** than the 1st-order flux — it retains a
//! higher peak pressure after the same number of steps, and (3) a strong shock that crosses a
//! seam does not disturb the gas ahead of it.
//! Integration test (own process) for `MPI_Init`.
//!
//! Every `#[test]` in this binary creates p4est/MPI state (`ForestGrid::new` builds
//! a `p4est` over the process communicator; the `App` adds an `MpiCommBackend` and
//! all-reduces the CFL `dt`), and libtest runs them concurrently. The production
//! path only ever calls MPI from one thread per process, which is all
//! `MPI_THREAD_SINGLE` — the level `grass_mpi`'s `mpi::initialize()` obtains —
//! permits, so each test takes the process-wide gate in
//! `cfd_test_harness::serialize_mpi` as its first statement. That is the same
//! defect, and the same fix, measured for the `field_efvm_solver` lib tests in
//! `examples/VERIFICATION.md`.

use field_efvm_boundary::{boundary_system, BoundaryPlugin, BoundaryRegistry, SlipWall};
use field_efvm_eos::{Eos, EosResource, IdealGas};
use field_efvm_riemann::Rusanov;
use field_efvm_solver::{
    cfl_generic_system, compute_slopes_system, flux_system, halo_system, muscl_flux_system,
    update_system, zero_rhs_system, CfdCorePlugin, EulerIntegrator, IdealGasPlugin,
    IntegratorPlugin, MusclPlugin, MusclSlopes, RiemannFluxResource, SlopeLimiter, SolverConfig,
    SolverState, TimeIntegratorResource,
};
use field_efvm_state::{CfdState, PrimVar};
use field_core::{
    register_field_data, BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh,
    MeshScheduleSet,
};
use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
use grass_app::prelude::*;
use grass_app::ScheduleSetupSet;
use grass_scheduler::Res;
use std::sync::Arc;

fn resize_forest(mesh: Res<ForestMesh>, reg: Res<FieldRegistry>) {
    reg.resize_all(mesh.n_cells_total());
}

/// Run the closed-box pulse for `steps` and return (total mass, peak pressure).
fn run_box(muscl: bool, steps: usize) -> (f64, f64) {
    let layout = ForestLayout {
        trees_x: 8,
        trees_y: 8,
        trees_z: 1,
        xmin: 0.0,
        xmax: 1.0,
        ymin: 0.0,
        ymax: 1.0,
        zmin: 0.0,
        zmax: 0.125,
        min_level: 0,
    };
    let mut grid = ForestGrid::new(layout).expect("forest");
    // Refine the central band so the pulse crosses coarse/fine interfaces.
    grid.refine(1, |cx, cy, _cz, _h| (cx - 0.5).abs() < 0.25 && (cy - 0.5).abs() < 0.25);
    let mesh = ForestMesh::new(grid);

    let eos = IdealGas::air();
    let pulse = |x: field_core::Vec3| {
        let r2 = (x[0] - 0.5).powi(2) + (x[1] - 0.5).powi(2);
        let p = if r2 < 0.1 * 0.1 { 2.0e5 } else { 1.0e5 };
        eos.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, p, p / 287.058))
    };

    let mut app = App::new();
    app.add_plugins(CommPlugin);
    app.add_plugins(FieldRegistryPlugin);
    app.add_resource(mesh);
    app.add_resource(EosResource(Arc::new(eos)));
    app.add_resource(RiemannFluxResource(Arc::new(Rusanov)));
    app.add_resource(TimeIntegratorResource(Arc::new(EulerIntegrator)));
    app.add_resource(SolverState::default());
    app.add_resource(SolverConfig { cfl: 0.2, fixed_dt: None, viscous: false });
    app.add_resource(MusclSlopes::default());
    app.add_resource(SlopeLimiter::default()); // minmod — the historical MUSCL limiter
    // Closed box: slip walls on all six sides ⇒ no boundary mass flux.
    let mut bcs = BoundaryRegistry::default();
    for side in [
        BoundarySide::XLo,
        BoundarySide::XHi,
        BoundarySide::YLo,
        BoundarySide::YHi,
        BoundarySide::ZLo,
        BoundarySide::ZHi,
    ] {
        bcs.set(side, SlipWall);
    }
    app.add_resource(bcs);
    register_field_data!(app, CfdState::default());

    app.add_setup_system(resize_forest, ScheduleSetupSet::Setup);
    app.add_update_system(cfl_generic_system::<ForestMesh>, MeshScheduleSet::Setup);
    app.add_update_system(halo_system::<ForestMesh>, MeshScheduleSet::Halo);
    app.add_update_system(boundary_system::<ForestMesh>, MeshScheduleSet::Boundary);
    app.add_update_system(zero_rhs_system::<ForestMesh>, MeshScheduleSet::PreFlux);
    if muscl {
        app.add_update_system(compute_slopes_system::<ForestMesh>, MeshScheduleSet::PreFlux);
        app.add_update_system(muscl_flux_system::<ForestMesh>, MeshScheduleSet::Flux);
    } else {
        app.add_update_system(flux_system::<ForestMesh>, MeshScheduleSet::Flux);
    }
    app.add_update_system(update_system, MeshScheduleSet::Update);

    app.prepare();
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        let mut s = reg.get_mut::<CfdState>().unwrap();
        for c in 0..mesh.n_cells_total() {
            s.u[c] = pulse(mesh.cell_centroid(c));
        }
    }
    for _ in 0..steps {
        app.run();
    }

    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    let mut mass = 0.0;
    let mut peak = 0.0f64;
    for c in 0..mesh.n_cells_total() {
        if !mesh.is_local_cell(c) {
            continue;
        }
        mass += state.u[c].rho * mesh.cell_volume(c);
        peak = peak.max(IdealGas::air().pressure(&state.u[c]));
    }
    (mass, peak)
}

#[test]
fn muscl_preserves_uniform_flow_on_the_forest() {
    let _mpi = cfd_test_harness::serialize_mpi();
    // Uniform field everywhere ⇒ every minmod slope is 0 ⇒ reconstruction is the
    // cell value ⇒ MUSCL must hold uniform flow exactly, just like 1st order.
    let layout = ForestLayout {
        trees_x: 4,
        trees_y: 4,
        trees_z: 1,
        xmin: 0.0,
        xmax: 1.0,
        ymin: 0.0,
        ymax: 1.0,
        zmin: 0.0,
        zmax: 0.25,
        min_level: 0,
    };
    let mut grid = ForestGrid::new(layout).expect("forest");
    grid.refine(1, |cx, cy, _cz, _h| ((cx - 0.5).powi(2) + (cy - 0.5).powi(2)).sqrt() < 0.22);
    let mesh = ForestMesh::new(grid);

    let eos = IdealGas::air();
    let u0 = eos.prim_to_cons(&PrimVar::new(1.0, 18.0, -7.0, 0.0, 100_000.0, 348.4));

    let mut app = App::new();
    app.add_plugins(CommPlugin);
    app.add_plugins(FieldRegistryPlugin);
    app.add_resource(mesh);
    app.add_resource(EosResource(Arc::new(eos)));
    app.add_resource(RiemannFluxResource(Arc::new(Rusanov)));
    app.add_resource(TimeIntegratorResource(Arc::new(EulerIntegrator)));
    app.add_resource(SolverState::default());
    app.add_resource(SolverConfig { cfl: 0.2, fixed_dt: None, viscous: false });
    app.add_resource(MusclSlopes::default());
    app.add_resource(SlopeLimiter::default()); // minmod — the historical MUSCL limiter
    app.add_resource(BoundaryRegistry::default()); // outflow
    register_field_data!(app, CfdState::default());

    app.add_setup_system(resize_forest, ScheduleSetupSet::Setup);
    app.add_update_system(cfl_generic_system::<ForestMesh>, MeshScheduleSet::Setup);
    app.add_update_system(halo_system::<ForestMesh>, MeshScheduleSet::Halo);
    app.add_update_system(boundary_system::<ForestMesh>, MeshScheduleSet::Boundary);
    app.add_update_system(zero_rhs_system::<ForestMesh>, MeshScheduleSet::PreFlux);
    app.add_update_system(compute_slopes_system::<ForestMesh>, MeshScheduleSet::PreFlux);
    app.add_update_system(muscl_flux_system::<ForestMesh>, MeshScheduleSet::Flux);
    app.add_update_system(update_system, MeshScheduleSet::Update);

    app.prepare();
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut s = reg.get_mut::<CfdState>().unwrap();
        for u in s.u.iter_mut() {
            *u = u0;
        }
    }
    for _ in 0..12 {
        app.run();
    }

    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.get::<CfdState>().unwrap();
    for (c, u) in state.u.iter().enumerate() {
        assert!(
            (u.rho - u0.rho).abs() < 1e-9
                && (u.rho_u - u0.rho_u).abs() < 1e-6
                && (u.rho_e - u0.rho_e).abs() < 1e-3,
            "MUSCL drifted from uniform at cell {c}: {u:?}",
        );
    }
}

#[test]
fn muscl_conserves_mass_and_is_less_dissipative_than_first_order() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let steps = 40;
    let (mass0, _) = run_box(true, 0); // initial mass
    let (mass_muscl, peak_muscl) = run_box(true, steps);
    let (mass_fo, peak_fo) = run_box(false, steps);

    // Closed box ⇒ MUSCL conserves mass.
    assert!(
        (mass_muscl - mass0).abs() / mass0 < 1e-10,
        "MUSCL lost mass in the closed box: {mass0} -> {mass_muscl}",
    );
    // 1st-order conserves mass too (sanity that the comparison is fair).
    assert!((mass_fo - mass0).abs() / mass0 < 1e-10, "1st-order lost mass: {mass0} -> {mass_fo}");

    // Both have diffused below the initial 2e5 peak, but MUSCL — being 2nd-order
    // — retains a strictly higher peak than the 1st-order flux.
    assert!(peak_muscl < 2.0e5 && peak_fo < 2.0e5, "pulse should have diffused");
    assert!(
        peak_muscl > peak_fo * 1.001,
        "MUSCL should be less dissipative: peak {peak_muscl:.1} vs 1st-order {peak_fo:.1}",
    );
}

/// Least density and pressure in the gas at rest ahead of a Mach 3 shock that moves along `normal`
/// over the seams of a refined band. Both are 1 in front of the shock.
fn least_ahead_of_the_shock(normal: [f64; 2]) -> [f64; 2] {
    let trees = 24;
    let mut grid = ForestGrid::new(ForestLayout {
        trees_x: trees,
        trees_y: trees,
        trees_z: 1,
        xmin: 0.0,
        xmax: 1.0,
        ymin: 0.0,
        ymax: 1.0,
        zmin: 0.0,
        zmax: 1.0 / trees as f64,
        min_level: 0,
    })
    .expect("forest");
    grid.refine(1, |x, _, _, _| (x - 0.5).abs() < 0.125);
    let gas = IdealGas::air();
    let squared = 9.0;
    let (rho, p) = (2.4 * squared / (0.4 * squared + 2.0), 1.0 + 2.8 / 2.4 * (squared - 1.0));
    let speed = 3.0 * 1.4f64.sqrt() * (1.0 - 1.0 / rho);
    let start = if normal[1] == 0.0 { 0.2 } else { 0.45 };
    let steps = 123;
    let mut app = App::new();
    app.add_plugins(CommPlugin).add_plugins(FieldRegistryPlugin).add_plugins(Mesh(
        std::sync::Mutex::new(Some(ForestMesh::new(grid))),
    ));
    app.add_plugins(IdealGasPlugin)
        .add_plugins(
            MusclPlugin::<ForestMesh>::hllc().with_limiter(SlopeLimiter::MonotonizedCentral),
        )
        .add_plugins(BoundaryPlugin::<ForestMesh>::new(
            BoundaryRegistry::default().with_axis(2, SlipWall),
        ))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(CfdCorePlugin::<ForestMesh>::new(
            SolverConfig { cfl: 0.3, fixed_dt: Some(0.08 / steps as f64), viscous: false },
            move |x| {
                let behind = normal[0] * x[0] + normal[1] * x[1] < start;
                gas.prim_to_cons(&if behind {
                    PrimVar::new(rho, speed * normal[0], speed * normal[1], 0.0, p, 0.0)
                } else {
                    PrimVar::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0)
                })
            },
        ));
    app.prepare();
    let mut least = [f64::INFINITY; 2];
    for _ in 0..steps {
        for _ in 0..3 {
            app.run();
        }
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let state = reg.expect::<CfdState>("CfdState");
        for c in (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c)) {
            let x = mesh.cell_centroid(c);
            // Away from the outflow, which the oblique shock leaves at an angle.
            if (0..2).all(|a| (x[a] - 0.5).abs() < 0.3) {
                least[0] = least[0].min(state.u[c].rho);
                least[1] = least[1].min(gas.pressure(&state.u[c]));
            }
        }
    }
    least
}

struct Mesh(std::sync::Mutex<Option<ForestMesh>>);

impl Plugin for Mesh {
    fn build(&self, app: &mut App) {
        app.add_resource(self.0.lock().unwrap().take().unwrap());
    }
    fn provides(&self) -> Vec<&str> {
        vec!["mesh"]
    }
}

#[test]
fn a_shock_over_a_seam_leaves_the_gas_ahead_undisturbed() {
    let _mpi = cfd_test_harness::serialize_mpi();
    for normal in [[1.0, 0.0], [0.8944271909999159, 0.4472135954999579]] {
        let least = least_ahead_of_the_shock(normal);
        println!("shock along {normal:?}: least density and pressure {least:?}");
        // Meshes without a seam dip by 2e-6 to 4e-6 for the oblique shock.
        assert!(least.iter().all(|&v| v > 1.0 - 1e-5), "shock along {normal:?}: {least:?}");
    }
}
