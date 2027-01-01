//! On a refined p4est forest, second-order slopes use the wall cells written in `PreFlux` of the
//! same stage, whether the flux or the wall is registered first.
//!
//! The immersed-body plugins need a structured mesh, so a small system writes the wall here.
//! `.github/scripts/rank-seam-tests.sh --forest` runs this on 1, 2 and 4 ranks.

use std::sync::Arc;

use field_core::{
    register_field_data, CartesianMesh, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh,
    MeshScheduleSet, Vec3,
};
use field_efvm_boundary::{boundary_system, BoundaryRegistry, SlipWall};
use field_efvm_eos::{Eos, EosResource, IdealGas};
use field_efvm_riemann::Hllc;
use field_efvm_solver::{
    add_guarded_muscl_systems, add_muscl_systems, cfl_generic_system, halo_system, update_system,
    zero_rhs_system, PositivityClip, ReconstructVars, ReconstructionConfig, Rk3Integrator,
    RiemannFluxResource, SlopeLimiter, SolverConfig, SolverState, TimeIntegratorResource,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask};
use field_p4est::{ForestGrid, ForestLayout, ForestMesh};
use grass_app::prelude::*;
use grass_app::ScheduleSetupSet;
use grass_scheduler::Res;

fn resize(mesh: Res<ForestMesh>, reg: Res<FieldRegistry>) {
    reg.resize_all(mesh.n_cells_total());
}

/// Says that the app has what the flux plugins ask for; the resources are added by hand.
struct ByHand;

impl Plugin for ByHand {
    fn build(&self, _: &mut App) {}
    fn provides(&self) -> Vec<&str> {
        vec!["mesh", "eos", "field_efvm_state"]
    }
}

fn in_wall(x: Vec3) -> bool {
    (0.55..0.72).contains(&x[0]) && (0.3..0.6).contains(&x[1])
}

/// Every wall cell mirrors the present state of its lower `x` neighbour.
fn write_wall(mesh: Res<ForestMesh>, reg: Res<FieldRegistry>) {
    let mut state = reg.expect_mut::<CfdState>("CfdState");
    let mask = reg.expect::<SolidMask>("SolidMask");
    for c in (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c) && mask.solid[c]) {
        if let Some(&n) = mesh.axis_neighbors(c, 0, false).first() {
            let u = state.u[n];
            state.u[c] = ConsVar { rho_u: -u.rho_u, rho_v: -u.rho_v, ..u };
        }
    }
}

fn run(recon: ReconstructionConfig, guard: bool, flux_first: bool) -> Vec<[u64; 5]> {
    // Before the forest, so that the communicator starts and ends MPI.
    let mut app = App::new();
    app.add_plugins(CommPlugin).add_plugins(FieldRegistryPlugin).add_plugins(ByHand);
    let mut grid = ForestGrid::new(ForestLayout {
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
    })
    .expect("forest");
    grid.refine(1, |x, y, _, _| (x - 0.5).abs() < 0.25 && (y - 0.5).abs() < 0.25);
    let gas = IdealGas::air();
    app.add_resource(ForestMesh::new(grid));
    app.add_resource(EosResource(Arc::new(gas)));
    app.add_resource(RiemannFluxResource(Arc::new(Hllc)));
    app.add_resource(TimeIntegratorResource(Arc::new(Rk3Integrator)));
    app.add_resource(SolverState::default());
    app.add_resource(SolverConfig { cfl: 0.2, fixed_dt: None, viscous: false });
    app.add_resource(SlopeLimiter::MonotonizedCentral);
    app.add_resource((0..3).fold(BoundaryRegistry::default(), |b, a| b.with_axis(a, SlipWall)));
    register_field_data!(app, CfdState::default());
    register_field_data!(app, SolidMask::default());
    app.add_setup_system(resize, ScheduleSetupSet::Setup);
    app.add_update_system(cfl_generic_system::<ForestMesh>, MeshScheduleSet::Setup);
    app.add_update_system(halo_system::<ForestMesh>, MeshScheduleSet::Halo);
    app.add_update_system(boundary_system::<ForestMesh>, MeshScheduleSet::Boundary);
    app.add_update_system(zero_rhs_system::<ForestMesh>, MeshScheduleSet::PreFlux);
    let flux = match guard {
        true => add_guarded_muscl_systems::<ForestMesh>,
        false => add_muscl_systems::<ForestMesh>,
    };
    if flux_first {
        flux(&mut app, recon);
    }
    app.add_update_system(write_wall, MeshScheduleSet::PreFlux);
    if !flux_first {
        flux(&mut app, recon);
    }
    app.add_update_system(update_system, MeshScheduleSet::Update);
    app.prepare();
    let owned: Vec<usize> = {
        let mesh = app.get_resource_ref::<ForestMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        let mut mask = reg.expect_mut::<SolidMask>("SolidMask");
        for c in 0..mesh.n_cells_total() {
            let x = mesh.cell_centroid(c);
            let p = 1.0e5 * (1.0 + 0.5 * (-((x[0] - 0.4).powi(2) + (x[1] - 0.5).powi(2)) / 0.02).exp());
            state.u[c] = gas.prim_to_cons(&PrimVar::new(1.0, 80.0, 20.0, 0.0, p, 0.0));
            mask.solid[c] = in_wall(x);
        }
        (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c)).collect()
    };
    for _ in 0..30 {
        app.run();
    }
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let bits = |u: ConsVar| [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e].map(f64::to_bits);
    owned.into_iter().map(|c| bits(state.u[c])).collect()
}

#[test]
fn slopes_do_not_depend_on_the_registration_order() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let primitive =
        ReconstructionConfig { vars: ReconstructVars::Primitive, clip: PositivityClip::default() };
    for (name, recon, guard) in [
        ("unlimited", ReconstructionConfig::unlimited(), false),
        ("guarded", ReconstructionConfig::unlimited(), true),
        ("default", ReconstructionConfig::default(), false),
        ("primitive", primitive, false),
    ] {
        let (wall_first, flux_first) = (run(recon, guard, false), run(recon, guard, true));
        assert!(wall_first.iter().flatten().all(|&b| f64::from_bits(b).is_finite()), "{name}");
        let differ = wall_first.iter().zip(&flux_first).filter(|(a, b)| a != b).count();
        assert_eq!(differ, 0, "{name}: {differ} of {} cells differ", wall_first.len());
    }
    grass_mpi::finalize_mpi();
}
