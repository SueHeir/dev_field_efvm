//! The default second-order flux keeps a Mach 6.47 flow past a cylinder physical, and gives
//! the undecomposed flow when the body crosses the rank seams.
//!
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use field_core::{
    BoundarySide, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, StructuredMesh, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_boundary::{
    BoundaryRegistry, SlipWall, StructuredBoundaryPlugin, SupersonicInflow, SupersonicOutflow,
};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::{Cylinder, CylinderIbmPlugin, GhostCellIbmPluginFor};
use field_efvm_solver::{
    record_unusable_states, unusable_state, CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin,
    ReconScratch, ReconstructionConfig, SlopeLimiter, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, ConsVar, PrimVar, SolidMask};
use grass_app::prelude::*;
use grass_mpi::{CommResource, SingleProcessComm};

const N: usize = 64;
const STEPS: usize = 150;
const BAND: f64 = 1.0e-11;

struct Undecomposed;

impl Plugin for Undecomposed {
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

/// The cylinder sits on the point where four ranks meet.
fn build(serial: bool, recon: ReconstructionConfig) -> App {
    let (rho, p) = (1.0, 1.0e5);
    let u = 6.47 * (1.4f64 * p / rho).sqrt();
    let stream = IdealGas::air().prim_to_cons(&PrimVar::new(rho, u, 0.0, 0.0, p, 0.0));
    let mut app = App::new();
    if serial {
        app.add_plugins(Undecomposed);
    } else {
        app.add_plugins(CommPlugin);
    }
    app.add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(UniformMeshConfig {
            nx: N,
            ny: N,
            nz: 1,
            ng: 4,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 1.0, 1.0 / N as f64],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(CfdStatePlugin::new(move |_| stream))
        .add_plugins(GhostCellIbmPluginFor::<UniformMesh>::new())
        .add_plugins(CylinderIbmPlugin::new(Cylinder { center_xy: [0.52, 0.51], radius: 0.13 }, stream))
        .add_plugins(
            MusclPlugin::<UniformMesh>::hllc()
                .with_limiter(SlopeLimiter::MonotonizedCentral)
                .with_reconstruction(recon),
        );
    let sides = BoundaryRegistry::default()
        .with(BoundarySide::XLo, SupersonicInflow { rho, u, v: 0.0, w: 0.0, p })
        .with(BoundarySide::XHi, SupersonicOutflow)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SlipWall);
    app.add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(sides))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.3,
            fixed_dt: None,
            viscous: false,
        }));
    record_unusable_states(&mut app);
    app.prepare();
    app
}

fn components(u: &ConsVar) -> [f64; 5] {
    [u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_e]
}

/// Largest difference over the owned gas cells of all ranks, scaled by the free stream.
fn difference(part: &App, whole: &App) -> f64 {
    let (mesh, mesh_w) =
        (part.get_resource_ref::<UniformMesh>().unwrap(), whole.get_resource_ref::<UniformMesh>().unwrap());
    let (reg, reg_w) =
        (part.get_resource_ref::<FieldRegistry>().unwrap(), whole.get_resource_ref::<FieldRegistry>().unwrap());
    let (u, u_w) = (reg.expect::<CfdState>("CfdState"), reg_w.expect::<CfdState>("CfdState"));
    let solid = reg.expect::<SolidMask>("SolidMask");
    let stream = components(&u_w.u[mesh_w.idx(0, 0, 0)]);
    let scale = [stream[0], stream[1], stream[1], stream[1], stream[4]];
    let mut worst = 0.0f64;
    for c in (0..mesh.n_cells_total()).filter(|&c| mesh.is_local_cell(c) && !solid.solid[c]) {
        let x = mesh.cell_centroid(c);
        let at = |a: usize| (x[a] * N as f64) as usize;
        let same = components(&u_w.u[mesh_w.idx(at(0), at(1), 0)]);
        for ((a, b), s) in components(&u.u[c]).into_iter().zip(same).zip(scale) {
            let d = (a - b).abs() / s;
            worst = if d.is_nan() { f64::INFINITY } else { worst.max(d) };
        }
    }
    -part.get_resource_ref::<CommResource>().unwrap().all_reduce_min_f64(-worst)
}

#[test]
fn the_default_survives_a_strong_bow_shock_on_every_rank_count() {
    let _mpi = cfd_test_harness::serialize_mpi();

    let mut unlimited = build(true, ReconstructionConfig::unlimited());
    for _ in 0..3 * STEPS {
        unlimited.run();
    }
    let without = unusable_state(&unlimited).map(|bad| bad.step);

    let default = ReconstructionConfig::default();
    let (mut part, mut whole) = (build(false, default), build(true, default));
    let mut limited = 0.0;
    for _ in 0..3 * STEPS {
        part.run();
        whole.run();
        let acts = part.get_resource_ref::<ReconScratch>().unwrap().clipped_cells as f64;
        limited += part.get_resource_ref::<CommResource>().unwrap().all_reduce_sum_f64(acts);
    }
    let with = unusable_state(&part).map(|bad| bad.step);
    let worst = difference(&part, &whole);
    let comm = part.get_resource_ref::<CommResource>().unwrap();
    if comm.rank() == 0 {
        println!(
            "ranks={}: without the clip unusable at step {without:?}, with it {with:?}; \
             limited cells per stage {:.1}, difference {worst:.1e}",
            comm.size(),
            limited / (3 * STEPS) as f64,
        );
    }
    drop(comm);
    grass_mpi::finalize_mpi();
    assert!(without.is_some(), "the case no longer needs the clip, so it tests nothing");
    assert!(limited > 0.0, "the clip never acted");
    assert_eq!(with, None, "the default went unusable");
    assert!(worst <= BAND, "difference {worst:e} from the undecomposed run");
}
