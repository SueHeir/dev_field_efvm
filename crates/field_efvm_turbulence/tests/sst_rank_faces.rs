#![cfg(feature = "mpi_backend")]

use std::{process::Command, sync::Arc};

use field_core::{
    BoundarySide, Face, FieldData, FieldRegistry, FvMesh, HaloPlan, MeshScheduleSet,
    StructuredMesh, UniformMesh, UniformMeshConfig, Vec3,
};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_solver::halo_system;
use field_efvm_state::{CfdState, EddyViscosity, PrimVar};
use field_efvm_turbulence::{
    init_sst_system, sst_prepare_system, InitSst, SstBc, SstBoundaryRegistry, SstConfig, SstState,
    SstVar, SstWorkspace, WallDistance, WallDistanceSpec,
};
use grass_app::prelude::*;
use grass_mpi::{finalize_mpi, get_mpi_world, CommResource, MpiCommBackend};

fn world() -> CommResource {
    CommResource(Box::new(MpiCommBackend::new(get_mpi_world())))
}

fn initial([x, y, _]: Vec3) -> (f64, f64) {
    (1.0 + x + y, 100.0 + 2.0 * x + y)
}

fn setup<M: StructuredMesh>(mesh: M, comm: CommResource) -> App {
    let gas = IdealGas::air();
    let mut reg = FieldRegistry::new();
    let mut cfd = CfdState::default();
    let mut sst = SstState::default();
    let mut eddy = EddyViscosity::default();
    let n = mesh.n_cells_total();
    cfd.resize(n);
    sst.resize(n);
    eddy.resize(n);
    cfd.u
        .fill(gas.prim_to_cons(&PrimVar::new(1.0, 0.0, 0.0, 0.0, 1e5, 0.0)));
    reg.register(cfd);
    reg.register(sst);
    reg.register(eddy);
    let mut app = App::new();
    app.add_resource(mesh);
    app.add_resource(comm);
    app.add_resource(reg);
    app.add_resource(gas);
    app.add_resource(Viscosity::Constant(1e-5));
    app.add_resource(InitSst(Arc::new(initial)));
    app.add_resource(SstConfig::default());
    app.add_resource(SstBoundaryRegistry::default().with(BoundarySide::XLo, SstBc::Wall));
    app.add_resource(WallDistanceSpec::FromBoundaries);
    app.add_resource(WallDistance::default());
    app.add_resource(SstWorkspace::default());
    app.add_setup_system(init_sst_system::<M>, ScheduleSetupSet::PostSetup);
    app.add_update_system(halo_system::<M>, MeshScheduleSet::Halo);
    app.add_update_system(sst_prepare_system::<M>, MeshScheduleSet::PreFlux);
    app.prepare();
    app
}

// UniformMesh refuses a zero-length partition. Exercise setup on a participant
// with no cells and no wall points while rank zero owns the entire mesh.
#[derive(Default)]
struct Empty(HaloPlan);

impl FvMesh for Empty {
    fn n_local_cells(&self) -> usize {
        0
    }
    fn n_cells_total(&self) -> usize {
        0
    }
    fn is_local_cell(&self, _: usize) -> bool {
        false
    }
    fn cell_volume(&self, _: usize) -> f64 {
        unreachable!()
    }
    fn cell_centroid(&self, _: usize) -> Vec3 {
        unreachable!()
    }
    fn for_each_face(&self, _: &mut dyn FnMut(&Face)) {}
    fn halo_plan(&self) -> &HaloPlan {
        &self.0
    }
}

impl StructuredMesh for Empty {
    fn dims(&self) -> [usize; 3] {
        [0; 3]
    }
    fn total_dims(&self) -> [usize; 3] {
        [0; 3]
    }
    fn n_ghost(&self) -> usize {
        0
    }
    fn idx(&self, _: usize, _: usize, _: usize) -> usize {
        unreachable!()
    }
    fn idx_raw(&self, _: usize, _: usize, _: usize) -> usize {
        unreachable!()
    }
    fn spacing(&self, _: usize, _: usize) -> f64 {
        unreachable!()
    }
    fn locate(&self, _: Vec3) -> Option<([usize; 3], [f64; 3])> {
        None
    }
}

fn check(dir: &str) -> Vec<String> {
    let comm = world();
    let (rank, size) = (comm.rank(), comm.size());
    let cfg = UniformMeshConfig {
        nx: 16,
        ny: 2,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [16.0, 2.0, 1.0],
        x_edges: None,
        y_edges: None,
        z_edges: None,
    };
    if rank == 0 {
        setup(UniformMesh::from_config(&cfg), world());
    } else {
        let empty = setup(Empty::default(), world());
        assert!(empty
            .get_resource_ref::<WallDistance>()
            .unwrap()
            .d
            .is_empty());
    }

    let mesh = UniformMesh::from_config_decomposed(&cfg, [size, 1, 1], [rank, 0, 0]);
    let mut app = setup(mesh, comm);
    {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut sst = reg.expect_mut::<SstState>("sst");
        let mut eddy = reg.expect_mut::<EddyViscosity>("eddy");
        for link in &mesh.halo_plan().links {
            for &c in &link.recv_cells {
                sst.q[c] = SstVar::ZERO;
                eddy.k[c] = 0.0;
                eddy.mu_t[c] = 0.0;
            }
        }
    }
    app.run();
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let sst = reg.expect::<SstState>("sst");
    let eddy = reg.expect::<EddyViscosity>("eddy");
    let dist = app.get_resource_ref::<WallDistance>().unwrap();
    let mut errors = Vec::new();
    let mut ghosts = 0;
    for c in 0..mesh.n_cells_total() {
        let p = mesh.cell_centroid(c);
        if !(0..3).all(|a| (0.0..cfg.bounds_hi[a]).contains(&p[a])) {
            continue;
        }
        let ghost = !mesh.is_local_cell(c);
        ghosts += usize::from(ghost);
        // At unit density, with the only wall at x=0, the serial values
        // are exact dyadic numbers at every global cell centre.
        let (k, w) = initial(p);
        let mut compare = |name: &str, got: f64, want: f64| {
            let ok = if size == 1 {
                got.to_bits() == want.to_bits()
            } else {
                (got - want).abs() <= 1e-12
            };
            if !ok {
                errors.push(format!(
                    "rank={rank} x={} ghost={ghost} {name}: got {got}, expected {want}",
                    p[0]
                ));
            }
        };
        compare("k", sst.q[c].rho_k, k);
        compare("omega", sst.q[c].rho_omega, w);
        compare("distance", dist.d[c], p[0]);
        if ghost {
            compare("eddy.k", eddy.k[c], k);
            compare("mu_t", eddy.mu_t[c], k / w);
        }
    }
    assert_eq!(
        ghosts,
        4 * (usize::from(rank > 0) + usize::from(rank + 1 < size))
    );
    std::fs::write(format!("{dir}/{rank}"), size.to_string()).unwrap();
    errors
}

#[test]
fn sst_rank_faces() {
    const CHILD: &str = "SST_RANK_CHILD";
    if let Ok(dir) = std::env::var(CHILD) {
        let errors = check(&dir);
        finalize_mpi();
        assert!(errors.is_empty(), "{}", errors.join("\n"));
        return;
    }
    let mut failed = Vec::new();
    for n in [1, 2, 4] {
        // Each rank writes a file of its own: mpirun can put the output of one rank inside a line of
        // another, and text from stderr into stdout.
        let dir = format!("{}/sst_rank_faces_{n}", env!("CARGO_TARGET_TMPDIR"));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let output = Command::new("mpirun")
            .args(["--timeout", "60", "--oversubscribe", "-np", &n.to_string()])
            .arg(std::env::current_exe().unwrap())
            .args(["--nocapture", "--exact", "sst_rank_faces"])
            .env(CHILD, &dir)
            .output()
            .expect("mpirun required");
        let stdout = String::from_utf8_lossy(&output.stdout);
        let finished =
            (0..n).all(|rank| std::fs::read_to_string(format!("{dir}/{rank}")).ok() == Some(n.to_string()));
        if !output.status.success() || !finished {
            failed.push(format!(
                "np={n}: {stdout}\n{}",
                String::from_utf8_lossy(&output.stderr)
            ));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
