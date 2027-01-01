//! The smallest local step is the global step, whatever the gas and the transport of the run.
//!
//! `.github/scripts/rank-seam-tests.sh` also runs this under `mpirun` on 2 and 4 ranks.

use field_core::{
    register_field_data, CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh,
    StructuredMesh, UniformMesh, UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry};
use field_efvm_eos::{
    Eos, EosResource, EquilibriumAir, IdealGas, Prandtl, SutherlandParams, ThermallyPerfectGas,
    TransportModel, Viscosity,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IntegratorPlugin, SolverConfig, SolverPlugin, SolverState,
};
use field_efvm_state::{CfdState, ConsVar, EddyViscosity, PrimVar, TurbulentPrandtl};
use field_efvm_steady::{LocalTimeStep, LocalTimeSteppingPlugin};
use grass_app::prelude::*;
use grass_mpi::CommResource;
use std::sync::Arc;

/// The test installs the gas itself.
struct OwnGas;
impl Plugin for OwnGas {
    fn build(&self, _: &mut App) {}
    fn provides(&self) -> Vec<&str> {
        vec!["eos"]
    }
}

#[derive(Clone)]
struct Case {
    name: &'static str,
    eos: Arc<dyn Eos>,
    viscosity: Viscosity,
    prandtl: Option<Prandtl>,
    model: Option<TransportModel>,
    eddy: f64,
    pr_t: Option<TurbulentPrandtl>,
}

/// Smallest and global step, the smallest ratio and the number of cells below the global
/// step, each over all ranks.
fn steps(case: &Case) -> (f64, f64, f64, f64) {
    let eos = &case.eos;
    // Hot gas beside cold gas, so that the gas laws differ and one cell sets the step.
    let start = |x: [f64; 3]| {
        let t = 400.0 + 2600.0 * (-40.0 * ((x[0] - 0.6).powi(2) + (x[1] - 0.2).powi(2))).exp();
        let rho = 1.0e4 / (eos.r_gas() * t);
        eos.prim_to_cons(&PrimVar::new(rho, 200.0, 50.0, 0.0, 1.0e4, t))
    };
    let mut app = App::new();
    app.add_plugins(CommPlugin).add_plugins(FieldRegistryPlugin);
    app.add_plugins(UniformMeshPlugin::new(UniformMeshConfig {
        nx: 12,
        ny: 8,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 0.5, 0.0625],
        x_edges: None,
        y_edges: Some(UniformMeshConfig::geometric_edges(8, 0.0, 0.5, 1.1)),
        z_edges: None,
    }));
    app.add_plugins(OwnGas).add_resource(EosResource(case.eos.clone()));
    app.add_resource(case.viscosity);
    if let Some(prandtl) = case.prandtl {
        app.add_resource(prandtl);
    }
    if let Some(model) = case.model {
        app.add_resource(model);
    }
    if let Some(pr_t) = case.pr_t {
        app.add_resource(pr_t);
    }
    app.add_plugins(CfdStatePlugin::new(|_| ConsVar::ZERO))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(BoundaryRegistry::default()))
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.4,
            fixed_dt: None,
            viscous: true,
        }))
        .add_plugins(LocalTimeSteppingPlugin::<UniformMesh>::enabled());
    if case.eddy > 0.0 {
        register_field_data!(app, EddyViscosity::default());
    }
    app.prepare();
    {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut state = reg.expect_mut::<CfdState>("CfdState");
        for c in 0..mesh.n_cells_total() {
            state.u[c] = start(mesh.cell_centroid(c));
        }
    }
    if case.eddy > 0.0 {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        reg.expect_mut::<EddyViscosity>("EddyViscosity").mu_t.fill(case.eddy);
    }
    app.run();
    let lts = app.get_resource_ref::<LocalTimeStep>().unwrap();
    assert!(lts.active, "{}", case.name);
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let [ni, nj, nk] = mesh.dims();
    let mut ratio = f64::INFINITY;
    for c in (0..ni * nj * nk).map(|n| mesh.idx(n % ni, n / ni % nj, n / ni / nj)) {
        ratio = ratio.min(lts.ratio[c]);
    }
    let global = app.get_resource_ref::<SolverState>().unwrap().dt;
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    (
        comm.all_reduce_min_f64(lts.dt_min),
        global,
        comm.all_reduce_min_f64(ratio),
        comm.all_reduce_sum_f64(lts.n_clamped_low as f64),
    )
}

#[test]
fn the_smallest_local_step_is_the_global_step() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let base = Case {
        name: "ideal gas",
        eos: Arc::new(IdealGas::air()),
        viscosity: Viscosity::Constant(0.5),
        prandtl: None,
        model: None,
        eddy: 0.0,
        pr_t: None,
    };
    let thick = TransportModel::constant(3.0, Prandtl(0.5));
    let white = TransportModel::sutherland(SutherlandParams::new(0.5, 273.0, 110.0), Prandtl(0.9));
    let perfect: Arc<dyn Eos> = Arc::new(ThermallyPerfectGas::air());
    let equilibrium: Arc<dyn Eos> = Arc::new(EquilibriumAir::air());
    let cases = [
        base.clone(),
        Case { name: "own Prandtl number", prandtl: Some(Prandtl(0.4)), ..base.clone() },
        Case { name: "own transport, more viscous", model: Some(thick), ..base.clone() },
        Case {
            name: "own transport, less viscous",
            viscosity: Viscosity::Constant(9.0),
            model: Some(white),
            ..base.clone()
        },
        Case { name: "eddy viscosity", eddy: 2.0, ..base.clone() },
        Case {
            name: "turbulent Prandtl number",
            eddy: 2.0,
            pr_t: Some(TurbulentPrandtl(0.3)),
            ..base.clone()
        },
        Case { name: "thermally perfect gas", eos: perfect, ..base.clone() },
        Case { name: "equilibrium air", eos: equilibrium.clone(), ..base.clone() },
        Case {
            name: "equilibrium air, all its own",
            eos: equilibrium,
            model: Some(white),
            eddy: 2.0,
            pr_t: Some(TurbulentPrandtl(0.3)),
            ..base
        },
    ];
    let mut wrong = Vec::new();
    for case in &cases {
        let (local, global, ratio, below) = steps(case);
        if local.to_bits() != global.to_bits() || ratio != 1.0 || below != 0.0 {
            wrong.push(format!(
                "{}: smallest local step / global step = {:.6}, smallest ratio {ratio:.6}, {below} cells below",
                case.name,
                local / global
            ));
        }
    }
    grass_mpi::finalize_mpi();
    assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
}
