//! The gathered loads on an immersed body that crosses a rank seam match an
//! undecomposed run to round-off.
//!
//! `.github/scripts/rank-seam-tests.sh` runs this on 1, 2 and 4 ranks.

use field_core::{
    CommPlugin, FieldRegistryPlugin, UniformMesh, UniformMeshConfig, UniformMeshPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_ibm::grass_mpi::{self, CommResource, SingleProcessComm};
use field_efvm_ibm::{
    Cylinder, CylinderIbmPlugin, IbmMarker, IbmMarkers, IsothermalGhostCellIbmPlugin,
};
use field_efvm_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{ConsVar, PrimVar};
use field_efvm_surface::{
    gather_surface_totals, stations_from_markers, stations_owned_by_rank, ProbeConfig,
    SurfaceLoadProbePlugin, SurfaceLoads, SurfaceTotals, ThermalModel, WallStations,
};
use grass_app::prelude::*;

const N: usize = 32;
const CENTRE: [f64; 2] = [0.62, 0.61];
const RADIUS: f64 = 0.16;
const T_WALL: f64 = 500.0;

struct Undecomposed;

impl Plugin for Undecomposed {
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

fn initial(x: [f64; 3]) -> ConsVar {
    let t = std::f64::consts::TAU;
    let (u, v) = (60.0 * (t * x[1]).cos(), 45.0 * (t * x[0]).sin());
    IdealGas::air().prim_to_cons(&PrimVar::new(1.2, u, v, 0.0, 1.0e5, 0.0))
}

fn stations() -> WallStations {
    let count = 64;
    let depth = 1.0 / N as f64;
    let markers = (0..count).map(|m| {
        let (sin, cos) = (std::f64::consts::TAU * (m as f64 + 0.5) / count as f64).sin_cos();
        IbmMarker {
            body_id: 0,
            position: [CENTRE[0] + RADIUS * cos, CENTRE[1] + RADIUS * sin, 0.5 * depth],
            normal: [cos, sin, 0.0],
            area: std::f64::consts::TAU * RADIUS * depth / count as f64,
            wall_velocity: [0.0; 3],
        }
    });
    stations_from_markers(&IbmMarkers { markers: markers.collect() }, Some(T_WALL))
}

fn totals(serial: bool) -> SurfaceTotals {
    let mut app = App::new();
    if serial {
        app.add_plugins(Undecomposed);
    } else {
        app.add_plugins(CommPlugin);
    }
    let viscosity = Viscosity::Constant(0.05);
    let still = initial([0.0, 0.25, 0.0]);
    app.add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(UniformMeshConfig {
            nx: N,
            ny: N,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0, 1.0, 1.0 / N as f64],
            x_edges: None,
            y_edges: None,
            z_edges: None,
        }))
        .add_plugins(IdealGasPlugin)
        .add_plugins(CfdStatePlugin::new(initial))
        .add_plugins(IsothermalGhostCellIbmPlugin::new(T_WALL))
        .add_plugins(CylinderIbmPlugin::new(Cylinder { center_xy: CENTRE, radius: RADIUS }, still))
        .add_plugins(MusclPlugin::<UniformMesh>::hllc())
        .add_plugins(BoundaryPlugin::<UniformMesh>::new(BoundaryRegistry::default()))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.2,
            fixed_dt: None,
            viscous: true,
        }));
    app.add_resource(viscosity);
    let probe = ProbeConfig::first_order(1.5 / N as f64, viscosity);
    app.add_plugins(
        SurfaceLoadProbePlugin::<UniformMesh>::new(probe.with_thermal(ThermalModel::air()))
            .with_stations(stations()),
    );
    app.prepare();
    let owned = {
        let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
        stations_owned_by_rank(&*mesh, &stations()).0
    };
    app.add_resource(owned);
    for _ in 0..60 {
        app.run();
    }
    let loads = app.get_resource_ref::<SurfaceLoads>().unwrap();
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    gather_surface_totals(&loads, [0.0; 3], &*comm.0)
}

#[test]
fn immersed_loads_do_not_depend_on_the_rank_count() {
    let part = totals(false);
    let whole = totals(true);
    grass_mpi::finalize_mpi();
    assert_eq!((part.n_stations, whole.n_stations), (64, 64));
    let rows = [
        ("pressure force x", part.pressure_force[0], whole.pressure_force[0]),
        ("pressure force y", part.pressure_force[1], whole.pressure_force[1]),
        ("viscous force x", part.viscous_force[0], whole.viscous_force[0]),
        ("viscous force y", part.viscous_force[1], whole.viscous_force[1]),
        ("moment", part.moment[2], whole.moment[2]),
        ("heat load", part.heat_load, whole.heat_load),
    ];
    for (name, a, b) in rows {
        println!("{name}: {a:e} on {} ranks, {b:e} undecomposed", part.n_ranks);
        assert!(b != 0.0 && (a - b).abs() <= 1.0e-12 * b.abs(), "{name}: {a:e} vs {b:e}");
    }
}
