//! Face and marker diagnostics of a cylinder whose ghost cells the shipped plugins fill.

use field_core::{
    CommPlugin, FieldRegistry, FieldRegistryPlugin, FvMesh, UniformMesh, UniformMeshConfig,
    UniformMeshPlugin, Vec3,
};
use field_efvm_boundary::{BoundaryRegistry, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas, Prandtl, Viscosity};
use field_efvm_ibm::{
    collect_cylinder_staircase_faces, compute_wall_heat_flux, Cylinder, CylinderIbmPlugin,
    GhostCellIbmPluginFor, IbmMarkers, IsothermalGhostCellIbmPlugin, MarkerForce,
    SolidWallThermal, ThermalFieldGhostCellIbmPlugin,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, PrimVar, SolidMask};
use grass_app::prelude::*;
use grass_mpi::CommResource;

const PRESSURE: f64 = 1.0e5;
const MU: f64 = 0.05;
const PR: Prandtl = Prandtl(0.72);
const T_WALL: f64 = 300.0;
const CENTRE: [f64; 2] = [0.5, 0.5];

/// One layer of `nx` by `ny` cells on the unit square.
fn grid(nx: usize, ny: usize, graded: bool) -> UniformMeshConfig {
    let edges = |n: usize| UniformMeshConfig::geometric_edges(n, 0.0, 1.0, 1.15);
    UniformMeshConfig {
        nx,
        ny,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [1.0, 1.0, 1.0 / 16.0],
        x_edges: graded.then(|| edges(nx)),
        y_edges: graded.then(|| edges(ny)),
        z_edges: None,
    }
}

fn gas_at(temperature: f64, speed: f64) -> PrimVar {
    let rho = PRESSURE / (IdealGas::air().r_gas * temperature);
    PrimVar::new(rho, speed, 0.0, 0.0, PRESSURE, temperature)
}

/// Two steps, too short for the gas to change, with the ghost cells filled by `walls`.
fn run(
    grid: UniformMeshConfig,
    walls: impl Plugin + 'static,
    gas: impl Fn(Vec3) -> PrimVar + Send + Sync + 'static,
) -> App {
    let cylinder = Cylinder { center_xy: CENTRE, radius: 0.19 };
    let sides = (0..3).fold(BoundaryRegistry::default(), |s, a| s.with_axis(a, SlipWall));
    let mut app = App::new();
    app.add_plugins(CommPlugin)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(UniformMeshPlugin::new(grid))
        .add_plugins(IdealGasPlugin)
        .add_plugins(CfdStatePlugin::new(move |x| IdealGas::air().prim_to_cons(&gas(x))));
    app.add_resource(Viscosity::Constant(MU));
    app.add_resource(PR);
    app.add_plugins(walls)
        .add_plugins(CylinderIbmPlugin::new(
            cylinder,
            IdealGas::air().prim_to_cons(&gas_at(T_WALL, 0.0)),
        ))
        .add_plugins(FluxPlugin::<UniformMesh>::hllc())
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(sides))
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
            cfl: 0.2,
            fixed_dt: Some(1.0e-15),
            viscous: true,
        }));
    app.prepare();
    app.run();
    app.run();
    app
}

/// The heat of the staircase faces over the total of [`compute_wall_heat_flux`].
fn face_heat_over_total(app: &App, thermal: &SolidWallThermal) -> f64 {
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    let (state, mask) = (reg.expect::<CfdState>("CfdState"), reg.expect::<SolidMask>("SolidMask"));
    let (gas, visc, wraps) = (IdealGas::air(), Viscosity::Constant(MU), [false; 3]);
    let (heat, _) =
        compute_wall_heat_flux(&*mesh, &state, &mask, &gas, visc, PR, thermal, wraps, &*comm.0);
    let faces = collect_cylinder_staircase_faces(
        &*mesh, &state, &mask, &gas, visc, PR, thermal, CENTRE, 180.0, wraps,
    );
    faces.iter().map(|f| f.q_face_wm2 * f.area_m2).sum::<f64>() / heat
}

#[test]
fn staircase_faces_carry_the_wall_heat() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let gas = |x: Vec3| gas_at(400.0 + 50.0 * x[0], 0.0);
    let mut wrong = Vec::new();
    for graded in [false, true] {
        let grid = grid(16, 16, graded);
        let mesh = UniformMesh::from_config(&grid);
        let warmer_up = |c: usize| T_WALL + 40.0 * mesh.cell_centroid(c)[1];
        let field: Vec<f64> = (0..mesh.n_cells_total()).map(warmer_up).collect();

        let app = run(grid.clone(), IsothermalGhostCellIbmPlugin::new(T_WALL), gas);
        let isothermal = face_heat_over_total(&app, &SolidWallThermal::Isothermal(T_WALL));
        let app = run(grid, ThermalFieldGhostCellIbmPlugin::new(field.clone()), gas);
        let varying = face_heat_over_total(&app, &SolidWallThermal::Field(field));
        for (wall, ratio) in [("isothermal", isothermal), ("field", varying)] {
            if (ratio - 1.0).abs() > 1.0e-12 {
                wrong.push(format!("{wall}, graded {graded}: faces / total = {ratio:.3e}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn marker_force_samples_one_width_of_the_narrowest_cell_that_holds_a_marker() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let speed = 10.0;
    let mut grid = grid(16, 8, true);
    grid.y_edges = None;
    let edges = grid.axis_edges(0);
    let app = run(grid, GhostCellIbmPluginFor::<UniformMesh>::new(), move |_| {
        gas_at(T_WALL, speed)
    });
    let force = app.get_resource_ref::<MarkerForce>().unwrap().viscous;
    let markers = &app.get_resource_ref::<IbmMarkers>().unwrap().markers;
    let centres: Vec<f64> = edges.windows(2).map(|e| 0.5 * (e[0] + e[1])).collect();
    let around = |at: &[f64], x: f64| {
        let pair = at.windows(2).find(|p| (p[0]..p[1]).contains(&x)).unwrap();
        pair[1] - pair[0]
    };
    let widths = markers.iter().map(|m| around(&edges, m.position[0]));
    let narrowest = widths.fold(f64::INFINITY, f64::min);
    // Never past the next cell centre along x; along y the cells are too wide to matter.
    let exact: f64 = markers
        .iter()
        .map(|m| {
            let distance = narrowest.min(around(&centres, m.position[0]) / m.normal[0].abs());
            MU * speed * (1.0 - m.normal[0] * m.normal[0]) / distance * m.area
        })
        .sum();
    assert!((force[0] / exact - 1.0).abs() < 1.0e-9, "{} against {exact}", force[0]);
}

#[test]
fn viscous_marker_force_divides_by_the_distance_sampled() {
    let _mpi = cfd_test_harness::serialize_mpi();
    let speed = 10.0;
    let (nx, ny) = (16, 48);
    let app = run(grid(nx, ny, false), GhostCellIbmPluginFor::<UniformMesh>::new(), move |_| {
        gas_at(T_WALL, speed)
    });
    let force = app.get_resource_ref::<MarkerForce>().unwrap().viscous;
    let markers = app.get_resource_ref::<IbmMarkers>().unwrap();
    // One cell out along each axis at most: the gas has the same velocity everywhere.
    let exact: f64 = markers
        .markers
        .iter()
        .map(|m| {
            let distance = (1.0 / nx as f64).min(1.0 / (ny as f64 * m.normal[1].abs()));
            MU * speed * (1.0 - m.normal[0] * m.normal[0]) / distance * m.area
        })
        .sum();
    assert!((force[0] / exact - 1.0).abs() < 1.0e-9, "{} against {exact}", force[0]);
}
