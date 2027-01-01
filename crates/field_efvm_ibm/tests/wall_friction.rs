//! Friction on a flat immersed wall on a grid face, for a linear shear flow over it: equal to
//! the closed form whatever the widths of the gas and the solid cell at the wall.

use field_core::{
    FieldRegistry, FieldRegistryPlugin, MeshScheduleSet, StructuredMesh, UniformMesh,
    UniformMeshConfig, UniformMeshPlugin, Vec3,
};
use field_efvm_axisym::{
    AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, Periodic, SlipWall, SupersonicOutflow};
use field_efvm_eos::{Eos, IdealGas, Viscosity};
use field_efvm_ibm::{GhostCellIbmPluginFor, IbmGhostCells, Plane, PlaneIbmPlugin};
use field_efvm_solver::{
    AxisymAxes, AxisymViscousPlugin, CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin,
    SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, PrimVar, SolidWallThermal};
use grass_app::prelude::*;
use grass_mpi::{CommResource, SingleProcessComm};
use grass_scheduler::ResMut;

const MU: f64 = 0.02;
const SHEAR: f64 = 2000.0;
const WALL_SPEED: f64 = 30.0;
/// Solid cells below the wall, of 12.
const SOLID: usize = 5;

struct OneProcess;
impl Plugin for OneProcess {
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

fn move_wall(mut ghosts: ResMut<IbmGhostCells>) {
    for (_, info) in &mut ghosts.cells {
        info.wall_velocity = [WALL_SPEED, 0.0, 0.0];
    }
}

fn add_body<M: StructuredMesh>(app: &mut App, wall: f64, gas: field_efvm_state::ConsVar) {
    let sides = BoundaryRegistry::default()
        .with_axis(0, Periodic)
        .with_axis(1, SupersonicOutflow)
        .with_axis(2, SlipWall);
    let plane = Plane::new([0.0, wall, 0.0], [0.0, 1.0, 0.0]);
    app.add_plugins(BoundaryPlugin::<M>::new(sides))
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(GhostCellIbmPluginFor::<M>::new())
        .add_plugins(PlaneIbmPlugin::<M>::new(plane, gas));
    // After the plane has written its cells in the same set.
    app.add_update_system(move_wall, MeshScheduleSet::PreHalo);
}

/// Relative error of the wall stress on the first gas cell. `ratio` is the width of a cell over
/// that of the cell below it.
fn error(thermal: &SolidWallThermal, ratio: f64, axisym: bool) -> f64 {
    let edges = UniformMeshConfig::geometric_edges(12, 0.01, 0.02, ratio);
    let wall = edges[SOLID];
    let mesh = UniformMeshConfig {
        nx: 6,
        ny: 12,
        nz: 1,
        ng: 2,
        bounds_lo: [0.0, 0.01, 0.0],
        bounds_hi: [0.006, 0.02, 1.0],
        x_edges: None,
        y_edges: Some(edges.clone()),
        z_edges: None,
    };
    let start = move |x: Vec3| {
        let u = WALL_SPEED + SHEAR * (x[1] - wall);
        IdealGas::air().prim_to_cons(&PrimVar::new(1.0, u, 0.0, 0.0, 1e5, 0.0))
    };
    let config = SolverConfig { cfl: 0.3, fixed_dt: Some(1e-12), viscous: !axisym };
    let gas = start([0.0, wall, 0.0]);
    let mut app = App::new();
    app.add_plugins(OneProcess).add_plugins(FieldRegistryPlugin).add_plugins(IdealGasPlugin);
    app.add_resource(Viscosity::Constant(MU)).add_resource(thermal.clone());
    if axisym {
        app.add_plugins(AxisymmetricMeshPlugin::rz(mesh))
            .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(start));
        add_body::<AxisymmetricMesh>(&mut app, wall, gas);
        app.add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc())
            .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(config))
            .add_plugins(AxisymViscousPlugin::<AxisymmetricMesh>::new(AxisymAxes::ZR_XY));
    } else {
        app.add_plugins(UniformMeshPlugin {
            config: mesh,
            halo_topology: Default::default(),
            halo_periodicity: Default::default(),
        })
        .add_plugins(CfdStatePlugin::new(start));
        add_body::<UniformMesh>(&mut app, wall, gas);
        app.add_plugins(FluxPlugin::<UniformMesh>::hllc())
            .add_plugins(SolverPlugin::<UniformMesh>::new(config));
    }
    app.prepare();
    app.run();

    let cell = if axisym {
        app.get_resource_ref::<AxisymmetricMesh>().unwrap().idx(2, SOLID, 0)
    } else {
        app.get_resource_ref::<UniformMesh>().unwrap().idx(2, SOLID, 0)
    };
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let force = reg.expect::<CfdState>("CfdState").rhs[cell].rho_u;
    // The stress on the upper face is exact; the rest of the force comes from the wall.
    let (lo, hi) = (edges[SOLID], edges[SOLID + 1]);
    let stress = MU * SHEAR;
    let at_wall = if axisym {
        (hi * stress - force * 0.5 * (hi * hi - lo * lo)) / lo
    } else {
        stress - force * (hi - lo)
    };
    at_wall / stress - 1.0
}

#[test]
fn friction_has_its_closed_form_on_a_stretched_grid() {
    // `Adiabatic` is left out: it takes the gas at rest at the centre of the solid cell, which
    // gives half the friction of this flow on a uniform grid.
    let walls = [
        ("isothermal", SolidWallThermal::Isothermal(348.0)),
        ("temperature for each cell", SolidWallThermal::Field(vec![348.0; 4000])),
        ("moving adiabatic", SolidWallThermal::MovingAdiabatic),
        ("radiative", SolidWallThermal::RadiativeEquilibrium { emissivity: 0.8, t_ambient: 300.0 }),
    ];
    let mut wrong = Vec::new();
    for (name, thermal) in &walls {
        for axisym in [false, true] {
            for ratio in [1.0 / 1.3, 1.0 / 1.1, 1.0, 1.1, 1.3] {
                let error = error(thermal, ratio, axisym);
                if !(error.abs() < 1e-9) {
                    wrong.push(format!("{name}, axisymmetric {axisym}, ratio {ratio:.3}: {error:+.4}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
}
