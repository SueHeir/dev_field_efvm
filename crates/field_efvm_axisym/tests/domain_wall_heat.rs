//! The axisymmetric operator conducts heat to isothermal and radiative domain walls from the
//! wall temperature, also where the gas is much hotter than the wall.

use field_core::{
    register_field_data, BoundarySide, FieldRegistry, FieldRegistryPlugin, StructuredMesh,
    UniformMeshConfig,
};
use field_efvm_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{
    BoundaryPlugin, BoundaryRegistry, IsothermalWall, RadiativeEquilibriumWall, SlipWall,
};
use field_efvm_eos::{
    Eos, IdealGas, Prandtl, SutherlandParams, ThermallyPerfectGas, TransportModel, Viscosity,
};
use field_efvm_solver::{
    AxisymAxes, AxisymViscousPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig,
    ThermallyPerfectGasPlugin,
};
use field_efvm_state::{CfdState, EddyViscosity, PrimVar, WallFaceTemperatures};
use grass_app::prelude::*;
use grass_mpi::{CommResource, SingleProcessComm};

const P: f64 = 1.0e5;
const T_WALL: f64 = 300.0;
const PR_T: f64 = 0.9;
const N: [usize; 2] = [6, 5];
/// Stefan-Boltzmann constant in W/(m^2 K^4).
const SIGMA: f64 = 5.670374419e-8;

struct OneProcess;
impl Plugin for OneProcess {
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

#[derive(Clone, Copy)]
struct Case {
    name: &'static str,
    t_gas: f64,
    ratio: f64,
    thermally_perfect: bool,
    eddy: f64,
    radiative: bool,
}

/// Gas at rest between a wall at the lower z side and one at the outer radius; returns the
/// largest relative error of the heat that the cells at the walls take up.
fn error(case: Case) -> f64 {
    let edges = |n, hi| {
        (case.ratio != 1.0).then(|| UniformMeshConfig::geometric_edges(n, 0.0, hi, case.ratio))
    };
    let config = UniformMeshConfig {
        nx: N[0],
        ny: N[1],
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [0.006, 0.005, 1.0],
        x_edges: edges(N[0], 0.006),
        y_edges: edges(N[1], 0.005),
        z_edges: None,
    };
    let gas: Box<dyn Eos> = if case.thermally_perfect {
        Box::new(ThermallyPerfectGas::air())
    } else {
        Box::new(IdealGas::air())
    };
    let rho = P / (gas.r_gas() * case.t_gas);
    let start = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P, case.t_gas));
    let sides = BoundaryRegistry::default()
        .with(BoundarySide::XHi, SlipWall)
        .with(BoundarySide::YLo, AxisSymmetry)
        .with_axis(2, SlipWall);
    let sides = if case.radiative {
        sides
            .with(BoundarySide::XLo, RadiativeEquilibriumWall::new(0.85))
            .with(BoundarySide::YHi, RadiativeEquilibriumWall::new(0.85))
    } else {
        sides
            .with(BoundarySide::XLo, IsothermalWall::stationary(T_WALL))
            .with(BoundarySide::YHi, IsothermalWall::stationary(T_WALL))
    };
    let model = TransportModel::sutherland(SutherlandParams::AIR_WHITE, Prandtl(0.71));
    let mut app = App::new();
    app.add_plugins(OneProcess)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(config))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_| start));
    if case.thermally_perfect {
        app.add_plugins(ThermallyPerfectGasPlugin::air());
    } else {
        app.add_plugins(IdealGasPlugin);
    }
    app.add_resource(Viscosity::Sutherland).add_resource(model);
    app.add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(sides))
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc())
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(SolverConfig {
            cfl: 0.3,
            fixed_dt: Some(1.0e-12),
            viscous: false,
        }))
        .add_plugins(AxisymViscousPlugin::<AxisymmetricMesh>::new(AxisymAxes::ZR_XY));
    if case.eddy > 0.0 {
        register_field_data!(app, EddyViscosity::default());
    }
    app.prepare();
    if case.eddy > 0.0 {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        reg.expect_mut::<EddyViscosity>("EddyViscosity").mu_t.fill(case.eddy);
    }
    app.run();

    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let walls = app.get_resource_ref::<WallFaceTemperatures>().unwrap();
    // Without applied temperatures the radiative case has no wall temperature to compare with.
    let applied: std::collections::HashMap<_, _> = walls.applied().map(|((c, _), t)| (c, t)).collect();
    let conductivity = |t: f64| model.kappa(t, gas.cp(t)) + case.eddy * gas.cp(t) / PR_T;
    let heat_in = |c: usize, width: f64| {
        let wall = if case.radiative { applied.get(&c).copied().unwrap_or(f64::NAN) } else { T_WALL };
        let k = 0.5 * (conductivity(case.t_gas) + conductivity(wall));
        let q = k * (wall - case.t_gas) / (0.5 * width);
        let balance = -0.85 * SIGMA * wall.powi(4);
        // The wall radiates what the gas at its first cell's conductivity gives it.
        let k_gas = conductivity(case.t_gas);
        let given = k_gas * (wall - case.t_gas) / (0.5 * width);
        assert!(!case.radiative || (given / balance - 1.0).abs() < 1e-6 || wall.is_nan());
        q
    };
    let (mut worst, mut r_lo) = (0.0f64, 0.0);
    for j in 0..N[1] {
        let dr = mesh.spacing(1, j);
        let r_hi = r_lo + dr;
        for i in 0..N[0] {
            // The corner has both walls and two stored temperatures; leave it out.
            let want = if i == 0 && j + 1 < N[1] {
                let dz = mesh.spacing(0, 0);
                heat_in(mesh.idx(i, j, 0), dz) / dz
            } else if i > 0 && j + 1 == N[1] {
                heat_in(mesh.idx(i, j, 0), dr) * r_hi / (0.5 * (r_lo + r_hi) * dr)
            } else {
                continue;
            };
            let error = (state.rhs[mesh.idx(i, j, 0)].rho_e / want - 1.0).abs();
            worst = if error.is_nan() { f64::INFINITY } else { worst.max(error) };
        }
        r_lo = r_hi;
    }
    worst
}

#[test]
fn domain_walls_take_the_heat_of_their_own_temperature() {
    let base = Case {
        name: "gas at 1.2 times the wall",
        t_gas: 1.2 * T_WALL,
        ratio: 1.0,
        thermally_perfect: false,
        eddy: 0.0,
        radiative: false,
    };
    let hot = Case { t_gas: 4.0 * T_WALL, ..base };
    let cases = [
        base,
        Case { name: "gas at 4 times the wall", ..hot },
        Case { name: "4 times, stretched", ratio: 1.3, ..hot },
        Case { name: "4 times, eddy viscosity", eddy: 1.0e-4, ..hot },
        Case { name: "4 times, thermally perfect", thermally_perfect: true, ..hot },
        Case { name: "radiative wall", radiative: true, ..hot },
    ];
    let mut wrong = Vec::new();
    for case in cases {
        let error = error(case);
        println!("{:<28} {error:.1e}", case.name);
        if !(error < 1e-9) {
            wrong.push(format!("{}: heat flux off by {error:.3}", case.name));
        }
    }
    assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
}
