//! The axisymmetric heat flux into an isothermal body and the viscous time step have the gas
//! and the transport of the run, also on a stretched grid: both equal their closed forms.

use field_core::{
    register_field_data, BoundarySide, FieldRegistry, FieldRegistryPlugin, FvMesh, StructuredMesh,
    UniformMeshConfig,
};
use field_efvm_axisym::{
    AxisSymmetry, AxisymFluxPlugin, AxisymStatePlugin, AxisymmetricMesh, AxisymmetricMeshPlugin,
    AxisymmetricSolverPlugin,
};
use field_efvm_boundary::{BoundaryPlugin, BoundaryRegistry, SlipWall};
use field_efvm_eos::{
    Eos, IdealGas, Prandtl, SutherlandParams, ThermallyPerfectGas, TransportModel, Viscosity,
};
use field_efvm_solver::{
    AxisymAxes, AxisymViscousPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverState,
    ThermallyPerfectGasPlugin,
};
use field_efvm_state::{CfdState, EddyViscosity, PrimVar, SolidMask, SolidWallThermal};
use grass_app::prelude::*;
use grass_mpi::{CommResource, SingleProcessComm};

const P: f64 = 1.0e5;
const T_GAS: f64 = 900.0;
const T_BODY: f64 = 400.0;
const CFL: f64 = 0.3;
const PR_T: f64 = 0.9;
/// Cells in z and r, and the first ones of the body, which fills the far corner.
const N: [usize; 2] = [10, 8];
const BODY: [usize; 2] = [6, 5];

struct OneProcess;
impl Plugin for OneProcess {
    fn build(&self, app: &mut App) {
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
    }
    fn provides(&self) -> Vec<&str> {
        vec!["comm"]
    }
}

struct Case {
    name: &'static str,
    stretched: bool,
    thermally_perfect: bool,
    /// Registered as a resource; otherwise the run has `Viscosity::Constant` and `Prandtl`.
    own: Option<TransportModel>,
    eddy: f64,
    /// The body temperature for each cell instead of one for all.
    field: bool,
}

/// Runs one stage with gas at rest beside the body; returns the largest relative errors of the
/// wall heat flux and of the time step.
fn errors(case: &Case) -> [f64; 2] {
    let edges = |n, hi, ratio| {
        case.stretched.then(|| UniformMeshConfig::geometric_edges(n, 0.0, hi, ratio))
    };
    let mesh = UniformMeshConfig {
        nx: N[0],
        ny: N[1],
        nz: 1,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [0.01, 0.008, 1.0],
        x_edges: edges(N[0], 0.01, 1.3),
        y_edges: edges(N[1], 0.008, 0.8),
        z_edges: None,
    };
    let gas: Box<dyn Eos> = if case.thermally_perfect {
        Box::new(ThermallyPerfectGas::air())
    } else {
        Box::new(IdealGas::air())
    };
    let rho = P / (gas.r_gas() * T_GAS);
    let start = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, P, T_GAS));
    let sides = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with(BoundarySide::YLo, AxisSymmetry)
        .with(BoundarySide::YHi, SlipWall)
        .with_axis(2, SlipWall);
    let mut app = App::new();
    app.add_plugins(OneProcess)
        .add_plugins(FieldRegistryPlugin)
        .add_plugins(AxisymmetricMeshPlugin::rz(mesh))
        .add_plugins(AxisymStatePlugin::<AxisymmetricMesh>::new(move |_| start));
    if case.thermally_perfect {
        app.add_plugins(ThermallyPerfectGasPlugin::air());
    } else {
        app.add_plugins(IdealGasPlugin);
    }
    let usual = TransportModel::constant(0.02, Prandtl(0.9));
    app.add_resource(Viscosity::Constant(0.02)).add_resource(usual.prandtl);
    if let Some(own) = case.own {
        app.add_resource(own);
    }
    app.add_plugins(BoundaryPlugin::<AxisymmetricMesh>::new(sides))
        .add_plugins(IntegratorPlugin::euler())
        .add_plugins(AxisymFluxPlugin::<AxisymmetricMesh>::hllc())
        .add_plugins(AxisymmetricSolverPlugin::<AxisymmetricMesh>::new(SolverConfig {
            cfl: CFL,
            fixed_dt: None,
            viscous: false,
        }))
        .add_plugins(AxisymViscousPlugin::<AxisymmetricMesh>::new(AxisymAxes::ZR_XY));
    register_field_data!(app, SolidMask::default());
    if case.eddy > 0.0 {
        register_field_data!(app, EddyViscosity::default());
    }
    let (cells, body) = {
        let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
        let body: Vec<usize> = (BODY[1]..N[1])
            .flat_map(|j| (BODY[0]..N[0]).map(move |i| (i, j)))
            .map(|(i, j)| mesh.idx(i, j, 0))
            .collect();
        (mesh.n_cells_total(), body)
    };
    app.add_resource(if case.field {
        let mut t = vec![f64::NAN; cells];
        body.iter().for_each(|&c| t[c] = T_BODY);
        SolidWallThermal::Field(t)
    } else {
        SolidWallThermal::Isothermal(T_BODY)
    });
    app.prepare();
    {
        let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
        let mut mask = reg.expect_mut::<SolidMask>("SolidMask");
        mask.solid.resize(cells, false);
        body.iter().for_each(|&c| mask.solid[c] = true);
        if case.eddy > 0.0 {
            reg.expect_mut::<EddyViscosity>("EddyViscosity").mu_t.fill(case.eddy);
        }
    }
    app.run();

    let mesh = app.get_resource_ref::<AxisymmetricMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let model = case.own.unwrap_or(usual);
    let (mu, k_gas) = model.eval(T_GAS, gas.cp(T_GAS));
    let k_gas = k_gas + case.eddy * gas.cp(T_GAS) / PR_T;
    let (_, k_body) = model.eval(T_BODY, gas.cp(T_BODY));
    // The conductivity varies linearly between the two cell centres.
    let flux = |width: f64, width_body: f64| {
        let k = (k_gas * width_body + k_body * width) / (width + width_body);
        k * (T_BODY - T_GAS) / (0.5 * width)
    };
    let gamma = gas.gamma(T_GAS);
    let diffusivity = (4.0 / 3.0 * (mu + case.eddy))
        .max(gamma * (mu / model.prandtl.0 + case.eddy / PR_T))
        / rho;
    let (mut heat, mut rate) = (0.0f64, 0.0f64);
    let mut r_lo = 0.0;
    for j in 0..N[1] {
        let dr = mesh.spacing(1, j);
        for i in 0..N[0] {
            if i >= BODY[0] && j >= BODY[1] {
                continue;
            }
            let dz = mesh.spacing(0, i);
            rate = rate.max(
                gas.sound_speed(&start) * (1.0 / dz + 1.0 / dr)
                    + 2.0 * diffusivity * (1.0 / (dz * dz) + 1.0 / (dr * dr)),
            );
            let want = if j >= BODY[1] && i + 1 == BODY[0] {
                flux(dz, mesh.spacing(0, i + 1)) / dz
            } else if i >= BODY[0] && j + 1 == BODY[1] {
                let r_mid = r_lo + 0.5 * dr;
                flux(dr, mesh.spacing(1, j + 1)) * (r_lo + dr) / (r_mid * dr)
            } else {
                continue;
            };
            let got = state.rhs[mesh.idx(i, j, 0)].rho_e;
            heat = heat.max((got / want - 1.0).abs());
        }
        r_lo += dr;
    }
    let dt = app.get_resource_ref::<SolverState>().unwrap().dt;
    [heat, (dt * rate / CFL - 1.0).abs()]
}

#[test]
fn heat_flux_and_time_step_have_the_transport_of_the_run() {
    let own = Some(TransportModel::constant(0.05, Prandtl(0.6)));
    let white = TransportModel::sutherland(
        SutherlandParams { mu_ref: 0.03, ..SutherlandParams::AIR_WHITE },
        Prandtl(0.6),
    );
    let base = Case {
        name: "uniform grid, usual transport",
        stretched: false,
        thermally_perfect: false,
        own: None,
        eddy: 0.0,
        field: false,
    };
    let mut cases = vec![
        Case { name: "stretched grid", stretched: true, ..base },
        Case { name: "temperature for each cell", stretched: true, field: true, ..base },
        Case { name: "own transport", own, ..base },
        Case { name: "own Sutherland law, stretched", stretched: true, own: Some(white), ..base },
        Case { name: "eddy viscosity, own, stretched", stretched: true, own, eddy: 0.04, ..base },
    ];
    cases.insert(0, base);
    for tp in [
        ("thermally perfect gas", None, 0.0),
        ("thermally perfect gas, own", Some(white), 0.0),
        ("thermally perfect gas, own, eddy", Some(white), 0.04),
    ] {
        cases.push(Case {
            name: tp.0,
            stretched: true,
            thermally_perfect: true,
            own: tp.1,
            eddy: tp.2,
            field: false,
        });
    }
    let mut wrong = Vec::new();
    for case in &cases {
        let run = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| errors(case)));
        let Ok([heat, step]) = run else {
            wrong.push(format!("{}: does not run", case.name));
            continue;
        };
        println!("{:<34} heat flux {heat:.1e}, time step {step:.1e}", case.name);
        if !(heat < 1e-9 && step < 1e-12) {
            wrong.push(format!("{}: heat flux off by {heat:.3}, time step by {step:.3}", case.name));
        }
    }
    assert!(wrong.is_empty(), "\n{}", wrong.join("\n"));
}
