//! The outside pressure does not change a supersonic nozzle, and sets a subsonic one.

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, StructuredMesh, UniformMesh,
    UniformMeshConfig,
};
use field_efvm_boundary::{BoundaryRegistry, PressureOutlet, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::{
    IbmBudget, MovingBodyIbmPlugin, MovingNozzle, MovingNozzleCells, MovingRigidBody,
    NozzleStateSpec, PrescribedMotion, RigidBodyShape,
};
use field_efvm_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
    SolverState,
};
use field_efvm_state::{CfdState, PrimVar};
use grass_app::prelude::*;

const HALF_WIDTH: f64 = 0.08;
const DEPTH: f64 = 0.05;

/// Nozzle flux and gas gain [kg/s, N, W] of a slit nozzle in the ceiling of a channel, over the
/// second half of `steps` steps, the mean pressure in the cells below the exit, and whether
/// the outside pressure got too high. The gas starts at `p_out`; `sealed` closes the domain.
fn blow(
    spec: NozzleStateSpec,
    p_out: f64,
    sealed: bool,
    steps: usize,
) -> ([f64; 3], [f64; 2], f64, bool) {
    let gas = IdealGas::air();
    let rho = p_out / (gas.r_gas * 300.0);
    let outside = gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p_out, 300.0));
    let mut sides = BoundaryRegistry::default()
        .with_axis(0, SlipWall)
        .with_axis(1, SlipWall)
        .with_axis(2, SlipWall);
    if !sealed {
        for side in [BoundarySide::XLo, BoundarySide::XHi, BoundarySide::YLo] {
            sides = sides.with(side, PressureOutlet { p: p_out });
        }
    }
    let shape = RigidBodyShape::RoundedBox2D {
        half_extents: [2.0, 0.60],
        corner_radius: 0.0,
    };
    // The ceiling at 1.1 m has no corner in the gas, where an immersed wall would leak.
    let at_rest = PrescribedMotion::Stationary {
        position: [1.0, 1.7, 0.5 * DEPTH],
        angle_z: 0.0,
    };
    let nozzle = MovingNozzle::new(0, [0.0, -0.60, 0.0], [0.0, -1.0, 0.0], HALF_WIDTH, spec);
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins {
        mesh: UniformMeshConfig {
            nx: 40,
            ny: 40,
            nz: 1,
            ng: 2,
            bounds_lo: [0.0; 3],
            bounds_hi: [2.0, 2.0, DEPTH],
            ..Default::default()
        },
    })
    .add_plugins(CfdStatePlugin::new(move |_| outside))
    .add_plugins(IdealGasPlugin)
    .add_plugins(FluxPlugin::<UniformMesh>::hllc())
    .add_plugins(IntegratorPlugin::rk3())
    .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(sides))
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.35,
        viscous: false,
        fixed_dt: None,
    }))
    .add_plugins(
        MovingBodyIbmPlugin::new(vec![MovingRigidBody::new(0, shape, at_rest)], outside)
            .with_nozzles(vec![nozzle]),
    );
    app.prepare();
    let mut at = [(0.0, IbmBudget::default()); 2];
    let mut below = 0.0;
    for now in &mut at {
        below = 0.0;
        for _ in 0..steps / 2 {
            for _ in 0..3 {
                app.run();
            }
            let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
            let fields = app.get_resource_ref::<FieldRegistry>().unwrap();
            let state = fields.expect::<CfdState>("no state");
            // The two cells that the exit covers in full.
            let p = [19, 20].map(|i| gas.pressure(&state.u[mesh.idx(i, 21, 0)]));
            below += (p[0] + p[1]) / steps as f64;
        }
        let time = app.get_resource_ref::<SolverState>().unwrap().time;
        *now = (time, *app.get_resource_ref::<IbmBudget>().unwrap());
    }
    let too_high = app.get_resource_ref::<MovingNozzleCells>().unwrap().outside_pressure_too_high;
    let [(t0, b0), (t1, b1)] = at;
    let flux = (b1.nozzle_flux - b0.nozzle_flux) * (1.0 / (t1 - t0));
    let gain = (b1.current_fluid - b0.current_fluid) * (1.0 / (t1 - t0));
    ([flux.rho, -flux.rho_v, flux.rho_e], [gain.rho, gain.rho_e], below, too_high)
}

#[test]
fn outside_pressure_sets_a_subsonic_nozzle_only() {
    let gas = IdealGas::air();
    let area = 2.0 * HALF_WIDTH * DEPTH;
    let mut wrong = Vec::new();

    // Exit pressure 1214 Pa. A shock enters the nozzle at 5464 Pa outside.
    let supersonic = NozzleStateSpec::TotalConditions {
        p0: 9_500.0,
        t0: 1_800.0,
        mach_exit: 2.0,
    };
    let want = [
        supersonic.analytic_mass_flow(&gas, area),
        supersonic.analytic_gross_thrust(&gas, area),
        supersonic.analytic_energy_flux_rel(&gas, area),
    ];
    for p_out in [500.0, 1_000.0, 2_000.0, 4_000.0, 8_000.0] {
        let (flux, gain, _, too_high) = blow(supersonic, p_out, true, 400);
        let flux = [0, 1, 2].map(|i| flux[i] / want[i]);
        let gain = [gain[0] / want[0], gain[1] / want[2]];
        println!("supersonic, outside {p_out} Pa: flux {flux:.6?} gas gain {gain:.6?} too high {too_high}");
        if too_high != (p_out > 5464.0) {
            wrong.push(format!("warning at {p_out} Pa"));
        }
        if flux.iter().any(|x| (x - 1.0).abs() > 1e-9) || gain.iter().any(|x| (x - 1.0).abs() > 1e-9)
        {
            wrong.push(format!("supersonic at {p_out} Pa"));
        }
    }

    // The exit takes the pressure of the gas below it.
    let (p0, t0) = (130_000.0_f64, 600.0);
    let subsonic = NozzleStateSpec::TotalConditions {
        p0,
        t0,
        mach_exit: 0.5,
    };
    for p_out in [90_000.0, 105_000.0, 120_000.0] {
        let (flux, _, p, _) = blow(subsonic, p_out, false, 1500);
        let t = t0 * (p / p0).powf(0.4 / 1.4);
        let speed = (2.0 * gas.cp(t) * (t0 - t)).sqrt();
        let flow = flux[0] / (p / (gas.r_gas * t) * speed * area);
        println!("subsonic, outside {p_out} Pa, {p:.0} Pa at the exit: flow {flow:.4}");
        if (flow - 1.0).abs() > 0.02 {
            wrong.push(format!("subsonic at {p_out} Pa"));
        }
    }
    // No flow, forward or back, against more than the total pressure.
    let (flux, gain, _, too_high) = blow(subsonic, 1.1 * p0, true, 200);
    println!("subsonic, outside {} Pa: flux {flux:?} gas gain {gain:?}", 1.1 * p0);
    if flux[0].abs().max(gain[0].abs()) > 1e-9 || too_high {
        wrong.push("subsonic above the total pressure".into());
    }
    assert!(wrong.is_empty(), "wrong nozzles: {wrong:#?}");
}
