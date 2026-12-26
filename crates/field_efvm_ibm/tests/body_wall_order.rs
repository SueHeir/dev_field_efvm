//! A flat body wall must be as accurate as a domain wall: a standing sound wave between two
//! walls, one of which is either.

use field_core::{
    BoundarySide, FieldDefaultPlugins, FieldRegistry, FvMesh, UniformMesh, UniformMeshConfig, Vec3,
};
use field_efvm_boundary::{BoundaryRegistry, SlipWall, StructuredBoundaryPlugin};
use field_efvm_eos::{Eos, IdealGas};
use field_efvm_ibm::{MovingBodyIbmPlugin, MovingRigidBody, PrescribedMotion, RigidBodyShape};
use field_efvm_solver::{
    CfdStatePlugin, IdealGasPlugin, IntegratorPlugin, MusclPlugin, ReconstructVars,
    ReconstructionConfig, SlopeLimiter, SolverConfig, SolverPlugin,
};
use field_efvm_state::{CfdState, PrimVar, SolidMask, SolidWallThermal};
use grass_app::prelude::*;
use std::f64::consts::PI;

const RHO: f64 = 1.2;
const P: f64 = 1.0e5;
/// Small enough that the linear solution holds to a part in 1e6.
const AMPLITUDE: f64 = 1.0e-6;

/// Mean pressure error over the wave amplitude after 0.4 periods, `n` cells between the walls.
fn error(n: usize, body: bool, vars: ReconstructVars) -> f64 {
    let gas = IdealGas::air();
    let c = (gas.gamma * P / RHO).sqrt();
    let pressure = move |x: f64, t: f64| P * (1.0 + AMPLITUDE * (PI * x).cos() * (PI * c * t).cos());
    let h = 1.0 / n as f64;
    let length = if body { 1.0 + 8.0 * h } else { 1.0 };
    let mesh = UniformMeshConfig {
        nx: if body { n + 8 } else { n },
        ny: 4,
        nz: 4,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [length, 4.0 * h, 4.0 * h],
        ..Default::default()
    };
    let initial = move |x: Vec3| {
        let p = pressure(x[0].min(1.0), 0.0);
        let rho = RHO * (p / P).powf(1.0 / gas.gamma);
        gas.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, gas.temperature_from_p_rho(p, rho)))
    };
    let mut bcs = BoundaryRegistry::default();
    for side in [
        BoundarySide::XLo,
        BoundarySide::XHi,
        BoundarySide::YLo,
        BoundarySide::YHi,
        BoundarySide::ZLo,
        BoundarySide::ZHi,
    ] {
        bcs.set(side, SlipWall);
    }
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(initial))
        .add_plugins(IdealGasPlugin)
        .add_plugins(StructuredBoundaryPlugin::<UniformMesh>::new(bcs))
        .add_plugins(IntegratorPlugin::rk3())
        .add_plugins(
            MusclPlugin::<UniformMesh>::hllc()
                .with_limiter(SlopeLimiter::MonotonizedCentral)
                .with_reconstruction(ReconstructionConfig { vars, ..Default::default() }),
        );
    if body {
        let block = MovingRigidBody::new(
            0,
            RigidBodyShape::RoundedBox2D { half_extents: [1.0, 50.0], corner_radius: 0.0 },
            PrescribedMotion::Stationary { position: [2.0, 0.0, 0.0], angle_z: 0.0 },
        );
        app.add_plugins(
            MovingBodyIbmPlugin::new(vec![block], initial([1.0, 0.0, 0.0]))
                .with_wall_thermal(SolidWallThermal::MovingAdiabatic),
        );
    }
    let steps = 2 * n;
    let dt = 0.4 * (2.0 / c) / steps as f64;
    app.add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        cfl: 0.4,
        fixed_dt: Some(dt),
        viscous: false,
    }));
    app.prepare();
    for _ in 0..3 * steps {
        app.run();
    }
    let mesh = app.get_resource_ref::<UniformMesh>().unwrap();
    let reg = app.get_resource_ref::<FieldRegistry>().unwrap();
    let state = reg.expect::<CfdState>("CfdState");
    let mask = body.then(|| reg.expect::<SolidMask>("SolidMask"));
    let (mut sum, mut cells) = (0.0, 0.0);
    for i in 0..mesh.n_cells_total() {
        if mesh.is_local_cell(i) && mask.as_deref().is_none_or(|m| !m.solid[i]) {
            let exact = pressure(mesh.cell_centroid(i)[0], steps as f64 * dt);
            sum += (gas.pressure(&state.u[i]) - exact).abs() / (P * AMPLITUDE);
            cells += 1.0;
        }
    }
    sum / cells
}

#[test]
fn a_flat_body_wall_is_as_accurate_as_a_domain_wall() {
    for vars in [ReconstructVars::Conserved, ReconstructVars::Primitive] {
        let [domain, body] = [false, true].map(|b| [40, 80, 160].map(|n| error(n, b, vars)));
        let order = |e: [f64; 3]| (e[1] / e[2]).log2();
        println!(
            "{vars:?}: domain wall {domain:?} order {:.2}, body wall {body:?} order {:.2}",
            order(domain),
            order(body)
        );
        assert!(order(body) > 1.8, "{vars:?}: order {:.2}", order(body));
        for (d, b) in domain.iter().zip(&body) {
            assert!(*b < 1.1 * d, "{vars:?}: body wall {b:.2e}, domain wall {d:.2e}");
        }
    }
}
