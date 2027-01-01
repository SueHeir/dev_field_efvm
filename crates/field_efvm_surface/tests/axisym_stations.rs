//! Boundary stations on axisymmetric meshes: area, normal and position of the physical surface,
//! and the loads that the probe measures there.

use field_core::{
    BoundarySide, FieldData, FieldRegistry, FvMesh, UniformMeshConfig, Vec3,
};
use field_efvm_axisym::{AxisymmetricMesh, AxisymmetricMetrics};
use field_efvm_eos::{Eos, EosResource, IdealGas, Viscosity};
use field_efvm_state::{CfdState, PrimVar};
use field_efvm_surface::{
    stations_from_boundary, stations_from_mapped_boundary, ProbeConfig, SurfaceLoadProbePlugin,
    SurfaceLoads, WallStations,
};
use grass_app::prelude::*;
use grass_mpi::{CommResource, SingleProcessComm};
use std::f64::consts::PI;
use std::sync::Arc;

const LENGTH: f64 = 0.6;

fn mesh(lo: [f64; 2], ratio: f64, shear: f64) -> AxisymmetricMesh {
    let hi = [lo[0] + LENGTH, lo[1] + 0.2];
    let edges = |n, a| UniformMeshConfig::geometric_edges(n, lo[a], hi[a], ratio);
    let config = UniformMeshConfig {
        nx: 6,
        ny: 4,
        nz: 1,
        ng: 2,
        bounds_lo: [lo[0], lo[1], 0.0],
        bounds_hi: [hi[0], hi[1], 0.7],
        x_edges: (ratio != 1.0).then(|| edges(6, 0)),
        y_edges: (ratio != 1.0 && shear == 0.0).then(|| edges(4, 1)),
        z_edges: None,
    };
    AxisymmetricMesh::new(&config, shear)
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-13 * b.abs().max(1.0)
}

fn check(s: &WallStations, area: f64, normal: [f64; 2], radius: impl Fn(f64) -> f64) {
    assert!(close(s.area() / area, 1.0), "area {}, exact {area}", s.area());
    for st in &s.stations {
        assert!(close(st.normal[0], normal[0]) && close(st.normal[1], normal[1]), "{st:?}");
        assert!(st.normal[2] == 0.0 && close(st.position[1], radius(st.position[0])), "{st:?}");
    }
}

#[test]
fn cylinder_stations_have_the_area_of_their_rings() {
    for ratio in [1.0, 1.2] {
        let tube = mesh([-0.1, 0.1], ratio, 0.0);
        let at = |side| stations_from_boundary(&tube, side);
        check(&at(BoundarySide::YHi), 2.0 * PI * 0.3 * LENGTH, [0.0, -1.0], |_| 0.3);
        check(&at(BoundarySide::YLo), 2.0 * PI * 0.1 * LENGTH, [0.0, 1.0], |_| 0.1);
        let ring = PI * (0.3f64.powi(2) - 0.1f64.powi(2));
        for (side, normal) in [(BoundarySide::XLo, 1.0), (BoundarySide::XHi, -1.0)] {
            let s = at(side);
            assert_eq!(s.len(), 4);
            assert!(close(s.area() / ring, 1.0), "{side:?}: area {}, exact {ring}", s.area());
            assert!(s.stations.iter().all(|st| st.normal == [normal, 0.0, 0.0]));
        }
    }
    // Neither the axis nor the azimuthal sides are a surface.
    let rod = mesh([0.0, 0.0], 1.0, 0.0);
    for side in [BoundarySide::YLo, BoundarySide::ZLo, BoundarySide::ZHi] {
        assert!(stations_from_boundary(&rod, side).is_empty(), "{side:?}");
    }
}

#[test]
fn cone_stations_lie_on_the_cone() {
    for shear in [0.3, -0.1] {
        for ratio in [1.0, 1.2] {
            let inner = 0.1;
            let cone = mesh([0.2, inner], ratio, shear);
            let slant = (1.0f64 + shear * shear).sqrt();
            let at = |side| stations_from_mapped_boundary(&cone, side, |p| cone.physical_point(p));
            for (side, y, sign) in
                [(BoundarySide::YLo, inner, 1.0), (BoundarySide::YHi, inner + 0.2, -1.0)]
            {
                let radius = |z: f64| y + shear * z;
                // Lateral area of a truncated cone.
                let area = PI * (radius(0.2) + radius(0.2 + LENGTH)) * LENGTH * slant;
                let normal = [-sign * shear / slant, sign / slant];
                check(&at(side), area, normal, radius);
            }
            let (a, b) = (inner + 0.2 * shear, inner + 0.2 + 0.2 * shear);
            let end = at(BoundarySide::XLo);
            assert!(close(end.area() / (PI * (b * b - a * a)), 1.0));
            for st in &end.stations {
                assert!(st.position[1] > a && st.position[1] < b && st.normal == [1.0, 0.0, 0.0]);
            }
        }
    }
}

#[test]
#[should_panic(expected = "stations_from_mapped_boundary")]
fn a_cone_mesh_needs_its_map() {
    stations_from_boundary(&mesh([0.2, 0.0], 1.0, 0.3), BoundarySide::XLo);
}

/// Gas that moves along the cone with a speed and a temperature linear in the distance from it:
/// the plugin finds the exact shear and heat flux.
#[test]
fn the_probe_measures_the_exact_loads_on_a_cone() {
    const SHEAR: f64 = 0.5;
    let (rate, heating, t_wall, mu, p) = (80.0, 300.0, 320.0, 2e-5, 1e5);
    let gas = IdealGas::air();
    let cone = mesh([0.2, 0.0], 1.0, SHEAR);
    let slant = (1.0f64 + SHEAR * SHEAR).sqrt();
    let along = [1.0 / slant, SHEAR / slant];
    let wall = stations_from_mapped_boundary(&cone, BoundarySide::YLo, |p| cone.physical_point(p));
    let n = wall.len();
    let isothermal = wall.stations.into_iter().map(|s| s.with_wall_temperature(t_wall)).collect();

    let mut state = CfdState::default();
    state.resize(cone.n_cells_total());
    for (c, u) in state.u.iter_mut().enumerate() {
        let x = cone.physical_point(cone.cell_centroid(c));
        let distance = (x[1] - SHEAR * x[0]) / slant;
        let (speed, t) = (rate * distance, t_wall + heating * distance);
        let rho = p / (gas.r_gas * t);
        *u = gas.prim_to_cons(&PrimVar::new(rho, speed * along[0], speed * along[1], 0.0, p, t));
    }
    let mut reg = FieldRegistry::new();
    reg.register(state);
    let visc = Viscosity::Constant(mu);
    let mut app = App::new();
    app.add_resource(cone)
        .add_resource(reg)
        .add_resource(CommResource(Box::new(SingleProcessComm::new())))
        .add_resource(EosResource(Arc::new(gas)))
        .add_resource(visc);
    SurfaceLoadProbePlugin::<AxisymmetricMesh>::new(ProbeConfig::first_order(0.02, visc))
        .with_stations(WallStations::new(isothermal))
        .with_mesh_coordinates(|p: Vec3| [p[0], p[1] - SHEAR * p[0], p[2]])
        .build(&mut app);
    app.prepare();
    app.run();

    let loads = app.get_resource_ref::<SurfaceLoads>().unwrap();
    assert_eq!((loads.loads.len(), loads.n_missed), (n, 0));
    let conductivity = mu * gas.cp(t_wall) / 0.72;
    // The corner stations also read ghosts outside the cone, which hold the same field.
    for load in &loads.loads {
        for (d, along) in along.iter().enumerate() {
            assert!((load.shear[d] / (mu * rate * along) - 1.0).abs() < 1e-9, "{load:?}");
        }
        assert!((load.heat_flux.unwrap() / (conductivity * heating) - 1.0).abs() < 1e-9, "{load:?}");
    }
}
